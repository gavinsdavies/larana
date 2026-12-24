/**
 * Characterization tests of the algorithm extracted from opdet::OpHitFinder
 * (larana/OpticalDetector/OpHitFinder/OpHitFinderAlg.{h,cxx}).
 *
 * Every expected value is traced from the code at v11_00_03, not from the new code.
 * "module L<n>" is larana/OpticalDetector/OpHitFinder_module.cc and "OpHitAlg L<n>" is
 * larana/OpticalDetector/OpHitFinder/OpHitAlg.cxx, both at that tag.
 *
 * All times, areas and calibration constants are chosen to be exact in binary floating
 * point, so every comparison is exact.
 */
#define BOOST_TEST_MODULE (OpHitFinderAlg_test)
#include "boost/test/unit_test.hpp"

#include "larana/OpticalDetector/OpHitFinder/OpHitFinderAlg.h"
#include "larana/OpticalDetector/OpHitFinder/PMTPedestalBase.h"
#include "larana/OpticalDetector/OpHitFinder/PMTPulseRecoBase.h"
#include "larana/OpticalDetector/OpHitFinder/PulseRecoManager.h"
#include "larcorealg/Geometry/GeometryCore.h"
#include "larcorealg/Geometry/StandaloneGeometrySetup.h"
#include "larcorealg/Geometry/WireReadoutSorterStandard.h"
#include "larcorealg/Geometry/WireReadoutStandardGeom.h"
#include "lardataalg/DetectorInfo/DetectorClocksData.h"
#include "lardataalg/DetectorInfo/ElecClock.h"
#include "lardataobj/RawData/OpDetWaveform.h"
#include "lardataobj/RecoBase/OpHit.h"
#include "larreco/Calibrator/IPhotonCalibrator.h"

#include "fhiclcpp/ParameterSet.h" // only for the geometry fixture

#include <cmath> // std::nextafter()
#include <map>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace {

  using Waveforms = std::vector<raw::OpDetWaveform>;

  //----------------------------------------------------------------------------
  // Script IDs. Each test waveform has one ADC sample, which selects the pulses that the
  // stand-in pulse algorithm "finds" on it.
  constexpr short kNoPulse = 0;
  constexpr short kPulsesBA = 1;
  constexpr short kPulseA = 2;
  constexpr short kPulseC = 3;
  constexpr short kCustom = 4;
  constexpr short kBadPedestal = 9; // the pedestal stand-in reports failure on this one

  // Fields of pulse_param that ConstructHit() reads (OpHitAlg L80-L115).
  pmtana::pulse_param makePulse(double peak,
                                double area,
                                double tStart,
                                double tMax,
                                double tEnd,
                                double tRise)
  {
    pmtana::pulse_param pulse;
    pulse.peak = peak;
    pulse.area = area;
    pulse.t_start = tStart;
    pulse.t_max = tMax;
    pulse.t_end = tEnd;
    pulse.t_rise = tRise;
    return pulse;
  }

  //                                  peak  area  t_start t_max t_end t_rise
  pmtana::pulse_param pulseA() { return makePulse(40., 120., 8., 12., 20., 4.); }
  pmtana::pulse_param pulseB() { return makePulse(50., 200., 36., 40., 48., 4.); }
  pmtana::pulse_param pulseC() { return makePulse(30., 80., 16., 20., 28., 4.); }

  //----------------------------------------------------------------------------
  /// Pulse algorithm that returns scripted pulses. It never clears `_pulse_v` itself:
  /// that is left to Reset(), as PulseRecoManager calls it for every waveform.
  class ScriptedPulseAlgo : public pmtana::PMTPulseRecoBase {
  public:
    ScriptedPulseAlgo()
      : pmtana::PMTPulseRecoBase{"scripted"}
      , script{{kNoPulse, {}},
               {kPulsesBA, {pulseB(), pulseA()}},
               {kPulseA, {pulseA()}},
               {kPulseC, {pulseC()}},
               {kBadPedestal, {pulseA()}}}
    {}

    std::map<short, std::vector<pmtana::pulse_param>> script;
    std::vector<int> channelsSeen; ///< Channel() at each call of the algorithm.

  private:
    bool RecoPulse(pmtana::Waveform_t const& wf,
                   pmtana::PedestalMean_t const&,
                   pmtana::PedestalSigma_t const&) override
    {
      channelsSeen.push_back(Channel());
      for (auto const& pulse : script.at(wf.at(0)))
        _pulse_v.push_back(pulse);
      return true;
    }
  };

  class FlatPedestal : public pmtana::PMTPedestalBase {
  public:
    FlatPedestal() : pmtana::PMTPedestalBase{"flat"} {}

  private:
    bool ComputePedestal(pmtana::Waveform_t const& wf,
                         pmtana::PedestalMean_t&,
                         pmtana::PedestalSigma_t&) override
    {
      return wf.at(0) != kBadPedestal;
    }
  };

  /// Manager wired as the module does it (module L238-L239).
  struct Reco {
    Reco()
    {
      manager.AddRecoAlgo(&pulses);
      manager.SetDefaultPedAlgo(&pedestal);
    }

    FlatPedestal pedestal;
    ScriptedPulseAlgo pulses;
    pmtana::PulseRecoManager manager;
  };

  //----------------------------------------------------------------------------
  /// PE depends on the channel and on which pulse quantity is passed in.
  class TestCalibrator : public calib::IPhotonCalibrator {
  public:
    explicit TestCalibrator(bool useArea) : fUseArea{useArea} {}
    double PE(double adcs, int opchannel) const override { return adcs / 4. + 1000. * opchannel; }
    bool UseArea() const override { return fUseArea; }

  private:
    bool fUseArea;
  };

  //----------------------------------------------------------------------------
  // Trigger time 100 us; optical clock 4 MHz (tick 0.25 us), frame 1600 us. The other
  // clocks and the beam gate time differ, so using the wrong one changes the result.
  detinfo::DetectorClocksData makeClocks()
  {
    detinfo::ElecClock const tpc{100., 1000., 2.};
    detinfo::ElecClock const optical{100., 1600., 4.};
    detinfo::ElecClock const trigger{100., 1600., 16.};
    detinfo::ElecClock const external{100., 1600., 8.};
    return {0., -400., 100., 200., tpc, optical, trigger, external};
  }

  raw::OpDetWaveform makeWaveform(double timeStamp, unsigned int channel, short scriptId)
  {
    raw::OpDetWaveform waveform{timeStamp, channel};
    waveform.push_back(scriptId);
    return waveform;
  }

  std::vector<unsigned int> channelsOf(Waveforms const& waveforms)
  {
    std::vector<unsigned int> result;
    for (auto const& wf : waveforms)
      result.push_back(wf.ChannelNumber());
    return result;
  }

  std::vector<double> timeStampsOf(Waveforms const& waveforms)
  {
    std::vector<double> result;
    for (auto const& wf : waveforms)
      result.push_back(wf.TimeStamp());
    return result;
  }

  std::vector<int> channelsOf(std::vector<recob::OpHit> const& hits)
  {
    std::vector<int> result;
    for (auto const& hit : hits)
      result.push_back(hit.OpChannel());
    return result;
  }

  std::vector<double> peakTimesOf(std::vector<recob::OpHit> const& hits)
  {
    std::vector<double> result;
    for (auto const& hit : hits)
      result.push_back(hit.PeakTime());
    return result;
  }

  std::vector<double> amplitudesOf(std::vector<recob::OpHit> const& hits)
  {
    std::vector<double> result;
    for (auto const& hit : hits)
      result.push_back(hit.Amplitude());
    return result;
  }

  std::vector<double> pesOf(std::vector<recob::OpHit> const& hits)
  {
    std::vector<double> result;
    for (auto const& hit : hits)
      result.push_back(hit.PE());
    return result;
  }

  struct ExpectedHit {
    int channel;
    double peakTime;
    double peakTimeAbs;
    double startTime;
    double riseTime;
    int frame;
    double width;
    double area;
    double amplitude;
    double pe;
  };

  // All eleven stored values of recob::OpHit. FastToTotal is the literal 0.0 (OpHitAlg L117).
  void checkHit(recob::OpHit const& hit, ExpectedHit const& expected)
  {
    BOOST_TEST(hit.OpChannel() == expected.channel);
    BOOST_TEST(hit.PeakTime() == expected.peakTime);
    BOOST_TEST(hit.PeakTimeAbs() == expected.peakTimeAbs);
    BOOST_TEST(hit.StartTime() == expected.startTime);
    BOOST_TEST(hit.RiseTime() == expected.riseTime);
    BOOST_TEST(static_cast<int>(hit.Frame()) == expected.frame);
    BOOST_TEST(hit.Width() == expected.width);
    BOOST_TEST(hit.Area() == expected.area);
    BOOST_TEST(hit.Amplitude() == expected.amplitude);
    BOOST_TEST(hit.PE() == expected.pe);
    BOOST_TEST(hit.FastToTotal() == 0.);
  }

  /// One waveform on channel 5 at 5000 us with pulse A.
  std::vector<recob::OpHit> hitsForPulseA(opdet::OpHitFinderConfig const& config,
                                          bool useArea = true)
  {
    Reco reco;
    auto const clocks = makeClocks();
    TestCalibrator const calibrator{useArea};
    return opdet::FindWaveformHits(
      config, makeWaveform(5000., 5, kPulseA), clocks, calibrator, reco.manager, reco.pulses);
  }

  //----------------------------------------------------------------------------
  // Geometry fixture for FindOpHits(): the LArSoft standard test detector, with the set of
  // valid optical channels replaced by one chosen here.
  class ChosenChannelsReadout : public geo::WireReadoutStandardGeom {
  public:
    ChosenChannelsReadout(geo::GeometryCore const* geom, std::set<unsigned int> valid)
      : geo::WireReadoutStandardGeom{fhicl::ParameterSet{},
                                     geom,
                                     std::make_unique<geo::WireReadoutSorterStandard>()}
      , fValid{std::move(valid)}
    {}

    using geo::WireReadoutStandardGeom::IsValidOpChannel;

    bool IsValidOpChannel(unsigned int opChannel, unsigned int /* NOpDets */) const override
    {
      return fValid.count(opChannel) != 0;
    }

  private:
    std::set<unsigned int> fValid;
  };

  geo::GeometryCore const* testGeometry()
  {
    static std::unique_ptr<geo::GeometryCore> const geometry = [] {
      fhicl::ParameterSet config;
      config.put("GDML", std::string{"LArTPCdetector.gdml"}); // found on FW_SEARCH_PATH
      config.put("SurfaceY", 690.);
      return lar::standalone::SetupGeometry(config);
    }();
    return geometry.get();
  }

  /// Valid optical channels: 3, 7 and 12.
  // Not called readout(): that name is a LArSoft namespace.
  geo::WireReadoutGeom const& channelReadout()
  {
    static ChosenChannelsReadout const instance{testGeometry(), {3u, 7u, 12u}};
    return instance;
  }

  std::vector<recob::OpHit> findOpHits(Reco& reco,
                                       Waveforms const& waveforms,
                                       opdet::OpHitFinderConfig const& config = {1.f, false, false},
                                       bool useArea = true)
  {
    auto const clocks = makeClocks();
    TestCalibrator const calibrator{useArea};
    return opdet::FindOpHits(
      config, waveforms, channelReadout(), clocks, calibrator, reco.manager, reco.pulses);
  }

} // namespace

//==============================================================================
// SelectWaveforms
//==============================================================================

BOOST_AUTO_TEST_CASE(select_keeps_collection_order_then_waveform_order)
{
  Waveforms const first{makeWaveform(1., 9, kPulseA),
                        makeWaveform(2., 2, kPulseC),
                        makeWaveform(3., 9, kNoPulse)};
  Waveforms const second{makeWaveform(4., 1, kPulseA), makeWaveform(5., 5, kPulseC)};

  // module L293-L300: outer loop over the labels in their configured order, inner loop over
  // the collection, push_back at the end. Nothing sorts by channel or time.
  auto const forward = opdet::SelectWaveforms({&first, &second}, {});
  std::vector<unsigned int> const forwardChannels{9, 2, 9, 1, 5};
  std::vector<double> const forwardTimes{1., 2., 3., 4., 5.};
  BOOST_TEST(channelsOf(forward) == forwardChannels, boost::test_tools::per_element());
  BOOST_TEST(timeStampsOf(forward) == forwardTimes, boost::test_tools::per_element());

  // Same loops with the two labels swapped.
  auto const swapped = opdet::SelectWaveforms({&second, &first}, {});
  std::vector<unsigned int> const swappedChannels{1, 5, 9, 2, 9};
  std::vector<double> const swappedTimes{4., 5., 1., 2., 3.};
  BOOST_TEST(channelsOf(swapped) == swappedChannels, boost::test_tools::per_element());
  BOOST_TEST(timeStampsOf(swapped) == swappedTimes, boost::test_tools::per_element());

  // module L300: the whole waveform is copied, samples included.
  BOOST_TEST_REQUIRE(forward.size() == 5u);
  BOOST_TEST_REQUIRE(forward[1].size() == 1u);
  BOOST_TEST(forward[1][0] == kPulseC);
}

BOOST_AUTO_TEST_CASE(select_drops_masked_channels_from_every_collection)
{
  Waveforms const first{makeWaveform(1., 9, kPulseA),
                        makeWaveform(2., 2, kPulseA),
                        makeWaveform(3., 7, kPulseA)};
  Waveforms const second{makeWaveform(4., 7, kPulseA),
                         makeWaveform(5., 9, kPulseA),
                         makeWaveform(6., 4, kPulseA)};

  // module L299: a waveform whose channel is in the mask is skipped, in whichever collection
  // it is. Channel 100 is masked but absent, which changes nothing.
  auto const selected = opdet::SelectWaveforms({&first, &second}, {7u, 9u, 100u});
  std::vector<unsigned int> const channels{2, 4};
  std::vector<double> const times{2., 6.};
  BOOST_TEST(channelsOf(selected) == channels, boost::test_tools::per_element());
  BOOST_TEST(timeStampsOf(selected) == times, boost::test_tools::per_element());
}

BOOST_AUTO_TEST_CASE(select_with_every_channel_masked_gives_nothing)
{
  Waveforms const first{makeWaveform(1., 3, kPulseA)};
  Waveforms const second{makeWaveform(2., 7, kPulseA)};

  // module L299: every waveform takes the `continue`.
  BOOST_TEST(opdet::SelectWaveforms({&first, &second}, {3u, 7u}).empty());
}

BOOST_AUTO_TEST_CASE(select_no_collections_gives_no_waveforms_issue1)
{
  // module L261 and L293: with a mask and `InputLabels: []` the merge branch runs, the label
  // loop has no passes and no waveform is produced.
  BOOST_TEST(opdet::SelectWaveforms({}, {1u}).empty());
}

BOOST_AUTO_TEST_CASE(select_empty_mask_keeps_all_of_several_collections)
{
  Waveforms const first{makeWaveform(1., 3, kPulseA), makeWaveform(2., 7, kPulseA)};
  Waveforms const empty{};
  Waveforms const third{makeWaveform(3., 12, kPulseA)};

  // module L261, L293-L300: two or more labels take the merge branch even without a mask. An
  // empty mask never matches at L299; an empty collection adds nothing.
  auto const selected = opdet::SelectWaveforms({&first, &empty, &third}, {});
  std::vector<unsigned int> const channels{3, 7, 12};
  std::vector<double> const times{1., 2., 3.};
  BOOST_TEST(channelsOf(selected) == channels, boost::test_tools::per_element());
  BOOST_TEST(timeStampsOf(selected) == times, boost::test_tools::per_element());
}

BOOST_AUTO_TEST_CASE(select_same_collection_twice_repeats_its_waveforms)
{
  Waveforms const only{makeWaveform(1., 3, kPulseA), makeWaveform(2., 7, kPulseA)};

  // module L293: a label listed twice is looked up and copied twice.
  auto const selected = opdet::SelectWaveforms({&only, &only}, {});
  std::vector<double> const times{1., 2., 1., 2.};
  BOOST_TEST(timeStampsOf(selected) == times, boost::test_tools::per_element());
}

//==============================================================================
// FindWaveformHits
//==============================================================================

BOOST_AUTO_TEST_CASE(waveform_every_ophit_field_with_area_calibration)
{
  auto const hits = hitsForPulseA({1.f, false, false});

  // tick 0.25 us, trigger 100 us, time stamp 5000 us, pulse A, channel 5.
  // L83 abs   = 5000 + 0.25*12 = 5003        L84 start = 5000 + 0.25*8 = 5002
  // L88 rel   = 5003                          L91 start = 5002 - 100 = 4902
  // L92 rel   = 5003 - 100 = 4903             L95 rise  = 0.25*4 = 1
  // L97 frame = int(5000/1600 = 3.125) = 3    L101 PE   = area 120/4 + 1000*5 = 5030
  // L105 width = (20 - 8)*0.25 = 3
  BOOST_TEST_REQUIRE(hits.size() == 1u);
  checkHit(hits[0], {5, 4903., 5003., 4902., 1., 3, 3., 120., 40., 5030.});
}

BOOST_AUTO_TEST_CASE(waveform_peak_calibration_passes_peak_to_calibrator)
{
  auto const hits = hitsForPulseA({1.f, false, false}, false);

  // L102-L103: UseArea() false, so PE = peak 40/4 + 1000*5 = 5010. Other fields as above.
  BOOST_TEST_REQUIRE(hits.size() == 1u);
  checkHit(hits[0], {5, 4903., 5003., 4902., 1., 3, 3., 120., 40., 5010.});
}

BOOST_AUTO_TEST_CASE(waveform_use_start_time)
{
  auto const hits = hitsForPulseA({1.f, true, false});

  // L83 takes t_start: abs = 5000 + 0.25*8 = 5002, so rel = 5002 - 100 = 4902 (L88, L92).
  // start = 5002 - 100 = 4902 (L84, L91). Rise, width and frame do not depend on the flag.
  BOOST_TEST_REQUIRE(hits.size() == 1u);
  checkHit(hits[0], {5, 4902., 5002., 4902., 1., 3, 3., 120., 40., 5030.});
}

BOOST_AUTO_TEST_CASE(waveform_time_stamp_is_relative)
{
  auto const hits = hitsForPulseA({1.f, false, true});

  // L83 abs = 5003, L88 rel = 5003 (taken before the trigger time is added), L89 abs = 5103.
  // L84 start = 5002; the subtractions at L91-L92 are skipped.
  BOOST_TEST_REQUIRE(hits.size() == 1u);
  checkHit(hits[0], {5, 5003., 5103., 5002., 1., 3, 3., 120., 40., 5030.});
}

BOOST_AUTO_TEST_CASE(waveform_use_start_time_and_time_stamp_is_relative)
{
  auto const hits = hitsForPulseA({1.f, true, true});

  // L83 abs = 5000 + 0.25*8 = 5002, L88 rel = 5002, L89 abs = 5102, L84 start = 5002.
  BOOST_TEST_REQUIRE(hits.size() == 1u);
  checkHit(hits[0], {5, 5002., 5102., 5002., 1., 3, 3., 120., 40., 5030.});
}

BOOST_AUTO_TEST_CASE(waveform_threshold_compares_with_peak_issue6)
{
  double const justBelow = std::nextafter(40., 0.);
  double const justAbove = std::nextafter(40., 80.);

  Reco reco;
  // The pulse below threshold has a very large area, so only the peak can reject it.
  reco.pulses.script[kCustom] = {makePulse(justBelow, 1000000., 8., 12., 20., 4.),
                                 makePulse(40., 120., 8., 12., 20., 4.),
                                 makePulse(justAbove, 120., 8., 12., 20., 4.)};
  auto const clocks = makeClocks();
  TestCalibrator const calibrator{true};

  auto const hits = opdet::FindWaveformHits({40.f, false, false},
                                            makeWaveform(5000., 5, kCustom),
                                            clocks,
                                            calibrator,
                                            reco.manager,
                                            reco.pulses);

  // L80 `if (pulse.peak < hitThreshold) return;`: below is dropped, equal and above are kept.
  std::vector<double> const amplitudes{40., justAbove};
  BOOST_TEST(amplitudesOf(hits) == amplitudes, boost::test_tools::per_element());
}

BOOST_AUTO_TEST_CASE(waveform_threshold_is_held_in_single_precision)
{
  double const floatValue = static_cast<double>(0.2f); // 0.2000000029...

  Reco reco;
  reco.pulses.script[kCustom] = {makePulse(0.2, 120., 8., 12., 20., 4.),
                                 makePulse(floatValue, 120., 8., 12., 20., 4.)};
  auto const clocks = makeClocks();
  TestCalibrator const calibrator{true};

  // The threshold is written as the double 0.2 on purpose: the config field and
  // ConstructHit()'s parameter must do the narrowing to float. A constant in float range is
  // allowed in braces. With `0.2f` here the test would pass even if both became double.
  auto const hits = opdet::FindWaveformHits({0.2, false, false},
                                            makeWaveform(5000., 5, kCustom),
                                            clocks,
                                            calibrator,
                                            reco.manager,
                                            reco.pulses);

  // OpHitAlg L70 takes a float threshold and L80 promotes it to double. The double 0.2 is
  // below the float 0.2f, so the first pulse is dropped. The module's get<float> (module
  // L211) is not exercised here.
  std::vector<double> const amplitudes{floatValue};
  BOOST_TEST(amplitudesOf(hits) == amplitudes, boost::test_tools::per_element());
}

BOOST_AUTO_TEST_CASE(waveform_hits_follow_pulse_order_and_skip_rejected_pulses)
{
  Reco reco;
  reco.pulses.script[kCustom] = {pulseB(), pulseC(), pulseA()};
  auto const clocks = makeClocks();
  TestCalibrator const calibrator{true};

  auto const hits = opdet::FindWaveformHits({35.f, false, false},
                                            makeWaveform(5000., 5, kCustom),
                                            clocks,
                                            calibrator,
                                            reco.manager,
                                            reco.pulses);

  // L56-L65: one ConstructHit() per pulse in the algorithm's order (B at t_max 40 comes before
  // A at t_max 12). C has peak 30 < 35 and returns at L80.
  // B: rel = 5000 + 0.25*40 - 100 = 4910. A: rel = 5000 + 3 - 100 = 4903.
  std::vector<double> const peakTimes{4910., 4903.};
  std::vector<double> const amplitudes{50., 40.};
  BOOST_TEST(peakTimesOf(hits) == peakTimes, boost::test_tools::per_element());
  BOOST_TEST(amplitudesOf(hits) == amplitudes, boost::test_tools::per_element());
}

BOOST_AUTO_TEST_CASE(waveform_channel_reaches_pulse_algorithm)
{
  Reco reco;
  auto const clocks = makeClocks();
  TestCalibrator const calibrator{true};

  auto const hits = opdet::FindWaveformHits({1.f, false, false},
                                            makeWaveform(5000., 5, kNoPulse),
                                            clocks,
                                            calibrator,
                                            reco.manager,
                                            reco.pulses);

  // L49 passes the channel to the manager, which sets it on the algorithm before running it
  // (PulseRecoManager.cxx L85-L87). With no pulse the loop at L56 has no passes.
  // No geometry is consulted for a single waveform.
  std::vector<int> const channelsSeen{5};
  BOOST_TEST(reco.pulses.channelsSeen == channelsSeen, boost::test_tools::per_element());
  BOOST_TEST(hits.empty());
}

BOOST_AUTO_TEST_CASE(waveform_frame_comes_from_time_stamp_not_peak_time)
{
  Reco reco;
  auto const clocks = makeClocks();
  TestCalibrator const calibrator{true};

  auto const hits = opdet::FindWaveformHits({1.f, false, false},
                                            makeWaveform(4799., 5, kPulseA),
                                            clocks,
                                            calibrator,
                                            reco.manager,
                                            reco.pulses);

  // L97 uses timeStamp: int(4799/1600 = 2.999...) = 2, although the peak is at
  // 4799 + 3 = 4802 us, in frame 3. rel = 4802 - 100 = 4702; start = 4799 + 2 - 100 = 4701.
  BOOST_TEST_REQUIRE(hits.size() == 1u);
  checkHit(hits[0], {5, 4702., 4802., 4701., 1., 2, 3., 120., 40., 5030.});
}

BOOST_AUTO_TEST_CASE(waveform_time_stamp_keeps_double_precision)
{
  Reco reco;
  auto const clocks = makeClocks();
  TestCalibrator const calibrator{true};

  // 2^24 + 1 has no exact float representation.
  auto const hits = opdet::FindWaveformHits({1.f, false, false},
                                            makeWaveform(16777217., 5, kPulseA),
                                            clocks,
                                            calibrator,
                                            reco.manager,
                                            reco.pulses);

  // L54 keeps a double. abs = 16777217 + 3 = 16777220; rel = abs - 100 = 16777120;
  // start = 16777217 + 2 - 100 = 16777119; frame = int(10485.76...) = 10485.
  BOOST_TEST_REQUIRE(hits.size() == 1u);
  checkHit(hits[0], {5, 16777120., 16777220., 16777119., 1., 10485, 3., 120., 40., 5030.});
}

BOOST_AUTO_TEST_CASE(waveform_negative_frame_wraps_issue18)
{
  Reco reco;
  auto const clocks = makeClocks();
  TestCalibrator const calibrator{true};

  auto const hits = opdet::FindWaveformHits({1.f, false, false},
                                            makeWaveform(-5000., 5, kPulseA),
                                            clocks,
                                            calibrator,
                                            reco.manager,
                                            reco.pulses);

  // L97 frame = int(-3.125) = -3, stored by L107-L117 in an unsigned short: 65536 - 3.
  // abs = -5000 + 3 = -4997; rel = -5097; start = -5000 + 2 - 100 = -5098.
  BOOST_TEST_REQUIRE(hits.size() == 1u);
  checkHit(hits[0], {5, -5097., -4997., -5098., 1., 65533, 3., 120., 40., 5030.});
}

//==============================================================================
// FindOpHits (needs the geometry fixture)
//==============================================================================

BOOST_AUTO_TEST_CASE(ophits_follow_waveform_order_then_pulse_order)
{
  Reco reco;
  Waveforms const waveforms{makeWaveform(8000., 7, kPulsesBA),
                            makeWaveform(5000., 3, kPulseA),
                            makeWaveform(6000., 7, kPulseC)};

  auto const hits = findOpHits(reco, waveforms);

  // L40 loops over the waveforms as given; L56-L65 appends each one's pulses. Nothing sorts.
  // rel = time stamp + 0.25*t_max - 100: 7910, 7903, 4903, 5905.
  // PE = area/4 + 1000*channel: 7050, 7030, 3030, 7020.
  std::vector<int> const channels{7, 7, 3, 7};
  std::vector<double> const peakTimes{7910., 7903., 4903., 5905.};
  std::vector<double> const pes{7050., 7030., 3030., 7020.};
  BOOST_TEST(channelsOf(hits) == channels, boost::test_tools::per_element());
  BOOST_TEST(peakTimesOf(hits) == peakTimes, boost::test_tools::per_element());
  BOOST_TEST(pesOf(hits) == pes, boost::test_tools::per_element());
}

BOOST_AUTO_TEST_CASE(ophits_skip_unknown_channels_and_continue)
{
  Reco reco;
  Waveforms const waveforms{makeWaveform(1000., 4, kPulseA),
                            makeWaveform(2000., 3, kPulseA),
                            makeWaveform(3000., 500, kPulseA),
                            makeWaveform(4000., 7, kPulseA),
                            makeWaveform(5000., 4, kPulseA)};

  auto const hits = findOpHits(reco, waveforms);

  // L43-L47: an invalid channel logs and takes `continue`, before Reconstruct() at L49.
  // Channels 3 and 7 are valid: rel = 2000 + 3 - 100 = 1903 and 4000 + 3 - 100 = 3903.
  std::vector<int> const channels{3, 7};
  std::vector<double> const peakTimes{1903., 3903.};
  BOOST_TEST(channelsOf(hits) == channels, boost::test_tools::per_element());
  BOOST_TEST(peakTimesOf(hits) == peakTimes, boost::test_tools::per_element());
  BOOST_TEST(reco.pulses.channelsSeen == channels, boost::test_tools::per_element());
}

BOOST_AUTO_TEST_CASE(ophits_only_unknown_channels_give_nothing)
{
  Reco reco;
  Waveforms const waveforms{makeWaveform(1000., 4, kPulseA), makeWaveform(2000., 500, kPulseA)};

  // L43-L47 on every pass: the pulse algorithm never runs.
  BOOST_TEST(findOpHits(reco, waveforms).empty());
  BOOST_TEST(reco.pulses.channelsSeen.empty());
}

BOOST_AUTO_TEST_CASE(ophits_do_not_carry_pulses_to_the_next_waveform)
{
  Reco reco;
  Waveforms const waveforms{makeWaveform(1000., 3, kPulsesBA),
                            makeWaveform(2000., 3, kNoPulse),
                            makeWaveform(3000., 3, kPulseA),
                            makeWaveform(4000., 3, kNoPulse)};

  auto const hits = findOpHits(reco, waveforms);

  // PulseRecoManager.cxx L84 resets the algorithm before each waveform, so GetPulses() (L52)
  // holds only the current one. rel: 1000+10-100 = 910, 1000+3-100 = 903, 3000+3-100 = 2903.
  std::vector<double> const peakTimes{910., 903., 2903.};
  BOOST_TEST(peakTimesOf(hits) == peakTimes, boost::test_tools::per_element());
}

BOOST_AUTO_TEST_CASE(ophits_failed_pedestal_silently_gives_no_hits_quirk)
{
  Reco reco;
  Waveforms const waveforms{makeWaveform(1000., 3, kPulseA),
                            makeWaveform(2000., 7, kBadPedestal),
                            makeWaveform(3000., 12, kPulseA)};

  auto const hits = findOpHits(reco, waveforms);

  // PulseRecoManager.cxx L58-L60: the pedestal fails, so after Reset() (L84) the `&&` at L87
  // does not run the pulse algorithm. OpHitAlg L49 ignores the status and reads no pulses.
  std::vector<int> const channels{3, 12};
  BOOST_TEST(channelsOf(hits) == channels, boost::test_tools::per_element());
  BOOST_TEST(reco.pulses.channelsSeen == channels, boost::test_tools::per_element());
}

BOOST_AUTO_TEST_CASE(ophits_apply_settings_and_calibrator)
{
  Reco reco;
  Waveforms const waveforms{makeWaveform(5000., 12, kPulsesBA)};

  auto const hits = findOpHits(reco, waveforms, {45.f, true, true}, false);

  // L80 drops A (peak 40 < 45). B: L83 abs = 5000 + 0.25*36 = 5009, L88 rel = 5009,
  // L89 abs = 5109, L84 start = 5009, rise = 1, frame = 3, width = (48-36)*0.25 = 3,
  // L103 PE = peak 50/4 + 1000*12 = 12012.5.
  BOOST_TEST_REQUIRE(hits.size() == 1u);
  checkHit(hits[0], {12, 5009., 5109., 5009., 1., 3, 3., 200., 50., 12012.5});
}

BOOST_AUTO_TEST_CASE(ophits_empty_input_gives_nothing)
{
  Reco reco;

  // L40: the loop has no passes.
  BOOST_TEST(findOpHits(reco, Waveforms{}).empty());
  BOOST_TEST(reco.pulses.channelsSeen.empty());
}
