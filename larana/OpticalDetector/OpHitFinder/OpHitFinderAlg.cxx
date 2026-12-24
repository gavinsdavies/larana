// -*- mode: c++; c-basic-offset: 2; -*-

#include "larana/OpticalDetector/OpHitFinder/OpHitFinderAlg.h"

#include "larana/OpticalDetector/OpHitFinder/OpHitAlg.h" // opdet::ConstructHit()
#include "larana/OpticalDetector/OpHitFinder/PMTPulseRecoBase.h"
#include "larana/OpticalDetector/OpHitFinder/PulseRecoManager.h"
#include "larcorealg/Geometry/WireReadoutGeom.h"
#include "messagefacility/MessageLogger/MessageLogger.h" // PHLEX-TRANSITIONAL: logging

namespace opdet {

  //----------------------------------------------------------------------------
  std::vector<raw::OpDetWaveform> SelectWaveforms(
    std::vector<std::vector<raw::OpDetWaveform> const*> const& collections,
    std::set<unsigned int> const& channelMasks)
  {
    // Reserve a large enough array
    int totalsize = 0;
    for (auto const* collection : collections)
      totalsize += collection->size();

    std::vector<raw::OpDetWaveform> WaveformVector;
    WaveformVector.reserve(totalsize);

    for (auto const* collection : collections) {
      for (auto const& wf : *collection) {
        if (channelMasks.find(wf.ChannelNumber()) != channelMasks.end()) continue;
        WaveformVector.push_back(wf);
      }
    }

    return WaveformVector;
  }

  //----------------------------------------------------------------------------
  std::vector<recob::OpHit> FindWaveformHits(OpHitFinderConfig const& config,
                                             raw::OpDetWaveform const& waveform,
                                             detinfo::DetectorClocksData const& clocksData,
                                             calib::IPhotonCalibrator const& calibrator,
                                             pmtana::PulseRecoManager& pulseRecoMgr,
                                             pmtana::PMTPulseRecoBase& threshAlg)
  {
    std::vector<recob::OpHit> hitVector;

    const int channel = static_cast<int>(waveform.ChannelNumber());

    pulseRecoMgr.Reconstruct(waveform, channel);

    // Get the result
    auto const& pulses = threshAlg.GetPulses();

    const double timeStamp = waveform.TimeStamp();

    for (auto const& pulse : pulses)
      ConstructHit(config.hitThreshold,
                   channel,
                   timeStamp,
                   pulse,
                   hitVector,
                   clocksData,
                   calibrator,
                   config.useStartTime,
                   config.timeStampIsRelative);

    return hitVector;
  }

  //----------------------------------------------------------------------------
  std::vector<recob::OpHit> FindOpHits(OpHitFinderConfig const& config,
                                       std::vector<raw::OpDetWaveform> const& waveforms,
                                       geo::WireReadoutGeom const& wireReadoutGeom,
                                       detinfo::DetectorClocksData const& clocksData,
                                       calib::IPhotonCalibrator const& calibrator,
                                       pmtana::PulseRecoManager& pulseRecoMgr,
                                       pmtana::PMTPulseRecoBase& threshAlg)
  {
    std::vector<recob::OpHit> hitVector;

    for (auto const& waveform : waveforms) {
      const int channel = static_cast<int>(waveform.ChannelNumber());

      if (!wireReadoutGeom.IsValidOpChannel(channel)) {
        // PHLEX-TRANSITIONAL: logging
        mf::LogError("OpHitFinder")
          << "Error! unrecognized channel number " << channel << ". Ignoring pulse";
        continue;
      }

      auto const hits =
        FindWaveformHits(config, waveform, clocksData, calibrator, pulseRecoMgr, threshAlg);
      hitVector.insert(hitVector.end(), hits.begin(), hits.end());
    }

    return hitVector;
  }

} // namespace opdet
