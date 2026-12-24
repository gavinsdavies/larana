// Characterization tests of pid::Chi2PIDAlg.
//
// They pin what the code does today, including behaviour that looks wrong; they do not judge
// the physics. "Original Lnnn" is a line of larana v11_00_03
// larana/ParticleIdentification/Chi2PIDAlg.cxx, before the algorithm was separated from art.
//
// Numbers used below:
//  - The templates have 5 bins of width 10, from 0 to 50 unless a test says otherwise.
//  - A point has errdedx = (0.04231 + 0.0001783 * dedx * dedx) * dedx (original L141-142),
//    and the chi-square term is (dedx - content)^2 / (error^2 + errdedx^2) (L144-148).
//  - At a residual range of 1, pow(1, 0.42) is exactly 1, so PIDAi is exactly dedx (L95).
//
// Tolerance: scores are stored as float, computed in double. Computed values are compared
// with a relative tolerance of 1e-6, which covers the rounding to float (about 6e-8).
// Values that are exact in float are compared exactly.

#define BOOST_TEST_MODULE (Chi2ParticleID_test)
#include "boost/test/unit_test.hpp"

#include "larana/ParticleIdentification/Chi2PIDAlg.h"
#include "larcoreobj/SimpleTypesAndConstants/geo_types.h"
#include "lardataobj/AnalysisBase/Calorimetry.h"
#include "lardataobj/AnalysisBase/ParticleID.h"

#include "cetlib_except/exception.h"

#include "TProfile.h"

#include <array>
#include <bitset>
#include <cmath>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace tt = boost::test_tools;

namespace {

  geo::PlaneID const kPlane{0, 1, 2};

  // errdedx^2 for dedx = 2:  ((0.04231 + 0.0007132) * 2)^2  = 0.0860464^2
  constexpr double kVar2 = 0.00740398295296;
  // errdedx^2 for dedx = 10: ((0.04231 + 0.01783) * 10)^2   = 0.6014^2
  constexpr double kVar10 = 0.36168196;

  // Chi-squares in the order of the scores: proton, muon, kaon, pion (original L197-200).
  using FourValues = std::array<double, 4>;

  // One point with dedx = 2 on the standard contents and errors (see setStandard).
  FourValues const kStandardAt2{4. / (0.25 + kVar2),    // proton: (2 - 4)^2,   0.5^2
                                1. / (0.0625 + kVar2),  // muon:   (2 - 3)^2,   0.25^2
                                0.25 / (1. + kVar2),    // kaon:   (2 - 2.5)^2, 1^2
                                0.25 / (4. + kVar2)};   // pion:   (2 - 1.5)^2, 2^2

  //----------------------------------------------------------------------------
  // Calorimetry objects. The algorithm reads dEdx(), ResidualRange(), DeadWireResRC()
  // (copied, never used) and PlaneID().

  struct Point {
    float dedx;
    float range;
  };

  anab::Calorimetry makeRawCalo(std::vector<float> const& dedx,
                                std::vector<float> const& range,
                                geo::PlaneID const& plane = kPlane,
                                std::vector<float> const& deadwire = {})
  {
    // dQdx gets the size of dEdx because the constructor indexes it with dEdx's size.
    return anab::Calorimetry(0.f, dedx, dedx, range, deadwire, 0.f, 0.3f, plane);
  }

  // Puts the given points between a first and a last point that the algorithm must skip
  // (original L92). Both would change the PIDA values if they were used.
  anab::Calorimetry makeCalo(std::vector<Point> const& points, geo::PlaneID const& plane = kPlane)
  {
    std::vector<float> dedx{500.f};
    std::vector<float> range{1.f};
    for (auto const& point : points) {
      dedx.push_back(point.dedx);
      range.push_back(point.range);
    }
    dedx.push_back(700.f);
    range.push_back(1.f);
    return makeRawCalo(dedx, range, plane);
  }

  //----------------------------------------------------------------------------
  // Templates. Error option "s" makes GetBinError the spread of the filled values, so a bin
  // filled with (c - e) and (c + e) has content c and error e
  // (ROOT 6.30 TProfile::GetBinContent and TProfileHelper::GetBinError).
  // A bin that is never filled has content 0 and error 0.

  std::unique_ptr<TProfile> makeProfile(char const* name, double xlow)
  {
    auto profile = std::make_unique<TProfile>(name, name, 5, xlow, xlow + 50., "s");
    profile->SetDirectory(nullptr);
    return profile;
  }

  struct Bin {
    double content;
    double error;
  };

  // Bin 0 is the underflow and bin 6 the overflow. Set each bin only once.
  void setBin(TProfile& profile, int bin, Bin const& value)
  {
    double const x = profile.GetXaxis()->GetBinCenter(bin);
    profile.Fill(x, value.content - value.error);
    profile.Fill(x, value.content + value.error);
  }

  struct Templates {
    std::unique_ptr<TProfile> pro;
    std::unique_ptr<TProfile> ka;
    std::unique_ptr<TProfile> pi;
    std::unique_ptr<TProfile> mu;

    explicit Templates(double xlow = 0.)
      : pro{makeProfile("pro", xlow)}
      , ka{makeProfile("ka", xlow)}
      , pi{makeProfile("pi", xlow)}
      , mu{makeProfile("mu", xlow)}
    {}

    pid::Chi2PIDTemplates get() const { return {pro.get(), ka.get(), pi.get(), mu.get()}; }
  };

  // Arguments are in the order of the scores: proton, muon, kaon, pion.
  void setSpecies(Templates& t,
                  int bin,
                  Bin const& proton,
                  Bin const& muon,
                  Bin const& kaon,
                  Bin const& pion)
  {
    setBin(*t.pro, bin, proton);
    setBin(*t.mu, bin, muon);
    setBin(*t.ka, bin, kaon);
    setBin(*t.pi, bin, pion);
  }

  void setStandardBin(Templates& t, int bin)
  {
    setSpecies(t, bin, {4., 0.5}, {3., 0.25}, {2.5, 1.}, {1.5, 2.});
  }

  void setStandard(Templates& t)
  {
    for (int bin = 1; bin <= 5; ++bin)
      setStandardBin(t, bin);
  }

  //----------------------------------------------------------------------------
  pid::Chi2PIDAlg makeAlg(bool useMedian, std::optional<double> maximumPIDA = std::nullopt)
  {
    return pid::Chi2PIDAlg{pid::Chi2PIDConfig{useMedian, maximumPIDA}};
  }

  // Checks the first four scores (original L165-200).
  void checkChi2(std::vector<anab::sParticleIDAlgScores> const& scores,
                 FourValues const& expected,
                 int ndf)
  {
    BOOST_TEST_REQUIRE(scores.size() >= 4u);
    std::array<int, 4> const pdg{2212, 13, 321, 211};
    for (std::size_t i = 0; i < 4; ++i) {
      BOOST_TEST_CONTEXT("score " << i)
      {
        BOOST_TEST(scores[i].fAlgName == "Chi2");
        BOOST_TEST(scores[i].fVariableType == anab::kGOF);
        BOOST_TEST(scores[i].fTrackDir == anab::kForward);
        BOOST_TEST(scores[i].fAssumedPdg == pdg[i]);
        BOOST_TEST(scores[i].fNdf == ndf);
        BOOST_TEST(scores[i].fPlaneMask == std::bitset<8>(4)); // kPlane is plane 2
        BOOST_TEST(static_cast<double>(scores[i].fValue) == expected[i], tt::tolerance(1e-6));
      }
    }
  }

  // Checks everything in a PIDA score but its value (original L206-221).
  void checkPida(anab::sParticleIDAlgScores const& score, std::string const& name, int ndf)
  {
    BOOST_TEST(score.fAlgName == name);
    BOOST_TEST(score.fVariableType == anab::kPIDA);
    BOOST_TEST(score.fTrackDir == anab::kForward);
    BOOST_TEST(score.fAssumedPdg == 0); // never set: the constructor default
    BOOST_TEST(score.fNdf == ndf);
    BOOST_TEST(score.fPlaneMask == std::bitset<8>(4));
  }

  bool fromChi2PIDAlg(cet::exception const& e)
  {
    return e.category() == "Chi2PIDAlg";
  }
}

//------------------------------------------------------------------------------
// The test profiles themselves

BOOST_AUTO_TEST_CASE(test_profiles_hold_the_chosen_values)
{
  Templates t;
  setBin(*t.pro, 2, {4., 0.5});
  setBin(*t.pro, 3, {0., 0.25});
  setBin(*t.pro, 4, {3., 0.});
  BOOST_TEST(t.pro->GetNbinsX() == 5);
  BOOST_TEST(t.pro->GetBinContent(2) == 4.);
  BOOST_TEST(t.pro->GetBinError(2) == 0.5);
  BOOST_TEST(t.pro->GetBinContent(3) == 0.);
  BOOST_TEST(t.pro->GetBinError(3) == 0.25);
  BOOST_TEST(t.pro->GetBinContent(4) == 3.);
  BOOST_TEST(t.pro->GetBinError(4) == 0.);
  BOOST_TEST(t.pro->GetBinContent(1) == 0.);
  BOOST_TEST(t.pro->GetBinError(1) == 0.);
}

//------------------------------------------------------------------------------
// Scores, their order and the chi-square

BOOST_AUTO_TEST_CASE(scores_are_proton_muon_kaon_pion_then_pida)
{
  // One used point (2, 1): bin 1 (L101), chi-squares against the standard values, then
  // PIDAi = 2 * pow(1, 0.42) = 2 (L95). Push order L197-200, then L212.
  Templates t;
  setStandard(t);
  auto const calo = makeCalo({{2.f, 1.f}});
  auto const result = makeAlg(true).DoParticleID({&calo}, t.get());
  auto const& scores = result.ParticleIDAlgScores();

  BOOST_TEST(result.PlaneID() == kPlane); // L74, L226
  BOOST_TEST_REQUIRE(scores.size() == 5u);
  checkChi2(scores, kStandardAt2, 1);
  checkPida(scores[4], "PIDA_median", 1);
  BOOST_TEST(scores[4].fValue == 2.f);
}

BOOST_AUTO_TEST_CASE(chi2_is_the_mean_over_points_each_in_its_own_bin)
{
  // Points (2, 35) and (10, 45): bins 4 and 5 (L101). Both ranges are >= 30, so there is
  // no PIDA (L94, L204). Value = (term1 + term2) / 2 (L145-151, L171).
  // At dedx = 10 against bin 5, the numerators are (10-12)^2 = 4, (10-11)^2 = 1,
  // (10-10.5)^2 = 0.25 and (10-9.5)^2 = 0.25, with the same errors as bin 4.
  Templates t;
  setStandardBin(t, 4);
  setSpecies(t, 5, {12., 0.5}, {11., 0.25}, {10.5, 1.}, {9.5, 2.});
  auto const calo = makeCalo({{2.f, 35.f}, {10.f, 45.f}});
  auto const result = makeAlg(true).DoParticleID({&calo}, t.get());
  auto const& scores = result.ParticleIDAlgScores();

  FourValues const expected{(4. / (0.25 + kVar2) + 4. / (0.25 + kVar10)) / 2.,
                            (1. / (0.0625 + kVar2) + 1. / (0.0625 + kVar10)) / 2.,
                            (0.25 / (1. + kVar2) + 0.25 / (1. + kVar10)) / 2.,
                            (0.25 / (4. + kVar2) + 0.25 / (4. + kVar10)) / 2.};
  BOOST_TEST_REQUIRE(scores.size() == 4u);
  checkChi2(scores, expected, 2);
}

BOOST_AUTO_TEST_CASE(bin_number_comes_from_the_proton_template_issue7)
{
  // Range 15 is bin 2 of the proton axis [0, 50] (L101). The kaon axis here is [10, 60],
  // where 15 would be bin 1. The kaon is still read at bin 2 (L108, L128).
  Templates t;
  t.ka = makeProfile("ka_shifted", 10.);
  setStandardBin(t, 2);      // kaon bin 2 = (2.5, 1)
  setBin(*t.ka, 1, {7., 1.}); // would give (2 - 7)^2 = 25
  auto const calo = makeCalo({{2.f, 15.f}});
  auto const result = makeAlg(true).DoParticleID({&calo}, t.get());

  checkChi2(result.ParticleIDAlgScores(), kStandardAt2, 1);
}

//------------------------------------------------------------------------------
// PIDA options

BOOST_AUTO_TEST_CASE(pida_median_of_an_odd_number_of_points)
{
  // PIDAi = 7, 2, 3 (L95-98). Median = 3 (L209); the mean would be 4.
  Templates t;
  setStandard(t);
  auto const calo = makeCalo({{7.f, 1.f}, {2.f, 1.f}, {3.f, 1.f}});
  auto const result = makeAlg(true).DoParticleID({&calo}, t.get());
  auto const& scores = result.ParticleIDAlgScores();

  BOOST_TEST_REQUIRE(scores.size() == 5u);
  BOOST_TEST(scores[0].fNdf == 3);
  checkPida(scores[4], "PIDA_median", 3);
  BOOST_TEST(scores[4].fValue == 3.f);
}

BOOST_AUTO_TEST_CASE(pida_median_of_an_even_number_averages_the_middle_two)
{
  // PIDAi = 8, 2, 3, 5: sorted 2, 3, 5, 8. TMath::Median gives 0.5 * (3 + 5) = 4 (L209);
  // the mean would be 4.5.
  Templates t;
  setStandard(t);
  auto const calo = makeCalo({{8.f, 1.f}, {2.f, 1.f}, {3.f, 1.f}, {5.f, 1.f}});
  auto const result = makeAlg(true).DoParticleID({&calo}, t.get());
  auto const& scores = result.ParticleIDAlgScores();

  BOOST_TEST_REQUIRE(scores.size() == 5u);
  checkPida(scores[4], "PIDA_median", 4);
  BOOST_TEST(scores[4].fValue == 4.f);
}

BOOST_AUTO_TEST_CASE(pida_mean_when_the_median_is_off)
{
  // PIDAi = 7, 2, 3. PIDA / used_trkres = 12 / 3 = 4 (L97, L218); the median would be 3.
  Templates t;
  setStandard(t);
  auto const calo = makeCalo({{7.f, 1.f}, {2.f, 1.f}, {3.f, 1.f}});
  auto const result = makeAlg(false).DoParticleID({&calo}, t.get());
  auto const& scores = result.ParticleIDAlgScores();

  BOOST_TEST_REQUIRE(scores.size() == 5u);
  checkPida(scores[4], "PIDA_mean", 3);
  BOOST_TEST(scores[4].fValue == 4.f);
}

BOOST_AUTO_TEST_CASE(pida_is_dedx_times_range_to_the_power_0_42)
{
  // PIDAi = 2 * pow(10, 0.42) = 2 * 2.630267991895382 (L95).
  Templates t;
  setStandard(t);
  auto const calo = makeCalo({{2.f, 10.f}});
  auto const result = makeAlg(true).DoParticleID({&calo}, t.get());
  auto const& scores = result.ParticleIDAlgScores();

  BOOST_TEST_REQUIRE(scores.size() == 5u);
  BOOST_TEST(static_cast<double>(scores[4].fValue) == 5.260535983790764, tt::tolerance(1e-6));
}

BOOST_AUTO_TEST_CASE(residual_range_of_exactly_30_is_not_in_pida)
{
  // L94 is "< 30". The point at 30 (bin 4) still enters the chi-squares (L101-151), so
  // the chi-square has 2 points and PIDA has 1, from the point (3, 1).
  Templates t;
  setStandard(t);
  auto const calo = makeCalo({{2.f, 30.f}, {3.f, 1.f}});
  auto const result = makeAlg(false).DoParticleID({&calo}, t.get());
  auto const& scores = result.ParticleIDAlgScores();

  BOOST_TEST_REQUIRE(scores.size() == 5u);
  BOOST_TEST(scores[0].fNdf == 2);
  checkPida(scores[4], "PIDA_mean", 1);
  BOOST_TEST(scores[4].fValue == 3.f);
}

//------------------------------------------------------------------------------
// MaximumPIDA

BOOST_AUTO_TEST_CASE(point_above_maximum_pida_is_left_out_of_chi2_too_issue1)
{
  // MaximumPIDA = 5. The point (8, 1) has PIDAi = 8 and hits "continue" (L96), so it is
  // in neither PIDA nor the chi-squares. Only (2, 1) is left.
  Templates t;
  setStandard(t);
  auto const calo = makeCalo({{2.f, 1.f}, {8.f, 1.f}});
  auto const result = makeAlg(true, 5.).DoParticleID({&calo}, t.get());
  auto const& scores = result.ParticleIDAlgScores();

  BOOST_TEST_REQUIRE(scores.size() == 5u);
  checkChi2(scores, kStandardAt2, 1);
  checkPida(scores[4], "PIDA_median", 1);
  BOOST_TEST(scores[4].fValue == 2.f);
}

BOOST_AUTO_TEST_CASE(point_equal_to_maximum_pida_is_kept)
{
  // L96 is "> *fMaximumPIDA", and PIDAi = 5 is not greater than 5.
  Templates t;
  setStandard(t);
  auto const calo = makeCalo({{5.f, 1.f}});
  auto const result = makeAlg(true, 5.).DoParticleID({&calo}, t.get());
  auto const& scores = result.ParticleIDAlgScores();

  BOOST_TEST_REQUIRE(scores.size() == 5u);
  BOOST_TEST(scores[0].fNdf == 1);
  BOOST_TEST(scores[4].fValue == 5.f);
}

BOOST_AUTO_TEST_CASE(maximum_pida_does_not_apply_at_30_cm_and_beyond)
{
  // The cut at L96 is inside "if (trkres[i] < 30)". At range 35, 8 * pow(35, 0.42) is far
  // above 5, but the point stays in the chi-squares.
  Templates t;
  setStandard(t);
  auto const calo = makeCalo({{8.f, 35.f}});
  auto const result = makeAlg(true, 5.).DoParticleID({&calo}, t.get());
  auto const& scores = result.ParticleIDAlgScores();

  BOOST_TEST_REQUIRE(scores.size() == 4u);
  BOOST_TEST(scores[0].fNdf == 1);
}

BOOST_AUTO_TEST_CASE(maximum_pida_removing_every_point_gives_no_scores)
{
  // Both points hit "continue" at L96: npt = 0 (L163), used_trkres = 0 (L204).
  Templates t;
  setStandard(t);
  auto const calo = makeCalo({{8.f, 1.f}, {9.f, 1.f}});
  auto const result = makeAlg(true, 5.).DoParticleID({&calo}, t.get());

  BOOST_TEST(result.ParticleIDAlgScores().empty());
  BOOST_TEST(result.PlaneID() == kPlane);
}

//------------------------------------------------------------------------------
// Which points are used

BOOST_AUTO_TEST_CASE(dedx_above_1000_is_skipped_and_1000_is_kept)
{
  // L93 is "> 1000". 1000.5 is skipped before PIDA and the chi-squares; 1000 is used.
  Templates t;
  setStandard(t);
  auto const calo = makeCalo({{1000.f, 1.f}, {1000.5f, 1.f}});
  auto const result = makeAlg(false).DoParticleID({&calo}, t.get());
  auto const& scores = result.ParticleIDAlgScores();

  BOOST_TEST_REQUIRE(scores.size() == 5u);
  BOOST_TEST(scores[0].fNdf == 1);
  checkPida(scores[4], "PIDA_mean", 1);
  BOOST_TEST(scores[4].fValue == 1000.f);
}

BOOST_AUTO_TEST_CASE(first_and_last_points_are_ignored)
{
  // Three points: only index 1 passes L92.
  Templates t;
  setStandard(t);
  auto const calo = makeRawCalo({500.f, 2.f, 700.f}, {1.f, 1.f, 1.f});
  auto const result = makeAlg(false).DoParticleID({&calo}, t.get());
  auto const& scores = result.ParticleIDAlgScores();

  BOOST_TEST_REQUIRE(scores.size() == 5u);
  checkChi2(scores, kStandardAt2, 1);
  BOOST_TEST(scores[4].fValue == 2.f);
}

BOOST_AUTO_TEST_CASE(zero_one_or_two_points_give_no_scores)
{
  // 0 points: the loop at L90 does not run. 1 or 2 points: every index is first or last
  // (L92). No scores, but the plane is still set (L73-74, L226).
  Templates t;
  setStandard(t);
  auto const alg = makeAlg(true);

  for (std::size_t n = 0; n < 3; ++n) {
    BOOST_TEST_CONTEXT(n << " points")
    {
      auto const calo = makeRawCalo(std::vector<float>(n, 2.f), std::vector<float>(n, 1.f));
      auto const result = alg.DoParticleID({&calo}, t.get());
      BOOST_TEST(result.ParticleIDAlgScores().empty());
      BOOST_TEST(result.PlaneID() == kPlane);
    }
  }
}

BOOST_AUTO_TEST_CASE(point_below_the_template_axis_counts_for_pida_only)
{
  // The templates start at 10, so range 1 is the underflow bin 0. PIDA is accumulated at
  // L94-100, before the bin check at L102, which rejects the point.
  Templates t{10.};
  setStandardBin(t, 1);
  auto const calo = makeCalo({{2.f, 1.f}});
  auto const result = makeAlg(true).DoParticleID({&calo}, t.get());
  auto const& scores = result.ParticleIDAlgScores();

  BOOST_TEST_REQUIRE(scores.size() == 1u);
  checkPida(scores[0], "PIDA_median", 1);
  BOOST_TEST(scores[0].fValue == 2.f);
}

BOOST_AUTO_TEST_CASE(axis_low_edge_is_inside_and_high_edge_is_outside)
{
  // FindBin(0) is bin 1; FindBin(50) is the overflow bin 6, rejected at L102. Range 50 is
  // also not below 30. The point at 0 gives PIDAi = 2 * pow(0, 0.42) = 0.
  Templates t;
  setStandard(t);
  auto const calo = makeCalo({{2.f, 0.f}, {2.f, 50.f}});
  auto const result = makeAlg(false).DoParticleID({&calo}, t.get());
  auto const& scores = result.ParticleIDAlgScores();

  BOOST_TEST_REQUIRE(scores.size() == 5u);
  checkChi2(scores, kStandardAt2, 1);
  checkPida(scores[4], "PIDA_mean", 1);
  BOOST_TEST(scores[4].fValue == 0.f);
}

BOOST_AUTO_TEST_CASE(extra_residual_ranges_are_ignored_issue4)
{
  // The loop runs over dE/dx (L90), so extra residual ranges are never read. The third
  // dE/dx point stays the last one (L92). The opposite case is undefined behaviour and
  // is not tested.
  Templates t;
  setStandard(t);
  auto calo = makeRawCalo({500.f, 2.f, 700.f}, {1.f, 1.f, 1.f});
  calo.fResidualRange.push_back(1.f);
  calo.fResidualRange.push_back(1.f);
  auto const result = makeAlg(false).DoParticleID({&calo}, t.get());
  auto const& scores = result.ParticleIDAlgScores();

  BOOST_TEST_REQUIRE(scores.size() == 5u);
  checkChi2(scores, kStandardAt2, 1);
  checkPida(scores[4], "PIDA_mean", 1);
  BOOST_TEST(scores[4].fValue == 2.f);
}

BOOST_AUTO_TEST_CASE(dead_wire_ranges_are_ignored_issue8)
{
  // DeadWireResRC is copied at L86 and never read.
  Templates t;
  setStandard(t);
  auto const calo = makeRawCalo({500.f, 2.f, 700.f}, {1.f, 1.f, 1.f}, kPlane, {9.f, 8.f});
  auto const result = makeAlg(false).DoParticleID({&calo}, t.get());
  auto const& scores = result.ParticleIDAlgScores();

  BOOST_TEST_REQUIRE(scores.size() == 5u);
  checkChi2(scores, kStandardAt2, 1);
  BOOST_TEST(scores[4].fValue == 2.f);
}

//------------------------------------------------------------------------------
// Neighbouring-bin averages (original L104-139)

BOOST_AUTO_TEST_CASE(empty_bin_takes_the_average_of_its_neighbours)
{
  // Bin 2 is empty in all four templates. Bins 1 and 3 average to the standard contents
  // and errors, so the result is the standard one.
  Templates t;
  setSpecies(t, 1, {3., 0.25}, {2.5, 0.125}, {2., 0.5}, {1., 1.5});
  setSpecies(t, 3, {5., 0.75}, {3.5, 0.375}, {3., 1.5}, {2., 2.5});
  auto const calo = makeCalo({{2.f, 15.f}});
  auto const result = makeAlg(true).DoParticleID({&calo}, t.get());

  checkChi2(result.ParticleIDAlgScores(), kStandardAt2, 1);
}

BOOST_AUTO_TEST_CASE(content_and_error_fall_back_independently)
{
  // Proton and kaon: bin 2 has a content but no error, so only the error is averaged.
  // Muon and pion: bin 2 has an error but content 0, so only the content is averaged.
  // Any other choice changes a value.
  Templates t;
  setSpecies(t, 1, {7., 0.25}, {2.5, 1.}, {7., 0.5}, {1., 5.});
  setSpecies(t, 2, {4., 0.}, {0., 0.25}, {2.5, 0.}, {0., 2.});
  setSpecies(t, 3, {9., 0.75}, {3.5, 3.}, {9., 1.5}, {2., 7.});
  auto const calo = makeCalo({{2.f, 15.f}});
  auto const result = makeAlg(true).DoParticleID({&calo}, t.get());

  checkChi2(result.ParticleIDAlgScores(), kStandardAt2, 1);
}

BOOST_AUTO_TEST_CASE(fallback_threshold_is_1e_6)
{
  // 2^-21 (about 4.8e-7) is below 1e-6 and is replaced; 2^-19 (about 1.9e-6) is kept.
  //  proton: content 2^-21 -> (5 + 7) / 2 = 6;      error 0     -> (0.25 + 0.75) / 2 = 0.5
  //  muon:   content 2^-19 kept;                    error 0     -> (0.125 + 0.375) / 2 = 0.25
  //  kaon:   content 0     -> (2 + 3) / 2 = 2.5;    error 2^-21 -> (0.5 + 1.5) / 2 = 1
  //  pion:   content 0     -> (1 + 2) / 2 = 1.5;    error 2^-19 kept
  double const below = std::ldexp(1., -21);
  double const above = std::ldexp(1., -19);
  Templates t;
  setSpecies(t, 1, {5., 0.25}, {2.5, 0.125}, {2., 0.5}, {1., 1.5});
  setSpecies(t, 2, {below, 0.}, {above, 0.}, {0., below}, {0., above});
  setSpecies(t, 3, {7., 0.75}, {3.5, 0.375}, {3., 1.5}, {2., 2.5});
  auto const calo = makeCalo({{2.f, 15.f}});
  auto const result = makeAlg(true).DoParticleID({&calo}, t.get());

  FourValues const expected{16. / (0.25 + kVar2),
                            (2. - above) * (2. - above) / (0.0625 + kVar2),
                            0.25 / (1. + kVar2),
                            0.25 / (above * above + kVar2)};
  checkChi2(result.ParticleIDAlgScores(), expected, 1);
}

BOOST_AUTO_TEST_CASE(one_empty_neighbour_halves_the_average_quirk)
{
  // Bins 1 and 2 are empty, so the average for bin 2 is (0 + bin 3) / 2. Bin 3 holds twice
  // the standard values.
  Templates t;
  setSpecies(t, 3, {8., 1.}, {6., 0.5}, {5., 2.}, {3., 4.});
  auto const calo = makeCalo({{2.f, 15.f}});
  auto const result = makeAlg(true).DoParticleID({&calo}, t.get());

  checkChi2(result.ParticleIDAlgScores(), kStandardAt2, 1);
}

BOOST_AUTO_TEST_CASE(empty_first_bin_averages_in_the_underflow_bin_quirk)
{
  // Range 5 is bin 1, which is empty. "bin - 1" is the underflow bin 0 (L106, L126).
  Templates t;
  setSpecies(t, 0, {3., 0.25}, {2.5, 0.125}, {2., 0.5}, {1., 1.5});
  setSpecies(t, 2, {5., 0.75}, {3.5, 0.375}, {3., 1.5}, {2., 2.5});
  auto const calo = makeCalo({{2.f, 5.f}});
  auto const result = makeAlg(true).DoParticleID({&calo}, t.get());

  checkChi2(result.ParticleIDAlgScores(), kStandardAt2, 1);
}

BOOST_AUTO_TEST_CASE(empty_last_bin_averages_in_the_overflow_bin_quirk)
{
  // Range 45 is bin 5, which is empty. "bin + 1" is the overflow bin 6 (L106, L126).
  Templates t;
  setSpecies(t, 4, {3., 0.25}, {2.5, 0.125}, {2., 0.5}, {1., 1.5});
  setSpecies(t, 6, {5., 0.75}, {3.5, 0.375}, {3., 1.5}, {2., 2.5});
  auto const calo = makeCalo({{2.f, 45.f}});
  auto const result = makeAlg(true).DoParticleID({&calo}, t.get());

  checkChi2(result.ParticleIDAlgScores(), kStandardAt2, 1);
}

BOOST_AUTO_TEST_CASE(empty_bin_and_neighbours_still_count_with_zero_template_quirk)
{
  // Content and error are 0 even after the average, so the term is dedx^2 / errdedx^2
  // and the point is counted (L145-151).
  Templates t;
  auto const calo = makeCalo({{2.f, 15.f}});
  auto const result = makeAlg(true).DoParticleID({&calo}, t.get());

  FourValues const expected{4. / kVar2, 4. / kVar2, 4. / kVar2, 4. / kVar2};
  checkChi2(result.ParticleIDAlgScores(), expected, 1);
}

//------------------------------------------------------------------------------
// Non-finite values

BOOST_AUTO_TEST_CASE(negative_residual_range_makes_mean_pida_nan_issue6)
{
  // pow(-1, 0.42) is NaN (L95) and is added to the sum (L97). The point is in the
  // underflow bin, so the chi-squares use (2, 1) only.
  Templates t;
  setStandard(t);
  auto const calo = makeCalo({{2.f, 1.f}, {2.f, -1.f}});
  auto const result = makeAlg(false).DoParticleID({&calo}, t.get());
  auto const& scores = result.ParticleIDAlgScores();

  BOOST_TEST_REQUIRE(scores.size() == 5u);
  checkChi2(scores, kStandardAt2, 1);
  checkPida(scores[4], "PIDA_mean", 2);
  BOOST_TEST(std::isnan(scores[4].fValue));
}

BOOST_AUTO_TEST_CASE(negative_residual_range_alone_gives_nan_median_pida_issue6)
{
  // One point only: the median of one NaN is that NaN (L209). No chi-square scores.
  Templates t;
  setStandard(t);
  auto const calo = makeCalo({{2.f, -1.f}});
  auto const result = makeAlg(true).DoParticleID({&calo}, t.get());
  auto const& scores = result.ParticleIDAlgScores();

  BOOST_TEST_REQUIRE(scores.size() == 1u);
  checkPida(scores[0], "PIDA_median", 1);
  BOOST_TEST(std::isnan(scores[0].fValue));
}

BOOST_AUTO_TEST_CASE(nan_dedx_passes_the_1000_cut_issue6)
{
  // NaN > 1000 is false (L93), and so is NaN > MaximumPIDA (L96). The point is counted
  // everywhere and every value is NaN.
  Templates t;
  setStandard(t);
  auto const calo = makeCalo({{std::numeric_limits<float>::quiet_NaN(), 1.f}});
  auto const result = makeAlg(false, 5.).DoParticleID({&calo}, t.get());
  auto const& scores = result.ParticleIDAlgScores();

  BOOST_TEST_REQUIRE(scores.size() == 5u);
  for (auto const& score : scores) {
    BOOST_TEST(score.fNdf == 1);
    BOOST_TEST(std::isnan(score.fValue));
  }
}

//------------------------------------------------------------------------------
// Several calorimetry objects, and planes

BOOST_AUTO_TEST_CASE(no_calorimetry_gives_no_scores_and_an_invalid_plane)
{
  // The loop at L70 does not run; plid keeps its default (L68, L226).
  Templates t;
  auto const result = makeAlg(true).DoParticleID({}, t.get());

  BOOST_TEST(result.ParticleIDAlgScores().empty());
  BOOST_TEST(!result.PlaneID().isValid);
  BOOST_TEST(result.PlaneID().Plane == geo::PlaneID::getInvalidID());
}

BOOST_AUTO_TEST_CASE(objects_on_one_plane_append_their_scores_in_input_order)
{
  // AlgScoresVec is outside the loop (L67). npt and the chi-square sums (L77-81), PIDA and
  // vpida (L82-83) and used_trkres (L88) are inside it, so each object starts from zero.
  // First object: two points with dedx = 9, PIDA 9. Second: one point with dedx = 2, so its
  // chi-squares are the standard ones and its PIDA is 2. Anything carried over from the
  // first object changes a value or an ndf of the second. The median reads vpida (L209),
  // the mean reads PIDA (L218), so both options are run.
  Templates t;
  setStandard(t);
  auto const first = makeCalo({{9.f, 1.f}, {9.f, 1.f}});
  auto const second = makeCalo({{2.f, 1.f}});

  for (bool const useMedian : {true, false}) {
    BOOST_TEST_CONTEXT("useMedian " << useMedian)
    {
      std::string const pidaName = useMedian ? "PIDA_median" : "PIDA_mean";
      auto const result = makeAlg(useMedian).DoParticleID({&first, &second}, t.get());
      auto const& scores = result.ParticleIDAlgScores();
      BOOST_TEST_REQUIRE(scores.size() == 10u);

      // First object: scores 0 to 4.
      std::array<int, 4> const pdg{2212, 13, 321, 211};
      for (std::size_t i = 0; i < 4; ++i) {
        BOOST_TEST_CONTEXT("score " << i)
        {
          BOOST_TEST(scores[i].fAssumedPdg == pdg[i]);
          BOOST_TEST(scores[i].fNdf == 2);
        }
      }
      checkPida(scores[4], pidaName, 2);
      BOOST_TEST(scores[4].fValue == 9.f);

      // Second object: scores 5 to 9.
      std::vector<anab::sParticleIDAlgScores> const fromSecond(scores.begin() + 5, scores.end());
      checkChi2(fromSecond, kStandardAt2, 1);
      checkPida(scores[9], pidaName, 1);
      BOOST_TEST(scores[9].fValue == 2.f);
    }
  }
}

BOOST_AUTO_TEST_CASE(objects_on_different_planes_throw)
{
  // L75-76. The check comes before the points are read, so an empty second object throws
  // too. A different TPC with the same plane number is also a mismatch.
  Templates t;
  setStandard(t);
  auto const alg = makeAlg(true);
  auto const first = makeCalo({{2.f, 1.f}});
  auto const otherPlane = makeRawCalo({}, {}, geo::PlaneID{0, 1, 1});
  auto const otherTPC = makeCalo({{2.f, 1.f}}, geo::PlaneID{0, 0, 2});
  std::vector<anab::Calorimetry const*> const planeMix{&first, &otherPlane};
  std::vector<anab::Calorimetry const*> const tpcMix{&first, &otherTPC};

  BOOST_CHECK_EXCEPTION(alg.DoParticleID(planeMix, t.get()), cet::exception, fromChi2PIDAlg);
  BOOST_CHECK_EXCEPTION(alg.DoParticleID(tpcMix, t.get()), cet::exception, fromChi2PIDAlg);
}

BOOST_AUTO_TEST_CASE(bitset_has_the_bit_of_the_plane_number)
{
  // L57: thisBitset.set(planeID.Plane). Cryostat and TPC do not matter.
  auto const alg = makeAlg(true);

  BOOST_TEST(alg.GetBitset(geo::PlaneID(0, 0, 0)) == std::bitset<8>(1));
  BOOST_TEST(alg.GetBitset(geo::PlaneID(0, 0, 1)) == std::bitset<8>(2));
  BOOST_TEST(alg.GetBitset(geo::PlaneID(1, 3, 2)) == std::bitset<8>(4));
  BOOST_TEST(alg.GetBitset(geo::PlaneID(0, 0, 7)) == std::bitset<8>(128));
}

BOOST_AUTO_TEST_CASE(plane_number_8_or_invalid_plane_throws_issue5)
{
  // std::bitset<8>::set throws std::out_of_range for a position of 8 or more (L57).
  auto const alg = makeAlg(true);
  BOOST_CHECK_THROW(alg.GetBitset(geo::PlaneID(0, 0, 8)), std::out_of_range);
  BOOST_CHECK_THROW(alg.GetBitset(geo::PlaneID{}), std::out_of_range);

  // DoParticleID only calls GetBitset when it has a score to fill (L163, L204).
  Templates t;
  setStandard(t);
  auto const withPoint = makeCalo({{2.f, 1.f}}, geo::PlaneID{});
  std::vector<anab::Calorimetry const*> const calos{&withPoint};
  BOOST_CHECK_THROW(alg.DoParticleID(calos, t.get()), std::out_of_range);

  auto const noPoint = makeRawCalo({2.f, 2.f}, {1.f, 1.f}, geo::PlaneID{});
  auto const result = alg.DoParticleID({&noPoint}, t.get());
  BOOST_TEST(result.ParticleIDAlgScores().empty());
}
