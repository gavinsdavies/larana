////////////////////////////////////////////////////////////////////////
//
// A Chi2 based particleID
//
// tjyang@fnal.gov
//
////////////////////////////////////////////////////////////////////////
#ifndef CHI2PIDALG_H
#define CHI2PIDALG_H

#include <bitset>
#include <optional>
#include <vector>

#include "larcoreobj/SimpleTypesAndConstants/geo_types.h"

class TProfile;

namespace anab {
  class Calorimetry;
  class ParticleID;
}

namespace pid {

  /// Settings of the algorithm. The caller sets every member; there are no defaults here.
  struct Chi2PIDConfig {
    bool useMedian;                    ///< report the median PIDA (true) or the mean (false)
    std::optional<double> maximumPIDA; ///< if set, skip points with a larger PIDA value
  };

  /**
   * dE/dx versus residual range templates. The caller owns the profiles and keeps them alive.
   * They are not const because TProfile::FindBin is not: do not share them between threads.
   */
  struct Chi2PIDTemplates {
    TProfile* dedx_range_pro; ///< proton template
    TProfile* dedx_range_ka;  ///< kaon template
    TProfile* dedx_range_pi;  ///< pion template
    TProfile* dedx_range_mu;  ///< muon template
  };

  class Chi2PIDAlg {

  public:
    explicit Chi2PIDAlg(Chi2PIDConfig const& config);

    /**
     * Helper function to go from geo::PlaneID to a bitset
     */
    std::bitset<8> GetBitset(geo::PlaneID planeID) const;

    /// Scores of one track. All calorimetry objects must be on the same plane.
    anab::ParticleID DoParticleID(std::vector<anab::Calorimetry const*> const& calos,
                                  Chi2PIDTemplates const& templates) const;

  private:
    Chi2PIDConfig fConfig;

  }; //
} // namespace
#endif // CHI2PIDALG_H
