// -*- mode: c++; c-basic-offset: 2; -*-
#ifndef LARANA_OPTICALDETECTOR_OPHITFINDER_OPHITFINDERALG_H
#define LARANA_OPTICALDETECTOR_OPHITFINDER_OPHITFINDERALG_H
/*!
 * Title:   OpHitFinder algorithm
 *
 * Description:
 * Framework-free part of the OpHitFinder module: selects optical waveforms and
 * turns them into optical hits. Hits are built with ConstructHit() from OpHitAlg.h.
 */

#include "larcorealg/Geometry/fwd.h"
#include "lardataobj/RawData/OpDetWaveform.h"
#include "lardataobj/RecoBase/OpHit.h"

#include <set>
#include <vector>

namespace calib {
  class IPhotonCalibrator;
}
namespace detinfo {
  class DetectorClocksData;
}
namespace pmtana {
  class PMTPulseRecoBase;
  class PulseRecoManager;
}

namespace opdet {

  /// Hit finding settings. No defaults here: they are in the module's FHiCL lookup.
  struct OpHitFinderConfig {
    float hitThreshold;       ///< Minimum pulse peak, in the units of the waveform (ADC counts).
    bool useStartTime;        ///< Peak time is the pulse start instead of the pulse maximum.
    bool timeStampIsRelative; ///< Waveform time stamps are relative to the trigger time.
  };

  /// Copies the waveforms of all `collections`, in order, except those on a masked channel.
  std::vector<raw::OpDetWaveform> SelectWaveforms(
    std::vector<std::vector<raw::OpDetWaveform> const*> const& collections,
    std::set<unsigned int> const& channelMasks);

  /**
   * @brief Finds the hits on one waveform.
   * @param pulseRecoMgr runs the pulse and pedestal algorithms registered in it
   * @param threshAlg the pulse algorithm registered in `pulseRecoMgr`
   *
   * The waveform channel must be valid. `pulseRecoMgr` and `threshAlg` keep the result
   * of the last waveform, so concurrent calls must not share them.
   */
  std::vector<recob::OpHit> FindWaveformHits(OpHitFinderConfig const& config,
                                             raw::OpDetWaveform const& waveform,
                                             detinfo::DetectorClocksData const& clocksData,
                                             calib::IPhotonCalibrator const& calibrator,
                                             pmtana::PulseRecoManager& pulseRecoMgr,
                                             pmtana::PMTPulseRecoBase& threshAlg);

  /// Finds the hits on all `waveforms`, in order, skipping channels unknown to the geometry.
  /// See `FindWaveformHits()` about `pulseRecoMgr` and `threshAlg`.
  std::vector<recob::OpHit> FindOpHits(OpHitFinderConfig const& config,
                                       std::vector<raw::OpDetWaveform> const& waveforms,
                                       geo::WireReadoutGeom const& wireReadoutGeom,
                                       detinfo::DetectorClocksData const& clocksData,
                                       calib::IPhotonCalibrator const& calibrator,
                                       pmtana::PulseRecoManager& pulseRecoMgr,
                                       pmtana::PMTPulseRecoBase& threshAlg);

} // namespace opdet

#endif
