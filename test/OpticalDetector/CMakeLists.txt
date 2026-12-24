# ======================================================================
#
# Testing
#
# ======================================================================

include(CetTest)
cet_enable_asserts()

cet_test(OpFlashAlg_test USE_BOOST_UNIT
  LIBRARIES PRIVATE
  larana::OpticalDetector
)

cet_test(OpHitFinderAlg_test USE_BOOST_UNIT
  LIBRARIES PRIVATE
  larana::OpticalDetector_OpHitFinder
  larreco::PhotonCalibrator
  larcorealg::Geometry
  lardataalg::DetectorInfo
  lardataobj::RawData
  lardataobj::RecoBase
  fhiclcpp::fhiclcpp
)
