include(CetTest)
cet_enable_asserts()

cet_test(Chi2ParticleID_test USE_BOOST_UNIT
  LIBRARIES PRIVATE
  larana::ParticleIdentification
  lardataobj::AnalysisBase
  larcoreobj::SimpleTypesAndConstants
  cetlib_except::cetlib_except
  ROOT::Hist
)
