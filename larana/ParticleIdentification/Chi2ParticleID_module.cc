////////////////////////////////////////////////////////////////////////////
//
// \brief A chisq-test based particle identification method using calorimetry information
//
// \author tjyang@fnal.gov
//
////////////////////////////////////////////////////////////////////////////

#include "larana/ParticleIdentification/Chi2PIDAlg.h"
#include "lardata/Utilities/AssociationUtil.h"
#include "lardataobj/AnalysisBase/Calorimetry.h"
#include "lardataobj/AnalysisBase/ParticleID.h"
#include "lardataobj/RecoBase/Track.h"

// ROOT includes
#include "TFile.h"
#include "TProfile.h"

// Framework includes
#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "canvas/Persistency/Common/Assns.h"
#include "canvas/Persistency/Common/FindManyP.h"
#include "canvas/Persistency/Common/Ptr.h"
#include "cetlib/search_path.h"
#include "cetlib_except/exception.h"
#include "fhiclcpp/ParameterSet.h"

#include <memory>
#include <string>
#include <vector>

namespace pid {
  class Chi2ParticleID;
}

namespace {
  // The algorithm and the templates it needs in every call.
  struct Chi2PIDSetup {
    pid::Chi2PIDAlg alg;
    pid::Chi2PIDTemplates templates;
  };

  // The file stays open for the whole job, because it owns the profiles.
  pid::Chi2PIDTemplates readTemplates(std::string const& templateFile)
  {
    cet::search_path sp("FW_SEARCH_PATH");

    std::string rootFile;
    if (!sp.find_file(templateFile, rootFile))
      throw cet::exception("Chi2ParticleID") << "cannot find the root template file: \n"
                                             << templateFile << "\n bail ungracefully.\n";
    TFile* file = TFile::Open(rootFile.c_str());
    pid::Chi2PIDTemplates templates;
    templates.dedx_range_pro = (TProfile*)file->Get("dedx_range_pro");
    templates.dedx_range_ka = (TProfile*)file->Get("dedx_range_ka");
    templates.dedx_range_pi = (TProfile*)file->Get("dedx_range_pi");
    templates.dedx_range_mu = (TProfile*)file->Get("dedx_range_mu");
    return templates;
  }

  Chi2PIDSetup makeSetup(fhicl::ParameterSet const& pset)
  {
    auto const templateFile = pset.get<std::string>("TemplateFile");
    pid::Chi2PIDConfig config;
    config.useMedian = pset.get<bool>("UseMedian");
    config.maximumPIDA = pset.get_if_present<double>("MaximumPIDA");
    return {pid::Chi2PIDAlg{config}, readTemplates(templateFile)};
  }
}

class pid::Chi2ParticleID : public art::EDProducer {
public:
  explicit Chi2ParticleID(fhicl::ParameterSet const& p);

  virtual void produce(art::Event& e);

private:
  std::string fTrackModuleLabel;
  std::string fCalorimetryModuleLabel;

  Chi2PIDSetup const fChi2PID;
};

pid::Chi2ParticleID::Chi2ParticleID(fhicl::ParameterSet const& p)
  : EDProducer{p}, fChi2PID(makeSetup(p.get<fhicl::ParameterSet>("Chi2PIDAlg")))
{
  fTrackModuleLabel = p.get<std::string>("TrackModuleLabel");
  fCalorimetryModuleLabel = p.get<std::string>("CalorimetryModuleLabel");

  produces<std::vector<anab::ParticleID>>();
  produces<art::Assns<recob::Track, anab::ParticleID>>();
}

void pid::Chi2ParticleID::produce(art::Event& evt)
{
  auto const trackListHandle = evt.getValidHandle<std::vector<recob::Track>>(fTrackModuleLabel);

  std::vector<art::Ptr<recob::Track>> tracklist;
  art::fill_ptr_vector(tracklist, trackListHandle);

  art::FindManyP<anab::Calorimetry> fmcal(trackListHandle, evt, fCalorimetryModuleLabel);

  //if (!fmcal.isValid()) return;

  std::unique_ptr<std::vector<anab::ParticleID>> particleidcol(new std::vector<anab::ParticleID>);
  std::unique_ptr<art::Assns<recob::Track, anab::ParticleID>> assn(
    new art::Assns<recob::Track, anab::ParticleID>);

  if (fmcal.isValid()) {
    std::vector<anab::Calorimetry const*> calovec(1, nullptr);
    for (size_t trkIter = 0; trkIter < tracklist.size(); ++trkIter) {
      for (size_t i = 0; i < fmcal.at(trkIter).size(); ++i) {
        // operator-> throws if the calorimetry product is missing; get() can return null.
        calovec[0] = fmcal.at(trkIter)[i].operator->();
        anab::ParticleID pidout = fChi2PID.alg.DoParticleID(calovec, fChi2PID.templates);
        particleidcol->push_back(pidout);
        util::CreateAssn(evt, *particleidcol, tracklist[trkIter], *assn);
      }
    }
  }
  evt.put(std::move(particleidcol));
  evt.put(std::move(assn));

  return;
}

////////////////////////////////////////////////////////////////////////
// Class:       Chi2ParticleID
// Module Type: producer
// File:        Chi2ParticleID_module.cc
//
// Generated at Fri Jul 13 16:06:02 2012 by Tingjun Yang using artmod
// from art v1_00_11.
////////////////////////////////////////////////////////////////////////

DEFINE_ART_MODULE(pid::Chi2ParticleID)
