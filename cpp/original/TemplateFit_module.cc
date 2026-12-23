////////////////////////////////////////////////////////////////////////
// Class:       TemplateFit
// Module Type: producer
// File:        TemplateFit_module.cc
//
// Generated at Sat Jan 23 10:30:03 2016 by Kim Siang Khaw using artmod
// from cetpkgsupport v1_08_04.
////////////////////////////////////////////////////////////////////////

// art includes
#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Principal/Run.h"
#include "art/Framework/Principal/SubRun.h"
#include "art/Utilities/InputTag.h"
#include "fhiclcpp/ParameterSet.h"
#include "messagefacility/MessageLogger/MessageLogger.h"

#include <iostream>
#include <algorithm>
#include <memory>
#include <map>

// data product includes
#include "gm2dataproducts/calo/IslandArtRecord.hh"
#include "gm2dataproducts/calo/FitResultArtRecord.hh"

// artg4 includes
#include "artg4/util/util.hh"

// ROOT includes
#include "TFile.h"
#include "TSpline.h"

// templatefitter includes
#include "template_fitter/src/TemplateFitter.cxx"
#include "templateFitApplier/TemplateFitApplier.hh"

// gm2calo namespace
using namespace gm2calo;

namespace gm2calo {
class TemplateFit;
}

class gm2calo::TemplateFit : public art::EDProducer {
 public:
  explicit TemplateFit(fhicl::ParameterSet const& p);

  // Required functions.
  void produce(art::Event& event) override;

 private:
  //  helper function to find or construct correct fitter for a given island
  TemplateFitter& getFitter(int caloNum, int xtalNum, bool hasLaser);

  std::string fitterInstanceLabel_;
  std::string fitterType_;
  std::string unpackerModuleLabel_;
  std::string unpackerInstanceLabel_;
  double digitizerNoise_;
  bool isSimulation_;

  // maps caloNum, xtalNum to the fitter for that SiPM
  // separate fitters for laser and beam pulse shapes
  std::map<std::pair<int, int>, TemplateFitter> positronFitterMap_;
  std::map<std::pair<int, int>, TemplateFitter> laserFitterMap_;

  const TemplateFitApplier applyTemplateFit_;

  // message facility
  mf::LogInfo info_;
};

gm2calo::TemplateFit::TemplateFit(fhicl::ParameterSet const& p)
    : fitterInstanceLabel_(p.get<std::string>("fitterInstanceLabel", "fitter")),
      fitterType_(p.get<std::string>("fitterType", "template")),
      unpackerModuleLabel_(
          p.get<std::string>("unpackerModuleLabel", "islandUnpacker")),
      unpackerInstanceLabel_(
          p.get<std::string>("unpackerInstanceLabel", "unpacker")),
      digitizerNoise_(p.get<double>("digitizerNoise", 1.65)),
          isSimulation_(p.get<bool>("isSimulation", false)),
      applyTemplateFit_(
          p.get<bool>("negativePolarity", false),
          p.get<int>("peakCutoff", -1625), p.get<int>("wiggleRoom", 2),
          p.get<double>("residualCutoff", 10),
          p.get<double>("ratioCutoff", 0.025), p.get<double>("scaleCutoff", 30),
          p.get<double>("artificalDeadTime", 3)) {
  produces<CaloFitResultArtRecordCollection>(fitterInstanceLabel_);
}

void gm2calo::TemplateFit::produce(art::Event& event) {
  std::cout << "Enter gm2calo::TemplateFit::produce" << std::endl;

  // get the data
  art::Handle<gm2calo::CaloIslandArtRecordCollection> caloDataHandle;
  bool success = event.getByLabel(unpackerModuleLabel_, unpackerInstanceLabel_,
                                  caloDataHandle);

  if (!success) {
    std::cout << "No island from islandUnpacker, try island from rawUnpacker." <<std::endl;
    success = event.getByLabel("rawUnpacker", unpackerInstanceLabel_,
                                  caloDataHandle);
  }

  if (!success) {
    mf::LogWarning("TemplateFit")
        << "No island data exist for the event= " << event.id() << "\n";
    return;
  }

  const auto& caloData = *caloDataHandle;

  // info_ << "\tNumber of calos in the CaloIslandArtRecordCollection= " <<
  // caloData.size() << "\n";

  // create a new collection of fit results from island art records that will be
  // added to the event
  std::unique_ptr<CaloFitResultArtRecordCollection> calo_fitresult_collection(
      new CaloFitResultArtRecordCollection);

  //-----------------------------------------------------------------------------
  // loop over calo, then matrix, then single island
  //-----------------------------------------------------------------------------

  // loop over the calorimeters
  for (const auto& thisCaloData : caloData) {
    //  create fitresult collection
    gm2calo::MatrixFitResultArtRecordCollection matrix_fitresult_collection;

    // loop over the islandmatrices
    for (const auto& thisMatrixData : thisCaloData.matrixIslands) {
      //  create fitresult collection
      gm2calo::FitResultArtRecordCollection fitresult_collection;

      // loop over the islands
      //
      // check if all are over threshold to see if it's a laser island
      bool hasLaser = true;
      for (const auto& island : thisMatrixData.islands) {
        if (*std::min_element(island.trace.begin(), island.trace.end()) >
            1600) {
          hasLaser = false;
          break;
        }
      }

      for (const auto& thisIslandData : thisMatrixData.islands) {
        if(thisIslandData.xtalNum < 0) continue;
        auto newFitResults = applyTemplateFit_(
            getFitter(thisIslandData.caloNum, thisIslandData.xtalNum, hasLaser),
            thisIslandData);
        fitresult_collection.insert(fitresult_collection.end(),
                                    newFitResults.begin(), newFitResults.end());
      }  // end loop over the islands

      MatrixFitResultArtRecord matrix_fitresult;
      matrix_fitresult.fillNum = thisMatrixData.fillNum;
      matrix_fitresult.caloNum = thisMatrixData.caloNum;
      matrix_fitresult.islandNum = thisMatrixData.islandNum;
      matrix_fitresult.fitResults = fitresult_collection;

      // fill in MatrixFitResultArtRecordCollection
      matrix_fitresult_collection.push_back(matrix_fitresult);

    }  // end loop over the islandmatrices

    CaloFitResultArtRecord calo_fitresult;
    calo_fitresult.fillNum = thisCaloData.fillNum;
    calo_fitresult.caloNum = thisCaloData.caloNum;
    calo_fitresult.tZero = thisCaloData.tZero;
    calo_fitresult.matrixFitResults = matrix_fitresult_collection;

    // fill in CaloFitResultArtRecordCollection
    calo_fitresult_collection->emplace_back(calo_fitresult);

  }  // end loop over the calos

  // store the collection of calofitresult to the event
  event.put(
      std::move(calo_fitresult_collection),
      fitterInstanceLabel_);  // putting events to RingFitResultArtRecord.hh

  std::cout << "Exit gm2calo::TemplateFit::produce" << std::endl;
}

TemplateFitter& gm2calo::TemplateFit::getFitter(int caloNum, int xtalNum,
                                                bool hasLaser) {
  auto& map = hasLaser ? laserFitterMap_ : positronFitterMap_;
  auto mapIter = map.find({caloNum, xtalNum});

  if (mapIter == map.end()) {
    // fitter not found, we need to construct it
    auto& newFitter = map[{caloNum, xtalNum}];
    std::string basePath = artg4::basePath("GM2CALO_DIR", "gm2calo");
    std::string fullPath = basePath + "/runTimeFiles";
    if (hasLaser) {
      fullPath += "/laserTemplates/laserTemplateFile" +
                  std::to_string(xtalNum) + ".root";
    } else {
      fullPath +=
          "/beamTemplates/beamTemplateFile" + std::to_string(xtalNum) + ".root";
    }
    
    if (isSimulation_){
   fullPath = basePath + "/runTimeFiles/fitTemplate.root";
   // fullPath = basePath + "/runTimeFiles/beamTemplates/beamTemplateFile0.root";
    }

    TFile templateFile(fullPath.c_str());
    std::unique_ptr<TSpline3> tSpline(
        (TSpline3*)templateFile.Get("masterSpline"));

    newFitter.setTemplate(tSpline.get(), tSpline->GetXmin(), tSpline->GetXmax(),
                          50000);
    newFitter.setMaxIterations(200);

    return newFitter;
  } else {
    // fitter exists
    return mapIter->second;
  }
}

DEFINE_ART_MODULE(gm2calo::TemplateFit)
