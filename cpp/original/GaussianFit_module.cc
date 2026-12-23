////////////////////////////////////////////////////////////////////////
// Class:       GaussianFit
// Module Type: producer
// File:        GaussianFit_module.cc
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

#include <memory>

// data product includes
#include "gm2dataproducts/calo/IslandArtRecord.hh"
#include "gm2dataproducts/calo/FitResultArtRecord.hh"
// ROOT includes
#include <iostream>
#include <algorithm>
#include "TGraph.h"
#include "TF1.h"
// gm2calo namespace
using namespace gm2calo;

namespace gm2calo{
    class GaussianFit;
}

class gm2calo::GaussianFit : public art::EDProducer {
    public:
        explicit GaussianFit(fhicl::ParameterSet const & p);
        virtual ~GaussianFit();

        // Required functions.
        void produce(art::Event & event) override;

    private:
        std::string fitterInstanceLabel_;
        std::string fitterType_;
        std::string unpackerModuleLabel_;
        std::string unpackerInstanceLabel_;

        // message facility
        mf::LogInfo info_;

};


gm2calo::GaussianFit::GaussianFit(fhicl::ParameterSet const & p)
    : fitterInstanceLabel_( p.get<std::string>("fitterInstanceLabel","fitter") )
      , fitterType_( p.get<std::string>("fitterType","gaussian") )
      , unpackerModuleLabel_( p.get<std::string>("unpackerModuleLabel","islandUnpacker") )
      , unpackerInstanceLabel_( p.get<std::string>("unpackerInstanceLabel","unpacker") )
{
    produces<CaloFitResultArtRecordCollection>(fitterInstanceLabel_);
}

gm2calo::GaussianFit::~GaussianFit()
{
}

void gm2calo::GaussianFit::produce(art::Event & event)
{
    std::cout << "Enter gm2calo::GaussianFit::produce" << std::endl;

    // get the data
    art::Handle<gm2calo::CaloIslandArtRecordCollection> caloDataHandle; 
    bool success = event.getByLabel(unpackerModuleLabel_,unpackerInstanceLabel_,caloDataHandle);
    if( !success ) {
        mf::LogWarning("GaussianFit") << "No island data exist for the event= " << event.id() << "\n";
        return;
    }

    auto caloData = *caloDataHandle;

    info_ << "\tNumber of calos in the CaloIslandArtRecordCollection= " << caloData.size() << "\n";

    // create a new collection of fit results from island art records that will be added to the event
    std::unique_ptr<CaloFitResultArtRecordCollection> calo_fitresult_collection(new CaloFitResultArtRecordCollection); 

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
            for (const auto& thisIslandData : thisMatrixData.islands) {

                int island_length = thisIslandData.length;
                int island_samNum = thisIslandData.firstSampleNum;
                double adc_count[island_length];
                double adc_tick[island_length];

                // loop over traces
                for(int i_trace=0;i_trace<island_length;i_trace++){
                    adc_count[i_trace] = thisIslandData.trace.at(i_trace); 
                    adc_tick[i_trace] = island_samNum + i_trace; 
                } // end loop over traces

                TGraph *g = new TGraph(island_length, adc_tick, adc_count);

                TF1 *func = new TF1("func","gaus(0)+[3]",island_samNum,island_samNum+island_length);
                func->SetParameters(*std::min_element(adc_count,adc_count+island_length),island_samNum+10,2,15);
                func->SetParLimits(0,-2048,2048);
                func->SetParLimits(1,0,100000);
                func->SetParLimits(2,0,10);
                func->SetParLimits(3,0,40);

                g->Fit("func","RNQ");

                // std::cout<<"Amp1: "<<func->GetParameter(0)<<", Time1: "<<func->GetParameter(1)
                //   <<", Chi2/NDF: "<<func->GetChisquare()/func->GetNDF()<< std::endl; 

                // store the fit results and copy over some parameters
                gm2calo::FitResultArtRecord fitresult;
                fitresult.amcHeader = thisIslandData.amcHeader;
                fitresult.riderChannelHeader = thisIslandData.riderChannelHeader;
                fitresult.fillNum = thisIslandData.fillNum;
                fitresult.caloNum = thisIslandData.caloNum;
                fitresult.islandNum = thisIslandData.islandNum;
                fitresult.xtalNum = thisIslandData.xtalNum;
              // fitresult.riderNum = thisIslandData.riderNum;
               // fitresult.riderChannelNum = thisIslandData.riderChannelNum;
               // fitresult.utcaSlotNum = thisIslandData.utcaSlotNum;
                fitresult.time = func->GetParameter(1);
                fitresult.energy = -func->GetParameter(0);
                fitresult.pulsewidth = -func->GetParameter(2);
                fitresult.chi2 = func->GetChisquare();

                // fill in FitResultArtRecordCollection
                fitresult_collection.push_back(fitresult);

                delete func;
                delete g;
            } // end loop over the islands

            MatrixFitResultArtRecord matrix_fitresult;
            matrix_fitresult.fillNum = thisMatrixData.fillNum;
            matrix_fitresult.caloNum = thisMatrixData.caloNum;
            matrix_fitresult.islandNum = thisMatrixData.islandNum;
            matrix_fitresult.fitResults = fitresult_collection;   

            // fill in MatrixFitResultArtRecordCollection
            matrix_fitresult_collection.push_back(matrix_fitresult);

        } // end loop over the islandmatrices

        CaloFitResultArtRecord calo_fitresult;
        calo_fitresult.fillNum = thisCaloData.fillNum; 
        calo_fitresult.caloNum = thisCaloData.caloNum; 
        calo_fitresult.tZero = thisCaloData.tZero; 
        calo_fitresult.matrixFitResults = matrix_fitresult_collection; 

        // fill in CaloFitResultArtRecordCollection
        calo_fitresult_collection->emplace_back(calo_fitresult);

    } // end loop over the calos

    // store the collection of calofitresult to the event
    event.put ( std:: move(calo_fitresult_collection), fitterInstanceLabel_); //putting events to RingFitResultArtRecord.hh
    
    std::cout << "Exit gm2calo::GaussianFit::produce" << std::endl;

}

DEFINE_ART_MODULE(gm2calo::GaussianFit)
