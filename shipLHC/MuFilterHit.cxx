#include "MuFilterHit.h"
#include "MuFilter.h"
#include "MuFilterBar.h"
#include "ShipUnit.h"
#include <algorithm>
#include <cmath>
#include "TROOT.h"
#include "FairRunSim.h"
#include "TGeoNavigator.h"
#include "TGeoManager.h"
#include "TGeoBBox.h"
#include "SiPMqdcCalibrationConstants.h"
#include <TRandom.h>
#include <iomanip> 
#include <string.h>
#include <stdio.h>
#include <stdlib.h>


// -----   Default constructor   -------------------------------------------
MuFilterHit::MuFilterHit()
  : SndlhcHit()
{
 flag = true;
 for (Int_t i=0;i<16;i++){fMasked[i]=kFALSE;}
}
// -----   Standard constructor   ------------------------------------------
MuFilterHit::MuFilterHit(Int_t detID)
  : SndlhcHit(detID)
{
 flag = true;
 for (Int_t i=0;i<16;i++){fMasked[i]=kFALSE;}
}
MuFilterHit::MuFilterHit(Int_t detID,Int_t nP,Int_t nS)
  : SndlhcHit(detID,nP,nS)
{
 flag = true;
 for (Int_t i=0;i<16;i++){
      fMasked[i]=kFALSE;
      signals[i]  = -999;
      times[i]    = -999;
      fDaqID[i]  = -1;
   }
}


// -----   constructor from MuFilterPoint   ------------------------------------------
MuFilterHit::MuFilterHit(Int_t detID, std::vector<MuFilterPoint*> mcPoints)
  : SndlhcHit()
{
     MuFilter* muFilterDet = dynamic_cast<MuFilter*>(gROOT->GetListOfGlobals()->FindObject("MuFilter"));
     nSiPMs = muFilterDet->GetnSiPMs(detID);
     nSides = muFilterDet->GetnSides(detID);

     const Float_t electronicsTimeResolNs = muFilterDet->GetConfParF("MuFilter/timeResol") / ShipUnit::ns;
     const Double_t effPropSpeedGelCmNs = muFilterDet->GetConfParOr("MuFilter/EffPropSpeedGel", 13.75f * Float_t(ShipUnit::cm / ShipUnit::ns)) / (ShipUnit::cm / ShipUnit::ns);
     const Double_t effPropSpeedAirCmNs = muFilterDet->GetConfParOr("MuFilter/EffPropSpeedAir", 14.60f * Float_t(ShipUnit::cm / ShipUnit::ns)) / (ShipUnit::cm / ShipUnit::ns);
     const Int_t subsystem = static_cast<Int_t>(std::floor(detID / 10000.));

     Float_t sipmCalibrationLarge = 0.;
     Float_t sipmCalibrationSmall = 0.;
     if (subsystem == 3) {
         sipmCalibrationLarge = muFilterDet->GetConfParF("MuFilter/DsSiPMcalibration");
     } else {
         sipmCalibrationLarge = muFilterDet->GetConfParF("MuFilter/VandUpSiPMcalibrationL");
         sipmCalibrationSmall = muFilterDet->GetConfParF("MuFilter/VandUpSiPMcalibrationS");
     }

     for (unsigned int ch = 0; ch < 16; ++ch) {
         signals[ch] = -1;
         times[ch] = -1;
     }
     LOG(DEBUG) << "detid " << detID << " size " << nSiPMs << " side " << nSides;

     fDetectorID = detID;
     const MuFilterBar& bar = muFilterDet->GetBar(detID);

     Double_t totalPhotonsLeft = 0.;
     Double_t totalPhotonsRight = 0.;
     Double_t earliestTimeLeftNs = 1e20;
     Double_t earliestTimeRightNs = 1e20;
     Double_t earliestSpreadLeftNs = 0.;
     Double_t earliestSpreadRightNs = 0.;

     TVector3 leftEndPos, rightEndPos;
     muFilterDet->GetPosition(fDetectorID, leftEndPos, rightEndPos);

     Double_t effSpeedLeftCmNs = effPropSpeedAirCmNs;
     if (bar.hasGelLeft) {
         effSpeedLeftCmNs = effPropSpeedGelCmNs;
     }
     Double_t effSpeedRightCmNs = effPropSpeedAirCmNs;
     if (bar.hasGelRight) {
         effSpeedRightCmNs = effPropSpeedGelCmNs;
     }

     for (const MuFilterPoint* point : mcPoints) {
         const Double_t visibleEnergyMeV = point->GetEnergyLoss() / ShipUnit::MeV;
         const TVector3 hitPos(point->GetX(), point->GetY(), point->GetZ());
         const Double_t distToLeftCm = (leftEndPos - hitPos).Mag() / ShipUnit::cm;
         const Double_t distToRightCm = (rightEndPos - hitPos).Mag() / ShipUnit::cm;
         const Double_t hitTimeNs = point->GetTime() / ShipUnit::ns;

         const LightTransportResult transportLeft = bar.Transport(distToLeftCm, visibleEnergyMeV, kFALSE);
         totalPhotonsLeft += transportLeft.nExit;
         const Double_t arrivalLeftNs = hitTimeNs + distToLeftCm / effSpeedLeftCmNs;
         if (arrivalLeftNs < earliestTimeLeftNs) {
             earliestTimeLeftNs = arrivalLeftNs;
             earliestSpreadLeftNs = transportLeft.timeDispersion;
         }

         if (nSides > 1) {
             const LightTransportResult transportRight = bar.Transport(distToRightCm, visibleEnergyMeV, kTRUE);
             totalPhotonsRight += transportRight.nExit;
             const Double_t arrivalRightNs = hitTimeNs + distToRightCm / effSpeedRightCmNs;
             if (arrivalRightNs < earliestTimeRightNs) {
                 earliestTimeRightNs = arrivalRightNs;
                 earliestSpreadRightNs = transportRight.timeDispersion;
             }
         }
     }

     const std::vector<Double_t> photonsPerSiPMLeft = bar.ChannelIncidentPhotons(totalPhotonsLeft, kFALSE);
     std::vector<Double_t> photonsPerSiPMRight;
     if (nSides > 1) {
         photonsPerSiPMRight = bar.ChannelIncidentPhotons(totalPhotonsRight, kTRUE);
     }

     // SiPM photon-to-avalanche response with linear QDC-per-p.e. placeholder (TOFPET to follow)
     Double_t refYieldNorm = 50.0;
     if (bar.lightYield > 0.) {
         refYieldNorm = 0.005 * bar.lightYield;
     }

     for (unsigned int ch = 0; ch < nSiPMs; ++ch) {
         const Bool_t isSmallSiPM = (subsystem == 2 && (ch == 2 || ch == 5));
         Double_t calibQdcPerGeV = sipmCalibrationLarge;
         if (isSmallSiPM) {
             calibQdcPerGeV = sipmCalibrationSmall;
         }
         const Double_t qdcPerIncidentPhoton = (calibQdcPerGeV * ShipUnit::MeV) / refYieldNorm;

         const SiPM& sipmLeft = bar.leftSiPMs[ch];
         Double_t nomPEPerPhotonL = 1.0;
         if (sipmLeft.pde > 0.) {
             nomPEPerPhotonL = sipmLeft.pde / std::max(1e-3, 1.0 - sipmLeft.pCt);
         }
         const SiPMResponse respLeft = sipmLeft.Detect(photonsPerSiPMLeft[ch]);
         const Double_t chTimeSpreadLeftNs = std::hypot(earliestSpreadLeftNs, std::hypot(sipmLeft.sptr, electronicsTimeResolNs));
         signals[ch] = respLeft.nEffectivePE * (qdcPerIncidentPhoton / nomPEPerPhotonL);
         times[ch] = gRandom->Gaus(earliestTimeLeftNs, chTimeSpreadLeftNs);

         if (nSides > 1) {
             const SiPM& sipmRight = bar.rightSiPMs[ch];
             Double_t nomPEPerPhotonR = 1.0;
             if (sipmRight.pde > 0.) {
                 nomPEPerPhotonR = sipmRight.pde / std::max(1e-3, 1.0 - sipmRight.pCt);
             }
             const SiPMResponse respRight = sipmRight.Detect(photonsPerSiPMRight[ch]);
             const Double_t chTimeSpreadRightNs = std::hypot(earliestSpreadRightNs, std::hypot(sipmRight.sptr, electronicsTimeResolNs));
             signals[ch + nSiPMs] = respRight.nEffectivePE * (qdcPerIncidentPhoton / nomPEPerPhotonR);
             times[ch + nSiPMs] = gRandom->Gaus(earliestTimeRightNs, chTimeSpreadRightNs);
         }
     }
     flag = true;
     for (Int_t i = 0; i < 16; ++i) { fMasked[i] = kFALSE; }
     LOG(DEBUG) << "signal created";
}

// -----   Destructor   ----------------------------------------------------
MuFilterHit::~MuFilterHit() { }
// -------------------------------------------------------------------------

// -----   Public method GetEnergy   -------------------------------------------
Float_t MuFilterHit::GetEnergy(Bool_t use_small_sipms)
{
  // to be calculated from digis and calibration constants, missing!
  Float_t E = 0;
  for (unsigned int j=0; j<nSiPMs; ++j){
        if (!use_small_sipms && isShort(j)) continue; // remove small SiPMs
        E+=signals[j];
        if (nSides>1){ E+=signals[j+nSiPMs];}
  }
  return E;
}

bool MuFilterHit::isVertical(){
  if  ( (GetSystem()==3&&fDetectorID%1000>59) ||
         (GetSystem()==1&&GetPlane()==2) ) {  
      return kTRUE;
  }
  else{return kFALSE;}
}

bool MuFilterHit::isShort(Int_t i){
  // only US has short SiPMs
  if (GetSystem()==2 && (i%8==2 || i%8==5)) {return kTRUE;}
  else{return kFALSE;}
}

// -----   Public method Get List of signals   -------------------------------------------
std::map<Int_t,Float_t> MuFilterHit::GetAllSignals(Bool_t mask, Bool_t positive, Bool_t use_small_sipms, Bool_t use_calibration)
{
    std::map<Int_t,Float_t> allSignals;
 
    for (unsigned int s=0; s<nSides; ++s){
        for (unsigned int j=0; j<nSiPMs; ++j){
            unsigned int channel = j+s*nSiPMs;
            if (signals[channel]<-900){continue;}
                if (!fMasked[channel] || !mask){
                    if (!isShort(channel) || use_small_sipms){
                        if (use_calibration){
                           /* 
                            * With calibration: divide signals by SiPM-specific calibration constants,
                            * apply sub-system wide constant offset,
                            * then rescale to align the signal of 1 MIP with a value of 1.
                            * To disregard the constant offset, either supply a constants file where it is set to 0,
                            * or use the followign formula: allSignals[channel] = signals[channel]/calibrationConstant;
                            */
                           float calibrationConstant = SiPM_qdc_calibration_constants[fDetectorID*100+channel];
                           float constantOffset = SiPM_qdc_calibration_constants[fDetectorID/10000];  // get sub-system wide offset (1-VS, 2-US, 3-DS)
                           if (calibrationConstant > 0.){  // non-positive constant = problem
                              float calibratedSignal = (signals[channel]/calibrationConstant + constantOffset) / (1 + constantOffset);
                              if (calibratedSignal > 0. || !positive){
                                 allSignals[channel] = calibratedSignal;
                              }
                           }
                        }
                        else{  // no calibration: raw signals
                           if (signals[channel]> 0 || !positive){
                              allSignals[channel] = signals[channel];
                           }
                        }
                    }
                }
        }
    }
    return allSignals;
}

// -----   Public method Get List of time measurements   -------------------------------------------
std::map<Int_t,Float_t> MuFilterHit::GetAllTimes(Bool_t mask,Bool_t positive,Bool_t use_small_sipms)
{
          std::map<Int_t,Float_t> allTimes;
          for (unsigned int s=0; s<nSides; ++s){
              for (unsigned int j=0; j<nSiPMs; ++j){
               unsigned int channel = j+s*nSiPMs;
               if (signals[channel]> 0 || !positive){
                 if (!fMasked[channel] || !mask){
                   if (!isShort(channel) || use_small_sipms){
                    allTimes[channel] = times[channel];
                    }
                 }
                }
              }
          }
          return allTimes;
}

// -----   Public method Get time difference mean Left - mean Right   -----------------
Float_t MuFilterHit::GetDeltaT(Bool_t mask,Bool_t positive,Bool_t use_small_sipms)
// based on mean TDC measured on Left and Right
{
          Float_t mean[] = {0,0}; 
          Int_t count[] = {0,0}; 
          Float_t dT = -999.;
          for (unsigned int s=0; s<nSides; ++s){
              for (unsigned int j=0; j<nSiPMs; ++j){
               unsigned int channel = j+s*nSiPMs;
               if (signals[channel]> 0 || !positive){
                 if (!fMasked[channel] || !mask){
                   if (!isShort(channel) || use_small_sipms){
                    mean[s] += times[channel];
                    count[s] += 1;
                    }
                 }
                }
              }
          }
          if (count[0]>0 && count[1]>0) {
                dT = mean[0]/count[0] - mean[1]/count[1];
          }
          return dT;
}
Float_t MuFilterHit::GetFastDeltaT(Bool_t mask,Bool_t positive,Bool_t use_small_sipms)
// based on fastest (earliest) TDC measured on Left and Right
{
          Float_t first[] = {1E20,1E20}; 
          Float_t dT = -999.;
          for (unsigned int s=0; s<nSides; ++s){
              for (unsigned int j=0; j<nSiPMs; ++j){
               unsigned int channel = j+s*nSiPMs;
               if (signals[channel]> 0 || !positive){
                 if (!fMasked[channel] || !mask){
                   if (!isShort(channel) || use_small_sipms){
                      if  (times[channel]<first[s]) {first[s] = times[channel];}
                   }
                 }
                }
              }
          }
          if (first[0]<1E10 && first[1]<1E10) {
                dT = first[0] - first[1];
          }
          return dT;
}


// -----   Public method Get mean time  -----------------
Float_t MuFilterHit::GetImpactT(Bool_t mask,Bool_t positive,Bool_t use_small_sipms)
{
          Float_t mean[] = {0,0}; 
          Int_t count[] = {0,0}; 
          Float_t dT = -999.;
          Float_t dL;
          MuFilter* MuFilterDet = dynamic_cast<MuFilter*> (gROOT->GetListOfGlobals()->FindObject("MuFilter"));
          if (GetSystem()==3) { 
             dL = MuFilterDet->GetConfParF("MuFilter/DownstreamBarX") / MuFilterDet->GetConfParF("MuFilter/DsPropSpeed");}
          else if (GetSystem()==2) { 
             dL = MuFilterDet->GetConfParF("MuFilter/UpstreamBarX") / MuFilterDet->GetConfParF("MuFilter/VandUpPropSpeed");}
          else { 
             dL = MuFilterDet->GetConfParF("MuFilter/VetoBarX") / MuFilterDet->GetConfParF("MuFilter/VandUpPropSpeed");}

          for (unsigned int s=0; s<nSides; ++s){
              for (unsigned int j=0; j<nSiPMs; ++j){
               unsigned int channel = j+s*nSiPMs;
               if (signals[channel]> 0 || !positive){
                 if (!fMasked[channel] || !mask){
                   if (!isShort(channel) || use_small_sipms){
                      mean[s] += times[channel];
                      count[s] += 1;
                   }
                 }
                }
              }
          }
          if (count[0]>0 && count[1]>0) {
                dT = (mean[0]/count[0] + mean[1]/count[1])/2.*ShipUnit::snd_TDC2ns -  dL/2.; // TDC to ns = 6.25
          }
          return dT;
}

// -----   Public method Get position of impact point along the bar  -----------------
Float_t MuFilterHit::GetImpactXpos(Bool_t mask,Bool_t positive,Bool_t use_small_sipms,Bool_t isMC)
{
          if ( nSides!=2 ){
             return -999.;
          }
          Float_t dT = GetDeltaT(mask,positive,use_small_sipms);
          if (dT==-999.){
             return -999.;
          }

          MuFilter* MuFilterDet = dynamic_cast<MuFilter*> (gROOT->GetListOfGlobals()->FindObject("MuFilter"));
          Float_t bar_length = MuFilterDet->GetConfParF("MuFilter/UpstreamBarX");
          Float_t signal_speed = MuFilterDet->GetConfParF("MuFilter/VandUpPropSpeed");
          if (GetSystem()==3) {
             signal_speed = MuFilterDet->GetConfParF("MuFilter/DsPropSpeed");
             bar_length = MuFilterDet->GetConfParF("MuFilter/DownstreamBarX");
          }
          else if (GetSystem()==2) {
             bar_length = MuFilterDet->GetConfParF("MuFilter/UpstreamBarX");
          }
          else {
             bar_length = MuFilterDet->GetConfParF("MuFilter/VetoBarX");
          }
          double timeConversion = 1.;
          if (!isMC) timeConversion = ShipUnit::snd_TDC2ns;
          return 0.5*(bar_length + dT*timeConversion*signal_speed);
}

std::map<TString,Float_t> MuFilterHit::SumOfSignals(Bool_t mask)
{   
/*    use cases, for Veto and DS small/large ignored
        sum of signals left large SiPM:    LL
        sum of signals right large SiPM: RL
        sum of signals left small SiPM:    LS
        sum of signals right small SiPM: RS
        sum of signals left and right:  
*/
          Float_t theSumL     = 0;
          Float_t theSumR    = 0;
          Float_t theSumLS   = 0;
          Float_t theSumRS  = 0;
          for (unsigned int s=0; s<nSides; ++s){
              for (unsigned int j=0; j<nSiPMs; ++j){
               unsigned int channel = j+s*nSiPMs;
               if (signals[channel]> 0){ // makes sense to sum up positive signals only
                 if (!fMasked[channel] || !mask){
                    if (s==0 and !isShort(j)){theSumL+= signals[channel];}
                    if (s==0 and isShort(j)){theSumLS+= signals[channel];}
                    if (s==1 and !isShort(j)){theSumR+= signals[channel];}
                    if (s==1 and isShort(j)){theSumRS+= signals[channel];}
                    }
                }
              }
          }
         std::map<TString,Float_t> sumSignals;
         sumSignals["SumL"]=theSumL;
         sumSignals["SumR"]=theSumR;
         sumSignals["SumLS"]=theSumLS;
         sumSignals["SumRS"]=theSumRS;
         sumSignals["Sum"]=theSumL+theSumR;
         sumSignals["SumS"]=theSumLS+theSumRS;
         return sumSignals;
}

// -----   Public method Print   -------------------------------------------
void MuFilterHit::Print() const
{
  std::cout << "-I- MuFilterHit: MuFilter hit " << " in detector " << fDetectorID;

  if ( floor(fDetectorID/10000)==3&&fDetectorID%1000>59) {
     std::cout << " with vertical bars"<<std::endl;
     std::cout << "top digis:";
     for (unsigned int j=0; j<nSiPMs; ++j){
         std::cout << signals[j] <<" ";
     }
  }else{
     std::cout << " with horizontal bars"<<std::endl;
     for (unsigned int s=0; s<nSides; ++s){
       if (s==0) {std::cout << "left digis:";}
       else {std::cout << "right digis:";}
       for (unsigned int j=0; j<nSiPMs; ++j){
         std::cout << signals[j] <<" ";
      }
     }
 }
std::cout << std::endl;
}
// -------------------------------------------------------------------------

ClassImp(MuFilterHit)

