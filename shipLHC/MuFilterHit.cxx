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
#include <sstream>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <unordered_map>
#include <unordered_set>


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
MuFilterHit::MuFilterHit(Int_t detID, std::vector<MuFilterPoint*> mcPoints, Double_t planePromptPhotons)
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
         signals[ch] = -999;
         times[ch] = -999;
     }
     LOG(DEBUG) << "detid " << detID << " size " << nSiPMs << " side " << nSides;

     fDetectorID = detID;
     const MuFilterBar& bar = muFilterDet->GetBar(detID);
     TOFPET tofpet = muFilterDet->GetTOFPET(bar.subsystem);
     const Int_t plane = (detID / 1000) % 10;
     const std::string pStr = std::to_string(plane);
     if (bar.subsystem == 1 && plane == 3) {
         tofpet.g_q = muFilterDet->GetConfParOr("MuFilter/TOFPETUs4GainQ", 3.65f);
     }
     Double_t thrT1UsSmall_mV = tofpet.thrT1_mV;
     Double_t thrT2UsSmall_mV = tofpet.thrT2_mV;
     Double_t thrEUsSmall_mV  = tofpet.thrE_mV;
     if (bar.subsystem == 0) {
         tofpet.thrT1_mV = muFilterDet->GetConfParOr("MuFilter/TOFPETThrT1VtMv", tofpet.thrT1_mV);
         tofpet.thrT2_mV = muFilterDet->GetConfParOr("MuFilter/TOFPETThrT2VtMv", tofpet.thrT2_mV);
         tofpet.thrE_mV  = muFilterDet->GetConfParOr("MuFilter/TOFPETThrEVtMv",  tofpet.thrE_mV);
         const Int_t vtCycN = muFilterDet->GetConfParIOr("MuFilter/TOFPETQDCIntgCyclesVt",
                                 muFilterDet->GetConfParIOr("MuFilter/TOFPETQDCIntgCycles", 25));
         tofpet.qdcIntgCycles = TOFPET::DecodeQdcIntgClocks(static_cast<UInt_t>(vtCycN));
         tofpet.qdc_d = muFilterDet->GetConfParOr("MuFilter/TOFPETQdcDVt", tofpet.qdc_d);
         tofpet.qdcMaxScale = muFilterDet->GetConfParOr("MuFilter/TOFPETQDCMaxScaleVt",
                              muFilterDet->GetConfParOr("MuFilter/TOFPETQDCMaxScaleUs", tofpet.qdcMaxScale));
         tofpet.qdcNomRange_LSB = muFilterDet->GetConfParOr("MuFilter/TOFPETQDCNomRangeVt", -1.0f);
     } else if (bar.subsystem == 1) {
         tofpet.thrT1_mV = muFilterDet->GetConfParOr("MuFilter/TOFPETThrT1UsMv", tofpet.thrT1_mV);
         tofpet.thrT2_mV = muFilterDet->GetConfParOr("MuFilter/TOFPETThrT2UsMv", tofpet.thrT2_mV);
         tofpet.thrE_mV  = muFilterDet->GetConfParOr("MuFilter/TOFPETThrEUsMv",  tofpet.thrE_mV);
         thrT1UsSmall_mV = muFilterDet->GetConfParOr("MuFilter/TOFPETThrT1UsSmallMv", tofpet.thrT1_mV);
         thrT2UsSmall_mV = muFilterDet->GetConfParOr("MuFilter/TOFPETThrT2UsSmallMv", tofpet.thrT2_mV);
         thrEUsSmall_mV  = muFilterDet->GetConfParOr("MuFilter/TOFPETThrEUsSmallMv",  tofpet.thrE_mV);
         const Int_t usCycN = muFilterDet->GetConfParIOr("MuFilter/TOFPETQDCIntgCyclesUs",
                                 muFilterDet->GetConfParIOr("MuFilter/TOFPETQDCIntgCycles", 25));
         tofpet.qdcIntgCycles = TOFPET::DecodeQdcIntgClocks(static_cast<UInt_t>(usCycN));
         const Double_t usDefMax = muFilterDet->GetConfParOr("MuFilter/TOFPETQDCMaxScaleUs", tofpet.qdcMaxScale);
         const Double_t usDefNom = muFilterDet->GetConfParOr("MuFilter/TOFPETQDCNomRangeUs", -1.0f);
         if (plane <= 1) {
             tofpet.qdcMaxScale = muFilterDet->GetConfParOr("MuFilter/TOFPETQDCMaxScaleUs01", usDefMax);
             tofpet.qdcNomRange_LSB = muFilterDet->GetConfParOr("MuFilter/TOFPETQDCNomRangeUs01", usDefNom);
             tofpet.qdc_d = muFilterDet->GetConfParOr("MuFilter/TOFPETQdcDUs01", tofpet.qdc_d);
         } else if (plane == 2) {
             tofpet.qdcMaxScale = muFilterDet->GetConfParOr("MuFilter/TOFPETQDCMaxScaleUs2", usDefMax);
             tofpet.qdcNomRange_LSB = muFilterDet->GetConfParOr("MuFilter/TOFPETQDCNomRangeUs2", usDefNom);
             tofpet.qdc_d = muFilterDet->GetConfParOr("MuFilter/TOFPETQdcDUs2", tofpet.qdc_d);
         } else if (plane == 3) {
             tofpet.qdcMaxScale = muFilterDet->GetConfParOr("MuFilter/TOFPETQDCMaxScaleUs3", usDefMax);
             tofpet.qdcNomRange_LSB = muFilterDet->GetConfParOr("MuFilter/TOFPETQDCNomRangeUs3", usDefNom);
             tofpet.qdc_d = muFilterDet->GetConfParOr("MuFilter/TOFPETQdcDUs3", tofpet.qdc_d);
         } else {
             tofpet.qdcMaxScale = muFilterDet->GetConfParOr("MuFilter/TOFPETQDCMaxScaleUs4", usDefMax);
             tofpet.qdcNomRange_LSB = muFilterDet->GetConfParOr("MuFilter/TOFPETQDCNomRangeUs4", usDefNom);
             tofpet.qdc_d = muFilterDet->GetConfParOr("MuFilter/TOFPETQdcDUs4", tofpet.qdc_d);
         }
     } else if (bar.subsystem == 2) {
         tofpet.thrT1_mV = muFilterDet->GetConfParOr("MuFilter/TOFPETThrT1DsMv", tofpet.thrT1_mV);
         tofpet.thrT2_mV = muFilterDet->GetConfParOr("MuFilter/TOFPETThrT2DsMv", tofpet.thrT2_mV);
         tofpet.thrE_mV  = muFilterDet->GetConfParOr("MuFilter/TOFPETThrEDsMv",  tofpet.thrE_mV);
         if (detID % 1000 > 59) {
             const Int_t dsvCycN = muFilterDet->GetConfParIOr("MuFilter/TOFPETQDCIntgCyclesDsV",
                                      muFilterDet->GetConfParIOr("MuFilter/TOFPETQDCIntgCycles", 25));
             tofpet.qdcIntgCycles = TOFPET::DecodeQdcIntgClocks(static_cast<UInt_t>(dsvCycN));
             tofpet.qdc_d = muFilterDet->GetConfParOr("MuFilter/TOFPETQdcDDsV", tofpet.qdc_d);
             tofpet.qdcMaxScale = muFilterDet->GetConfParOr("MuFilter/TOFPETQDCMaxScaleDsV", tofpet.qdcMaxScale);
             tofpet.qdcNomRange_LSB = muFilterDet->GetConfParOr("MuFilter/TOFPETQDCNomRangeDsV", -1.0f);
         } else {
             const Int_t dshCycN = muFilterDet->GetConfParIOr("MuFilter/TOFPETQDCIntgCyclesDsH",
                                      muFilterDet->GetConfParIOr("MuFilter/TOFPETQDCIntgCycles", 25));
             tofpet.qdcIntgCycles = TOFPET::DecodeQdcIntgClocks(static_cast<UInt_t>(dshCycN));
             tofpet.qdc_d = muFilterDet->GetConfParOr("MuFilter/TOFPETQdcDDsH", tofpet.qdc_d);
             tofpet.qdcMaxScale = muFilterDet->GetConfParOr("MuFilter/TOFPETQDCMaxScaleDsH", tofpet.qdcMaxScale);
             tofpet.qdcNomRange_LSB = muFilterDet->GetConfParOr("MuFilter/TOFPETQDCNomRangeDsH", -1.0f);
         }
     }
     const Double_t cmAlpha = (bar.subsystem == 1) ? muFilterDet->GetConfParOr("MuFilter/TOFPETCmLoadAlphaUs", 0.0f)
                            : ((bar.subsystem == 2) ? muFilterDet->GetConfParOr("MuFilter/TOFPETCmLoadAlphaDs", 0.0f) : 0.0f);
     if (cmAlpha > 0.0 && planePromptPhotons > 0.0) {
         tofpet.g_t = tofpet.g_t / (1.0 + cmAlpha * planePromptPhotons);
     }

     const Bool_t skipShortUs = (muFilterDet->GetConfParIOr("MuFilter/SkipShortUs", 0) != 0);
     const Double_t sipmGainScale = muFilterDet->GetConfParOr("MuFilter/SiPMGainScale", 1.0f);
     const Double_t optScaleVeto  = muFilterDet->GetConfParOr(("MuFilter/OpticalScaleVetoPl" + pStr).c_str(),
                                    muFilterDet->GetConfParOr("MuFilter/OpticalScaleVeto", 1.0f));
     const Double_t optScaleUsL   = muFilterDet->GetConfParOr(("MuFilter/OpticalScaleUsPl" + pStr + "Left").c_str(),
                                    bar.hasGelLeft ? muFilterDet->GetConfParOr("MuFilter/OpticalScaleUsGel", 1.0f)
                                                   : muFilterDet->GetConfParOr("MuFilter/OpticalScaleUsAir", 1.0f));
     const Double_t optScaleUsR   = muFilterDet->GetConfParOr(("MuFilter/OpticalScaleUsPl" + pStr + "Right").c_str(),
                                    bar.hasGelRight ? muFilterDet->GetConfParOr("MuFilter/OpticalScaleUsGel", 1.0f)
                                                    : muFilterDet->GetConfParOr("MuFilter/OpticalScaleUsAir", 1.0f));
     const Double_t optScaleUsSm  = muFilterDet->GetConfParOr("MuFilter/OpticalScaleUsSmall", optScaleUsL);
     const Double_t optScaleDs    = (detID % 1000 > 59)
                                  ? muFilterDet->GetConfParOr("MuFilter/OpticalScaleDsV", muFilterDet->GetConfParOr("MuFilter/OpticalScaleDs", 1.0f))
                                  : muFilterDet->GetConfParOr(("MuFilter/OpticalScaleDsHPl" + pStr).c_str(),
                                    muFilterDet->GetConfParOr("MuFilter/OpticalScaleDsH", muFilterDet->GetConfParOr("MuFilter/OpticalScaleDs", 1.0f)));

     const Double_t qdcOffVeto  = muFilterDet->GetConfParOr(("MuFilter/QdcOffsetVt" + pStr).c_str(), 0.0f);
     const Double_t qdcOffUsL   = muFilterDet->GetConfParOr(("MuFilter/QdcOffsetUsPl" + pStr + "Left").c_str(), 0.0f);
     const Double_t qdcOffUsR   = muFilterDet->GetConfParOr(("MuFilter/QdcOffsetUsPl" + pStr + "Right").c_str(), 0.0f);
     const Double_t qdcOffUsSm  = muFilterDet->GetConfParOr("MuFilter/QdcOffsetUsSmall", 0.0f);
     const Double_t qdcOffDs    = (detID % 1000 > 59)
                                ? muFilterDet->GetConfParOr("MuFilter/QdcOffsetDsV", 0.0f)
                                : muFilterDet->GetConfParOr(("MuFilter/QdcOffsetDsHPl" + pStr).c_str(),
                                  muFilterDet->GetConfParOr("MuFilter/QdcOffsetDsH", 0.0f));

     std::unordered_set<int> maskedLocalChs;
     const TString maskedSpec = muFilterDet->GetConfParSOr("MuFilter/MaskedChannels", "");
     if (!maskedSpec.IsNull() && maskedSpec.Length() > 0) {
         std::stringstream ss(maskedSpec.Data());
         std::string tok;
         while (std::getline(ss, tok, ',')) {
             const size_t sep = tok.find(':');
             if (sep == std::string::npos) continue;
             try {
                 if (std::stoi(tok.substr(0, sep)) == detID) {
                     maskedLocalChs.insert(std::stoi(tok.substr(sep + 1)));
                 }
             } catch (...) {}
         }
     }

     // Parse per-channel relative optical scales "detID:hwCh=scale,..." once and cache by spec string
     static std::string cachedChScaleSpec;
     static std::unordered_map<Long64_t, Double_t> chScaleMap;
     const TString chScaleTStr = muFilterDet->GetConfParSOr("MuFilter/OpticalScaleChMap", "");
     const std::string curChScaleSpec = (!chScaleTStr.IsNull() && chScaleTStr.Length() > 0) ? chScaleTStr.Data() : "";
     if (curChScaleSpec != cachedChScaleSpec) {
         chScaleMap.clear();
         cachedChScaleSpec = curChScaleSpec;
         if (!curChScaleSpec.empty()) {
             std::stringstream ss(curChScaleSpec);
             std::string tok;
             while (std::getline(ss, tok, ',')) {
                 const size_t colon = tok.find(':');
                 const size_t eq = tok.find('=');
                 if (colon == std::string::npos || eq == std::string::npos || eq <= colon + 1) continue;
                 try {
                     const Int_t d = std::stoi(tok.substr(0, colon));
                     const Int_t c = std::stoi(tok.substr(colon + 1, eq - colon - 1));
                     const Double_t val = std::stod(tok.substr(eq + 1));
                     chScaleMap[static_cast<Long64_t>(d) * 100LL + static_cast<Long64_t>(c)] = val;
                 } catch (...) {}
             }
         }
     }
     auto lookupChScale = [&](Int_t hwCh) -> Double_t {
         if (chScaleMap.empty()) return 1.0;
         const auto it = chScaleMap.find(static_cast<Long64_t>(detID) * 100LL + static_cast<Long64_t>(hwCh));
         return (it != chScaleMap.end()) ? it->second : 1.0;
     };

     const Double_t qdcGateNs = tofpet.QDCIntegrationWindowNs();

     Double_t totalPhotonsLeft = 0.;
     Double_t totalPhotonsRight = 0.;
     Double_t earliestTimeLeftNs = 1e20;
     Double_t earliestTimeRightNs = 1e20;
     Double_t earliestSpreadLeftNs = 0.;
     Double_t earliestSpreadRightNs = 0.;
     std::vector<std::pair<Double_t, Double_t>> timedPhotonsLeft;
     std::vector<std::pair<Double_t, Double_t>> timedPhotonsRight;
     timedPhotonsLeft.reserve(mcPoints.size());
     if (nSides > 1) {
         timedPhotonsRight.reserve(mcPoints.size());
     }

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

     const Bool_t useParticleQuenching = (muFilterDet->GetConfParIOr("MuFilter/UseParticleQuenching", 1) != 0);
     for (const MuFilterPoint* point : mcPoints) {
         const Double_t visibleEnergyMeV = MuFilterBar::ResolveVisibleEnergyMeV(
             point->GetEnergyLoss() / ShipUnit::MeV,
             point->GetVisibleEnergyLoss() / ShipUnit::MeV,
             point->HasVisibleEnergyLoss(),
             point->PdgCode(), point->GetPx(), point->GetPy(), point->GetPz(),
             bar.thickness, useParticleQuenching);
         const TVector3 hitPos(point->GetX(), point->GetY(), point->GetZ());
         const Double_t distToLeftCm = (leftEndPos - hitPos).Mag() / ShipUnit::cm;
         const Double_t distToRightCm = (rightEndPos - hitPos).Mag() / ShipUnit::cm;
         const Double_t hitTimeNs = point->GetTime() / ShipUnit::ns;

         const LightTransportResult transportLeft = bar.Transport(distToLeftCm, visibleEnergyMeV, kFALSE);
         const Double_t arrivalLeftNs = hitTimeNs + distToLeftCm / effSpeedLeftCmNs;
         timedPhotonsLeft.emplace_back(arrivalLeftNs, transportLeft.nExit);
         if (arrivalLeftNs < earliestTimeLeftNs) {
             earliestTimeLeftNs = arrivalLeftNs;
             earliestSpreadLeftNs = transportLeft.directTimeSpread;
         }

         if (nSides > 1) {
             const LightTransportResult transportRight = bar.Transport(distToRightCm, visibleEnergyMeV, kTRUE);
             const Double_t arrivalRightNs = hitTimeNs + distToRightCm / effSpeedRightCmNs;
             timedPhotonsRight.emplace_back(arrivalRightNs, transportRight.nExit);
             if (arrivalRightNs < earliestTimeRightNs) {
                 earliestTimeRightNs = arrivalRightNs;
                 earliestSpreadRightNs = transportRight.directTimeSpread;
             }
         }
     }

     const Double_t evWindowNs = tofpet.eventWindowNs;
     std::vector<std::vector<std::pair<Double_t, Double_t>>> leftChanPulses(nSiPMs);
     std::vector<std::vector<std::pair<Double_t, Double_t>>> rightChanPulses(nSides > 1 ? nSiPMs : 0);
     std::vector<Int_t> leftPromptCells(nSiPMs, 0);
     std::vector<Int_t> rightPromptCells(nSides > 1 ? nSiPMs : 0, 0);

     if (earliestTimeLeftNs < 1e19) {
         std::vector<std::pair<Double_t, Double_t>> groupedLeft;
         for (const auto& tp : timedPhotonsLeft) {
             if (evWindowNs > 0. && (tp.first - earliestTimeLeftNs) > evWindowNs + qdcGateNs) {
                 continue;
             }
             groupedLeft.push_back(tp);
         }
         std::sort(groupedLeft.begin(), groupedLeft.end(),
                   [](const auto& a, const auto& b) { return a.first < b.first; });
         std::vector<std::pair<Double_t, Double_t>> mergedLeft;
         for (const auto& tp : groupedLeft) {
             if (!mergedLeft.empty() && (tp.first - mergedLeft.back().first) <= 0.5) {
                 mergedLeft.back().second += tp.second;
             } else {
                 mergedLeft.push_back(tp);
             }
         }
         const Double_t t0Left = mergedLeft.front().first;
         for (const auto& mp : mergedLeft) {
             const std::vector<Double_t> phCh = bar.ChannelIncidentPhotons(mp.second, kFALSE);
             for (unsigned int ch = 0; ch < nSiPMs; ++ch) {
                 const Bool_t isSm = (bar.subsystem == 1 && isShort(static_cast<Int_t>(ch)));
                 if ((skipShortUs && isSm) || maskedLocalChs.count(static_cast<int>(ch))) {
                     continue;
                 }
                 SiPM sipmLeft = bar.leftSiPMs[ch];
                 sipmLeft.gainScale = sipmGainScale;
                 Double_t scaleLeft = 1.0;
                 if (bar.subsystem == 0) scaleLeft = optScaleVeto;
                 else if (bar.subsystem == 1) scaleLeft = isSm ? optScaleUsSm : optScaleUsL;
                 else if (bar.subsystem == 2) scaleLeft = optScaleDs;
                 scaleLeft *= lookupChScale(static_cast<Int_t>(ch));
                 const SiPMResponse resp = sipmLeft.Detect(phCh[ch] * scaleLeft, qdcGateNs);
                 if (resp.chargePC > 0.) {
                     leftChanPulses[ch].emplace_back(mp.first, resp.chargePC);
                     if (mp.first - t0Left < 12.0) leftPromptCells[ch] += resp.nFiredCells;
                 }
             }
         }
     }
     if (nSides > 1 && earliestTimeRightNs < 1e19) {
         std::vector<std::pair<Double_t, Double_t>> groupedRight;
         for (const auto& tp : timedPhotonsRight) {
             if (evWindowNs > 0. && (tp.first - earliestTimeRightNs) > evWindowNs + qdcGateNs) {
                 continue;
             }
             groupedRight.push_back(tp);
         }
         std::sort(groupedRight.begin(), groupedRight.end(),
                   [](const auto& a, const auto& b) { return a.first < b.first; });
         std::vector<std::pair<Double_t, Double_t>> mergedRight;
         for (const auto& tp : groupedRight) {
             if (!mergedRight.empty() && (tp.first - mergedRight.back().first) <= 0.5) {
                 mergedRight.back().second += tp.second;
             } else {
                 mergedRight.push_back(tp);
             }
         }
         const Double_t t0Right = mergedRight.front().first;
         for (const auto& mp : mergedRight) {
             const std::vector<Double_t> phCh = bar.ChannelIncidentPhotons(mp.second, kTRUE);
             for (unsigned int ch = 0; ch < nSiPMs; ++ch) {
                 const Bool_t isSm = (bar.subsystem == 1 && isShort(static_cast<Int_t>(ch)));
                 if ((skipShortUs && isSm) || maskedLocalChs.count(static_cast<int>(ch + nSiPMs))) {
                     continue;
                 }
                 SiPM sipmRight = bar.rightSiPMs[ch];
                 sipmRight.gainScale = sipmGainScale;
                 Double_t scaleRight = 1.0;
                 if (bar.subsystem == 0) scaleRight = optScaleVeto;
                 else if (bar.subsystem == 1) scaleRight = isSm ? optScaleUsSm : optScaleUsR;
                 else if (bar.subsystem == 2) scaleRight = optScaleDs;
                 scaleRight *= lookupChScale(static_cast<Int_t>(ch + nSiPMs));
                 const SiPMResponse resp = sipmRight.Detect(phCh[ch] * scaleRight, qdcGateNs);
                 if (resp.chargePC > 0.) {
                     rightChanPulses[ch].emplace_back(mp.first, resp.chargePC);
                     if (mp.first - t0Right < 12.0) rightPromptCells[ch] += resp.nFiredCells;
                 }
             }
         }
     }

     // SiPM photon-to-avalanche response -> TOFPET2C time-domain ASIC digitization
     for (Int_t i = 0; i < 16; ++i) { fMasked[i] = kFALSE; }
     bool anyFired = false;
     for (unsigned int ch = 0; ch < nSiPMs; ++ch) {
         const Bool_t isSm = (bar.subsystem == 1 && isShort(static_cast<Int_t>(ch)));
         TOFPET tpLeft = tofpet;
         if (bar.subsystem == 0) tpLeft.qdcOffset = qdcOffVeto;
         else if (bar.subsystem == 1) {
             tpLeft.qdcOffset = isSm ? qdcOffUsSm : qdcOffUsL;
             if (isSm) {
                 tpLeft.thrT1_mV = thrT1UsSmall_mV;
                 tpLeft.thrT2_mV = thrT2UsSmall_mV;
                 tpLeft.thrE_mV  = thrEUsSmall_mV;
             }
         } else if (bar.subsystem == 2) tpLeft.qdcOffset = qdcOffDs;
         const Double_t photonSpreadLeftNs = std::hypot(earliestSpreadLeftNs, bar.leftSiPMs[ch].sptr);
         const TOFPETRawHit rawLeft = tpLeft.DigitizeWaveform(
             leftChanPulses[ch], 0, static_cast<uint8_t>(ch), 0, leftPromptCells[ch], photonSpreadLeftNs);
         fMasked[ch] = rawLeft.maskedBySat;
         if (rawLeft.accepted && !rawLeft.maskedBySat) {
             signals[ch] = rawLeft.calibratedQDC;
             times[ch] = rawLeft.calibratedTimeNs;
             anyFired = true;
         }

         if (nSides > 1) {
             TOFPET tpRight = tofpet;
             if (bar.subsystem == 0) tpRight.qdcOffset = qdcOffVeto;
             else if (bar.subsystem == 1) {
                 tpRight.qdcOffset = isSm ? qdcOffUsSm : qdcOffUsR;
                 if (isSm) {
                     tpRight.thrT1_mV = thrT1UsSmall_mV;
                     tpRight.thrT2_mV = thrT2UsSmall_mV;
                     tpRight.thrE_mV  = thrEUsSmall_mV;
                 }
             } else if (bar.subsystem == 2) tpRight.qdcOffset = qdcOffDs;
             const Double_t photonSpreadRightNs = std::hypot(earliestSpreadRightNs, bar.rightSiPMs[ch].sptr);
             const TOFPETRawHit rawRight = tpRight.DigitizeWaveform(
                 rightChanPulses[ch], 1, static_cast<uint8_t>(ch), 0, rightPromptCells[ch], photonSpreadRightNs);
             fMasked[ch + nSiPMs] = rawRight.maskedBySat;
             if (rawRight.accepted && !rawRight.maskedBySat) {
                 signals[ch + nSiPMs] = rawRight.calibratedQDC;
                 times[ch + nSiPMs] = rawRight.calibratedTimeNs;
                 anyFired = true;
             }
         }
     }
     flag = anyFired;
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

