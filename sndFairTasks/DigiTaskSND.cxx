 #include <TClonesArray.h>           // or TClonesArray
 #include <TGenericClassInfo.h>      // for TGenericClassInfo
 #include <TMath.h>                  // for Sqrt
 #include <TRandom.h>                // for TRandom, gRandom
 #include <TFile.h>
 #include <TROOT.h>
 #include <iostream>                 // for operator<<, basic_ostream, endl
 #include <algorithm>                // std::sort
 #include <cmath>                    // std::floor, std::hypot
 #include <sstream>                  // std::stringstream
 #include <unordered_map>            // std::unordered_map
 #include <unordered_set>            // std::unordered_set
 #include <vector>                   // std::vector
 #include "TDatabasePDG.h"
 #include "TParticlePDG.h"
 #include "FairMCEventHeader.h"      // for FairMCEventHeader
 #include "FairLink.h"               // for FairLink
 #include "FairRunSim.h"             // for FairRunSim
 #include "FairRunAna.h"             // for FairRunAna
 #include "FairRootManager.h"        // for FairRootManager
 #include "DigiTaskSND.h"   	     // for Digitization
 #include "ScifiPoint.h"	     // for SciFi Point
 #include "Scifi.h"	             // for SciFi detector
 #include "MuFilterPoint.h"	     // for Muon Filter Point
 #include "sndScifiHit.h"	     // for SciFi Hit
 #include "MuFilterHit.h"	     // for Muon Filter Hit
 #include "sndCluster.h"	     // for Clusters
 #include "Hit2MCPoints.h"           // for linking hits to true MC points
 #include "MuFilter.h"               // for MuFilter detector & LUTs
 #include "MuFilterBar.h"            // for MuFilterBar::Transport & QuenchParticleDeposit
 #include "ShipUnit.h"               // for ShipUnit::ns, cm, MeV

using std::map;
using std::vector;
using std::pair;
using std::make_pair;

DigiTaskSND::DigiTaskSND()
    : FairTask("DigTaskSND")
    , fScifiPointArray(nullptr)
    , fMuFilterPointArray(nullptr)
    , fEventHeader(nullptr)
    , fScifiDigiHitArray(nullptr)
    , fScifiClusterArray(nullptr)
    , fMuFilterDigiHitArray(nullptr)
    , fScifiHit2MCPointsArray(nullptr)
    , fMuFilterHit2MCPointsArray(nullptr)
    , fMakeClusterScifi(true)
    , fCopyEmulsionPoints(false)
{}

DigiTaskSND::~DigiTaskSND() {}

InitStatus DigiTaskSND::Init()
{
    FairRootManager* ioman = FairRootManager::Instance();
    if (!ioman) {
        LOG(FATAL) << "DigiTaskSND::Init: RootManager not instantiated!";
    }

    // Get the SciFi detector and sipm to fibre mapping
    scifi = dynamic_cast<Scifi*> (gROOT->GetListOfGlobals()->FindObject("Scifi") );
    scifi->SiPMmapping();
    fibresSiPM = scifi->GetSiPMmap();
    siPMFibres = scifi->GetFibresMap();

    // Get event header
    // Try classic FairRoot approach first
    fMCEventHeader = static_cast<FairMCEventHeader*> (ioman->GetObject("MCEventHeader."));	
    // .. with a safety net for trailing dots mischief
    if ( fMCEventHeader == nullptr ) {
       fMCEventHeader = static_cast<FairMCEventHeader*>(gROOT->FindObjectAny("MCEventHeader."));
    }
    // To ensure the header is updated per newly read event.
    ioman->GetInTree()->SetBranchAddress("MCEventHeader.", &fMCEventHeader);
    LOG(INFO) << "MCEventHeader. branch is found";

    // Get input MC points
    fScifiPointArray = static_cast<TClonesArray*>(ioman->GetObject("ScifiPoint"));
    fvetoPointArray = static_cast<TClonesArray*>(ioman->GetObject("vetoPoint"));
    fEmulsionPointArray = static_cast<TClonesArray*>(ioman->GetObject("EmulsionDetPoint"));
    fMuFilterPointArray = static_cast<TClonesArray*>(ioman->GetObject("MuFilterPoint"));
    if (!fScifiPointArray and !fMuFilterPointArray) {
        LOG(ERROR) << "No Scifi and no MuFilter MC Point array!";
        return kERROR;
    }
    // copy branches from input file:
    fMCTrackArray = static_cast<TClonesArray*>(ioman->GetObject("MCTrack"));
    ioman->Register("MCTrack", "ShipMCTrack", fMCTrackArray, kTRUE);
    ioman->Register("vetoPoint", "vetoPoints", fvetoPointArray, kTRUE);
    ioman->Register("EmulsionDetPoint", "EmulsionDetPoints", fEmulsionPointArray, fCopyEmulsionPoints);
    ioman->Register("ScifiPoint", "ScifiPoints", fScifiPointArray, kTRUE);
    ioman->Register("MuFilterPoint", "MuFilterPoints", fMuFilterPointArray, kTRUE);
 
    // Event header
    fEventHeader = new SNDLHCEventHeader();
    ioman->Register("EventHeader.", "sndEventHeader", fEventHeader, kTRUE);

    // Create and register output array - for SciFi and MuFilter
    fScifiDigiHitArray = new TClonesArray("sndScifiHit");
    ioman->Register("Digi_ScifiHits", "DigiScifiHit_det", fScifiDigiHitArray, kTRUE);
    // Branche containing links to MC truth info
    fScifiHit2MCPointsArray = new TClonesArray("Hit2MCPoints");
    ioman->Register("Digi_ScifiHits2MCPoints", "DigiScifiHits2MCPoints_det", fScifiHit2MCPointsArray, kTRUE);
    fScifiHit2MCPointsArray->BypassStreamer(kTRUE);
    if ( fMakeClusterScifi )  {
       fScifiClusterArray = new TClonesArray("sndCluster");
       ioman->Register("Cluster_Scifi", "ScifiCluster_det", fScifiClusterArray, kTRUE);
    }
    fMuFilterDigiHitArray = new TClonesArray("MuFilterHit");
    ioman->Register("Digi_MuFilterHits", "DigiMuFilterHit_det", fMuFilterDigiHitArray, kTRUE);
    // Branche containing links to MC truth info
    fMuFilterHit2MCPointsArray = new TClonesArray("Hit2MCPoints");
    ioman->Register("Digi_MuFilterHits2MCPoints", "DigiMuFilterHits2MCPoints_det", fMuFilterHit2MCPointsArray, kTRUE);
    fMuFilterHit2MCPointsArray->BypassStreamer(kTRUE);
    
    return kSUCCESS;
}

void DigiTaskSND::Exec(Option_t* /*opt*/)
{

    fScifiDigiHitArray->Clear("C");
    if (fMakeClusterScifi) fScifiClusterArray->Clear("C");
    fScifiHit2MCPointsArray->Clear("C");
    fMuFilterDigiHitArray->Clear("C");
    fMuFilterHit2MCPointsArray->Clear("C");

    // Set event header
    fEventHeader->SetRunId(fMCEventHeader->GetRunID());
    fEventHeader->SetEventNumber(fMCEventHeader->GetEventID());
    fEventHeader->SetBunchType(101);

    // Digitize MC points if any
    if (fMuFilterPointArray) digitizeMuFilter();
    if (fScifiPointArray) digitizeScifi();
    applyEventWindow();
    if (fScifiPointArray) applyScifiCommonModeDroop();
    if (fScifiPointArray && fMakeClusterScifi) clusterScifi();
}

void DigiTaskSND::applyEventWindow()
{
    const TOFPET tpScifi = scifi ? scifi->GetTOFPET() : TOFPET();
    const Int_t scifiMaxRelCycles = tpScifi.EventWindowCycles();
    const Double_t clkPeriodNs = (tpScifi.clockFreqMHz > 0.) ? (1000.0 / tpScifi.clockFreqMHz) : 6.25;
    MuFilter* muFilterDet = dynamic_cast<MuFilter*>(gROOT->GetListOfGlobals()->FindObject("MuFilter"));

    Long64_t t0Coarse = std::numeric_limits<Long64_t>::max();
    bool hasAny = false;

    if (fScifiDigiHitArray) {
        for (int i = 0, n = fScifiDigiHitArray->GetEntries(); i < n; ++i) {
            auto* h = static_cast<sndScifiHit*>(fScifiDigiHitArray->At(i));
            if (!h || !h->isValid() || h->GetTime(0) < 0.) {
                continue;
            }
            const Long64_t tc = static_cast<Long64_t>(std::floor(h->GetTime(0) / clkPeriodNs));
            if (!hasAny || tc < t0Coarse) {
                t0Coarse = tc;
                hasAny = true;
            }
        }
    }
    if (fMuFilterDigiHitArray) {
        for (int i = 0, n = fMuFilterDigiHitArray->GetEntries(); i < n; ++i) {
            auto* h = static_cast<MuFilterHit*>(fMuFilterDigiHitArray->At(i));
            if (!h || !h->isValid()) {
                continue;
            }
            for (const auto& kv : h->GetAllTimes(kTRUE, kTRUE, kTRUE)) {
                const Long64_t tc = static_cast<Long64_t>(std::floor(kv.second / clkPeriodNs));
                if (!hasAny || tc < t0Coarse) {
                    t0Coarse = tc;
                    hasAny = true;
                }
            }
        }
    }
    if (!hasAny) {
        return;
    }

    if (fScifiDigiHitArray && scifiMaxRelCycles >= 0) {
        for (int i = 0, n = fScifiDigiHitArray->GetEntries(); i < n; ++i) {
            auto* h = static_cast<sndScifiHit*>(fScifiDigiHitArray->At(i));
            if (!h || !h->isValid() || h->GetTime(0) < 0.) {
                continue;
            }
            const Long64_t rel = static_cast<Long64_t>(std::floor(h->GetTime(0) / clkPeriodNs)) - t0Coarse;
            if (rel < 0 || rel > scifiMaxRelCycles) {
                h->setInvalid();
            }
        }
    }
    if (fMuFilterDigiHitArray) {
        bool removedAny = false;
        for (int i = 0, n = fMuFilterDigiHitArray->GetEntries(); i < n; ++i) {
            auto* h = static_cast<MuFilterHit*>(fMuFilterDigiHitArray->At(i));
            if (!h || !h->isValid()) {
                continue;
            }
            const Int_t sub = h->GetSystem() - 1;
            const TOFPET tpMf = (muFilterDet && sub >= 0 && sub <= 2) ? muFilterDet->GetTOFPET(sub) : TOFPET::MakeMuon();
            const Int_t mfMaxRelCycles = tpMf.EventWindowCycles();
            if (mfMaxRelCycles >= 0) {
                const Double_t mfClkPeriodNs = (tpMf.clockFreqMHz > 0.) ? (1000.0 / tpMf.clockFreqMHz) : clkPeriodNs;
                for (const auto& kv : h->GetAllTimes(kTRUE, kTRUE, kTRUE)) {
                    const Long64_t rel = static_cast<Long64_t>(std::floor(kv.second / mfClkPeriodNs)) - t0Coarse;
                    if (rel < 0 || rel > mfMaxRelCycles) {
                        h->SetMasked(kv.first);
                    }
                }
            }
            if (h->GetAllSignals(kTRUE, kFALSE, kTRUE).empty()) {
                fMuFilterDigiHitArray->RemoveAt(i);
                removedAny = true;
            }
        }
        if (removedAny) {
            fMuFilterDigiHitArray->Compress();
        }
    }
}

void DigiTaskSND::applyScifiCommonModeDroop()
{
    if (!scifi || !fScifiDigiHitArray) {
        return;
    }
    const Double_t cmPedAlpha = scifi->GetConfParOr("Scifi/TOFPETCmPedAlpha", 0.0f);
    const Double_t cmNoiseAlpha = scifi->GetConfParOr("Scifi/TOFPETCmNoiseAlpha", 0.0f);
    if (cmPedAlpha <= 0.0 && cmNoiseAlpha <= 0.0) {
        return;
    }

    auto asic64Key = [](Int_t did) -> Int_t {
        return (did / 1000) * 2 + (did % 1000) / 64;
    };

    const Int_t nHits = fScifiDigiHitArray->GetEntries();
    std::unordered_map<Int_t, Int_t> asicHits;
    asicHits.reserve(nHits + 16);
    for (Int_t i = 0; i < nHits; ++i) {
        auto* h = static_cast<sndScifiHit*>(fScifiDigiHitArray->At(i));
        if (!h || !h->isValid()) {
            continue;
        }
        asicHits[asic64Key(h->GetDetectorID())] += 1;
    }

    for (Int_t i = 0; i < nHits; ++i) {
        auto* h = static_cast<sndScifiHit*>(fScifiDigiHitArray->At(i));
        if (!h || !h->isValid()) {
            continue;
        }
        const Int_t nAct = std::max(0, asicHits[asic64Key(h->GetDetectorID())] - 1);
        if (nAct <= 0) {
            continue;
        }
        Double_t dQdc = 0.0;
        if (cmPedAlpha > 0.0) {
            dQdc -= cmPedAlpha * static_cast<Double_t>(nAct);
        }
        if (cmNoiseAlpha > 0.0 && gRandom) {
            dQdc += gRandom->Gaus(0.0, cmNoiseAlpha * static_cast<Double_t>(nAct));
        }
        h->AddSignalShift(dQdc);
    }
}

void DigiTaskSND::digitizeScifi()
{
    if (!scifi || !fScifiPointArray) {
        return;
    }

    const bool useV5Waveform = (scifi->GetConfParOr("Scifi/UseWaveformV5", 0.0f) != 0.0f);
    if (!useV5Waveform) {
        // Legacy per-channel hit construction (SNDSW_MUFI_DIGI_PROFILE=orig)
        map<int, pair<vector<ScifiPoint*>, vector<float>> > hitContainer{};
        Hit2MCPoints mcLinks;
        map<pair<int, int>, double> mcPoints{};
        map<int, double> norm{};
        int globsipmChan{}, detID{};
        int locFibreID{};

        for (int k = 0, kEnd = fScifiPointArray->GetEntries(); k < kEnd; k++)
        {
            ScifiPoint* point = static_cast<ScifiPoint*>(fScifiPointArray->At(k));
            if (!point) continue;
            detID = point->GetDetectorID();
            locFibreID = detID%100000;
            if(siPMFibres.count(locFibreID)==0) continue;
            double dE{};
            float weight{};
            for (auto sipmChan : siPMFibres[locFibreID])
            {
                globsipmChan = int(detID/100000)*100000+sipmChan.first;
                weight = sipmChan.second[0];
                hitContainer[globsipmChan].first.push_back(point);
                hitContainer[globsipmChan].second.push_back(weight);
                dE = point->GetEnergyLoss()*weight;
                mcPoints[make_pair(globsipmChan, k)] = dE;
                norm[globsipmChan]+= dE;
            }
        }
        int index = 0;
        for (auto it = hitContainer.begin(); it != hitContainer.end(); it++){
            new ((*fScifiDigiHitArray)[index]) sndScifiHit(it->first, hitContainer[it->first].first, hitContainer[it->first].second);
            index++;
            for (auto mcit = mcPoints.begin(); mcit != mcPoints.end(); mcit++){
                if(it->first == mcit->first.first) mcLinks.Add(it->first, mcit->first.second, mcPoints[make_pair(it->first, mcit->first.second)]/norm[it->first]);
            }
        }
        new((*fScifiHit2MCPointsArray)[0]) Hit2MCPoints(mcLinks);
        return;
    }

    const ScifiFiber& fiber = scifi->GetFiber();
    const SiPM& refSipm = scifi->GetSiPM();
    const TOFPET& tpBase = scifi->GetTOFPET();
    const Double_t cachedPeak = std::max(1e-4, tpBase.ConvolvedPeakPerNs());

    const Double_t optScale = scifi->GetConfParOr("Scifi/OpticalScale", 1.0f);
    const Double_t pXtalkAdj = scifi->GetConfParOr("Scifi/SiPMPXtalkAdj", 0.0f);
    const Double_t cmLoadAlpha = scifi->GetConfParOr("Scifi/TOFPETCmLoadAlpha", 0.0f);
    const Double_t vOverDroopAlpha = scifi->GetConfParOr("Scifi/SiPMVOverDroopAlpha", 0.0f);
    const Double_t pdeScale = scifi->GetConfParOr("Scifi/SiPMPdeScale", 1.0f);
    const Double_t pCtScale = scifi->GetConfParOr("Scifi/SiPMPCtScale", 1.0f);
    const Double_t pAp = scifi->GetConfParOr("Scifi/SiPMPAp", -1.0f);
    const Double_t tauRecSipmNs = scifi->GetConfParOr("Scifi/SiPMTauRecNs", -1.0f * Float_t(ShipUnit::ns)) / ShipUnit::ns;
    const Double_t gainScale = scifi->GetConfParOr("Scifi/SiPMGainScale", 1.0f);
    const Double_t vOverBase = refSipm.vOver;
    const Double_t evWindowNs = tpBase.eventWindowNs;
    const Double_t qdcGateNs = tpBase.QDCIntegrationWindowNs();
    const Double_t decayNs = tpBase.tauScintDecayNs;
    const Double_t fiberLenCm = (fiber.length > 0.)
                              ? fiber.length
                              : (scifi->GetConfParOr("Scifi/fiber_length", 39.0f * Float_t(ShipUnit::cm)) / ShipUnit::cm);

    std::unordered_set<int> maskedSet;
    const TString maskedSpec = scifi->GetConfParSOr("Scifi/MaskedChannels", "");
    if (!maskedSpec.IsNull() && maskedSpec.Length() > 0) {
        std::stringstream ss(maskedSpec.Data());
        std::string tok;
        while (std::getline(ss, tok, ',')) {
            if (tok.empty()) continue;
            try {
                maskedSet.insert(std::stoi(tok));
            } catch (...) {}
        }
    }

    const Int_t nPts = fScifiPointArray->GetEntries();
    Hit2MCPoints mcLinks;
    if (nPts == 0) {
        new((*fScifiHit2MCPointsArray)[0]) Hit2MCPoints(mcLinks);
        return;
    }

    Double_t t0Pts = 1e30;
    for (Int_t k = 0; k < nPts; ++k) {
        auto* pt = static_cast<ScifiPoint*>(fScifiPointArray->At(k));
        if (!pt) continue;
        const Double_t ptNs = pt->GetTime() / ShipUnit::ns;
        if (ptNs < t0Pts) t0Pts = ptNs;
    }
    if (t0Pts > 1e20) t0Pts = 0.0;

    std::unordered_map<int, TVector3> sipmEndCache;
    auto getSiPMReadoutEnd = [this, &sipmEndCache](int sipmDid) -> const TVector3& {
        auto it = sipmEndCache.find(sipmDid);
        if (it != sipmEndCache.end()) {
            return it->second;
        }
        TVector3 endA, endB;
        scifi->GetSiPMPosition(sipmDid, endA, endB);
        const int ori = (sipmDid / 100000) % 10;
        return sipmEndCache.emplace(sipmDid, (ori == 0) ? endA : endB).first->second;
    };

    TDatabasePDG* pdgDB = TDatabasePDG::Instance();
    auto isNeutralHadron = [pdgDB](Int_t pdg) -> bool {
        if (pdg == 2112 || std::abs(pdg) == 2112 || std::abs(pdg) == 3122 ||
            std::abs(pdg) == 310 || std::abs(pdg) == 130) {
            return true;
        }
        if (pdg != 22 && std::abs(pdg) != 111 && pdgDB) {
            if (auto* part = pdgDB->GetParticle(pdg)) {
                if (part->Charge() == 0.0) {
                    return true;
                }
            }
        }
        return false;
    };

    struct BinAcc {
        Double_t sumPh = 0.0;
        Double_t sumWT = 0.0;
        Double_t maxSpr = 0.0;
    };
    std::map<int, std::map<int, BinAcc>> chanBins;
    std::unordered_map<int, std::vector<std::pair<int, Double_t>>> mcPtsByDet;
    std::unordered_map<int, Double_t> normByDet;

    for (Int_t k = 0; k < nPts; ++k) {
        auto* pt = static_cast<ScifiPoint*>(fScifiPointArray->At(k));
        if (!pt) continue;

        const Int_t fdid = pt->GetDetectorID();
        const Int_t locFibreID = fdid % 100000;
        auto itF = siPMFibres.find(locFibreID);
        if (itF == siPMFibres.end()) continue;

        const Double_t rawE = pt->GetEnergyLoss();
        const Double_t edMeV = rawE / ShipUnit::MeV;
        if (edMeV <= 0.0) continue;

        const Int_t didBase = (fdid / 100000) * 100000;
        const Int_t ori = (fdid / 100000) % 10;
        const Int_t pdg = pt->PdgCode();
        const Bool_t hasVis = pt->HasVisibleEnergyLoss();
        const Bool_t neutralHad = isNeutralHadron(pdg);

        Double_t preVisBaseMeV = -1.0;
        Double_t dEdxMeVCm = 2.0;
        if (hasVis) {
            preVisBaseMeV = neutralHad ? (0.05 * edMeV) : (pt->GetVisibleEnergyLoss() / ShipUnit::MeV);
        } else {
            const Double_t px = pt->GetPx();
            const Double_t py = pt->GetPy();
            const Double_t pz = pt->GetPz();
            const Double_t pTot = std::sqrt(px * px + py * py + pz * pz);
            const Double_t pT = (ori == 0) ? std::hypot(py, pz) : std::hypot(px, pz);
            const Double_t chordCm = 0.022 * std::min(10.0, std::max(1.0, pTot / std::max(1e-6, pT)));
            dEdxMeVCm = edMeV / std::max(1e-4, chordCm);
        }

        const TVector3 pos(pt->GetX(), pt->GetY(), pt->GetZ());
        const Double_t ptNs = pt->GetTime() / ShipUnit::ns;

        for (const auto& kvF : itF->second) {
            const Int_t sipmDid = didBase + kvF.first;
            const Double_t w = kvF.second[0];
            if (w <= 0.0) continue;

            const Double_t dE = rawE * w;
            mcPtsByDet[sipmDid].emplace_back(k, dE);
            normByDet[sipmDid] += dE;

            if (maskedSet.count(sipmDid)) continue;

            const Double_t visMeV = hasVis ? (preVisBaseMeV * w)
                                           : ScifiFiber::QuenchEnergyDeposit(edMeV * w, dEdxMeVCm, pdg);
            if (visMeV <= 0.0) continue;

            const TVector3& endPos = getSiPMReadoutEnd(sipmDid);
            const Double_t distCm = std::min(fiberLenCm, std::max(0.0, (pos - endPos).Mag() / ShipUnit::cm));
            const ScifiTransportResult tr = fiber.Transport(distCm, visMeV);
            if (tr.nExit <= 0.0) continue;

            const Double_t tAbs = ptNs + std::max(0.0, tr.meanTransitTime - decayNs);
            const Int_t slBin = static_cast<Int_t>(std::floor((tAbs - t0Pts) / 0.5));
            BinAcc& acc = chanBins[sipmDid][slBin];
            acc.sumPh += tr.nExit;
            acc.sumWT += tr.nExit * tAbs;
            if (tr.directTimeSpread > acc.maxSpr) {
                acc.maxSpr = tr.directTimeSpread;
            }
        }
    }

    struct Slice {
        Double_t tNs;
        Double_t ph;
        Double_t sprNs;
    };
    struct ChanRec {
        Int_t did;
        std::vector<Slice> slices;
    };

    std::vector<ChanRec> chanRecs;
    chanRecs.reserve(chanBins.size());
    std::unordered_map<Int_t, Double_t> chipLoadMap;
    if (cmLoadAlpha > 0.0 || vOverDroopAlpha > 0.0) {
        chipLoadMap.reserve(chanBins.size() + 16);
    }

    for (const auto& kvDet : chanBins) {
        ChanRec rec;
        rec.did = kvDet.first;
        rec.slices.reserve(kvDet.second.size());
        Double_t sumPhDet = 0.0;
        for (const auto& kvB : kvDet.second) {
            const BinAcc& acc = kvB.second;
            if (acc.sumPh <= 0.0) continue;
            rec.slices.push_back({acc.sumWT / acc.sumPh, acc.sumPh, acc.maxSpr});
            sumPhDet += acc.sumPh;
        }
        if (!rec.slices.empty()) {
            if (cmLoadAlpha > 0.0 || vOverDroopAlpha > 0.0) {
                chipLoadMap[rec.did / 1000] += sumPhDet * optScale * refSipm.pde;
            }
            chanRecs.push_back(std::move(rec));
        }
    }

    auto makeConfiguredSiPM = [&](Double_t vOverEff) -> SiPM {
        SiPM s = refSipm;
        s.SetVOver(vOverEff);
        s.gainScale = gainScale;
        s.pde = std::min(1.0, std::max(0.01, s.pde * pdeScale));
        s.pCt = std::min(0.90, std::max(0.0, s.pCt * pCtScale));
        if (pAp >= 0.0) s.pAp = pAp;
        if (tauRecSipmNs > 0.0) s.tauRec = tauRecSipmNs;
        return s;
    };

    struct ChanWave {
        Double_t spr = 0.0;
        Double_t gtEff = 3000.0;
        Int_t nPrompt = 0;
        std::vector<std::pair<Double_t, Double_t>> pulses;
    };
    std::map<Int_t, ChanWave> waveMap;

    for (const auto& rec : chanRecs) {
        const Int_t did = rec.did;
        Double_t chipLoad = 0.0;
        if (cmLoadAlpha > 0.0 || vOverDroopAlpha > 0.0) {
            auto itLoad = chipLoadMap.find(did / 1000);
            if (itLoad != chipLoadMap.end()) {
                chipLoad = itLoad->second;
            }
        }
        const Double_t gtEff = (cmLoadAlpha > 0.0) ? (tpBase.g_t / (1.0 + cmLoadAlpha * chipLoad)) : tpBase.g_t;
        const SiPM sipm = (vOverDroopAlpha > 0.0)
                        ? makeConfiguredSiPM(std::max(0.8, vOverBase / (1.0 + vOverDroopAlpha * chipLoad)))
                        : refSipm;

        const Double_t cutNs = (evWindowNs > 0.0) ? (evWindowNs + qdcGateNs) : 450.0;
        const Double_t tEarliest = rec.slices.front().tNs;
        Double_t totalPh = 0.0;
        for (const auto& sl : rec.slices) {
            if (sl.tNs - tEarliest > cutNs) break;
            totalPh += sl.ph;
        }
        if (totalPh <= 0.0) continue;

        const Double_t maxExpPE = totalPh * optScale * sipm.pde * (1.0 + 3.0 * sipm.pCt);
        const Double_t q1peCheckPC = sipm.gain * sipm.gainScale * 1.602176634e-7;
        const Double_t maxCheckPE = maxExpPE + 6.0 * std::sqrt(std::max(1.0, maxExpPE)) + 4.0;
        const Double_t minThr = std::max(tpBase.thrT1_mV, tpBase.requireT2 ? tpBase.thrT2_mV : 0.0);
        if ((maxCheckPE * q1peCheckPC * cachedPeak * gtEff + 6.0 * tpBase.vNoiseT_mV < minThr) &&
            (pXtalkAdj <= 0.0 || maxExpPE < 0.2)) {
            continue;
        }

        ChanWave& cw = waveMap[did];
        cw.gtEff = gtEff;
        cw.spr = std::hypot(rec.slices.front().sprNs, sipm.sptr);

        const Int_t localCh = did % 1000;
        const Int_t chipHalf = localCh / 64;
        const Double_t q1peEff = q1peCheckPC;

        for (const auto& sl : rec.slices) {
            if (sl.tNs - tEarliest > cutNs) break;
            const Double_t nInc = sl.ph * optScale;
            if (nInc <= 0.0) continue;

            const SiPMResponse resp = sipm.Detect(nInc, qdcGateNs);
            if (resp.chargePC > 0.0) {
                cw.pulses.emplace_back(sl.tNs, resp.chargePC);
                if (sl.tNs - tEarliest < 12.0) {
                    cw.nPrompt += resp.nFiredCells;
                }
            }
            if (pXtalkAdj > 0.0 && resp.nFiredCells > 0 && gRandom) {
                const Double_t muXt = pXtalkAdj * static_cast<Double_t>(resp.nFiredCells);
                for (Int_t dCh : {-1, 1}) {
                    const Int_t nbCh = localCh + dCh;
                    if (nbCh < 0 || nbCh >= 128 || (nbCh / 64) != chipHalf) continue;
                    const Int_t nXt = gRandom->Poisson(muXt);
                    if (nXt <= 0) continue;
                    const Int_t nbDid = did + dCh;
                    if (maskedSet.count(nbDid)) continue;
                    Int_t totNb = nXt;
                    if (sipm.pCt > 0.0) {
                        totNb += gRandom->Binomial(nXt, sipm.pCt);
                    }
                    const Double_t qXt = static_cast<Double_t>(totNb) * q1peEff;
                    ChanWave& nbcw = waveMap[nbDid];
                    if (nbcw.gtEff <= 0.0 || nbcw.spr <= 0.0) {
                        nbcw.gtEff = gtEff;
                        nbcw.spr = std::hypot(rec.slices.front().sprNs, sipm.sptr);
                    }
                    nbcw.pulses.emplace_back(sl.tNs, qXt);
                    if (sl.tNs - tEarliest < 12.0) {
                        nbcw.nPrompt += totNb;
                    }
                }
            }
        }
    }

    Int_t index = 0;
    for (auto& kv : waveMap) {
        const Int_t did = kv.first;
        ChanWave& cw = kv.second;
        if (cw.pulses.empty() || maskedSet.count(did)) continue;

        std::sort(cw.pulses.begin(), cw.pulses.end(),
                  [](const auto& a, const auto& b) { return a.first < b.first; });
        size_t widx = 0;
        for (size_t k = 1; k < cw.pulses.size(); ++k) {
            if (cw.pulses[k].first - cw.pulses[widx].first < 0.1) {
                cw.pulses[widx].second += cw.pulses[k].second;
            } else {
                ++widx;
                cw.pulses[widx] = cw.pulses[k];
            }
        }
        cw.pulses.resize(widx + 1);

        TOFPET tp = tpBase;
        tp.g_t = (cw.gtEff > 0.0) ? cw.gtEff : tpBase.g_t;
        const TOFPETRawHit raw = tp.DigitizeWaveform(
            cw.pulses,
            static_cast<uint8_t>((did / 10000) % 10),
            static_cast<uint8_t>(did & 63),
            0,
            cw.nPrompt,
            cw.spr
        );
        if (raw.accepted && !raw.maskedBySat) {
            new ((*fScifiDigiHitArray)[index]) sndScifiHit(
                did,
                static_cast<Float_t>(raw.calibratedQDC),
                static_cast<Float_t>(raw.calibratedTimeNs),
                kTRUE
            );
            ++index;

            const auto itMc = mcPtsByDet.find(did);
            const auto itNrm = normByDet.find(did);
            if (itMc != mcPtsByDet.end() && itNrm != normByDet.end() && itNrm->second > 0.0) {
                const Double_t invNrm = 1.0 / itNrm->second;
                for (const auto& ptPair : itMc->second) {
                    mcLinks.Add(did, ptPair.first, ptPair.second * invNrm);
                }
            }
        }
    }
    new((*fScifiHit2MCPointsArray)[0]) Hit2MCPoints(mcLinks);
}

void DigiTaskSND::clusterScifi()
{    
    map<int, int > hitDict{};
    vector<int> hitList{};
    vector<int> tmp{};
    int index{}, ncl{}, cprev{}, c{}, last{}, first{}, N{};
    
    for (int k = 0, kEnd = fScifiDigiHitArray->GetEntries(); k < kEnd; k++) {
        sndScifiHit* d = static_cast<sndScifiHit*>(fScifiDigiHitArray->At(k));
        if (!d->isValid()) continue;
        hitDict[d->GetDetectorID()] = k ;
        hitList.push_back(d->GetDetectorID());
    }
    if (hitList.size() > 0)
    {
       sort(hitList.begin(), hitList.end()); 
       tmp.push_back(hitList[0]);
       cprev = hitList[0];
       ncl = 0;
       last = hitList.size()-1;
       vector<sndScifiHit*> hitlist{};
       for (int i =0; i<hitList.size(); i++)
       {
            if (i==0 && hitList.size()>1) continue;
            c = hitList[i];
            if (c-cprev ==1) tmp.push_back(c);
            if (c-cprev !=1 || c==hitList[last]){
                first = tmp[0];
                N = tmp.size();
                hitlist.clear();
                for (int j=0; j<tmp.size(); j++)
                {
                    sndScifiHit* aHit = static_cast<sndScifiHit*>(fScifiDigiHitArray->At(hitDict[tmp[j]]));
                    hitlist.push_back(aHit);
                }
                new ((*fScifiClusterArray)[index]) sndCluster(first, N, hitlist, scifi);
                index++;
                if (c!=hitList[last])
                {
                   ncl++;
                   tmp.clear();
                   tmp.push_back(c);
                }
            }
            cprev = c;
        }
     } 
}

void DigiTaskSND::digitizeMuFilter()
{
    // a map with detID and vector(list) of points
    map<int, vector<MuFilterPoint*> > hitContainer{};
    Hit2MCPoints mcLinks;
    map<pair<int, int>, double> mcPoints{};
    map<int, double> norm{};
    int detID{};
    Double_t t0EvNs = 1e30;

    // Fill the map
    for (int k = 0, kEnd = fMuFilterPointArray->GetEntries(); k < kEnd; k++) {
        MuFilterPoint* point = static_cast<MuFilterPoint*>(fMuFilterPointArray->At(k));
        if (!point) continue;
        // Collect all hits in same detector element
        detID = point->GetDetectorID();
        hitContainer[detID].push_back(point);
        mcPoints[make_pair(detID, k)] = point->GetEnergyLoss();
        norm[detID]+= point->GetEnergyLoss();
        const Double_t ptNs = point->GetTime() / ShipUnit::ns;
        if (ptNs < t0EvNs) t0EvNs = ptNs;
    }

    auto planeKey = [](int d) -> int {
        const int sys = d / 10000;
        if (sys == 1) return 10 + (d / 1000) % 10;
        if (sys == 2) return 20 + (d / 1000) % 10;
        return (d % 1000 >= 60) ? 31 : 30;
    };
    std::unordered_map<int, Double_t> planePromptPhotons;
    MuFilter* muFilterDet = dynamic_cast<MuFilter*>(gROOT->GetListOfGlobals()->FindObject("MuFilter"));
    if (muFilterDet && t0EvNs < 1e29) {
        const Double_t alphaUs = muFilterDet->GetConfParOr("MuFilter/TOFPETCmLoadAlphaUs", 0.0f);
        const Double_t alphaDs = muFilterDet->GetConfParOr("MuFilter/TOFPETCmLoadAlphaDs", 0.0f);
        if (alphaUs > 0.0 || alphaDs > 0.0) {
            const Double_t vGel = muFilterDet->GetConfParOr("MuFilter/EffPropSpeedGel", 13.75f * Float_t(ShipUnit::cm / ShipUnit::ns)) / (ShipUnit::cm / ShipUnit::ns);
            const Double_t vAir = muFilterDet->GetConfParOr("MuFilter/EffPropSpeedAir", 14.60f * Float_t(ShipUnit::cm / ShipUnit::ns)) / (ShipUnit::cm / ShipUnit::ns);
            for (const auto& kv : hitContainer) {
                const int d = kv.first;
                const int sys = d / 10000;
                if ((sys == 2 && alphaUs <= 0.0) || (sys == 3 && alphaDs <= 0.0) || (sys != 2 && sys != 3)) {
                    continue;
                }
                const MuFilterBar& bar = muFilterDet->GetBar(d);
                TVector3 leftEnd, rightEnd;
                muFilterDet->GetPosition(d, leftEnd, rightEnd);
                const Double_t spdL = bar.hasGelLeft ? vGel : vAir;
                const Double_t spdR = bar.hasGelRight ? vGel : vAir;
                Double_t promptSum = 0.0;
                for (const MuFilterPoint* pt : kv.second) {
                    Double_t visMeV = 0.0;
                    if (pt->HasVisibleEnergyLoss()) {
                        visMeV = pt->GetVisibleEnergyLoss() / ShipUnit::MeV;
                    } else {
                        const Double_t pMag = std::sqrt(pt->GetPx()*pt->GetPx() + pt->GetPy()*pt->GetPy() + pt->GetPz()*pt->GetPz());
                        const Double_t cosTh = (pMag > 0.) ? std::max(0.1, std::abs(pt->GetPz()) / pMag) : 1.0;
                        const Double_t pathCm = (bar.thickness > 0.) ? (bar.thickness / cosTh) : 1.0;
                        visMeV = MuFilterBar::QuenchParticleDeposit(pt->GetEnergyLoss() / ShipUnit::MeV, pt->PdgCode(), pMag, pathCm);
                    }
                    const TVector3 pos(pt->GetX(), pt->GetY(), pt->GetZ());
                    const Double_t dL = (leftEnd - pos).Mag() / ShipUnit::cm;
                    const Double_t dR = (rightEnd - pos).Mag() / ShipUnit::cm;
                    const Double_t tPt = pt->GetTime() / ShipUnit::ns;
                    if ((tPt + dL / spdL) - t0EvNs <= 25.0) {
                        promptSum += bar.Transport(dL, visMeV, kFALSE).nExit;
                    }
                    if (bar.nSides > 1 && (tPt + dR / spdR) - t0EvNs <= 25.0) {
                        promptSum += bar.Transport(dR, visMeV, kTRUE).nExit;
                    }
                }
                planePromptPhotons[planeKey(d)] += promptSum;
            }
        }
    }

    int index = 0;
    // Loop over entries of the hitContainer map and collect all hits in same detector element
    for (auto it = hitContainer.begin(); it != hitContainer.end(); it++){
        const auto itLoad = planePromptPhotons.find(planeKey(it->first));
        const Double_t plLoad = (itLoad != planePromptPhotons.end()) ? itLoad->second : 0.0;
        MuFilterHit* created = new ((*fMuFilterDigiHitArray)[index]) MuFilterHit(it->first, it->second, plLoad);
        if (!created->isValid()) {
            fMuFilterDigiHitArray->RemoveAt(index);
            continue;
        }
        index++;
        for (auto mcit = mcPoints.begin(); mcit != mcPoints.end(); mcit++){
            if(it->first == mcit->first.first) mcLinks.Add(it->first, mcit->first.second, mcPoints[make_pair(it->first, mcit->first.second)]/norm[it->first]);
        }
    }
    fMuFilterDigiHitArray->Compress();
    new((*fMuFilterHit2MCPointsArray)[0]) Hit2MCPoints(mcLinks); 
}
