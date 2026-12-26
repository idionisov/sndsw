 #include <TClonesArray.h>           // or TClonesArray
 #include <TGenericClassInfo.h>      // for TGenericClassInfo
 #include <TMath.h>                  // for Sqrt
 #include <TRandom.h>                // for TRandom, gRandom
 #include <TFile.h>
 #include <TROOT.h>
 #include <iostream>                 // for operator<<, basic_ostream, endl
 #include <algorithm>                // std::sort
 #include <unordered_map>            // std::unordered_map
 #include <vector>                   // std::vector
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

void DigiTaskSND::digitizeScifi()
{
    // a map containing fibreID and vector(list) of points and weights
    map<int, pair<vector<ScifiPoint*>, vector<float>> > hitContainer{};
    Hit2MCPoints mcLinks;
    map<pair<int, int>, double> mcPoints{};
    map<int, double> norm{};
    int globsipmChan{}, detID{};
    int locFibreID{};
    
    // Fill the map
    for (int k = 0, kEnd = fScifiPointArray->GetEntries(); k < kEnd; k++)
    {
        ScifiPoint* point = static_cast<ScifiPoint*>(fScifiPointArray->At(k));
        if (!point) continue;
        // Collect all hits in same SiPM channel
        detID = point->GetDetectorID();
        locFibreID = detID%100000;
        // Check if locFibreID in a dead area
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
    }// End filling map
    int index = 0;
    // Loop over entries of the hitContainer map and collect all hits in same detector element
    for (auto it = hitContainer.begin(); it != hitContainer.end(); it++){
        new ((*fScifiDigiHitArray)[index]) sndScifiHit(it->first, hitContainer[it->first].first, hitContainer[it->first].second);
        index++;
        for (auto mcit = mcPoints.begin(); mcit != mcPoints.end(); mcit++){
            if(it->first == mcit->first.first) mcLinks.Add(it->first, mcit->first.second, mcPoints[make_pair(it->first, mcit->first.second)]/norm[it->first]);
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
