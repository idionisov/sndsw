#include "RawDigiTaskSND.h"

#include <TROOT.h>
#include <TRandom.h>
#include <TVector3.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>

#include "FairLogger.h"
#include "FairRootManager.h"
#include "MuFilterBar.h"
#include "MuFilterPoint.h"
#include "ScifiFiber.h"
#include "ScifiPoint.h"
#include "ShipUnit.h"
#include "SiPM.h"
#include "boardMappingParser.h"
#include "nlohmann/json.hpp"

RawDigiTaskSND::RawDigiTaskSND() : FairTask("RawDigiTaskSND") {}

RawDigiTaskSND::~RawDigiTaskSND() = default;

Bool_t RawDigiTaskSND::LoadMappings()
{
    std::string sndswRoot;
    if (const char* envRoot = std::getenv("SNDSW_ROOT")) {
        sndswRoot = envRoot;
    }
    if (fConfigDir.empty()) {
        fConfigDir = "/eos/user/i/idioniso/Digi/ti18/config";
    }

    if (!fTpMap.LoadFromRunDir(fConfigDir)) {
        LOG(WARNING) << "RawDigiTaskSND: could not load TOFPETConfigMap from " << fConfigDir;
    }

    std::ifstream jf(fConfigDir + "/board_mapping.json");
    if (!jf.is_open()) {
        LOG(ERROR) << "RawDigiTaskSND: cannot open " << fConfigDir << "/board_mapping.json";
        return kFALSE;
    }
    nlohmann::json j;
    jf >> j;
    auto parsed = getBoardMapping(j);
    const auto& scifiBoards = std::get<0>(parsed);
    const auto& mufiBoards = std::get<1>(parsed);

    auto parseBoardId = [](const std::string& s, UInt_t& outBid) -> Bool_t {
        try {
            const auto pos = s.rfind('_');
            const std::string numStr = (pos != std::string::npos) ? s.substr(pos + 1) : s;
            outBid = static_cast<UInt_t>(std::stoul(numStr));
            return kTRUE;
        } catch (...) {
            return kFALSE;
        }
    };

    fRevScifiBoards.clear();
    if (scifiBoards.count("Scifi")) {
        for (const auto& bkv : scifiBoards.at("Scifi")) {
            UInt_t bid = 0;
            if (!parseBoardId(bkv.first, bid)) continue;
            for (const auto& skv : bkv.second) {
                fRevScifiBoards[skv.first][skv.second] = bid;
            }
        }
    }

    static const std::map<std::string, UInt_t> slotBase = {{"A", 0}, {"B", 2}, {"C", 4}, {"D", 6}};
    fRevMufiBoards.clear();
    if (mufiBoards.count("MuFilter")) {
        for (const auto& bkv : mufiBoards.at("MuFilter")) {
            UInt_t bid = 0;
            if (!parseBoardId(bkv.first, bid)) continue;
            for (const auto& skv : bkv.second) {
                const std::string& slot = skv.first;
                auto itSlot = slotBase.find(slot);
                if (itSlot != slotBase.end()) {
                    fRevMufiBoards[skv.second] = {bid, itSlot->second};
                }
            }
        }
    }

    fOffMap.clear();
    for (int s = 1; s <= 2; ++s) {
        fOffMap["Veto_" + std::to_string(s) + "Left"] = {10000 + (s - 1) * 1000, 8, 2};
        fOffMap["Veto_" + std::to_string(s) + "Right"] = {10000 + (s - 1) * 1000, 8, 2};
    }
    fOffMap["Veto_3Vert"] = {10000 + 2000 + 6, -8, 1};
    for (int s = 1; s <= 5; ++s) {
        fOffMap["US_" + std::to_string(s) + "Left"] = {20000 + (s - 1) * 1000 + 9, -8, 2};
        fOffMap["US_" + std::to_string(s) + "Right"] = {20000 + (s - 1) * 1000 + 9, -8, 2};
    }
    for (int s = 1; s <= 4; ++s) {
        fOffMap["DS_" + std::to_string(s) + "Vert"] = {30000 + (s - 1) * 1000 + 119, -1, 1};
        if (s <= 3) {
            fOffMap["DS_" + std::to_string(s) + "Left"] = {30000 + (s - 1) * 1000 + 59, -1, 2};
            fOffMap["DS_" + std::to_string(s) + "Right"] = {30000 + (s - 1) * 1000 + 59, -1, 2};
        }
    }

    const std::string geomDir = sndswRoot.empty() ? (fConfigDir + "/..") : (sndswRoot + "/geometry");
    const std::vector<std::pair<std::string, std::string>> sysCsvs = {
        {"Veto", geomDir + "/Veto_SiPM_mapping.csv"},
        {"US", geomDir + "/BM_SiPM_mapping.csv"},
        {"DS", geomDir + "/DS_SiPM_mapping.csv"},
    };
    fMufiSiPMMap.clear();
    for (const auto& sc : sysCsvs) {
        std::ifstream cf(sc.second);
        if (!cf.is_open()) {
            LOG(ERROR) << "RawDigiTaskSND: cannot open " << sc.second;
            return kFALSE;
        }
        std::string line;
        std::getline(cf, line);
        while (std::getline(cf, line)) {
            if (line.empty()) continue;
            std::stringstream ss(line);
            std::string tok;
            std::vector<std::string> cols;
            while (std::getline(ss, tok, ',')) cols.push_back(tok);
            if (cols.size() < 5) continue;
            try {
                const Int_t sipm = std::stoi(cols[0]);
                const UInt_t tp = static_cast<UInt_t>(std::stoul(cols[3]));
                const UInt_t ch = static_cast<UInt_t>(std::stoul(cols[4]));
                fMufiSiPMMap[sc.first][sipm] = {tp, ch};
            } catch (...) {
                continue;
            }
        }
    }
    return kTRUE;
}

InitStatus RawDigiTaskSND::Init()
{
    FairRootManager* ioman = FairRootManager::Instance();
    if (!ioman) {
        LOG(ERROR) << "RawDigiTaskSND: FairRootManager not instantiated";
        return kERROR;
    }

    fScifiPointArray = static_cast<TClonesArray*>(ioman->GetObject("ScifiPoint"));
    fMuFilterPointArray = static_cast<TClonesArray*>(ioman->GetObject("MuFilterPoint"));
    fMCEventHeader = static_cast<FairMCEventHeader*>(ioman->GetObject("MCEventHeader."));

    fScifi = dynamic_cast<Scifi*>(gROOT->GetListOfGlobals()->FindObject("Scifi"));
    fMuFilter = dynamic_cast<MuFilter*>(gROOT->GetListOfGlobals()->FindObject("MuFilter"));
    if (!fScifi || !fMuFilter) {
        LOG(ERROR) << "RawDigiTaskSND: Scifi or MuFilter detector not found in globals";
        return kERROR;
    }
    fScifi->SiPMmapping();
    fSiPMFibres = fScifi->GetFibresMap();

    if (!LoadMappings()) {
        return kERROR;
    }
    if (!fWriter.Open(fRawOutFile)) {
        LOG(ERROR) << "RawDigiTaskSND: cannot open output raw file " << fRawOutFile;
        return kERROR;
    }

    const TOFPET& tpRef = fScifi->GetTOFPET();
    const Double_t winNs = (fEventWindowOverrideNs >= 0.) ? fEventWindowOverrideNs : tpRef.eventWindowNs;
    fWriter.SetEventWindow(winNs, tpRef.clockFreqMHz);
    fEvtCounter = 0;
    return kSUCCESS;
}

Bool_t RawDigiTaskSND::MapScifiChannel(Int_t gSipmId, UInt_t& boardId, UInt_t& tpId, UInt_t& tpCh) const
{
    const Int_t s = gSipmId / 1000000;
    const Int_t mat = (gSipmId % 100000) / 10000;
    const Int_t ori = (gSipmId % 1000000) / 100000;
    const Int_t chan = gSipmId % 1000;
    const Int_t sipm = (gSipmId % 10000) / 1000;
    const Int_t sipmChannel = chan + sipm * 128;

    const std::string station = "M" + std::to_string(s) + (ori == 0 ? "Y" : "X");
    auto itSt = fRevScifiBoards.find(station);
    if (itSt == fRevScifiBoards.end()) return kFALSE;
    auto itMat = itSt->second.find(mat);
    if (itMat == itSt->second.end()) return kFALSE;

    boardId = itMat->second;
    tpId = static_cast<UInt_t>(sipmChannel / 64);
    tpCh = static_cast<UInt_t>(sipmChannel % 64);
    return kTRUE;
}

Bool_t RawDigiTaskSND::MapMuFilterChannel(Int_t detId, Int_t chIdx, Int_t nSiPMs, UInt_t& boardId, UInt_t& tpId, UInt_t& tpCh) const
{
    const Int_t sub = detId / 10000;
    const Int_t plane = (detId / 1000) % 10;
    const Int_t bar = detId % 1000;
    std::string sysName;
    if (sub == 1) sysName = "Veto";
    else if (sub == 2) sysName = "US";
    else if (sub == 3) sysName = "DS";
    else return kFALSE;

    std::string side;
    if ((sub == 3 && bar > 59) || (sub == 1 && plane == 2)) side = "Vert";
    else if (chIdx < nSiPMs) side = "Left";
    else side = "Right";

    const std::string tag = sysName + "_" + std::to_string(plane + 1) + side;
    auto itB = fRevMufiBoards.find(tag);
    auto itO = fOffMap.find(tag);
    auto itS = fMufiSiPMMap.find(sysName);
    if (itB == fRevMufiBoards.end() || itO == fOffMap.end() || itS == fMufiSiPMMap.end()) {
        return kFALSE;
    }

    const Int_t direction = itO->second[1] / nSiPMs;
    const Int_t sipmChannel = ((detId - itO->second[0]) / direction) * nSiPMs + (chIdx % nSiPMs) + 1;
    auto itCh = itS->second.find(sipmChannel);
    if (itCh == itS->second.end()) {
        return kFALSE;
    }
    boardId = itB->second.boardId;
    tpId = itB->second.slotBase + itCh->second.tofpetHalf;
    tpCh = itCh->second.channel;
    return kTRUE;
}

UInt_t RawDigiTaskSND::NextTac(UInt_t boardId, UInt_t tpId, UInt_t tpCh)
{
    const UInt_t key = (boardId << 16) | (tpId << 8) | tpCh;
    const UInt_t tac = fTacCounter[key];
    fTacCounter[key] = (tac + 1) % 4;
    return tac;
}

void RawDigiTaskSND::Exec(Option_t* /*opt*/)
{
    fWriter.BeginEvent(1000LL + static_cast<Long64_t>(fEvtCounter) * 100LL, fEvtCounter, 0ULL);
    ++fEvtCounter;

    // 1. SciFi
    if (fScifiPointArray) {
        const ScifiFiber& fiber = fScifi->GetFiber();
        const SiPM& sipm = fScifi->GetSiPM();
        const TOFPET& tpCfg = fScifi->GetTOFPET();
        tpCfg.UpdatePulseCache(); // fill the tables once, before the per-channel copies
        const Double_t optScale = fScifi->GetConfParOr("Scifi/OpticalScale", 1.0f);
        const Double_t sigSpeed = fScifi->GetConfParOr("Scifi/signalSpeed", 17.45f * Float_t(ShipUnit::cm / ShipUnit::ns)) / (ShipUnit::cm / ShipUnit::ns);
        const Double_t qdcGateNs = tpCfg.QDCIntegrationWindowNs();

        std::map<Int_t, std::vector<std::pair<ScifiPoint*, Float_t>>> bySipm;
        for (int k = 0, kEnd = fScifiPointArray->GetEntries(); k < kEnd; ++k) {
            auto* pt = static_cast<ScifiPoint*>(fScifiPointArray->At(k));
            if (!pt) continue;
            const Int_t did = pt->GetDetectorID();
            const Int_t locF = did % 100000;
            auto itF = fSiPMFibres.find(locF);
            if (itF == fSiPMFibres.end()) continue;
            for (const auto& sc : itF->second) {
                const Int_t gSipm = (did / 100000) * 100000 + sc.first;
                bySipm[gSipm].emplace_back(pt, sc.second[0]);
            }
        }

        TVector3 a, b;
        for (const auto& kv : bySipm) {
            const Int_t gSipm = kv.first;
            const bool isVert = ((gSipm / 100000) % 10) == 1;
            Double_t earliestToA = 1e20;
            Double_t earliestDisp = 0.;
            std::vector<std::pair<Double_t, Double_t>> timedPhotons;
            timedPhotons.reserve(kv.second.size());

            for (const auto& pw : kv.second) {
                ScifiPoint* pt = pw.first;
                const Float_t w = pw.second;
                Double_t eVis = 0.;
                if (pt->HasVisibleEnergyLoss()) {
                    eVis = (pt->GetVisibleEnergyLoss() * w) / ShipUnit::MeV;
                } else {
                    const Double_t eRaw = pt->GetEnergyLoss() / ShipUnit::MeV;
                    const Double_t pMag = std::sqrt(pt->GetPx() * pt->GetPx() + pt->GetPy() * pt->GetPy() + pt->GetPz() * pt->GetPz());
                    const Double_t ct = (pMag > 0.) ? std::max(0.1, std::abs(pt->GetPz()) / pMag) : 1.0;
                    const Double_t path = (fiber.rCore > 0.) ? (2.0 * fiber.rCore) / ct : 0.022 / ct;
                    eVis = ScifiFiber::QuenchEnergyDeposit(eRaw * w, eRaw / path);
                }
                TVector3 imp(pt->GetX(), pt->GetY(), pt->GetZ());
                fScifi->GetSiPMPosition(pt->GetDetectorID(), a, b);
                const Double_t distCm = (isVert ? (b - imp).Mag() : (imp - a).Mag()) / ShipUnit::cm;
                const ScifiTransportResult tr = fiber.Transport(distCm, eVis);
                const Double_t tArr = pt->GetTime() / ShipUnit::ns + distCm / sigSpeed;
                timedPhotons.emplace_back(tArr, tr.nExit);
                if (tArr < earliestToA) {
                    earliestToA = tArr;
                    earliestDisp = tr.directTimeSpread;
                }
            }
            Double_t incPhot = 0.;
            for (const auto& tpPair : timedPhotons) {
                if (qdcGateNs <= 0. || tpPair.first <= earliestToA + qdcGateNs) {
                    incPhot += tpPair.second;
                }
            }
            const SiPMResponse resp = sipm.Detect(incPhot * optScale, qdcGateNs);
            if (resp.chargePC <= 0.) continue;

            UInt_t bid = 0, tpid = 0, tpch = 0;
            if (!MapScifiChannel(gSipm, bid, tpid, tpch)) continue;
            const UInt_t tac = NextTac(bid, tpid, tpch);
            TOFPET tp = tpCfg;
            if (const TOFPET* cal = fTpMap.Find(bid, tpid, tpch, tac)) {
                tp.tdc_a = cal->tdc_a; tp.tdc_b = cal->tdc_b; tp.tdc_c = cal->tdc_c;
                tp.tdc_chi2 = cal->tdc_chi2; tp.tdc_dof = cal->tdc_dof;
                tp.qdc_a = cal->qdc_a; tp.qdc_b = cal->qdc_b; tp.qdc_c = cal->qdc_c;
                tp.qdc_d = cal->qdc_d; tp.qdc_e = cal->qdc_e;
                tp.qdc_chi2 = cal->qdc_chi2; tp.qdc_dof = cal->qdc_dof;
            }
            const Double_t photonSpreadNs = std::hypot(earliestDisp, sipm.sptr);
            const TOFPETRawHit raw = tp.Digitize(earliestToA, resp.chargePC, static_cast<uint8_t>(tpid), static_cast<uint8_t>(tpch), static_cast<uint8_t>(tac),
                                                 resp.nFiredCells, photonSpreadNs);
            fWriter.AddHit(bid, raw, tp.clockFreqMHz);
        }
    }

    // 2. MuFilter
    if (fMuFilterPointArray) {
        const Double_t vAir = fMuFilter->GetConfParOr("MuFilter/EffPropSpeedAir", 14.60f * Float_t(ShipUnit::cm / ShipUnit::ns)) / (ShipUnit::cm / ShipUnit::ns);
        const Double_t vGel = fMuFilter->GetConfParOr("MuFilter/EffPropSpeedGel", 13.75f * Float_t(ShipUnit::cm / ShipUnit::ns)) / (ShipUnit::cm / ShipUnit::ns);
        const Double_t optVeto = fMuFilter->GetConfParOr("MuFilter/OpticalScaleVeto", 1.0f);
        const Double_t optUsGel = fMuFilter->GetConfParOr("MuFilter/OpticalScaleUsGel", 1.0f);
        const Double_t optUsAir = fMuFilter->GetConfParOr("MuFilter/OpticalScaleUsAir", 1.0f);
        const Double_t optDs = fMuFilter->GetConfParOr("MuFilter/OpticalScaleDs", 1.0f);

        std::map<Int_t, std::vector<MuFilterPoint*>> byDet;
        for (int k = 0, kEnd = fMuFilterPointArray->GetEntries(); k < kEnd; ++k) {
            auto* pt = static_cast<MuFilterPoint*>(fMuFilterPointArray->At(k));
            if (pt) byDet[pt->GetDetectorID()].push_back(pt);
        }

        TVector3 posL, posR;
        for (const auto& kv : byDet) {
            const Int_t did = kv.first;
            const MuFilterBar& bar = fMuFilter->GetBar(did);
            const TOFPET& tpCfg = fMuFilter->GetTOFPET(bar.subsystem);
            tpCfg.UpdatePulseCache(); // fill the tables once, before the per-channel copies
            const Double_t qdcGateNs = tpCfg.QDCIntegrationWindowNs();

            fMuFilter->GetPosition(did, posL, posR);
            const Double_t vL = bar.hasGelLeft ? vGel : vAir;
            const Double_t vR = bar.hasGelRight ? vGel : vAir;

            Double_t tL = 1e20, tR = 1e20, sL = 0., sR = 0.;
            std::vector<std::pair<Double_t, Double_t>> phL, phR;
            phL.reserve(kv.second.size());
            if (bar.nSides > 1) phR.reserve(kv.second.size());

            for (MuFilterPoint* pt : kv.second) {
                Double_t eVis = 0.;
                if (pt->HasVisibleEnergyLoss()) {
                    eVis = pt->GetVisibleEnergyLoss() / ShipUnit::MeV;
                } else {
                    const Double_t eRaw = pt->GetEnergyLoss() / ShipUnit::MeV;
                    const Double_t pMag = std::sqrt(pt->GetPx() * pt->GetPx() + pt->GetPy() * pt->GetPy() + pt->GetPz() * pt->GetPz());
                    const Double_t ct = (pMag > 0.) ? std::max(0.1, std::abs(pt->GetPz()) / pMag) : 1.0;
                    const Double_t path = (bar.thickness > 0.) ? bar.thickness / ct : 1.0 / ct;
                    eVis = MuFilterBar::QuenchEnergyDeposit(eRaw, eRaw / path);
                }
                TVector3 imp(pt->GetX(), pt->GetY(), pt->GetZ());
                const Double_t dL = (posL - imp).Mag() / ShipUnit::cm;
                const Double_t dR = (posR - imp).Mag() / ShipUnit::cm;
                const Double_t tPt = pt->GetTime() / ShipUnit::ns;

                const LightTransportResult trL = bar.Transport(dL, eVis, kFALSE);
                const Double_t arrL = tPt + dL / vL;
                phL.emplace_back(arrL, trL.nExit);
                if (arrL < tL) { tL = arrL; sL = trL.directTimeSpread; }

                if (bar.nSides > 1) {
                    const LightTransportResult trR = bar.Transport(dR, eVis, kTRUE);
                    const Double_t arrR = tPt + dR / vR;
                    phR.emplace_back(arrR, trR.nExit);
                    if (arrR < tR) { tR = arrR; sR = trR.directTimeSpread; }
                }
            }

            Double_t totL = 0., totR = 0.;
            for (const auto& p : phL) {
                totL += p.second * tpCfg.QDCGateRelativeWeight(p.first - tL);
            }
            if (bar.nSides > 1) {
                for (const auto& p : phR) {
                    totR += p.second * tpCfg.QDCGateRelativeWeight(p.first - tR);
                }
            }

            const std::vector<Double_t> chL = bar.ChannelIncidentPhotons(totL, kFALSE);
            std::vector<Double_t> chR;
            if (bar.nSides > 1) chR = bar.ChannelIncidentPhotons(totR, kTRUE);

            for (Int_t ch = 0; ch < bar.nSiPMs; ++ch) {
                for (Int_t side = 0; side < bar.nSides; ++side) {
                    const SiPM& sipm = (side == 0) ? bar.leftSiPMs[ch] : bar.rightSiPMs[ch];
                    const Double_t chPhot = (side == 0) ? chL[ch] : chR[ch];
                    const Double_t tEnd = (side == 0) ? tL : tR;
                    const Double_t sEnd = (side == 0) ? sL : sR;
                    Double_t scale = 1.0;
                    if (bar.subsystem == 0) scale = optVeto;
                    else if (bar.subsystem == 1) scale = sipm.hasGel ? optUsGel : optUsAir;
                    else if (bar.subsystem == 2) scale = optDs;

                    const SiPMResponse resp = sipm.Detect(chPhot * scale, qdcGateNs);
                    if (resp.chargePC <= 0.) continue;

                    UInt_t bid = 0, tpid = 0, tpch = 0;
                    if (!MapMuFilterChannel(did, ch + side * bar.nSiPMs, bar.nSiPMs, bid, tpid, tpch)) continue;
                    const UInt_t tac = NextTac(bid, tpid, tpch);
                    TOFPET tp = tpCfg;
                    if (const TOFPET* cal = fTpMap.Find(bid, tpid, tpch, tac)) {
                        tp.tdc_a = cal->tdc_a; tp.tdc_b = cal->tdc_b; tp.tdc_c = cal->tdc_c;
                        tp.tdc_chi2 = cal->tdc_chi2; tp.tdc_dof = cal->tdc_dof;
                        tp.qdc_a = cal->qdc_a; tp.qdc_b = cal->qdc_b; tp.qdc_c = cal->qdc_c;
                        tp.qdc_d = cal->qdc_d; tp.qdc_e = cal->qdc_e;
                        tp.qdc_chi2 = cal->qdc_chi2; tp.qdc_dof = cal->qdc_dof;
                    }
                    const Double_t photonSpreadNs = std::hypot(sEnd, sipm.sptr);
                    const TOFPETRawHit raw = tp.Digitize(tEnd, resp.chargePC, static_cast<uint8_t>(tpid), static_cast<uint8_t>(tpch), static_cast<uint8_t>(tac),
                                                         resp.nFiredCells, photonSpreadNs);
                    fWriter.AddHit(bid, raw, tp.clockFreqMHz);
                }
            }
        }
    }

    fWriter.FillEvent();
}

void RawDigiTaskSND::Finish()
{
    fWriter.Close();
}
