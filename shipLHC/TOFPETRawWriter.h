#ifndef TOFPETRAWWRITER_H
#define TOFPETRAWWRITER_H 1

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <utility>
#include <vector>
#include "TFile.h"
#include "TTree.h"
#include "Rtypes.h"
#include "TOFPET.h"

/**
 * Writes simulated TOFPET2 hits into the exact 19-branch `data` TTree schema
 * produced by cubodaq (data_0000.root), ready for ConvRawData.py.
 */
class TOFPETRawWriter
{
  public:
    TOFPETRawWriter() = default;
    ~TOFPETRawWriter() { Close(); }

    Bool_t Open(const std::string& filename)
    {
        Close();
        fFile = TFile::Open(filename.c_str(), "RECREATE");
        if (!fFile || fFile->IsZombie()) {
            return kFALSE;
        }
        fTree = new TTree("data", "Simulated TOFPET2 raw data");
        fTree->Branch("evt_timestamp", &fEvtTimestamp, "evtTimestamp/L");
        fTree->Branch("evt_number", &fEvtNumber, "evtNumber/l");
        fTree->Branch("evt_flags", &fEvtFlags, "evtFlags/l");
        fTree->Branch("n_hits", &fNHits, "nHits/i");
        fTree->Branch("board_id", fBoardId.data(), "boardId[nHits]/i");
        fTree->Branch("tofpet_id", fTofpetId.data(), "tofpetId[nHits]/b");
        fTree->Branch("tofpet_channel", fTofpetChannel.data(), "tofpetChannel[nHits]/b");
        fTree->Branch("tac", fTac.data(), "tac[nHits]/b");
        fTree->Branch("t_coarse", fTCoarse.data(), "tCoarse[nHits]/L");
        fTree->Branch("t_fine", fTFine.data(), "tFine[nHits]/s");
        fTree->Branch("timestamp", fTimestamp.data(), "timestamp[nHits]/F");
        fTree->Branch("v_coarse", fVCoarse.data(), "vCoarse[nHits]/s");
        fTree->Branch("v_fine", fVFine.data(), "vFine[nHits]/s");
        fTree->Branch("value", fValue.data(), "value[nHits]/F");
        fTree->Branch("timestamp_cal_chi2", fTimestampCalChi2.data(), "timestampCalChi2[nHits]/F");
        fTree->Branch("timestamp_cal_dof", fTimestampCalDof.data(), "timestampCalDof[nHits]/F");
        fTree->Branch("value_cal_chi2", fValueCalChi2.data(), "valueCalChi2[nHits]/F");
        fTree->Branch("value_cal_dof", fValueCalDof.data(), "valueCalDof[nHits]/F");
        fTree->Branch("value_saturation", fValueSaturation.data(), "valueSaturation[nHits]/F");
        return kTRUE;
    }

    void SetEventWindow(Double_t eventWindowNs = 25.0, Double_t clockFreqMHz = 160.0)
    {
        fEventWindowNs = eventWindowNs;
        fClockFreqMHz = clockFreqMHz;
    }

    void BeginEvent(Long64_t evtTimestamp, ULong64_t evtNumber, ULong64_t evtFlags = 0)
    {
        fEvtTimestamp = evtTimestamp;
        fEvtNumber = evtNumber;
        fEvtFlags = evtFlags;
        fNHits = 0;
        fBufferedHits.clear();
    }

    Bool_t AddHit(UInt_t boardId, const TOFPETRawHit& hit, Double_t clockFreqMHz = 160.0)
    {
        if (!hit.accepted || fBufferedHits.size() >= kMaxHits) {
            return kFALSE;
        }
        fClockFreqMHz = clockFreqMHz;
        fBufferedHits.emplace_back(boardId, hit);
        return kTRUE;
    }

    void FillEvent()
    {
        if (!fTree) {
            return;
        }
        fNHits = 0;
        if (!fBufferedHits.empty()) {
            Long64_t t0Coarse = std::numeric_limits<Long64_t>::max();
            for (const auto& entry : fBufferedHits) {
                if (entry.second.t_coarse < t0Coarse) {
                    t0Coarse = entry.second.t_coarse;
                }
            }

            Long64_t maxRelCycles = -1;
            const Double_t clkPeriodNs = (fClockFreqMHz > 0.) ? (1000.0 / fClockFreqMHz) : 6.25;
            if (fEventWindowNs > 0. && fClockFreqMHz > 0.) {
                maxRelCycles = static_cast<Long64_t>(std::floor(fEventWindowNs / clkPeriodNs + 1e-9));
            }

            fEvtTimestamp += t0Coarse;
            for (const auto& entry : fBufferedHits) {
                if (fNHits >= kMaxHits) {
                    break;
                }
                const UInt_t boardId = entry.first;
                const TOFPETRawHit& hit = entry.second;
                const Long64_t tCoarseRel = hit.t_coarse - t0Coarse;
                if (maxRelCycles >= 0 && (tCoarseRel < 0 || tCoarseRel > maxRelCycles)) {
                    continue;
                }
                const UInt_t idx = fNHits;
                fBoardId[idx] = boardId;
                fTofpetId[idx] = hit.tofpet_id;
                fTofpetChannel[idx] = hit.channel;
                fTac[idx] = hit.tac;
                fTCoarse[idx] = tCoarseRel;
                fTFine[idx] = hit.t_fine;
                fTimestamp[idx] = static_cast<Float_t>(
                    hit.calibratedTimeNs * (fClockFreqMHz / 1000.0) - static_cast<Double_t>(t0Coarse));
                fVCoarse[idx] = hit.v_coarse;
                fVFine[idx] = hit.v_fine;
                fValue[idx] = static_cast<Float_t>(hit.calibratedQDC);
                fTimestampCalChi2[idx] = hit.timestampCalChi2;
                fTimestampCalDof[idx] = hit.timestampCalDof;
                fValueCalChi2[idx] = hit.valueCalChi2;
                fValueCalDof[idx] = hit.valueCalDof;
                fValueSaturation[idx] = hit.valueSaturation;
                ++fNHits;
            }
        }
        fTree->Fill();
    }

    void Close()
    {
        if (fFile) {
            fFile->Write("", TObject::kOverwrite);
            fFile->Close();
            delete fFile;
            fFile = nullptr;
            fTree = nullptr;
        }
    }

  private:
    static constexpr UInt_t kMaxHits = 16384;

    TFile*    fFile = nullptr;
    TTree*    fTree = nullptr;
    Long64_t  fEvtTimestamp = 0;
    ULong64_t fEvtNumber = 0;
    ULong64_t fEvtFlags = 0;
    UInt_t    fNHits = 0;
    Double_t  fEventWindowNs = 25.0;
    Double_t  fClockFreqMHz = 160.0;
    std::vector<std::pair<UInt_t, TOFPETRawHit>> fBufferedHits;

    std::vector<UInt_t>    fBoardId{std::vector<UInt_t>(kMaxHits, 0)};
    std::vector<UChar_t>   fTofpetId{std::vector<UChar_t>(kMaxHits, 0)};
    std::vector<UChar_t>   fTofpetChannel{std::vector<UChar_t>(kMaxHits, 0)};
    std::vector<UChar_t>   fTac{std::vector<UChar_t>(kMaxHits, 0)};
    std::vector<Long64_t>  fTCoarse{std::vector<Long64_t>(kMaxHits, 0)};
    std::vector<UShort_t>  fTFine{std::vector<UShort_t>(kMaxHits, 0)};
    std::vector<Float_t>   fTimestamp{std::vector<Float_t>(kMaxHits, 0.f)};
    std::vector<UShort_t>  fVCoarse{std::vector<UShort_t>(kMaxHits, 0)};
    std::vector<UShort_t>  fVFine{std::vector<UShort_t>(kMaxHits, 0)};
    std::vector<Float_t>   fValue{std::vector<Float_t>(kMaxHits, 0.f)};
    std::vector<Float_t>   fTimestampCalChi2{std::vector<Float_t>(kMaxHits, 0.f)};
    std::vector<Float_t>   fTimestampCalDof{std::vector<Float_t>(kMaxHits, 0.f)};
    std::vector<Float_t>   fValueCalChi2{std::vector<Float_t>(kMaxHits, 0.f)};
    std::vector<Float_t>   fValueCalDof{std::vector<Float_t>(kMaxHits, 0.f)};
    std::vector<Float_t>   fValueSaturation{std::vector<Float_t>(kMaxHits, 0.f)};
};

#endif
