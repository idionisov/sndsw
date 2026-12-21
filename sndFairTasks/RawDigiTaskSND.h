#ifndef RAWDIGITASKSND_H_
#define RAWDIGITASKSND_H_

#include <Rtypes.h>
#include <TClonesArray.h>
#include <array>
#include <map>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "FairMCEventHeader.h"
#include "FairTask.h"
#include "MuFilter.h"
#include "Scifi.h"
#include "TOFPET.h"
#include "TOFPETRawWriter.h"

/**
 * FairTask that digitizes Geant4 ScifiPoint and MuFilterPoint collections into
 * the 19-branch cubodaq raw TOFPET2 TTree (`data`), ready for ConvRawData.
 */
class RawDigiTaskSND : public FairTask
{
  public:
    struct MufiDaqTarget {
        UInt_t boardId = 0;
        UInt_t slotBase = 0;
    };
    struct MufiSiPMTarget {
        UInt_t tofpetHalf = 0;
        UInt_t channel = 0;
    };

    RawDigiTaskSND();
    ~RawDigiTaskSND() override;

    InitStatus Init() override;
    void Exec(Option_t* opt) override;
    void Finish() override;

    void SetOutputFile(const std::string& path) { fRawOutFile = path; }
    void SetConfigDir(const std::string& dir) { fConfigDir = dir; }
    void SetEventWindowNs(Double_t winNs) { fEventWindowOverrideNs = winNs; }

  private:
    Bool_t LoadMappings();
    Bool_t MapScifiChannel(Int_t gSipmId, UInt_t& boardId, UInt_t& tpId, UInt_t& tpCh) const;
    Bool_t MapMuFilterChannel(Int_t detId, Int_t chIdx, Int_t nSiPMs, UInt_t& boardId, UInt_t& tpId, UInt_t& tpCh) const;
    UInt_t NextTac(UInt_t boardId, UInt_t tpId, UInt_t tpCh);

    std::string fRawOutFile{"data_0000.root"};
    std::string fConfigDir;
    Double_t fEventWindowOverrideNs{-1.0};

    Scifi* fScifi{nullptr};                                   //!
    MuFilter* fMuFilter{nullptr};                             //!
    std::map<Int_t, std::map<Int_t, std::array<float, 2>>> fSiPMFibres; //!

    FairMCEventHeader* fMCEventHeader{nullptr};               //!
    TClonesArray* fScifiPointArray{nullptr};                  //!
    TClonesArray* fMuFilterPointArray{nullptr};               //!

    TOFPETConfigMap fTpMap;                                   //!
    TOFPETRawWriter fWriter;                                  //!
    ULong64_t fEvtCounter{0};

    std::map<std::string, std::map<Int_t, UInt_t>> fRevScifiBoards; //!
    std::map<std::string, MufiDaqTarget> fRevMufiBoards;            //!
    std::map<std::string, std::array<Int_t, 3>> fOffMap;            //!
    std::map<std::string, std::map<Int_t, MufiSiPMTarget>> fMufiSiPMMap; //!
    std::unordered_map<UInt_t, UInt_t> fTacCounter;                 //!

    RawDigiTaskSND(const RawDigiTaskSND&) = delete;
    RawDigiTaskSND& operator=(const RawDigiTaskSND&) = delete;

    ClassDefOverride(RawDigiTaskSND, 1);
};

#endif
