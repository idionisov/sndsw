#include "TOFPET.h"
#include "MuFilter.h"
#include "Scifi.h"
#include "ShipUnit.h"

TOFPET TOFPET::FromMuFilterConfig(const MuFilter& det, Int_t subsystem)
{
    TOFPET t;
    if (subsystem == 0) {
        t = MakeVeto();
        t.requireT2 = (det.GetConfParIOr("MuFilter/TOFPETVetoRequireT2", 0) != 0);
        t.t1DelayNs = det.GetConfParOr("MuFilter/TOFPETVetoT1DelayNs", 0.0f * Float_t(ShipUnit::ns)) / ShipUnit::ns;
    } else {
        t = MakeMuon();
        t.requireT2 = (det.GetConfParIOr("MuFilter/TOFPETMuonRequireT2", 1) != 0);
        t.t1DelayNs = det.GetConfParOr("MuFilter/TOFPETMuonT1DelayNs", 6.0f * Float_t(ShipUnit::ns)) / ShipUnit::ns;
    }
    t.clockFreqMHz  = det.GetConfParOr("MuFilter/TOFPETClockMHz", 160.0f);
    t.g_t           = det.GetConfParOr("MuFilter/TOFPETGainT", 3000.0f);
    t.g_e           = det.GetConfParOr("MuFilter/TOFPETGainE", 300.0f);
    if (subsystem == 0) {
        t.g_q = det.GetConfParOr("MuFilter/TOFPETVetoGainQ", 2.50f);
    } else if (subsystem == 1) {
        t.g_q = det.GetConfParOr("MuFilter/TOFPETUsGainQ", 3.65f);
    } else {
        t.g_q = det.GetConfParOr("MuFilter/TOFPETDsGainQ", 2.50f);
    }
    t.qdcIntgCycles = TOFPET::DecodeQdcIntgClocks(static_cast<UInt_t>(det.GetConfParIOr("MuFilter/TOFPETQDCIntgCycles", 25)));
    t.eventWindowNs = det.GetConfParOr("MuFilter/TOFPETEventWindowNs", 25.0f * Float_t(ShipUnit::ns)) / ShipUnit::ns;
    t.thrT1_mV      = det.GetConfParOr("MuFilter/TOFPETThrT1mV", 143.0f);
    t.thrT2_mV      = det.GetConfParOr("MuFilter/TOFPETThrT2mV", 195.4f);
    t.thrE_mV       = det.GetConfParOr("MuFilter/TOFPETThrEmV", 195.4f);
    t.requireE      = (det.GetConfParIOr("MuFilter/TOFPETRequireE", 0) != 0);
    t.vetoOnE       = (det.GetConfParIOr("MuFilter/TOFPETVetoOnE", 0) != 0);
    t.tauScintRiseNs  = det.GetConfParOr("MuFilter/TOFPETTauScintRiseNs", 0.9f * Float_t(ShipUnit::ns)) / ShipUnit::ns;
    t.tauScintDecayNs = det.GetConfParOr("MuFilter/TOFPETTauScintDecayNs", 2.1f * Float_t(ShipUnit::ns)) / ShipUnit::ns;
    t.tauRecNs        = det.GetConfParOr("MuFilter/TOFPETTauRecNs", 60.0f * Float_t(ShipUnit::ns)) / ShipUnit::ns;
    t.tauInNs         = det.GetConfParOr("MuFilter/TOFPETTauInNs", 52.0f * Float_t(ShipUnit::ns)) / ShipUnit::ns;
    t.deadTimeNs      = det.GetConfParOr("MuFilter/TOFPETDeadTimeNs", 100.0f * Float_t(ShipUnit::ns)) / ShipUnit::ns;
    t.lsbThrT1_mV   = det.GetConfParOr("MuFilter/TOFPETLsbThrT1mV", 4.468f);
    t.lsbThrT2_mV   = det.GetConfParOr("MuFilter/TOFPETLsbThrT2mV", 13.026f);
    t.lsbThrE_mV    = det.GetConfParOr("MuFilter/TOFPETLsbThrEmV", 13.026f);
    t.vNoiseT_mV    = det.GetConfParOr("MuFilter/TOFPETVNoiseTmV", 1.2f);
    t.vSat_mV       = det.GetConfParOr("MuFilter/TOFPETVSatMv", 400.0f);
    t.qdcBaseLSB_pC = det.GetConfParOr("MuFilter/TOFPETQdcBaseLsbPC", 9.0f);
    t.qdcRMS_LSB    = det.GetConfParOr("MuFilter/TOFPETQdcRmsLSB", 1.5f);
    t.qdcMaxScale   = det.GetConfParOr("MuFilter/TOFPETQdcMaxScale", 1.0f);
    t.qdcOffset     = det.GetConfParOr("MuFilter/TOFPETQdcOffset", 0.0f);
    t.maskSatLimit  = det.GetConfParOr("MuFilter/TOFPETMaskSatLimit", 0.0f);
    t.allowNegativeQDC = (det.GetConfParIOr("MuFilter/TOFPETAllowNegativeQDC", 1) != 0);
    return t;
}

TOFPET TOFPET::FromScifiConfig(const Scifi& det)
{
    TOFPET t = MakeSciFi();
    t.clockFreqMHz  = det.GetConfParOr("Scifi/TOFPETClockMHz", 160.0f);
    t.g_t           = det.GetConfParOr("Scifi/TOFPETGainT", 3000.0f);
    t.g_e           = det.GetConfParOr("Scifi/TOFPETGainE", 300.0f);
    t.g_q           = det.GetConfParOr("Scifi/TOFPETGainQ", 3.65f);
    t.requireT2     = (det.GetConfParOr("Scifi/TOFPETRequireT2", 1.0f) != 0.0f);
    t.t1DelayNs     = det.GetConfParOr("Scifi/TOFPETT1DelayNs", 0.0f * Float_t(ShipUnit::ns)) / ShipUnit::ns;
    t.qdcIntgCycles = static_cast<UInt_t>(det.GetConfParOr("Scifi/TOFPETQDCIntgCycles", 26.0f));
    t.eventWindowNs = det.GetConfParOr("Scifi/TOFPETEventWindowNs", 25.0f * Float_t(ShipUnit::ns)) / ShipUnit::ns;
    t.thrT1_mV      = det.GetConfParOr("Scifi/TOFPETThrT1mV", 20.0f);
    t.thrT2_mV      = det.GetConfParOr("Scifi/TOFPETThrT2mV", 220.0f);
    t.thrE_mV       = det.GetConfParOr("Scifi/TOFPETThrEmV", 651.3f);
    t.requireE      = (det.GetConfParOr("Scifi/TOFPETRequireE", 0.0f) != 0.0f);
    t.vetoOnE       = (det.GetConfParOr("Scifi/TOFPETVetoOnE", 0.0f) != 0.0f);
    t.tauScintRiseNs  = det.GetConfParOr("Scifi/TOFPETTauScintRiseNs", det.GetConfParOr("Scifi/ScintRiseTime", 0.0f * Float_t(ShipUnit::ns))) / ShipUnit::ns;
    t.tauScintDecayNs = det.GetConfParOr("Scifi/TOFPETTauScintDecayNs", det.GetConfParOr("Scifi/ScintDecayTime", 2.8f * Float_t(ShipUnit::ns))) / ShipUnit::ns;
    t.tauRecNs        = det.GetConfParOr("Scifi/TOFPETTauRecNs", 21.0f * Float_t(ShipUnit::ns)) / ShipUnit::ns;
    t.tauInNs         = det.GetConfParOr("Scifi/TOFPETTauInNs", 52.0f * Float_t(ShipUnit::ns)) / ShipUnit::ns;
    t.deadTimeNs      = det.GetConfParOr("Scifi/TOFPETDeadTimeNs", 100.0f * Float_t(ShipUnit::ns)) / ShipUnit::ns;
    t.lsbThrT1_mV   = det.GetConfParOr("Scifi/TOFPETLsbThrT1mV", 4.468f);
    t.lsbThrT2_mV   = det.GetConfParOr("Scifi/TOFPETLsbThrT2mV", 7.502f);
    t.lsbThrE_mV    = det.GetConfParOr("Scifi/TOFPETLsbThrEmV", 13.026f);
    t.vNoiseT_mV    = det.GetConfParOr("Scifi/TOFPETVNoiseTmV", 1.2f);
    t.vSat_mV       = det.GetConfParOr("Scifi/TOFPETVSatMv", 400.0f);
    t.qdcBaseLSB_pC = det.GetConfParOr("Scifi/TOFPETQdcBaseLsbPC", 9.0f);
    t.qdcRMS_LSB    = det.GetConfParOr("Scifi/TOFPETQdcRmsLSB", 1.5f);
    t.qdcMaxRange_LSB = det.GetConfParOr("Scifi/TOFPETQDCMaxRangeLSB", 400.0f);
    t.qdcNomRange_LSB = det.GetConfParOr("Scifi/TOFPETQDCNomRangeLSB", -1.0f);
    t.qdcMaxScale   = det.GetConfParOr("Scifi/TOFPETQDCMaxScale", 1.0f);
    t.qdcOffset     = det.GetConfParOr("Scifi/TOFPETQdcOffset", 0.0f);
    t.maskSatLimit  = det.GetConfParOr("Scifi/TOFPETMaskSatLimit", 0.0f);
    t.allowNegativeQDC = (det.GetConfParOr("Scifi/TOFPETAllowNegativeQDC", 1.0f) != 0.0f);
    return t;
}
