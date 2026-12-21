#ifndef TOFPET_H
#define TOFPET_H 1

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
#include "Rtypes.h"
#include "TRandom.h"

class MuFilter;
class Scifi;

/**
 * Raw TOFPET2 hit record matching the raw data format
 * (tofpet_id, channel, tac, t_coarse, t_fine, v_coarse, v_fine),
 * together with convenience calibrated/diagnostic fields.
 */
struct TOFPETRawHit
{
    uint8_t  tofpet_id = 0;   // TOFPET chip ID (0-7)
    uint8_t  channel = 0;     // channel ID on chip (0-63)
    uint8_t  tac = 0;         // TAC ID (0-3)
    int64_t  t_coarse = 0;    // coarse timestamp in 160 MHz clock cycles
    uint16_t t_fine = 0;      // fine TDC word (0-1023)
    uint16_t v_coarse = 0;    // coarse integration/TOT cycles (0-1023)
    uint16_t v_fine = 0;      // fine QDC/TOT word (0-1023)

    Bool_t   accepted = kFALSE; // true if trigger (T1 / T1&T2 / FDCR) fired
    Double_t timewalkNs = 0.;   // ab-initio TIA threshold crossing delay [ns]
    Double_t calibratedQDC = 0.;// calibrated QDC value (before f_QDC offset)
    Double_t calibratedTimeNs = 0.; // reconstructed timestamp [ns]
    Float_t  timestampCalChi2 = 0.f;
    Float_t  timestampCalDof = 0.f;
    Float_t  valueCalChi2 = 0.f;
    Float_t  valueCalDof = 0.f;
    Float_t  valueSaturation = 0.f;
};

/**
 * Forward physical model of a PETsys TOFPET2C/D channel in QDC mode:
 *   1. Bi-exponential SiPM+TIA pulse crossing T1 (timewalk) and T2 (validation / FDCR delay)
 *   2. TDC timestamp digitization into 160 MHz (6.25 ns) t_coarse + quadratic t_fine
 *   3. QDC charge integration into v_coarse + f_QDC-mapped v_fine (0-1023)
 */
struct TOFPET
{
    // ASIC configuration (run_004705 defaults)
    Double_t clockFreqMHz = 160.0; // LHC-locked TOFPET clock [MHz] (6.25 ns period)
    Double_t g_t = 3000.0;         // T-branch TIA gain [Ohm] (3000, 1500, 750, 375)
    Double_t g_e = 300.0;          // E-branch TIA gain [Ohm] (300, 150, 75, 38)
    Double_t g_q = 2.50;           // Q-branch gain (1.00, 1.39, 2.50, 3.65)
    Bool_t   requireT2 = kTRUE;    // true: t1_and_t2 (DTT/FDCR), false: t1 only
    Bool_t   requireE = kFALSE;    // true: require E-trigger to fire (T1 && T2 && E)
    Bool_t   vetoOnE = kFALSE;     // true: reject hit if E-trigger fires (not_e mode)
    Double_t t1DelayNs = 0.0;      // FDCR delay on T1 (0.0=off, 3.0, 6.0, 8.0 ns)
    UInt_t   qdcIntgCycles = 26;   // integration window in 160 MHz clock cycles
    Double_t eventWindowNs = 25.0; // DAQ event-builder coarse-time window [ns] (25 ns TI18, 100 ns TB, <=0 off)

    // Analog pulse & discriminator parameters (scintillator * SiPM * TIA)
    Double_t tauScintRiseNs = 0.9; // Scintillator rise time [ns] (EJ-200: 0.9 ns)
    Double_t tauScintDecayNs = 2.1;// Scintillator decay time [ns] (EJ-200: 2.1 ns)
    Double_t tauRecNs = 21.0;      // SiPM recovery time constant [ns]
    Double_t tauInNs = 52.0;       // TIA input RC time constant [ns]
    Double_t tauRiseNs = 5.0;      // Legacy effective rising edge [ns] (kept for backward compatibility)
    Double_t tauFallNs = 50.0;     // Legacy effective fall time [ns] (kept for backward compatibility)
    Double_t thrT1_mV = 20.0;      // T1 timing threshold above baseline [mV]
    Double_t thrT2_mV = 220.0;     // T2 amplitude validation threshold [mV]
    Double_t thrE_mV = 651.3;      // E amplitude threshold above baseline [mV]
    Double_t lsbThrT1_mV = 4.468;  // DAC=59 LSB for T1 [mV/DAC]
    Double_t lsbThrT2_mV = 13.026; // DAC=50 (MuFilter) / DAC=56 (SciFi=7.502) LSB for T2 [mV/DAC]
    Double_t lsbThrE_mV = 13.026;  // DAC=50 LSB for E [mV/DAC]
    Double_t vNoiseT_mV = 1.2;     // T-branch RMS noise [mV] (datasheet Table 2)
    Double_t vSat_mV = 1200.0;     // effective TIA soft-saturation scale [mV]

    // Cached peak of the convolved scintillator * SiPM * TIA kernel
    mutable Double_t cachedTauScintRiseNs_ = -1.0;
    mutable Double_t cachedTauScintDecayNs_ = -1.0;
    mutable Double_t cachedTauRecNs_ = -1.0;
    mutable Double_t cachedTauInNs_ = -1.0;
    mutable Double_t cachedPeakPerNs_ = 0.0;
    mutable Double_t cachedTPeakNs_ = 0.0;

    // TDC / QDC digitization specs (PETsys TOFPET 2C Table 2)
    Double_t tdcRMSNs = 0.020;     // intrinsic TDC RMS resolution [ns]
    Double_t qdcBaseLSB_pC = 3.6;  // QDC LSB at g_q = 1.0 [pC]
    Double_t qdcRMS_LSB = 0.7;     // QDC electronic noise [LSB]
    Double_t qdcMaxRange_LSB = 400.0; // linear QDC range [LSB]

    // TDC calibration parameters: x_tf = c - b*phi - a*phi^2 (inverse of f_TDC)
    Double_t tdc_a = -0.220;
    Double_t tdc_b = -165.88;
    Double_t tdc_c = 375.19;

    // QDC calibration parameters: f_QDC(x) = -c*ln(1 + exp(a*(x-e)^2 - b*(x-e))) + d
    Double_t qdc_a = 0.000277;
    Double_t qdc_b = 0.1605;
    Double_t qdc_c = 32.31;
    Double_t qdc_d = 459.0;
    Double_t qdc_e = 104.8;
    Float_t  tdc_chi2 = 1040.0f;
    Float_t  tdc_dof = 220.0f;
    Float_t  qdc_chi2 = 10000.0f;
    Float_t  qdc_dof = 4295.0f;

    static TOFPET MakeVeto()
    {
        TOFPET t;
        t.g_q = 2.50;
        t.requireT2 = kFALSE;
        t.t1DelayNs = 0.0;
        return t;
    }

    static TOFPET MakeMuon()
    {
        TOFPET t;
        t.g_q = 2.50;
        t.requireT2 = kTRUE;
        t.t1DelayNs = 6.0;
        return t;
    }

    static TOFPET MakeSciFi()
    {
        TOFPET t;
        t.g_q = 3.65;
        t.requireT2 = kTRUE;
        t.t1DelayNs = 0.0;
        t.lsbThrT2_mV = 7.502;
        return t;
    }

    void SetThresholdsDAC(Int_t thrT1_DAC, Int_t thrT2_DAC)
    {
        thrT1_mV = static_cast<Double_t>(thrT1_DAC) * lsbThrT1_mV;
        thrT2_mV = static_cast<Double_t>(thrT2_DAC) * lsbThrT2_mV;
    }

    static TOFPET FromMuFilterConfig(const MuFilter& det, Int_t subsystem);
    static TOFPET FromScifiConfig(const Scifi& det);

    Double_t EvalQDCBaseline(Double_t x) const
    {
        const Double_t dx = x - qdc_e;
        const Double_t expo = std::clamp(qdc_a * dx * dx - qdc_b * dx, -50.0, 50.0);
        return -qdc_c * std::log(1.0 + std::exp(expo)) + qdc_d;
    }

    Double_t EvalTDCFraction(uint16_t tf) const
    {
        const Double_t disc = std::max(0.0, tdc_b * tdc_b - 4.0 * tdc_a * (tdc_c - tf));
        if (std::abs(tdc_a) < 1e-12) {
            return 0.0;
        }
        return (-tdc_b - std::sqrt(disc)) / (2.0 * tdc_a);
    }

    /**
     * Number of 160 MHz clock cycles in the DAQ event-builder window (-1 if disabled).
     */
    Int_t EventWindowCycles() const
    {
        if (eventWindowNs <= 0. || clockFreqMHz <= 0.) {
            return -1;
        }
        const Double_t clkPeriodNs = 1000.0 / clockFreqMHz;
        return static_cast<Int_t>(std::floor(eventWindowNs / clkPeriodNs + 1e-9));
    }

    /**
     * QDC integration window length [ns] (0 if disabled).
     */
    Double_t QDCIntegrationWindowNs() const
    {
        if (qdcIntgCycles == 0 || clockFreqMHz <= 0.) {
            return 0.0;
        }
        return static_cast<Double_t>(qdcIntgCycles) * (1000.0 / clockFreqMHz);
    }

    static Double_t ExpConv(Double_t t, Double_t a, Double_t b)
    {
        if (t <= 0. || a <= 0. || b <= 0.) {
            return 0.0;
        }
        const Double_t maxTau = std::max(a, b);
        if (std::abs(a - b) <= 1e-6 * maxTau) {
            const Double_t avg = 0.5 * (a + b);
            return t * std::exp(-t / avg);
        }
        return (a * b / (a - b)) * (std::exp(-t / a) - std::exp(-t / b));
    }

    static Double_t ExpConvCDF(Double_t t, Double_t a, Double_t b)
    {
        if (t <= 0. || a <= 0. || b <= 0.) {
            return 0.0;
        }
        const Double_t maxTau = std::max(a, b);
        if (std::abs(a - b) <= 1e-6 * maxTau) {
            const Double_t avg = 0.5 * (a + b);
            return avg * avg * (1.0 - (1.0 + t / avg) * std::exp(-t / avg));
        }
        return (a * b / (a - b))
             * (a * (1.0 - std::exp(-t / a)) - b * (1.0 - std::exp(-t / b)));
    }

    /**
     * Exact normalized convolved kernel k(t) = (s * h)(t) [ns^-1] with unit integral,
     * where s(t) is the scintillator pulse (tauScintRiseNs, tauScintDecayNs)
     * and h(t) is the SiPM+TIA impulse response (tauRecNs, tauInNs).
     */
    Double_t ConvolvedKernel(Double_t tNs) const
    {
        if (tNs <= 0. || tauScintDecayNs <= 0. || tauRecNs <= 0. || tauInNs <= 0.) {
            return 0.0;
        }
        if (std::abs(tauInNs - tauRecNs) <= 1e-6 * std::max(tauInNs, tauRecNs)) {
            return 0.0;
        }
        const Double_t denomH = tauInNs - tauRecNs;
        if (tauScintRiseNs <= 0. || std::abs(tauScintDecayNs - tauScintRiseNs) <= 1e-6 * tauScintDecayNs) {
            const Double_t num = ExpConv(tNs, tauScintDecayNs, tauInNs)
                               - ExpConv(tNs, tauScintDecayNs, tauRecNs);
            return std::max(0.0, num / (tauScintDecayNs * denomH));
        }
        const Double_t denomS = tauScintDecayNs - tauScintRiseNs;
        const Double_t num = ExpConv(tNs, tauScintDecayNs, tauInNs)
                           - ExpConv(tNs, tauScintDecayNs, tauRecNs)
                           - ExpConv(tNs, tauScintRiseNs, tauInNs)
                           + ExpConv(tNs, tauScintRiseNs, tauRecNs);
        return std::max(0.0, num / (denomS * denomH));
    }

    Double_t ConvolvedCDF(Double_t tNs) const
    {
        if (tNs <= 0. || tauScintDecayNs <= 0. || tauRecNs <= 0. || tauInNs <= 0.) {
            return 0.0;
        }
        if (std::abs(tauInNs - tauRecNs) <= 1e-6 * std::max(tauInNs, tauRecNs)) {
            return 1.0;
        }
        const Double_t denomH = tauInNs - tauRecNs;
        if (tauScintRiseNs <= 0. || std::abs(tauScintDecayNs - tauScintRiseNs) <= 1e-6 * tauScintDecayNs) {
            const Double_t num = ExpConvCDF(tNs, tauScintDecayNs, tauInNs)
                               - ExpConvCDF(tNs, tauScintDecayNs, tauRecNs);
            return std::clamp(num / (tauScintDecayNs * denomH), 0.0, 1.0);
        }
        const Double_t denomS = tauScintDecayNs - tauScintRiseNs;
        const Double_t num = ExpConvCDF(tNs, tauScintDecayNs, tauInNs)
                           - ExpConvCDF(tNs, tauScintDecayNs, tauRecNs)
                           - ExpConvCDF(tNs, tauScintRiseNs, tauInNs)
                           + ExpConvCDF(tNs, tauScintRiseNs, tauRecNs);
        return std::clamp(num / (denomS * denomH), 0.0, 1.0);
    }

    void UpdatePulseCache() const
    {
        if (cachedPeakPerNs_ > 0.0
            && cachedTauScintRiseNs_ == tauScintRiseNs
            && cachedTauScintDecayNs_ == tauScintDecayNs
            && cachedTauRecNs_ == tauRecNs
            && cachedTauInNs_ == tauInNs) {
            return;
        }
        cachedTauScintRiseNs_ = tauScintRiseNs;
        cachedTauScintDecayNs_ = tauScintDecayNs;
        cachedTauRecNs_ = tauRecNs;
        cachedTauInNs_ = tauInNs;

        const Double_t tMax = 4.0 * (std::max(0.0, tauScintDecayNs) + std::max(tauRecNs, tauInNs));
        if (tMax <= 0.0) {
            cachedTPeakNs_ = 0.0;
            cachedPeakPerNs_ = 0.0;
            return;
        }

        const Int_t nScan = 128;
        Double_t bestT = 0.0;
        Double_t bestVal = -1.0;
        Int_t bestIdx = 0;
        for (Int_t i = 1; i <= nScan; ++i) {
            const Double_t t = tMax * (static_cast<Double_t>(i) / static_cast<Double_t>(nScan));
            const Double_t val = ConvolvedKernel(t);
            if (val > bestVal) {
                bestVal = val;
                bestT = t;
                bestIdx = i;
            }
        }

        Double_t a = tMax * (static_cast<Double_t>(std::max(0, bestIdx - 1)) / static_cast<Double_t>(nScan));
        Double_t b = tMax * (static_cast<Double_t>(std::min(nScan, bestIdx + 1)) / static_cast<Double_t>(nScan));
        const Double_t invPhi = 0.6180339887498949; // (sqrt(5) - 1) / 2
        Double_t c = b - invPhi * (b - a);
        Double_t d = a + invPhi * (b - a);
        Double_t fc = ConvolvedKernel(c);
        Double_t fd = ConvolvedKernel(d);
        for (Int_t iter = 0; iter < 40; ++iter) {
            if (fc < fd) {
                a = c;
                c = d;
                fc = fd;
                d = a + invPhi * (b - a);
                fd = ConvolvedKernel(d);
            } else {
                b = d;
                d = c;
                fd = fc;
                c = b - invPhi * (b - a);
                fc = ConvolvedKernel(c);
            }
        }
        cachedTPeakNs_ = 0.5 * (a + b);
        cachedPeakPerNs_ = ConvolvedKernel(cachedTPeakNs_);
        if (cachedPeakPerNs_ < bestVal) {
            cachedTPeakNs_ = bestT;
            cachedPeakPerNs_ = bestVal;
        }
    }

    Double_t ConvolvedPeakPerNs() const
    {
        UpdatePulseCache();
        return cachedPeakPerNs_;
    }

    Double_t ConvolvedTPeakNs() const
    {
        UpdatePulseCache();
        return cachedTPeakNs_;
    }

    /**
     * Fraction of the convolved pulse integrated in [tStartNs, tStartNs + QDCIntegrationWindowNs()].
     */
    Double_t QDCGateFraction(Double_t tStartNs) const
    {
        const Double_t gateNs = QDCIntegrationWindowNs();
        if (gateNs <= 0.) {
            return 1.0;
        }
        const Double_t t1 = std::max(0.0, tStartNs);
        const Double_t t2 = t1 + gateNs;
        return std::clamp(ConvolvedCDF(t2) - ConvolvedCDF(t1), 0.0, 1.0);
    }

    /**
     * Relative QDC gate weight for a delayed photon arrival at dtNs after trigger:
     *   ConvolvedCDF(gateNs - dtNs) / ConvolvedCDF(gateNs), in [0, 1].
     */
    Double_t QDCGateRelativeWeight(Double_t dtNs) const
    {
        const Double_t gateNs = QDCIntegrationWindowNs();
        if (gateNs <= 0. || dtNs <= 0.) {
            return 1.0;
        }
        if (dtNs >= gateNs) {
            return 0.0;
        }
        const Double_t promptCdf = ConvolvedCDF(gateNs);
        if (promptCdf <= 0.) {
            return 1.0;
        }
        return std::clamp(ConvolvedCDF(gateNs - dtNs) / promptCdf, 0.0, 1.0);
    }

    /**
     * Evaluate normalized convolved pulse shape with peak = 1.0 at cachedTPeakNs_.
     */
    Double_t PulseShape(Double_t tNs) const
    {
        if (tNs <= 0.) {
            return 0.;
        }
        UpdatePulseCache();
        if (cachedPeakPerNs_ <= 0.) {
            return 0.;
        }
        return std::max(0., ConvolvedKernel(tNs) / cachedPeakPerNs_);
    }

    /**
     * Digitize an analog SiPM charge [pC] arriving at arrivalTimeNs into raw TOFPET2 words.
     */
    TOFPETRawHit Digitize(Double_t arrivalTimeNs,
                          Double_t chargePC,
                          uint8_t tofpetId = 0,
                          uint8_t channel = 0,
                          uint8_t tac = 0) const
    {
        TOFPETRawHit hit;
        hit.tofpet_id = tofpetId;
        hit.channel = channel;
        hit.tac = tac;
        if (chargePC <= 0.) {
            return hit;
        }

        // Convert charge [pC] to TIA T-branch peak voltage [mV] using cached convolved peak
        // V_peak [mV] = Q [pC] * k_peak [ns^-1] * g_t [Ohm] (since 1e-12 * 1e9 * 1e3 = 1)
        UpdatePulseCache();
        const Double_t vPeakUnclipped_mV = chargePC * cachedPeakPerNs_ * g_t;
        Double_t vPeak_mV = vSat_mV * std::tanh(vPeakUnclipped_mV / vSat_mV);
        if (vNoiseT_mV > 0.) {
            vPeak_mV += gRandom->Gaus(0., vNoiseT_mV);
        }

        if (vPeak_mV < thrT1_mV) {
            return hit;
        }
        if (requireT2 && vPeak_mV < thrT2_mV) {
            return hit;
        }
        if (requireE || vetoOnE) {
            const Double_t vPeakEUnclipped_mV = vPeakUnclipped_mV * (g_e / std::max(1.0, g_t));
            Double_t vPeakE_mV = vSat_mV * std::tanh(vPeakEUnclipped_mV / vSat_mV);
            if (vNoiseT_mV > 0.) {
                vPeakE_mV += gRandom->Gaus(0., vNoiseT_mV);
            }
            if (requireE && vPeakE_mV < thrE_mV) {
                return hit;
            }
            if (vetoOnE && vPeakE_mV >= thrE_mV) {
                return hit;
            }
        }

        // Find T1 rising-edge crossing (timewalk) and T2 falling-edge (for FDCR check)
        const Double_t tPeak = cachedTPeakNs_;
        auto findCrossing = [&](Double_t thr_mV, Double_t tLo, Double_t tHi) -> Double_t {
            for (Int_t iter = 0; iter < 24; ++iter) {
                const Double_t tMid = 0.5 * (tLo + tHi);
                const Double_t vMid = vPeak_mV * PulseShape(tMid);
                if ((tHi > tPeak && vMid >= thr_mV) || (tHi <= tPeak && vMid < thr_mV)) {
                    tLo = tMid;
                } else {
                    tHi = tMid;
                }
            }
            return 0.5 * (tLo + tHi);
        };

        const Double_t tT1 = findCrossing(thrT1_mV, 0.0, tPeak);
        if (requireT2 && t1DelayNs > 0.) {
            const Double_t tTail = 10.0 * std::max(tauRecNs, tauInNs);
            const Double_t tT2Fall = findCrossing(thrT2_mV, tPeak, tPeak + tTail);
            if (tT1 + t1DelayNs > tT2Fall) {
                return hit; // FDCR rejection when delayed T1 misses T2 falling edge
            }
        }

        hit.accepted = kTRUE;
        hit.timewalkNs = tT1;

        // 1. Timestamp -> t_coarse, t_fine
        const Double_t clkPeriodNs = 1000.0 / clockFreqMHz; // 6.25 ns at 160 MHz
        Double_t tMeasNs = arrivalTimeNs + tT1;
        if (tdcRMSNs > 0.) {
            tMeasNs += gRandom->Gaus(0., tdcRMSNs);
        }
        const Double_t tClk = tMeasNs / clkPeriodNs;
        hit.t_coarse = static_cast<int64_t>(std::floor(tClk));
        const Double_t phi = tClk - static_cast<Double_t>(hit.t_coarse);
        const Double_t tfRaw = tdc_c + tdc_b * phi + tdc_a * phi * phi;
        hit.t_fine = static_cast<uint16_t>(std::clamp(std::llround(tfRaw), 0LL, 1023LL));

        // 2. Charge -> v_coarse, v_fine (QDC mode, gated over qdcIntgCycles from tT1)
        hit.v_coarse = static_cast<uint16_t>(std::min<UInt_t>(1023U, qdcIntgCycles));
        const Double_t qdcLSB_pC = qdcBaseLSB_pC / std::max(1e-3, g_q);
        const Double_t gatedChargePC = chargePC * QDCGateFraction(tT1);
        Double_t qdcVal = gatedChargePC / qdcLSB_pC;
        if (qdcRMS_LSB > 0.) {
            qdcVal += gRandom->Gaus(0., qdcRMS_LSB);
        }
        qdcVal = std::clamp(qdcVal, 0.0, qdcMaxRange_LSB);
        hit.calibratedQDC = qdcVal;

        const Double_t xQDC = static_cast<Double_t>(hit.v_coarse) - EvalTDCFraction(hit.t_fine);
        const Double_t vfRaw = EvalQDCBaseline(xQDC) + qdcVal;
        hit.v_fine = static_cast<uint16_t>(std::clamp(std::llround(vfRaw), 0LL, 1023LL));
        hit.calibratedTimeNs = (static_cast<Double_t>(hit.t_coarse) + EvalTDCFraction(hit.t_fine)) * clkPeriodNs;
        hit.timestampCalChi2 = tdc_chi2;
        hit.timestampCalDof = tdc_dof;
        hit.valueCalChi2 = qdc_chi2;
        hit.valueCalDof = qdc_dof;
        if (qdcVal >= qdcMaxRange_LSB || vfRaw >= 1023.0) {
            hit.valueSaturation = 1.0f;
        } else {
            hit.valueSaturation = 0.0f;
        }
        return hit;
    }
};

/**
 * Per-(board_id, tofpet_id, channel, tac) TOFPET2 calibration & config lookup,
 * loadable from a cubodaq run directory (channels.csv, tdc_cal.csv, qdc_cal.csv).
 */
class TOFPETConfigMap
{
  public:
    static uint64_t MakeKey(UInt_t boardId, UInt_t tofpetId, UInt_t ch, UInt_t tac)
    {
        return (static_cast<uint64_t>(boardId) << 24)
             | (static_cast<uint64_t>(tofpetId & 0xFFU) << 16)
             | (static_cast<uint64_t>(ch & 0xFFU) << 8)
             | static_cast<uint64_t>(tac & 0xFFU);
    }

    Bool_t LoadFromRunDir(const std::string& runDir)
    {
        fMap.clear();
        std::unordered_map<uint64_t, TOFPET> chDefaults;

        auto stripQuotes = [](std::string s) {
            if (!s.empty() && s.back() == '\r') {
                s.pop_back();
            }
            if (s.size() >= 2 && s.front() == '"' && s.back() == '"') {
                return s.substr(1, s.size() - 2);
            }
            return s;
        };

        std::ifstream fCh(runDir + "/channels.csv");
        if (fCh.is_open()) {
            std::string line;
            std::getline(fCh, line);
            while (std::getline(fCh, line)) {
                if (line.empty()) continue;
                std::stringstream ss(line);
                std::vector<std::string> cols;
                std::string tok;
                while (std::getline(ss, tok, ',')) cols.push_back(stripQuotes(tok));
                if (cols.size() < 24) continue;
                try {
                    const UInt_t bId = static_cast<UInt_t>(std::stoul(cols[0]));
                    const UInt_t feId = static_cast<UInt_t>(std::stoul(cols[1]));
                    const UInt_t ch = static_cast<UInt_t>(std::stoul(cols[2]));
                    TOFPET cfg;
                    if (cols[6] == "3_ns") cfg.t1DelayNs = 3.0;
                    else if (cols[6] == "6_ns") cfg.t1DelayNs = 6.0;
                    else if (cols[6] == "8_ns") cfg.t1DelayNs = 8.0;
                    else cfg.t1DelayNs = 0.0;
                    cfg.g_e = std::stod(cols[7]);
                    std::string gqStr = cols[8];
                    std::replace(gqStr.begin(), gqStr.end(), '_', '.');
                    cfg.g_q = std::stod(gqStr);
                    cfg.g_t = std::stod(cols[9]);
                    cfg.qdcIntgCycles = static_cast<UInt_t>(std::stoul(cols[13]));
                    cfg.requireT2 = (cols[23].find("t2") != std::string::npos);
                    chDefaults[MakeKey(bId, feId, ch, 0)] = cfg;
                } catch (...) {
                    continue;
                }
            }
        }

        std::ifstream fTdc(runDir + "/tdc_cal.csv");
        if (fTdc.is_open()) {
            std::string line;
            std::getline(fTdc, line);
            while (std::getline(fTdc, line)) {
                if (line.empty()) continue;
                std::stringstream ss(line);
                std::vector<std::string> cols;
                std::string tok;
                while (std::getline(ss, tok, ',')) cols.push_back(tok);
                if (cols.size() < 11) continue;
                try {
                    if (std::stoi(cols[4]) != 0) continue;
                    const UInt_t bId = static_cast<UInt_t>(std::stoul(cols[0]));
                    const UInt_t feId = static_cast<UInt_t>(std::stoul(cols[1]));
                    const UInt_t ch = static_cast<UInt_t>(std::stoul(cols[2]));
                    const UInt_t tac = static_cast<UInt_t>(std::stoul(cols[3]));
                    const uint64_t k = MakeKey(bId, feId, ch, tac);
                    auto itDef = chDefaults.find(MakeKey(bId, feId, ch, 0));
                    if (itDef != chDefaults.end()) {
                        fMap[k] = itDef->second;
                    }
                    TOFPET& cfg = fMap[k];
                    cfg.tdc_a = std::stod(cols[5]);
                    cfg.tdc_b = std::stod(cols[6]);
                    cfg.tdc_c = std::stod(cols[7]);
                    cfg.tdc_chi2 = std::stof(cols[8]);
                    cfg.tdc_dof = std::stof(cols[10]);
                } catch (...) {
                    continue;
                }
            }
        }

        std::ifstream fQdc(runDir + "/qdc_cal.csv");
        if (fQdc.is_open()) {
            std::string line;
            std::getline(fQdc, line);
            while (std::getline(fQdc, line)) {
                if (line.empty()) continue;
                std::stringstream ss(line);
                std::vector<std::string> cols;
                std::string tok;
                while (std::getline(ss, tok, ',')) cols.push_back(tok);
                if (cols.size() < 11) continue;
                try {
                    const UInt_t bId = static_cast<UInt_t>(std::stoul(cols[0]));
                    const UInt_t feId = static_cast<UInt_t>(std::stoul(cols[1]));
                    const UInt_t ch = static_cast<UInt_t>(std::stoul(cols[2]));
                    const UInt_t tac = static_cast<UInt_t>(std::stoul(cols[3]));
                    const uint64_t k = MakeKey(bId, feId, ch, tac);
                    TOFPET& cfg = fMap[k];
                    cfg.qdc_a = std::stod(cols[4]);
                    cfg.qdc_b = std::stod(cols[5]);
                    cfg.qdc_c = std::stod(cols[6]);
                    cfg.qdc_chi2 = std::stof(cols[7]);
                    cfg.qdc_d = std::stod(cols[8]);
                    cfg.qdc_dof = std::stof(cols[9]);
                    cfg.qdc_e = std::stod(cols[10]);
                } catch (...) {
                    continue;
                }
            }
        }
        return !fMap.empty();
    }

    const TOFPET* Find(UInt_t boardId, UInt_t tofpetId, UInt_t ch, UInt_t tac) const
    {
        auto it = fMap.find(MakeKey(boardId, tofpetId, ch, tac));
        if (it != fMap.end()) {
            return &it->second;
        }
        return nullptr;
    }

    size_t Size() const { return fMap.size(); }

  private:
    std::unordered_map<uint64_t, TOFPET> fMap;
};

#endif
