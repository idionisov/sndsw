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
    Bool_t   maskedBySat = kFALSE; // true if valueSaturation exceeds maskSatLimit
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
    Bool_t   masked = kFALSE;      // true if channel is masked in channels.csv
    Double_t t1DelayNs = 0.0;      // FDCR delay on T1 (0.0=off, 3.0, 6.0, 8.0 ns)
    UInt_t   qdcIntgCycles = 34;   // Table 27 decoded integration window (N=25 -> 34 clocks = 212.5 ns)
    Double_t deadTimeNs = 100.0;   // TRIGGERED->READY minimum deadtime [ns] (datasheet Sec 5.8)
    Double_t eventWindowNs = 25.0; // DAQ event-builder coarse-time window [ns] (25 ns TI18, 100 ns TB, <=0 off)

    // Analog pulse & discriminator parameters (scintillator * SiPM * TIA)
    Double_t tauScintRiseNs = 0.9; // Scintillator rise time [ns] (EJ-200: 0.9 ns)
    Double_t tauScintDecayNs = 2.1;// Scintillator decay time [ns] (EJ-200: 2.1 ns)
    Double_t tauRecNs = 60.0;      // SiPM recovery time constant [ns] (S14160-6050HS: C_cell*R_q ~ 60 ns)
    Double_t tauInNs = 52.0;       // TIA input RC time constant [ns]
    Double_t tauRiseNs = 5.0;      // Legacy effective rising edge [ns] (kept for backward compatibility)
    Double_t tauFallNs = 50.0;     // Legacy effective fall time [ns] (kept for backward compatibility)
    Double_t thrT1_mV = 143.0;     // T1 timing threshold above baseline [mV] (TB23 US large: 32*4.468)
    Double_t thrT2_mV = 195.4;     // T2 amplitude validation threshold [mV] (TB23: 15*13.026)
    Double_t thrE_mV = 195.4;      // E amplitude threshold above baseline [mV]
    Double_t lsbThrT1_mV = 4.468;  // DAC=59 LSB for T1 [mV/DAC]
    Double_t lsbThrT2_mV = 13.026; // DAC=50 (MuFilter) / DAC=56 (SciFi=7.502) LSB for T2 [mV/DAC]
    Double_t lsbThrE_mV = 13.026;  // DAC=50 LSB for E [mV/DAC]
    Double_t vNoiseT_mV = 1.2;     // T-branch RMS noise [mV] (datasheet Table 2)
    Double_t vSat_mV = 400.0;      // TIA T-branch saturation swing above baseline [mV] (datasheet Table 2)

    // Cached peak and normalized lookup tables of the convolved scintillator * SiPM * TIA kernel
    static constexpr Int_t kRiseTableN = 256;
    static constexpr Int_t kFallTableN = 512;
    mutable Double_t cachedTauScintRiseNs_ = -1.0;
    mutable Double_t cachedTauScintDecayNs_ = -1.0;
    mutable Double_t cachedTauRecNs_ = -1.0;
    mutable Double_t cachedTauInNs_ = -1.0;
    mutable Double_t cachedPeakPerNs_ = 0.0;
    mutable Double_t cachedTPeakNs_ = 0.0;
    mutable Double_t cachedTailNs_ = 0.0;
    mutable std::vector<Double_t> cachedRiseTable_;
    mutable std::vector<Double_t> cachedFallTable_;
    mutable std::vector<Double_t> cachedJitterTable_; // T1 jitter * sqrt(N photons) [ns] on [0, tPeak]

    // TDC / QDC digitization specs (PETsys TOFPET 2C Table 2 & Paper Sec 3.4)
    Double_t tdcRMSNs = 0.020;     // intrinsic TDC RMS resolution [ns]
    Double_t qdcBaseLSB_pC = 9.0;  // pC*G_Q per LSB: at nominal G_Q=2.50 -> 3.60 pC/LSB (576 pC / 160 LSB); G_Q=1.00 -> 9.0 pC/LSB (~1440 pC)
    Double_t qdcRMS_LSB = 1.5;     // QDC electronic + cal residual noise [LSB]
    Double_t qdcMaxRange_LSB = 400.0; // linear QDC range [LSB]
    Double_t qdcNomRange_LSB = -1.0;  // if >0, nominal (qdc_d - f_QDC) plateau span override [LSB]
    Double_t qdcMaxScale = 1.0;    // fraction of (qdc_d - f_QDC) where QDC plateau occurs
    Double_t qdcOffset = 0.0;      // additive QDC pedestal/calibration offset [LSB] (applied after saturation/noise)
    Double_t maskSatLimit = 0.0;   // if >0, flag maskedBySat when v_fine/qdc_d > maskSatLimit
    Bool_t   allowNegativeQDC = kTRUE; // allow pedestal noise excursions below 0 instead of hard clamp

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

    // Time derivative of ExpConv
    static Double_t ExpConvDerivative(Double_t t, Double_t a, Double_t b)
    {
        if (t <= 0. || a <= 0. || b <= 0.) {
            return 0.0;
        }
        const Double_t maxTau = std::max(a, b);
        if (std::abs(a - b) <= 1e-6 * maxTau) {
            const Double_t avg = 0.5 * (a + b);
            return (1.0 - t / avg) * std::exp(-t / avg);
        }
        return (a * b / (a - b)) * (std::exp(-t / b) / b - std::exp(-t / a) / a);
    }

    /**
     * RMS spread [ns] of the emission time of one scintillation photon.
     */
    Double_t SinglePhotonSpreadNs() const
    {
        return std::hypot(std::max(0.0, tauScintRiseNs), std::max(0.0, tauScintDecayNs));
    }

    /**
     * Photon-statistics jitter of a leading-edge crossing at tNs, times sqrt(N photons) [ns].
     * The pulse is a sum of N responses h(t - t_i) with independent emission times t_i, so
     *   sigma_t * sqrt(N) = sqrt(<h^2> - <h>^2) / (d<h>/dt),
     * capped at the single-photon spread (the slope vanishes at the peak).
     */
    Double_t CrossingJitterSqrtN(Double_t tNs) const
    {
        const Double_t sigma1 = SinglePhotonSpreadNs();
        const Double_t denomH = tauInNs - tauRecNs;
        if (tNs <= 0. || tauScintDecayNs <= 0. || tauRecNs <= 0. || tauInNs <= 0.
            || std::abs(denomH) <= 1e-6 * std::max(tauInNs, tauRecNs)) {
            return sigma1;
        }
        const Double_t tauCross = tauInNs * tauRecNs / (tauInNs + tauRecNs);
        auto slope = [&](Double_t tau) {
            return ExpConvDerivative(tNs, tau, tauInNs) - ExpConvDerivative(tNs, tau, tauRecNs);
        };
        auto square = [&](Double_t tau) {
            return ExpConv(tNs, tau, 0.5 * tauInNs) - 2.0 * ExpConv(tNs, tau, tauCross)
                 + ExpConv(tNs, tau, 0.5 * tauRecNs);
        };
        Double_t dMean = slope(tauScintDecayNs);
        Double_t meanSq = square(tauScintDecayNs);
        Double_t norm = tauScintDecayNs;
        if (tauScintRiseNs > 0. && std::abs(tauScintDecayNs - tauScintRiseNs) > 1e-6 * tauScintDecayNs) {
            dMean -= slope(tauScintRiseNs);
            meanSq -= square(tauScintRiseNs);
            norm = tauScintDecayNs - tauScintRiseNs;
        }
        dMean /= norm * denomH;
        meanSq /= norm * denomH * denomH;
        if (dMean <= 0.) {
            return sigma1;
        }
        const Double_t mean = ConvolvedKernel(tNs);
        return std::min(sigma1, std::sqrt(std::max(0.0, meanSq - mean * mean)) / dMean);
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

        // Precompute normalized rising [0, tPeak] and falling [tPeak, tPeak + tTail] lookup tables
        cachedTailNs_ = 10.0 * std::max(tauRecNs, tauInNs);
        cachedRiseTable_.resize(kRiseTableN + 1);
        cachedFallTable_.resize(kFallTableN + 1);
        cachedJitterTable_.assign(kRiseTableN + 1, SinglePhotonSpreadNs());
        if (cachedPeakPerNs_ > 0.0 && cachedTPeakNs_ > 0.0) {
            for (Int_t i = 0; i <= kRiseTableN; ++i) {
                const Double_t t = cachedTPeakNs_ * (static_cast<Double_t>(i) / kRiseTableN);
                cachedRiseTable_[i] = std::clamp(ConvolvedKernel(t) / cachedPeakPerNs_, 0.0, 1.0);
            }
            for (Int_t i = 1; i <= kRiseTableN; ++i) {
                cachedJitterTable_[i] = CrossingJitterSqrtN(cachedTPeakNs_ * (static_cast<Double_t>(i) / kRiseTableN));
            }
            cachedJitterTable_[0] = cachedJitterTable_[1];
            cachedRiseTable_[0] = 0.0;
            cachedRiseTable_[kRiseTableN] = 1.0;

            for (Int_t i = 0; i <= kFallTableN; ++i) {
                const Double_t t = cachedTPeakNs_ + cachedTailNs_ * (static_cast<Double_t>(i) / kFallTableN);
                cachedFallTable_[i] = std::clamp(ConvolvedKernel(t) / cachedPeakPerNs_, 0.0, 1.0);
            }
            cachedFallTable_[0] = 1.0;
        } else {
            std::fill(cachedRiseTable_.begin(), cachedRiseTable_.end(), 0.0);
            std::fill(cachedFallTable_.begin(), cachedFallTable_.end(), 0.0);
        }
    }

    Double_t FindRisingCrossing(Double_t normThr) const
    {
        if (normThr <= 0.0 || cachedTPeakNs_ <= 0.0) {
            return 0.0;
        }
        if (normThr >= 1.0) {
            return cachedTPeakNs_;
        }
        Int_t lo = 0;
        Int_t hi = kRiseTableN;
        while (hi - lo > 1) {
            const Int_t mid = (lo + hi) >> 1;
            if (cachedRiseTable_[mid] < normThr) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        const Double_t y0 = cachedRiseTable_[lo];
        const Double_t y1 = cachedRiseTable_[hi];
        Double_t frac = 0.0;
        if (y1 > y0) {
            frac = std::clamp((normThr - y0) / (y1 - y0), 0.0, 1.0);
        }
        return cachedTPeakNs_ * ((static_cast<Double_t>(lo) + frac) / kRiseTableN);
    }

    Double_t FindFallingCrossing(Double_t normThr) const
    {
        if (normThr >= 1.0 || cachedTailNs_ <= 0.0) {
            return cachedTPeakNs_;
        }
        if (normThr <= cachedFallTable_[kFallTableN]) {
            return cachedTPeakNs_ + cachedTailNs_;
        }
        Int_t lo = 0;
        Int_t hi = kFallTableN;
        while (hi - lo > 1) {
            const Int_t mid = (lo + hi) >> 1;
            if (cachedFallTable_[mid] >= normThr) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        const Double_t y0 = cachedFallTable_[lo];
        const Double_t y1 = cachedFallTable_[hi];
        Double_t frac = 0.0;
        if (y0 > y1) {
            frac = std::clamp((y0 - normThr) / (y0 - y1), 0.0, 1.0);
        }
        return cachedTPeakNs_ + cachedTailNs_ * ((static_cast<Double_t>(lo) + frac) / kFallTableN);
    }

    /**
     * RMS jitter [ns] of the T1 crossing at tT1Ns for a pulse made of nDetected photons.
     * photonSpreadNs is the extra spread per photon (optical path, SiPM transit time).
     */
    Double_t PhotonJitterNs(Double_t tT1Ns, Int_t nDetected, Double_t photonSpreadNs) const
    {
        if (nDetected <= 0) {
            return 0.0;
        }
        UpdatePulseCache();
        const Double_t sigma1 = SinglePhotonSpreadNs();
        if (cachedTPeakNs_ <= 0.0 || sigma1 <= 0.0) {
            return photonSpreadNs / std::sqrt(static_cast<Double_t>(nDetected));
        }
        const Double_t pos = std::clamp(tT1Ns / cachedTPeakNs_, 0.0, 1.0) * kRiseTableN;
        const Int_t i0 = std::min(static_cast<Int_t>(pos), kRiseTableN - 1);
        const Double_t jitter = cachedJitterTable_[i0] + (pos - i0) * (cachedJitterTable_[i0 + 1] - cachedJitterTable_[i0]);
        return jitter * std::hypot(1.0, photonSpreadNs / sigma1) / std::sqrt(static_cast<Double_t>(nDetected));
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
     * nDetected (photons in the pulse) and photonSpreadNs (spread per photon besides the
     * scintillator emission) set the photon-statistics time jitter; nDetected = 0 turns it off.
     */
    static Double_t LsbDacToMv(Int_t dacCode)
    {
        // PETsys TOFPET2 / cubodaq DAC-to-mV step calibration
        switch (dacCode) {
            case 48: return 14.718;
            case 50: return 13.026;
            case 55: return 8.250;
            case 56: return 7.502;
            case 57: return 5.670;
            case 59: return 4.468;
            case 60: return 3.330;
            default: return std::max(0.5, 13.026 - 0.95 * static_cast<Double_t>(dacCode - 50));
        }
    }

    static UInt_t DecodeQdcIntgClocks(UInt_t cfgN)
    {
        // PETsys TOFPET 2C Datasheet Table 27
        if (cfgN <= 15U) return cfgN;
        if (cfgN <= 31U) return 2U * cfgN - 16U;
        return 4U * cfgN - 78U;
    }

    TOFPETRawHit Digitize(Double_t arrivalTimeNs,
                          Double_t chargePC,
                          uint8_t tofpetId = 0,
                          uint8_t channel = 0,
                          uint8_t tac = 0,
                          Int_t nDetected = 0,
                          Double_t photonSpreadNs = 0.,
                          Double_t trigChargePC = -1.0) const
    {
        TOFPETRawHit hit;
        hit.tofpet_id = tofpetId;
        hit.channel = channel;
        hit.tac = tac;
        if (masked || chargePC <= 0.) {
            return hit;
        }

        // Convert charge [pC] to TIA T-branch peak voltage [mV] using cached convolved peak
        // V_peak [mV] = Q [pC] * k_peak [ns^-1] * g_t [Ohm] (since 1e-12 * 1e9 * 1e3 = 1)
        UpdatePulseCache();
        const Double_t qPeakPC = (trigChargePC >= 0.0) ? trigChargePC : chargePC;
        const Double_t vPeakUnclipped_mV = qPeakPC * cachedPeakPerNs_ * g_t;
        const Double_t vNoiseDraw_mV = (vNoiseT_mV > 0.) ? gRandom->Gaus(0., vNoiseT_mV) : 0.0;
        const Double_t vPeak_mV = vSat_mV * std::tanh(vPeakUnclipped_mV / std::max(1.0, vSat_mV)) + vNoiseDraw_mV;

        if (vPeak_mV < thrT1_mV) {
            return hit;
        }
        if (requireT2 && vPeak_mV < thrT2_mV) {
            return hit;
        }
        if (requireE || vetoOnE) {
            const Double_t vPeakEUnclipped_mV = vPeakUnclipped_mV * (g_e / std::max(1.0, g_t));
            Double_t vPeakE_mV = vSat_mV * std::tanh(vPeakEUnclipped_mV / std::max(1.0, vSat_mV));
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

        // Find T1 rising-edge crossing (timewalk) and T2 rising/falling-edge crossings along the
        // pre-saturation pulse vSat * tanh(vPeakUnclipped * shape(t) / vSat) + vNoise, matching DigitizeWaveform().
        const Double_t vSatSafe_mV = std::max(1.0, vSat_mV);
        const Double_t effThrT1_mV = std::max(0.0, thrT1_mV - vNoiseDraw_mV);
        const Double_t vLinReq1_mV = vSatSafe_mV * std::atanh(std::clamp(effThrT1_mV / vSatSafe_mV, 0.0, 0.9999));
        const Double_t vPeakSafeLin_mV = std::max(vLinReq1_mV + 1e-3, vPeakUnclipped_mV);
        const Double_t tT1 = FindRisingCrossing(std::clamp(vLinReq1_mV / vPeakSafeLin_mV, 0.0, 0.999));
        Double_t tQStart = tT1;
        if (requireT2) {
            const Double_t effThrT2_mV = std::max(0.0, thrT2_mV - vNoiseDraw_mV);
            const Double_t vLinReq2_mV = vSatSafe_mV * std::atanh(std::clamp(effThrT2_mV / vSatSafe_mV, 0.0, 0.9999));
            const Double_t normThr2 = std::clamp(vLinReq2_mV / std::max(vLinReq2_mV + 1e-3, vPeakUnclipped_mV), 0.0, 0.999);
            const Double_t tT2Rise = FindRisingCrossing(normThr2);
            if (t1DelayNs > 0.) {
                const Double_t tT2Fall = FindFallingCrossing(normThr2);
                if (tT1 + t1DelayNs > tT2Fall) {
                    return hit; // FDCR rejection when delayed T1 misses T2 falling edge
                }
            }
            tQStart = std::max(tT1 + std::max(0.0, t1DelayNs), tT2Rise);
        }

        hit.accepted = kTRUE;
        hit.timewalkNs = tT1;

        const Double_t clkPeriodNs = 1000.0 / clockFreqMHz;
        Double_t tMeasNs = arrivalTimeNs + tT1;
        const Double_t jitterNs = PhotonJitterNs(tT1, nDetected, photonSpreadNs);
        if (jitterNs > 0.) {
            tMeasNs += gRandom->Gaus(0., jitterNs);
        }
        if (tdcRMSNs > 0.) {
            tMeasNs += gRandom->Gaus(0., tdcRMSNs);
        }
        const Double_t tClk = tMeasNs / clkPeriodNs;
        hit.t_coarse = static_cast<int64_t>(std::floor(tClk));
        const Double_t phi = tClk - static_cast<Double_t>(hit.t_coarse);
        const Double_t tfRaw = tdc_c + tdc_b * phi + tdc_a * phi * phi;
        hit.t_fine = static_cast<uint16_t>(std::clamp(std::llround(tfRaw), 0LL, 1023LL));

        hit.v_coarse = static_cast<uint16_t>(std::min<UInt_t>(1023U, qdcIntgCycles));
        const Double_t qdcLSB_pC = qdcBaseLSB_pC / std::max(1e-3, g_q);
        const Double_t gatedChargePC = chargePC * QDCGateFraction(tQStart);
        Double_t qdcVal = gatedChargePC / qdcLSB_pC;
        const Double_t xQDC = static_cast<Double_t>(hit.v_coarse) - EvalTDCFraction(hit.t_fine);
        const Double_t qdcBase = EvalQDCBaseline(xQDC);
        const Double_t qdcCeilRaw = (qdcNomRange_LSB > 0.0) ? qdcNomRange_LSB : std::max(1.0, qdc_d - qdcBase);
        const Double_t qdcCeil = std::min(qdcMaxRange_LSB, std::max(1.0, qdcMaxScale * qdcCeilRaw));
        if (qdcVal > 0.0) {
            const Double_t rSat = qdcVal / qdcCeil;
            qdcVal = qdcVal / std::pow(1.0 + std::pow(std::min(rSat, 100.0), 8.0), 0.125);
        }
        if (qdcRMS_LSB > 0.) {
            qdcVal += gRandom->Gaus(0., qdcRMS_LSB);
        }
        const Double_t minQ = allowNegativeQDC ? -50.0 : 0.0;
        qdcVal = std::clamp(qdcVal, minQ, qdcCeil);
        hit.calibratedQDC = qdcVal;

        const Double_t vfRaw = qdcBase + qdcVal;
        hit.v_fine = static_cast<uint16_t>(std::clamp(std::llround(vfRaw), 0LL, 1023LL));
        hit.calibratedTimeNs = (static_cast<Double_t>(hit.t_coarse) + EvalTDCFraction(hit.t_fine)) * clkPeriodNs;
        hit.timestampCalChi2 = tdc_chi2;
        hit.timestampCalDof = tdc_dof;
        hit.valueCalChi2 = qdc_chi2;
        hit.valueCalDof = qdc_dof;
        const Float_t vSatFrac = (qdc_d > 0.) ? static_cast<Float_t>(vfRaw / qdc_d) : 0.0f;
        if (vfRaw >= 1023.0) {
            hit.valueSaturation = std::max(1.0f, vSatFrac);
        } else {
            hit.valueSaturation = vSatFrac;
        }
        hit.maskedBySat = (maskSatLimit > 0. && hit.valueSaturation > maskSatLimit) ? kTRUE : kFALSE;
        hit.calibratedQDC += qdcOffset;
        return hit;
    }

    /**
     * Time-domain multi-pulse TOFPET2 digitization:
     * sums I_IN(t) = sum_k q_k * k(t - t_k) on a 0.5 ns grid, applies V_sat(400 mV)
     * TIA saturation, evaluates T1/T2/FDCR/E trigger logic with deadTimeNs lockout,
     * and integrates Q_IN over [t_Q_start, t_Q_start + intgWindowNs].
     */
    TOFPETRawHit DigitizeWaveform(const std::vector<std::pair<Double_t, Double_t>>& timeChargesPC,
                                  uint8_t tofpetId = 0,
                                  uint8_t channel = 0,
                                  uint8_t tac = 0,
                                  Int_t nDetectedPrompt = 0,
                                  Double_t photonSpreadNs = 0.) const
    {
        TOFPETRawHit hit;
        hit.tofpet_id = tofpetId;
        hit.channel = channel;
        hit.tac = tac;
        if (masked || timeChargesPC.empty()) {
            return hit;
        }
        if (timeChargesPC.size() == 1) {
            return Digitize(timeChargesPC[0].first, timeChargesPC[0].second, tofpetId, channel, tac,
                            nDetectedPrompt, photonSpreadNs);
        }

        UpdatePulseCache();
        Double_t tMin = 1e30;
        Double_t tMax = -1e30;
        for (const auto& tc : timeChargesPC) {
            if (tc.second > 0.) {
                tMin = std::min(tMin, tc.first);
                tMax = std::max(tMax, tc.first);
            }
        }
        if (tMin > tMax) {
            return hit;
        }

        const Double_t gateNs = QDCIntegrationWindowNs();
        const Double_t winCap = (eventWindowNs > 0.) ? eventWindowNs : 400.0;
        const Double_t tScanEnd = std::min(tMax + 150.0, tMin + winCap + 20.0);
        const Double_t dt = 0.5;
        const Int_t nBins = std::max(2, static_cast<Int_t>(std::ceil((tScanEnd - tMin) / dt)) + 1);

        const Double_t noiseGlobal_mV = (vNoiseT_mV > 0.) ? gRandom->Gaus(0., vNoiseT_mV) : 0.0;
        Double_t tT1 = -1.0;
        Double_t tQStart = -1.0;
        Bool_t t1Active = kFALSE;
        Double_t tT1Rise = -1e9;
        Bool_t accepted = kFALSE;

        for (Int_t b = 0; b < nBins; ++b) {
            const Double_t t = tMin + static_cast<Double_t>(b) * dt;
            Double_t iIn_pCns = 0.0;
            for (const auto& tc : timeChargesPC) {
                const Double_t age = t - tc.first;
                if (age > 0.0 && age < 600.0) {
                    iIn_pCns += tc.second * ConvolvedKernel(age);
                }
            }
            const Double_t vLinT_mV = iIn_pCns * g_t;
            const Double_t vOutT_mV = vSat_mV * std::tanh(vLinT_mV / std::max(1.0, vSat_mV)) + noiseGlobal_mV;

            const Bool_t doT1 = (vOutT_mV >= thrT1_mV);
            const Bool_t doT2 = (!requireT2) || (vOutT_mV >= thrT2_mV);

            if (doT1) {
                if (!t1Active) {
                    t1Active = kTRUE;
                    tT1Rise = t;
                }
            } else {
                t1Active = kFALSE;
            }

            const Bool_t fdcrOK = (!requireT2 || t1DelayNs <= 0.0) || (t1Active && (t - tT1Rise >= t1DelayNs));
            if (t1Active && doT1 && doT2 && fdcrOK) {
                Bool_t passE = kTRUE;
                if (requireE || vetoOnE) {
                    const Double_t vOutE_mV = vSat_mV * std::tanh((iIn_pCns * g_e) / std::max(1.0, vSat_mV));
                    if (requireE && vOutE_mV < thrE_mV) passE = kFALSE;
                    if (vetoOnE && vOutE_mV >= thrE_mV) passE = kFALSE;
                }
                if (passE) {
                    tT1 = tT1Rise;
                    tQStart = t;
                    accepted = kTRUE;
                    break;
                }
            }
        }

        if (!accepted) {
            return hit;
        }

        hit.accepted = kTRUE;
        hit.timewalkNs = std::max(0.0, tT1 - tMin);

        const Double_t clkPeriodNs = 1000.0 / clockFreqMHz;
        Double_t tMeasNs = tT1;
        const Double_t jitterNs = PhotonJitterNs(hit.timewalkNs, nDetectedPrompt, photonSpreadNs);
        if (jitterNs > 0.) {
            tMeasNs += gRandom->Gaus(0., jitterNs);
        }
        if (tdcRMSNs > 0.) {
            tMeasNs += gRandom->Gaus(0., tdcRMSNs);
        }
        const Double_t tClk = tMeasNs / clkPeriodNs;
        hit.t_coarse = static_cast<int64_t>(std::floor(tClk));
        const Double_t phi = tClk - static_cast<Double_t>(hit.t_coarse);
        const Double_t tfRaw = tdc_c + tdc_b * phi + tdc_a * phi * phi;
        hit.t_fine = static_cast<uint16_t>(std::clamp(std::llround(tfRaw), 0LL, 1023LL));

        // Integrate Q_IN exact analytically over [tQStart, tQStart + gateNs]
        const Double_t tQEnd = (gateNs > 0.) ? (tQStart + gateNs) : (tQStart + 400.0);
        Double_t gatedChargePC = 0.0;
        for (const auto& tc : timeChargesPC) {
            if (tc.second > 0. && tc.first < tQEnd) {
                const Double_t dtEnd = tQEnd - tc.first;
                const Double_t dtStart = std::max(0.0, tQStart - tc.first);
                gatedChargePC += tc.second * std::max(0.0, ConvolvedCDF(dtEnd) - ConvolvedCDF(dtStart));
            }
        }

        hit.v_coarse = static_cast<uint16_t>(std::min<UInt_t>(1023U, qdcIntgCycles));
        const Double_t qdcLSB_pC = qdcBaseLSB_pC / std::max(1e-3, g_q);
        Double_t qdcVal = gatedChargePC / qdcLSB_pC;
        const Double_t xQDC = static_cast<Double_t>(hit.v_coarse) - EvalTDCFraction(hit.t_fine);
        const Double_t qdcBase = EvalQDCBaseline(xQDC);
        const Double_t qdcCeilRaw = (qdcNomRange_LSB > 0.0) ? qdcNomRange_LSB : std::max(1.0, qdc_d - qdcBase);
        const Double_t qdcCeil = std::min(qdcMaxRange_LSB, std::max(1.0, qdcMaxScale * qdcCeilRaw));
        if (qdcVal > 0.0) {
            const Double_t rSat = qdcVal / qdcCeil;
            qdcVal = qdcVal / std::pow(1.0 + std::pow(std::min(rSat, 100.0), 8.0), 0.125);
        }
        if (qdcRMS_LSB > 0.) {
            qdcVal += gRandom->Gaus(0., qdcRMS_LSB);
        }
        const Double_t minQ = allowNegativeQDC ? -50.0 : 0.0;
        qdcVal = std::clamp(qdcVal, minQ, qdcCeil);
        hit.calibratedQDC = qdcVal;

        const Double_t vfRaw = qdcBase + qdcVal;
        hit.v_fine = static_cast<uint16_t>(std::clamp(std::llround(vfRaw), 0LL, 1023LL));
        hit.calibratedTimeNs = (static_cast<Double_t>(hit.t_coarse) + EvalTDCFraction(hit.t_fine)) * clkPeriodNs;
        hit.timestampCalChi2 = tdc_chi2;
        hit.timestampCalDof = tdc_dof;
        hit.valueCalChi2 = qdc_chi2;
        hit.valueCalDof = qdc_dof;
        const Float_t vSatFrac = (qdc_d > 0.) ? static_cast<Float_t>(vfRaw / qdc_d) : 0.0f;
        if (vfRaw >= 1023.0) {
            hit.valueSaturation = std::max(1.0f, vSatFrac);
        } else {
            hit.valueSaturation = vSatFrac;
        }
        hit.maskedBySat = (maskSatLimit > 0. && hit.valueSaturation > maskSatLimit) ? kTRUE : kFALSE;
        hit.calibratedQDC += qdcOffset;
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

        std::unordered_map<uint64_t, std::tuple<Double_t, Double_t, Double_t>> feLsb;
        std::ifstream fFe(runDir + "/fe.csv");
        if (fFe.is_open()) {
            std::string line;
            std::getline(fFe, line);
            while (std::getline(fFe, line)) {
                if (line.empty()) continue;
                std::stringstream ss(line);
                std::vector<std::string> cols;
                std::string tok;
                while (std::getline(ss, tok, ',')) cols.push_back(stripQuotes(tok));
                if (cols.size() < 5) continue;
                try {
                    const UInt_t bId = static_cast<UInt_t>(std::stoul(cols[0]));
                    const UInt_t feId = static_cast<UInt_t>(std::stoul(cols[1]));
                    const Double_t le = TOFPET::LsbDacToMv(std::stoi(cols[2]));
                    const Double_t lt1 = TOFPET::LsbDacToMv(std::stoi(cols[3]));
                    const Double_t lt2 = TOFPET::LsbDacToMv(std::stoi(cols[4]));
                    feLsb[MakeKey(bId, feId, 0, 0)] = std::make_tuple(lt1, lt2, le);
                } catch (...) {
                    continue;
                }
            }
        }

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
                    auto itLsb = feLsb.find(MakeKey(bId, feId, 0, 0));
                    if (itLsb != feLsb.end()) {
                        cfg.lsbThrT1_mV = std::get<0>(itLsb->second);
                        cfg.lsbThrT2_mV = std::get<1>(itLsb->second);
                        cfg.lsbThrE_mV  = std::get<2>(itLsb->second);
                    }
                    if (cols[6] == "3_ns") cfg.t1DelayNs = 3.0;
                    else if (cols[6] == "6_ns") cfg.t1DelayNs = 6.0;
                    else if (cols[6] == "8_ns") cfg.t1DelayNs = 8.0;
                    else cfg.t1DelayNs = 0.0;
                    cfg.g_e = std::stod(cols[7]);
                    std::string gqStr = cols[8];
                    std::replace(gqStr.begin(), gqStr.end(), '_', '.');
                    cfg.g_q = std::stod(gqStr);
                    cfg.g_t = std::stod(cols[9]);
                    cfg.masked = (!cols[10].empty() && std::stoi(cols[10]) != 0);
                    const UInt_t intgRawN = static_cast<UInt_t>(std::stoul(cols[13]));
                    cfg.qdcIntgCycles = TOFPET::DecodeQdcIntgClocks(intgRawN);
                    if (!cols[14].empty()) cfg.thrE_mV  = std::stod(cols[14]) * cfg.lsbThrE_mV;
                    if (!cols[16].empty()) cfg.thrT1_mV = std::stod(cols[16]) * cfg.lsbThrT1_mV;
                    if (!cols[18].empty()) cfg.thrT2_mV = std::stod(cols[18]) * cfg.lsbThrT2_mV;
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
