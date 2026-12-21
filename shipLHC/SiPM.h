#ifndef SIPM_H
#define SIPM_H 1

#include <algorithm>
#include <cmath>
#include "Rtypes.h"
#include "TRandom.h"

// Output of the SiPM photon-to-avalanche simulation for one channel
struct SiPMResponse
{
    Int_t    nPrimaryPE = 0;       // primary photons detected (before cell saturation)
    Int_t    nFiredCells = 0;      // microcells fired by primary photons
    Int_t    nCrosstalkPE = 0;     // secondary avalanches from optical crosstalk
    Int_t    nTotalAvalanches = 0; // nFiredCells + nCrosstalkPE
    Double_t nAfterpulsePE = 0.;   // recovery-weighted afterpulse equivalent [pe]
    Int_t    nDarkCounts = 0;      // DCR placeholder (0 while enableDCR is false)
    Double_t nEffectivePE = 0.;    // gain-smeared photoelectron equivalent [pe]
    Double_t chargeElectrons = 0.; // total avalanche charge [e]
    Double_t chargePC = 0.;        // total avalanche charge [pC]
};

/**
 * Physical description of a single SiPM coupled to a scintillator bar or fiber end.
 * Shared across MuFilter and Scifi light-transport / digitization models.
 */
struct SiPM
{
    Int_t    modelType = 0;      // 0: Hamamatsu S14160/S14161 (MuFilter), 1: S13552 (SciFi)
    Int_t    channelIndex = 0;   // 0-based channel index on that bar/mat end
    Bool_t   isSmall = kFALSE;   // true for small-area SiPMs (e.g. US channels 2, 5)
    Double_t posAlongEnd = 0.;   // transverse coordinate along the bar/mat end [cm]
    Double_t area = 0.09;        // active area [cm^2] (default 3x3 mm^2)
    Int_t    nCells = 3531;      // total microcells (S14160/S14161-3050HS: 3531)
    Double_t nCoupling = 1.46;   // refractive index of optical coupling (gel ~1.46, air 1.00)
    Bool_t   hasGel = kTRUE;     // whether optical gel couples this SiPM to the scintillator

    Double_t vOver = 2.7;        // overvoltage [V]
    Double_t gain = 0.;          // SiPM gain G(V_over)
    Double_t pCt = 0.;           // optical crosstalk probability P_ct(V_over)
    Double_t pde = 0.;           // photon detection efficiency PDE(V_over)
    Double_t sigmaPE = 0.1;      // single-p.e. relative gain spread [pe]
    Double_t sptr = 0.08;        // single-photon transit time spread sigma_SPTR [ns]

    // Afterpulsing (arXiv:2411.16710v2 §3.2, §5; S14160 defaults)
    Double_t pAp = 0.005;        // afterpulsing probability per avalanche
    Double_t tauRec = 60.0;      // microcell recovery time tau_rec = R_Q*C_J [ns]
    Double_t tauAp = 20.0;       // trapped-carrier release time tau_AP [ns]

    // DCR placeholder (disabled)
    Double_t dcrPerAreaHz = 1.0e7; // unirradiated S14160 ~100 kHz/mm^2 at 25 C [Hz/cm^2]
    Bool_t   enableDCR = kFALSE;   // keep disabled for now

    SiPM() { SetVOver(vOver); }

    // Set overvoltage [V] and update gain, crosstalk probability, PDE, and SPTR
    void SetVOver(Double_t vOverVolts)
    {
        vOver = vOverVolts;
        if (modelType == 1) {
            // Hamamatsu S13552 (128-ch SciFi MPPC array, KAPD1083E)
            gain = std::max(0., 8.264e5 * (vOver - 0.097));
            pCt  = std::clamp(0.4121 * (1.0 - std::exp(-(vOver - 1.595) / 16.97)), 0., 1.);
            pde  = std::clamp(0.6508 * (1.0 - std::exp(-(vOver - 0.103) / 2.556)), 0., 1.);
        } else {
            // Hamamatsu S14160/S14161 (MuFilter)
            gain = std::max(0., 940516. * (vOver - 0.0321));
            pCt  = std::clamp(0.05192 * (vOver - 1.087), 0., 1.);
            pde  = std::clamp(0.5733 * (1.0 - std::exp(-(vOver - 0.686) / 0.934)), 0., 1.);
        }
        // Effective SPTR ~70-100 ps vs V_over
        sptr = 0.060 + 0.055 / std::max(0.5, vOver);
    }

    // Construct a SciFi Hamamatsu S13552 channel (230 x 1625 um, 104 pixels, V_over=3.5 V typ.)
    static SiPM MakeS13552(Double_t vOverVolts = 3.5)
    {
        SiPM s;
        s.modelType = 1;
        s.area = 0.023 * 0.1625;
        s.nCells = 104;
        s.nCoupling = 1.00;
        s.hasGel = kFALSE;
        s.dcrPerAreaHz = 60.0e3 / s.area;
        s.SetVOver(vOverVolts);
        return s;
    }

    /**
     * Simulate the photon-to-avalanche chain:
     *   1. Primary detections: Poisson(nIncidentPhotons * pde)
     *   2. Microcell saturation: Binomial(nCells, 1 - exp(-nPrimary / nCells))
     *   3. Optical crosstalk branching cascade (with cell-occupancy saturation)
     *   4. Afterpulsing with recovery-weighted amplitude (optional gateNs cut)
     *   5. Single-p.e. Gaussian gain spread and total charge conversion
     */
    SiPMResponse Detect(Double_t nIncidentPhotons, Double_t gateNs = 0.) const
    {
        SiPMResponse resp;
        if (nIncidentPhotons <= 0. || pde <= 0.)
            return resp;

        resp.nPrimaryPE = static_cast<Int_t>(gRandom->Poisson(nIncidentPhotons * pde));
        if (resp.nPrimaryPE <= 0)
            return resp;

        if (nCells > 0) {
            const Double_t pFire = 1.0 - std::exp(-static_cast<Double_t>(resp.nPrimaryPE) / nCells);
            resp.nFiredCells = static_cast<Int_t>(gRandom->Binomial(nCells, pFire));
        } else {
            resp.nFiredCells = resp.nPrimaryPE;
        }

        Int_t totalFired = resp.nFiredCells;
        if (pCt > 0. && totalFired > 0) {
            Int_t nGen = resp.nFiredCells;
            while (nGen > 0 && (nCells <= 0 || totalFired < nCells)) {
                Double_t availFrac = 1.0;
                if (nCells > 0) {
                    availFrac = static_cast<Double_t>(nCells - totalFired) / nCells;
                }
                const Double_t pStep = std::clamp(pCt * availFrac, 0., 1.);
                const Int_t nNext = static_cast<Int_t>(gRandom->Binomial(nGen, pStep));
                resp.nCrosstalkPE += nNext;
                totalFired += nNext;
                nGen = nNext;
            }
        }

        resp.nTotalAvalanches = resp.nFiredCells + resp.nCrosstalkPE;

        if (pAp > 0. && resp.nTotalAvalanches > 0 && tauAp > 0. && tauRec > 0.) {
            const Int_t nAP = static_cast<Int_t>(
                gRandom->Binomial(resp.nTotalAvalanches, std::clamp(pAp, 0., 1.)));
            for (Int_t i = 0; i < nAP; ++i) {
                Double_t tAp = 0.;
                while (true) {
                    tAp = -tauAp * std::log(std::max(1e-12, gRandom->Uniform()));
                    if (gRandom->Uniform() <= (1.0 - std::exp(-tAp / tauRec)))
                        break;
                }
                if (gateNs <= 0. || tAp <= gateNs)
                    resp.nAfterpulsePE += 1.0 - std::exp(-tAp / tauRec);
            }
        }

        // DCR placeholder (inactive while enableDCR is kFALSE)
        (void)dcrPerAreaHz;
        (void)enableDCR;

        const Double_t totalMeanPE = resp.nTotalAvalanches + resp.nAfterpulsePE;
        if (totalMeanPE > 0.) {
            Double_t nEff;
            if (sigmaPE > 0.) {
                nEff = gRandom->Gaus(totalMeanPE, std::sqrt(totalMeanPE) * sigmaPE);
            } else {
                nEff = totalMeanPE;
            }
            resp.nEffectivePE = std::max(0., nEff);
            resp.chargeElectrons = resp.nEffectivePE * gain;
            resp.chargePC = resp.chargeElectrons * 1.602176634e-7;
        }
        return resp;
    }
};

#endif
