#ifndef SCIFIFIBER_H
#define SCIFIFIBER_H 1

#include <vector>
#include "Rtypes.h"

class Scifi;

// Output of the SciFi optical transport calculation for one fiber/channel.
struct ScifiTransportResult
{
    Double_t nExit = 0.;           // expected photons reaching the SiPM channel
    Double_t meanTransitTime = 0.; // mean arrival time (optical + scintillator decay) [ns]
    Double_t timeDispersion = 0.;  // RMS arrival-time spread [ns]
    Double_t directTimeSpread = 0.; // RMS optical spread of the direct light only, without emission time [ns]
};

/**
 * Optical properties and cylindrical skew-ray light transport for a Kuraray
 * SCSF-78 double-clad round scintillating fiber in SND@LHC SciFi mats.
 */
class ScifiFiber
{
  public:
    ScifiFiber() = default;

    Double_t length = 39.0;        // fiber length [cm]
    Double_t rCore = 0.011;        // polystyrene core radius [cm] (220 um dia.)
    Double_t rClad1 = 0.01175;     // inner PMMA cladding outer radius [cm]
    Double_t rClad2 = 0.0125;      // outer FP cladding outer radius [cm] (250 um OD)
    Double_t channelWidth = 0.025; // SiPM channel pitch [cm] (250 um)

    Double_t nScint = 1.59;        // SCSF-78 polystyrene scintillator core refractive index
    Double_t nClad2 = 1.42;        // outer fluorinated-polymer cladding index
    Double_t nEnd = 1.00;          // dry-contact air gap index at readout end
    Double_t nSiPM = 1.55;         // S13552 epoxy entrance window refractive index
    Double_t attLength = 467.0;    // bulk attenuation length [cm]
    Double_t lightYield = 8000.0;  // intrinsic scintillation yield [photons / MeV]

    Double_t wallReflectivity = 0.99961; // core-cladding TIR reflectivity per bounce
    Double_t scintRiseTime = 0.0;      // scintillator rise time tau_r [ns]
    Double_t scintDecayTime = 2.8;     // scintillator decay time tau_d [ns]

    // Linear core-to-channel geometric acceptance (2*rCore / channelWidth = 220/250).
    Double_t CoreToChannelFactor() const;

    // Construct a ScifiFiber from Scifi configuration parameters.
    static ScifiFiber FromConfig(const Scifi& det);

    /**
     * Cylindrical skew-ray light transport with double Fresnel (Core->End->SiPM),
     * zig-zag bulk attenuation, far-end reflection, and 220/250 core-to-channel scaling.
     */
    ScifiTransportResult Transport(Double_t distCm, Double_t visibleEnergyMeV) const;

    // Sample one scintillation emission time [ns]
    Double_t SampleScintTime() const;

    /**
     * Effective SCSF-78 quenching (Poeschl et al. 2021 Table 2 spline) for unquenched
     * MC points (ScifiPoint::HasVisibleEnergyLoss() is false).
     */
    static Double_t QuenchEnergyDeposit(Double_t edepMeV, Double_t dEdxMeVCm, Int_t pdgCode = 0);

  private:
    ScifiTransportResult TransportExact(Double_t distCm) const;
    mutable std::vector<ScifiTransportResult> fLUT; // cached 1-MeV transport vs distCm
    mutable Double_t fLUTLength = -1.;
    mutable Double_t fLUTWallR = -1.;
    mutable Double_t fLUTAttLen = -1.;
};

#endif
