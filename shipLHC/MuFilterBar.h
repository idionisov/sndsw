#ifndef MUFILTERBAR_H
#define MUFILTERBAR_H 1

#include <vector>
#include "Rtypes.h"

class MuFilter;

/** Output of the MuFilter optical light-transport calculation for one bar end. */
struct LightTransportResult
{
    Double_t nExit = 0.;           // expected number of photons exiting the bar end
    Double_t meanTransitTime = 0.; // mean optical transit time <dt> [ns]
    Double_t timeDispersion = 0.;  // RMS optical transit-time spread sigma_t [ns]
};

/**
 * Physical and optical properties of a single MuFilter scintillator bar,
 * mapped from its detID and the active geometry configuration (TB23 or TI18).
 */
class MuFilterBar
{
  public:
    MuFilterBar() = default;

    Int_t    detID = -1;
    Int_t    subsystem = -1;     // 0: Veto, 1: Upstream, 2: Downstream
    Double_t length = 0.;        // bar length along readout axis [cm]
    Double_t width = 0.;         // transverse width [cm]
    Double_t thickness = 0.;     // thickness along beam z [cm]
    Int_t    nSides = 0;         // 1 or 2 readout ends
    Int_t    nSiPMs = 0;         // number of SiPMs per readout end

    Double_t nScint = 1.58;      // EJ-200 refractive index
    Double_t nAir = 1.00;        // surrounding medium (air/wrapping) refractive index
    Double_t attLength = 380.;   // bulk attenuation length [cm]
    Double_t lightYield = 10000.;// intrinsic scintillation yield [photons / MeV]
    Double_t wallReflectivity = 1.0; // TIR wall reflectivity per bounce (1.0 = ideal)
    Double_t farMirrorRefl = -1.0;   // opposite-end mirror reflectivity (<0: dielectric Fresnel)
    Double_t scintRiseTime = 0.9;    // scintillator rise time tau_R [ns]
    Double_t scintDecayTime = 2.1;   // scintillator decay time tau_F [ns]

    Double_t nEndLeft = 1.46;    // end-face coupling refractive index (left / top)
    Double_t nEndRight = 1.46;   // end-face coupling refractive index (right / bottom)
    Double_t nSiPM = 1.57;       // SiPM entrance window refractive index (<=0 to skip)
    Bool_t   hasGelLeft = kTRUE; // optical gel present at left/top end
    Bool_t   hasGelRight = kTRUE;// optical gel present at right/bottom end

    std::vector<Double_t> leftSiPMAreas;  ///< active SiPM areas [cm^2] on left/top end
    std::vector<Double_t> rightSiPMAreas; ///< active SiPM areas [cm^2] on right end (empty if nSides == 1)

    // Construct a MuFilterBar for detID from MuFilter configuration parameters. 
    static MuFilterBar FromDetID(const MuFilter& det, Int_t detID);

    /**
     * 1D-reduced 3D rectangular-bar light transport to one bar end.
     * @param distCm           Distance from energy deposit to that bar end [cm].
     * @param visibleEnergyMeV Quenched visible energy deposit [MeV].
     * @param isRightEnd       false = left/top end, true = right end.
     */
    LightTransportResult Transport(Double_t distCm, Double_t visibleEnergyMeV, Bool_t isRightEnd) const;

    /**
     * Distribute bar-end exiting photons across the SiPMs on that end
     * by geometric area fraction (sipm.area / (width * thickness)).
     */
    std::vector<Double_t> ChannelIncidentPhotons(Double_t nExit, Bool_t isRightEnd) const;

    /** Sample one scintillation emission time [ns] from (1 - exp(-t/tau_R))*exp(-t/tau_F). */
    Double_t SampleScintTime() const;
};

#endif
