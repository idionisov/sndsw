#include "sndScifiHit.h"
#include "Scifi.h"
#include "ScifiFiber.h"
#include "ShipUnit.h"
#include <cmath>
#include "TROOT.h"
#include "FairRunSim.h"
#include "TGeoNavigator.h"
#include "TGeoManager.h"
#include "TGeoBBox.h"
#include <TRandom.h>
#include <iomanip> 

namespace {
     //parameters for simulating the digitized information
     const Float_t ly_loss_params[4] = {20., 300.}; //x_0, lambda
     const Float_t npix_to_qdc_params[4] = {0.172, -1.31, 0.006, 0.33}; // A, B, sigma_A, sigma_B
}

// -----   Default constructor   -------------------------------------------
sndScifiHit::sndScifiHit()
  : SndlhcHit()
{
 flag = true;
}
// -----   Standard constructor   ------------------------------------------
sndScifiHit::sndScifiHit(Int_t detID)
  : SndlhcHit(detID)
{
 flag = true;
}
// -----   Pre-digitized constructor   -------------------------------------
sndScifiHit::sndScifiHit(Int_t detID, Float_t qdc, Float_t timeNs, Bool_t valid)
  : SndlhcHit(detID)
{
 nSides = 1;
 nSiPMs = 1;
 for (unsigned int j = 0; j < 16; ++j) {
    signals[j] = -1;
    times[j] = -1;
 }
 fDetectorID = detID;
 flag = valid;
 signals[0] = qdc;
 times[0] = timeNs;
}
// -----   constructor from point class  ------------------------------------------
sndScifiHit::sndScifiHit (int SiPMChan, std::vector<ScifiPoint*> V, std::vector<Float_t> W)
{
     Scifi* ScifiDet = dynamic_cast<Scifi*> (gROOT->GetListOfGlobals()->FindObject("Scifi") );
     Float_t nphe_min = ScifiDet->GetConfParF("Scifi/nphe_min");
     Float_t timeResol = ScifiDet->GetConfParF("Scifi/timeResol") / ShipUnit::ns;
     Float_t signalSpeed = ScifiDet->GetConfParOr("Scifi/signalSpeed", 17.45f * Float_t(ShipUnit::cm / ShipUnit::ns)) / (ShipUnit::cm / ShipUnit::ns);
     const ScifiFiber& fiber = ScifiDet->GetFiber();
     const SiPM& sipm = ScifiDet->GetSiPM();
     const TOFPET& tofpet = ScifiDet->GetTOFPET();
     const Double_t optScale = ScifiDet->GetConfParOr("Scifi/OpticalScale", 1.0f);
     const Double_t qdcGateNs = tofpet.QDCIntegrationWindowNs();
     std::vector<std::pair<Double_t, Double_t>> timedPhotons;
     timedPhotons.reserve(V.size());

     nSides   = 1;
     nSiPMs   = 1;
     for (unsigned int j=0; j<16; ++j){
        signals[j] = -1;
        times[j]    =-1;
     }

     fDetectorID  = SiPMChan;
     Double_t totalIncidentPhotons = 0.;
     Double_t earliestToA   = 1E20;
     Double_t earliestDispersion = 0.;
     for( int i = 0; i <V.size();i++) {

        Double_t visibleEnergyMeV = 0.;
        if (V[i]->HasVisibleEnergyLoss()) {
            visibleEnergyMeV = (V[i]->GetVisibleEnergyLoss() * W[i]) / ShipUnit::MeV;
        } else {
            const Double_t rawEdepMeV = V[i]->GetEnergyLoss() / ShipUnit::MeV;
            const Double_t px = V[i]->GetPx();
            const Double_t py = V[i]->GetPy();
            const Double_t pz = V[i]->GetPz();
            const Double_t pMag = std::sqrt(px * px + py * py + pz * pz);
            Double_t cosTheta = 1.0;
            if (pMag > 0.) {
                cosTheta = std::max(0.1, std::abs(pz) / pMag);
            }
            Double_t pathCm = 0.022;
            if (fiber.rCore > 0.) {
                pathCm = (2.0 * fiber.rCore) / cosTheta;
            }
            visibleEnergyMeV = ScifiFiber::QuenchEnergyDeposit(rawEdepMeV * W[i], rawEdepMeV / pathCm, V[i]->PdgCode());
        }

	// Find distances from MCPoint centre to ends of fibre
        TVector3 a, b;
        TVector3 impact(V[i]->GetX(),V[i]->GetY() ,V[i]->GetZ() );
        ScifiDet->GetSiPMPosition(V[i]->GetDetectorID(),a, b);

	Double_t distance;
	bool verticalHit = int(fDetectorID/100000)%10 == 1;
	if (verticalHit) {
	  distance = (b - impact).Mag();
	} else {
	  distance = (impact - a).Mag();
	}

        const Double_t distCm = distance / ShipUnit::cm;
        const ScifiTransportResult transport = fiber.Transport(distCm, visibleEnergyMeV);
        const Double_t arrival_time = V[i]->GetTime() / ShipUnit::ns + distCm / signalSpeed;
        timedPhotons.emplace_back(arrival_time, transport.nExit);
        if (arrival_time < earliestToA) {
            earliestToA = arrival_time;
            earliestDispersion = transport.directTimeSpread;
        }
     }
     for (const auto& tp : timedPhotons) {
         if (qdcGateNs <= 0. || tp.first <= earliestToA + qdcGateNs) {
             totalIncidentPhotons += tp.second;
         }
     }
     const SiPMResponse resp = sipm.Detect(totalIncidentPhotons * optScale, qdcGateNs);
     const Double_t photonSpreadNs = std::hypot(earliestDispersion, sipm.sptr);
     const TOFPETRawHit raw = tofpet.Digitize(earliestToA, resp.chargePC, 0, 0, 0, resp.nFiredCells, photonSpreadNs);

     if (raw.accepted && resp.nEffectivePE > nphe_min) {
         flag = true;
         signals[0] = raw.calibratedQDC;
         times[0] = raw.calibratedTimeNs;
     } else {
         flag = false;
     }

     LOG(DEBUG) << "signal created";
}

// -----   Destructor   ----------------------------------------------------
sndScifiHit::~sndScifiHit() { }
// -------------------------------------------------------------------------

// -----   Public method GetEnergy   -------------------------------------------
Float_t sndScifiHit::GetEnergy()
{
  // to be calculated from digis and calibration constants, missing!
  return signals[0];
}

Float_t sndScifiHit::ly_loss(Float_t distance){
//	It returns the light yield attenuation depending on the distance to SiPM
	return TMath::Exp(-(distance-ly_loss_params[0])/ly_loss_params[1]);
}

Float_t sndScifiHit::sipm_saturation(Float_t ly, Float_t nphe_max){
//	It returns the number of fired pixels per channel
        Float_t factor = 1 - TMath::Exp(-ly/nphe_max);
	return nphe_max*factor;
}

Float_t sndScifiHit::npix_to_qdc(Float_t npix){
//	It returns QDC per channel after Gaussian smearing of the parameters
        Float_t A = gRandom->Gaus(npix_to_qdc_params[0], npix_to_qdc_params[2]);
        Float_t B = gRandom->Gaus(npix_to_qdc_params[1], npix_to_qdc_params[3]);
        return A*npix + B;
}

// -----   Public method Print   -------------------------------------------
void sndScifiHit::Print()
{
  std::cout << "-I- sndScifiHit: Scifi hit " << " in station " << GetStation();
  if ( isVertical()) {     std::cout << " vertical plane ";}
  else {     std::cout << " horizontal plane ";}
  std::cout << "SiPM nr "<<GetSiPM()<< " SiPM channel "<<GetSiPMChan()<<std::endl;
}
// -------------------------------------------------------------------------

ClassImp(sndScifiHit)

