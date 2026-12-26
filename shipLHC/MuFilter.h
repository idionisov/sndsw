//  
//  MuFilter.h 
//  
//  by A. Buonaura

#ifndef MuFilter_H
#define MuFilter_H

#include "FairModule.h"                 // for FairModule
#include "FairDetector.h"
#include "SNDLHCEventHeader.h"

#include "Rtypes.h"                     // for ShipMuonShield::Class, Bool_t, etc

#include <string>                       // for string
#include <unordered_map>

#include "MuFilterBar.h"
#include "TOFPET.h"
#include "TOFPETRawWriter.h"
#include "TVector3.h"
#include "TString.h"
#include "TLorentzVector.h"

class MuFilterPoint;
class FairVolume;
class TClonesArray;

class MuFilter : public FairDetector
{
	public:
		MuFilter(const char* name, Bool_t Active, const char* Title="MuonFilter");
		MuFilter();
		virtual ~MuFilter();

		/**      Create the detector geometry        */
		void ConstructGeometry();

    /** Getposition **/
                 void GetPosition(Int_t id, TVector3& vLeft, TVector3& vRight); // or top and bottom
                 void GetLocalPosition(Int_t id, TVector3& vLeft, TVector3& vRight);
                 Float_t GetCorrectedTime(Int_t id, Int_t c, Double_t t, Double_t L);
                 Int_t GetnSiPMs(Int_t detID);
                 Int_t GetnSides(Int_t detID);

                void InitEvent(SNDLHCEventHeader *e);
		void SetConfPar(TString name, Float_t value){conf_floats[name]=value;}
		void SetConfPar(TString name, Int_t value){conf_ints[name]=value;}
		void SetConfPar(TString name, TString value){conf_strings[name]=value;}
		Float_t  GetConfParF(TString name){return conf_floats[name];} 
		Int_t       GetConfParI(TString name){return conf_ints[name];}
		TString  GetConfParS(TString name){return conf_strings[name];}
		Float_t  GetConfParOr(const TString& name, Float_t fallback) const;
		Int_t    GetConfParIOr(const TString& name, Int_t fallback) const;
		TString  GetConfParSOr(const TString& name, const TString& fallback = "") const;
		const MuFilterBar& GetBar(Int_t detID) const;
		const TOFPET& GetTOFPET(Int_t subsystem) const {
			auto it = fTOFPETs.find(subsystem);
			if (it == fTOFPETs.end()) {
				it = fTOFPETs.emplace(subsystem, TOFPET::FromMuFilterConfig(*this, subsystem)).first;
				it->second.ConvolvedPeakPerNs();
			}
			return it->second;
		}

		/**      Initialization of the detector is done here    */
		virtual void Initialize();

		/**  Method called for each step during simulation (see FairMCApplication::Stepping()) */
		virtual Bool_t ProcessHits( FairVolume* v=0);

		/**       Registers the produced collections in FAIRRootManager.     */
		virtual void   Register();

		/** Gets the produced collections */
		virtual TClonesArray* GetCollection(Int_t iColl) const ;

		/**      has to be called after each event to reset the containers      */
		virtual void   Reset();

		/**      How to add your own point of type EmulsionDetPoint to the clones array */

		MuFilterPoint* AddHit(Int_t trackID, Int_t detID, TVector3 pos, TVector3 mom,
				Double_t time, Double_t length, Double_t eLoss, Int_t pdgCode);


		virtual void   CopyClones( TClonesArray* cl1,  TClonesArray* cl2 , Int_t offset) {;}
		virtual void   SetSpecialPhysicsCuts() {;}
		virtual void   EndOfEvent();
		virtual void   FinishPrimary() {;}
		virtual void   FinishRun() {;}
		virtual void   BeginPrimary() {;}
		virtual void   PostTrack() {;}
		virtual void   PreTrack() {;}
		virtual void   BeginEvent() {;}

		MuFilter(const MuFilter&);
		MuFilter& operator=(const MuFilter&);

		ClassDef(MuFilter,4)

	private:

		/** Track information to be stored until the track leaves the active volume. */
		Int_t          fTrackID;           //!  track index
		Int_t          fVolumeID;          //!  volume id
		TLorentzVector fPos;               //!  position at entrance
		TLorentzVector fMom;               //!  momentum at entrance
		Double32_t     fTime;              //!  time
		Double32_t     fLength;            //!  length
		Double32_t     fELoss;             //!  energy loss
		Double32_t     fVisibleELoss = 0.;      //!  visible energy after quenching
		Bool_t         fQuenchingEnabled = kFALSE; //!  quenching constants found in the configuration
		Double_t       fBirksConstant = 0.;     //!  Birks constant k_B of the scintillator (ShipUnit)
		Double_t       fOnsagerEtaEH = 0.;      //!  Onsager: fraction of e-h pairs that can recombine
		Double_t       fOnsagerDEdxScale = 0.;  //!  Onsager: dE/dx scale (ShipUnit)
		Double_t       fMipLightYield = 1.;     //!  Birks x Onsager at a MIP: normalisation of the visible energy

		/** Scintillation quenching (Lega et al., NIM A 1079 (2025) 170612, EJ-200): Birks with Geant4's
		    G4EmSaturation, with k_B set on the scintillator material here, times Onsager at the step's dE/dx **/
		void ConstructOpGeometry() override;
		/** visible energy of the current step, normalised to a MIP: G4EmSaturation (Birks, NIEL as recoil nuclei)
		    times Onsager for the ionising part (Edep - NIEL) of charged particles **/
		Double_t GetStepVisibleEnergyLoss();
		/** Onsager factor 1 - eta_eh exp(-(dE/dx) / (dE/dx)_0) **/
		Double_t GetOnsagerFactor(Double_t dEdx) const;
		/** value of a configuration parameter if it is set (GetConfParF would add it with value 0) **/
		Bool_t FindConfPar(const TString& name, Float_t& value) const;

		/** container for data points */
		TClonesArray*  fMuFilterPointCollection;

		/** configuration parameters **/
		std::map<TString,Float_t> conf_floats;
		std::map<TString,Int_t> conf_ints;
		std::map<TString,TString> conf_strings;
		SNDLHCEventHeader *eventHeader;

                // Vector to store runs covered in the geometry file.
                std::vector<int> covered_runs_time_alignment;
                TString last_time_alignment_tag;
                int last_run_time, last_run_pos;
                bool alignment_init;
		mutable std::unordered_map<Int_t, MuFilterBar> fBars; //! cached MuFilterBar per detID
		mutable std::unordered_map<Int_t, TOFPET> fTOFPETs;   //! cached TOFPET per subsystem
	protected:

			Int_t InitMedium(const char* name);
};

#endif
