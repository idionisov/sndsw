#ifndef Scifi_H
#define Scifi_H


#include "FairModule.h"                 // for FairModule
#include "FairDetector.h"
#include "SNDLHCEventHeader.h"
#include "Rtypes.h"                     // for ShipMuonShield::Class, Bool_t, etc

#include <string>                       // for string

#include "TVector3.h"
#include "TLorentzVector.h"
#include "ScifiFiber.h"
#include "SiPM.h"
#include "TOFPET.h"

class ScifiPoint;
class FairVolume;
class TClonesArray;

class Scifi : public FairDetector
{
public:
    Scifi(const char* name, Bool_t Active, const char* Title = "Scifi");
    Scifi();
    virtual ~Scifi();
 
    
    /**      Create the detector geometry        */
    void ConstructGeometry();

    /** Get position of single fibre in global coordinate system**/
    void GetPosition(Int_t id, TVector3& vLeft, TVector3& vRight); // or top and bottom
    /** Transform global position to local position in plane **/
    TVector3 GetLocalPos(Int_t id, TVector3* glob);
    /** mean position of fibre2 associated with SiPM channel **/
    void GetSiPMPosition(Int_t SiPMChan, TVector3& A, TVector3& B) ;
    Double_t GetCorrectedTime(Int_t fDetectorID, Double_t rawTime, Double_t L);
    Double_t ycross(Double_t a,Double_t R,Double_t x);
    Double_t integralSqrt(Double_t ynorm);
    Double_t fraction(Double_t R,Double_t x,Double_t y);
    Double_t area(Double_t a,Double_t R,Double_t xL,Double_t xR);
    void SiPMmapping();
    std::map<Int_t,std::map<Int_t,std::array<float, 2>>> GetSiPMmap(){return fibresSiPM;}
    std::map<Int_t,std::map<Int_t,std::array<float, 2>>> GetFibresMap(){return siPMFibres;}
    std::map<Int_t,float> GetSiPMPos(){return SiPMPos;}
    virtual void SiPMOverlap();
    void SetConfPar(TString name, Float_t value){conf_floats[name]=value;}
    void SetConfPar(TString name, Int_t value){conf_ints[name]=value;}
    void SetConfPar(TString name, TString value){conf_strings[name]=value;}
    void SetConfPar(TString name, std::vector<float> values){conf_vectors[name]=values;}
    Float_t  GetConfParF(TString name){return conf_floats[name];} 
    Float_t  GetConfParOr(const TString& name, Float_t fallback) const {
        auto it = conf_floats.find(name);
        if (it != conf_floats.end()) {
            return it->second;
        }
        return fallback;
    }
    const ScifiFiber& GetFiber() const {
        if (!fFiberInit) {
            fFiber = ScifiFiber::FromConfig(*this);
            fFiberInit = kTRUE;
        }
        return fFiber;
    }
    const SiPM& GetSiPM() const {
        if (!fSiPMInit) {
            fSiPM = SiPM::MakeS13552(GetConfParOr("Scifi/SiPMVOver", 3.5f));
            fSiPM.nCells = static_cast<Int_t>(GetConfParOr("Scifi/SiPMNCells", 104.0f));
            fSiPMInit = kTRUE;
        }
        return fSiPM;
    }
    const TOFPET& GetTOFPET() const {
        if (!fTOFPETInit) {
            fTOFPET = TOFPET::FromScifiConfig(*this);
            fTOFPETInit = kTRUE;
        }
        return fTOFPET;
    }
    Int_t       GetConfParI(TString name){return conf_ints[name];}
    TString  GetConfParS(TString name){return conf_strings[name];}
    std::vector<Float_t> GetConfParVector(TString name){return conf_vectors[name];}
    void InitEvent(SNDLHCEventHeader *e);

    /**      Initialization of the detector is done here    */
    virtual void Initialize();
    
    /**       this method is called for each step during simulation
     *       (see FairMCApplication::Stepping())
     */
    virtual Bool_t ProcessHits( FairVolume* v=0);
    
    /**       Registers the produced collections in FAIRRootManager.     */
    virtual void   Register();
    
    /** Gets the produced collections */
    virtual TClonesArray* GetCollection(Int_t iColl) const ;
    
    /**      has to be called after each event to reset the containers      */
    virtual void   Reset();
    
    /**      This method is an example of how to add your own point
     *       of type muonPoint to the clones array
     */
    ScifiPoint* AddHit(Int_t trackID, Int_t detID,
                       TVector3 pos, TVector3 mom,
                       Double_t time, Double_t length,
                       Double_t eLoss, Int_t pdgCode);
    
    /** The following methods can be implemented if you need to make
     *  any optional action in your detector during the transport.
     */
    
    virtual void   CopyClones( TClonesArray* cl1,  TClonesArray* cl2 ,
                              Int_t offset) {;}
    virtual void   SetSpecialPhysicsCuts() {;}
    virtual void   EndOfEvent();
    virtual void   FinishPrimary() {;}
    virtual void   FinishRun() {;}
    virtual void   BeginPrimary() {;}
    virtual void   PostTrack() {;}
    virtual void   PreTrack() {;}
    virtual void   BeginEvent() {;}
    void           ConstructOpGeometry() override;
    
    
    Scifi(const Scifi&);
    Scifi& operator=(const Scifi&);
    
    ClassDef(Scifi,3)
    
private:
    
    /** Track information to be stored until the track leaves the
     active volume.
     */
    Int_t          fTrackID;           //!  track index
    Int_t          fVolumeID;          //!  volume id
    TLorentzVector fPos;               //!  position at entrance
    TLorentzVector fMom;               //!  momentum at entrance
    Double32_t     fTime;              //!  time
    Double32_t     fLength;            //!  length
    Double32_t     fELoss;             //!  energy loss
    Double32_t     fVisibleELoss = 0.; //!  visible energy after quenching
    Bool_t         fQuenchingEnabled = kFALSE; //!  quenching constants found in the configuration
    Double_t       fBirksConstant = 0.;//!  Birks constant k_B of Polystyrene (ShipUnit)
    Double_t       fMipLightYield = 1.;//!  SCSF-78 quenching factor at MIP
    Double_t       GetStepVisibleEnergyLoss();
    static Double_t GetSCSF78QuenchingFactor(Double_t dEdxMeVcm);
    Bool_t         FindConfPar(const TString& name, Float_t& value) const;
    std::map<Int_t,std::map<Int_t,std::array<float, 2>>> fibresSiPM;  //! mapping of fibres to SiPM channels
    std::map<Int_t,std::map<Int_t,std::array<float, 2>>> siPMFibres;  //! inverse mapping
    std::map<Int_t,float> SiPMPos;  //! local SiPM channel position
    /** container for data points */
    TClonesArray*  fScifiPointCollection;
    /** configuration parameters **/
    std::map<TString,Float_t> conf_floats;
    std::map<TString,Int_t> conf_ints;
    std::map<TString,TString> conf_strings;
    std::map<TString,std::vector<Float_t>> conf_vectors;
    SNDLHCEventHeader *eventHeader;

    // Vector to store runs covered in the geometry file.
    std::vector<int> covered_runs_time_alignment;
    std::vector<int> covered_runs_position_alignment;
    int last_run_time, last_run_pos;
    TString last_time_alignment_tag;
    TString last_position_alignment_tag;
    bool alignment_init;
    mutable ScifiFiber fFiber;         //! cached optical fiber model
    mutable Bool_t fFiberInit = kFALSE;//!
    mutable SiPM fSiPM;                // cached S13552 SiPM model
    mutable Bool_t fSiPMInit = kFALSE; //
    mutable TOFPET fTOFPET;            // cached TOFPET model
    mutable Bool_t fTOFPETInit = kFALSE; //
protected:
    
    Int_t InitMedium(const char* name);
    
};

#endif
