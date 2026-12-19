#ifndef MUFILTERPOINT_H
#define MUFILTERPOINT_H 1


#include "FairMCPoint.h"

#include "TObject.h"
#include "TVector3.h"

class MuFilterPoint : public FairMCPoint
{

  public:

    /** Default constructor **/
    MuFilterPoint();


    /** Constructor with arguments
     *@param trackID  Index of MCTrack
     *@param detID    Detector ID
     *@param pos      Ccoordinates at entrance to active volume [cm]
     *@param mom      Momentum of track at entrance [GeV]
     *@param tof      Time since event start [ns]
     *@param length   Track length since creation [cm]
     *@param eLoss    Energy deposit [GeV]
     **/

    
    MuFilterPoint(Int_t trackID, Int_t detID, TVector3 pos, TVector3 mom,
		Double_t tof, Double_t length, Double_t eLoss, Int_t pdgCode);

    /** Destructor **/
    virtual ~MuFilterPoint();

    /** Output to screen **/
    virtual void Print(const Option_t* opt) const;
    

    Int_t PdgCode() const {return fPdgCode;}

    /** Visible (scintillation) energy of the deposit after quenching, in MIP-equivalent energy (ShipUnit):
     *  summed per simulation step by MuFilter::ProcessHits (G4EmSaturation Birks x Onsager). GetEnergyLoss() stays the
     *  total deposited energy. Negative: not simulated (quenching not configured, or files before ClassDef 2). **/
    Double_t GetVisibleEnergyLoss() const {return fVisibleELoss;}
    void SetVisibleEnergyLoss(Double_t visibleELoss) {fVisibleELoss = visibleELoss;}
    Bool_t HasVisibleEnergyLoss() const {return fVisibleELoss >= 0.;}
    
    /** Copy constructor **/
    MuFilterPoint(const MuFilterPoint& point);
    
    MuFilterPoint operator=(const MuFilterPoint& point);

  private:


    Int_t fPdgCode;
    Double32_t fVisibleELoss = -1.;  ///< visible energy after quenching (ShipUnit); < 0: not simulated

    ClassDef(MuFilterPoint,2)

};

#endif
