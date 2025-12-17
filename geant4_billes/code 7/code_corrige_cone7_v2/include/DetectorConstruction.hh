#ifndef DetectorConstruction_h
#define DetectorConstruction_h 1

#include "G4VUserDetectorConstruction.hh"
#include "globals.hh"

class G4VPhysicalVolume;
class G4LogicalVolume;

class DetectorConstruction : public G4VUserDetectorConstruction
{
public:
    DetectorConstruction();
    virtual ~DetectorConstruction();
    
    virtual G4VPhysicalVolume* Construct();

private:
    G4LogicalVolume* fDetecteurRP_log;
    
    // Paramètres de la plaque (accessibles si besoin)
    G4double fPlaqueX;      // Largeur en X
    G4double fPlaqueY;      // Largeur en Y  
    G4double fPlaqueZ;      // Épaisseur en Z
    G4double fPlaquePosZ;   // Position du centre en Z
};

#endif
