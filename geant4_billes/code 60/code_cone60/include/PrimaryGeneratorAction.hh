#ifndef PrimaryGeneratorAction_h
#define PrimaryGeneratorAction_h 1

#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4ParticleGun.hh"
#include "G4ThreeVector.hh"
#include "globals.hh"
#include <vector>

class G4ParticleGun;
class G4Event;

/// @brief Génération des particules primaires selon le spectre Eu-152
///
/// Cette classe génère des gammas selon le spectre de l'Europium-152.
/// Plusieurs gammas peuvent être émis par événement (désintégration).
/// 
/// *** VERSION CORRIGÉE : Émission dans un cône de 60° ***
/// La normalisation temporelle est corrigée dans RunAction.cc

class PrimaryGeneratorAction : public G4VUserPrimaryGeneratorAction
{
public:
    PrimaryGeneratorAction();    
    virtual ~PrimaryGeneratorAction();
    
    virtual void GeneratePrimaries(G4Event*);
    
    const G4ParticleGun* GetParticleGun() const { return fParticleGun; }

    G4int GetLastEventGammaCount() const { return fLastEventGammaCount; }

    const std::vector<G4double>& GetGammaEnergies() const { return fGammaEnergies; }
    const std::vector<G4double>& GetGammaProbabilities() const { return fGammaProbabilities; }
    
    // Accès à l'angle du cône (pour RunAction)
    G4double GetConeAngle() const { return fConeAngle; }
    
private:
    G4ParticleGun* fParticleGun;

    std::vector<G4double> fGammaEnergies;
    std::vector<G4double> fGammaIntensities;
    std::vector<G4double> fGammaProbabilities;

    G4int fLastEventGammaCount;

    G4double fConeAngle;            // Angle du cône d'émission (60°)
    G4ThreeVector fSourcePosition;

    void GenerateDirectionInCone(G4double coneAngle,
                                 G4double& theta,
                                 G4double& phi,
                                 G4ThreeVector& direction);
};

#endif
