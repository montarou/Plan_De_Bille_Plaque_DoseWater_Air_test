#include "PrimaryGeneratorAction.hh"

#include "G4LogicalVolumeStore.hh"
#include "G4LogicalVolume.hh"
#include "G4Box.hh"
#include "G4RunManager.hh"
#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"
#include "G4ParticleDefinition.hh"
#include "G4SystemOfUnits.hh"
#include "Randomize.hh"
#include <cmath>

// ═══════════════════════════════════════════════════════════════════════════
// TEST 1 : SOURCE MONO-ÉNERGÉTIQUE 662 keV (type Cs-137) - ÉMISSION 4π
// ═══════════════════════════════════════════════════════════════════════════
// Objectif : Valider le calcul de kerma avec une source simple
// Résultat attendu : ~100 nGy/h pour A=44kBq, d=18cm
// ═══════════════════════════════════════════════════════════════════════════

PrimaryGeneratorAction::PrimaryGeneratorAction()
: G4VUserPrimaryGeneratorAction(),
  fParticleGun(nullptr),
  fLastEventGammaCount(0),
  fConeAngle(180.0 * deg),   // 180° = émission 4π (isotrope)
  fSourcePosition(0.*mm, 0.*mm, 2.*cm)
{
    G4int n_particle = 1;
    fParticleGun = new G4ParticleGun(n_particle);
    
    // Définition du type de particule (GAMMA)
    G4ParticleTable* particleTable = G4ParticleTable::GetParticleTable();
    G4ParticleDefinition* particle = particleTable->FindParticle("gamma");
    fParticleGun->SetParticleDefinition(particle);

    // ═══════════════════════════════════════════════════════════════
    // SOURCE MONO-ÉNERGÉTIQUE À 662 keV
    // ═══════════════════════════════════════════════════════════════
    fGammaEnergies = { 662.0 };      // keV (raie principale du Cs-137)
    fGammaIntensities = { 100.0 };   // 100% = 1 gamma par désintégration
    fGammaProbabilities = { 1.0 };   // Probabilité = 1

    G4cout << "\n╔═══════════════════════════════════════════════════════════════════╗\n";
    G4cout << "║     TEST 1 : SOURCE MONO-ÉNERGÉTIQUE 662 keV (type Cs-137)        ║\n";
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  Énergie unique     : 662 keV                                     ║\n";
    G4cout << "║  Gammas/désintégration : 1.0                                      ║\n";
    G4cout << "║  Émission           : ISOTROPE (4π)                               ║\n";
    G4cout << "║  Position source    : z = 2 cm                                    ║\n";
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  OBJECTIF : Valider le calcul de kerma                            ║\n";
    G4cout << "║  RÉSULTAT ATTENDU : ~100 nGy/h (A=44kBq, d=18cm)                  ║\n";
    G4cout << "╚═══════════════════════════════════════════════════════════════════╝\n" << G4endl;

    fParticleGun->SetParticlePosition(fSourcePosition);
}

PrimaryGeneratorAction::~PrimaryGeneratorAction()
{
    delete fParticleGun;
}

void PrimaryGeneratorAction::GenerateDirectionInCone(G4double coneAngle,
                                                     G4double& theta,
                                                     G4double& phi,
                                                     G4ThreeVector& direction)
{
    // Pour 4π (coneAngle = 180°), génération isotrope
    G4double cosTheta = 2.0 * G4UniformRand() - 1.0;  // Uniforme sur [-1, 1]
    theta = std::acos(cosTheta);
    phi = G4UniformRand() * 2.0 * M_PI;

    G4double sinTheta = std::sin(theta);
    G4double u_x = sinTheta * std::cos(phi);
    G4double u_y = sinTheta * std::sin(phi);
    G4double u_z = cosTheta;

    direction = G4ThreeVector(u_x, u_y, u_z);
}

void PrimaryGeneratorAction::GeneratePrimaries(G4Event* anEvent)
{
    fLastEventGammaCount = 0;

    // Énergie fixe à 662 keV
    G4double energy = 662.0 * keV;
    fParticleGun->SetParticleEnergy(energy);

    // Direction isotrope (4π)
    G4double theta, phi;
    G4ThreeVector direction;
    GenerateDirectionInCone(fConeAngle, theta, phi, direction);
    fParticleGun->SetParticleMomentumDirection(direction);

    // Génération du vertex primaire
    fParticleGun->GeneratePrimaryVertex(anEvent);
    fLastEventGammaCount = 1;

    // Affichage de diagnostic MINIMAL
    G4int eventID = anEvent->GetEventID();
    if (eventID < 5 || eventID % 500000 == 0) {
        G4cout << "Event " << eventID << " : 1 gamma @ 662 keV" << G4endl;
    }
}

