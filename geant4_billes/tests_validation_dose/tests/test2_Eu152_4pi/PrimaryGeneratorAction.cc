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
// TEST 2 : SPECTRE Eu-152 COMPLET - ÉMISSION ISOTROPE (4π)
// ═══════════════════════════════════════════════════════════════════════════
// Objectif : Valider le calcul avec le spectre complet et normalisation 4π
// Résultat attendu : ~150 nGy/h pour A=44kBq, d=18cm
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
    
    G4ParticleTable* particleTable = G4ParticleTable::GetParticleTable();
    G4ParticleDefinition* particle = particleTable->FindParticle("gamma");
    fParticleGun->SetParticleDefinition(particle);

    // ═══════════════════════════════════════════════════════════════
    // SPECTRE GAMMA DE L'EUROPIUM-152 (identique à l'original)
    // ═══════════════════════════════════════════════════════════════
    fGammaEnergies = {
        40.12, 39.52, 121.78, 244.70, 344.28, 411.12,
        443.96, 778.90, 867.38, 964.08, 1112.07, 1408.01
    };

    fGammaIntensities = {
        37.7, 20.8, 28.5, 7.6, 26.5, 2.2,
        2.8, 12.9, 4.2, 14.6, 13.6, 21.0
    };

    fGammaProbabilities.clear();
    G4double totalIntensity = 0.0;
    for (size_t i = 0; i < fGammaIntensities.size(); ++i) {
        G4double prob = fGammaIntensities[i] / 100.0;
        fGammaProbabilities.push_back(prob);
        totalIntensity += fGammaIntensities[i];
    }

    G4cout << "\n╔═══════════════════════════════════════════════════════════════════╗\n";
    G4cout << "║     TEST 2 : SPECTRE Eu-152 - ÉMISSION ISOTROPE (4π)              ║\n";
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  Spectre              : Eu-152 complet (12 raies)                 ║\n";
    G4cout << "║  Intensité totale     : " << totalIntensity << " %                ║\n";
    G4cout << "║  Gammas/désintégration: " << totalIntensity/100.0 << "            ║\n";
    G4cout << "║  Émission             : ISOTROPE (4π)                             ║\n";
    G4cout << "║  Position source      : z = 2 cm                                  ║\n";
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  OBJECTIF : Valider normalisation 4π avec spectre Eu-152          ║\n";
    G4cout << "║  RÉSULTAT ATTENDU : ~150 nGy/h (A=44kBq, d=18cm)                  ║\n";
    G4cout << "╚═══════════════════════════════════════════════════════════════════╝\n" << G4endl;

    fParticleGun->SetParticlePosition(fSourcePosition);
}

PrimaryGeneratorAction::~PrimaryGeneratorAction()
{
    delete fParticleGun;
}

void PrimaryGeneratorAction::GenerateDirectionInCone(G4double /*coneAngle*/,
                                                     G4double& theta,
                                                     G4double& phi,
                                                     G4ThreeVector& direction)
{
    // ═══════════════════════════════════════════════════════════════
    // GÉNÉRATION ISOTROPE (4π)
    // ═══════════════════════════════════════════════════════════════
    // Distribution uniforme sur la sphère complète
    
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
    // ═══════════════════════════════════════════════════════════════
    // SIMULATION RÉALISTE D'UNE DÉSINTÉGRATION Eu-152
    // Identique à l'original, mais avec émission isotrope
    // ═══════════════════════════════════════════════════════════════

    fLastEventGammaCount = 0;

    for (size_t i = 0; i < fGammaEnergies.size(); ++i) {
        G4double random = G4UniformRand();

        if (random < fGammaProbabilities[i]) {
            G4double energy = fGammaEnergies[i] * keV;
            fParticleGun->SetParticleEnergy(energy);

            // Direction isotrope (4π)
            G4double theta, phi;
            G4ThreeVector direction;
            GenerateDirectionInCone(fConeAngle, theta, phi, direction);
            fParticleGun->SetParticleMomentumDirection(direction);

            fParticleGun->GeneratePrimaryVertex(anEvent);
            fLastEventGammaCount++;
        }
    }

    G4int eventID = anEvent->GetEventID();
    if (eventID < 5 || eventID % 500000 == 0) {
        G4cout << "Event " << eventID << " : " << fLastEventGammaCount << " gamma(s)" << G4endl;
    }
}
