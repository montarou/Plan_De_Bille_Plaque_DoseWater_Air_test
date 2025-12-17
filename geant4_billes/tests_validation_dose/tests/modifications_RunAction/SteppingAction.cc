#include "SteppingAction.hh"
#include "EventAction.hh"

#include "G4Step.hh"
#include "G4Track.hh"
#include "G4StepPoint.hh"
#include "G4VPhysicalVolume.hh"
#include "G4SystemOfUnits.hh"
#include "G4RunManager.hh"
#include <cmath>

// ═══════════════════════════════════════════════════════════════════════════
// VERSION SILENCIEUSE - PAS D'AFFICHAGE
// ═══════════════════════════════════════════════════════════════════════════

SteppingAction::SteppingAction(EventAction* eventAction)
: G4UserSteppingAction(),
  fEventAction(eventAction),
  fVerbose(false),          // ← DÉSACTIVÉ
  fVerboseMaxEvents(0)      // ← ZÉRO
{}

SteppingAction::~SteppingAction()
{}

void SteppingAction::UserSteppingAction(const G4Step* step)
{
    G4StepPoint* preStepPoint = step->GetPreStepPoint();
    G4StepPoint* postStepPoint = step->GetPostStepPoint();

    if (!preStepPoint->GetPhysicalVolume() || !postStepPoint->GetPhysicalVolume()) {
        return;
    }

    G4String preVolumeName = preStepPoint->GetPhysicalVolume()->GetName();
    G4String postVolumeName = postStepPoint->GetPhysicalVolume()->GetName();

    G4Track* track = step->GetTrack();
    G4int trackID = track->GetTrackID();
    G4int parentID = track->GetParentID();
    G4String particleName = track->GetDefinition()->GetParticleName();
    G4double kineticEnergy = preStepPoint->GetKineticEnergy();

    // Dépôt d'énergie dans le détecteur (Méthode 1)
    G4LogicalVolume* volume = preStepPoint->GetTouchableHandle()
                                        ->GetVolume()
                                        ->GetLogicalVolume();
    G4String logicalVolumeName = volume->GetName();

    if (logicalVolumeName == "DoseDetectorLog") {
        G4double edep = step->GetTotalEnergyDeposit();
        if (edep > 0.) {
            fEventAction->AddKermaEnergy(edep);
        }
    }

    // Détection des gammas entrant dans le détecteur
    G4String preLogVolName = "OutOfWorld";
    G4String postLogVolName = "OutOfWorld";

    if (preStepPoint->GetPhysicalVolume()) {
        preLogVolName = preStepPoint->GetPhysicalVolume()->GetLogicalVolume()->GetName();
    }
    if (postStepPoint->GetPhysicalVolume()) {
        postLogVolName = postStepPoint->GetPhysicalVolume()->GetLogicalVolume()->GetName();
    }

    if (postLogVolName == "DoseDetectorLog" && preLogVolName != "DoseDetectorLog") {
        if (particleName == "gamma") {
            G4double gammaEnergy = postStepPoint->GetKineticEnergy();
            G4ThreeVector position = postStepPoint->GetPosition();
            G4ThreeVector direction = track->GetMomentumDirection();

            // Calcul de la longueur de corde
            G4ThreeVector center(0., 0., 20.*cm);
            G4double radius = 2.0*cm;

            G4ThreeVector oc = position - center;
            G4double oc_dot_d = oc.dot(direction);
            G4double oc_mag2 = oc.mag2();

            G4double halfDiscriminant = oc_dot_d * oc_dot_d - (oc_mag2 - radius * radius);

            G4double chordLength = 0.;
            if (halfDiscriminant >= 0.) {
                chordLength = 2.0 * std::sqrt(halfDiscriminant);
            }

            // Méthode 2 : Fluence
            if (chordLength > 0.) {
                fEventAction->AddKermaFluence(gammaEnergy, chordLength);
            }

            // Méthode 1bis : Forçage
            if (chordLength > 0.) {
                fEventAction->AddKermaEnergyForced(gammaEnergy, chordLength);
            }
        }
    }

    // Détection upstream
    if (postVolumeName == "UpstreamDetector" && preVolumeName != "UpstreamDetector") {
        G4ThreeVector momentum = track->GetMomentumDirection();
        if (momentum.z() > 0 && parentID == 0 && particleName == "gamma") {
            fEventAction->RecordPrimaryUpstream(trackID, kineticEnergy);
        }
    }

    // Détection downstream
    if (postVolumeName == "DownstreamDetector" && preVolumeName != "DownstreamDetector") {
        G4ThreeVector momentum = track->GetMomentumDirection();
        if (momentum.z() > 0) {
            if (parentID == 0 && particleName == "gamma") {
                fEventAction->RecordPrimaryDownstream(trackID, kineticEnergy);
            } else {
                G4String processName = "Unknown";
                const G4VProcess* creatorProcess = track->GetCreatorProcess();
                if (creatorProcess) {
                    processName = creatorProcess->GetProcessName();
                }
                G4int pdgCode = track->GetDefinition()->GetPDGEncoding();
                fEventAction->RecordSecondaryDownstream(trackID, parentID, pdgCode,
                                                        kineticEnergy, processName);
            }
        }
    }
    
    // PAS D'AFFICHAGE - mode silencieux
}
