#include "EventAction.hh"
#include "RunAction.hh"

#include "G4Event.hh"
#include "G4PrimaryVertex.hh"
#include "G4PrimaryParticle.hh"
#include "G4SystemOfUnits.hh"
#include <cmath>

// ═══════════════════════════════════════════════════════════════════════════
// VERSION SILENCIEUSE ET SIMPLIFIÉE
// - Pas d'affichage
// - Pas de Ntuples (seulement histogrammes dans RunAction)
// - Compatible avec les RunAction.cc des tests
// ═══════════════════════════════════════════════════════════════════════════

EventAction::EventAction(RunAction* runAction)
: G4UserEventAction(),
  fRunAction(runAction),
  fKermaEnergyDeposit(0.),
  fKermaFluence(0.),
  fKermaForcedDeposit(0.),
  fTransmissionTolerance(1.0 * keV),
  fVerboseLevel(0)
{}

EventAction::~EventAction()
{}

void EventAction::BeginOfEventAction(const G4Event* event)
{
    // Reset des structures
    fPrimaryGammas.clear();
    fSecondariesDownstream.clear();
    fTrackIDtoIndex.clear();
    fKermaEnergyDeposit = 0.;
    fKermaFluence = 0.;
    fKermaForcedDeposit = 0.;

    // Récupération des informations des gammas primaires depuis G4Event
    G4int nVertices = event->GetNumberOfPrimaryVertex();
    G4int expectedTrackID = 1;

    for (G4int iVertex = 0; iVertex < nVertices; ++iVertex) {
        G4PrimaryVertex* vertex = event->GetPrimaryVertex(iVertex);
        if (!vertex) continue;

        G4PrimaryParticle* primary = vertex->GetPrimary();

        while (primary) {
            G4double energy = primary->GetKineticEnergy();
            G4ThreeVector momentum = primary->GetMomentumDirection();

            G4double theta = std::acos(momentum.z());
            G4double phi = std::atan2(momentum.y(), momentum.x());

            PrimaryGammaInfo info;
            info.trackID = expectedTrackID;
            info.energyInitial = energy;
            info.energyUpstream = 0.;
            info.energyDownstream = 0.;
            info.theta = theta;
            info.phi = phi;
            info.detectedUpstream = false;
            info.detectedDownstream = false;
            info.transmitted = false;

            fTrackIDtoIndex[expectedTrackID] = fPrimaryGammas.size();
            fPrimaryGammas.push_back(info);

            expectedTrackID++;
            primary = primary->GetNext();
        }
    }
}

void EventAction::EndOfEventAction(const G4Event* /*event*/)
{
    // Calculer les statistiques
    G4int nPrimaries = fPrimaryGammas.size();
    G4int nTransmitted = GetNumberTransmitted();
    G4int nAbsorbed = GetNumberAbsorbed();

    std::vector<G4double> primaryEnergies;
    for (const auto& info : fPrimaryGammas) {
        primaryEnergies.push_back(info.energyInitial);
    }

    // Envoyer les statistiques à RunAction
    if (fRunAction) {
        fRunAction->RecordEventStatistics(nPrimaries, primaryEnergies,
                                          nTransmitted, nAbsorbed,
                                          fKermaEnergyDeposit);
        
        // Envoyer les données kerma
        if (fKermaEnergyDeposit > 0.) {
            fRunAction->AddKermaEnergy(fKermaEnergyDeposit);
        }
        if (fKermaFluence > 0.) {
            fRunAction->AddKermaFluence(fKermaFluence);
        }
        if (fKermaForcedDeposit > 0.) {
            fRunAction->AddKermaEnergyForced(fKermaForcedDeposit);
        }
    }
    
    // PAS de Ntuples - évite les erreurs "Ntuple does not exist"
    // PAS d'affichage - évite les fichiers de sortie énormes
}

// ═══════════════════════════════════════════════════════════════════════════
// MÉTHODES POUR ENREGISTRER LES PASSAGES
// ═══════════════════════════════════════════════════════════════════════════

void EventAction::RecordPrimaryUpstream(G4int trackID, G4double energy)
{
    auto it = fTrackIDtoIndex.find(trackID);
    if (it != fTrackIDtoIndex.end()) {
        size_t index = it->second;
        fPrimaryGammas[index].detectedUpstream = true;
        fPrimaryGammas[index].energyUpstream = energy;
    }
}

void EventAction::RecordPrimaryDownstream(G4int trackID, G4double energy)
{
    auto it = fTrackIDtoIndex.find(trackID);
    if (it != fTrackIDtoIndex.end()) {
        size_t index = it->second;
        fPrimaryGammas[index].detectedDownstream = true;
        fPrimaryGammas[index].energyDownstream = energy;

        G4double deltaE = std::abs(fPrimaryGammas[index].energyUpstream - energy);
        if (deltaE < fTransmissionTolerance) {
            fPrimaryGammas[index].transmitted = true;
        }
    }
}

void EventAction::RecordSecondaryDownstream(G4int trackID, G4int parentID,
                                            G4int pdgCode, G4double energy,
                                            const G4String& process)
{
    SecondaryParticleInfo info;
    info.trackID = trackID;
    info.parentID = parentID;
    info.pdgCode = pdgCode;
    info.energy = energy;
    info.creatorProcess = process;
    fSecondariesDownstream.push_back(info);
}

// ═══════════════════════════════════════════════════════════════════════════
// MÉTHODES POUR LE KERMA
// ═══════════════════════════════════════════════════════════════════════════

void EventAction::AddKermaEnergy(G4double edep)
{
    fKermaEnergyDeposit += edep;
}

void EventAction::AddKermaFluence(G4double energy, G4double chordLength)
{
    // Table μ_en/ρ pour l'eau (cm²/g) - NIST XCOM
    static const G4double energyTable[] = {
        10., 15., 20., 30., 40., 50., 60., 80., 100.,
        150., 200., 300., 400., 500., 600., 800., 1000., 1500., 2000.
    };
    static const G4double muEnRhoTable[] = {
        4.944, 1.374, 0.5503, 0.1557, 0.0688, 0.0420, 0.0318, 0.0257, 0.0253,
        0.0278, 0.0299, 0.0319, 0.0328, 0.0330, 0.0329, 0.0321, 0.0311, 0.0283, 0.0260
    };
    static const G4int nPoints = 19;

    G4double E_keV = energy / keV;
    G4double L_cm = chordLength / cm;
    G4double mu_en_rho = 0.;

    // Interpolation log-log
    if (E_keV <= energyTable[0]) {
        mu_en_rho = muEnRhoTable[0];
    } else if (E_keV >= energyTable[nPoints-1]) {
        mu_en_rho = muEnRhoTable[nPoints-1];
    } else {
        for (G4int i = 0; i < nPoints - 1; i++) {
            if (E_keV >= energyTable[i] && E_keV < energyTable[i+1]) {
                G4double logE = std::log(E_keV);
                G4double logE1 = std::log(energyTable[i]);
                G4double logE2 = std::log(energyTable[i+1]);
                G4double logMu1 = std::log(muEnRhoTable[i]);
                G4double logMu2 = std::log(muEnRhoTable[i+1]);
                G4double logMu = logMu1 + (logMu2 - logMu1) * (logE - logE1) / (logE2 - logE1);
                mu_en_rho = std::exp(logMu);
                break;
            }
        }
    }

    G4double rho_water = 1.0;  // g/cm³
    fKermaFluence += E_keV * L_cm * mu_en_rho * rho_water * keV;
}

void EventAction::AddKermaEnergyForced(G4double energy, G4double chordLength)
{
    // Table μ_en/ρ pour l'eau (cm²/g) - NIST XCOM
    static const G4double energyTable[] = {
        10., 15., 20., 30., 40., 50., 60., 80., 100.,
        150., 200., 300., 400., 500., 600., 800., 1000., 1500., 2000.
    };
    static const G4double muEnRhoTable[] = {
        4.944, 1.374, 0.5503, 0.1557, 0.0688, 0.0420, 0.0318, 0.0257, 0.0253,
        0.0278, 0.0299, 0.0319, 0.0328, 0.0330, 0.0329, 0.0321, 0.0311, 0.0283, 0.0260
    };
    static const G4int nPoints = 19;

    G4double E_keV = energy / keV;
    G4double L_cm = chordLength / cm;
    G4double mu_en_rho = 0.;

    // Interpolation log-log
    if (E_keV <= energyTable[0]) {
        mu_en_rho = muEnRhoTable[0];
    } else if (E_keV >= energyTable[nPoints-1]) {
        mu_en_rho = muEnRhoTable[nPoints-1];
    } else {
        for (G4int i = 0; i < nPoints - 1; i++) {
            if (E_keV >= energyTable[i] && E_keV < energyTable[i+1]) {
                G4double logE = std::log(E_keV);
                G4double logE1 = std::log(energyTable[i]);
                G4double logE2 = std::log(energyTable[i+1]);
                G4double logMu1 = std::log(muEnRhoTable[i]);
                G4double logMu2 = std::log(muEnRhoTable[i+1]);
                G4double logMu = logMu1 + (logMu2 - logMu1) * (logE - logE1) / (logE2 - logE1);
                mu_en_rho = std::exp(logMu);
                break;
            }
        }
    }

    G4double rho_water = 1.0;  // g/cm³
    G4double forcedDeposit_keV = E_keV * L_cm * mu_en_rho * rho_water;
    fKermaForcedDeposit += forcedDeposit_keV * keV;
}

// ═══════════════════════════════════════════════════════════════════════════
// ACCESSEURS
// ═══════════════════════════════════════════════════════════════════════════

G4int EventAction::GetNumberTransmitted() const
{
    G4int count = 0;
    for (const auto& info : fPrimaryGammas) {
        if (info.transmitted) count++;
    }
    return count;
}

G4int EventAction::GetNumberAbsorbed() const
{
    G4int count = 0;
    for (const auto& info : fPrimaryGammas) {
        if (info.detectedUpstream && !info.detectedDownstream) count++;
    }
    return count;
}

G4bool EventAction::IsPrimaryTrack(G4int trackID) const
{
    return fTrackIDtoIndex.find(trackID) != fTrackIDtoIndex.end();
}
