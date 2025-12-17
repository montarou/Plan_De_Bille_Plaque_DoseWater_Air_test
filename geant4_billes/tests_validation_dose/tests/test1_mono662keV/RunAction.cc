#include "RunAction.hh"

#include "G4AnalysisManager.hh"
#include "G4Run.hh"
#include "G4RunManager.hh"
#include "G4SystemOfUnits.hh"
#include <cmath>

// ═══════════════════════════════════════════════════════════════════════════
// TEST 1 : NORMALISATION 4π SIMPLE
// ═══════════════════════════════════════════════════════════════════════════

RunAction::RunAction()
: G4UserRunAction(),
  fKermaTotalEnergy(0.),
  fKermaTotalEnergy2(0.),
  fKermaMass(33.5103*g),           // Masse sphère eau r=2cm
  fKermaRadius(2.0*cm),
  fKermaPosition(20.0*cm),         // Position z du détecteur
  fKermaEventCount(0),
  fKermaFluenceTotal(0.),
  fKermaFluenceCount(0),
  fKermaForcedTotal(0.),
  fKermaForcedCount(0),
  fActivity4pi(44000.),            // 44 kBq
  fConeAngle(180.0*deg),           // 4π = 180°
  fSourcePosZ(2.0*cm),
  fDetectorPosZ(20.0*cm),
  fMeanGammasPerDecay(1.0),        // 1 gamma/désintégration pour source mono
  fTotalPrimariesGenerated(0),
  fTotalEventsWithZeroGamma(0),
  fTotalTransmitted(0),
  fTotalAbsorbed(0),
  fOutputFileName("test1_mono662keV_output.root")
{}

RunAction::~RunAction()
{}

void RunAction::BeginOfRunAction(const G4Run*)
{
    // Reset des compteurs
    fKermaTotalEnergy = 0.;
    fKermaTotalEnergy2 = 0.;
    fKermaEventCount = 0;
    fKermaFluenceTotal = 0.;
    fKermaFluenceCount = 0;
    fKermaForcedTotal = 0.;
    fKermaForcedCount = 0;
    fTotalPrimariesGenerated = 0;
    fTotalEventsWithZeroGamma = 0;
    fTotalTransmitted = 0;
    fTotalAbsorbed = 0;

    // Création du fichier ROOT
    auto analysisManager = G4AnalysisManager::Instance();
    analysisManager->SetDefaultFileType("root");
    analysisManager->SetVerboseLevel(1);
    analysisManager->SetFileName(fOutputFileName);
    analysisManager->OpenFile();

    // Histogrammes
    analysisManager->CreateH1("h_kerma_deposit", "Energy deposit per event", 100, 0., 100.);
    analysisManager->CreateH1("h_gamma_energy", "Gamma energy entering detector", 100, 0., 1500.);

    G4cout << "\n════════════════════════════════════════════════════════════\n";
    G4cout << "  TEST 1 : SOURCE MONO-ÉNERGÉTIQUE 662 keV - ÉMISSION 4π\n";
    G4cout << "════════════════════════════════════════════════════════════\n";
    G4cout << "  Activité      : " << fActivity4pi << " Bq\n";
    G4cout << "  Émission      : Isotrope (4π)\n";
    G4cout << "  Distance      : " << (fDetectorPosZ - fSourcePosZ)/cm << " cm\n";
    G4cout << "════════════════════════════════════════════════════════════\n\n";
}

void RunAction::EndOfRunAction(const G4Run* run)
{
    G4int nofEvents = run->GetNumberOfEvent();
    if (nofEvents == 0) return;

    // Fermeture du fichier ROOT
    auto analysisManager = G4AnalysisManager::Instance();
    analysisManager->Write();
    analysisManager->CloseFile();

    // ═══════════════════════════════════════════════════════════════
    // STATISTIQUES DE GÉNÉRATION
    // ═══════════════════════════════════════════════════════════════
    G4double meanGammasPerEvent = (G4double)fTotalPrimariesGenerated / nofEvents;
    G4double fractionZeroGamma = 100.0 * fTotalEventsWithZeroGamma / nofEvents;
    G4double transmissionRate = (fTotalPrimariesGenerated > 0) ?
        100.0 * fTotalTransmitted / fTotalPrimariesGenerated : 0.;
    G4double absorptionRate = (fTotalPrimariesGenerated > 0) ?
        100.0 * fTotalAbsorbed / fTotalPrimariesGenerated : 0.;

    // ═══════════════════════════════════════════════════════════════
    // NORMALISATION 4π SIMPLE
    // ═══════════════════════════════════════════════════════════════
    // Pour émission isotrope : t = N_events / A_4π
    G4double simulatedTime_s = (G4double)nofEvents / fActivity4pi;
    G4double simulatedTime_h = simulatedTime_s / 3600.0;

    // ═══════════════════════════════════════════════════════════════
    // CALCUL DU DÉBIT DE DOSE - MÉTHODE 1 (dépôt MC)
    // ═══════════════════════════════════════════════════════════════
    G4double doseTotal_Gy = (fKermaTotalEnergy / keV) * 1.602e-16 / (fKermaMass / kg);
    G4double doseRate_nGyPerH = (doseTotal_Gy / simulatedTime_s) * 3600.0 * 1.0e9;

    // Variance et erreur statistique
    G4double meanDosePerEvent = (fKermaEventCount > 0) ?
        (fKermaTotalEnergy / keV) / fKermaEventCount : 0.;
    G4double meanDose2PerEvent = (fKermaEventCount > 0) ?
        (fKermaTotalEnergy2 / keV / keV) / fKermaEventCount : 0.;
    G4double variance = meanDose2PerEvent - meanDosePerEvent * meanDosePerEvent;
    if (variance < 0.) variance = 0.;
    G4double convergence = (meanDosePerEvent > 0) ?
        std::sqrt(variance) / meanDosePerEvent / std::sqrt(nofEvents) * 100. : 0.;
    G4double doseRateError = doseRate_nGyPerH * convergence / 100.;

    // ═══════════════════════════════════════════════════════════════
    // CALCUL DU DÉBIT DE DOSE - MÉTHODE 1bis (forçage)
    // ═══════════════════════════════════════════════════════════════
    G4double doseForced_Gy = (fKermaForcedTotal / fKermaMass) / gray;
    G4double doseRateForced_nGyPerH = (doseForced_Gy / simulatedTime_s) * 3600.0 * 1.0e9;
    G4double convergenceForced = (fKermaForcedCount > 0) ?
        100.0 / std::sqrt((G4double)fKermaForcedCount) : 0.;
    G4double doseRateForcedError = doseRateForced_nGyPerH * convergenceForced / 100.;

    // ═══════════════════════════════════════════════════════════════
    // CALCUL DU DÉBIT DE DOSE - MÉTHODE 2 (fluence)
    // ═══════════════════════════════════════════════════════════════
    G4double doseFluence_Gy = (fKermaFluenceTotal / fKermaMass) / gray;
    G4double doseRateFluence_nGyPerH = (doseFluence_Gy / simulatedTime_s) * 3600.0 * 1.0e9;

    // ═══════════════════════════════════════════════════════════════
    // CALCUL THÉORIQUE DE RÉFÉRENCE
    // ═══════════════════════════════════════════════════════════════
    // Pour Cs-137 (662 keV) : Γ = 0.0761 µGy·m²/(MBq·h)
    G4double Gamma_Cs137 = 0.0761;  // µGy·m²/(MBq·h)
    G4double A_MBq = fActivity4pi / 1.0e6;  // Activité en MBq
    G4double d_m = (fDetectorPosZ - fSourcePosZ) / m;  // Distance en m
    G4double doseRate_theo_uGyPerH = (A_MBq * Gamma_Cs137) / (d_m * d_m);
    G4double doseRate_theo_nGyPerH = doseRate_theo_uGyPerH * 1000.0;

    // ═══════════════════════════════════════════════════════════════
    // AFFICHAGE DU RÉSUMÉ
    // ═══════════════════════════════════════════════════════════════
    G4cout << "\n";
    G4cout << "╔═══════════════════════════════════════════════════════════════════╗\n";
    G4cout << "║        TEST 1 : RÉSULTATS - SOURCE MONO 662 keV (4π)              ║\n";
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  Événements simulés   : " << nofEvents << G4endl;
    G4cout << "║  Gammas générés       : " << fTotalPrimariesGenerated << G4endl;
    G4cout << "║  Gammas/événement     : " << meanGammasPerEvent << " (attendu: 1.0)" << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  NORMALISATION 4π :                                               ║\n";
    G4cout << "║    Activité           : " << fActivity4pi << " Bq" << G4endl;
    G4cout << "║    Temps simulé       : " << simulatedTime_s << " s = " << simulatedTime_h << " h" << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  DÉTECTEUR EAU (z = " << fKermaPosition/cm << " cm, R = " << fKermaRadius/cm << " cm) :" << G4endl;
    G4cout << "║    Gammas entrants    : " << fKermaForcedCount << G4endl;
    G4cout << "║    Masse              : " << fKermaMass/g << " g" << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  *** MÉTHODE 1 : DÉPÔT D'ÉNERGIE MC ***                           ║\n";
    G4cout << "║    Énergie déposée    : " << fKermaTotalEnergy/keV << " keV" << G4endl;
    G4cout << "║    Débit de dose      : " << doseRate_nGyPerH << " ± " << doseRateError << " nGy/h" << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  *** MÉTHODE 1bis : FORÇAGE D'INTERACTION ***                     ║\n";
    G4cout << "║    Énergie forcée     : " << fKermaForcedTotal/keV << " keV" << G4endl;
    G4cout << "║    Débit de dose      : " << doseRateForced_nGyPerH << " ± " << doseRateForcedError << " nGy/h" << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  *** MÉTHODE 2 : FLUENCE ***                                      ║\n";
    G4cout << "║    Débit de dose      : " << doseRateFluence_nGyPerH << " nGy/h" << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  *** VALEUR THÉORIQUE (Cs-137) ***                                ║\n";
    G4cout << "║    Γ = " << Gamma_Cs137 << " µGy·m²/(MBq·h)" << G4endl;
    G4cout << "║    Débit théorique    : " << doseRate_theo_nGyPerH << " nGy/h" << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  *** COMPARAISON ***                                              ║\n";
    G4double ecart = 100.0 * (doseRateForced_nGyPerH - doseRate_theo_nGyPerH) / doseRate_theo_nGyPerH;
    G4cout << "║    Écart simulation/théorie : " << ecart << " %" << G4endl;
    G4cout << "╚═══════════════════════════════════════════════════════════════════╝\n";
}

void RunAction::AddKermaEnergy(G4double edep)
{
    fKermaTotalEnergy += edep;
    fKermaTotalEnergy2 += edep * edep;
    fKermaEventCount++;
}

void RunAction::AddKermaFluence(G4double fluenceContrib)
{
    fKermaFluenceTotal += fluenceContrib;
    fKermaFluenceCount++;
}

void RunAction::AddKermaEnergyForced(G4double forcedDeposit)
{
    fKermaForcedTotal += forcedDeposit;
    fKermaForcedCount++;
}

void RunAction::RecordEventStatistics(G4int nPrimaries,
                                      const std::vector<G4double>& primaryEnergies,
                                      G4int nTransmitted,
                                      G4int nAbsorbed,
                                      G4double kermaDeposit)
{
    fTotalPrimariesGenerated += nPrimaries;
    if (nPrimaries == 0) fTotalEventsWithZeroGamma++;
    fTotalTransmitted += nTransmitted;
    fTotalAbsorbed += nAbsorbed;

    auto analysisManager = G4AnalysisManager::Instance();
    if (kermaDeposit > 0.) {
        analysisManager->FillH1(0, kermaDeposit / keV);
    }
    for (const auto& E : primaryEnergies) {
        analysisManager->FillH1(1, E / keV);
    }
}
