#include "RunAction.hh"

#include "G4AnalysisManager.hh"
#include "G4Run.hh"
#include "G4RunManager.hh"
#include "G4SystemOfUnits.hh"
#include <cmath>

// ═══════════════════════════════════════════════════════════════════════════
// TEST 2 : Eu-152 AVEC NORMALISATION 4π
// ═══════════════════════════════════════════════════════════════════════════

RunAction::RunAction()
: G4UserRunAction(),
  fKermaTotalEnergy(0.),
  fKermaTotalEnergy2(0.),
  fKermaMass(33.5103*g),
  fKermaRadius(2.0*cm),
  fKermaPosition(20.0*cm),
  fKermaEventCount(0),
  fKermaFluenceTotal(0.),
  fKermaFluenceCount(0),
  fKermaForcedTotal(0.),
  fKermaForcedCount(0),
  fActivity4pi(44000.),
  fConeAngle(180.0*deg),           // 4π
  fSourcePosZ(2.0*cm),
  fDetectorPosZ(20.0*cm),
  fMeanGammasPerDecay(1.924),      // Eu-152
  fTotalPrimariesGenerated(0),
  fTotalEventsWithZeroGamma(0),
  fTotalTransmitted(0),
  fTotalAbsorbed(0),
  fOutputFileName("test2_Eu152_4pi_output.root")
{}

RunAction::~RunAction()
{}

void RunAction::BeginOfRunAction(const G4Run*)
{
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

    auto analysisManager = G4AnalysisManager::Instance();
    analysisManager->SetDefaultFileType("root");
    analysisManager->SetVerboseLevel(1);
    analysisManager->SetFileName(fOutputFileName);
    analysisManager->OpenFile();

    analysisManager->CreateH1("h_kerma_deposit", "Energy deposit per event", 100, 0., 500.);
    analysisManager->CreateH1("h_gamma_energy", "Gamma energy entering detector", 100, 0., 1500.);

    G4cout << "\n════════════════════════════════════════════════════════════\n";
    G4cout << "  TEST 2 : SPECTRE Eu-152 - ÉMISSION ISOTROPE (4π)\n";
    G4cout << "════════════════════════════════════════════════════════════\n";
    G4cout << "  Activité      : " << fActivity4pi << " Bq\n";
    G4cout << "  Émission      : Isotrope (4π)\n";
    G4cout << "  Distance      : " << (fDetectorPosZ - fSourcePosZ)/cm << " cm\n";
    G4cout << "  Spectre       : Eu-152 (12 raies, 1.924 γ/désint.)\n";
    G4cout << "════════════════════════════════════════════════════════════\n\n";
}

void RunAction::EndOfRunAction(const G4Run* run)
{
    G4int nofEvents = run->GetNumberOfEvent();
    if (nofEvents == 0) return;

    auto analysisManager = G4AnalysisManager::Instance();
    analysisManager->Write();
    analysisManager->CloseFile();

    // Statistiques
    G4double meanGammasPerEvent = (G4double)fTotalPrimariesGenerated / nofEvents;
    G4double fractionZeroGamma = 100.0 * fTotalEventsWithZeroGamma / nofEvents;

    // ═══════════════════════════════════════════════════════════════
    // NORMALISATION 4π SIMPLE
    // ═══════════════════════════════════════════════════════════════
    G4double simulatedTime_s = (G4double)nofEvents / fActivity4pi;
    G4double simulatedTime_h = simulatedTime_s / 3600.0;

    // ═══════════════════════════════════════════════════════════════
    // MÉTHODE 1 : Dépôt MC
    // ═══════════════════════════════════════════════════════════════
    G4double doseTotal_Gy = (fKermaTotalEnergy / keV) * 1.602e-16 / (fKermaMass / kg);
    G4double doseRate_nGyPerH = (doseTotal_Gy / simulatedTime_s) * 3600.0 * 1.0e9;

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
    // MÉTHODE 1bis : Forçage
    // ═══════════════════════════════════════════════════════════════
    G4double doseForced_Gy = (fKermaForcedTotal / fKermaMass) / gray;
    G4double doseRateForced_nGyPerH = (doseForced_Gy / simulatedTime_s) * 3600.0 * 1.0e9;
    G4double convergenceForced = (fKermaForcedCount > 0) ?
        100.0 / std::sqrt((G4double)fKermaForcedCount) : 0.;
    G4double doseRateForcedError = doseRateForced_nGyPerH * convergenceForced / 100.;

    // ═══════════════════════════════════════════════════════════════
    // MÉTHODE 2 : Fluence
    // ═══════════════════════════════════════════════════════════════
    G4double doseFluence_Gy = (fKermaFluenceTotal / fKermaMass) / gray;
    G4double doseRateFluence_nGyPerH = (doseFluence_Gy / simulatedTime_s) * 3600.0 * 1.0e9;

    // ═══════════════════════════════════════════════════════════════
    // VALEUR THÉORIQUE Eu-152
    // ═══════════════════════════════════════════════════════════════
    // Γ(Eu-152) ≈ 1.1 µGy·m²/(GBq·h) = 1.1e-3 µGy·m²/(MBq·h)
    G4double Gamma_Eu152 = 1.1e-3;  // µGy·m²/(MBq·h)
    G4double A_MBq = fActivity4pi / 1.0e6;
    G4double d_m = (fDetectorPosZ - fSourcePosZ) / m;
    G4double doseRate_theo_uGyPerH = (A_MBq * Gamma_Eu152) / (d_m * d_m);
    G4double doseRate_theo_nGyPerH = doseRate_theo_uGyPerH * 1000.0;

    // Angle solide du détecteur pour info
    G4double distance = fDetectorPosZ - fSourcePosZ;
    G4double solidAngleFrac = (1.0 - distance / std::sqrt(distance*distance + fKermaRadius*fKermaRadius)) / 2.0;

    // ═══════════════════════════════════════════════════════════════
    // AFFICHAGE
    // ═══════════════════════════════════════════════════════════════
    G4cout << "\n";
    G4cout << "╔═══════════════════════════════════════════════════════════════════╗\n";
    G4cout << "║        TEST 2 : RÉSULTATS - Eu-152 ISOTROPE (4π)                  ║\n";
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  Événements simulés   : " << nofEvents << G4endl;
    G4cout << "║  Gammas générés       : " << fTotalPrimariesGenerated << G4endl;
    G4cout << "║  Gammas/événement     : " << meanGammasPerEvent << " (attendu: 1.924)" << G4endl;
    G4cout << "║  Événements sans γ    : " << fTotalEventsWithZeroGamma << " (" << fractionZeroGamma << "%)" << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  NORMALISATION 4π :                                               ║\n";
    G4cout << "║    Activité           : " << fActivity4pi << " Bq" << G4endl;
    G4cout << "║    Temps simulé       : " << simulatedTime_s << " s = " << simulatedTime_h << " h" << G4endl;
    G4cout << "║    Angle solide dét.  : " << solidAngleFrac*100 << " % de 4π" << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  DÉTECTEUR EAU (z = " << fKermaPosition/cm << " cm) :" << G4endl;
    G4cout << "║    Gammas entrants    : " << fKermaForcedCount << G4endl;
    G4cout << "║    Fraction du total  : " << 100.0*fKermaForcedCount/fTotalPrimariesGenerated << " %" << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  *** MÉTHODE 1 : DÉPÔT D'ÉNERGIE MC ***                           ║\n";
    G4cout << "║    Énergie déposée    : " << fKermaTotalEnergy/keV << " keV" << G4endl;
    G4cout << "║    Débit de dose      : " << doseRate_nGyPerH << " ± " << doseRateError << " nGy/h" << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  *** MÉTHODE 1bis : FORÇAGE D'INTERACTION ***                     ║\n";
    G4cout << "║    Gammas comptés     : " << fKermaForcedCount << G4endl;
    G4cout << "║    Énergie forcée     : " << fKermaForcedTotal/keV << " keV" << G4endl;
    G4cout << "║    Débit de dose      : " << doseRateForced_nGyPerH << " ± " << doseRateForcedError << " nGy/h" << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  *** MÉTHODE 2 : FLUENCE ***                                      ║\n";
    G4cout << "║    Débit de dose      : " << doseRateFluence_nGyPerH << " nGy/h" << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  *** VALEUR THÉORIQUE (Eu-152) ***                                ║\n";
    G4cout << "║    Γ = " << Gamma_Eu152*1000 << " µGy·m²/(GBq·h)" << G4endl;
    G4cout << "║    Débit théorique    : " << doseRate_theo_nGyPerH << " nGy/h" << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  *** COMPARAISON ***                                              ║\n";
    G4double ecart = 100.0 * (doseRateForced_nGyPerH - doseRate_theo_nGyPerH) / doseRate_theo_nGyPerH;
    G4cout << "║    Écart Méth.1bis/théorie : " << ecart << " %" << G4endl;
    if (std::abs(ecart) < 20) {
        G4cout << "║    → VALIDATION OK (écart < 20%)                                 ║\n";
    } else {
        G4cout << "║    → ÉCART SIGNIFICATIF - Investiguer                            ║\n";
    }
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
