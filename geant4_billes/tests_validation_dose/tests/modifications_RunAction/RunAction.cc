#include "RunAction.hh"

#include "G4AnalysisManager.hh"
#include "G4Run.hh"
#include "G4RunManager.hh"
#include "G4SystemOfUnits.hh"
#include <cmath>

// ═══════════════════════════════════════════════════════════════════════════
// VERSION MODIFIÉE : COMPARAISON DES 3 NORMALISATIONS
// ═══════════════════════════════════════════════════════════════════════════
// Cette version affiche les débits de dose avec 3 normalisations différentes :
// 1. Normalisation 4π (référence)
// 2. Normalisation cône
// 3. Normalisation "improved" (basée sur le détecteur)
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
  fConeAngle(60.0*deg),            // ← MODIFIER ICI pour tester 7° ou 60°
  fSourcePosZ(2.0*cm),
  fDetectorPosZ(20.0*cm),
  fMeanGammasPerDecay(1.924),
  fTotalPrimariesGenerated(0),
  fTotalEventsWithZeroGamma(0),
  fTotalTransmitted(0),
  fTotalAbsorbed(0),
  fOutputFileName("dose_water_output.root")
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
    G4cout << "  SIMULATION Eu-152 - COMPARAISON DES NORMALISATIONS\n";
    G4cout << "════════════════════════════════════════════════════════════\n";
    G4cout << "  Activité      : " << fActivity4pi << " Bq\n";
    G4cout << "  Angle cône    : " << fConeAngle/deg << "°\n";
    G4cout << "  Distance      : " << (fDetectorPosZ - fSourcePosZ)/cm << " cm\n";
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
    G4double transmissionRate = (fTotalPrimariesGenerated > 0) ?
        100.0 * fTotalTransmitted / fTotalPrimariesGenerated : 0.;

    // ═══════════════════════════════════════════════════════════════
    // CALCUL DES 3 NORMALISATIONS
    // ═══════════════════════════════════════════════════════════════
    
    // 1. Normalisation 4π (référence absolue)
    G4double t_4pi_s = (G4double)nofEvents / fActivity4pi;
    
    // 2. Normalisation cône
    G4double coneAngleFrac = (1.0 - std::cos(fConeAngle)) / 2.0;
    G4double activityCone = fActivity4pi * coneAngleFrac;
    G4double t_cone_s = (G4double)nofEvents / activityCone;
    
    // 3. Normalisation "improved" (basée sur l'angle solide du détecteur)
    G4double distance = fDetectorPosZ - fSourcePosZ;
    G4double detectorSolidAngleFrac = (1.0 - distance / 
        std::sqrt(distance*distance + fKermaRadius*fKermaRadius)) / 2.0;
    G4double activityDetector = fActivity4pi * detectorSolidAngleFrac;
    G4double t_improved_s = (fKermaForcedCount > 0) ?
        (G4double)fKermaForcedCount / (activityDetector * fMeanGammasPerDecay) : t_cone_s;

    // ═══════════════════════════════════════════════════════════════
    // CALCUL DE LA DOSE (Méthode 1bis - Forçage)
    // ═══════════════════════════════════════════════════════════════
    G4double doseForced_Gy = (fKermaForcedTotal / fKermaMass) / gray;
    
    // Débits avec les 3 normalisations
    G4double doseRate_4pi = (doseForced_Gy / t_4pi_s) * 3600.0 * 1.0e9;
    G4double doseRate_cone = (doseForced_Gy / t_cone_s) * 3600.0 * 1.0e9;
    G4double doseRate_improved = (doseForced_Gy / t_improved_s) * 3600.0 * 1.0e9;

    // Erreur statistique
    G4double convergence = (fKermaForcedCount > 0) ?
        100.0 / std::sqrt((G4double)fKermaForcedCount) : 0.;

    // ═══════════════════════════════════════════════════════════════
    // VALEUR THÉORIQUE Eu-152
    // ═══════════════════════════════════════════════════════════════
    G4double Gamma_Eu152 = 1.1e-3;  // µGy·m²/(MBq·h)
    G4double A_MBq = fActivity4pi / 1.0e6;
    G4double d_m = distance / m;
    G4double doseRate_theo = (A_MBq * Gamma_Eu152) / (d_m * d_m) * 1000.0;  // nGy/h

    // Angle sous-tendu par le détecteur
    G4double theta_det = std::atan(fKermaRadius / distance) / deg;

    // ═══════════════════════════════════════════════════════════════
    // AFFICHAGE DÉTAILLÉ
    // ═══════════════════════════════════════════════════════════════
    G4cout << "\n";
    G4cout << "╔═══════════════════════════════════════════════════════════════════════════╗\n";
    G4cout << "║                    COMPARAISON DES NORMALISATIONS                         ║\n";
    G4cout << "╠═══════════════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  STATISTIQUES :                                                           ║\n";
    G4cout << "║    Événements         : " << nofEvents << G4endl;
    G4cout << "║    Gammas générés     : " << fTotalPrimariesGenerated << G4endl;
    G4cout << "║    Gammas/événement   : " << meanGammasPerEvent << " (attendu: 1.924)" << G4endl;
    G4cout << "║    Gammas dans détect.: " << fKermaForcedCount << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  GÉOMÉTRIE :                                                              ║\n";
    G4cout << "║    Angle cône θ_c     : " << fConeAngle/deg << "°" << G4endl;
    G4cout << "║    Angle détect. θ_d  : " << theta_det << "°" << G4endl;
    G4cout << "║    Ratio θ_d/θ_c      : " << theta_det/(fConeAngle/deg)*100 << " %" << G4endl;
    if (theta_det > fConeAngle/deg * 0.5) {
        G4cout << "║    ⚠️  WARNING : θ_det proche de θ_cône !                                 ║\n";
    }
    G4cout << "╠═══════════════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  TEMPS SIMULÉS :                                                          ║\n";
    G4cout << "║    t(4π)              : " << t_4pi_s << " s = " << t_4pi_s/3600 << " h" << G4endl;
    G4cout << "║    t(cône " << fConeAngle/deg << "°)         : " << t_cone_s << " s = " << t_cone_s/3600 << " h" << G4endl;
    G4cout << "║    t(improved)        : " << t_improved_s << " s = " << t_improved_s/3600 << " h" << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  DOSE TOTALE (Méthode forçage) : " << doseForced_Gy << " Gy" << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  ╔═════════════════════════════════════════════════════════════════════╗  ║\n";
    G4cout << "║  ║  DÉBITS DE DOSE SELON LA NORMALISATION                             ║  ║\n";
    G4cout << "║  ╠═════════════════════════════════════════════════════════════════════╣  ║\n";
    G4cout << "║  ║  Normalisation 4π       : " << doseRate_4pi << " nGy/h" << G4endl;
    G4cout << "║  ║  Normalisation cône     : " << doseRate_cone << " nGy/h" << G4endl;
    G4cout << "║  ║  Normalisation improved : " << doseRate_improved << " nGy/h" << G4endl;
    G4cout << "║  ╠═════════════════════════════════════════════════════════════════════╣  ║\n";
    G4cout << "║  ║  Valeur théorique       : " << doseRate_theo << " nGy/h" << G4endl;
    G4cout << "║  ╚═════════════════════════════════════════════════════════════════════╝  ║\n";
    G4cout << "╠═══════════════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  ÉCARTS PAR RAPPORT À LA THÉORIE :                                        ║\n";
    G4double ecart_4pi = 100.0 * (doseRate_4pi - doseRate_theo) / doseRate_theo;
    G4double ecart_cone = 100.0 * (doseRate_cone - doseRate_theo) / doseRate_theo;
    G4double ecart_improved = 100.0 * (doseRate_improved - doseRate_theo) / doseRate_theo;
    G4cout << "║    Écart (4π)           : " << ecart_4pi << " %" << G4endl;
    G4cout << "║    Écart (cône)         : " << ecart_cone << " %" << G4endl;
    G4cout << "║    Écart (improved)     : " << ecart_improved << " %" << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════════════╣\n";
    
    // Recommandation
    G4cout << "║  RECOMMANDATION :                                                         ║\n";
    if (std::abs(ecart_4pi) < std::abs(ecart_cone) && std::abs(ecart_4pi) < std::abs(ecart_improved)) {
        G4cout << "║    → Utiliser normalisation 4π : " << doseRate_4pi << " nGy/h" << G4endl;
    } else if (std::abs(ecart_cone) < std::abs(ecart_improved)) {
        G4cout << "║    → Utiliser normalisation cône : " << doseRate_cone << " nGy/h" << G4endl;
    } else {
        G4cout << "║    → Utiliser normalisation improved : " << doseRate_improved << " nGy/h" << G4endl;
    }
    G4cout << "║    Incertitude statistique : ±" << convergence << " %" << G4endl;
    G4cout << "╚═══════════════════════════════════════════════════════════════════════════╝\n";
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
