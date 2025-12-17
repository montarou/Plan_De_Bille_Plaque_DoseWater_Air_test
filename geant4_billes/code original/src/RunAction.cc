#include "RunAction.hh"

#include "G4Run.hh"
#include "G4RunManager.hh"
#include "G4AnalysisManager.hh"
#include "G4SystemOfUnits.hh"
#include <cmath>

RunAction::RunAction()
: G4UserRunAction(),
  fKermaTotalEnergy(0.),
  fKermaTotalEnergy2(0.),
  fKermaMass(0.),
  fKermaRadius(2.0*cm),
  fKermaPosition(20.0*cm),
  fKermaEventCount(0),
  fKermaFluenceTotal(0.),
  fKermaFluenceCount(0),
  fKermaForcedTotal(0.),
  fKermaForcedCount(0),
  fActivity4pi(44000.0),
  fConeAngle(7.0*deg),
  fSourcePosZ(2.0*cm),            // Position Z de la source
  fDetectorPosZ(20.0*cm),         // Position Z du détecteur
  fMeanGammasPerDecay(1.924),     // Nombre moyen de gammas par désintégration
  fTotalPrimariesGenerated(0),
  fTotalEventsWithZeroGamma(0),
  fTotalTransmitted(0),
  fTotalAbsorbed(0),
  fOutputFileName("dose_water_output")
{

    // ═══════════════════════════════════════════════════════════════
    // CONFIGURATION DE G4AnalysisManager
    // ═══════════════════════════════════════════════════════════════
    auto analysisManager = G4AnalysisManager::Instance();
    analysisManager->SetDefaultFileType("root");
    analysisManager->SetVerboseLevel(1);
    analysisManager->SetNtupleMerging(true);

    G4cout << "\n╔════════════════════════════════════════════════════════════╗" << G4endl;
    G4cout << "║  RunAction initialized with " << analysisManager->GetType() << G4endl;
    G4cout << "║  Output file: " << fOutputFileName << ".root" << G4endl;
    G4cout << "║  Detector material: WATER (tissue equivalent)" << G4endl;
    G4cout << "╚════════════════════════════════════════════════════════════╝\n" << G4endl;
}

RunAction::~RunAction()
{}

void RunAction::BeginOfRunAction(const G4Run* run)
{
    G4cout << "### Run " << run->GetRunID() << " start." << G4endl;

    // ═══════════════════════════════════════════════════════════════
    // RESET DES COMPTEURS
    // ═══════════════════════════════════════════════════════════════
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

    // ═══════════════════════════════════════════════════════════════
    // CALCUL DE LA MASSE DU DÉTECTEUR D'EAU
    // ═══════════════════════════════════════════════════════════════
    G4double kerma_volume = (4.0/3.0) * M_PI * std::pow(fKermaRadius, 3);
    G4double water_density = 1.0 * g/cm3;  // Eau
    fKermaMass = kerma_volume * water_density;

    // ═══════════════════════════════════════════════════════════════
    // CRÉATION DES HISTOGRAMMES ET NTUPLES
    // ═══════════════════════════════════════════════════════════════
    auto analysisManager = G4AnalysisManager::Instance();

    analysisManager->OpenFile(fOutputFileName);

    // Histogramme 0 : Nombre de gammas primaires par événement
    analysisManager->CreateH1("nGammasPerEvent",
                              "Number of primary gammas per event;N_{#gamma};Counts",
                              15, -0.5, 14.5);

    // Histogramme 1 : Spectre des énergies générées
    analysisManager->CreateH1("energySpectrum",
                              "Energy spectrum of generated gammas;E (keV);Counts",
                              1500, 0., 1500.);

    // Histogramme 2 : Énergie totale par événement
    analysisManager->CreateH1("totalEnergyPerEvent",
                              "Total primary energy per event;E_{tot} (keV);Counts",
                              500, 0., 5000.);

    // Histogramme 3 : Nombre de gammas transmis par événement
    analysisManager->CreateH1("nTransmittedPerEvent",
                              "Number of transmitted gammas per event;N_{trans};Counts",
                              15, -0.5, 14.5);

    // Histogramme 4 : Nombre de gammas absorbés par événement
    analysisManager->CreateH1("nAbsorbedPerEvent",
                              "Number of absorbed gammas per event;N_{abs};Counts",
                              15, -0.5, 14.5);

    // Histogramme 5 : Dépôt d'énergie dose par événement
    analysisManager->CreateH1("dosePerEvent",
                              "Dose energy deposit per event;E_{dose} (keV);Counts",
                              200, 0., 100.);

    // Histogramme 2D : Corrélation nombre de gammas vs énergie totale
    analysisManager->CreateH2("nGammas_vs_totalEnergy",
                              "Number of gammas vs Total energy;N_{#gamma};E_{tot} (keV)",
                              15, -0.5, 14.5,
                              100, 0., 5000.);

    // Ntuple 0 : Informations par événement
    analysisManager->CreateNtuple("EventData", "Event-level data");
    analysisManager->CreateNtupleIColumn("eventID");
    analysisManager->CreateNtupleIColumn("nPrimaries");
    analysisManager->CreateNtupleDColumn("totalEnergy");
    analysisManager->CreateNtupleIColumn("nTransmitted");
    analysisManager->CreateNtupleIColumn("nAbsorbed");
    analysisManager->CreateNtupleIColumn("nScattered");
    analysisManager->CreateNtupleIColumn("nSecondaries");
    analysisManager->CreateNtupleDColumn("doseDeposit");
    analysisManager->FinishNtuple();

    // Ntuple 1 : Informations par gamma primaire
    analysisManager->CreateNtuple("GammaData", "Primary gamma data");
    analysisManager->CreateNtupleIColumn("eventID");
    analysisManager->CreateNtupleIColumn("gammaIndex");
    analysisManager->CreateNtupleDColumn("energyInitial");
    analysisManager->CreateNtupleDColumn("energyUpstream");
    analysisManager->CreateNtupleDColumn("energyDownstream");
    analysisManager->CreateNtupleDColumn("theta");
    analysisManager->CreateNtupleDColumn("phi");
    analysisManager->CreateNtupleIColumn("detectedUpstream");
    analysisManager->CreateNtupleIColumn("detectedDownstream");
    analysisManager->CreateNtupleIColumn("transmitted");
    analysisManager->FinishNtuple();

    G4cout << "\n╔════════════════════════════════════════════════════════════╗" << G4endl;
    G4cout << "║  HISTOGRAMMES ET NTUPLES CRÉÉS                             ║" << G4endl;
    G4cout << "╠════════════════════════════════════════════════════════════╣" << G4endl;
    G4cout << "║  H1[0] : nGammasPerEvent      - Distribution N_gamma       ║" << G4endl;
    G4cout << "║  H1[1] : energySpectrum       - Spectre des énergies       ║" << G4endl;
    G4cout << "║  H1[2] : totalEnergyPerEvent  - Énergie totale/event       ║" << G4endl;
    G4cout << "║  H1[3] : nTransmittedPerEvent - N transmis/event           ║" << G4endl;
    G4cout << "║  H1[4] : nAbsorbedPerEvent    - N absorbés/event           ║" << G4endl;
    G4cout << "║  H1[5] : dosePerEvent         - Dépôt dose/event           ║" << G4endl;
    G4cout << "║  H2[0] : nGammas_vs_totalEnergy - Corrélation 2D           ║" << G4endl;
    G4cout << "╠════════════════════════════════════════════════════════════╣" << G4endl;
    G4cout << "║  Ntuple[0] : EventData  - 1 entrée par événement           ║" << G4endl;
    G4cout << "║  Ntuple[1] : GammaData  - 1 entrée par gamma primaire      ║" << G4endl;
    G4cout << "╚════════════════════════════════════════════════════════════╝\n" << G4endl;

}

void RunAction::RecordEventStatistics(G4int nPrimaries,
                                      const std::vector<G4double>& primaryEnergies,
                                      G4int nTransmitted,
                                      G4int nAbsorbed,
                                      G4double doseDeposit)
{
    auto analysisManager = G4AnalysisManager::Instance();

    // H0 : Nombre de gammas par événement
    analysisManager->FillH1(0, nPrimaries);

    // H1 : Spectre des énergies
    G4double totalEnergy = 0.;
    for (const auto& energy : primaryEnergies) {
        analysisManager->FillH1(1, energy/keV);
        totalEnergy += energy;
    }

    // H2 : Énergie totale par événement
    analysisManager->FillH1(2, totalEnergy/keV);

    // H3 : Nombre de transmis par événement
    analysisManager->FillH1(3, nTransmitted);

    // H4 : Nombre d'absorbés par événement
    analysisManager->FillH1(4, nAbsorbed);

    // H5 : Dépôt dose par événement
    analysisManager->FillH1(5, doseDeposit/keV);

    // H2D : Corrélation
    analysisManager->FillH2(0, nPrimaries, totalEnergy/keV);

    // Mise à jour des compteurs globaux
    fTotalPrimariesGenerated += nPrimaries;
    if (nPrimaries == 0) fTotalEventsWithZeroGamma++;
    fTotalTransmitted += nTransmitted;
    fTotalAbsorbed += nAbsorbed;
}

void RunAction::AddKermaEnergy(G4double edep)
{
    fKermaTotalEnergy += edep;
    fKermaTotalEnergy2 += edep * edep;
    if (edep > 0) fKermaEventCount++;
}

void RunAction::AddKermaFluence(G4double fluence)
{
    fKermaFluenceTotal += fluence;
    fKermaFluenceCount++;
}

void RunAction::AddKermaEnergyForced(G4double forcedDeposit)
{
    fKermaForcedTotal += forcedDeposit;
    fKermaForcedCount++;
}

void RunAction::EndOfRunAction(const G4Run* run)
{
    G4int nofEvents = run->GetNumberOfEvent();
    if (nofEvents == 0) {
        G4cout << "\n### Run ended: No events processed.\n" << G4endl;
        return;
    }

    // ═══════════════════════════════════════════════════════════════
    // FERMETURE DU FICHIER D'ANALYSE
    // ═══════════════════════════════════════════════════════════════
    auto analysisManager = G4AnalysisManager::Instance();
    analysisManager->Write();
    analysisManager->CloseFile();

    // ═══════════════════════════════════════════════════════════════
    // CALCUL DES STATISTIQUES FINALES
    // ═══════════════════════════════════════════════════════════════
    G4double meanGammasPerEvent = (G4double)fTotalPrimariesGenerated / nofEvents;
    G4double fractionZeroGamma = (G4double)fTotalEventsWithZeroGamma / nofEvents * 100.;

    G4double transmissionRate = 0.;
    G4double absorptionRate = 0.;
    if (fTotalPrimariesGenerated > 0) {
        transmissionRate = (G4double)fTotalTransmitted / fTotalPrimariesGenerated * 100.;
        absorptionRate = (G4double)fTotalAbsorbed / fTotalPrimariesGenerated * 100.;
    }

    // Calcul de la dose (méthode 1)
    G4double meanDosePerEvent = fKermaTotalEnergy / nofEvents;
    G4double doseGy = (fKermaTotalEnergy / fKermaMass) / gray;

    // Variance et erreur
    G4double variance = 0.;
    if (nofEvents > 1) {
        variance = (fKermaTotalEnergy2 / nofEvents) -
                   std::pow(fKermaTotalEnergy / nofEvents, 2);
        variance = std::max(variance, 0.);
    }
    G4double stdDev = std::sqrt(variance);
    G4double stdError = stdDev / std::sqrt(nofEvents);

    // ═══════════════════════════════════════════════════════════════
    // CALCUL DES PARAMÈTRES DE NORMALISATION
    // ═══════════════════════════════════════════════════════════════

    // --- Méthode originale : basée sur le cône d'émission ---
    G4double solidAngleFraction = (1.0 - std::cos(fConeAngle)) / 2.0;
    G4double activityCone = fActivity4pi * solidAngleFraction;
    G4double simulatedTime_s = (G4double)nofEvents / activityCone;
    G4double simulatedTime_h = simulatedTime_s / 3600.0;

    // --- Méthode améliorée : basée sur l'angle solide du DÉTECTEUR ---
    // Cette normalisation est INDÉPENDANTE du cône d'émission
    G4double distance = fDetectorPosZ - fSourcePosZ;  // Distance source-détecteur
    G4double detectorTheta = std::atan(fKermaRadius / distance);  // Angle sous-tendu par le détecteur
    G4double detectorSolidAngle = (1.0 - std::cos(detectorTheta)) / 2.0;
    G4double activityToDetector = fActivity4pi * detectorSolidAngle;

    // Temps simulé basé sur les photons qui touchent effectivement le détecteur
    // t = N_photons_det / (A_det × n̄_γ)
    G4double simulatedTime_improved_s = (fKermaForcedCount > 0) ?
    (G4double)fKermaForcedCount / (activityToDetector * fMeanGammasPerDecay) : simulatedTime_s;
    G4double simulatedTime_improved_h = simulatedTime_improved_s / 3600.0;

    // ═══════════════════════════════════════════════════════════════
    // CALCUL DU DÉBIT DE DOSE NORMALISÉ (Méthode 1 : dépôt d'énergie)
    // ═══════════════════════════════════════════════════════════════

    G4double doseTotal_Gy = (fKermaTotalEnergy / keV) * 1.602e-16 / (fKermaMass / kg);

    // Normalisation originale (basée sur le cône)
    G4double doseRate_GyPerS = doseTotal_Gy / simulatedTime_s;
    G4double doseRate_nGyPerH = doseRate_GyPerS * 3600.0 * 1.0e9;

    // Normalisation améliorée (basée sur le détecteur)
    G4double doseRate_improved_GyPerS = doseTotal_Gy / simulatedTime_improved_s;
    G4double doseRate_improved_nGyPerH = doseRate_improved_GyPerS * 3600.0 * 1.0e9;

    G4double convergence = (meanDosePerEvent > 0) ? stdError / meanDosePerEvent * 100. : 0.;
    G4double doseRateError_nGyPerH = doseRate_nGyPerH * convergence / 100.;
    G4double doseRateError_improved_nGyPerH = doseRate_improved_nGyPerH * convergence / 100.;

    // ═══════════════════════════════════════════════════════════════
    // CALCUL DU DÉBIT DE DOSE PAR FLUENCE (Méthode 2)
    // Maintenant fKermaFluenceTotal contient E × L × μ_en/ρ × ρ (en keV)
    // Identique à la Méthode 1bis
    // ═══════════════════════════════════════════════════════════════
    G4double detectorArea_cm2 = M_PI * std::pow(fKermaRadius/cm, 2);

    G4double doseFluence_Gy = (fKermaFluenceTotal / fKermaMass) / gray;

    // Normalisation originale
    G4double doseRateFluence_GyPerS = doseFluence_Gy / simulatedTime_s;
    G4double doseRateFluence_nGyPerH = doseRateFluence_GyPerS * 3600.0 * 1.0e9;

    // Normalisation améliorée
    G4double doseRateFluence_improved_GyPerS = doseFluence_Gy / simulatedTime_improved_s;
    G4double doseRateFluence_improved_nGyPerH = doseRateFluence_improved_GyPerS * 3600.0 * 1.0e9;

    G4double convergenceFluence = (fKermaFluenceCount > 0) ?
    100.0 / std::sqrt((G4double)fKermaFluenceCount) : 0.;
    G4double doseRateFluenceError_nGyPerH = doseRateFluence_nGyPerH * convergenceFluence / 100.;
    G4double doseRateFluenceError_improved_nGyPerH = doseRateFluence_improved_nGyPerH * convergenceFluence / 100.;

    // ═══════════════════════════════════════════════════════════════
    // CALCUL DU DÉBIT DE DOSE PAR FORÇAGE (Méthode 1bis)
    // ═══════════════════════════════════════════════════════════════
    G4double doseForced_Gy = (fKermaForcedTotal / fKermaMass) / gray;

    // Normalisation originale
    G4double doseRateForced_GyPerS = doseForced_Gy / simulatedTime_s;
    G4double doseRateForced_nGyPerH = doseRateForced_GyPerS * 3600.0 * 1.0e9;
    
    // Normalisation améliorée
    G4double doseRateForced_improved_GyPerS = doseForced_Gy / simulatedTime_improved_s;
    G4double doseRateForced_improved_nGyPerH = doseRateForced_improved_GyPerS * 3600.0 * 1.0e9;

    G4double convergenceForced = (fKermaForcedCount > 0) ? 
                                  100.0 / std::sqrt((G4double)fKermaForcedCount) : 0.;
    G4double doseRateForcedError_nGyPerH = doseRateForced_nGyPerH * convergenceForced / 100.;

    // ═══════════════════════════════════════════════════════════════
    // FACTEUR DE CORRECTION GÉOMÉTRIQUE (v2)
    // ═══════════════════════════════════════════════════════════════
    // ═══════════════════════════════════════════════════════════════
    // Avec un cône de 7° (proche de θ_det = 6.34°), le facteur de
    // correction n'est plus nécessaire car tous les gammas traversent
    // le détecteur avec des cordes proches du diamètre.

    G4double meanEnergyPerGamma = (fKermaForcedCount > 0) ?
    (fKermaForcedTotal/keV) / (G4double)fKermaForcedCount : 0.;

    // Pour un cône de 7°, la corde moyenne est proche de 2r = 4 cm
    // Pas besoin de correction significative
    G4double f_geom = 1.0;

    // Débits de dose (pas de correction v2 nécessaire avec cône ajusté)
    G4double doseRate_v2_nGyPerH = doseRate_improved_nGyPerH;
    G4double doseRateForced_v2_nGyPerH = doseRateForced_improved_nGyPerH;
    G4double doseRateFluence_v2_nGyPerH = doseRateFluence_improved_nGyPerH;

    // ═══════════════════════════════════════════════════════════════
    // AFFICHAGE DU RÉSUMÉ
    // ═══════════════════════════════════════════════════════════════
    G4cout << "\n";
    G4cout << "╔═══════════════════════════════════════════════════════════════════╗\n";
    G4cout << "║                         RUN SUMMARY                               ║\n";
    G4cout << "║               DOSE DANS L'EAU (tissu mou)                         ║\n";
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  Number of events processed: " << nofEvents << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  PRIMARY GAMMA GENERATION STATISTICS:                             ║\n";
    G4cout << "║    Total gammas generated     : " << fTotalPrimariesGenerated << G4endl;
    G4cout << "║    Mean gammas per event      : " << meanGammasPerEvent << G4endl;
    G4cout << "║    Expected (theory)          : 1.924" << G4endl;
    G4cout << "║    Events with 0 gamma        : " << fTotalEventsWithZeroGamma
    << " (" << fractionZeroGamma << "%)" << G4endl;
    G4cout << "║    Expected P(N=0)            : ~11.7%" << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  TRANSMISSION STATISTICS:                                         ║\n";
    G4cout << "║    Gammas transmitted         : " << fTotalTransmitted
    << " (" << transmissionRate << "%)" << G4endl;
    G4cout << "║    Gammas absorbed            : " << fTotalAbsorbed
    << " (" << absorptionRate << "%)" << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  SOURCE PARAMETERS:                                               ║\n";
    G4cout << "║    Activity (4π)              : " << fActivity4pi << " Bq" << G4endl;
    G4cout << "║    Cone half-angle            : " << fConeAngle/deg << " deg" << G4endl;
    G4cout << "║    Solid angle fraction       : " << solidAngleFraction << G4endl;
    G4cout << "║    Activity in cone           : " << activityCone << " Bq" << G4endl;
    G4cout << "║    Simulated time (cone)            : " << simulatedTime_s << " s ("
           << simulatedTime_h << " h)" << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  NORMALISATION AMÉLIORÉE (basée sur angle solide détecteur) :     ║\n";
    G4cout << "║    Detector half-angle θ_det  : " << detectorTheta/deg << " deg" << G4endl;
    G4cout << "║    Detector solid angle       : " << detectorSolidAngle << G4endl;
    G4cout << "║    Activity to detector       : " << activityToDetector << " Bq" << G4endl;
    G4cout << "║    Simulated time (improved)  : " << simulatedTime_improved_s << " s ("
           << simulatedTime_improved_h << " h)" << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  CORRECTION GÉOMÉTRIQUE (v2) :                                    ║\n";
    G4cout << "║    Énergie moyenne/gamma      : " << meanEnergyPerGamma << " keV" << G4endl;
    G4cout << "║    Facteur de correction      : " << f_geom << G4endl;
    G4cout << "║    (f_geom = E_ref / E_sim, appliqué si cône > θ_det)             ║\n";
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  WATER DETECTOR (z = " << fKermaPosition/cm << " cm):             ║\n";
    G4cout << "║    Detector radius            : " << fKermaRadius/cm << " cm" << G4endl;
    G4cout << "║    Detector area (πr²)        : " << detectorArea_cm2 << " cm²" << G4endl;
    G4cout << "║    Detector mass              : " << fKermaMass/g << " g" << G4endl;
    G4cout << "║    Material                   : WATER (ρ = 1.0 g/cm³)" << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  *** MÉTHODE 1 : DÉPÔT D'ÉNERGIE (Monte Carlo) ***                ║\n";
    G4cout << "║    Total energy deposited     : " << fKermaTotalEnergy/keV << " keV" << G4endl;
    G4cout << "║    Events with deposit        : " << fKermaEventCount << G4endl;
    G4cout << "║    Dose rate                  : " << doseRate_nGyPerH << " nGy/h" << G4endl;
    G4cout << "║    Dose rate (improved)       : " << doseRate_improved_nGyPerH << " nGy/h" << G4endl;
    G4cout << "║    Statistical error          : ±" << doseRateError_nGyPerH << " nGy/h ("
    << convergence << "%)" << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  *** MÉTHODE 1bis : FORÇAGE D'INTERACTION ***                     ║\n";
    G4cout << "║    Gammas avec forçage        : " << fKermaForcedCount << G4endl;
    G4cout << "║    Énergie forcée totale      : " << fKermaForcedTotal/keV << " keV" << G4endl;
    G4cout << "║    Dose rate                  : " << doseRateForced_nGyPerH << " nGy/h" << G4endl;
    G4cout << "║    Dose rate (improved)       : " << doseRateForced_improved_nGyPerH << " nGy/h" << G4endl;
    G4cout << "║    Dose rate (v2 corrigé)     : " << doseRateForced_v2_nGyPerH << " nGy/h" << G4endl;
    G4cout << "║    Statistical error          : ±" << doseRateForcedError_nGyPerH << " nGy/h (" 
           << convergenceForced << "%)" << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  *** MÉTHODE 2 : FLUENCE × μ_en/ρ ***                             ║\n";
    G4cout << "║    Gammas traversant          : " << fKermaFluenceCount << G4endl;
    G4cout << "║    Σ(E × L × μ_en)            : " << fKermaFluenceTotal << " keV" << G4endl;
    G4cout << "║    Dose rate                  : " << doseRateFluence_nGyPerH << " nGy/h" << G4endl;
    G4cout << "║    Dose rate (improved)       : " << doseRateFluence_improved_nGyPerH << " nGy/h" << G4endl;
    G4cout << "║    Dose rate (v2 corrigé)     : " << doseRateFluence_v2_nGyPerH << " nGy/h" << G4endl;
    G4cout << "║    Statistical error          : ±" << doseRateFluenceError_nGyPerH << " nGy/h ("
    << convergenceFluence << "%)" << G4endl;
    G4cout << "╠═══════════════════════════════════════════════════════════════════╣\n";
    G4cout << "║  OUTPUT FILE: " << fOutputFileName << ".root" << G4endl;
    G4cout << "╚═══════════════════════════════════════════════════════════════════╝\n";
    G4cout << G4endl;
}
