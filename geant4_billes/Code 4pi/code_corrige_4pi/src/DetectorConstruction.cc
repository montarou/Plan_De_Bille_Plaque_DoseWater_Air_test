#include "DetectorConstruction.hh"

#include "G4RunManager.hh"
#include "G4NistManager.hh"
#include "G4Box.hh"
#include "G4Orb.hh"
#include "G4Sphere.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4SystemOfUnits.hh"
#include "G4VisAttributes.hh"
#include "G4Colour.hh"
#include "G4UserLimits.hh"

DetectorConstruction::DetectorConstruction()
: G4VUserDetectorConstruction(),
  fDetecteurRP_log(nullptr),
  fPlaqueX(10.0*cm),      // Largeur en X : 10 cm
  fPlaqueY(10.0*cm),      // Largeur en Y : 10 cm
  fPlaqueZ(5.0*mm),       // Épaisseur en Z : 5 mm
  fPlaquePosZ(4.0*cm)     // Centre à z = 4 cm (même que GDML)
{ }

DetectorConstruction::~DetectorConstruction()
{ }

G4VPhysicalVolume* DetectorConstruction::Construct()
{
    G4NistManager* nist = G4NistManager::Instance();
    
    // =============================================================================
    // MATÉRIAUX
    // =============================================================================

    G4Material* air = nist->FindOrBuildMaterial("G4_AIR");
    G4Material* water = nist->FindOrBuildMaterial("G4_WATER");
    
    // Afficher les propriétés des matériaux
    G4cout << "\n=== Material Properties ===" << G4endl;
    G4cout << "Plaque material: Air" << G4endl;
    G4cout << "  Density = " << air->GetDensity()/(g/cm3) << " g/cm3" << G4endl;
    G4cout << "\nDetector material: Water (H2O)" << G4endl;
    G4cout << "  Density = " << water->GetDensity()/(g/cm3) << " g/cm3" << G4endl;
    G4cout << "===========================\n" << G4endl;

    // =============================================================================
    // WORLD (MONDE)
    // =============================================================================

    G4double world_size = 400*cm;
    G4Box* solidWorld = new G4Box("World", 
                                   world_size/2, 
                                   world_size/2, 
                                   world_size/2);
    
    G4LogicalVolume* logicWorld = new G4LogicalVolume(solidWorld, air, "World");
    
    G4VPhysicalVolume* physWorld = new G4PVPlacement(0,
                                G4ThreeVector(),
                                logicWorld,
                                "World",
                                0,
                                false,
                                0);

    logicWorld->SetVisAttributes(G4VisAttributes::GetInvisible());
    
    // ===================================================================
    // ENVELOPPE
    // ===================================================================
    G4Material* envelope_mat = nist->FindOrBuildMaterial("G4_AIR");

    G4Box* solidEnveloppe = new G4Box("Enveloppe", 40*cm, 40*cm, 40*cm);

    G4LogicalVolume* logicEnveloppe = new G4LogicalVolume(solidEnveloppe, envelope_mat, "Enveloppe");

    new G4PVPlacement(nullptr,
                      G4ThreeVector(),
                      logicEnveloppe,
                      "Enveloppe",
                      logicWorld,
                      false,
                      0,
                      true);

    G4VisAttributes* enveloppeVis = new G4VisAttributes(G4Colour(1.0, 1.0, 1.0, 0.1));
    enveloppeVis->SetVisibility(true);
    logicEnveloppe->SetVisAttributes(enveloppeVis);

    // ═══════════════════════════════════════════════════════════════════
    // PLAQUE D'AIR (remplace le volume GDML)
    // ═══════════════════════════════════════════════════════════════════
    // Dimensions : 10 cm × 10 cm × 5 mm
    // Centre : z = 4 cm (même position que le centre du volume GDML)
    // ═══════════════════════════════════════════════════════════════════

    G4Box* solidPlaque = new G4Box("PlaqueAir",
                                    fPlaqueX/2,    // demi-largeur X : 5 cm
                                    fPlaqueY/2,    // demi-largeur Y : 5 cm
                                    fPlaqueZ/2);   // demi-épaisseur Z : 2.5 mm

    G4LogicalVolume* logicPlaque = new G4LogicalVolume(solidPlaque,
                                                        air,
                                                        "PlaqueAirLog");

    // Position de la plaque : centre à z = 4 cm
    G4ThreeVector plaque_position = G4ThreeVector(0, 0, fPlaquePosZ);

    new G4PVPlacement(nullptr,
                      plaque_position,
                      logicPlaque,
                      "PlaqueAir",
                      logicEnveloppe,
                      false,
                      0,
                      true);

    // Attributs visuels pour la plaque (vert transparent pour l'air)
    G4VisAttributes* plaqueVis = new G4VisAttributes(G4Colour(0.0, 1.0, 0.0, 0.3));
    plaqueVis->SetForceSolid(true);
    logicPlaque->SetVisAttributes(plaqueVis);

    // Calcul des positions des faces de la plaque
    G4double plaque_front_z = fPlaquePosZ - fPlaqueZ/2;  // Face avant (côté source)
    G4double plaque_back_z = fPlaquePosZ + fPlaqueZ/2;   // Face arrière

    // =============================================================================
    // PLANS DE COMPTAGE (UPSTREAM ET DOWNSTREAM)
    // =============================================================================
    // Positionnés à 2 mm des faces de la plaque

    G4double detector_thickness = 2.0*mm;
    G4double detector_gap = 2.0*mm;  // Espace entre plaque et détecteur
    G4double detector_size = 12.0*cm;  // Légèrement plus grand que la plaque
    
    G4double upstream_detector_z = plaque_front_z - detector_gap - detector_thickness/2.0;
    G4double downstream_detector_z = plaque_back_z + detector_gap + detector_thickness/2.0;
    
    G4Box* solidDetector = new G4Box("Detector",
                                      detector_size/2.0,
                                      detector_size/2.0,
                                      detector_thickness/2.0);

    // ───────────────────────────────────────────────────────────────
    // UPSTREAM DETECTOR
    // ───────────────────────────────────────────────────────────────
    
    G4LogicalVolume* logicUpstreamDetector = new G4LogicalVolume(solidDetector, air, "UpstreamDetector");
    
    G4VisAttributes* upstreamVisAtt = new G4VisAttributes(G4Colour(0.0, 0.0, 1.0, 0.3));
    upstreamVisAtt->SetForceSolid(true);
    logicUpstreamDetector->SetVisAttributes(upstreamVisAtt);

    new G4PVPlacement(0,
                     G4ThreeVector(0., 0., upstream_detector_z),
                     logicUpstreamDetector,
                     "UpstreamDetector",
                     logicEnveloppe,
                     false,
                     0,
                     false);

    // ───────────────────────────────────────────────────────────────
    // DOWNSTREAM DETECTOR
    // ───────────────────────────────────────────────────────────────

    G4LogicalVolume* logicDownstreamDetector = new G4LogicalVolume(solidDetector, air, "DownstreamDetector");
    
    G4VisAttributes* downstreamVisAtt = new G4VisAttributes(G4Colour(1.0, 0.0, 0.0, 0.3));
    downstreamVisAtt->SetForceSolid(true);
    logicDownstreamDetector->SetVisAttributes(downstreamVisAtt);
    
    new G4PVPlacement(0,
                     G4ThreeVector(0., 0., downstream_detector_z),
                     logicDownstreamDetector,
                     "DownstreamDetector",
                     logicEnveloppe,
                     false,
                     0,
                     false);
    
    // =============================================================================
    // DÉTECTEUR DOSE (sphère d'EAU à z = 20 cm)
    // =============================================================================

    G4double dose_position_z = 20.0*cm;
    G4double dose_radius = 2.0*cm;

    G4Orb* doseDetector_solid = new G4Orb("DoseDetector", dose_radius);

    G4LogicalVolume* doseDetector_log = new G4LogicalVolume(
        doseDetector_solid,
        water,
        "DoseDetectorLog");

    // User Limits : steps courts dans le détecteur
    G4double maxStep = 0.1*mm;
    G4UserLimits* doseLimits = new G4UserLimits(maxStep);
    doseDetector_log->SetUserLimits(doseLimits);

    // Attributs visuels (bleu pour l'eau)
    G4VisAttributes* doseVis = new G4VisAttributes(G4Colour(0.0, 0.5, 1.0, 0.5));
    doseVis->SetForceSolid(true);
    doseDetector_log->SetVisAttributes(doseVis);

    G4ThreeVector dose_position = G4ThreeVector(0, 0, dose_position_z);

    new G4PVPlacement(
            0,
            dose_position,
            doseDetector_log,
            "DoseDetector",
            logicEnveloppe,
            false,
            0,
            true);

    // Calculs pour l'affichage
    G4double dose_volume = (4.0/3.0) * M_PI * std::pow(dose_radius, 3);
    G4double water_density = water->GetDensity();
    G4double dose_mass = dose_volume * water_density;

    G4double plaque_volume = fPlaqueX * fPlaqueY * fPlaqueZ;
    G4double air_density = air->GetDensity();
    G4double plaque_mass = plaque_volume * air_density;

    // =============================================================================
    // AFFICHAGE RÉCAPITULATIF
    // =============================================================================

    G4cout << "\n╔═════════════════════════════════════════════════════════════╗" << G4endl;
    G4cout << "║      PROGRAMME : MESURE DE DOSE DANS L'EAU                   ║" << G4endl;
    G4cout << "║      (Version avec plaque d'air)                             ║" << G4endl;
    G4cout << "╠═════════════════════════════════════════════════════════════╣" << G4endl;
    G4cout << "║                                                              ║" << G4endl;
    G4cout << "║ PLAQUE D'AIR :                                               ║" << G4endl;
    G4cout << "║ • Dimensions    : " << fPlaqueX/cm << " × " << fPlaqueY/cm << " × " << fPlaqueZ/mm << " mm (X×Y×Z)  ║" << G4endl;
    G4cout << "║ • Position (centre) : z = " << fPlaquePosZ/cm << " cm                        ║" << G4endl;
    G4cout << "║ • Face avant    : z = " << plaque_front_z/cm << " cm                          ║" << G4endl;
    G4cout << "║ • Face arrière  : z = " << plaque_back_z/cm << " cm                          ║" << G4endl;
    G4cout << "║ • Volume        : " << plaque_volume/cm3 << " cm³                            ║" << G4endl;
    G4cout << "║ • Masse         : " << plaque_mass/g << " g                         ║" << G4endl;
    G4cout << "║                                                              ║" << G4endl;
    G4cout << "╟──────────────────────────────────────────────────────────────╢" << G4endl;
    G4cout << "║ PLANS DE COMPTAGE :                                          ║" << G4endl;
    G4cout << "║ • Upstream      : z = " << upstream_detector_z/cm << " cm                       ║" << G4endl;
    G4cout << "║ • Downstream    : z = " << downstream_detector_z/cm << " cm                       ║" << G4endl;
    G4cout << "║                                                              ║" << G4endl;
    G4cout << "╟──────────────────────────────────────────────────────────────╢" << G4endl;
    G4cout << "║ DÉTECTEUR DOSE DANS L'EAU (tissu mou) :                      ║" << G4endl;
    G4cout << "║ • Position      : z = " << dose_position_z/cm << " cm                          ║" << G4endl;
    G4cout << "║ • Géométrie     : Sphère d'EAU                               ║" << G4endl;
    G4cout << "║ • Rayon         : " << dose_radius/cm << " cm                                ║" << G4endl;
    G4cout << "║ • Volume        : " << dose_volume/cm3 << " cm³                          ║" << G4endl;
    G4cout << "║ • Densité       : " << water_density/(g/cm3) << " g/cm³                            ║" << G4endl;
    G4cout << "║ • Masse         : " << dose_mass/g << " g                            ║" << G4endl;
    G4cout << "║                                                              ║" << G4endl;
    G4cout << "╚═════════════════════════════════════════════════════════════╝\n" << G4endl;

    return physWorld;
}
