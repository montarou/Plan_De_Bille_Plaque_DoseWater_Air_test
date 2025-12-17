# Code Corrigé - Cône 7° avec Normalisation Correcte

## Principe de la Correction

### Problème du code original

Le code original utilisait une normalisation incorrecte :
```cpp
// INCORRECT (code original)
G4double solidAngleFraction = (1.0 - std::cos(fConeAngle)) / 2.0;
G4double activityCone = fActivity4pi * solidAngleFraction;
G4double simulatedTime_s = (G4double)nofEvents / activityCone;
```

Cette formule suppose implicitement que les désintégrations sont "filtrées" par direction,
ce qui est physiquement incorrect.

### Correction appliquée

**1 événement Geant4 = 1 désintégration** (quelle que soit la direction d'émission)

Donc le temps simulé est TOUJOURS :
```cpp
// CORRECT
G4double simulatedTime_s = (G4double)nofEvents / fActivity4pi;
```

### Correction géométrique

Avec l'émission dans un cône, les gammas sont concentrés vers le détecteur.
Pour obtenir le débit de dose RÉEL (comme si l'émission était isotrope),
il faut appliquer un facteur de correction :

```
f_corr = Ω_det / Ω_cône
```

où :
- `Ω_det` = angle solide du détecteur vu depuis la source
- `Ω_cône` = angle solide du cône d'émission

Pour notre géométrie (d = 18 cm, R = 2 cm, θ_cône = 7°) :
- θ_det = arctan(2/18) = 6.34°
- Ω_det/4π = 0.306%
- Ω_cône/4π = 0.373%
- **f_corr = 0.306 / 0.373 = 0.82**

Le débit réel est donc :
```
Ḋ_réel = Ḋ_brut × f_corr = Ḋ_brut × 0.82
```

## Modifications Effectuées

### PrimaryGeneratorAction.cc

**Inchangé** par rapport à l'original :
- Émission dans un cône de 7°
- Spectre Eu-152 identique

### RunAction.cc

**Normalisation temporelle corrigée** :
```cpp
// Temps simulé = N_events / A_4π (TOUJOURS)
G4double simulatedTime_s = (G4double)nofEvents / fActivity4pi;
```

**Correction géométrique ajoutée** :
```cpp
// Facteurs géométriques
G4double f_cone = (1.0 - std::cos(fConeAngle)) / 2.0;
G4double f_det = (1.0 - std::cos(detectorTheta)) / 2.0;
G4double f_corr = f_det / f_cone;

// Débit corrigé
G4double doseRate_corrige = doseRate_brut * f_corr;
```

## Avantage du Cône vs 4π

| Aspect | Émission 4π | Émission Cône 7° |
|--------|-------------|------------------|
| Temps de calcul | ~14 min pour 5k gammas | ~3 sec pour 5k gammas |
| Complexité | Simple | Nécessite correction |
| Facteur accélération | 1× | **~270×** |

## Résultat Attendu

Pour Eu-152, A = 44 kBq, d = 18 cm :

| Valeur | Débit (nGy/h) |
|--------|---------------|
| Théorique (Γ) | ~150 |
| Test validé (4π) | 174 ± 2 |
| Cône 7° corrigé | ~174 (attendu) |

## Fichiers Modifiés

| Fichier | Modification |
|---------|--------------|
| RunAction.cc | Normalisation t = N/A_4π + correction f_corr |
| RunAction.hh | Commentaires mis à jour |

## Fichiers Inchangés

- PrimaryGeneratorAction.cc/.hh (émission cône 7° comme l'original)
- PhysicsList.cc/.hh
- SteppingAction.cc/.hh
- EventAction.cc/.hh
- ActionInitialization.cc/.hh
- DetectorConstruction.cc/.hh

## Utilisation

Remplacez uniquement `RunAction.cc` et `RunAction.hh` dans votre projet.
Les autres fichiers peuvent rester identiques à l'original.
