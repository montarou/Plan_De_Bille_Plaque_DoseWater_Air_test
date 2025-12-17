# Code Corrigé - Émission Isotrope (4π)

## Modifications Effectuées

### 1. PrimaryGeneratorAction.cc

**Avant (code original):**
```cpp
fConeAngle(7.0 * deg),  // Cône de 7°
```

**Après (corrigé):**
```cpp
fConeAngle(180.0 * deg),   // 180° = émission isotrope 4π
```

La fonction `GenerateDirectionInCone()` a été modifiée pour générer une direction isotrope :
```cpp
G4double cosTheta = 2.0 * G4UniformRand() - 1.0;  // Uniforme sur [-1, 1]
theta = std::acos(cosTheta);
phi = G4UniformRand() * 2.0 * M_PI;
```

### 2. RunAction.cc

**Avant (code original):**
```cpp
// Normalisation basée sur le cône (INCORRECTE)
G4double solidAngleFraction = (1.0 - std::cos(fConeAngle)) / 2.0;
G4double activityCone = fActivity4pi * solidAngleFraction;
G4double simulatedTime_s = (G4double)nofEvents / activityCone;
```

**Après (corrigé):**
```cpp
// Normalisation 4π (CORRECTE)
// 1 événement = 1 désintégration, quelle que soit la direction d'émission
G4double simulatedTime_s = (G4double)nofEvents / fActivity4pi;
```

## Explication Physique

### Pourquoi la normalisation `t = N / A_cône` était incorrecte ?

1 événement Geant4 = 1 désintégration du noyau Eu-152

Le nombre de désintégrations ne dépend PAS de la direction d'émission des gammas.
Donc le temps simulé doit toujours être :

    t_sim = N_events / A_4π

où A_4π = 44000 Bq est l'activité totale de la source.

### Temps de Calcul

Avec l'émission 4π, seulement ~0.3% des gammas touchent le détecteur.
Pour obtenir une bonne statistique (~5000 gammas dans le détecteur),
il faut environ 850k événements, soit ~14 minutes de calcul.

## Résultats Attendus

Pour la configuration :
- Source Eu-152, A = 44 kBq
- Distance source-détecteur = 18 cm
- Détecteur sphérique eau, R = 2 cm

**Débit de dose attendu : ~174 nGy/h**

(Validé par les tests de validation avec écart < 4% par rapport à la théorie)

## Fichiers Modifiés

| Fichier | Modification |
|---------|--------------|
| PrimaryGeneratorAction.cc | Émission isotrope 4π |
| PrimaryGeneratorAction.hh | Commentaires mis à jour |
| RunAction.cc | Normalisation t = N / A_4π |
| RunAction.hh | Commentaires mis à jour |

## Fichiers Inchangés

- PhysicsList.cc/.hh
- SteppingAction.cc/.hh
- EventAction.cc/.hh
- ActionInitialization.cc/.hh
- DetectorConstruction.cc/.hh

## Utilisation

Remplacez les fichiers PrimaryGeneratorAction.cc/hh et RunAction.cc/hh
dans votre projet par les versions corrigées.

Les autres fichiers peuvent rester inchangés.
