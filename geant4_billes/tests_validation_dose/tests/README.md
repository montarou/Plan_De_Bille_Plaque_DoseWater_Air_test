# Tests de Validation pour la Simulation de Dose Geant4

## Structure des Tests

Chaque dossier de test contient **tous les fichiers nécessaires** :
- `PrimaryGeneratorAction.cc`
- `RunAction.cc`
- `EventAction.cc`
- `SteppingAction.cc`

Il suffit de copier les 4 fichiers du test choisi dans votre dossier `src/`.

## Objectif
Identifier la source de l'écart entre les simulations (178-320 nGy/h) et la valeur théorique (~150 nGy/h).

## Configuration de Référence
- Source : Eu-152, 44 kBq
- Distance source-détecteur : D = 18 cm
- Détecteur : Sphère d'eau, R = 2 cm, masse = 33.5 g
- Valeur théorique attendue : ~150 nGy/h

---

## Test 1 : Source Mono-énergétique 662 keV (4π)

### Objectif
Valider le calcul de kerma avec une source simple (type Cs-137).

### Fichiers à remplacer
- `PrimaryGeneratorAction.cc` → depuis `test1_mono662keV/`
- `RunAction.cc` → depuis `test1_mono662keV/`

### Résultat attendu
~100 nGy/h (basé sur Γ(Cs-137) = 0.0761 µGy·m²/(MBq·h))

### Interprétation
- Si ~100 nGy/h → Le calcul de kerma de base est correct
- Si très différent → Problème dans le calcul (μ_en/ρ ou longueur de corde)

---

## Test 2 : Spectre Eu-152 en Émission Isotrope (4π)

### Objectif
Valider la normalisation temporelle avec le spectre complet.

### Fichiers à remplacer
- `PrimaryGeneratorAction.cc` → depuis `test2_Eu152_4pi/`
- `RunAction.cc` → depuis `test2_Eu152_4pi/`

### Résultat attendu
~150 nGy/h

### Interprétation
- Si ~150 nGy/h → La normalisation 4π est correcte
- Si différent → Problème dans le spectre ou les coefficients

---

## Test 3 : Debug de la Longueur de Corde

### Objectif
Vérifier que le calcul géométrique de la corde dans la sphère est correct.

### Fichiers à remplacer
- `SteppingAction.cc` → depuis `test3_debug_corde/`

### Valeurs attendues
- Corde moyenne : 4R/3 ≈ 2.67 cm
- Corde maximale : 2R = 4 cm

### Interprétation
- Si corde moyenne ~2.67 cm → Calcul géométrique correct
- Si très différent → Erreur dans le calcul d'intersection rayon-sphère

---

## Modification RunAction : Comparaison des 3 Normalisations

### Objectif
Comparer directement les 3 méthodes de normalisation pour identifier la meilleure.

### Fichier à remplacer
- `RunAction.cc` → depuis `modifications_RunAction/`

### Normalisations comparées
1. **4π** : t = N_events / A_4π
2. **Cône** : t = N_events / A_cône
3. **Improved** : t = N_gammas_det / (A_det × n̄_γ)

### Interprétation
La normalisation donnant l'écart le plus faible avec la théorie est la plus correcte.

---

## Procédure d'Exécution

```bash
# 1. Sauvegarder les fichiers originaux
cp src/PrimaryGeneratorAction.cc src/PrimaryGeneratorAction.cc.backup
cp src/RunAction.cc src/RunAction.cc.backup
cp src/EventAction.cc src/EventAction.cc.backup
cp src/SteppingAction.cc src/SteppingAction.cc.backup

# 2. Copier TOUS les fichiers du test voulu (exemple: test1)
cp test1_mono662keV/*.cc src/

# 3. Recompiler
make clean
make -j4

# 4. Exécuter
./dose_water run_test.mac > output.log 2>&1

# 5. Vérifier les résultats
cat output.log | grep -A30 "RÉSULTATS"

# 6. Restaurer les fichiers originaux
cp src/*.backup src/
# ou renommer manuellement
```

---

## Fichier run_test.mac (pour tests rapides)

```
/run/initialize
/run/verbose 0
/event/verbose 0
/tracking/verbose 0
/run/beamOn 1000000
```

---

## Ordre Recommandé des Tests

1. **Test 2** (Eu-152, 4π) → Vérifier si résultat ≈ 150 nGy/h
2. **Test 1** (mono 662 keV, 4π) → Valider le calcul de kerma isolément
3. **Test 3** (debug corde) → Vérifier la géométrie si écarts importants
4. **Modification RunAction** → Comparer les normalisations avec vos données actuelles

---

## Résultats Attendus

| Test | Résultat attendu | Si différent |
|------|------------------|--------------|
| Test 1 (662 keV, 4π) | ~100 nGy/h | Problème calcul kerma |
| Test 2 (Eu-152, 4π) | ~150 nGy/h | Problème spectre/normalisation |
| Test 3 (corde) | L̄ ≈ 2.67 cm | Problème géométrie |

---

## Contact
En cas de questions sur l'interprétation des résultats, analyser :
1. Le temps simulé affiché
2. Le nombre de gammas dans le détecteur
3. L'énergie totale déposée
4. La comparaison avec les valeurs théoriques
