# Code Corrigé - Cône 7° avec f_corr = f_cone

## Correction Apportée

### Erreur dans la version précédente

La version précédente utilisait un facteur de correction incorrect :

```cpp
// INCORRECT (version précédente)
G4double f_corr = f_det / f_cone;  // = 0.82 ❌
```

Cela donnait un débit corrigé de ~39,000 nGy/h au lieu de ~175 nGy/h.

### Correction appliquée

Le bon facteur de correction est simplement :

```cpp
// CORRECT (cette version)
G4double f_corr = f_cone;  // = Ω_cône / 4π = 0.00373 ✅
```

## Explication Physique

### Pourquoi f_corr = f_cone ?

Avec l'émission dans un cône :
- On **concentre** tous les gammas (qui iraient normalement sur 4π) dans un petit cône
- Le débit brut est donc **surestimé** d'un facteur `4π / Ω_cône = 1/f_cone`
- Pour retrouver le débit réel, il faut **multiplier par f_cone**

### Analogie

Imaginez une lampe torche :
- Si elle éclaire dans toutes les directions (4π), l'intensité lumineuse à un point donné est I₀
- Si on concentre toute la lumière dans un cône de 7°, l'intensité dans ce cône est ~268× plus forte
- Pour retrouver l'intensité "équivalente 4π", il faut diviser par 268 (= multiplier par f_cone)

## Résultats Attendus

Pour Eu-152, A = 44 kBq, d = 18 cm :

| Méthode | Débit Brut | × f_cone | Attendu |
|---------|------------|----------|---------|
| Méthode 1bis | ~48,000 nGy/h | **~179 nGy/h** | 174.8 nGy/h |

Écart attendu : **< 3%**

## Formules Récapitulatives

```
Temps simulé :     t = N_events / A_4π

Facteur correction : f_corr = Ω_cône / 4π = (1 - cos(θ_cône)) / 2

Débit réel :       Ḋ_réel = Ḋ_brut × f_cone
```

## Fichiers Modifiés

| Fichier | Modification |
|---------|--------------|
| RunAction.cc | f_corr = f_cone (au lieu de f_det/f_cone) |

## Avantages du Cône

| Aspect | Émission 4π | Émission Cône 7° |
|--------|-------------|------------------|
| Gammas dans détecteur (1M events) | ~5,900 | ~830,000 |
| Temps de calcul relatif | 1× | **~140× plus rapide** |
| Erreur statistique | ~1.3% | **~0.1%** |
