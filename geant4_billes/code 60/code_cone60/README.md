# Code Geant4 - Émission dans un Cône de 60°

## Configuration

- **Angle du cône** : 60° (demi-angle au sommet)
- **Source** : Eu-152, A = 44 kBq
- **Distance source-détecteur** : 18 cm
- **Détecteur** : Sphère d'eau, R = 2 cm

## Facteur de Correction

Pour un cône de 60° :

```
f_cone = (1 - cos(60°)) / 2 = (1 - 0.5) / 2 = 0.25
```

**Le facteur de correction est f_corr = 0.25**

## Formules

```
Temps simulé :     t = N_events / A_4π

Facteur correction : f_corr = Ω_cône / 4π = 0.25

Débit réel :       Ḋ_réel = Ḋ_brut × 0.25
```

## Comparaison des Configurations

| Configuration | f_cone | Accélération vs 4π | Gammas dans détecteur (1M events) |
|---------------|--------|--------------------|------------------------------------|
| 4π (isotrope) | 1.0    | 1×                 | ~5,900                             |
| Cône 60°      | 0.25   | **4×**             | ~23,500                            |
| Cône 7°       | 0.00373| **268×**           | ~830,000                           |

## Avantages du Cône 60°

1. **Plus rapide que 4π** : 4× plus de gammas dans le détecteur
2. **Moins de biais** que le cône 7° : le cône est beaucoup plus large que le détecteur
3. **Compromis raisonnable** entre efficacité et réalisme

## Résultats Attendus

Pour 1M événements :

| Méthode | Débit Brut | × 0.25 | Attendu |
|---------|------------|--------|---------|
| Méthode 1bis | ~700 nGy/h | **~175 nGy/h** | 174.8 nGy/h |

## Fichiers Modifiés par Rapport au Code Original

| Fichier | Modification |
|---------|--------------|
| PrimaryGeneratorAction.cc | fConeAngle = 60° |
| RunAction.cc | f_corr = f_cone = 0.25 |

## Explication Physique

Avec un cône de 60° :
- On concentre les gammas 4π dans 25% de l'angle solide total
- Le débit brut est donc surestimé d'un facteur 4
- Pour retrouver le débit réel : multiplier par 0.25
