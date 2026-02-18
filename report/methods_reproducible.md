# Méthodologie reproductible — Principes FAIR

## Conformité aux principes FAIR

Ce projet applique les principes **FAIR** (Findable, Accessible, Interoperable, Reusable) :

### Findable (Trouvable)
- Dépôt GitHub avec README structuré et table des matières
- DOI attribuable via Zenodo à la publication
- Métadonnées descriptives dans le README (sites, dates, espèces)

### Accessible (Accessible)
- Données brutes en CSV (format ouvert, lisible par tout logiciel)
- Code en Python/Jupyter (open source)
- Licence CC-BY 4.0 explicite

### Interoperable (Interopérable)
- Format CSV avec séparateur standard (virgule ou point-virgule)
- Encodage des coordonnées en degrés décimaux (WGS84)
- Nomenclature taxonomique conforme à FishBase/WoRMS
- Code compatible Python 3.10+

### Reusable (Réutilisable)
- Graine aléatoire fixée (`np.random.seed(42)`)
- Toutes les dépendances listées dans `requirements.txt`
- Notebook exécutable de bout en bout sans intervention manuelle
- Résultats intermédiaires exportés en CSV

---

## Description des calculs

### Section 04 — Effort d'échantillonnage

**Calcul 1 : Tableau croisé site × année**
- Méthode : `pandas.groupby().size().unstack()`
- Entrée : `banyuls_metadatas.csv` (colonnes `site`, `date`)
- Sortie : matrice 11 sites × 8 années

**Calcul 2 : Raréfaction globale**
- Méthode : 50 permutations aléatoires de l'ordre des filtres, accumulation cumulée
- Formule : pour chaque permutation π, S(k) = |{espèces détectées dans les k premiers filtres de π}|
- IC 90% : percentiles 5% et 95% sur les 50 permutations
- Entrée : `banyuls_presence.csv`

**Calcul 3 : Raréfaction par site**
- Même méthode que le calcul 2, appliquée indépendamment à chaque site
- 50 permutations par site

**Calcul 4 : Estimateur Chao2**
- Formule : S_max = S_obs + Q₁(Q₁ − 1) / (2(Q₂ + 1))
- Q₁ = nombre d'espèces singletons (détectées dans 1 seul filtre du site)
- Q₂ = nombre d'espèces doubletons (détectées dans exactement 2 filtres)
- Référence : Chao, A. (1987). Biometrics, 43, 783–791.

**Calcul 5 : Modèle de Lomolino**
- Formule : S(n) = S_max / (1 + b^(c − n))
- S_max contraint par l'estimateur Chao2 (calcul 4)
- Paramètres b et c ajustés par moindres carrés (`scipy.optimize.curve_fit`)
- Projection étendue à n = 50 filtres
- Référence : Lomolino, M.V. (2000). Journal of Biogeography, 27(1), 17–26.

### Section 05 — Richesse spécifique

**Calcul 6 : Richesse par filtre**
- R(i) = Σⱼ P(i,j) où P est la matrice de présence/absence

**Calcul 7 : Fréquence d'occurrence**
- F(j) = Σᵢ P(i,j) / N_filtres × 100

**Calcul 8 : Robustesse (réplicats)**
- Rep_moy(j) = moyenne des réplicats quand l'espèce j est détectée
- Signal faible si Rep_moy ≤ 1.5

**Calcul 9 : Profil de séquences**
- Somme des séquences par site à partir de `banyuls_nb_sequences.csv`

### Section 07 — Patrimoine

**Calcul 10 : Espèces IUCN**
- Comptage à partir de l'indicateur `RedList` dans `banyuls_ind.csv`

**Calcul 11 : Élasmobranches**
- Liste des 12 espèces d'élasmobranches dans le jeu de données
- Robustesse : réplicats moyens, max, séquences moyennes

### Section 09 — Indicateurs

**Calcul 12 : Moyennes par site**
- 9 indicateurs : R, Elasmo, DeBRa, TopPred, LRFI, Commercial, Vulner, Clim_vuln, RedList
- DeBRa référence : Sanchez et al. (2022), DOI: 10.1016/j.ecolind.2022.108966

**Calcul 13 : Normalisation 0–1**
- Pour chaque indicateur : (valeur − min) / (max − min)

### Section 10 — Variations spatiales

**Calcul 14 : Indice de Jaccard**
- J(A, B) = |A ∩ B| / |A ∪ B|
- Calculé pour les 45 paires de sites (matrice symétrique 10×10)

**Calcul 15 : Dissimilarité**
- D(A, B) = 1 − J(A, B)

**Calcul 16 : Nestedness ratio**
- Ratio = espèces partagées avec Banyuls / espèces totales du site
- Calculé pour chaque site vs Banyuls (site le plus riche)

**Calcul 17 : Noyau ubiquiste**
- Intersection des ensembles d'espèces de tous les sites

**Calcul 18 : PCoA**
- Transformation de Gower : B = −½ H D² H
- H = I − (1/n)·11ᵀ (matrice de centrage)
- Décomposition en valeurs propres de B
- Projection sur les 2 premiers axes
- Variance expliquée : |λᵢ| / Σ|λⱼ| × 100

**Calcul 19 : Kruskal-Wallis réserve vs non-réserve**
- Groupes : Réserve (Banyuls, Punta, Cerbère) vs Non-réserve (Port-Vendres, Argelès)
- Restriction : sites rocheux comparables uniquement
- Exclusion : filtres prélevés pendant le confinement COVID (mai 2020)
- Indicateurs testés : R, Elasmo, TopPred, DeBRa, Commercial
- Seuil de significativité : α = 0.05

**Calcul 20 : Kruskal-Wallis COVID**
- Sites : Banyuls, Punta de l'Ocell, Cerbère uniquement
- 3 groupes : Avant (2018–2019), Pendant (mai 2020 lockdown), Après (2021–2025)
- Indicateurs testés : R, Elasmo, TopPred, Commercial

**Calcul 21 : Mann-Whitney post-hoc**
- Comparaison pendant vs après COVID
- Test bilatéral (`alternative='two-sided'`)
