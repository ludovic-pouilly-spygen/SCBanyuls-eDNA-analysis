# SCBanyuls-eDNA-analysis

## Analyse reproductible de l'ichtyodiversité par ADN environnemental — Golfe du Lion

[![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

### Description

Ce dépôt contient le code source et les données permettant de reproduire l'ensemble des analyses
statistiques du rapport *Suivi de l'ichtyofaune par ADN environnemental dans le Golfe du Lion*,
couvrant la Réserve Naturelle Marine de Cerbère-Banyuls et sa zone périphérique (2018–2025).

**181 filtres · 153 espèces · 10 sites · 8 années**

### Structure du projet

```
SCBanyuls-eDNA-analysis/
├── README.md                         ← Ce fichier
├── LICENSE                           ← CC-BY 4.0
├── requirements.txt                  ← Dépendances Python
├── data/                             ← Données sources (5 fichiers CSV)
│   ├── banyuls_presence.csv          ← Matrice présence/absence (181 × 153)
│   ├── banyuls_nb_replica.csv        ← Nombre de réplicats par espèce/filtre
│   ├── banyuls_nb_sequences.csv      ← Nombre de séquences par espèce/filtre
│   ├── banyuls_metadatas.csv         ← Métadonnées des filtres (site, date, GPS, etc.)
│   └── banyuls_ind.csv               ← Indicateurs écologiques par filtre
├── notebooks/
│   └── SCBanyuls_analyses.ipynb      ← Notebook Jupyter (21 analyses)
├── results/
│   ├── figures/                      ← Figures PNG (générées par le notebook)
│   └── tables/                       ← Tables CSV (générées par le notebook)
└── report/
    └── methods_reproducible.md       ← Description méthodologique FAIR
```

### Analyses reproduites (21 calculs)

| # | Section | Analyse | Méthode |
|---|---------|---------|---------|
| 1 | 04 | Effort site × année | Tableau croisé |
| 2 | 04 | Raréfaction globale | 50 permutations, IC 90% |
| 3 | 04 | Raréfaction par site | 50 permutations par site |
| 4 | 04 | Estimateur Chao2 | Singletons/doubletons |
| 5 | 04 | Modèle de Lomolino | Curve fitting, Smax contraint |
| 6 | 05 | Richesse par filtre | Somme des présences |
| 7 | 05 | Fréquence d'occurrence | Nb filtres positifs / total |
| 8 | 05 | Robustesse (réplicats) | Moyenne des réplicats |
| 9 | 05 | Séquences par site | Somme par site |
| 10 | 07 | Espèces IUCN | Comptage par catégorie |
| 11 | 07 | Élasmobranches | Robustesse du signal |
| 12 | 09 | Indicateurs par site | Moyennes de 9 indicateurs |
| 13 | 09 | Normalisation 0–1 | Pour carte hotspots |
| 14 | 10 | Jaccard inter-sites | 45 paires |
| 15 | 10 | Matrice dissimilarité | 1 − Jaccard |
| 16 | 10 | Nestedness ratio | vs Banyuls |
| 17 | 10 | Noyau ubiquiste | Intersection 10 sites |
| 18 | 10 | PCoA | Double-centrage + eigen |
| 19 | 10 | Kruskal-Wallis réserve | Rocheux comparables, hors COVID |
| 20 | 10 | Kruskal-Wallis COVID | 3 périodes, sites réserve |
| 21 | 10 | Mann-Whitney post-hoc | Pendant vs après COVID |

### Installation et exécution

#### Option 1 — avec `uv` (recommandé, aucune configuration)

[`uv`](https://docs.astral.sh/uv/) gère automatiquement Python, les dépendances et l'environnement virtuel.

```bash
# Installer uv (une seule fois)
# macOS / Linux
curl -LsSf https://astral.sh/uv/install.sh | sh
source $HOME/.local/bin/env

# Windows (PowerShell)
powershell -ExecutionPolicy ByPass -c "irm https://astral.sh/uv/install.ps1 | iex"

# Cloner et lancer
git clone https://github.com/ludovic-pouilly-spygen/SCBanyuls-eDNA-analysis.git
cd SCBanyuls-eDNA-analysis
uv run --with jupyter --with pandas --with numpy --with scipy --with matplotlib \
    jupyter notebook notebooks/SCBanyuls_analyses.ipynb
```

Dans Jupyter, cliquer sur **Kernel → Restart & Run All** pour exécuter les 32 cellules.

#### Option 2 — avec pip (environnement classique)

```bash
git clone https://github.com/ludovic-pouilly-spygen/SCBanyuls-eDNA-analysis.git
cd SCBanyuls-eDNA-analysis

# Créer un environnement virtuel (recommandé)
python3 -m venv .venv
source .venv/bin/activate        # macOS/Linux
# .venv\Scripts\activate         # Windows

pip install -r requirements.txt
jupyter notebook notebooks/SCBanyuls_analyses.ipynb
```

#### Option 3 — avec conda/mamba

```bash
git clone https://github.com/ludovic-pouilly-spygen/SCBanyuls-eDNA-analysis.git
cd SCBanyuls-eDNA-analysis
conda create -n scbanyuls python=3.11 pandas numpy scipy matplotlib jupyter -y
conda activate scbanyuls
jupyter notebook notebooks/SCBanyuls_analyses.ipynb
```

> **Note** : le notebook détecte automatiquement son répertoire de travail. Aucune configuration supplémentaire n'est nécessaire.

#### Résultats générés

Après exécution, les résultats sont dans `results/` :
- `results/figures/` — 7 figures PNG (150 dpi)
- `results/tables/` — 7 tables CSV

### Reproductibilité

- **Graine aléatoire** : `np.random.seed(42)` pour toutes les permutations
- **Versions testées** : Python 3.10+, pandas 2.x, numpy 1.24+, scipy 1.10+, matplotlib 3.7+

### Références

- Sanchez, C. et al. (2022). DeBRa: a new eDNA-based index. *Ecological Indicators*, 141, 108966. [DOI](https://doi.org/10.1016/j.ecolind.2022.108966)
- Lomolino, M.V. (2000). Ecology's most general, yet protean pattern. *Journal of Biogeography*, 27(1), 17–26.
- Chao, A. (1987). Estimating the population size for capture-recapture data with unequal catchability. *Biometrics*, 43, 783–791.

### Citation

```
SPYGEN (2025). Analyse reproductible de l'ichtyodiversité par ADNe — Golfe du Lion,
Réserve Naturelle Marine de Cerbère-Banyuls (2018–2025). https://github.com/ludovic-pouilly-spygen/SCBanyuls-eDNA-analysis
```

### Licence

Ce travail est distribué sous licence [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/).
