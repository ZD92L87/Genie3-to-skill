# GENIE3 + ARBORETO Skill

A Codex skill for **gene regulatory network inference** from expression data using tree-based ensemble methods.

This skill packages two complementary implementations of the same core algorithm into one cohesive agentic workflow:

- **GENIE3 (R/Bioconductor)** — the original R package with a C backend
- **Arboreto (Python)** — a scalable Python framework using scikit-learn and Dask

---

## What is GENIE3?

GENIE3 (**GEne Network Inference with Ensemble of trees**) is a gene regulatory network (GRN) inference algorithm originally published by Huynh-Thu et al. in 2010.

**Source code:**

| Component | Repository | License |
|-----------|-----------|---------|
| GENIE3 (R package) | [aertslab/GENIE3](https://github.com/aertslab/GENIE3) | GPL >= 2 |
| Arboreto (Python) | [aertslab/arboreto](https://github.com/aertslab/arboreto) | BSD 3-Clause |
| GENIE3 on Bioconductor | [bioconductor.org/packages/GENIE3](https://bioconductor.org/packages/GENIE3) | GPL >= 2 |

**Original paper:** Huynh-Thu VA, Irrthum A, Wehenkel L, Geurts P (2010). *Inferring regulatory networks from expression data using tree-based methods.* PLoS ONE, 5(9), e12776.

### How the Algorithm Works

For each target gene *,t*, GENIE3 trains an ensemble of regression trees that predict the target expression from the expression of all candidate regulator genes. The variable importance scores from the ensemble become the edge weights in the inferred network:

```
For each target gene t:
  1. X = expression matrix of all candidate regulators (samples x regulators)
  2. y = expression profile of target t (samples x 1)
  3. Train a tree ensemble: Random Forest, Extra-Trees, or Gradient Boosting on (X, y)
  4. Extract feature_importances_ from the trained model
  5. Normalize so importances sum to 1.0

Output: adjacency matrix W[i,j] = importance of regulator i -> target j
```

---

## Skill Composition

This skill lives in a single file that the Codex agent reads at runtime. It is installed at `~/.codex/skills/genie3/SKILL.md`.

### Repository Structure

```
genie3-skill/
âââ SKILL.md        # Core skill instructions for the Codex agent (12 KB)
âââ README.md       # This file
âââ LICENSE          # GNU General Public License v2.0
âââ .gitignore
```

### What the SKILL.md Contains

The skill document covers four major areas:

| Section | Content |
|---------|---------|
| **Algorithm Overview** | Explanation of the tree-based ensemble method used by both implementations, with architectural comparisons |
| **Quick Start** | Minimal working examples for both R and Python |
| **Key Parameters** | Full parameter tables for GENIE3() in R and genie3()/grnboost2()/diy() in Python, including default regressor configurations |
| **Input/Output** | Data format specifications for both implementations (orientation, accepted types, output structure) |
| **Usage Examples** | Nine detailed examples covering Basic R, Basic Python, GRNBoost2, DIY mode, Extra-Trees, per-target regulators, Dask cluster, AnnData integration, and sparse matrices |
| **Best Practices** | Implementation selection guide, parameter tuning advice, reproducibility tips, downstream analysis workflow |
| **Architecture Reference** | File-level breakdown of both the GENIE3 R package and the arboreto Python package with key architectural differences |
| **Limitations** | Caveats about correlation vs. causation, hub gene bias, sample size, time-series, scRNA-seq, and arboreto-specific notes |
| **Related Methods** | GRNBoost2, dynGENIE3, pySCENIC, Extra-Trees, Random Forests |

---

## Dependencies

### R Dependencies (GENIE3 original)

| Package | Version | Source | Purpose |
|---------|---------|--------|---------|
| R | >= 4.0 | [CRAN](https://cran.r-project.org) | Runtime |
| GENIE3 | >= 1.17 | [Bioconductor](https://bioconductor.org/packages/GENIE3) | Core algorithm (R + C compiled code) |
| doParallel | any | CRAN | Parallel backend for multi-core execution |
| foreach | any | CRAN | Parallel loop construct |
| doRNG | any | CRAN | Reproducible random numbers in parallel |
| reshape2 | any | CRAN | Data reshaping (melt for getLinkList) |
| dplyr | any | CRAN | Data manipulation (bind_rows) |

Requires R compilation toolchain to build the C source (src/GENIE3.c). On Windows, Rtools is required.

### Python Dependencies (arboreto)

| Package | Version | Purpose |
|---------|---------|---------|
| arboreto | 0.1.6 | Core framework (wraps sklearn) |
| dask[complete] | >= 2021 | Distributed computation engine |
| distributed | >= 2021 | Dask scheduler for multi-core/cluster |
| numpy | >= 1.16.5 | Numerical arrays |
| pandas | >= 1.0 | DataFrames for expression data and results |
| scikit-learn | >= 0.20 | RandomForestRegressor, ExtraTreesRegressor, GradientBoostingRegressor |
| scipy | >= 1.0 | Sparse matrix support |

Optional: scanpy (for AnnData integration in single-cell workflows).

No compilation needed. Works on Windows, macOS, and Linux.

---

## Installation

### 1. Install the Skill (for Codex Desktop)

Clone or copy this repository into your Codex skills directory:

```bash
# Option A: Clone from GitHub
git clone https://github.com/aertslab/genie3-skill.git ~/.codex/skills/genie3

# Option B: Manual copy
# Copy SKILL.md to ~/.codex/skills/genie3/
mkdir -p ~/.codex/skills/genie3
cp SKILL.md ~/.codex/skills/genie3/
```

The skill will be available on your next Codex session.

### 2. Install R + GENIE3 (for using the original R implementation)

```r
# Install R from https://cran.r-project.org

# Then install the GENIE3 Bioconductor package:
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("GENIE3")

# Optional: parallel backend
install.packages("doParallel")
```

### 3. Install Python arboreto (for using the Python implementation)

```bash
# From PyPI (recommended)
pip install arboreto

# From Bioconda
conda install -c bioconda arboreto

# Verify installation
python -c "import arboreto; print(arboreto.__version__)"
```

---

## Quick Start

### Using GENIE3 in R

```r
library(GENIE3)

# Load expression data (genes x samples)
exprMatrix <- as.matrix(read.csv("expression_data.csv", row.names = 1))

# Specify transcription factors (or use all genes)
tfs <- c("TF1", "TF2", "TF3")

# Run GENIE3
set.seed(123)
weightMatrix <- GENIE3(exprMatrix, regulators = tfs, nCores = 4)

# Get ranked edge list
linkList <- getLinkList(weightMatrix)
head(linkList)
```

### Using arboreto in Python

```python
import pandas as pd
from arboreto import genie3

# Load expression data (samples x genes)
expr = pd.read_csv("expression_data.csv", index_col=0)

# Specify transcription factors
tf_names = ["TF1", "TF2", "TF3"]

# Run GENIE3
network = genie3(expr, tf_names=tf_names, seed=42)

print(network.sort_values("importance", ascending=False))
```

### Faster alternative: GRNBoost2 (Python)

```python
from arboreto import grnboost2

network = grnboost2(expr, tf_names=tf_names, seed=42)
```

---

## Detailed Usage

### R/Bioconductor (GENIE3)

#### Basic Parameters

```r
GENIE3(
  exprMatrix,       # matrix: genes x samples, rownames = gene IDs
  regulators,       # character vector: candidate regulator names, or named list for per-target regulators
  targets,          # character vector: target genes (NULL = all genes)
  treeMethod,       # "RF" (Random Forest) or "ET" (Extra-Trees)
  K,                # "sqrt", "all", or integer: features per split
  nTrees,           # integer: number of trees per target (default: 1000)
  nCores,           # integer: parallel cores (default: 1)
  returnMatrix,     # logical: return weight matrix or named list
  verbose           # logical: print progress
)
```

#### Example with Extra-Trees (faster)

```r
set.seed(42)
weightMat <- GENIE3(exprMatrix, regulators = tfs,
                    treeMethod = "ET",
                    K = "sqrt",
                    nTrees = 1000,
                    nCores = 4,
                    verbose = TRUE)
```

#### Different regulators per target

```r
regulatorList <- list(
    "GeneA" = c("TF1", "TF2"),
    "GeneB" = c("TF2", "TF3"),
    "GeneC" = c("TF1", "TF3")
)
weightList <- GENIE3(exprMatrix,
                     regulators = regulatorList,
                     targets = names(regulatorList),
                     returnMatrix = FALSE)
```

#### Converting results

```r
# Weight matrix to sorted edge list
linkList <- getLinkList(weightMatrix)

# Limit to top N edges
linkList <- getLinkList(weightMatrix, reportMax = 1000)

# Filter by weight threshold
linkList <- getLinkList(weightMatrix, threshold = 0.01)
```

### Python (arboreto)

#### genie3() — Random Forest

```python
from arboreto import genie3

network = genie3(
    expression_data,     # DataFrame (samples x genes) or ndarray or sparse csc_matrix
    gene_names=None,     # Required if expression_data is a matrix, not DataFrame
    tf_names="all",      # List of transcription factor names, or "all" to use all genes
    client_or_address="local",  # "local", scheduler address, or dask.distributed.Client
    limit=None,          # Return only top N edges
    seed=None,           # Random seed for reproducibility
    verbose=False        # Print progress information
)
```

#### grnboost2() — Gradient Boosting (faster)

```python
from arboreto import grnboost2

network = grnboost2(
    expression_data,
    tf_names=tfs,
    early_stop_window_length=25,  # Early stopping window for OOB improvement
    seed=42
)
```

GRNBoost2 uses stochastic gradient boosting with early stopping. It is typically 5-10x faster than GENIE3 (RF) and scales better to large datasets, though with slightly different ranking characteristics.

#### diy() — Custom Regressor

```python
from arboreto import diy

network = diy(
    expression_data,
    regressor_type="RF",          # "RF", "ET", "GBM" (case insensitive)
    regressor_kwargs={
        "n_estimators": 1000,
        "max_features": "sqrt",
        "n_jobs": 1              # Always 1 in Dask mode
    },
    tf_names=tfs,
    seed=42
)
```

#### Distributed Execution with Dask

```python
from dask.distributed import Client, LocalCluster

# Local multi-core cluster
cluster = LocalCluster(n_workers=8, threads_per_worker=1)
client = Client(cluster)

network = genie3(expr, client_or_address=client, seed=42)

# Or connect to an existing cluster:
# network = genie3(expr, client_or_address="tcp://scheduler-address:8786")
```

#### Integration with scanpy (single-cell RNA-seq)

```python
import scanpy as sc
from arboreto import grnboost2
import pandas as pd

adata = sc.read("my_data.h5ad")
# Ensure adata.X is samples x genes (n_obs x n_vars)
expr_df = pd.DataFrame(adata.X, columns=adata.var_names, index=adata.obs_names)

# Use highly variable genes as TFs
tf_names = adata.var_names[:500].tolist()
network = grnboost2(expr_df, tf_names=tf_names)
```

#### Sparse matrix support

```python
from scipy.sparse import csc_matrix

sparse_expr = csc_matrix(expr.values)
network = genie3(sparse_expr, gene_names=expr.columns.tolist(), tf_names=tfs)
```

---

## Output Interpretation

### R (GENIE3)

The main output is a **weighted adjacency matrix** where *W[i,j]* is the importance of regulator *i* predicting target *j*:

- Values are in [0, 1], normalized per column (target gene) to sum to 1
- The matrix is nRegulators x nTargets (or nGenes x nGenes if all genes are targets)
- Use `getLinkList()` to convert to a sorted 3-column data frame:
  - `regulatoryGene`: the regulator
  - `targetGene`: the target
  - `weight`: importance score (higher = more confident regulatory link)

### Python (arboreto)

Output is a pandas DataFrame with columns:

| Column | Type | Description |
|--------|------|-------------|
| `TF` | str | Regulator (transcription factor) name |
| `target` | str | Target gene name |
| `importance` | float | Edge weight (higher = stronger regulatory signal) |

The DataFrame is sorted by `importance` in descending order.

### Interpreting the weights

- **High importance** indicates the regulator is a strong predictor of the target expression in the tree ensemble
- This reflects **regulatory potential**, not direct physical binding
- Top-ranked edges are typically the most reliable for downstream validation
- A heavy-tailed distribution of weights is expected (few strong edges, many weak ones)

---

## References

1. Huynh-Thu VA, Irrthum A, Wehenkel L, Geurts P (2010). *Inferring regulatory networks from expression data using tree-based methods.* PLoS ONE, 5(9), e12776. [DOI: 10.1371/journal.pone.0012776](https://doi.org/10.1371/journal.pone.0012776)
2. Moerman T, Aibar S, Bravo Gonzalez-Blas C, Simm J, Moreau Y, Aerts J, Aerts S (2019). *GRNBoost2 and Arboreto: efficient and scalable inference of gene regulatory networks.* Bioinformatics, 35(12), 2159-2161. [DOI: 10.1093/bioinformatics/bty916](https://doi.org/10.1093/bioinformatics/bty916)
3. Aibar S, Gonzalez-Blas CB, Moerman T, et al. (2017). *SCENIC: single-cell regulatory network inference and clustering.* Nature Methods, 14, 1083-1086. [DOI: 10.1038/nmeth.4463](https://doi.org/10.1038/nmeth.4463)
4. Marbach D, Costello JC, Kuffner R, et al. (2012). *Wisdom of crowds for robust gene network inference.* Nature Methods, 9(8), 796-804. [DOI: 10.1038/nmeth.2016](https://doi.org/10.1038/nmeth.2016)

---

## License

This skill document (SKILL.md) is distributed for educational and research purposes.

The underlying software libraries are licensed separately:

- **GENIE3 (R package):** GNU General Public License v2.0 or later
  - Original authors: Van Anh Huynh-Thu, Pierre Geurts (aertslab, University of Liege)
  - Repository: [https://github.com/aertslab/GENIE3](https://github.com/aertslab/GENIE3)

- **Arboreto (Python package):** BSD 3-Clause License
  - Original author: Thomas Moerman (aertslab)
  - Repository: [https://github.com/aertslab/arboreto](https://github.com/aertslab/arboreto)

---

*Generated by Codex for the genie3-skill repository.*
