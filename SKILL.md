---
name: genie3
description: "Gene regulatory network inference from expression data using tree-based ensemble methods. Supports both the original GENIE3 R/Bioconductor package (R + C) and the arboreto Python framework (sklearn + Dask) with GENIE3, GRNBoost2, and Extra-Trees."
---

# GENIE3 + ARBORETO - Gene Network Inference

Infer gene regulatory networks (GRNs) from expression data using tree-based ensemble methods. This skill covers two complementary implementations:

**GENIE3 (R/Bioconductor)** - the original R package with C backend:
  - Random Forest (RF) and Extra-Trees (ET) regression
  - Serial and parallel (doParallel) execution
  - Input: matrix, ExpressionSet, or SummarizedExperiment
  - Output: weight matrix or sorted link list

**Arboreto (Python)** - scalable Python framework:
  - sklearn backends: RandomForestRegressor, ExtraTreesRegressor, GradientBoostingRegressor
  - Dask distributed computing (single machine to multi-node cluster)
  - Supports GENIE3, GRNBoost2 (SGBM with early stopping), and DIY custom regressors
  - Native sparse matrix and AnnData integration

---

## Quick Start

### Option A: R/Bioconductor (GENIE3 original)

```r
BiocManager::install("GENIE3")
library(GENIE3)

exprMatrix <- as.matrix(read.csv("expression.csv", row.names = 1))

set.seed(123)
weightMatrix <- GENIE3(exprMatrix, nCores = 4)

linkList <- getLinkList(weightMatrix)
head(linkList)
```

### Option B: Python (arboreto)

```bash
pip install arboreto
```

```python
import pandas as pd
from arboreto import grnboost2, genie3

expr = pd.read_csv("expression.csv", index_col=0)

network = genie3(expr, tf_names=None, seed=42)
print(network.sort_values("importance", ascending=False).head(10))
```

---

## Algorithm Overview

For each target gene t, train a tree ensemble that predicts its expression from all candidate regulator (TF) expressions, then use variable importance as edge weights.

```
For each target gene t:
  1. X = expression of all candidate regulators (samples x regulators)
  2. y = expression of target t (samples x 1)
  3. Train ensemble on (X, y)
  4. Extract feature_importances_ -> importance of each regulator -> t
  5. Normalize: importance / sum(importance)

Output: W[i,j] = importance of regulator i predicting target j
```

**GENIE3 original (R/C)** uses Pierre Geurts C regression tree framework via BuildTreeEns():
- RF: bootstrap + random feature subset
- ET: random split thresholds + random features, no bootstrap
- Importance: variance reduction summed across all trees, normalized to sum 1

**Arboreto (Python)** uses sklearn estimators:
- RF: RandomForestRegressor(n_estimators=1000, max_features=sqrt)
- ET: ExtraTreesRegressor(n_estimators=1000, max_features=sqrt)
- GBM: GradientBoostingRegressor(n_estimators=5000, learning_rate=0.01, subsample=0.9) with early stopping
- Distributed via Dask: each target gene -> one delayed task

---

## Key Parameters

### GENIE3 (R)

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| exprMatrix | matrix | required | Expression, genes x samples, unique rownames |
| regulators | vector/list | NULL | Candidate regulator genes (names or indices) |
| targets | vector | NULL | Target genes (NULL = all genes) |
| treeMethod | string | "RF" | "RF" or "ET" |
| K | string/int | "sqrt" | Features per split: "sqrt", "all", or int |
| nTrees | int | 1000 | Trees per target |
| nCores | int | 1 | Parallel cores |
| returnMatrix | bool | TRUE | Return weight matrix (TRUE) or list (FALSE) |
| verbose | bool | FALSE | Progress messages |

### Arboreto (Python)

| Function | Parameter | Default | Description |
|----------|-----------|---------|-------------|
| genie3/grnboost2/diy | expression_data | required | DataFrame (samples x genes), ndarray, or sparse csc |
| | gene_names | None | Required when using ndarray |
| | tf_names | "all" | TF list (None/"all" = use all genes) |
| | client_or_address | "local" | "local", scheduler address, or Client instance |
| | limit | None | Max links to return |
| | seed | None | Random seed |
| | verbose | False | Progress messages |
| grnboost2 | early_stop_window_length | 25 | GBM early stopping window |
| diy | regressor_type | required | "RF", "ET", "GBM" |
| | regressor_kwargs | required | sklearn kwargs dict |

### Default regressor configs (arboreto)

```python
RF_KWARGS = {"n_jobs": 1, "n_estimators": 1000, "max_features": "sqrt"}
ET_KWARGS = {"n_jobs": 1, "n_estimators": 1000, "max_features": "sqrt"}
SGBM_KWARGS = {"learning_rate": 0.01, "n_estimators": 5000, "max_features": 0.1, "subsample": 0.9}
```

---

## Input/Output

| | GENIE3 (R) | Arboreto (Python) |
|---|---|---|
| Input orientation | genes x samples | samples x genes |
| Formats | matrix, ExpressionSet, SummarizedExperiment | DataFrame, ndarray, sparse csc_matrix |
| Gene IDs | rownames | column names or explicit list |
| Output | weight matrix (nReg x nTarget) | DataFrame [TF, target, importance] |
| Sorted | via getLinkList() | Already sorted descending |
| Self-loops | Removed in getLinkList() | Removed pre-processing |

---

## Usage Examples

### 1. Basic workflow (R)

```r
library(GENIE3)
exprMatrix <- as.matrix(read.csv("expression.csv", row.names = 1))
tfs <- c("TF1", "TF2", "TF3", "TF4", "TF5")

set.seed(42)
weightMat <- GENIE3(exprMatrix, regulators = tfs, treeMethod = "RF",
                    K = "sqrt", nTrees = 1000, nCores = 4, verbose = TRUE)

linkList <- getLinkList(weightMat)
write.csv(linkList[1:1000, ], "top_1000_edges.csv", row.names = FALSE)
```

### 2. Basic workflow (Python)

```python
import pandas as pd
from arboreto import genie3

expr = pd.read_csv("expression.csv", index_col=0)
network = genie3(expr, tf_names=["TF1","TF2","TF3","TF4","TF5"], seed=42)
network.to_csv("genie3_network.csv", index=False)
```

### 3. GRNBoost2 (Python, gradient boosting)

```python
from arboreto import grnboost2
network = grnboost2(expr, tf_names=tfs, early_stop_window_length=25, seed=42)
```

### 4. DIY custom regressor (Python)

```python
from arboreto import diy
network = diy(expr, regressor_type="RF",
              regressor_kwargs={"n_estimators": 3000, "max_features": 0.3, "n_jobs": 1},
              tf_names=tfs, seed=42)
```

### 5. Extra-Trees (both)

```r
# R
weightMat <- GENIE3(exprMatrix, regulators = tfs, treeMethod = "ET", nCores = 4)
```

```python
# Python
network = diy(expr, regressor_type="ET",
              regressor_kwargs={"n_estimators": 1000, "max_features": "sqrt", "n_jobs": 1},
              tf_names=tfs, seed=42)
```

### 6. Per-target regulators (R)

```r
regulatorList <- list("Gene1" = c("TF1","TF2"), "Gene2" = c("TF2","TF3"))
weightList <- GENIE3(exprMatrix, regulators = regulatorList,
                     targets = names(regulatorList), returnMatrix = FALSE)
```

### 7. Dask cluster (Python)

```python
from dask.distributed import Client, LocalCluster
cluster = LocalCluster(n_workers=8, threads_per_worker=1)
client = Client(cluster)
network = genie3(expr, client_or_address=client, seed=42)
```

### 8. From AnnData (Python)

```python
import scanpy as sc
from arboreto import grnboost2
adata = sc.read("my_data.h5ad")
expr_df = pd.DataFrame(adata.X, columns=adata.var_names)
network = grnboost2(expr_df, tf_names=adata.var_names[:100].tolist())
```

### 9. Sparse matrix (Python)

```python
from scipy.sparse import csc_matrix
sparse_expr = csc_matrix(expr.values)
network = genie3(sparse_expr, gene_names=expr.columns.tolist(), tf_names=tfs)
```

---

## Best Practices

### Which implementation to choose

| Scenario | Recommended |
|---|---|
| R user, Bioconductor | GENIE3 (R) |
| Python user, ML pipelines | arboreto |
| Large data, single machine | arboreto + Dask local |
| Very large, multi-node | arboreto + Dask distributed |
| scRNA-seq / scanpy | arboreto (sparse, AnnData) |
| No compilation | arboreto (pure Python) |
| Gradient boosting (fast) | arboreto grnboost2 |
| Custom regressor | arboreto diy() |

### Parameter tuning

- **nTrees**: Start 1000, increase 3000-10000 for stability
- **max_features/K**: "sqrt" for most cases
- **ET vs RF**: ET 2-5x faster, RF better on small data
- **GRNBoost2 vs GENIE3**: GRNBoost2 5-10x faster
- Always provide curated TF list

### Reproducibility

```r
set.seed(123)
registerDoRNG(123)  # parallel R
```

```python
network = genie3(expr, tf_names=tfs, seed=42)
```

### Downstream analysis

1. Threshold: elbow method, top-N edges, percentile cutoff
2. Validate: compare with ChIP-seq, known regulons (TRRUST, RegulonDB)
3. Visualize: Cytoscape/igraph, weight heatmap, ranked edge weight plot
4. Compare: GRNBoost2, PIDC, LEAP; bootstrap for edge stability

---

## Architecture Reference

### GENIE3 R package

| File | Size | Description |
|---|---|---|
| R/GENIE3.R | 15 KB | S4 methods, .GENIE3(), .setMtry(), .checkArguments() |
| R/getLinkList.R | 2.3 KB | Weight matrix to sorted edge list |
| src/GENIE3.c | 56 KB | BuildTreeEns() C engine by Pierre Geurts |
| DESCRIPTION | 689 B | v1.17.1, GPL >= 2 |
| NAMESPACE | 147 B | Exports GENIE3, getLinkList |

### Arboreto Python package

| File | Size | Description |
|---|---|---|
| arboreto/algo.py | 9.5 KB | genie3(), grnboost2(), diy() top-level API |
| arboreto/core.py | 20 KB | create_graph(), infer_partial_network(), fit_model(), EarlyStopMonitor |
| arboreto/utils.py | 325 B | load_tf_names() helper |
| requirements.txt | 68 B | dask, distributed, numpy, pandas, sklearn, scipy |

### Key architectural differences

| Aspect | GENIE3 (R) | Arboreto (Python) |
|---|---|---|
| Tree engine | Custom C (BuildTreeEns) | sklearn estimators |
| Parallelism | doParallel (multi-process) | Dask distributed (task graph) |
| Memory | Returns whole weight matrix | Streaming Dask DataFrames |
| Scalability | Single node, multi-core | Single node to multi-node cluster |
| Self-loop | Removed in getLinkList post-process | Removed in clean() pre-process |
| Normalization | im / sum(im) | sklearn default (sum to 1) |
| Early stopping | N/A | GBM EarlyStopMonitor on OOB |

---

## Limitations

1. Correlation-based, not causal - captures indirect co-regulation effects
2. Hub gene bias: tends to over-weight highly expressed/variable genes
3. Sample size: <20 samples is unreliable
4. Time-series: use dynGENIE3 for temporal ordering
5. scRNA-seq: needs preprocessing (imputation, normalization)
6. Paralogues: cannot distinguish duplicated regulators from expression alone

**Arboreto-specific:**
- n_jobs=1 in regressor kwargs (Dask handles parallelism, not sklearn)
- Windows: Dask multiprocessing has limitations; Linux/macOS recommended
- sklearn thread-safety workaround: arboreto wraps each target in retry() (up to 10 retries)

---

## Related Methods

| Method | Description | Availability |
|---|---|---|
| GRNBoost2 | Gradient boosting with early stopping | arboreto grnboost2() |
| dynGENIE3 | Time-series extension | R package |
| pySCENIC | Full SCENIC pipeline | Python |
| Extra-Trees | Random thresholds, no bootstrap | Both implementations |
| Random Forests | General ensemble method | sklearn RandomForestRegressor |

---

## References

1. Huynh-Thu VA et al. (2010). "Inferring regulatory networks from expression data using tree-based methods." PLoS ONE, 5(9), e12776.
2. Moerman T et al. (2019). "GRNBoost2 and Arboreto: efficient and scalable inference of gene regulatory networks." Bioinformatics, 35(12), 2159-2161.
3. Aibar S et al. (2017). "SCENIC: single-cell regulatory network inference and clustering." Nature Methods, 14, 1083-1086.

**Licenses:**
- GENIE3 (R): GPL >= 2 (aertslab)
- Arboreto (Python): BSD 3-Clause (aertslab)
