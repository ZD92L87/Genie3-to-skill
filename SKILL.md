---
name: genie3
description: "End-to-end gene regulatory network inference from bulk RNA-seq data using a multi-engine workflow. Integrates GENIE3, arboreto, and GRNBoost2 for consensus network inference, with CollecTRI validation against known TF-target interactions."
---

# Bulk RNA-seq GRN Workflow

A comprehensive workflow for inferring gene regulatory networks from **bulk RNA-seq** expression data. Combines multiple tree-based ensemble methods with gold-standard validation.

**Inference engines:**
- **GENIE3 (R/Bioconductor)** - original R package with C backend, Random Forest / Extra-Trees
- **Arboreto (Python)** - sklearn + Dask, supports GENIE3 (RF), Extra-Trees (ET), GRNBoost2 (GBM), DIY
- **GRNBoost2** - stochastic gradient boosting with early stopping, 5-10x faster than RF

**Validation:**
- **CollecTRI** - gold-standard database of ~1900 signed TF-target interactions, aggregated from DoRothEA, TRRUST, RegulonDB, ENCODE

---

## Pipeline Architecture

```
                    Bulk RNA-seq Expression Matrix
                              |
                    [Preprocessing]
                    log2(TPM+1) or vst normalization
                    Filter low-expression genes
                              |
               +--------------+--------------+
               |              |              |
          GENIE3 (R)    arboreto (RF)   GRNBoost2
          nTrees=1000   n_estimators=   n_estimators=
          treeMethod=RF  1000           5000
               |              |         early_stop
               +--------------+--------------+
                              |
                    [Consensus Scoring]
                    Rank aggregation
                    Intersection / union / average rank
                              |
                    [CollecTRI Validation]
                    Compare edges against known
                    TF-target interaction database
                    Compute enrichment, precision, recall
                              |
                    Final output:
                    Ranked edges + validation metrics + confidence scores
```

---

## Quick Start

### Python workflow (single script)

```bash
pip install arboreto pandas numpy scikit-learn
```

```python
import pandas as pd
import numpy as np
from arboreto import genie3, grnboost2

# 1. Load expression data (samples x genes)
expr = pd.read_csv("expression.csv", index_col=0)

# 2. Define transcription factors
tf_names = pd.read_csv("tfs.txt", header=None).iloc[:, 0].tolist()

# 3. Run multiple engines
net_rf = genie3(expr, tf_names=tf_names, seed=42)
net_gb = grnboost2(expr, tf_names=tf_names, seed=42)

# 4. Consensus
consensus = net_rf.merge(net_gb, on=["TF", "target"], suffixes=("_rf", "_gb"))
consensus["score"] = consensus[["importance_rf", "importance_gb"]].mean(axis=1)
consensus = consensus.sort_values("score", ascending=False)
consensus.to_csv("grn_consensus.csv", index=False)
```

### R workflow

```r
library(GENIE3)

exprMatrix <- as.matrix(read.csv("expression.csv", row.names = 1))
tfs <- readLines("tfs.txt")

set.seed(42)
weightMat <- GENIE3(exprMatrix, regulators = tfs, nCores = 4)
linkList <- getLinkList(weightMat)

write.csv(linkList[1:5000, ], "grn_edges.csv", row.names = FALSE)
```


## Inference Engines

### 1. GENIE3 (R/Bioconductor)
The original implementation. RF and Extra-Trees with custom C tree engine by Pierre Geurts.

```r
BiocManager::install("GENIE3")
library(GENIE3)

weightMat <- GENIE3(
  exprMatrix,       # matrix: genes x samples
  regulators = tfs, # character vector of TF names
  treeMethod = "RF", # "RF" or "ET"
  K = "sqrt",       # features per split
  nTrees = 1000,    # trees per target gene
  nCores = 4        # parallel cores
)
linkList <- getLinkList(weightMat, reportMax = 10000)
```

**When to use:** small-medium datasets, Bioconductor user, need doRNG reproducibility

### 2. Arboreto (Python) - GENIE3 / ET
Uses sklearn estimators with Dask distributed computing.

```python
from arboreto import genie3

network = genie3(expr, tf_names = tfs, seed = 42)
# Returns DataFrame [TF, target, importance]
```

**When to use:** Python user, flexible DIY custom regressors, sparse data

### 3. GRNBoost2 (Python) - Gradient Boosting
Stochastic gradient boosting with early stopping, much faster than RF for large datasets.

```python
from arboreto import grnboost2

network = grnboost2(expr, tf_names = tfs, early_stop_window_length = 25, seed = 42)
```

**When to use:** large datasets (>5000 genes, >100 samples), need speed


## Multi-Engine Consensus

Running multiple engines on the same data and combining results produces more robust networks.

| Strategy | Method | Best for |
|----------|--------|---------|
| Intersection | Keep edges appearing in ALL engines | High-precision networks |
| Average rank | Mean of ranks across engines | Balanced precision-recall |
| Top-K union | Union of top K from each engine | High-recall networks |
| Weighted score | Weighted average of normalized importances | Custom control |

```python
from scipy.stats import rankdata

net_rf = genie3(expr, tf_names=tfs, seed=42)
net_gb = grnboost2(expr, tf_names=tfs, seed=42)

merged = net_rf.merge(net_gb, on=["TF","target"], suffixes=("_rf","_gb"))
merged["rank_rf"] = rankdata(-merged["importance_rf"])
merged["rank_gb"] = rankdata(-merged["importance_gb"])
merged["score"] = (merged["rank_rf"] + merged["rank_gb"]) / 2
merged = merged.sort_values("score")

merged["both"] = (merged["importance_rf"] > 0) & (merged["importance_gb"] > 0)
print(f"Top-1000 supported by both: {merged.head(1000)['both'].mean():.1%}")
```


## CollecTRI Validation

CollecTRI is a curated database of signed TF-target interactions aggregated from DoRothEA, TRRUST, RegulonDB, ENCODE ChIP-seq.
- ~1900 TFs, ~11000 targets, ~190000 signed interactions

### R Installation

```r
BiocManager::install("CollecTRI")
```

### Python (via OmniPath web API)

```python
import requests
import pandas as pd

url = "https://omnipathdb.org/collectri"
params = {"format": "json", "datasets": "collectri"}
resp = requests.get(url, params=params)
collectri = pd.DataFrame(resp.json())
```

### R validation

```r
library(CollecTRI)
data(collectri)

inferred <- read.csv("grn_edges.csv")
validated <- merge(inferred, collectri,
                   by.x = c("regulatoryGene", "targetGene"),
                   by.y = c("tf", "target"))
cat(nrow(validated), "edges validated", "
")

for (n in c(100, 500, 1000)) {
    top_k <- head(inferred, n)
    v <- merge(top_k, collectri,
               by.x = c("regulatoryGene", "targetGene"),
               by.y = c("tf", "target"))
    cat(sprintf("Top-%d: %d validated (%.1f%%)
", n, nrow(v), 100*nrow(v)/n))
}
```

### Python validation

```python
known_set = set(zip(collectri["source"], collectri["target"]))

inferred = pd.read_csv("grn_edges.csv")
inferred["known"] = [
    (row.TF, row.target) in known_set
    for _, row in inferred.iterrows()
]

for n in [100, 500, 1000]:
    prec = inferred.head(n)["known"].mean()
    print(f"Top-{n}: precision = {prec:.1%}")
```


## Bulk RNA-seq Data Format

### For arboreto (Python) - samples x genes

```
sample, TBP, MYC, TP53, BRCA1, ESR1, ...
WT_1,   12.5, 5.2, 3.1,  8.7,   15.3
WT_2,   10.2, 6.1, 2.8,  9.2,   14.1
KO_1,   15.1, 4.8, 5.5,  7.5,   10.2
KO_2,   9.8,  7.0, 2.9,  10.1,  11.7
```

### For GENIE3 (R) - genes x samples

```
     WT_1  WT_2  KO_1  KO_2
TBP   12.5  10.2  15.1  9.8
MYC    5.2   6.1   4.8  7.0
TP53   3.1   2.8   5.5  2.9
BRCA1  8.7   9.2   7.5  10.1
```

### Preprocessing

```python
import numpy as np
lib_sizes = counts.sum(axis=0)
tpm = counts.div(lib_sizes, axis=1) * 1e6
log_expr = np.log2(tpm + 1)

keep = (log_expr > 1).sum(axis=1) > 0.5 * counts.shape[1]
log_expr = log_expr.loc[keep]
```


## Best Practices

1. **Always provide a curated TF list** - using all genes as regulators introduces noise
2. **Run both GENIE3 and GRNBoost2** - consensus edges are much more reliable
3. **Validate with CollecTRI** - check precision at top-100, top-1000
4. **nTrees**: 1000 minimum, 3000-10000 for production
5. **Bulk RNA-seq**: use log2(TPM+1), no imputation needed
6. **Sample size**: minimum 10-15 for stable results; 50+ recommended
7. **Normalize importances** per target gene (each column sums to 1)

---

## References

1. Huynh-Thu VA et al. (2010). PLoS ONE, 5(9), e12776. - GENIE3
2. Moerman T et al. (2019). Bioinformatics, 35(12), 2159-2161. - GRNBoost2/Arboreto
3. Aibar S et al. (2017). Nature Methods, 14, 1083-1086. - SCENIC
4. Marbach D et al. (2012). Nature Methods, 9(8), 796-804. - DREAM5 benchmark
5. Garcia-Alonso L et al. (2022). bioRxiv. - CollecTRI

**Licenses:**
- GENIE3 (R): GPL >= 2 (aertslab)
- Arboreto (Python): BSD 3-Clause (aertslab)
- CollecTRI (R): GPL-3 (saezlab)
