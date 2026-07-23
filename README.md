# Bulk RNA-seq GRN Workflow

A Codex skill for **gene regulatory network inference** from **bulk RNA-seq** expression data, combining multiple tree-based ensemble methods with gold-standard validation.

## What This Workflow Does

This is not a single tool, but a **multi-engine pipeline** that runs three complementary GRN inference algorithms and validates the results against a curated database:

```
Bulk RNA-seq Expression Matrix
        |
        v
  +-----+-----+
  |     |     |
GENIE3  RF  GRNBoost2    <- 3 inference engines in parallel
  |     |     |
  +-----+-----+
        |
        v
  Consensus Scoring
        |
        v
  CollecTRI Validation  <- validate against 190K known interactions
        |
        v
  Ranked edges + precision metrics
```

## Components

| Component | Language | Source | Role |
|-----------|----------|--------|------|
| **GENIE3** | R (C backend) | [aertslab/GENIE3](https://github.com/aertslab/GENIE3) | RF/ET inference engine |
| **arboreto** | Python | [aertslab/arboreto](https://github.com/aertslab/arboreto) | RF/ET/DIY inference engine (sklearn + Dask) |
| **GRNBoost2** | Python (in arboreto) | [aertslab/arboreto](https://github.com/aertslab/arboreto) | Fast GBM inference with early stopping |
| **CollecTRI** | R / Python API | [saezlab/CollecTRI](https://github.com/saezlab/CollecTRI) | Gold-standard TF-target validation (~190K edges) |

## Quick Start

### Python

```bash
pip install arboreto pandas numpy scikit-learn requests
```

```python
import pandas as pd
from arboreto import genie3, grnboost2

# Load data (samples x genes)
expr = pd.read_csv("expression.csv", index_col=0)
tfs = pd.read_csv("tfs.txt", header=None).iloc[:, 0].tolist()

# Run both engines
rf = genie3(expr, tf_names=tfs, seed=42)
gb = grnboost2(expr, tf_names=tfs, seed=42)

# Consensus
merged = rf.merge(gb, on=["TF","target"], suffixes=("_rf","_gb"))
merged["score"] = merged[["importance_rf","importance_gb"]].mean(axis=1)
merged = merged.sort_values("score", ascending=False)

# Validate with CollecTRI (optional)
# import requests
# collectri = pd.DataFrame(requests.get("https://omnipathdb.org/collectri",
#     params={"format":"json","datasets":"collectri"}).json())
# known = set(zip(collectri["source"], collectri["target"]))
# merged["validated"] = [(t,tg) in known for t,tg in zip(merged.TF, merged.target)]

merged.to_csv("grn_results.csv", index=False)
```

### R

```r
BiocManager::install(c("GENIE3", "CollecTRI"))

library(GENIE3)
exprMatrix <- as.matrix(read.csv("expression.csv", row.names = 1))
tfs <- readLines("tfs.txt")

weightMat <- GENIE3(exprMatrix, regulators = tfs, nCores = 4)
linkList <- getLinkList(weightMat)

library(CollecTRI)
data(collectri)
validated <- merge(linkList, collectri,
                   by.x = c("regulatoryGene", "targetGene"),
                   by.y = c("tf", "target"))
cat(nrow(validated), "edges validated by CollecTRI\n")

write.csv(linkList[1:5000,], "grn_edges.csv", row.names = FALSE)
```

---

## Algorithm Overview

All three inference engines share the same core GENIE3 logic:

> For each target gene, train a regression model to predict its expression from all candidate TF expressions. The variable importance scores become the edge weights.

| Engine | Method | Speed | Best for |
|--------|--------|-------|----------|
| GENIE3 (R) | RF / Extra-Trees with C backend | Medium | Small-medium datasets, Bioconductor users |
| arboreto RF | sklearn RandomForest + Dask | Medium | Python users, sparse matrices |
| GRNBoost2 | Gradient Boosting + early stopping | Fast (5-10x) | Large datasets, fast iteration |

---

## Installation

### Install the Skill (for Codex Desktop)

Clone to skills directory:

```bash
git clone https://github.com/ZD92L87/Genie3-to-skill.git ~/.codex/skills/genie3
```

### Install Dependencies

```bash
# Python
pip install arboreto pandas numpy scikit-learn

# R (optional)
BiocManager::install(c("GENIE3", "CollecTRI"))
```

---

## Repository Structure

```
|--  SKILL.md        # Core skill instructions for Codex agent (9 KB)
|--  README.md       # This file
|--  LICENSE          # GPL v2.0
|--  .gitignore
```

---

## References

1. Huynh-Thu VA et al. (2010). PLoS ONE, 5(9), e12776. - GENIE3
2. Moerman T et al. (2019). Bioinformatics, 35(12), 2159-2161. - GRNBoost2/Arboreto
3. Garcia-Alonso L et al. (2022). bioRxiv. - CollecTRI
4. Marbach D et al. (2012). Nature Methods, 9(8), 796-804. - DREAM5

## License

- GENIE3 (R): GPL >= 2 (aertslab)
- Arboreto (Python): BSD 3-Clause (aertslab)
- CollecTRI (R): GPL-3 (saezlab)
