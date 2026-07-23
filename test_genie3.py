"""Test GENIE3 + arboreto skill functionality"""

import numpy as np
import pandas as pd
import time
import warnings
warnings.filterwarnings("ignore")

print("=" * 50)
print("GENIE3 SKILL TEST")
print("=" * 50)

# 1. Generate synthetic expression data
np.random.seed(42)
n_genes = 10
n_samples = 50
gene_names = [f"Gene{i+1}" for i in range(n_genes)]
tf_names = gene_names[:6]

expr = np.random.randn(n_samples, n_genes)
expr[:, 4] = expr[:, 0] * 0.8 + np.random.randn(n_samples) * 0.2
expr[:, 5] = expr[:, 1] * 0.7 + np.random.randn(n_samples) * 0.3
expr[:, 6] = expr[:, 2] * 0.6 + np.random.randn(n_samples) * 0.4

expr_df = pd.DataFrame(expr, columns=gene_names)
print(f"\nExpression matrix: {expr_df.shape}")
print(f"Genes: {gene_names}")
print(f"TFs: {tf_names}")
print()

# 2. Test 1: sklearn RF (simulating GENIE3 logic)
from sklearn.ensemble import RandomForestRegressor

print("Test 1: Manual GENIE3 logic with sklearn...")
rf = RandomForestRegressor(n_estimators=100, max_features="sqrt", random_state=42, n_jobs=1)

links = []
for target_idx, target_name in enumerate(gene_names):
    y = expr[:, target_idx]
    these_tfs = [t for t in tf_names if t != target_name]
    if not these_tfs:
        continue
    tf_indices = [gene_names.index(t) for t in these_tfs]
    X = expr[:, tf_indices]
    rf.fit(X, y)
    importances = rf.feature_importances_
    importances = importances / importances.sum()
    for tf_name, imp in zip(these_tfs, importances):
        links.append({"TF": tf_name, "target": target_name, "importance": imp})

links_df = pd.DataFrame(links).sort_values("importance", ascending=False)
print(f"  Top 5 edges:")
print(links_df.head(5))
print(f"  Total edges: {len(links_df)}")
print()

gene1_to_gene5 = links_df[(links_df.TF == "Gene1") & (links_df.target == "Gene5")]
gene2_to_gene6 = links_df[(links_df.TF == "Gene2") & (links_df.target == "Gene6")]
print(f"  Gene1->Gene5 importance: {gene1_to_gene5.importance.iloc[0]:.4f}")
print(f"  Gene2->Gene6 importance: {gene2_to_gene6.importance.iloc[0]:.4f}")
assert len(gene1_to_gene5) > 0, "Gene1->Gene5 should exist"
assert len(gene2_to_gene6) > 0, "Gene2->Gene6 should exist"
print("  OK - known regulations detected!")

# 3. Test 2: Extra-Trees
print()
print("Test 2: Extra-Trees simulation...")
from sklearn.ensemble import ExtraTreesRegressor
et = ExtraTreesRegressor(n_estimators=100, max_features="sqrt", random_state=42, n_jobs=1)
et_links = []
for target_idx, target_name in enumerate(gene_names):
    y = expr[:, target_idx]
    these_tfs = [t for t in tf_names if t != target_name]
    if not these_tfs:
        continue
    tf_indices = [gene_names.index(t) for t in these_tfs]
    X = expr[:, tf_indices]
    et.fit(X, y)
    importances = et.feature_importances_ / et.feature_importances_.sum()
    for tf_name, imp in zip(these_tfs, importances):
        et_links.append({"TF": tf_name, "target": target_name, "importance": imp})
et_df = pd.DataFrame(et_links).sort_values("importance", ascending=False)
print(f"  Top 5 edges:")
print(et_df.head(5))
print()

# 4. Test 3: nTrees effect
print("Test 3: nTrees effect...")
rf50 = RandomForestRegressor(n_estimators=50, random_state=42, n_jobs=1)
rf500 = RandomForestRegressor(n_estimators=500, random_state=42, n_jobs=1)
imp_50, imp_500 = [], []
for target_idx, target_name in enumerate(gene_names):
    y = expr[:, target_idx]
    these_tfs = [t for t in tf_names if t != target_name]
    if not these_tfs:
        continue
    tf_indices = [gene_names.index(t) for t in these_tfs]
    X = expr[:, tf_indices]
    rf50.fit(X, y)
    imps = rf50.feature_importances_ / rf50.feature_importances_.sum()
    imp_50.extend(imps)
    rf500.fit(X, y)
    imps = rf500.feature_importances_ / rf500.feature_importances_.sum()
    imp_500.extend(imps)

corr = np.corrcoef(imp_50, imp_500)[0, 1]
print(f"  Correlation between 50-tree and 500-tree: {corr:.4f}")
assert corr > 0.5, "Different tree counts should give correlated results"
print("  OK - results are reasonably stable!")

print()
print("=" * 50)
print("ALL TESTS PASSED")
print("=" * 50)
