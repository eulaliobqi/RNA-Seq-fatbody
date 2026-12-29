#!/usr/bin/env python
"""
07 - Similaridade entre as 13 bibliotecas (A5).

Correlacao de Spearman, agrupamento hierarquico e PCA sobre log2(TPM+1).
Serve de controle de qualidade: se a ID-18 e de fato outro tecido, ela deve
separar-se das 12 de intestino medio em todas as tres leituras. Isto nao e
teste de hipotese - e verificacao de identidade da amostra.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.spatial.distance import squareform
from sklearn.decomposition import PCA

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, "resultados")
tpm = pd.read_csv(os.path.join(OUT, "tpm_todas_bibliotecas.csv"), index_col=0)
CG = "ID-18"
INT = [c for c in tpm.columns if c != CG]

# so genes expressos em alguma biblioteca, para nao deixar o zero dominar
expr = tpm[(tpm > 1).any(axis=1)]
print(f"genes usados: {len(expr)} (TPM > 1 em ao menos uma biblioteca)")
lg = np.log2(expr + 1)

# ---- correlacao de Spearman ----------------------------------------------
rho = expr.corr(method="spearman")
rho.to_csv(os.path.join(OUT, "A5_correlacao_spearman.csv"))
print("\n== correlacao de Spearman: ID-18 contra cada biblioteca de intestino ==")
print(rho.loc[INT, CG].sort_values().round(3).to_string())
intra = rho.loc[INT, INT].values[np.triu_indices(len(INT), 1)]
inter = rho.loc[INT, CG].values
print(f"\nintestino x intestino : {intra.min():.3f}-{intra.max():.3f} "
      f"(mediana {np.median(intra):.3f})")
print(f"intestino x ID-18     : {inter.min():.3f}-{inter.max():.3f} "
      f"(mediana {np.median(inter):.3f})")
print(f"maior rho do ID-18 ({inter.max():.3f}) e menor que o menor rho "
      f"intra-intestino ({intra.min():.3f})? {inter.max() < intra.min()}")

# ---- agrupamento hierarquico ---------------------------------------------
dv = (1 - rho).to_numpy(copy=True)
np.fill_diagonal(dv, 0)
Z = linkage(squareform(dv, checks=False), method="average")
dn = dendrogram(Z, labels=rho.index.tolist(), no_plot=True)
print(f"\nordem do dendrograma (Spearman, ligacao media): {dn['ivl']}")
np.save(os.path.join(OUT, "A5_linkage.npy"), Z)

# ---- PCA ------------------------------------------------------------------
X = lg.T.values
X = X - X.mean(axis=0)
p = PCA(n_components=5).fit(X)
sc = pd.DataFrame(p.transform(X)[:, :5],
                  index=lg.columns, columns=[f"PC{i+1}" for i in range(5)])
sc["tecido"] = ["corpo gorduroso" if i == CG else "intestino medio"
                for i in sc.index]
sc.to_csv(os.path.join(OUT, "A5_pca_escores.csv"))
var = p.explained_variance_ratio_ * 100
print(f"\nvariancia explicada: " +
      ", ".join(f"PC{i+1}={v:.1f}%" for i, v in enumerate(var)))
print(sc.round(1).to_string())
pd.Series(var, index=[f"PC{i+1}" for i in range(5)]).to_csv(
    os.path.join(OUT, "A5_pca_variancia.csv"), header=["pct_variancia"])

sep = abs(sc.loc[CG, "PC1"] - sc.loc[INT, "PC1"].mean())
disp = sc.loc[INT, "PC1"].std()
print(f"\nPC1: distancia ID-18 ao centro do intestino = {sep:.1f}; "
      f"desvio-padrao do intestino em PC1 = {disp:.1f} "
      f"({sep/disp:.1f} desvios)")
