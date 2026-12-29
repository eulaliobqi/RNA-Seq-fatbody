#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""21 - Figura: inibidores de protease, proteases e eixo nutricional."""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT, FIG = os.path.join(BASE, "resultados"), os.path.join(BASE, "figuras")
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans",
                     "savefig.dpi": 300, "savefig.bbox": "tight"})
AZ, LA, CZ, VM = "#2c6fbb", "#e07b39", "#9a9a9a", "#c0392b"

t21 = pd.read_csv(os.path.join(OUT, "A21_inibidores_protease.csv"))
t22 = pd.read_csv(os.path.join(OUT, "A22_proteases.csv"))
t23 = pd.read_csv(os.path.join(OUT, "A23_eixo_nutricional.csv"))
dt = pd.read_csv(os.path.join(OUT, "familias", "A22_tripsinas_detalhe.csv"), index_col=0)

fig = plt.figure(figsize=(7.09, 7.4))          # 180 mm de largura
gs = fig.add_gridspec(3, 2, height_ratios=[1.05, 1.0, 0.95],
                      hspace=0.62, wspace=0.42)

# ---- A: inibidores, razao ------------------------------------------------
ax = fig.add_subplot(gs[0, :])
d = t21.sort_values("razao_CG_sobre_IM", ascending=True)
d = d[d.razao_CG_sobre_IM.notna()]
cores = [LA if r >= 10 else CZ for r in d.razao_CG_sobre_IM]
b = ax.barh(range(len(d)), d.razao_CG_sobre_IM, color=cores, height=0.72)
ax.set_yticks(range(len(d)))
ax.set_yticklabels([f"{f}  (n={n})" for f, n in
                    zip(d.familia, d.n_genes)], fontsize=7)
ax.axvline(1, color="k", lw=1, ls="--")
ax.set_xscale("log")
ax.set_xlabel("razão corpo gorduroso / intestino médio (escala log)", fontsize=7.5)
ax.set_title("(A)  Famílias de inibidor de protease: viés de tecido",
             fontsize=8.5, loc="left", weight="bold")
for i, (r, tp) in enumerate(zip(d.razao_CG_sobre_IM, d.TPM_corpo_gorduroso)):
    ax.text(r * 1.15, i, f"{tp:,.0f} TPM".replace(",", "."),
            va="center", fontsize=6.3, color="#444")
ax.set_xlim(0.2, 300)
for s in ("top", "right"): ax.spines[s].set_visible(False)

# ---- B: proteases --------------------------------------------------------
ax = fig.add_subplot(gs[1, 0])
d = t22.sort_values("TPM_corpo_gorduroso")
x = np.arange(len(d))
ax.barh(x - 0.2, d.TPM_corpo_gorduroso, 0.4, color=LA, label="corpo gorduroso")
ax.barh(x + 0.2, d.TPM_medio_intestino, 0.4, color=AZ, label="intestino médio")
ax.set_yticks(x)
ax.set_yticklabels([f.split(" (")[0].replace("serino-protease ", "")
                    .replace("peptidase ", "pept. ")[:26] for f in d.familia],
                   fontsize=6.6)
ax.set_xscale("log"); ax.set_xlim(1, 3e5)
ax.set_xlabel("TPM (escala log)", fontsize=7.5)
ax.legend(fontsize=6.5, frameon=False, loc="lower right")
ax.set_title("(B)  Proteases", fontsize=8.5, loc="left", weight="bold")
for s in ("top", "right"): ax.spines[s].set_visible(False)

# ---- C: o negativo limpo -------------------------------------------------
ax = fig.add_subplot(gs[1, 1])
alto = dt[dt.TPM_medio_intestino > 100]
v = [alto.TPM_medio_intestino.sum(), alto.TPM_corpo_gorduroso.sum()]
bb = ax.bar(["intestino\nmédio", "corpo\ngorduroso"], v, color=[AZ, LA], width=0.55)
ax.set_yscale("log"); ax.set_ylim(1, 5e5)
ax.set_ylabel("TPM somado (escala log)", fontsize=7.5)
ax.set_title(f"(C)  As {len(alto)} proteases digestivas",
             fontsize=8.5, loc="left", weight="bold")
for r, val in zip(bb, v):
    ax.text(r.get_x() + r.get_width()/2, val * 1.35,
            f"{val:,.0f}".replace(",", "."), ha="center", fontsize=7.5, weight="bold")
ax.annotate(f"{100*v[1]/v[0]:.2f}%\ndo nível do intestino",
            xy=(1, v[1]), xytext=(1.05, 2.5e3), fontsize=7, color=VM,
            ha="center", weight="bold")
for s in ("top", "right"): ax.spines[s].set_visible(False)

# ---- D: eixo nutricional -------------------------------------------------
ax = fig.add_subplot(gs[2, :])
GENES = [("gene-Kr-h1","Kr-h1"),("gene-Hr3","HR3"),("gene-br","broad"),
         ("gene-Akt","Akt"),("gene-Thor","4E-BP"),("gene-S6k","S6k"),
         ("gene-Gata-beta","GATAβ"),("gene-GATAd","GATAd"),
         ("gene-foxo","foxo"),("gene-InR","InR"),("gene-Rheb","Rheb"),
         ("gene-raptor","raptor"),("gene-rictor","rictor"),("gene-Tsc1","Tsc1")]
tp = pd.read_csv(os.path.join(OUT, "tpm_todas_bibliotecas.csv"), index_col=0)
MG = [c for c in tp.columns if c != "ID-18"]
cg = [tp.loc[g, "ID-18"] for g, _ in GENES]
im = [tp.loc[g, MG].mean() for g, _ in GENES]
x = np.arange(len(GENES))
ax.bar(x - 0.2, cg, 0.4, color=LA, label="corpo gorduroso")
ax.bar(x + 0.2, im, 0.4, color=AZ, label="intestino médio")
ax.set_xticks(x); ax.set_xticklabels([n for _, n in GENES], rotation=45,
                                      ha="right", fontsize=7)
ax.set_yscale("log"); ax.set_ylim(0.3, 400)
ax.set_ylabel("TPM (escala log)", fontsize=7.5)
ax.legend(fontsize=6.8, frameon=False, ncol=2)
ax.set_title("(D)  Resposta hormonal e percepção de nutrientes: "
             "a via está presente, em nível de regulador",
             fontsize=8.5, loc="left", weight="bold")
for s in ("top", "right"): ax.spines[s].set_visible(False)

for ext in ("png", "pdf", "tif"):
    fig.savefig(os.path.join(FIG, f"figura_09_inibidores.{ext}"))
print("figura_09_inibidores.png / .pdf / .tif")
