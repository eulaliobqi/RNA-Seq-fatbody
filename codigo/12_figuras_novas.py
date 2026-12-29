#!/usr/bin/env python
"""
12 - Figuras 4 a 7 (analises novas de 28/12/2026).

Fig 4  estrutura de abundancia: curva de TPM acumulado, concentracao, classes
Fig 5  de que a biblioteca e feita: composicao por categoria funcional
Fig 6  similaridade entre bibliotecas: Spearman + PCA
Fig 7  hexamerinas: agrupamento genomico e composicao de aminoacidos
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT, FIG = os.path.join(BASE, "resultados"), os.path.join(BASE, "figuras")
os.makedirs(FIG, exist_ok=True)
plt.rcParams.update({"font.size": 8, "axes.spines.top": False,
                     "axes.spines.right": False, "figure.dpi": 150,
                     "savefig.bbox": "tight"})
CG = "ID-18"
AZUL, LARANJA, CINZA = "#2c6fbb", "#e07b39", "#9a9a9a"

tpm = pd.read_csv(os.path.join(OUT, "tpm_todas_bibliotecas.csv"), index_col=0)
INT = [c for c in tpm.columns if c != CG]


def salvar(fig, nome):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG, f"{nome}.{ext}"))
    plt.close(fig)
    print(f"  {nome}.png / .pdf")


# ===================== Figura 4 — estrutura de abundancia =================
curva = pd.read_csv(os.path.join(OUT, "A1_curva_tpm_acumulado.csv"), index_col=0)
conc = pd.read_csv(os.path.join(OUT, "A2_concentracao_por_biblioteca.csv"))
cls = pd.read_csv(os.path.join(OUT, "A3_classes_de_abundancia.csv"))

fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.1))

a = ax[0]
for c in INT:
    a.plot(curva.index + 1, curva[c], color=CINZA, lw=0.8, alpha=0.75)
a.plot(curva.index + 1, curva[CG], color=LARANJA, lw=2.0)
a.set_xscale("log")
a.set_xlabel("genes, do mais ao menos expresso (escala log)")
a.set_ylabel("% acumulada do TPM")
a.set_title("A  Curva de abundância acumulada", loc="left", fontsize=9)
a.set_ylim(0, 100)
a.legend(handles=[Patch(color=LARANJA, label="corpo gorduroso (ID-18)"),
                  Patch(color=CINZA, label="intestino médio (n = 12)")],
         loc="lower right", frameon=False, fontsize=7)

a = ax[1]
m = conc.set_index("biblioteca")
x = np.arange(2)
for c in INT:
    a.plot(x, [m.loc[c, "pct_top10"], m.loc[c, "pct_top50"]],
           "o-", color=CINZA, lw=0.8, ms=3, alpha=0.75)
a.plot(x, [m.loc[CG, "pct_top10"], m.loc[CG, "pct_top50"]],
       "o-", color=LARANJA, lw=2.0, ms=6)
a.set_xticks(x); a.set_xticklabels(["10 genes\nmais expressos",
                                    "50 genes\nmais expressos"])
a.set_ylabel("% do TPM da biblioteca")
a.set_title("B  Concentração nos genes do topo", loc="left", fontsize=9)
a.annotate("o corpo gorduroso é o\nmenos concentrado das 13",
           xy=(1, m.loc[CG, "pct_top50"]), xytext=(0.35, 18),
           fontsize=7, color=LARANJA,
           arrowprops=dict(arrowstyle="->", color=LARANJA, lw=0.9))

a = ax[2]
ordem = ["0-1", "1-10", "10-100", "100-1000", ">1000"]
cg_c = cls[cls.biblioteca == CG].set_index("classe").reindex(ordem)
int_c = (cls[cls.biblioteca != CG].groupby("classe")["pct_do_TPM"]
         .median().reindex(ordem))
w = 0.38
a.bar(np.arange(5) - w / 2, cg_c.pct_do_TPM, w, color=LARANJA,
      label="corpo gorduroso")
a.bar(np.arange(5) + w / 2, int_c.values, w, color=CINZA,
      label="intestino médio (mediana)")
for i, (n, p) in enumerate(zip(cg_c.n_genes, cg_c.pct_do_TPM)):
    a.text(i - w / 2, p + 1.5, f"{int(n)}", ha="center", fontsize=6,
           color=LARANJA)
a.set_xticks(np.arange(5)); a.set_xticklabels(ordem)
a.set_xlabel("faixa de TPM")
a.set_ylabel("% do TPM da biblioteca")
a.set_title("C  Repartição por classe de abundância", loc="left", fontsize=9)
a.legend(frameon=False, fontsize=7)
fig.tight_layout()
salvar(fig, "figura_04_estrutura_abundancia")

# ===================== Figura 5 — de que a biblioteca e feita =============
comp = pd.read_csv(os.path.join(OUT, "A6_A8_composicao_da_amostra.csv"))
comp["rotulo"] = (comp.componente.str.replace(r"^(A\d+|REF)\s+", "", regex=True)
                  .str.replace(r"\s*\(.*\)", "", regex=True))
comp = comp.sort_values("pct_corpo_gorduroso", ascending=True)

fig, ax = plt.subplots(figsize=(6.6, 3.2))
y = np.arange(len(comp))
ax.barh(y + 0.19, comp.pct_corpo_gorduroso, 0.38, color=LARANJA,
        label="corpo gorduroso (ID-18)")
ax.barh(y - 0.19, comp.pct_mediana_intestino, 0.38, color=CINZA,
        label="intestino médio (mediana de 12)")
for i, r in enumerate(comp.itertuples()):
    ax.text(max(r.pct_corpo_gorduroso, r.pct_mediana_intestino) + 0.7, i,
            f"{r.pct_corpo_gorduroso:.2f}% vs {r.pct_mediana_intestino:.2f}%",
            va="center", fontsize=6.5)
ax.set_yticks(y); ax.set_yticklabels(comp.rotulo, fontsize=7.5)
ax.set_xlabel("% do TPM da biblioteca")
ax.set_title("Composição do transcriptoma por categoria funcional ampla",
             loc="left", fontsize=9)
ax.set_xlim(0, 42)
ax.legend(frameon=False, fontsize=7, loc="lower right")
fig.tight_layout()
salvar(fig, "figura_05_composicao")

# ===================== Figura 6 — similaridade ============================
rho = pd.read_csv(os.path.join(OUT, "A5_correlacao_spearman.csv"), index_col=0)
pca = pd.read_csv(os.path.join(OUT, "A5_pca_escores.csv"), index_col=0)
var = pd.read_csv(os.path.join(OUT, "A5_pca_variancia.csv"), index_col=0)

fig, ax = plt.subplots(1, 2, figsize=(8.6, 3.6))
a = ax[0]
im = a.imshow(rho.values, cmap="viridis", vmin=0.3, vmax=1.0)
a.set_xticks(range(len(rho))); a.set_xticklabels(rho.index, rotation=90, fontsize=6)
a.set_yticks(range(len(rho))); a.set_yticklabels(rho.index, fontsize=6)
k = list(rho.index).index(CG)
for s in ("bottom", "top", "left", "right"):
    a.spines[s].set_visible(False)
a.add_patch(plt.Rectangle((k - .5, -.5), 1, len(rho), fill=False,
                          edgecolor=LARANJA, lw=1.6))
a.add_patch(plt.Rectangle((-.5, k - .5), len(rho), 1, fill=False,
                          edgecolor=LARANJA, lw=1.6))
a.set_title("A  Correlação de Spearman", loc="left", fontsize=9)
fig.colorbar(im, ax=a, fraction=0.046, label="ρ")

a = ax[1]
e = pca.index != CG
a.scatter(pca.PC1[e], pca.PC2[e], s=38, color=CINZA,
          label="intestino médio", zorder=3)
a.scatter(pca.PC1[~e], pca.PC2[~e], s=90, color=LARANJA, marker="D",
          label="corpo gorduroso", zorder=4)
for i in pca.index:
    a.annotate(i, (pca.PC1[i], pca.PC2[i]), fontsize=6,
               xytext=(4, 4), textcoords="offset points")
a.axhline(0, color="#dddddd", lw=0.8, zorder=1)
a.axvline(0, color="#dddddd", lw=0.8, zorder=1)
a.set_xlabel(f"PC1 ({var.iloc[0, 0]:.1f}% da variância)")
a.set_ylabel(f"PC2 ({var.iloc[1, 0]:.1f}%)")
a.set_title("B  PCA sobre log₂(TPM + 1)", loc="left", fontsize=9)
a.legend(frameon=False, fontsize=7)
fig.tight_layout()
salvar(fig, "figura_06_similaridade")

# ===================== Figura 7 — hexamerinas =============================
sup = pd.read_csv(os.path.join(OUT, "A9_superfamilia_hemocianina.csv"))
aa = pd.read_csv(os.path.join(OUT, "A17_composicao_aa.csv"))
hexa = sup[sup.classe.str.startswith("hexamerina")].copy()
pri = hexa.cromossomo.value_counts().idxmax()
blo = hexa[hexa.cromossomo == pri].sort_values("inicio")
blo = blo[blo.inicio < blo.inicio.min() + 200_000]

fig, ax = plt.subplots(1, 2, figsize=(10.0, 3.4),
                       gridspec_kw={"width_ratios": [1.35, 1]})

a = ax[0]
x0 = blo.inicio.min()
for _, r in blo.iterrows():
    a.barh(0, (r.fim - r.inicio) / 1000, left=(r.inicio - x0) / 1000,
           height=0.26, color=LARANJA if r.TPM_corpo_gorduroso > 1000 else AZUL)
    a.plot([(r.inicio - x0) / 1000 + (r.fim - r.inicio) / 2000] * 2,
           [0.16, 0.30], color="#555555", lw=0.6)
    a.text((r.inicio - x0) / 1000 + (r.fim - r.inicio) / 2000, 0.33,
           f"{r.TPM_corpo_gorduroso:,.0f}", rotation=90, fontsize=6.5,
           ha="center", va="bottom")
a.set_ylim(-0.35, 1.25); a.set_yticks([])
a.set_xlabel(f"posição no cromossomo {pri} (kb a partir de {x0:,} bp)")
ext = (blo.fim.max() - blo.inicio.min()) / 1000
a.set_title(f"A  Agrupamento de {len(blo)} genes de hexamerina em "
            f"{ext:.0f} kb\n     (rótulo = TPM no corpo gorduroso)",
            loc="left", fontsize=9)
a.legend(handles=[Patch(color=LARANJA, label="> 1.000 TPM"),
                  Patch(color=AZUL, label="≤ 1.000 TPM")],
         frameon=False, fontsize=7, loc="upper right")

a = ax[1]
h = aa[aa.grupo == "hexamerina"]
o = aa[aa.grupo == "sem anotacao"]
a.axvspan(15, 25, color=AZUL, alpha=0.07)
a.axhspan(5.8, 12, color=LARANJA, alpha=0.07)
a.axhspan(3.4, 5.4, color=LARANJA, alpha=0.04)
a.scatter(o.pct_aromaticos_FY, o.pct_Met, s=24, color=CINZA,
          label="abundantes sem anotação", zorder=3)
a.scatter(h.pct_aromaticos_FY, h.pct_Met,
          s=18 + 42 * np.log10(h.TPM_corpo_gorduroso.clip(lower=1) + 1),
          color=LARANJA, edgecolor="#8a4418", zorder=4,
          label="hexamerina (área ∝ log TPM)")
a.text(19.5, 1.0, "arilforina\n> 15% aromáticos", fontsize=6.5, color=AZUL,
       ha="center")
a.text(3.6, 8.6, "muito rica em Met\n5,8–12%", fontsize=6.5, color="#8a4418")
a.text(3.6, 4.2, "moderadamente rica", fontsize=6.5, color="#8a4418")
a.set_xlabel("aminoácidos aromáticos, Phe + Tyr (%)")
a.set_ylabel("metionina (%)")
a.set_title("B  Classes de proteína de reserva por composição", loc="left",
            fontsize=9)
a.legend(frameon=False, fontsize=6.5, loc="upper right")
fig.tight_layout()
salvar(fig, "figura_07_hexamerinas")

print("\nfiguras 4 a 7 escritas em", FIG)
