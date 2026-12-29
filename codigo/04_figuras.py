#!/usr/bin/env python
"""Figuras do artigo exploratorio do corpo gorduroso (ID-18)."""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, "resultados")
FIG = os.path.join(BASE, "figuras")
os.makedirs(FIG, exist_ok=True)

tpm = pd.read_csv(os.path.join(OUT, "tpm_todas_bibliotecas.csv"), index_col=0)
INT = [c for c in tpm.columns if c != "ID-18"]
tab = pd.read_csv(os.path.join(OUT, "corpo_gorduroso_vs_intestino.csv"), index_col=0)

CG_COR, INT_COR = "#C4762A", "#3A7CA5"
NOMES = {
    "gene-LOC142979297": "hexamerina 1", "gene-LOC142979283": "hexamerina 2",
    "gene-LOC142976192": "hexamerina 3", "gene-CPR21": "CPR21 (cutícula)",
    "gene-CPR1": "CPR1 (cutícula)", "gene-Hexo1": "Hexo1",
    "gene-LOC142977501": "HSP20", "gene-eEF1alpha1": "eEF1α1",
}

# ------------------------- Figura 1 -----------------------------------------
fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8))

ax = axes[0]
det = (tpm > 1).sum(axis=0)
cores = [CG_COR if c == "ID-18" else INT_COR for c in tpm.columns]
ax.bar(range(len(det)), det.values, color=cores, edgecolor="black", lw=.4)
ax.set_xticks(range(len(det)))
ax.set_xticklabels([c.replace("ID-", "") for c in tpm.columns])
ax.set_xlabel("biblioteca")
ax.set_ylabel("genes com TPM > 1")
ax.set_title("A. Genes detectados", loc="left", fontsize=11)
ax.set_ylim(0, det.max() * 1.22)
ax.annotate("corpo gorduroso", xy=(12, det["ID-18"]), xytext=(8.3, det.max() * 1.13),
            color=CG_COR, fontsize=9, ha="center",
            arrowprops=dict(arrowstyle="->", color=CG_COR, lw=1))

ax = axes[1]
cg = tpm["ID-18"].sort_values(ascending=False).head(15)[::-1]
rot = [NOMES.get(g, g.replace("gene-", "")) for g in cg.index]
ax.barh(range(len(cg)), cg.values / 1000, color=CG_COR, edgecolor="black", lw=.4)
ax.set_yticks(range(len(cg))); ax.set_yticklabels(rot, fontsize=8)
ax.set_xlabel("TPM × 10³")
ax.set_title("B. 15 genes mais expressos\nno corpo gorduroso", loc="left", fontsize=11)

ax = axes[2]
x = np.log10(tab["TPM_mediana_intestino"] + 1)
y = np.log10(tab["TPM_corpo_gorduroso"] + 1)
alto = (tab["log2_razao"] >= 2) & tab["acima_de_todo_o_intestino"]
baixo = (tab["log2_razao"] <= -2) & tab["abaixo_de_todo_o_intestino"]
ax.scatter(x[~(alto | baixo)], y[~(alto | baixo)], s=5, color="#BBBBBB", lw=0)
ax.scatter(x[alto], y[alto], s=7, color=CG_COR, lw=0,
           label=f"mais alto no corpo gorduroso ({int(alto.sum())})")
ax.scatter(x[baixo], y[baixo], s=7, color=INT_COR, lw=0,
           label=f"mais alto no intestino ({int(baixo.sum())})")
lim = [0, max(x.max(), y.max()) * 1.05]
ax.plot(lim, lim, color="black", lw=.6, ls="--")
for g, lab in NOMES.items():
    if g in tab.index:
        ax.annotate(lab, (x[g], y[g]), fontsize=7,
                    xytext=(4, 3), textcoords="offset points")
ax.set_xlabel("log₁₀(TPM mediano no intestino médio + 1)")
ax.set_ylabel("log₁₀(TPM no corpo gorduroso + 1)")
ax.set_title("C. Corpo gorduroso × intestino médio", loc="left", fontsize=11)
ax.legend(fontsize=7.5, frameon=True, framealpha=.9, loc="lower right")

fig.suptitle("Transcriptoma do corpo gorduroso de larva de $A.$ $gemmatalis$ "
             "(uma biblioteca, sem réplica)", y=1.02, fontsize=12)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(FIG, f"figura_01_perfil.{ext}"), dpi=200, bbox_inches="tight")
plt.close(fig)

# ------------------------- Figura 2: Pfam -----------------------------------
pa = pd.read_csv(os.path.join(OUT, "enriquecimento_pfam_alto_no_corpo_gorduroso_sobre.csv")).head(12)
pb = pd.read_csv(os.path.join(OUT, "enriquecimento_pfam_baixo_no_corpo_gorduroso_sobre.csv")).head(12)
fig, ax = plt.subplots(figsize=(8.5, 6))
pa = pa.iloc[::-1]; pb = pb.iloc[::-1]
razao_a = np.minimum(pa["razao"].replace(np.inf, np.nan).fillna(
    pa["razao"].replace(np.inf, np.nan).max() * 1.2), 60)
razao_b = np.minimum(pb["razao"].replace(np.inf, np.nan).fillna(
    pb["razao"].replace(np.inf, np.nan).max() * 1.2), 60)
y1 = np.arange(len(pa)); y2 = np.arange(len(pb)) + len(pa) + 1.5
ax.barh(y1, razao_a, color=CG_COR, edgecolor="black", lw=.4)
ax.barh(y2, -razao_b, color=INT_COR, edgecolor="black", lw=.4)
ax.set_yticks(np.concatenate([y1, y2]))
ax.set_yticklabels(list(pa["termo"]) + list(pb["termo"]), fontsize=8.5)
ax.axvline(0, color="black", lw=.8)
ax.set_xlabel("razão de chances (escala truncada em 60; ∞ desenhado no máximo)")
ax.set_title("Domínios Pfam super-representados\n"
             "laranja: mais altos no corpo gorduroso · azul: mais altos no intestino médio",
             loc="left", fontsize=11)
xt = ax.get_xticks()
ax.set_xticks(xt); ax.set_xticklabels([f"{abs(t):.0f}" for t in xt])
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(FIG, f"figura_02_pfam.{ext}"), dpi=200, bbox_inches="tight")
plt.close(fig)

# ------------------------- Figura 3: marcadores -----------------------------
pfam = pd.read_csv(os.path.join(BASE, "dados", "gene_to_pfam.csv"))
por_dom = {d: sorted(set(g["gene_id"]) & set(tab.index))
           for d, g in pfam.groupby("pfam_id")}
marc = {
    "reserva (hexamerinas)": por_dom.get("Hemocyanin_M", []),
    "cutícula (Chitin_bind_4)": por_dom.get("Chitin_bind_4", []),
    "tripsinas (Trypsin)": por_dom.get("Trypsin", []),
    "lipases (Lipase)": por_dom.get("Lipase", []),
}
fig, axes = plt.subplots(1, len(marc), figsize=(4 * len(marc), 4))
for ax, (nome, genes) in zip(np.atleast_1d(axes), marc.items()):
    genes = [g for g in genes if g in tpm.index]
    if not genes:
        ax.axis("off"); continue
    v_int = tpm.loc[genes, INT].median(axis=1).values
    v_cg = tpm.loc[genes, "ID-18"].values
    ax.boxplot([np.log10(v_int + 1)], positions=[0], widths=.5,
               patch_artist=True,
               boxprops=dict(facecolor=INT_COR, alpha=.6),
               medianprops=dict(color="black"))
    ax.scatter(np.random.normal(0, .06, len(v_int)), np.log10(v_int + 1),
               s=10, color=INT_COR, alpha=.7, lw=0)
    ax.boxplot([np.log10(v_cg + 1)], positions=[1], widths=.5, patch_artist=True,
               boxprops=dict(facecolor=CG_COR, alpha=.6),
               medianprops=dict(color="black"))
    ax.scatter(np.random.normal(1, .06, len(v_cg)), np.log10(v_cg + 1), s=18,
               color=CG_COR, edgecolor="black", lw=.5, zorder=3)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["intestino\nmédio (12)", "corpo\ngorduroso (1)"], fontsize=9)
    ax.set_ylabel("log₁₀(TPM + 1)")
    ax.set_title(f"{nome}\n({len(genes)} genes)", fontsize=10, loc="left")
fig.suptitle("Marcadores de tecido", y=1.03, fontsize=12)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(FIG, f"figura_03_marcadores.{ext}"), dpi=200, bbox_inches="tight")
plt.close(fig)
print("figuras escritas em", FIG)
