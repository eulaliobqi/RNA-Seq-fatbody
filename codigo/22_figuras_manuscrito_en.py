#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
22 - Figura 4 (filogenia) do manuscrito, rotulos em ingles.

NOTA: as demais figuras migraram para 24_figuras_CG_en.py quando o
trabalho passou a ser so do corpo gorduroso (28/12/2026). Este script
gera APENAS a arvore, que nao usa as bibliotecas de intestino.

Frontiers: 300 dpi, RGB, largura 85 mm (1 coluna) ou 180 mm (2 colunas),
altura <= 1 pagina, menor texto >= 8 pt, linhas >= 2 pt, paineis (A), (B)...
Saida em .tif (formato aceito) e .pdf.

   SUPERSEDIDO em 29/12/2026 por codigo/41_figuras_revista.py, que gera as
   seis figuras do manuscrito no padrao da revista. Este script continua
   aqui pelo historico, mas escreve em figuras_v1/ para nao sobrescrever
   as figuras boas. Ver ESTADO.md.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, "resultados")
import sys
IDIOMAS = sys.argv[1:] or ["en", "pt"]
LANG, FIG = "en", None
TXT = {
 "Substitutions per site (Poisson-corrected distance)":
   "Substituições por sítio (distância corrigida por Poisson)",
 "Methionine-rich (BJHSP)": "Rica em metionina (BJHSP)",
 "Arylphorin": "Arilforina",
 "Riboflavin-binding (AJHSP)": "Ligante de riboflavina (AJHSP)",
 "Haemocyanin (outgroup)": "Hemocianina (grupo externo)",
}
def T(x): return x if LANG == "en" else TXT.get(x, x)
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans",
                     "axes.linewidth": 0.9, "savefig.dpi": 300,
                     "savefig.bbox": "tight", "savefig.facecolor": "white"})
FB, MGC, GY, RD = "#e07b39", "#2c6fbb", "#8a8a8a", "#c0392b"   # fat body / midgut
MM = 1 / 25.4
W1, W2 = 85 * MM, 180 * MM

def salvar(fig, nome):
    for ext in ("tif", "pdf", "png"):
        fig.savefig(os.path.join(FIG, f"{nome}.{ext}"))
    plt.close(fig)
    print(f"  {nome}")

# =====================================================================
# FIGURA 4 - filogenia das hexamerinas (rotulos em ingles)
# =====================================================================
from Bio import Phylo
def gera():
    arv = Phylo.read(os.path.join(BASE, "filogenia", "hexamerinas_nj.nwk"), "newick")
    CORES = {"met": RD, "aryl": MGC, "ribo": "#8e44ad", "hc": GY}
    def cor(n):
        if n is None: return "#2c3e50"
        b = n.lower()
        if "hc_" in b or "g.exte" in b: return CORES["hc"]
        if "met" in b or "bjhsp" in b:  return CORES["met"]
        if "aryl" in b:                 return CORES["aryl"]
        if "ribo" in b or "ajhsp" in b: return CORES["ribo"]
        return "#2c3e50"
    def rot(c):
        if not c.name: return ""
        n = c.name
        if n.startswith("**"):
            return "  " + n[2:].replace("A.gemm_gene-LOC1429", "A. gemmatalis ") + "  \u25c0"
        return "  " + n.replace("_", " ")
    fig, ax = plt.subplots(figsize=(W2, W2 * 1.18))
    Phylo.draw(arv, axes=ax, do_show=False, label_func=rot,
               label_colors=lambda n: cor(n), show_confidence=False)
    ax.set_xlabel(T("Substitutions per site (Poisson-corrected distance)"), fontsize=8)
    ax.set_ylabel(""); ax.set_yticks([])
    for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
    ax.legend(handles=[Patch(color=CORES["met"], label=T("Methionine-rich (BJHSP)")),
                       Patch(color=CORES["aryl"], label=T("Arylphorin")),
                       Patch(color=CORES["ribo"], label=T("Riboflavin-binding (AJHSP)")),
                       Patch(color=CORES["hc"], label=T("Haemocyanin (outgroup)"))],
              loc="upper left", bbox_to_anchor=(0.02, 0.60), frameon=True,
              framealpha=0.95, edgecolor="#cccccc", fontsize=8)
    fig.tight_layout()
    salvar(fig, "Figure_4_phylogeny")


for _l in IDIOMAS:
    LANG = _l
    FIG = os.path.join(BASE, "figuras_v1", "en" if _l == "en" else "pt")
    os.makedirs(FIG, exist_ok=True)
    print(f"[{_l}] -> {os.path.basename(FIG)}/")
    gera()
