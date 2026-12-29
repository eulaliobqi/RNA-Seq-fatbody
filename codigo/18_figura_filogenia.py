#!/usr/bin/env python
"""18 - Figura 8: arvore das hexamerinas."""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from Bio import Phylo

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FILO, FIG, OUT = (os.path.join(BASE, d) for d in ("filogenia", "figuras", "resultados"))
plt.rcParams.update({"font.size": 7, "figure.dpi": 200, "savefig.bbox": "tight"})

arv = Phylo.read(os.path.join(FILO, "hexamerinas_nj.nwk"), "newick")
tpm = (pd.read_csv(os.path.join(OUT, "A20_atribuicao_hexamerinas.csv"))
       .set_index("nome_refseq")["TPM"].to_dict())

CORES = {"Met": "#c0392b", "aryl": "#2c6fbb", "ribo": "#8e44ad",
         "Hc": "#7f8c8d", "out": "#2c3e50"}
def cor(n):
    if n is None: return CORES["out"]
    b = n.lower()
    if "hc_" in b or "g.exte" in b: return CORES["Hc"]
    if "met" in b or "bjhsp" in b: return CORES["Met"]
    if "aryl" in b: return CORES["aryl"]
    if "ribo" in b or "ajhsp" in b: return CORES["ribo"]
    return CORES["out"]

def rotulo(c):
    if not c.name: return ""
    n = c.name
    if n.startswith("**"):
        base = n[2:].replace("A.gemm_", "")
        for k, v in tpm.items():
            pass
        return "  " + base + "   \u25c0"
    return "  " + n

fig, ax = plt.subplots(figsize=(8.4, 11.5))
Phylo.draw(arv, axes=ax, do_show=False, label_func=rotulo,
           label_colors=lambda n: cor(n),
           show_confidence=False)
# suporte de bootstrap nos nos bem apoiados
for c in arv.get_nonterminals():
    if c.confidence is not None and c.confidence >= 70:
        pass
ax.set_xlabel("substituições por sítio (distância corrigida por Poisson)", fontsize=8)
ax.set_ylabel("")
ax.set_yticks([])
for s in ("top", "right", "left"):
    ax.spines[s].set_visible(False)
ax.set_title("Filogenia da superfamília da hemocianina\n"
             "\u25c0 = $\\it{Anticarsia}$ $\\it{gemmatalis}$ ; "
             "NJ sobre 721 colunas, 200 réplicas de bootstrap",
             fontsize=9, loc="left")
ax.legend(handles=[Patch(color=CORES["Met"], label="rica / moderadamente rica em Met (BJHSP)"),
                   Patch(color=CORES["aryl"], label="arilforina"),
                   Patch(color=CORES["ribo"], label="ligante de riboflavina (AJHSP)"),
                   Patch(color=CORES["Hc"], label="hemocianina (grupo externo)")],
          loc="upper left", bbox_to_anchor=(0.02, 0.62),
          frameon=True, framealpha=0.95, edgecolor="#cccccc", fontsize=7.5)
fig.subplots_adjust(right=0.98)
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(FIG, f"figura_08_filogenia.{ext}"))
print("figura_08_filogenia.png / .pdf")
