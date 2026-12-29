# -*- coding: utf-8 -*-
"""
37 - Genomica comparativa e microssintenia do agrupamento de hexamerinas
     (pedido 2 do editor) + figura.

Entrada: dados/sintenia_bruta.json (ortologos reciprocos e posicoes, do
servidor), dados/teste_sintenia.json e dados/teste_cluster7.json (permutacao).

   SUPERSEDIDO em 29/12/2026 por codigo/41_figuras_revista.py, que gera as
   seis figuras do manuscrito no padrao da revista. Este script continua
   aqui pelo historico, mas escreve em figuras_v1/ para nao sobrescrever
   as figuras boas. Ver ESTADO.md.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os, io, json
import pandas as pd, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT  = os.path.join(BASE, "resultados", "sintenia"); os.makedirs(OUT, exist_ok=True)

NOME = {"GCF_050436995.1":"Anticarsia gemmatalis","Anticarsia_gemmatalis":"Anticarsia gemmatalis",
        "GCF_030705265.1":"Helicoverpa armigera","GCF_023101765.2":"Spodoptera frugiperda",
        "GCF_003590095.1":"Trichoplusia ni","GCF_030269925.1":"Bombyx mori",
        "GCF_014839805.1":"Manduca sexta","GCA_902829305.4":"Spodoptera exigua"}
# ordem filogenetica aproximada (Noctuoidea primeiro, depois Bombycoidea)
ORDEM = ["Anticarsia_gemmatalis","GCF_030705265.1","GCF_023101765.2",
         "GCF_003590095.1","GCF_014839805.1","GCF_030269925.1"]

sint = json.load(io.open(os.path.join(BASE,"dados","sintenia_bruta.json"), encoding="utf-8"))
tst  = json.load(io.open(os.path.join(BASE,"dados","teste_sintenia.json"), encoding="utf-8"))
c7   = json.load(io.open(os.path.join(BASE,"dados","teste_cluster7.json"), encoding="utf-8"))

linhas = []
for acc in ORDEM:
    if acc not in sint: continue
    d = sint[acc]
    bl = d.get("blocos") or []
    if acc == "Anticarsia_gemmatalis":
        # o agrupamento contiguo, sem o gene distante
        linhas.append(dict(especie=NOME[acc], acesso="GCF_050436995.1",
            n_RBH_total=None, n_reserva=10, n_no_maior_bloco=7,
            scaffold="NC_134760.1", extensao_pb=c7["extensao_obs"],
            genes_no_intervalo=c7["genes_no_intervalo"],
            mediana_nula_pb=c7["mediana_nula"], p_permutacao=c7["p"]))
        continue
    if not bl: continue
    b = bl[0]; t = tst.get(acc, {})
    linhas.append(dict(especie=NOME.get(acc, acc), acesso=acc,
        n_RBH_total=d["n_rbh_total"], n_reserva=d["n_reserva_com_ortologo"],
        n_no_maior_bloco=b["n"], scaffold=b["scaffold"], extensao_pb=b["extensao"],
        genes_no_intervalo=b.get("genes_no_intervalo"),
        mediana_nula_pb=t.get("mediana_nula"), p_permutacao=t.get("p_unilateral")))
t = pd.DataFrame(linhas)
t["compactacao_x"] = (t.mediana_nula_pb / t.extensao_pb).round(0)
t.to_csv(os.path.join(OUT,"F01_microssintenia.csv"), index=False, encoding="utf-8")
print("MICROSSINTENIA DO AGRUPAMENTO DE PROTEINAS DE RESERVA\n")
print(f"{'espécie':24s} {'ortól.':>7s} {'bloco':>6s} {'extensão':>11s} "
      f"{'genes int.':>10s} {'×compacto':>10s} {'p':>9s}")
for _, r in t.iterrows():
    print(f"{r.especie:24s} {str(r.n_reserva)+'/10':>7s} {int(r.n_no_maior_bloco):6d} "
          f"{int(r.extensao_pb):11,} {str(r.genes_no_intervalo):>10s} "
          f"{('' if pd.isna(r.compactacao_x) else f'{int(r.compactacao_x)}x'):>10s} "
          f"{('' if pd.isna(r.p_permutacao) else f'{r.p_permutacao:.1e}'):>9s}")

# ---------------------------------------------------------------- figura
TXT = {"en": dict(tit="Genomic clustering of storage-protein genes, scaled to span",
                  leg="\u25be = minus strand \u00b7 each block = one reciprocal "
                      "storage-protein ortholog \u00b7 true span at right",
                  genes="genes"),
       "pt": dict(tit="Agrupamento gen\u00f4mico das prote\u00ednas de reserva, "
                      "normalizado por extens\u00e3o",
                  leg="\u25be = fita negativa \u00b7 cada bloco = um ort\u00f3logo "
                      "rec\u00edproco de prote\u00edna de reserva \u00b7 a extens\u00e3o "
                      "real est\u00e1 \u00e0 direita",
                  genes="genes")}

def desenha(lang):
    L = TXT[lang]
    fig, ax = plt.subplots(figsize=(9.0, 4.2))
    y = 0; yt, yl = [], []
    for _, r in t.iterrows():
        acc = r.acesso
        d = sint.get("Anticarsia_gemmatalis" if acc == "GCF_050436995.1" else acc, {})
        # sempre so o scaffold do bloco: em A. gemmatalis ha um par em outro
        # cromossomo, a 13,4 Mb, que achataria a escala
        orts = [o for o in d.get("ortologos", []) if o["scaffold"] == r.scaffold]
        if acc == "GCF_050436995.1":
            # LOC142979323 esta no mesmo cromossomo, mas 444 kb adiante do
            # agrupamento: fica de fora da figura, que mostra o bloco contiguo
            orts = [o for o in orts if o["gene_ag"] != "LOC142979323"]
        if not orts: continue
        orts = sorted(orts, key=lambda x: x["inicio"])
        i0 = orts[0]["inicio"]; ext = max(o["fim"] for o in orts) - i0
        esc = 1.0 / max(ext, 1)
        ax.plot([0, 1], [y, y], color="#b9c2cc", lw=1.4, zorder=1,
                solid_capstyle="round")
        for o in orts:
            x0 = (o["inicio"] - i0) * esc
            w  = max((o["fim"] - o["inicio"]) * esc, 0.010)
            cor = "#1f4e79" if acc == "GCF_050436995.1" else "#4a7ba7"
            ax.add_patch(Rectangle((x0, y - 0.17), w, 0.34, facecolor=cor,
                                   edgecolor="white", lw=0.7, zorder=3))
            if o["fita"] == "-":
                ax.plot(x0 + w/2, y + 0.30, marker="v", ms=3.1,
                        color="#5d6d7e", zorder=4)
        g, e = r.especie.split()[0], r.especie.split()[1]
        yt.append(y); yl.append(f"$\\it{{{g[0]}.\\ {e}}}$")
        ax.text(1.03, y, f"{int(r.n_no_maior_bloco)} {L['genes']} \u00b7 "
                f"{int(r.extensao_pb)/1000:.1f} kb", va="center",
                fontsize=8.0, color="#3b4a59")
        y -= 1
    ax.set_yticks(yt); ax.set_yticklabels(yl, fontsize=9.2)
    ax.set_xticks([]); ax.set_xlim(-0.03, 1.33); ax.set_ylim(y + 0.5, 0.7)
    for sp in ("top", "right", "bottom", "left"): ax.spines[sp].set_visible(False)
    ax.set_title(L["tit"], fontsize=10.4, pad=10, color="#1b2838")
    ax.text(0, y + 0.35, L["leg"], fontsize=7.6, color="#5d6d7e")
    plt.tight_layout()
    pa = os.path.join(BASE, "figuras_v1", "en" if lang == "en" else "pt")
    os.makedirs(pa, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(pa, f"fig_sintenia.{ext}"), dpi=300,
                    bbox_inches="tight")
    plt.close(fig)

for _l in ("en", "pt"): desenha(_l)
print(f"\n-> {OUT}/F01_microssintenia.csv e figuras_en|pt/fig_sintenia.png")
