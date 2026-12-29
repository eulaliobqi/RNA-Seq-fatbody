#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
24 - Figuras do manuscrito, SO corpo gorduroso.

Bilingue: `python 24_figuras_CG_en.py [en|pt]`. Sem argumento, gera os dois.
Todo rotulo visivel passa por T(...), para que as duas versoes nao divirjam.

   SUPERSEDIDO em 29/12/2026 por codigo/41_figuras_revista.py, que gera as
   seis figuras do manuscrito no padrao da revista. Este script continua
   aqui pelo historico, mas escreve em figuras_v1/ para nao sobrescrever
   as figuras boas. Ver ESTADO.md.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os, re, json, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, "resultados"); SAI = os.path.join(OUT, "somente_CG")
IDIOMAS = sys.argv[1:] or ["en", "pt"]
LANG = "en"                      # redefinido no laco principal, no fim
FIG = None                       # idem

TXT = {
 # eixos e termos gerais
 "Genes ranked by abundance (log scale)": "Genes ordenados por abundância (escala log)",
 "Cumulative % of library TPM": "% acumulada do TPM da biblioteca",
 "TPM (log scale)": "TPM (escala log)",
 "% of library TPM (log scale)": "% do TPM da biblioteca (escala log)",
 "Percentage of library TPM (log scale)": "Porcentagem do TPM da biblioteca (escala log)",
 "TPM": "TPM",
 "genes": "genes",
 "of TPM": "do TPM",
 # titulos de painel
 "(A) Abundance is broadly distributed": "(A) A abundância é distribuída",
 "(B) The 15 most abundant transcripts": "(B) Os 15 transcritos mais abundantes",
 "Functional composition of the fat body library":
   "Composição funcional da biblioteca de corpo gorduroso",
 "(B) Compositional classes": "(B) Classes por composição",
 "(A) Protease-inhibitor families": "(A) Famílias de inibidor de protease",
 "(B) Protease families": "(B) Famílias de protease",
 "(C) Where the library invests": "(C) Onde a biblioteca investe",
 # legenda de categorias
 "Storage protein": "Proteína de reserva",
 "Translation": "Tradução",
 "Cuticular protein": "Proteína cuticular",
 "Unannotated": "Sem anotação",
 "Ribosomal protein": "Proteína ribossomal",
 "Storage protein (hexamerin)": "Proteína de reserva (hexamerina)",
 "Cuticular protein (integument)": "Proteína cuticular (integumento)",
 "Body-wall muscle": "Músculo da parede corporal",
 "Digestive-type protease": "Protease de tipo digestivo",
 "Protease inhibitor (all families)": "Inibidor de protease (todas as famílias)",
 "Arylphorin": "Arilforina",
 "Methionine-rich": "Rica em metionina",
 "Moderately Met-rich": "Moderadamente rica em Met",
 "Outside thresholds": "Fora dos limiares",
 "Aromatic residues, Phe + Tyr (mol %)": "Resíduos aromáticos, Phe + Tyr (mol %)",
 "Methionine (mol %)": "Metionina (mol %)",
 "arylphorin\nthreshold": "limiar de\narilforina",
 # nomes de familia de inibidor/protease
 "Serpin": "Serpina", "Kazal": "Kazal", "TIL / antitrypsin-like": "TIL / antitripsina-like",
 "Kunitz / BPTI": "Kunitz / BPTI", "I29 propeptide (cathepsin)": "Pró-domínio I29 (catepsina)",
 "WAP": "WAP", "Thyroglobulin type 1": "Tireoglobulina tipo 1", "Pacifastin": "Pacifastina",
 "Cystatin": "Cistatina", "Antistasin": "Antistasina", "α2-macroglobulin": "α2-macroglobulina",
 "Trypsin-like (PF00089)": "Tipo tripsina (PF00089)", "CLIP-domain": "Com domínio CLIP",
 "Peptidase C1 (cathepsin)": "Peptidase C1 (catepsina)",
 "Carboxypeptidase (M14)": "Carboxipeptidase (M14)",
 "Aminopeptidase (M1)": "Aminopeptidase (M1)", "Peptidase M13": "Peptidase M13",
 # painel C e cluster
 "Storage\nprotein": "Proteína\nde reserva",
 "Protease\ninhibitor": "Inibidor de\nprotease",
 "Digestive\nprotease": "Protease\ndigestiva",
 "top gene: rank": "posição",
 "Cluster": "Agrupamento",
 "of library": "da biblioteca",
 "Position on": "Posição em",
 "kb from first gene in cluster": "kb a partir do primeiro gene do agrupamento",
 "unannotated": "sem anotação",
 # nomes de produto RefSeq que aparecem como rotulo de figura
 "alpha-crystallin A chain": "cadeia A de alfa-cristalina",
 "troponin C": "troponina C",
 "elongation factor 1-alpha": "fator de elongação 1-alfa",
 "heat shock protein cognate": "cognata de choque térmico",
 "tubulin alpha": "tubulina alfa",
 # filogenia
 "Substitutions per site (Poisson-corrected distance)":
   "Substituições por sítio (distância corrigida por Poisson)",
 "Methionine-rich (BJHSP)": "Rica em metionina (BJHSP)",
 "Riboflavin-binding (AJHSP)": "Ligante de riboflavina (AJHSP)",
 "Haemocyanin (outgroup)": "Hemocianina (grupo externo)",
}
def T(s_):
    """traduz um rotulo; em ingles devolve como esta"""
    if LANG == "en":
        return s_
    return TXT.get(s_, s_)
def N(v, casas=0):
    """numero no formato do idioma (ponto de milhar / virgula decimal em pt)"""
    t = f"{v:,.{casas}f}"
    if LANG == "pt":
        t = t.replace(",", "\u00a0")
        if casas: t = t[::-1].replace(".", ",", 1)[::-1]
    else:
        t = t.replace(",", "\u00a0")
    return t
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans",
                     "axes.linewidth": 0.9, "savefig.dpi": 300,
                     "savefig.bbox": "tight", "savefig.facecolor": "white"})
FB, AC, GY, RD, PU = "#e07b39", "#2c6fbb", "#9a9a9a", "#c0392b", "#8e44ad"
MM = 1/25.4; W2 = 180*MM
def salvar(fig, n):
    for e in ("tif","pdf","png"): fig.savefig(os.path.join(FIG, f"{n}.{e}"))
    plt.close(fig); print("  "+n)

def gera():
    tpm = pd.read_csv(os.path.join(OUT,"tpm_todas_bibliotecas.csv"), index_col=0)["ID-18"]
    TOT = tpm.sum(); s = tpm.sort_values(ascending=False)
    G = json.load(open(os.path.join(SAI,"perfil_geral.json")))
    top15 = pd.read_csv(os.path.join(SAI,"top15.csv"), index_col=0)

    # ============ FIGURA 1 - estrutura de abundancia ============
    fig = plt.figure(figsize=(W2, W2*0.46))
    gs = fig.add_gridspec(1,2, width_ratios=[1,1.3], wspace=0.30)
    ax = fig.add_subplot(gs[0,0])
    cum = 100*s.cumsum()/TOT
    ax.plot(np.arange(1,len(s)+1), cum, color=FB, lw=2.2)
    for frac,lab in [(50,"50%"),(90,"90%")]:
        n = int((cum<frac).sum())+1
        ax.plot([n,n],[0,frac], color=GY, lw=1.0, ls=":")
        ax.plot([1,n],[frac,frac], color=GY, lw=1.0, ls=":")
        ax.annotate(f"{n} {T('genes')}\n= {lab} {T('of TPM')}", xy=(n,frac), xytext=(n*1.5, frac-22),
                    fontsize=7.2, color="#333",
                    arrowprops=dict(arrowstyle="->", color=GY, lw=0.9))
    ax.set_xscale("log"); ax.set_xlim(1,2e4); ax.set_ylim(0,101)
    ax.set_xlabel(T("Genes ranked by abundance (log scale)"))
    ax.set_ylabel(T("Cumulative % of library TPM"))
    ax.set_title(T("(A) Abundance is broadly distributed"), fontsize=9, loc="left", weight="bold")
    for sp in ("top","right"): ax.spines[sp].set_visible(False)

    ax = fig.add_subplot(gs[0,1])
    t = top15.iloc[::-1]
    def curto(n, g):
        n = str(n)
        n = (n.replace("basic juvenile hormone-suppressible protein ","BJHSP")
              .replace("uncharacterized LOC", T("unannotated")+" LOC")
              .replace("unannotated LOC", T("unannotated")+" LOC"))
        if LANG == "pt":
            for en_, pt_ in TXT.items():
                if en_ in n: n = n.replace(en_, pt_)
        return n[:40]
    cores = []
    for g, r in t.iterrows():
        nm = str(r.nome_refseq).lower()
        cores.append(FB if "juvenile" in nm else
                     AC if re.match(r"rp[ls]|eef|tua", nm) else
                     PU if "cpr" in nm else
                     GY if "unannotated" in nm or "uncharacterized" in nm else "#555")
    ax.barh(range(len(t)), t.TPM, color=cores, height=0.74)
    ax.set_yticks(range(len(t)))
    ax.set_yticklabels([curto(r.nome_refseq,g) for g,r in t.iterrows()], fontsize=6.9)
    ax.set_xlabel(T("TPM"))
    ax.set_title(T("(B) The 15 most abundant transcripts"), fontsize=9, loc="left", weight="bold")
    ax.legend(handles=[Patch(color=FB,label=T("Storage protein")),
                       Patch(color=AC,label=T("Translation")),
                       Patch(color=PU,label=T("Cuticular protein")),
                       Patch(color=GY,label=T("Unannotated"))],
              fontsize=6.8, frameon=False, loc="lower right")
    for i,(g,r) in enumerate(t.iterrows()):
        ax.text(r.TPM+450, i, N(r.TPM), va="center", fontsize=6.2, color="#444")
    ax.set_xlim(0, 37000)
    for sp in ("top","right"): ax.spines[sp].set_visible(False)
    fig.tight_layout(); salvar(fig,"Figure_1_abundance_structure")

    # ============ FIGURA 2 - composicao funcional ============
    comp = pd.read_csv(os.path.join(SAI,"composicao.csv"))
    EN = {"proteína ribossomal":"Ribosomal protein",
          "proteína de reserva (hexamerina)":"Storage protein (hexamerin)",
          "proteína cuticular (integumento)":"Cuticular protein (integument)",
          "músculo da parede corporal":"Body-wall muscle",
          "protease de tipo digestivo":"Digestive-type protease"}
    EN = {k: T(v) for k, v in EN.items()}
    comp["rot"] = comp.grupo.map(EN)
    inib = pd.read_csv(os.path.join(SAI,"inibidores.csv"))
    extra = pd.DataFrame([{"rot":T("Protease inhibitor (all families)"),"n_genes":181,
                           "pct_da_biblioteca":0.933}])
    cc = pd.concat([comp[["rot","n_genes","pct_da_biblioteca"]], extra]) \
           .sort_values("pct_da_biblioteca")
    fig, ax = plt.subplots(figsize=(W2*0.72, W2*0.40))
    y = np.arange(len(cc))
    def _cor(r):
        if r in (T("Storage protein (hexamerin)"),): return FB
        if r in (T("Ribosomal protein"),): return AC
        if r in (T("Cuticular protein (integument)"),): return PU
        if r in (T("Protease inhibitor (all families)"),): return RD
        return GY
    cores = [_cor(r) for r in cc.rot]
    ax.barh(y, cc.pct_da_biblioteca, color=cores, height=0.66)
    ax.set_yticks(y); ax.set_yticklabels([f"{r}\n(n = {n})" for r,n in zip(cc.rot,cc.n_genes)],
                                          fontsize=7.4)
    ax.set_xscale("log"); ax.set_xlim(0.05, 90)
    ax.set_xlabel(T("Percentage of library TPM (log scale)"))
    for i,v in enumerate(cc.pct_da_biblioteca):
        ax.text(v*1.18, i, N(v,2)+"%", va="center", fontsize=7.4, weight="bold", color="#333")
    ax.set_title(T("Functional composition of the fat body library"), fontsize=9,
                 loc="left", weight="bold")
    for sp in ("top","right"): ax.spines[sp].set_visible(False)
    fig.tight_layout(); salvar(fig,"Figure_2_composition")

    # ============ FIGURA 3 - proteinas de reserva ============
    sup = pd.read_csv(os.path.join(OUT,"A9_superfamilia_hemocianina.csv"))
    atr = pd.read_csv(os.path.join(OUT,"A20_atribuicao_hexamerinas.csv"))
    hexa = sup[sup.classe.str.startswith("hexamerina")].copy()
    fig = plt.figure(figsize=(W2, W2*0.44))
    gs = fig.add_gridspec(1,2, width_ratios=[1.3,1.0], wspace=0.30)
    ax = fig.add_subplot(gs[0,0])
    pri = hexa.cromossomo.value_counts().idxmax()
    blo = hexa[hexa.cromossomo==pri].sort_values("inicio").reset_index(drop=True)
    grupo, atual = [], [0]
    for i in range(1,len(blo)):
        if blo.inicio[i]-blo.fim[i-1] < 100_000: atual.append(i)
        else: grupo.append(atual); atual=[i]
    grupo.append(atual)
    blo = blo.loc[max(grupo,key=len)].sort_values("inicio").reset_index(drop=True)
    x0 = blo.inicio.min(); niveis=[0.30,0.70,1.10,0.50,0.90]
    for i,r in blo.iterrows():
        a,b = (r.inicio-x0)/1e3,(r.fim-x0)/1e3
        ax.barh(0, max(b-a,0.6), left=a, height=0.30, color=FB, edgecolor="white", lw=0.7, zorder=3)
        nm = (str(r.nome_refseq).replace("basic juvenile hormone-suppressible protein ","BJHSP")
              .replace("acidic juvenile hormone-suppressible protein ","AJHSP")
              .replace("uncharacterized protein LOC","LOC")
              .replace("arylphorin subunit alpha","arylphorin α"))
        ax.annotate(f"{nm}\n{N(r.TPM_corpo_gorduroso)} TPM",
                    xy=((a+b)/2,0.16), xytext=((a+b)/2, niveis[i%5]), fontsize=6.4,
                    ha="center", va="bottom",
                    arrowprops=dict(arrowstyle="-", color=GY, lw=0.6, shrinkA=0, shrinkB=1))
    span=(blo.fim.max()-blo.inicio.min())/1e3; pct=100*blo.TPM_corpo_gorduroso.sum()/1e6
    ax.set_xlim(-span*0.10, span*1.12); ax.set_ylim(-0.35,1.56); ax.set_yticks([])
    ax.set_xlabel(f"{T('Position on')} {pri} ({T('kb from first gene in cluster')})")
    ax.set_title(f"(A) {T('Cluster')}: {len(blo)} {T('genes')}, {N(span,1)} kb, "
                 f"{N(pct,2)}% {T('of library')}",
                 fontsize=8.5, loc="left", weight="bold")
    for sp in ("top","right","left"): ax.spines[sp].set_visible(False)

    ax = fig.add_subplot(gs[0,1])
    CL = {"arilforina (>15% aromaticos)":(T("Arylphorin"),AC),
          "muito rica em Met (5,8-12%)":(T("Methionine-rich"),RD),
          "moderadamente rica em Met (3,4-5,4%)":(T("Moderately Met-rich"),"#e8a33d"),
          "fora dos limiares":(T("Outside thresholds"),GY)}
    for cl,(lab,cor) in CL.items():
        q = atr[atr.classe_por_composicao==cl]
        if len(q): ax.scatter(q.aromaticos_pct, q.Met_pct, s=24+11*np.log10(q.TPM+10),
                              color=cor, edgecolor="white", lw=0.7, label=lab, zorder=3)
    ax.axvline(15, color=AC, lw=1.5, ls="--")
    ax.axhspan(5.8,12, color=RD, alpha=0.10); ax.axhspan(3.4,5.4, color="#e8a33d", alpha=0.13)
    ax.text(15.3, 8.2, T("arylphorin\nthreshold"), fontsize=6.4, color=AC)
    ax.set_xlabel(T("Aromatic residues, Phe + Tyr (mol %)")); ax.set_ylabel(T("Methionine (mol %)"))
    ax.legend(fontsize=6.4, frameon=False, loc="upper left")
    ax.set_title(T("(B) Compositional classes"), fontsize=8.5, loc="left", weight="bold")
    for sp in ("top","right"): ax.spines[sp].set_visible(False)
    fig.tight_layout(); salvar(fig,"Figure_3_storage_proteins")

    # ============ FIGURA 5 - inibidores e proteases ============
    ti = pd.read_csv(os.path.join(SAI,"inibidores.csv"))
    tp_ = pd.read_csv(os.path.join(SAI,"proteases.csv"))
    dig = pd.read_csv(os.path.join(SAI,"proteases_digestivas.csv"), index_col=0)
    EN_I = {"serpina":"Serpin","Kazal":"Kazal","TIL / antitripsina-like":"TIL / antitrypsin-like",
            "Kunitz/BPTI":"Kunitz / BPTI","pró-domínio I29":"I29 propeptide (cathepsin)",
            "WAP":"WAP","tireoglobulina tipo 1":"Thyroglobulin type 1","pacifastina":"Pacifastin",
            "cistatina":"Cystatin","antistasina":"Antistasin","α2-macroglobulina":"α2-macroglobulin"}
    EN_I = {k: T(v) for k, v in EN_I.items()}
    EN_P = {"tipo tripsina (PF00089)":"Trypsin-like (PF00089)","com domínio CLIP":"CLIP-domain",
            "peptidase C1 (catepsina)":"Peptidase C1 (cathepsin)",
            "carboxipeptidase M14":"Carboxypeptidase (M14)","aminopeptidase M1":"Aminopeptidase (M1)",
            "peptidase M13":"Peptidase M13"}
    EN_P = {k: T(v) for k, v in EN_P.items()}
    fig = plt.figure(figsize=(W2, W2*0.62))
    gs = fig.add_gridspec(2,2, width_ratios=[1.0,0.62], height_ratios=[1.35,1.0],
                          wspace=0.72, hspace=0.55)

    ax = fig.add_subplot(gs[0,0])
    d = ti.sort_values("TPM")
    ax.barh(range(len(d)), d.TPM, color=RD, height=0.70)
    ax.set_yticks(range(len(d)))
    ax.set_yticklabels([f"{EN_I.get(f,f)}  (n = {n})" for f,n in zip(d.grupo,d.n_genes)], fontsize=7)
    ax.set_xscale("log"); ax.set_xlim(1,9000); ax.set_xlabel(T("TPM (log scale)"))
    ax.set_title(T("(A) Protease-inhibitor families"), fontsize=8.5, loc="left", weight="bold")
    for i,v in enumerate(d.pct_da_biblioteca):
        ax.text(d.TPM.iloc[i]*1.2, i, N(v,3)+"%", va="center", fontsize=6.3, color="#444")
    for sp in ("top","right"): ax.spines[sp].set_visible(False)

    ax = fig.add_subplot(gs[1,0])
    d = tp_.sort_values("TPM")
    ax.barh(range(len(d)), d.TPM, color=AC, height=0.70)
    ax.set_yticks(range(len(d)))
    ax.set_yticklabels([f"{EN_P.get(f,f)}  (n = {n})" for f,n in zip(d.grupo,d.n_genes)], fontsize=7)
    ax.set_xscale("log"); ax.set_xlim(10,2e4); ax.set_xlabel(T("TPM (log scale)"))
    ax.set_title(T("(B) Protease families"), fontsize=8.5, loc="left", weight="bold")
    for sp in ("top","right"): ax.spines[sp].set_visible(False)

    ax = fig.add_subplot(gs[:,1])
    grupos = [T("Storage\nprotein"),T("Protease\ninhibitor"),T("Digestive\nprotease")]
    vals = [6.6023, 0.933, 0.1134]
    ranks = [1, 130, 363]
    bb = ax.bar(grupos, vals, color=[FB,RD,GY], width=0.6)
    ax.set_yscale("log"); ax.set_ylim(0.04,60)
    ax.set_ylabel(T("% of library TPM (log scale)"))
    ax.set_xticklabels(grupos, fontsize=7.4)
    ax.tick_params(axis="x", pad=3)
    for r,v,rk in zip(bb,vals,ranks):
        ax.text(r.get_x()+r.get_width()/2, v*1.9, N(v,2)+"%", ha="center",
                fontsize=7.6, weight="bold")
        ax.text(r.get_x()+r.get_width()/2, v*1.28, f"{T('top gene: rank')} {rk}", ha="center",
                fontsize=6.3, color="#555")
    ax.set_title(T("(C) Where the library invests"), fontsize=8.5, loc="left", weight="bold")
    for sp in ("top","right"): ax.spines[sp].set_visible(False)
    fig.tight_layout(); salvar(fig,"Figure_5_inhibitors_proteases")


for _lang in IDIOMAS:
    LANG = _lang
    FIG = os.path.join(BASE, "figuras_v1", "en" if _lang == "en" else "pt")
    os.makedirs(FIG, exist_ok=True)
    print(f"[{_lang}] -> {os.path.basename(FIG)}/")
    gera()
