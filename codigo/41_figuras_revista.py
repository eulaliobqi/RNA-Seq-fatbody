# -*- coding: utf-8 -*-
"""
41 - Gera as SEIS figuras do manuscrito, em ordem de aparicao, no padrao
     Comparative Biochemistry and Physiology Part D (Elsevier).

Substitui as figuras de 22_figuras_manuscrito_en.py, 24_figuras_CG_en.py e a
metade grafica de 37_sintenia.py, que ficaram com quatro defeitos reais:

  1. NUMERO DIGITADO A MAO. A Figura 2 trazia "n = 181" inibidores e a Figura 5
     trazia 0,11% / posicao 363 para as proteases digestivas. Sao os valores de
     ANTES da correcao das onze serpinas (28/12). A fonte canonica diz 187
     genes e 0,0763% / posicao 384; o texto e a Tabela 4 ja tinham sido
     corrigidos, as figuras nao. Aqui nenhum numero e digitado: todos saem de
     FAMILIAS_resumo.json e dos CSV, e o script aborta se divergirem.
  2. FIGURA 4 ERA A ARVORE ERRADA. Desenhava hexamerinas_nj.nwk (neighbour-
     joining) enquanto o texto e a propria legenda descrevem a arvore de maxima
     verossimilhanca do IQ-TREE (Q.PFAM+F+R4, lnL -41.478,26) e dizem que os
     nos trazem SH-aLRT / bootstrap ultrarrapido - que a figura nao mostrava.
     Agora desenha hexamerinas_ml.treefile, com o suporte.
  3. ROTULO AMBIGUO. Dois genes diferentes apareciam ambos como "BJHSP2".
     Quem compartilha nome de produto RefSeq recebe o locus entre parenteses.
  4. FORMA. Type 3 font no PDF (a Elsevier pede fonte embutida), texto de 6,2 pt,
     paleta nao segura para daltonismo, Figura 6 fora da convencao de nome.

Uso:  python codigo/41_figuras_revista.py [en|pt]      (sem argumento: os dois)
"""
import sys
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os, io, json, re
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle
from Bio import Phylo

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES  = os.path.join(BASE, "resultados")
CG   = os.path.join(RES, "somente_CG")
IDIOMAS = [a for a in sys.argv[1:] if a in ("en", "pt")] or ["en", "pt"]
LANG, FIG = "en", None

# ---------------------------------------------------------------- tipografia
# Elsevier: largura de 1 coluna 90 mm, 1,5 coluna 140 mm, 2 colunas 190 mm;
# altura maxima 240 mm. Fonte sem serifa embutida (fonttype 42 = TrueType, nao
# Type 3, que a Elsevier recusa). Nada abaixo de 7 pt.
MM  = 1 / 25.4
W1, W15, W2 = 90 * MM, 140 * MM, 190 * MM
H_MAX = 235 * MM
PT_MIN, PT_EIXO, PT_TIT, PT_LET = 7.0, 8.0, 8.0, 9.5
FAMILIA = "Arial" if "Arial" in {f.name for f in
          matplotlib.font_manager.fontManager.ttflist} else "DejaVu Sans"
plt.rcParams.update({
    "font.family": FAMILIA, "font.size": PT_EIXO,
    "axes.labelsize": PT_EIXO, "axes.titlesize": PT_TIT,
    "xtick.labelsize": PT_MIN + 0.3, "ytick.labelsize": PT_MIN + 0.3,
    "legend.fontsize": PT_MIN + 0.3,
    "axes.linewidth": 0.7, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "xtick.major.size": 2.6, "ytick.major.size": 2.6,
    "lines.linewidth": 1.4,
    "pdf.fonttype": 42, "ps.fonttype": 42,          # fonte embutida, nao Type 3
    "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
    "savefig.facecolor": "white", "figure.facecolor": "white",
})

# paleta Okabe-Ito: segura para as tres formas de daltonismo
RESERVA  = "#E69F00"   # laranja  - proteina de reserva
TRADUCAO = "#0072B2"   # azul     - tradução/ribossomo
CUTICULA = "#CC79A7"   # rosa     - proteina cuticular
INIBIDOR = "#D55E00"   # vermelho - inibidor de protease
PROTEASE = "#009E73"   # verde    - protease
MUSCULO  = "#56B4E9"   # azul claro
CINZA    = "#9A9A9A"   # nao anotado / fora de criterio
ESCURO   = "#4D4D4D"
GUIA     = "#BBBBBB"

TXT = {
 # eixos e termos gerais
 "Genes ranked by abundance (log scale)": "Genes ordenados por abundância (escala log)",
 "Cumulative % of library TPM": "% acumulada do TPM da biblioteca",
 "TPM": "TPM", "TPM (log scale)": "TPM (escala log)",
 "% of library TPM (log scale)": "% do TPM da biblioteca (escala log)",
 "Percentage of library TPM (log scale)": "Porcentagem do TPM da biblioteca (escala log)",
 "genes": "genes", "of TPM": "do TPM", "of library": "da biblioteca",
 "unannotated": "não anotado", "Cluster": "Agrupamento",
 "Position on": "Posição em", "kb from first gene in cluster": "kb do primeiro gene do agrupamento",
 # painel 1
 "Cumulative abundance distribution": "Distribuição acumulada da abundância",
 "The fifteen most abundant transcripts": "Os quinze transcritos mais abundantes",
 "Storage protein": "Proteína de reserva", "Translation": "Tradução",
 "Cuticular protein": "Proteína cuticular", "Unannotated": "Não anotado",
 "Other": "Outro",
 # painel 2
 "Functional composition of the library": "Composição funcional da biblioteca",
 "Ribosomal protein": "Proteína ribossomal",
 "Storage protein (hexamerin)": "Proteína de reserva (hexamerina)",
 "Cuticular protein (integument)": "Proteína cuticular (integumento)",
 "Body-wall muscle": "Músculo da parede corporal",
 "Protease inhibitor (all families)": "Inibidor de protease (todas as famílias)",
 "Digestive-type protease": "Protease de tipo digestivo",
 # painel 3
 "Genomic organisation of the principal cluster": "Organização genômica do agrupamento principal",
 "Compositional classes": "Classes de composição",
 "Arylphorin": "Arilforina", "Methionine-rich": "Rica em metionina",
 "Moderately Met-rich": "Moderadamente rica em Met",
 "Outside thresholds": "Fora dos limiares",
 "arylphorin threshold": "limiar de arilforina",
 "Aromatic residues, Phe + Tyr (mol %)": "Resíduos aromáticos, Phe + Tyr (mol %)",
 "Methionine (mol %)": "Metionina (mol %)",
 # painel 4
 "Substitutions per site": "Substituições por sítio",
 "Methionine-rich (BJHSP)": "Rica em metionina (BJHSP)",
 "Riboflavin-binding (AJHSP)": "Ligante de riboflavina (AJHSP)",
 "Haemocyanin (outgroup)": "Hemocianina (grupo externo)",
 "Other storage protein": "Outra proteína de reserva",
 "SH-aLRT / UFBoot at class-assigning nodes": "SH-aLRT / UFBoot nos nós que atribuem a classe",
 "SH-aLRT \u2265 80 and UFBoot \u2265 95": "SH-aLRT \u2265 80 e UFBoot \u2265 95",
 # painel 5
 "Protease-inhibitor families": "Famílias de inibidor de protease",
 "Protease families": "Famílias de protease",
 "Relative investment": "Investimento relativo",
 "Storage\nprotein": "Proteína\nde reserva",
 "Protease\ninhibitor": "Inibidor de\nprotease",
 "Digestive\nprotease": "Protease\ndigestiva",
 "top gene: rank": "gene mais alto: posição",
"Annotation coverage": "Cobertura da anotação",
 "Pfam domain": "Domínio Pfam", "GO term": "Termo GO",
 "KEGG orthologue": "Ortólogo KEGG",
 "informative RefSeq name": "Nome RefSeq informativo",
 "neither domain nor name": "Sem domínio e sem nome",
 "of the": "dos", "annotated genes": "genes anotados",
 "Both tests agree": "Os dois testes concordam", "sets": "conjuntos",
 "other sets": "demais conjuntos",
 "secretory / ER targeting": "secretório / direcionamento ao RE",
 "Odds ratio, over-representation (log scale)":
   "Razão de chances, sobre-representação (escala log)",
 "NES, permutation test": "NES, teste de permutação",
 "KEGG pathways enriched by both tests": "Vias KEGG enriquecidas nos dois testes",
 "genes above cut-off": "genes acima do corte",
 "one gene": "um gene", "family total": "total da família", "rank": "posição",
 "Serpin": "Serpina", "Kazal": "Kazal", "TIL / antitrypsin-like": "TIL / tipo antitripsina",
 "Kunitz / BPTI": "Kunitz / BPTI", "I29 propeptide (cathepsin)": "pró-domínio I29 (catepsina)",
 "WAP": "WAP", "Thyroglobulin type 1": "Tireoglobulina tipo 1", "Pacifastin": "Pacifastina",
 "Cystatin": "Cistatina", "Antistasin": "Antistasina", "\u03b12-macroglobulin": "\u03b12-macroglobulina",
 "Trypsin-like (PF00089)": "Tipo tripsina (PF00089)", "CLIP-domain": "Com domínio CLIP",
 "Peptidase C1 (cathepsin)": "Peptidase C1 (catepsina)",
 "Carboxypeptidase (M14)": "Carboxipeptidase (M14)",
 "Aminopeptidase (M1)": "Aminopeptidase (M1)", "Peptidase M13": "Peptidase M13",
 # painel 6
 "Microsynteny of the storage-protein cluster": "Microssintenia do agrupamento de proteínas de reserva",
 "minus strand": "fita negativa",
 "each block = one reciprocal orthologue": "cada bloco = um ortólogo recíproco",
 "rows scaled to their own span; true span at right":
   "linhas normalizadas pela própria extensão; a extensão real está à direita",
}
def T(s):
    return s if LANG == "en" else TXT.get(s, s)
def N(v, casas=0):
    t = f"{v:,.{casas}f}".replace(",", "\u2009")
    if LANG == "pt" and casas:
        t = t[::-1].replace(".", ",", 1)[::-1]
    return t

def painel(ax, letra, titulo=None, dx=-0.085, dy=1.045):
    """letra do painel em negrito fora da area de dados + titulo neutro"""
    ax.text(dx, dy, letra, transform=ax.transAxes, fontsize=PT_LET,
            fontweight="bold", va="bottom", ha="left")
    if titulo:
        ax.set_title(titulo, fontsize=PT_TIT, loc="left", pad=6)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)

def salvar(fig, nome):
    alt = fig.get_size_inches()[1]
    assert alt <= H_MAX + 1e-6, f"{nome}: {alt/MM:.0f} mm passa do limite de 235 mm"
    fig.savefig(os.path.join(FIG, nome + ".pdf"))                       # vetorial
    fig.savefig(os.path.join(FIG, nome + ".tif"), dpi=600,
                pil_kwargs={"compression": "tiff_lzw"})                 # bitmap
    fig.savefig(os.path.join(FIG, nome + ".png"), dpi=300)              # conferência
    plt.close(fig)
    print(f"   {nome}")

# =====================================================================
# FONTE CANONICA - nenhum numero destas figuras e digitado a mao
# =====================================================================
RESUMO = json.load(io.open(os.path.join(RES, "FAMILIAS_resumo.json"), encoding="utf-8"))
COMP   = pd.read_csv(os.path.join(CG, "composicao.csv"))
INIB   = pd.read_csv(os.path.join(CG, "inibidores.csv"))
PROT   = pd.read_csv(os.path.join(CG, "proteases.csv"))
TOP15  = pd.read_csv(os.path.join(CG, "top15.csv"), index_col=0)
TPM    = pd.read_csv(os.path.join(RES, "tpm_todas_bibliotecas.csv"), index_col=0)["ID-18"]
SUPER  = pd.read_csv(os.path.join(RES, "A9_superfamilia_hemocianina.csv"))
ATRIB  = pd.read_csv(os.path.join(RES, "A20_atribuicao_hexamerinas.csv"))
FAMGEN = pd.read_csv(os.path.join(RES, "FAMILIAS_GENES.csv"))   # uma linha por gene
GSEA   = pd.read_csv(os.path.join(RES, "enriquecimento", "B01_gsea_ranque_tpm.csv"))
ORA    = pd.read_csv(os.path.join(RES, "enriquecimento", "B02_ora_fisher.csv"))
KGSEA  = pd.read_csv(os.path.join(RES, "kegg", "E01_kegg_gsea.csv"))
KORA   = pd.read_csv(os.path.join(RES, "kegg", "E02_kegg_ora.csv"))
PFAM   = pd.read_csv(os.path.join(BASE, "dados", "gene_to_pfam.csv"))
GO2    = pd.read_csv(os.path.join(BASE, "dados", "gene_to_go_curado.csv"))
NOMES  = pd.read_csv(os.path.join(BASE, "dados", "gene_names_ncbi.csv"))

def _linha(grupo):
    q = COMP[COMP.grupo == grupo]
    assert len(q) == 1, f"composicao.csv: {grupo!r} aparece {len(q)}x"
    return q.iloc[0]

RESERVA_L = _linha("proteína de reserva (hexamerina)")
DIGEST_L  = _linha("protease de tipo digestivo")
INIB_N    = int(RESUMO["inibidores_genes_unicos"])
INIB_PCT  = float(RESUMO["inibidores_pct"])
INIB_POS  = int(INIB.melhor_posicao.min())

# travas contra a regressao que motivou este script
assert INIB_N == 187, f"inibidores_genes_unicos mudou para {INIB_N}"
assert abs(DIGEST_L.pct_da_biblioteca - 0.0763) < 1e-4, DIGEST_L.pct_da_biblioteca
assert int(DIGEST_L.melhor_posicao) == 384, DIGEST_L.melhor_posicao
assert INIB_N < INIB.n_genes.sum(), "o total unico tem de ser menor que a soma das familias"

# =====================================================================
def figura_1():
    """estrutura de abundancia: curva acumulada + quinze mais abundantes"""
    total = TPM.sum(); s = TPM.sort_values(ascending=False)
    fig = plt.figure(figsize=(W2, W2 * 0.42))
    gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.15], wspace=0.42)

    ax = fig.add_subplot(gs[0, 0])
    cum = 100 * s.cumsum() / total
    ax.plot(np.arange(1, len(s) + 1), cum, color=RESERVA, lw=2.0, solid_capstyle="round")
    # os dois rotulos ficam dentro do painel, abaixo da curva: antes o de 90%
    # transbordava e batia nos nomes de gene do painel B
    for frac, fx, fy in ((50, 2.6, -22), (90, 1.5, -38)):
        n = int((cum < frac).sum()) + 1
        ax.plot([n, n], [0, frac], color=GUIA, lw=0.8, ls=(0, (1.5, 1.5)), zorder=1)
        ax.plot([1, n], [frac, frac], color=GUIA, lw=0.8, ls=(0, (1.5, 1.5)), zorder=1)
        ax.annotate(f"{N(n)} {T('genes')}\n= {frac}% {T('of TPM')}", xy=(n, frac),
                    xytext=(n * fx, frac + fy), fontsize=PT_MIN, color=ESCURO,
                    ha="left", va="top",
                    arrowprops=dict(arrowstyle="-|>", color=ESCURO, lw=0.7,
                                    shrinkA=1, shrinkB=2, mutation_scale=7))
    ax.set_xscale("log"); ax.set_xlim(1, 2e4); ax.set_ylim(0, 101)
    ax.set_xlabel(T("Genes ranked by abundance (log scale)"))
    ax.set_ylabel(T("Cumulative % of library TPM"))
    painel(ax, "A", T("Cumulative abundance distribution"))

    ax = fig.add_subplot(gs[0, 1])
    t = TOP15.iloc[::-1]
    # rotulo: quem divide o nome de produto RefSeq recebe o locus - sem isso
    # dois genes diferentes apareciam ambos como "BJHSP2"
    repetido = TOP15.nome_refseq.value_counts()
    def rotulo(gid, nome):
        n = str(nome)
        if n.lower().startswith(("uncharacterized loc", "unannotated loc")):
            return n.split()[-1]                 # so o locus; a cor diz "nao anotado"
        n = (n.replace("basic juvenile hormone-suppressible protein ", "BJHSP")
              .replace("acidic juvenile hormone-suppressible protein ", "AJHSP"))
        if repetido.get(nome, 0) > 1:
            n += f" ({gid.replace('gene-', '')})"
        return n
    def cor(nome):
        b = str(nome).lower()
        if "juvenile" in b:                            return RESERVA
        if re.match(r"rp[ls]|eef|tua", b):             return TRADUCAO
        if "cpr" in b:                                 return CUTICULA
        if b.startswith(("uncharacterized", "unannotated")): return CINZA
        return ESCURO
    cores = [cor(r.nome_refseq) for _, r in t.iterrows()]
    ax.barh(range(len(t)), t.TPM, color=cores, height=0.72)
    ax.set_yticks(range(len(t)))
    ax.set_yticklabels([rotulo(g, r.nome_refseq) for g, r in t.iterrows()],
                       fontsize=PT_MIN)
    for i, (g, r) in enumerate(t.iterrows()):
        ax.text(r.TPM + 600, i, N(r.TPM), va="center", fontsize=PT_MIN - 0.2, color=ESCURO)
    ax.set_xlim(0, 39000); ax.set_xlabel(T("TPM"))
    ax.legend(handles=[Patch(color=RESERVA,  label=T("Storage protein")),
                       Patch(color=TRADUCAO, label=T("Translation")),
                       Patch(color=CUTICULA, label=T("Cuticular protein")),
                       Patch(color=CINZA,    label=T("Unannotated")),
                       Patch(color=ESCURO,   label=T("Other"))],
              fontsize=PT_MIN, frameon=False, loc="lower right",
              handlelength=1.1, handleheight=0.9, labelspacing=0.35)
    painel(ax, "B", T("The fifteen most abundant transcripts"), dx=-0.52)
    salvar(fig, "Figure_1_abundance_structure")

# =====================================================================
def figura_2():
    """composicao funcional; a linha dos inibidores vem do resumo canonico"""
    EN = {"proteína ribossomal": "Ribosomal protein",
          "proteína de reserva (hexamerina)": "Storage protein (hexamerin)",
          "proteína cuticular (integumento)": "Cuticular protein (integument)",
          "músculo da parede corporal": "Body-wall muscle",
          "protease de tipo digestivo": "Digestive-type protease"}
    COR = {"Ribosomal protein": TRADUCAO, "Storage protein (hexamerin)": RESERVA,
           "Cuticular protein (integument)": CUTICULA, "Body-wall muscle": MUSCULO,
           "Protease inhibitor (all families)": INIBIDOR,
           "Digestive-type protease": CINZA}
    d = COMP[["grupo", "n_genes", "pct_da_biblioteca"]].copy()
    d["chave"] = d.grupo.map(EN)
    d = pd.concat([d, pd.DataFrame([{"chave": "Protease inhibitor (all families)",
                                     "n_genes": INIB_N, "pct_da_biblioteca": INIB_PCT}])])
    d = d.sort_values("pct_da_biblioteca").reset_index(drop=True)

    fig, ax = plt.subplots(figsize=(W15, W15 * 0.52))
    y = np.arange(len(d))
    ax.barh(y, d.pct_da_biblioteca, color=[COR[k] for k in d.chave], height=0.64)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{T(k)}\n(n = {N(n)})" for k, n in zip(d.chave, d.n_genes)],
                       fontsize=PT_MIN + 0.3)
    ax.set_xscale("log"); ax.set_xlim(0.05, 90)
    ax.set_xlabel(T("Percentage of library TPM (log scale)"))
    for i, v in enumerate(d.pct_da_biblioteca):
        ax.text(v * 1.2, i, N(v, 2) + "%", va="center", fontsize=PT_MIN + 0.3,
                fontweight="bold", color=ESCURO)
    painel(ax, "", T("Functional composition of the library"), dx=-0.40)
    salvar(fig, "Figure_2_composition")

# =====================================================================
def figura_3():
    """repertorio de proteinas de reserva: agrupamento genomico + composicao"""
    hexa = SUPER[SUPER.classe.str.startswith("hexamerina")].copy()
    fig = plt.figure(figsize=(W2, W2 * 0.44))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.32, 1.0], wspace=0.26)

    ax = fig.add_subplot(gs[0, 0])
    pri = hexa.cromossomo.value_counts().idxmax()
    blo = hexa[hexa.cromossomo == pri].sort_values("inicio").reset_index(drop=True)
    grupos, atual = [], [0]
    for i in range(1, len(blo)):
        if blo.inicio[i] - blo.fim[i - 1] < 100_000: atual.append(i)
        else: grupos.append(atual); atual = [i]
    grupos.append(atual)
    blo = blo.loc[max(grupos, key=len)].sort_values("inicio").reset_index(drop=True)
    x0 = blo.inicio.min()
    repetido = blo.nome_refseq.value_counts()
    niveis = [0.34, 0.96, 0.34, 0.65, 0.96, 0.34, 0.65]
    for i, r in blo.iterrows():
        a, b = (r.inicio - x0) / 1e3, (r.fim - x0) / 1e3
        ax.barh(0, max(b - a, 0.6), left=a, height=0.26, color=RESERVA,
                edgecolor="white", lw=0.6, zorder=3)
        nm = (str(r.nome_refseq)
              .replace("basic juvenile hormone-suppressible protein ", "BJHSP")
              .replace("acidic juvenile hormone-suppressible protein ", "AJHSP")
              .replace("uncharacterized protein LOC", "LOC")
              .replace("arylphorin subunit alpha", "arylphorin \u03b1"))
        if repetido.get(r.nome_refseq, 0) > 1:        # desfaz o "BJHSP2" duplicado
            nm += f"\n({r.gene_id.replace('gene-', '')})"
        ax.annotate(f"{nm}\n{N(r.TPM_corpo_gorduroso)} TPM",
                    xy=((a + b) / 2, 0.14), xytext=((a + b) / 2, niveis[i % len(niveis)]),
                    fontsize=PT_MIN - 0.3, ha="center", va="bottom", color=ESCURO,
                    arrowprops=dict(arrowstyle="-", color=GUIA, lw=0.6,
                                    shrinkA=0, shrinkB=1))
    span = (blo.fim.max() - blo.inicio.min()) / 1e3
    pct = 100 * blo.TPM_corpo_gorduroso.sum() / 1e6
    ax.set_xlim(-span * 0.08, span * 1.10); ax.set_ylim(-0.30, 1.52); ax.set_yticks([])
    ax.set_xlabel(f"{T('Position on')} {pri} ({T('kb from first gene in cluster')})")
    painel(ax, "A", T("Genomic organisation of the principal cluster"), dx=-0.05)
    ax.text(0.0, 1.40, f"{len(blo)} {T('genes')} \u00b7 {N(span,1)} kb \u00b7 "
            f"{N(pct,2)}% {T('of library')}", fontsize=PT_MIN, color="#666666")
    ax.spines["left"].set_visible(False)

    ax = fig.add_subplot(gs[0, 1])
    CL = {"arilforina (>15% aromaticos)":            (T("Arylphorin"), TRADUCAO),
          "muito rica em Met (5,8-12%)":             (T("Methionine-rich"), INIBIDOR),
          "moderadamente rica em Met (3,4-5,4%)":    (T("Moderately Met-rich"), CUTICULA),
          "fora dos limiares":                       (T("Outside thresholds"), CINZA)}
    ax.axhspan(5.8, 12, color=INIBIDOR, alpha=0.09, zorder=0)
    ax.axhspan(3.4, 5.4, color=CUTICULA, alpha=0.11, zorder=0)
    ax.axvline(15, color=ESCURO, lw=1.1, ls=(0, (4, 2)), zorder=2)
    for cl, (lab, c) in CL.items():
        q = ATRIB[ATRIB.classe_por_composicao == cl]
        if len(q):
            ax.scatter(q.aromaticos_pct, q.Met_pct, s=22 + 10 * np.log10(q.TPM + 10),
                       color=c, edgecolor="white", lw=0.6, label=lab, zorder=3)
    ax.set_xlim(6.5, 20.5)
    ax.text(15.4, 4.9, T("arylphorin threshold").replace(" t", "\nt"),
            fontsize=PT_MIN - 0.2, color=ESCURO, va="top", ha="left")
    ax.set_xlabel(T("Aromatic residues, Phe + Tyr (mol %)"))
    ax.set_ylabel(T("Methionine (mol %)"))
    ax.legend(fontsize=PT_MIN, frameon=False, loc="upper left",
              handletextpad=0.3, labelspacing=0.3, borderpad=0.2)
    painel(ax, "B", T("Compositional classes"), dx=-0.19)
    salvar(fig, "Figure_3_storage_proteins")

# =====================================================================
def classe_folha(nome):
    d = nome.split("|")[-1].lower()
    if nome.startswith("GRUPO_EXTERNO"):          return "hc"
    if "arylphorin" in d:                         return "aryl"
    if "acidic_juvenile" in d:                    return "ribo"
    if "basic_juvenile" in d or "methionine" in d: return "met"
    return "outro"

def figura_4():
    """filogenia de maxima verossimilhanca - a arvore que o texto descreve"""
    arv = Phylo.read(os.path.join(BASE, "filogenia", "hexamerinas_ml.treefile"), "newick")
    ext = [c for c in arv.get_terminals() if c.name.startswith("GRUPO_EXTERNO")]
    assert len(ext) == 5, f"grupo externo com {len(ext)} sequencias"
    arv.root_with_outgroup(*ext)
    folhas = arv.get_terminals()
    assert len(folhas) == 63, f"{len(folhas)} folhas, a legenda diz 63"

    COR = {"met": INIBIDOR, "aryl": TRADUCAO, "ribo": CUTICULA,
           "hc": CINZA, "outro": ESCURO}
    # ordena as folhas pela topologia para o desenho ficar sem cruzamentos
    ordem = {c: i for i, c in enumerate(arv.get_terminals())}
    y = {c: float(ordem[c]) for c in folhas}
    for c in arv.get_nonterminals(order="postorder"):
        y[c] = float(np.mean([y[f] for f in c.clades]))
    x = {}
    def prof(c, acum=0.0):
        x[c] = acum
        for f in c.clades:
            prof(f, acum + (f.branch_length or 0.0))
    prof(arv.root)

    fig, ax = plt.subplots(figsize=(W2, min(W2 * 1.20, H_MAX)))
    for c in arv.find_clades(order="level"):
        if c.clades:
            ax.plot([x[c], x[c]], [y[c.clades[0]], y[c.clades[-1]]],
                    color=ESCURO, lw=0.7, solid_capstyle="round", zorder=2)
        pai = next((p for p in arv.find_clades() if c in p.clades), None)
        if pai is not None:
            ax.plot([x[pai], x[c]], [y[c], y[c]], color=ESCURO, lw=0.7,
                    solid_capstyle="round", zorder=2)
    xmax = max(x.values())
    for c in folhas:
        p = c.name.split("|")
        esp = p[0].replace("_", " ")
        desc = p[-1].replace("_", " ")
        for a, b in (("basic juvenile hormone-suppressible protein", "BJHSP"),
                     ("acidic juvenile hormone-suppressible protein", "AJHSP"),
                     ("methionine-rich storage protein", "Met-rich SP"),
                     ("moderately methionine rich storage protein", "mod. Met-rich SP"),
                     ("methionine-rich hexamerin", "Met-rich hexamerin"),
                     ("riboflavin-binding hexamerin", "riboflavin-binding hex."),
                     ("riboflavin binding hexamerin", "riboflavin-binding hex."),
                     ("sex-specific storage-protein", "sex-specific SP"),
                     ("arylphorin subunit alpha", "arylphorin \u03b1"),
                     ("arylphorin subunit beta", "arylphorin \u03b2"),
                     ("hemocyanin subunit", "haemocyanin subunit"),
                     ("storage protein SP2", "SP2"),
                     ("storage protein", "SP"), ("precursor", ""),
                     ("isoform", "isof."), ("-like", "-like")):
            desc = desc.replace(a, b)
        if desc.strip() == "RecName":          # UniProt sem nome de produto
            desc = f"SP ({p[1]})"
        # os cabecalhos do FASTA foram cortados numa largura fixa e 13 deles
        # perderam o sufixo "-like", virando "-li" ou "-l". Nao da para
        # restaurar sem consultar o NCBI, entao o fragmento sai; a legenda
        # avisa que os rotulos sao nomes de produto abreviados.
        desc = re.sub(r"-li?$", "", desc.strip())
        desc = " ".join(desc.split())
        nosso = esp == "Anticarsia gemmatalis"
        if esp == "GRUPO EXTERNO":
            rot = f"  Limulus polyphemus  {desc}"
        else:
            g, e = esp.split()[0], esp.split()[1]
            rot = f"  $\\it{{{g[0]}.\\,{e}}}$  {desc}"
        ax.text(x[c] + xmax * 0.012, y[c], rot, va="center", fontsize=PT_MIN - 0.6,
                color=COR[classe_folha(c.name)],
                fontweight="bold" if nosso else "normal")
        if nosso:   # marcador desenhado: a Arial nao tem o glifo U+25C0
            ax.plot(x[c] + xmax * 0.006, y[c], marker="<", ms=3.0, color=ESCURO,
                    markeredgewidth=0, zorder=4, clip_on=False)
    # suporte: circulo cheio onde SH-aLRT >= 80 e UFBoot >= 95
    nres = 0
    for c in arv.get_nonterminals():
        if not c.name or "/" not in str(c.name): continue
        try: sh, uf = (float(v) for v in str(c.name).split("/"))
        except ValueError: continue
        if sh >= 80 and uf >= 95:
            ax.plot(x[c], y[c], "o", ms=2.6, color=ESCURO, zorder=4,
                    markeredgewidth=0); nres += 1
    # valores impressos nos nos que atribuem cada um dos nossos genes a uma
    # classe: o menor clado que contem o gene E uma referencia nomeada de outra
    # especie. Sao seis nos; o intervalo que o manuscrito cita sai daqui.
    pai = {}
    for pp in arv.find_clades():
        for ff in pp.clades: pai[ff] = pp
    marcados = set()
    for c in folhas:
        if not c.name.startswith("Anticarsia"): continue
        pp = pai.get(c)
        while pp is not None:
            if any(not f.name.startswith("Anticarsia") for f in pp.get_terminals()):
                break
            pp = pai.get(pp)
        if pp is None or not pp.name or "/" not in str(pp.name): continue
        if id(pp) in marcados: continue
        marcados.add(id(pp))
        ax.text(x[pp] - xmax * 0.008, y[pp], str(pp.name), fontsize=PT_MIN - 0.8,
                ha="right", va="center", color=ESCURO,
                bbox=dict(fc="white", ec="none", pad=0.6))
    assert len(marcados) == 6, f"{len(marcados)} nos de atribuicao, esperados 6"
    ax.set_xlim(-xmax * 0.02, xmax * 1.62)
    ax.set_ylim(len(folhas) - 0.4, -0.6)
    ax.set_yticks([]); ax.set_xlabel(T("Substitutions per site"))
    for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
    ax.legend(handles=[Patch(color=COR["met"],  label=T("Methionine-rich (BJHSP)")),
                       Patch(color=COR["aryl"], label=T("Arylphorin")),
                       Patch(color=COR["ribo"], label=T("Riboflavin-binding (AJHSP)")),
                       Patch(color=COR["outro"],label=T("Other storage protein")),
                       Patch(color=COR["hc"],   label=T("Haemocyanin (outgroup)")),
                       plt.Line2D([], [], marker="o", ls="", ms=3.2, color=ESCURO,
                                  label=T("SH-aLRT \u2265 80 and UFBoot \u2265 95"))],
              loc="upper left", bbox_to_anchor=(0.005, 0.998), frameon=True,
              framealpha=0.96, edgecolor="#CCCCCC", fontsize=PT_MIN,
              handlelength=1.1, labelspacing=0.35)
    print(f"      ({nres} nós com suporte forte de {len(arv.get_nonterminals())})")
    salvar(fig, "Figure_4_phylogeny")

# =====================================================================
def _familias_ponto(ax, chaves, rotulos, cor, xlim):
    """um ponto por gene + losango no total da familia.

    Weissgerber et al. (2015) e Streit & Gehlenborg (2014): barra serve para
    contagem e proporcao; quando o valor resume muitos pontos, mostre os pontos.
    Aqui isso nao e cosmetico - a barra do total dizia "n = 321" para as
    proteases tipo tripsina, mas so 116 desses genes sao detectados, e os tres
    maiores respondem por 57,5% do total da familia. O losango e a soma; a
    nuvem diz de quantos genes ela veio.
    """
    rng = np.random.default_rng(7)      # jitter reprodutivel
    for i, ch in enumerate(chaves):
        q = FAMGEN[FAMGEN.familia == ch]
        assert len(q), f"familia ausente em FAMILIAS_GENES.csv: {ch}"
        v = q.TPM[q.TPM > 0]
        ax.axhline(i, color="#F2F2F2", lw=4.5, zorder=0)
        ax.scatter(v, i + rng.uniform(-0.19, 0.19, len(v)), s=7, color=cor,
                   alpha=0.55, linewidths=0, zorder=3)
        ax.plot(q.TPM.sum(), i, marker="D", ms=4.0, color=cor,
                markeredgecolor="white", markeredgewidth=0.7, zorder=4)
    ax.set_yticks(range(len(chaves)))
    ax.set_yticklabels(rotulos, fontsize=PT_MIN)
    ax.set_ylim(-0.7, len(chaves) - 0.3)
    ax.set_xscale("log"); ax.set_xlim(*xlim)
    ax.set_xlabel(T("TPM (log scale)"))
    ax.grid(axis="x", color="#E4E4E4", lw=0.5, zorder=1)
    ax.set_axisbelow(True)

def figura_5():
    """inibidores, proteases e investimento relativo - tudo lido dos CSV"""
    INI = [("inibidor: serpina", "Serpin"),
           ("inibidor: TIL", "TIL / antitrypsin-like"),
           ("inibidor: Kazal", "Kazal"),
           ("inibidor: pró-domínio I29", "I29 propeptide (cathepsin)"),
           ("inibidor: tireoglobulina tipo 1", "Thyroglobulin type 1"),
           ("inibidor: WAP", "WAP"),
           ("inibidor: pacifastina", "Pacifastin"),
           ("inibidor: cistatina", "Cystatin"),
           ("inibidor: Kunitz/BPTI", "Kunitz / BPTI"),
           ("inibidor: α2-macroglobulina", "\u03b12-macroglobulin"),
           ("inibidor: antistasina", "Antistasin")]
    PRO = [("protease tipo tripsina (todas)", "Trypsin-like (PF00089)"),
           ("peptidase C1 (catepsina)", "Peptidase C1 (cathepsin)"),
           ("serino-protease com domínio CLIP", "CLIP-domain"),
           ("carboxipeptidase M14", "Carboxypeptidase (M14)"),
           ("aminopeptidase M1", "Aminopeptidase (M1)"),
           ("peptidase M13", "Peptidase M13")]
    def rotular(pares):
        r = []
        for ch, en in pares:
            q = FAMGEN[FAMGEN.familia == ch]
            r.append(f"{T(en)}  (n = {len(q)})")
        return r
    # as somas das figuras tem de bater com as tabelas do manuscrito
    for ch, en in INI:
        a = float(INIB.loc[INIB.grupo == ch.replace("inibidor: ", "")
                           .replace("TIL", "TIL / antitripsina-like"), "TPM"].sum())
        b = float(FAMGEN.loc[FAMGEN.familia == ch, "TPM"].sum())
        if a: assert abs(a - b) < 0.3, f"{ch}: inibidores.csv {a} != detalhe {b}"

    fig = plt.figure(figsize=(W2, W2 * 0.58))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 0.56], height_ratios=[1.32, 1.0],
                          wspace=0.52, hspace=0.62)

    ax = fig.add_subplot(gs[0, 0])
    _familias_ponto(ax, [c for c, _ in INI][::-1], rotular(INI)[::-1],
                    INIBIDOR, (8e-3, 2.6e4))
    ax.legend(handles=[plt.Line2D([], [], marker="o", ls="", ms=3.0, color=INIBIDOR,
                                  alpha=0.65, label=T("one gene")),
                       plt.Line2D([], [], marker="D", ls="", ms=4.0, color=INIBIDOR,
                                  markeredgecolor="white", label=T("family total"))],
              fontsize=PT_MIN - 0.3, frameon=False, loc="lower right",
              handletextpad=0.3, labelspacing=0.25, borderpad=0.1)
    painel(ax, "A", T("Protease-inhibitor families"), dx=-0.47)

    ax = fig.add_subplot(gs[1, 0])
    _familias_ponto(ax, [c for c, _ in PRO][::-1], rotular(PRO)[::-1],
                    PROTEASE, (8e-3, 2.6e4))
    painel(ax, "B", T("Protease families"), dx=-0.47)

    ax = fig.add_subplot(gs[:, 1])
    rot  = [T("Storage\nprotein"), T("Protease\ninhibitor"), T("Digestive\nprotease")]
    vals = [float(RESERVA_L.pct_da_biblioteca), INIB_PCT, float(DIGEST_L.pct_da_biblioteca)]
    pos  = [int(RESERVA_L.melhor_posicao), INIB_POS, int(DIGEST_L.melhor_posicao)]
    bb = ax.bar(rot, vals, color=[RESERVA, INIBIDOR, CINZA], width=0.62)
    ax.set_yscale("log"); ax.set_ylim(0.03, 90)
    ax.set_ylabel(T("% of library TPM (log scale)"))
    ax.tick_params(axis="x", pad=3, length=0)
    for r, v, p in zip(bb, vals, pos):
        cx = r.get_x() + r.get_width() / 2
        ax.text(cx, v * 2.3, N(v, 2) + "%", ha="center", fontsize=PT_MIN + 0.3,
                fontweight="bold", color=ESCURO)
        ax.text(cx, v * 1.33, f"{T('rank')} {N(p)}", ha="center",
                fontsize=PT_MIN - 0.4, color="#666666")
    painel(ax, "C", T("Relative investment"), dx=-0.44)
    salvar(fig, "Figure_5_inhibitors_proteases")

# =====================================================================
def figura_7():
    """microssintenia - mesma tipografia e paleta das demais"""
    sint = json.load(io.open(os.path.join(BASE, "dados", "sintenia_bruta.json"),
                             encoding="utf-8"))
    t = pd.read_csv(os.path.join(RES, "sintenia", "F01_microssintenia.csv"))
    fig, ax = plt.subplots(figsize=(W2, W2 * 0.46))
    y, yt, yl = 0, [], []
    for _, r in t.iterrows():
        acc = r.acesso
        d = sint.get("Anticarsia_gemmatalis" if acc == "GCF_050436995.1" else acc, {})
        orts = [o for o in d.get("ortologos", []) if o["scaffold"] == r.scaffold]
        if acc == "GCF_050436995.1":
            orts = [o for o in orts if o["gene_ag"] != "LOC142979323"]
        if not orts: continue
        orts = sorted(orts, key=lambda o: o["inicio"])
        i0 = orts[0]["inicio"]; ext = max(o["fim"] for o in orts) - i0
        esc = 1.0 / max(ext, 1)
        nosso = acc == "GCF_050436995.1"
        ax.plot([0, 1], [y, y], color=GUIA, lw=1.1, zorder=1, solid_capstyle="round")
        for o in orts:
            xa = (o["inicio"] - i0) * esc
            w = max((o["fim"] - o["inicio"]) * esc, 0.010)
            ax.add_patch(Rectangle((xa, y - 0.17), w, 0.34,
                                   facecolor=RESERVA if nosso else TRADUCAO,
                                   edgecolor="white", lw=0.6, zorder=3))
            if o["fita"] == "-":
                ax.plot(xa + w / 2, y + 0.30, marker="v", ms=2.8, color=ESCURO, zorder=4)
        g, e = r.especie.split()[0], r.especie.split()[1]
        yt.append(y); yl.append(f"$\\it{{{g[0]}.\\,{e}}}$")
        ax.text(1.03, y, f"{int(r.n_no_maior_bloco)} {T('genes')} \u00b7 "
                         f"{N(int(r.extensao_pb)/1000, 1)} kb",
                va="center", fontsize=PT_MIN, color=ESCURO)
        y -= 1
    ax.set_yticks(yt); ax.set_yticklabels(yl, fontsize=PT_MIN + 1.0)
    ax.set_xticks([]); ax.set_xlim(-0.03, 1.30); ax.set_ylim(y + 0.55, 0.62)
    ax.tick_params(axis="y", length=0)
    for sp in ("top", "right", "bottom", "left"): ax.spines[sp].set_visible(False)
    ax.plot(0.004, y + 0.34, marker="v", ms=2.8, color=ESCURO, clip_on=False, zorder=4)
    ax.text(0.016, y + 0.34, f"= {T('minus strand')} \u00b7 "
            f"{T('each block = one reciprocal orthologue')} \u00b7 "
            f"{T('rows scaled to their own span; true span at right')}",
            fontsize=PT_MIN - 0.5, color="#666666", va="center")
    painel(ax, "", T("Microsynteny of the storage-protein cluster"), dx=-0.09)
    salvar(fig, "Figure_7_synteny")

# =====================================================================
def figura_6():
    """anotacao e enriquecimento: a secao 3.12 nao tinha nenhuma figura"""
    fig = plt.figure(figsize=(W2, W2 * 0.50))
    gs = fig.add_gridspec(2, 2, width_ratios=[0.72, 1.0], height_ratios=[0.80, 1.20],
                          wspace=0.46, hspace=0.62)

    # ---- (A) cobertura da anotacao -----------------------------------
    # mesma definicao de "anotado" do codigo/09 (bloco A16): dominio Pfam,
    # OU nome RefSeq que nao comece por "uncharacterized", OU simbolo curado.
    ax = fig.add_subplot(gs[:, 0])
    idx = set(TPM.index); n_tot = len(idx)
    col = [c for c in NOMES.columns if "desc" in c.lower() or "name" in c.lower()][-1]
    nomes = pd.Series({k: ("" if pd.isna(v) else str(v))
                       for k, v in zip(NOMES.iloc[:, 0], NOMES[col])}).reindex(
                       sorted(idx)).fillna("")
    com_pfam = set(PFAM.gene_id) & idx
    com_go   = set(GO2.gene_id) & idx
    informat = set(nomes[(nomes != "") &
                         (~nomes.str.startswith("uncharacterized"))].index)
    curado   = {g for g in idx if not str(g).startswith("gene-LOC")}
    com_ko   = int(json.load(io.open(os.path.join(RES, "kegg", "E03_resumo.json"),
                                     encoding="utf-8"))["genes_com_KO"])
    sem = idx - (com_pfam | informat | curado)
    itens = [(T("Pfam domain"), len(com_pfam), TRADUCAO),
             (T("GO term"), len(com_go), TRADUCAO),
             (T("KEGG orthologue"), com_ko, TRADUCAO),
             (T("informative RefSeq name"), len(informat), TRADUCAO),
             (T("neither domain nor name"), len(sem), CINZA)]
    y = np.arange(len(itens))[::-1]
    ax.barh(y, [100 * v / n_tot for _, v, _ in itens],
            color=[c for _, _, c in itens], height=0.62)
    ax.set_yticks(y); ax.set_yticklabels([r for r, _, _ in itens], fontsize=PT_MIN)
    for yy, (_, v, _) in zip(y, itens):
        ax.text(100 * v / n_tot + 1.6, yy, f"{N(v)}\n{100*v/n_tot:.1f}%".replace(".", "," if LANG=="pt" else "."),
                va="center", fontsize=PT_MIN - 0.4, color=ESCURO)
    ax.set_xlim(0, 112); ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xlabel(f"% {T('of the')} {N(n_tot)} {T('annotated genes')}")
    painel(ax, "A", T("Annotation coverage"), dx=-0.52)

    # ---- (B) GO/Pfam: os dois testes, um contra o outro ---------------
    ax = fig.add_subplot(gs[0, 1])
    g = GSEA[(GSEA.q_BH < 0.05) & (GSEA.NES > 0)][["conjunto", "NES", "termo"]]
    o = ORA[ORA.q_BH < 0.05][["conjunto", "odds", "n_no_topo", "q_BH"]]
    m = g.merge(o, on="conjunto")
    assert len(m) == 403, f"{len(m)} conjuntos nos dois testes, esperados 403"
    # o grupo secretorio/RE e o achado que a secao 3.12 destaca
    sec = m.termo.str.contains("endoplasmic reticulum|cotranslational|"
                               "signal recognition|protein export|targeting to membrane",
                               case=False, na=False)
    ax.scatter(m.odds[~sec], m.NES[~sec], s=9, color=CINZA, alpha=0.5,
               linewidths=0, zorder=2, label=T("other sets"))
    ax.scatter(m.odds[sec], m.NES[sec], s=22, color=INIBIDOR, alpha=0.9,
               edgecolor="white", linewidths=0.5, zorder=3,
               label=T("secretory / ER targeting"))
    ax.set_xscale("log"); ax.set_xlabel(T("Odds ratio, over-representation (log scale)"))
    ax.set_ylabel(T("NES, permutation test"))
    ax.legend(fontsize=PT_MIN - 0.3, frameon=False, loc="upper left",
              handletextpad=0.2, labelspacing=0.25, borderpad=0.1)
    painel(ax, "B", f"{T('Both tests agree')}: {len(m)} {T('sets')} "
                    f"({int((~m.conjunto.str.startswith('GO:')).sum())} Pfam)", dx=-0.19)

    # ---- (C) KEGG, ja sem as vias que nao se aplicam ------------------
    ax = fig.add_subplot(gs[1, 1])
    kg = KGSEA[(KGSEA.q_BH < 0.05) & (KGSEA.NES > 0) & (~KGSEA.nao_se_aplica)]
    ko = KORA[(KORA.q_BH < 0.05) & (~KORA.nao_se_aplica)]
    amb = ko[ko.via.isin(set(kg.via))].sort_values("odds").reset_index(drop=True)
    assert len(set(kg.via) & set(ko.via)) == 14, "o texto diz 14 vias nos dois testes"
    yy = np.arange(len(amb))
    ax.scatter(amb.odds, yy, s=14 + 4 * amb.n_no_topo, color=PROTEASE,
               alpha=0.85, edgecolor="white", linewidths=0.5, zorder=3)
    for i, r in zip(yy, amb.itertuples()):
        ax.plot([1, r.odds], [i, i], color="#E4E4E4", lw=0.8, zorder=1)
    ax.set_yticks(yy); ax.set_yticklabels(amb.nome, fontsize=PT_MIN - 0.4)
    ax.set_xscale("log"); ax.set_xlim(1.8, 900)
    # o tamanho codifica quantos genes da via passam do corte: sem chave,
    # um canal visual fica sem significado declarado
    for nref in (10, 40):
        ax.scatter([], [], s=14 + 4 * nref, color=PROTEASE, alpha=0.85,
                   edgecolor="white", linewidths=0.5,
                   label=f"{nref} {T('genes above cut-off')}")
    ax.legend(fontsize=PT_MIN - 0.6, frameon=False, loc="lower right",
              labelspacing=0.9, handletextpad=0.6, borderpad=0.2)
    ax.set_xlabel(T("Odds ratio, over-representation (log scale)"))
    ax.set_ylim(-0.8, len(amb) - 0.2)
    painel(ax, "C", f"{T('KEGG pathways enriched by both tests')} "
                    f"(n = {len(set(kg.via) & set(ko.via))})", dx=-0.42)
    salvar(fig, "Figure_6_annotation_enrichment")

# =====================================================================
for _l in IDIOMAS:
    LANG = _l
    FIG = os.path.join(BASE, "figuras_en" if _l == "en" else "figuras_pt")
    os.makedirs(FIG, exist_ok=True)
    print(f"[{_l}] -> {os.path.basename(FIG)}/   fonte: {FAMILIA}")
    figura_1(); figura_2(); figura_3(); figura_4(); figura_5(); figura_6(); figura_7()
print("\nSete figuras, em ordem de aparicao, PDF vetorial + TIFF 600 dpi + PNG 300 dpi.")
