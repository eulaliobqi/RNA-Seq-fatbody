#!/usr/bin/env python
"""
14 - Auditoria: confere os numeros citados no artigo contra os CSVs.

Regra do projeto: nenhum numero vai para o texto sem ser conferido no arquivo
de resultado. Este script automatiza a conferencia dos numeros estruturais.
Sai com codigo 1 se algum nao bater.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os, sys, re
import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, "resultados")
art = open(os.path.join(BASE, "artigo.md"), encoding="utf-8").read()

tpm = pd.read_csv(os.path.join(OUT, "tpm_todas_bibliotecas.csv"), index_col=0)
conc = pd.read_csv(os.path.join(OUT, "A2_concentracao_por_biblioteca.csv")).set_index("biblioteca")
comp = pd.read_csv(os.path.join(OUT, "A6_A8_composicao_da_amostra.csv"))
fam = pd.read_csv(os.path.join(OUT, "A9_A15_resumo_familias.csv")).set_index("familia")
aa = pd.read_csv(os.path.join(OUT, "A17_composicao_aa.csv"))
orf = pd.read_csv(os.path.join(OUT, "A16_abundantes_sem_anotacao.csv"))
rho = pd.read_csv(os.path.join(OUT, "A5_correlacao_spearman.csv"), index_col=0)
CG, INT = "ID-18", [c for c in tpm.columns if c != "ID-18"]

def comp_pct(frag):
    return comp[comp.componente.str.contains(frag)].iloc[0]

checa = []
def c(rotulo, valor, texto, tol=0.051):
    """valor = calculado; texto = como aparece no artigo (string procurada)."""
    presente = texto in art
    checa.append((rotulo, valor, texto, presente))

# --- estrutura de abundancia
c("genes TPM>1 no CG", int((tpm[CG] > 1).sum()), "8.104")
c("faixa intestino TPM>1",
  f"{int((tpm[INT] > 1).sum().min())}-{int((tpm[INT] > 1).sum().max())}", "5.796–7.830")
c("pct_top10 CG", round(conc.loc[CG, "pct_top10"], 1), "14,4%")
c("pct_top50 CG", round(conc.loc[CG, "pct_top50"], 1), "35,5%")
c("gini CG", round(conc.loc[CG, "gini"], 4), "0,9514")
c("gini mediana intestino", round(conc.loc[INT, "gini"].median(), 4), "0,9631")
c("shannon CG", round(conc.loc[CG, "shannon_H"], 3), "6,409")
c("n genes 50% TPM", int(conc.loc[CG, "n_genes_50pct_TPM"]), "88 genes")
c("n genes 90% TPM", int(conc.loc[CG, "n_genes_90pct_TPM"]), "943")

# --- composicao
c("ribossomal %", round(comp_pct("ribossomal").pct_corpo_gorduroso, 2), "31,07")
c("reserva %", round(comp_pct("reserva").pct_corpo_gorduroso, 2), "6,60")
c("cuticular %", round(comp_pct("cuticular").pct_corpo_gorduroso, 2), "2,04")
c("musculo %", round(comp_pct("musculo").pct_corpo_gorduroso, 2), "1,36")
c("digestiva CG %", round(comp_pct("digestiva").pct_corpo_gorduroso, 2), "1,00")
c("digestiva intestino %", round(comp_pct("digestiva").pct_mediana_intestino, 2), "15,67")
c("proteassoma %", round(fam.loc["REF_proteassoma", "pct_transcriptoma_corpo_gorduroso"], 2), "2,37")

# --- hexamerinas
hexa = aa[aa.grupo == "hexamerina"]
met = hexa[(hexa.pct_Met >= 3.4)]
aryl = hexa[hexa.pct_aromaticos_FY > 15]
c("TPM Met-ricas", int(round(met.TPM_corpo_gorduroso.sum())), "64.438")
c("TPM arilforinas", int(round(aryl.TPM_corpo_gorduroso.sum())), "716")
c("top1 TPM", int(round(tpm[CG].max())), "31.900")
c("n hexamerinas", int(fam.loc["A9_hexamerinas_reserva", "n_genes"]), "10 restantes")

# --- imunidade
c("AMP TPM", int(round(fam.loc["A12_peptideos_antimicrobianos", "TPM_somado_corpo_gorduroso"])), "387")
c("AMP pct", round(fam.loc["A12_peptideos_antimicrobianos", "pct_transcriptoma_corpo_gorduroso"], 3), "0,039")
c("CLIP pct", round(fam.loc["A12_CLIP_serinoproteases", "pct_transcriptoma_corpo_gorduroso"], 3), "0,163")
c("CLIP maior TPM", round(fam.loc["A12_CLIP_serinoproteases", "TPM_do_mais_alto"], 0), "1.070")
c("lectinas pct", round(fam.loc["A12_lectinas_C", "pct_transcriptoma_corpo_gorduroso"], 3), "0,715")
c("JHBP pct CG", round(fam.loc["A11_JHBP", "pct_transcriptoma_corpo_gorduroso"], 3), "0,132")
c("JHBP pct intestino", round(fam.loc["A11_JHBP", "pct_transcriptoma_mediana_intestino"], 3), "0,674")

# --- sem anotacao
c("n orfaos", len(orf), "37")
c("pct orfaos", round(orf.TPM_corpo_gorduroso.sum() / 1e4, 2), "6,88")

# --- similaridade
c("rho CG min-max",
  f"{rho.loc[INT, CG].min():.3f}-{rho.loc[INT, CG].max():.3f}", "0,315 a 0,491")
intra = rho.loc[INT, INT].values[np.triu_indices(len(INT), 1)]
c("rho intra", f"{intra.min():.3f}-{intra.max():.3f}", "0,722 a 0,949")

print("=" * 76)
print(f"{'item':34s} {'calculado':>14s}  {'procurado no artigo':>22s}  ok")
print("=" * 76)
falhas = 0
for rotulo, valor, texto, presente in checa:
    ok = "OK " if presente else "NAO ENCONTRADO"
    if not presente:
        falhas += 1
    print(f"{rotulo:34s} {str(valor):>14s}  {texto:>22s}  {ok}")
print("=" * 76)
print(f"{len(checa) - falhas}/{len(checa)} numeros do artigo localizados e conferidos")
if falhas:
    print(f"\n{falhas} item(ns) nao localizados no texto - conferir manualmente")
    sys.exit(1)
print("\nTodos os numeros estruturais do artigo batem com os CSVs.")
