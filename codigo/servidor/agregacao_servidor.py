#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Transcriptomica comparativa: agrega TPM de transcrito para gene, casa por
ortologos 1:1 recuperados por melhor acerto reciproco e correlaciona com a
biblioteca de corpo gorduroso de Anticarsia gemmatalis.

O que este script NAO faz: nao ha teste de expressao diferencial. Cada especie
tem n = 1 biblioteca. A unidade de replicacao da correlacao e o GENE, nao o
animal: perguntamos se a ordenacao de abundancia dos milhares de ortologos 1:1
concorda entre as especies, e o intervalo de confianca vem de reamostrar os
genes com reposicao.
"""
import os, re, json, gzip, glob
import numpy as np, pandas as pd
from scipy.stats import spearmanr

BASE = os.path.expanduser("~/comparativa_lepidoptera")
REF  = "GCF_050436995.1"
SP = {  # especie: (acesso, corrida)
 "Bombyx_mori":           ("GCF_030269925.1", "SRR42336305"),
 "Helicoverpa_armigera":  ("GCF_030705265.1", "SRR36907091"),
 "Spodoptera_frugiperda": ("GCF_023101765.2", "SRR30666184"),
 "Spodoptera_exigua":     ("GCA_902829305.4", "SRR24860373"),
 "Trichoplusia_ni":       ("GCF_003590095.1", "SRR24860364"),
}
SAI = os.path.join(BASE, "comparacao"); os.makedirs(SAI, exist_ok=True)
RNG = np.random.default_rng(20261228)

def achar_gff(acc):
    for pad in (f"{BASE}/ncbi_dataset/data/{acc}/genomic.gff",
                f"{BASE}/ncbi_dataset/data/{acc}/*.gff",
                f"{BASE}/ncbi_dataset/data/{acc}/*.gtf"):
        h = glob.glob(pad)
        if h: return h[0]
    return None

def tx_para_gene(acc):
    """{transcript_id: simbolo_do_gene} a partir do GFF/GTF da especie."""
    g = achar_gff(acc)
    if not g: return {}
    m, ab = {}, (gzip.open if g.endswith(".gz") else open)
    with ab(g, "rt", errors="replace") as fh:
        for ln in fh:
            if ln.startswith("#"): continue
            c = ln.rstrip("\n").split("\t")
            if len(c) < 9: continue
            at = c[8]
            # transcript_id= no GFF do NCBI; transcript_id " no GTF
            t = re.search(r'transcript_id[=\s"]+([^;"\s]+)', at)
            if not t: continue
            # gene= e o simbolo; e ele que o RBH usa nas duas colunas
            n = re.search(r'(?:^|;)gene[=\s"]+([^;"\s]+)', at)
            if not n: n = re.search(r'gene_id[=\s"]+([^;"\s]+)', at)
            if n: m[t.group(1)] = n.group(1)
    return m

def tpm_por_gene(esp, acc):
    """Soma o TPM dos transcritos de cada gene. Somar TPM dentro de um gene e
    legitimo: TPM ja esta normalizado por comprimento, entao a soma e a
    abundancia molar do gene."""
    q = os.path.join(BASE, "quant", esp, "quant.sf")
    if not os.path.exists(q): return None
    sf = pd.read_csv(q, sep="\t")
    mp = tx_para_gene(acc)
    if not mp:
        print(f"  {esp}: sem mapa transcrito->gene, pulado"); return None
    sf["gene"] = sf.Name.map(lambda x: mp.get(x) or mp.get(x.split(".")[0]))
    achou = sf.gene.notna().sum()
    print(f"  {esp}: {achou}/{len(sf)} transcritos mapeados a gene")
    return sf.dropna(subset=["gene"]).groupby("gene").TPM.sum()

def um_para_um(acc):
    """Pares de melhor acerto reciproco que sao 1:1 nos dois sentidos."""
    f = os.path.join(BASE, "rbh", f"{REF}_vs_{acc}.tsv")
    if not os.path.exists(f): return None
    r = pd.read_csv(f, sep="\t")
    n_a = r.gene_anticarsia.value_counts(); n_o = r.gene_outro.value_counts()
    return r[r.gene_anticarsia.map(n_a).eq(1) & r.gene_outro.map(n_o).eq(1)]

def rho_ic(x, y, n_boot=2000):
    """Spearman com intervalo de confianca de 95% por bootstrap sobre GENES."""
    rho, p = spearmanr(x, y)
    n = len(x); bs = np.empty(n_boot)
    for i in range(n_boot):
        k = RNG.integers(0, n, n)
        bs[i] = spearmanr(x[k], y[k]).statistic
    lo, hi = np.percentile(bs, [2.5, 97.5])
    return float(rho), float(p), float(lo), float(hi)

# ---------------------------------------------------------------- Anticarsia
ag = pd.read_csv(os.path.expanduser("~/tpm_ID18.csv"), index_col=0).iloc[:, 0]
ag.index = [re.sub(r"^gene-", "", g) for g in ag.index]
print(f"Anticarsia: {len(ag)} genes\n")

linhas, detalhe = [], {}
for esp, (acc, run) in SP.items():
    print(f"{esp} ({acc}, {run})")
    tv = tpm_por_gene(esp, acc)
    if tv is None: continue
    par = um_para_um(acc)
    if par is None: print("  sem RBH, pulado"); continue
    par = par[par.gene_anticarsia.isin(ag.index) & par.gene_outro.isin(tv.index)]
    if len(par) < 100: print(f"  so {len(par)} pares, pulado"); continue
    x = ag.loc[par.gene_anticarsia].to_numpy(float)
    y = tv.loc[par.gene_outro].to_numpy(float)
    # log1p so para a figura; Spearman e por ranque e nao muda com monotonicas
    rho, p, lo, hi = rho_ic(x, y)
    print(f"  1:1 = {len(par)}   rho = {rho:.3f} [{lo:.3f}, {hi:.3f}]  p = {p:.3g}")
    linhas.append({"especie": esp, "acesso": acc, "corrida": run,
                   "n_rbh": len(um_para_um(acc)), "n_1para1_com_TPM": len(par),
                   "spearman_rho": round(rho, 4), "ic95_inf": round(lo, 4),
                   "ic95_sup": round(hi, 4),
                   # p sai como 0.0 por underflow de ponto flutuante, nao por ser
                   # zero: com n ~ 11 mil e rho ~ 0,5 o valor real fica abaixo do
                   # menor float representavel. Reportar como limite, nunca "p = 0".
                   "p": ("<1e-308" if p == 0 else f"{p:.3g}")})
    detalhe[esp] = pd.DataFrame({"gene_anticarsia": par.gene_anticarsia.to_numpy(),
                                 "gene_outro": par.gene_outro.to_numpy(),
                                 "TPM_anticarsia": x, "TPM_outro": y})
    detalhe[esp].to_csv(os.path.join(SAI, f"pares_{esp}.csv"), index=False)

if linhas:
    t = pd.DataFrame(linhas).sort_values("spearman_rho", ascending=False)
    t.to_csv(os.path.join(SAI, "G01_correlacao.csv"), index=False)
    print("\n" + t.to_string(index=False))

# ------- onde caem as proteinas de reserva em cada especie -------------------
# A lista NAO e digitada aqui. Ela vem de reserva_canonica.txt, derivado do
# dominio Pfam de hemocianina menos os PPO, igual a codigo/34_familias_canonicas.py.
# Motivo: digitada, ela trouxe LOC142979903 -- que e uma SERPINA (PF00079), nao
# proteina de reserva -- no lugar de LOC142979613 (arilforina subunidade alfa,
# com os tres dominios de hemocianina). O erro so apareceu porque o "ortologo"
# da serpina em B. mori saiu como serpin-9. Regra do projeto: marcador de tecido
# e de familia sempre por dominio, nunca por nome nem por lista decorada.
RES = [l.strip() for l in open(os.path.expanduser("~/reserva_canonica.txt"))
       if l.strip()]
assert len(RES) == 10, f"esperava 10 genes de reserva, li {len(RES)}"
# ATENCAO ao que cada posicao significa. A posicao "no subconjunto" e calculada
# apenas entre os ortologos 1:1 daquela especie, que sao ~11 mil dos 15.773 genes;
# ela NAO e a posicao do gene na biblioteca. As duas sao reportadas lado a lado
# porque confundi-las inverteria a leitura: um gene pode ser o 1o entre os 1:1 e
# nao ser o 1o da biblioteca, e um parologo recente costuma ficar FORA do
# subconjunto 1:1, o que faz o seu irmao parecer unico.
pos_bib = ag.rank(ascending=False, method="min").astype(int)
rr = []
for esp, d in detalhe.items():
    d = d.copy()
    d["pos_outro"] = d.TPM_outro.rank(ascending=False, method="min").astype(int)
    d["pos_sub"]   = d.TPM_anticarsia.rank(ascending=False, method="min").astype(int)
    for _, r in d[d.gene_anticarsia.isin(RES)].iterrows():
        rr.append({"especie": esp, "gene_anticarsia": r.gene_anticarsia,
                   "ortologo": r.gene_outro,
                   "TPM_anticarsia": round(r.TPM_anticarsia, 1),
                   "pos_na_biblioteca_AG": int(pos_bib.get(r.gene_anticarsia, -1)),
                   "pos_entre_1para1_AG": int(r.pos_sub),
                   "TPM_ortologo": round(r.TPM_outro, 1),
                   "pos_entre_1para1_outro": int(r.pos_outro),
                   "n_pares_1para1": len(d)})
    # quais genes de reserva ficaram FORA do subconjunto 1:1 desta especie
    fora = [g for g in RES if g not in set(d.gene_anticarsia)]
    print(f"  {esp}: {len(RES)-len(fora)}/10 genes de reserva no subconjunto 1:1"
          f"{'; fora: ' + ', '.join(fora) if fora else ''}")
if rr:
    g = pd.DataFrame(rr)
    g.to_csv(os.path.join(SAI, "G02_reserva_entre_especies.csv"), index=False)
    print("\n== proteinas de reserva, posicao entre os ortologos 1:1 ==")
    print(g.to_string(index=False))

json.dump({"n_especies": len(linhas), "n_boot": 2000,
           "unidade_de_replicacao": "gene (ortologos 1:1), nao animal",
           "sem_expressao_diferencial": True},
          open(os.path.join(SAI, "G03_resumo.json"), "w"), indent=1)
print(f"\nescrito em {SAI}")
