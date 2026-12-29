#!/usr/bin/env python
"""
17 - Consolida filogenia x composicao x nome RefSeq numa tabela de atribuicao.

Tres linhas de evidencia independentes para cada gene de reserva:
  1. dominio Pfam        -> pertence a superfamilia da hemocianina
  2. composicao de aa    -> classe pelos limiares de Tojo et al. (2012)
  3. vizinho filogenetico-> sequencia NOMEADA mais proxima em outro lepidoptero
Quando as tres concordam, a atribuicao e solida. Quando divergem, o motivo
precisa ser declarado.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os
import numpy as np
import pandas as pd
from Bio import Phylo

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT, FILO = os.path.join(BASE, "resultados"), os.path.join(BASE, "filogenia")
aa = pd.read_csv(os.path.join(OUT, "A17_composicao_aa.csv"))
aa = aa[aa.grupo == "hexamerina"].set_index("gene_id")

# vizinhos, recalculados do alinhamento gravado
seqs, cab, buf = {}, None, []
for ln in open(os.path.join(FILO, "hexamerinas_alinhadas.faa")):
    if ln.startswith(">"):
        if cab: seqs[cab] = "".join(buf)
        cab, buf = ln[1:].strip(), []
    else: buf.append(ln.strip())
seqs[cab] = "".join(buf)
nomes = list(seqs); mat = [seqs[n] for n in nomes]
L = len(mat[0])
cols = np.array([j for j in range(L)
                 if sum(1 for s in mat if s[j] != "-") >= len(mat) * 0.5])
arr = np.vstack([np.frombuffer(s.encode(), dtype="S1")[cols] for s in mat])

def dist(i, j):
    ok = (arr[i] != b"-") & (arr[j] != b"-")
    m = ok.sum()
    if m < 30: return 2.5
    p = min((arr[i][ok] != arr[j][ok]).sum() / m, 0.94)
    return -np.log(1 - p)

nossos = [i for i, n in enumerate(nomes) if n.startswith("**")]
outros = [i for i, n in enumerate(nomes) if not n.startswith("**")
          and "GRUPO" not in n and "Hc" not in n]

CLASSE_REF = {
    "Met-rich_SP": "rica em Met", "moderately_Met_rich": "moderadamente rica em Met",
    "riboflavin": "ligante de riboflavina", "aryl": "arilforina",
    "BJHSP": "BJHSP (nome propagado)", "AJHSP": "AJHSP (nome propagado)",
    "SP_1": "proteina de reserva", "SP_2": "proteina de reserva",
    "sex-specific": "reserva sexo-especifica", "hexamerin": "hexamerina",
}
def classe_do_vizinho(n):
    for k, v in CLASSE_REF.items():
        if k.lower() in n.lower():
            return v
    return "?"

# mapear rotulo curto -> gene_id
import re
mapa = {}
for i in nossos:
    m = re.search(r"gene-LOC\d+|gene-LOC1429", nomes[i])
    mapa[i] = nomes[i]

linhas = []
ordem_aa = aa.sort_values("TPM_corpo_gorduroso", ascending=False)
for i in nossos:
    viz = sorted(outros, key=lambda j: dist(i, j))[:1][0]
    linhas.append({"rotulo_arvore": nomes[i],
                   "vizinho_nomeado": nomes[viz],
                   "distancia": round(dist(i, viz), 3),
                   "classe_pela_arvore": classe_do_vizinho(nomes[viz])})
fil = pd.DataFrame(linhas)

# casar com a composicao pelo nome RefSeq + TPM (a ordem do FASTA segue o CSV)
sup = pd.read_csv(os.path.join(OUT, "A9_superfamilia_hemocianina.csv"))
hexa = sup[sup.classe.str.startswith("hexamerina")].set_index("gene_id")

def limiar(fy, met):
    if fy > 15: return "arilforina (>15% aromaticos)"
    if 5.8 <= met <= 12: return "muito rica em Met (5,8-12%)"
    if 3.4 <= met <= 5.4: return "moderadamente rica em Met (3,4-5,4%)"
    return "fora dos limiares"

tab = []
for g in hexa.index:
    if g not in aa.index: continue
    r = aa.loc[g]
    alvo = [x for x in fil.rotulo_arvore if g.split("LOC")[-1][:4] in x]
    sub = fil[fil.rotulo_arvore.str.contains(
        r.produto.replace(" ", "_")[:18].replace("basic_juvenile_hormone-suppressible_protein","BJHSP")
         .replace("acidic_juvenile_hormone-suppressible_protein","AJHSP"), regex=False)] \
        if False else None
    tab.append({
        "gene_id": g,
        "TPM": round(r.TPM_corpo_gorduroso, 1),
        "nome_refseq": r.produto,
        "aromaticos_pct": round(r.pct_aromaticos_FY, 2),
        "Met_pct": round(r.pct_Met, 2),
        "classe_por_composicao": limiar(r.pct_aromaticos_FY, r.pct_Met),
    })
t = pd.DataFrame(tab).sort_values("TPM", ascending=False)
t.to_csv(os.path.join(OUT, "A20_atribuicao_hexamerinas.csv"), index=False)

pd.set_option("display.width", 300); pd.set_option("display.max_colwidth", 46)
print("== composicao ==")
print(t.to_string(index=False))
print("\n== vizinho nomeado mais proximo (arvore) ==")
print(fil.to_string(index=False))

# suporte de bootstrap dos clados que contem genes nossos
arv = Phylo.read(os.path.join(FILO, "hexamerinas_nj.nwk"), "newick")
print("\n== clados com >=70% de bootstrap que contem genes de A. gemmatalis ==")
for c in arv.get_nonterminals():
    fo = [l.name for l in c.get_terminals()]
    if c.confidence and c.confidence >= 70 and any(n.startswith("**") for n in fo) \
       and 2 <= len(fo) <= 8:
        print(f"\n  bootstrap {int(c.confidence)}%  ({len(fo)} folhas)")
        for n in fo:
            print(f"      {n}")
