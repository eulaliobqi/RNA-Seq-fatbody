#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
23 - Caracterizacao do corpo gorduroso SEM comparacao com intestino medio.

Mudanca de escopo (28/12/2026): o trabalho passa a ser uma caracterizacao
descritiva de UMA biblioteca. Nenhum numero deste script usa as 12 bibliotecas
de intestino.

Consequencia de metodo que precisa ficar explicita: sem um segundo tecido,
"enriquecido" e "especifico" deixam de ser afirmacoes possiveis. Tudo passa a
ser ABUNDANCIA ABSOLUTA dentro da biblioteca (TPM e posicao no ranking).

Em particular, a bateria digestiva nao pode mais ser definida como "genes
altos no intestino". Passa a ser definida pelo NOME do produto no RefSeq
(tripsina, quimotripsina, elastase...), que e uma definicao independente
desta amostra.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os, re, json
import numpy as np, pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DADOS, OUT = os.path.join(BASE, "dados"), os.path.join(BASE, "resultados")
SAI = os.path.join(OUT, "somente_CG"); os.makedirs(SAI, exist_ok=True)

tpm_all = pd.read_csv(os.path.join(OUT, "tpm_todas_bibliotecas.csv"), index_col=0)
tpm = tpm_all["ID-18"].copy()                      # <<< so o corpo gorduroso
del tpm_all

d = pd.read_csv(os.path.join(DADOS, "gene_names_ncbi.csv"))
nomes = dict(zip(d["gene_id"], d["descricao_ncbi"].astype("object").fillna("")))
for g in tpm.index:
    if not nomes.get(g) and not g.startswith("gene-LOC"):
        nomes[g] = g.replace("gene-", "")
def nome(g): return nomes.get(g, "") or ""

pfam = pd.read_csv(os.path.join(DADOS, "gene_to_pfam.csv"))
cg_, cd_ = pfam.columns[0], pfam.columns[-1]
# gene_to_pfam.csv MISTURA nome de dominio e acesso na mesma coluna, e com
# caixa variavel. Indexar pela string crua subconta: "Trypsin" perde as linhas
# que trazem "PF00089", e vice-versa. A chave vai em CAIXA ALTA e toda consulta
# tambem, de modo que os dois nomes de um mesmo dominio somem no mesmo conjunto.
# Mesma regra de codigo/34_familias_canonicas.py, que e a fonte canonica.
por_dom = (pfam.assign(_k=pfam[cd_].astype(str).str.upper())
               .groupby("_k")[cg_].apply(lambda s: sorted(set(s))).to_dict())

rank = tpm.rank(ascending=False, method="min").astype(int)
TOT = tpm.sum()

def por_dominio(doms):
    s = set()
    for x in doms: s |= set(por_dom.get(str(x).upper(), []))
    return sorted(s & set(tpm.index))
def por_nome(rx):
    r = re.compile(rx, re.I)
    return sorted(g for g in tpm.index if r.search(nome(g)))
def bloco(genes, rotulo):
    g = [x for x in genes if x in tpm.index]
    if not g: return None
    v = tpm.loc[g]
    return {"grupo": rotulo, "n_genes": len(g),
            "TPM": round(v.sum(), 1),
            "pct_da_biblioteca": round(100 * v.sum() / TOT, 4),
            "TPM_maior_gene": round(v.max(), 1),
            "melhor_posicao": int(rank.loc[g].min())}
def tabela(genes, arq):
    g = [x for x in genes if x in tpm.index]
    t = pd.DataFrame({"nome_refseq": [nome(x) for x in g],
                      "TPM": tpm.loc[g].round(2),
                      "pct_da_biblioteca": (100 * tpm.loc[g] / TOT).round(4),
                      "posicao_no_ranking": rank.loc[g]}).sort_values("TPM", ascending=False)
    t.to_csv(os.path.join(SAI, arq))
    return t

print("=" * 76)
print("PERFIL GERAL DA BIBLIOTECA (so ID-18)")
print("=" * 76)
G = {"genes_anotados": int(len(tpm)),
     "detectados": int((tpm > 0).sum()),
     "TPM_maior_1": int((tpm > 1).sum()),
     "TPM_maior_5": int((tpm > 5).sum())}
s = tpm.sort_values(ascending=False)
cum = s.cumsum() / TOT
G["genes_50pct"] = int((cum < 0.5).sum() + 1)
G["genes_90pct"] = int((cum < 0.9).sum() + 1)
G["top10_pct"] = round(100 * s.head(10).sum() / TOT, 2)
G["top50_pct"] = round(100 * s.head(50).sum() / TOT, 2)
G["top100_pct"] = round(100 * s.head(100).sum() / TOT, 2)
x = np.sort(tpm.values); n = len(x)
G["gini"] = round(float((2*np.arange(1,n+1)-n-1).dot(x)/(n*x.sum())), 4)
p = tpm[tpm > 0] / TOT
G["shannon_H"] = round(float(-(p*np.log(p)).sum()), 3)
G["genes_efetivos"] = int(np.exp(G["shannon_H"]))
for k, v in G.items(): print(f"  {k:20s} {v}")

print("\n== os 15 transcritos mais abundantes ==")
top = tabela(list(s.head(15).index), "top15.csv")
print(top.to_string())

# ---------------------------------------------------------------- composicao
print("\n" + "=" * 76)
print("COMPOSICAO FUNCIONAL (fracao absoluta da biblioteca)")
print("=" * 76)
sup = pd.read_csv(os.path.join(OUT, "A9_superfamilia_hemocianina.csv"))
hexa = list(sup[sup.classe.str.startswith("hexamerina")].gene_id)
ribo = sorted(set(por_nome(r"ribosomal protein (S|L)")) |
              {g for g in tpm.index if re.fullmatch(r"gene-Rp(L|S)[0-9A-Za-z]*", g)})
cut = sorted(set(por_dominio(["Chitin_bind_4", "PF00379"])) |
             set(por_nome(r"cuticle|cuticular")) |
             {g for g in tpm.index if re.match(r"gene-(CPR|Cpr|Acp|Lcp)", g)})
mus = por_nome(r"troponin|myosin|tropomyosin|paramyosin|^actin|actin-\d|muscle LIM|"
               r"muscle-specific|titin|myophilin|calponin|flightin")
DIG = r"\btrypsin|chymotrypsin|elastase|carboxypeptidase [AB]|aminopeptidase N"
# "antichymotrypsin" casa com o padrao acima e NAO diz "inhibitor" no nome, mas
# e serpina (PF00079): inibidor de protease, o oposto de uma protease digestiva.
# Onze genes entravam por aqui, inflando a bateria digestiva em 371 TPM e
# colocando uma serpina na posicao 363 como "a protease digestiva mais
# abundante". O domínio desempata, como manda a regra do projeto.
SERP = set(por_dominio(["Serpin", "PF00079"]))
dig = [g for g in por_nome(DIG)
       if "inhibitor" not in nome(g).lower() and g not in SERP]
COMP = [(hexa, "proteína de reserva (hexamerina)"),
        (ribo, "proteína ribossomal"),
        (cut,  "proteína cuticular (integumento)"),
        (mus,  "músculo da parede corporal"),
        (dig,  "protease de tipo digestivo")]
linhas = [bloco(g, r) for g, r in COMP]
tc = pd.DataFrame([x for x in linhas if x]).sort_values("pct_da_biblioteca", ascending=False)
print(tc.to_string(index=False))
tc.to_csv(os.path.join(SAI, "composicao.csv"), index=False)
for g, r in COMP:
    tabela(g, "comp_" + r.split()[0].replace("ã","a").replace("ú","u") + ".csv")

print(f"\n-- as proteases de tipo digestivo, uma a uma (n={len(dig)}) --")
td = tabela(dig, "proteases_digestivas.csv")
print(td.head(10).to_string())
print(f"\n  somam {tpm.loc[dig].sum():.1f} TPM = "
      f"{100*tpm.loc[dig].sum()/TOT:.3f}% da biblioteca")
print(f"  o mais expresso esta na posicao {rank.loc[dig].min()} de {len(tpm)}")

# ------------------------------------------------------- inibidores/proteases
print("\n" + "=" * 76)
print("INIBIDORES DE PROTEASE")
print("=" * 76)
INIB = {"serpina": ["Serpin", "PF00079"],
        "Kazal": ["Kazal_1", "Kazal_2", "PF00050", "PF07648"],
        "TIL / antitripsina-like": ["TIL", "PF01826"],
        "Kunitz/BPTI": ["Kunitz_BPTI", "PF00014"],
        "pró-domínio I29": ["Inhibitor_I29", "PF08246"],
        "WAP": ["WAP", "PF00095"],
        "tireoglobulina tipo 1": ["Thyroglobulin_1", "PF00086"],
        "pacifastina": ["Pacifastin_I", "PF05375"],
        "cistatina": ["Cystatin", "PF00031"],
        "antistasina": ["Antistasin", "PF02822"],
        "α2-macroglobulina": ["A2M", "A2M_N", "A2M_N_2", "A2M_comp", "A2M_recep",
                              "PF00207", "PF01835", "PF07678", "PF07703",
                              "PF07677"]}
li, todos = [], set()
for r, dm in INIB.items():
    g = por_dominio(dm); todos |= set(g)
    b = bloco(g, r)
    if b: li.append(b); tabela(g, f"inib_{r.split()[0].replace('/','_')}.csv")
ti = pd.DataFrame(li).sort_values("TPM", ascending=False)
print(ti.to_string(index=False))
ti.to_csv(os.path.join(SAI, "inibidores.csv"), index=False)
todos = sorted(todos)
print(f"\nTOTAL (genes únicos): {len(todos)} genes, {tpm.loc[todos].sum():.1f} TPM "
      f"= {100*tpm.loc[todos].sum()/TOT:.3f}% da biblioteca")
print("\n-- os 10 inibidores mais abundantes --")
print(tabela(todos, "inibidores_todos.csv").head(10).to_string())

PROT = {"tipo tripsina (PF00089)": ["Trypsin", "Trypsin_2", "PF00089"],
        "com domínio CLIP": ["CLIP", "PF12032"],
        "peptidase C1 (catepsina)": ["Peptidase_C1", "Peptidase_C1_2", "PF00112"],
        "carboxipeptidase M14": ["Peptidase_M14", "Propep_M14",
                                 "PF00246", "PF02244"],
        "aminopeptidase M1": ["Peptidase_M1", "ERAP1_C", "PF01433", "PF11838"],
        "peptidase M13": ["Peptidase_M13", "Peptidase_M13_N",
                          "PF01431", "PF05649"]}
lp = [bloco(por_dominio(dm), r) for r, dm in PROT.items()]
tp_ = pd.DataFrame([x for x in lp if x]).sort_values("TPM", ascending=False)
print("\n== proteases ==")
print(tp_.to_string(index=False))
tp_.to_csv(os.path.join(SAI, "proteases.csv"), index=False)

json.dump(G, open(os.path.join(SAI, "perfil_geral.json"), "w"), indent=1)
print("\nescrito em resultados/somente_CG/")
