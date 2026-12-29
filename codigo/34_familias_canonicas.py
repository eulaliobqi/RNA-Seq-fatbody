# -*- coding: utf-8 -*-
"""
34 - FONTE UNICA DE VERDADE das familias genicas.

Motivo: a auditoria encontrou definicoes concorrentes para a mesma familia
espalhadas por varios scripts (peptideos antimicrobianos davam 21 genes por
dominio e 19 por nome; lisozima aparecia no manuscrito com 18 genes sem que
nenhum script reproduzisse esse numero). A partir daqui toda familia e
definida UMA vez, aqui, e todo numero do manuscrito sai deste CSV.

Regra do projeto: dominio Pfam sempre que houver dominio diagnostico. Onde nao
ha, o criterio e o nome do produto RefSeq e isso vem declarado na saida, com a
razao. O arquivo gene_to_pfam.csv mistura NOME de dominio e ACESSO, portanto
toda consulta por dominio usa as duas formas.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os, io, re, json
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT  = os.path.join(BASE, "resultados"); os.makedirs(OUT, exist_ok=True)

tpm = pd.read_csv(os.path.join(OUT, "tpm_todas_bibliotecas.csv"), index_col=0)["ID-18"]
pf  = pd.read_csv(os.path.join(BASE, "dados", "gene_to_pfam.csv"))
nm  = pd.read_csv(os.path.join(BASE, "dados", "gene_names_ncbi.csv"))
cn  = [c for c in nm.columns if "desc" in c.lower() or "name" in c.lower()][-1]
nome = {k: ("" if pd.isna(v) else str(v)) for k, v in zip(nm.iloc[:, 0], nm[cn])}

TOTAL = float(tpm.sum())
rank  = tpm.rank(ascending=False, method="min").astype(int)
PFU   = pf.pfam_id.astype(str).str.upper()

def D(*ids):
    """genes por dominio Pfam, casando NOME e ACESSO"""
    s = set()
    for i in ids: s |= set(pf[PFU == i.upper()].gene_id)
    return {g for g in s if g in tpm.index}

def N(rx, excluir=None):
    """genes por nome de produto RefSeq"""
    s = {g for g in tpm.index if re.search(rx, nome.get(g, ""), re.I)}
    if excluir: s = {g for g in s if not re.search(excluir, nome.get(g, ""), re.I)}
    return s

def S(rx):
    """genes por simbolo (o proprio identificador)"""
    return {g for g in tpm.index if re.fullmatch(rx, str(g), re.I)}

# ============================================================== DEFINICOES
# (familia, grupo, criterio declarado, conjunto)
FAM = [
 # ---- reserva --------------------------------------------------------
 ("proteína de reserva (hexamerina)", "reserva", "Pfam Hemocyanin_N/M/C, menos os PPO",
   D("Hemocyanin_N","Hemocyanin_M","Hemocyanin_C","PF03723","PF03722","PF00372")
   - S(r"gene-PPO\d+")),
 ("profenoloxidase (PPO)", "melanização",
   "Pfam Hemocyanin_N/M/C + símbolo PPO; o domínio é o mesmo das hexamerinas, "
   "por isso o símbolo desempata",
   D("Hemocyanin_N","Hemocyanin_M","Hemocyanin_C","PF03723","PF03722","PF00372")
   & S(r"gene-PPO\d+")),
 # ---- tradução e proteólise geral ------------------------------------
 # Ribossomais e cuticulares nao tem um unico dominio diagnostico, e boa parte
 # desses genes carrega SIMBOLO proprio (gene-RpL23, gene-CPR21) e descricao
 # RefSeq vazia. Por isso o criterio e nome OU simbolo, declarado como tal.
 ("proteína ribossomal", "tradução", "nome RefSeq + símbolo gene-Rp[LS]*",
   N(r"ribosomal protein (S|L)") | S(r"gene-Rp(L|S)[0-9A-Za-z]*")),
 ("proteassoma", "proteólise", "Pfam Proteasome/Proteasome_A_N",
   D("Proteasome","Proteasome_A_N","PF00227","PF10584")),
 ("ubiquitina", "proteólise", "Pfam ubiquitin/Ubiquitin_2",
   D("ubiquitin","Ubiquitin_2","PF00240")),
 # ---- proteases ------------------------------------------------------
 ("protease tipo tripsina (todas)", "protease", "Pfam Trypsin/Trypsin_2",
   D("Trypsin","Trypsin_2","PF00089")),
 ("serino-protease com domínio CLIP", "melanização", "Pfam CLIP",
   D("CLIP","PF12032")),
 ("protease de tipo digestivo", "protease",
   "nome RefSeq (PF00089 não distingue digestiva de melanização), menos "
   "qualquer gene com domínio Serpin: 'antichymotrypsin' casa com o nome e é "
   "inibidor, não protease",
   N(r"\btrypsin|chymotrypsin|elastase|carboxypeptidase [AB]|aminopeptidase N",
     excluir=r"inhibitor") - D("Serpin", "PF00079")),
 ("peptidase C1 (catepsina)", "protease", "Pfam Peptidase_C1",
   D("Peptidase_C1","Peptidase_C1_2","PF00112")),
 ("carboxipeptidase M14", "protease", "Pfam Peptidase_M14/Propep_M14",
   D("Peptidase_M14","Propep_M14","PF00246","PF02244")),
 ("aminopeptidase M1", "protease", "Pfam Peptidase_M1/ERAP1_C",
   D("Peptidase_M1","ERAP1_C","PF01433","PF11838")),
 ("peptidase M13", "protease", "Pfam Peptidase_M13",
   D("Peptidase_M13","Peptidase_M13_N","PF01431","PF05649")),
 # ---- inibidores de protease -----------------------------------------
 ("inibidor: serpina", "inibidor", "Pfam Serpin", D("Serpin","PF00079")),
 ("inibidor: Kazal", "inibidor", "Pfam Kazal_1/Kazal_2",
   D("Kazal_1","Kazal_2","PF00050","PF07648")),
 ("inibidor: TIL", "inibidor", "Pfam TIL", D("TIL","PF01826")),
 ("inibidor: Kunitz/BPTI", "inibidor", "Pfam Kunitz_BPTI",
   D("Kunitz_BPTI","PF00014")),
 ("inibidor: pró-domínio I29", "inibidor", "Pfam Inhibitor_I29",
   D("Inhibitor_I29","PF08246")),
 ("inibidor: WAP", "inibidor", "Pfam WAP", D("WAP","PF00095")),
 ("inibidor: tireoglobulina tipo 1", "inibidor", "Pfam Thyroglobulin_1",
   D("Thyroglobulin_1","PF00086")),
 ("inibidor: pacifastina", "inibidor", "Pfam Pacifastin_I",
   D("Pacifastin_I","PF05375")),
 ("inibidor: cistatina", "inibidor", "Pfam Cystatin", D("Cystatin","PF00031")),
 ("inibidor: antistasina", "inibidor", "Pfam Antistasin", D("Antistasin","PF02822")),
 ("inibidor: α2-macroglobulina", "inibidor", "Pfam A2M*",
   D("A2M","A2M_N","A2M_N_2","A2M_comp","A2M_recep","PF00207")),
 # ---- imunidade ------------------------------------------------------
 ("lisozima", "imunidade", "Pfam Lys + Destabilase",
   D("Lys","Destabilase","PF00062","PF18013")),
 ("peptídeo antimicrobiano clássico", "imunidade",
   "Pfam Cecropin/Attacin/Gloverin/Moricin/Lebocin",
   # PF00881 (nitrorredutase, gene-Iyd) NAO e peptideo antimicrobiano: entrou
   # por engano numa versao anterior desta lista e foi removido. PF01097 e o
   # dominio de defensina de inseto; o unico gene que o carrega esta a 0 TPM,
   # assim como o unico gene com dominio Moricin.
   D("Cecropin","Attacin_N","Attacin_C","Gloverin","Moricin","Lebocin",
     "Defensin_2","PF01097")),
 ("lectina tipo C", "imunidade", "Pfam Lectin_C", D("Lectin_C","PF00059")),
 ("PGRP", "imunidade", "Pfam Amidase_2", D("Amidase_2","PF01510")),
 ("ferritina", "imunidade", "Pfam Ferritin", D("Ferritin","Ferritin_2","PF00210")),
 ("transferrina", "imunidade", "Pfam Transferrin", D("Transferrin","PF00405")),
 ("fator ativador de fenoloxidase", "melanização",
   "nome RefSeq: são serino-proteases CLIP, sem domínio próprio",
   N(r"phenoloxidase.?activat")),
 ("yellow / royal jelly", "melanização", "Pfam Yellow", D("Yellow","PF03022")),
 # ---- tecido associado -----------------------------------------------
 ("proteína cuticular", "integumento",
   "Pfam Chitin_bind_4 + nome RefSeq + símbolo CPR/Acp/Lcp",
   D("Chitin_bind_4","PF00379") | N(r"cuticle|cuticular")
   | {g for g in tpm.index if re.match(r"gene-(CPR|Cpr|Acp|Lcp)", str(g))}),
 ("músculo da parede corporal", "integumento", "nome RefSeq (proteínas contráteis)",
   N(r"troponin|myosin|tropomyosin|paramyosin|^actin|actin-\d|muscle LIM|"
     r"muscle-specific|titin|myophilin|calponin|flightin")),
]

linhas = []
for fam, grupo, crit, genes in FAM:
    g = sorted(genes)
    if not g:
        linhas.append(dict(familia=fam, grupo=grupo, criterio=crit, n_genes=0,
                           TPM=0.0, pct_biblioteca=0.0, melhor_gene="", 
                           nome_melhor="", TPM_melhor=0.0, posicao_melhor=None))
        continue
    v = tpm.loc[g]; s = float(v.sum()); mg = v.idxmax()
    linhas.append(dict(familia=fam, grupo=grupo, criterio=crit, n_genes=len(g),
                       TPM=round(s, 1), pct_biblioteca=round(100*s/TOTAL, 4),
                       melhor_gene=mg, nome_melhor=nome.get(mg, ""),
                       TPM_melhor=round(float(v.max()), 1),
                       posicao_melhor=int(rank.loc[mg])))
d = pd.DataFrame(linhas)
d.to_csv(os.path.join(OUT, "FAMILIAS_CANONICAS.csv"), index=False, encoding="utf-8")

# a mesma definicao, gene a gene: a Figura 5 mostra a distribuicao dentro de
# cada familia, e nao so o total, porque um total alto pode vir de um gene so.
# Um gene pode aparecer em mais de uma familia (um inibidor com dois dominios),
# igual ao agregado; e por isso que o total unico de inibidores e menor que a
# soma das familias.
por_gene = []
for fam, grupo, crit, genes in FAM:
    for g in sorted(genes):
        por_gene.append(dict(gene_id=g, familia=fam, grupo=grupo,
                             TPM=round(float(tpm.loc[g]), 2),
                             posicao=int(rank.loc[g]), nome_refseq=nome.get(g, "")))
pg = pd.DataFrame(por_gene)
pg.to_csv(os.path.join(OUT, "FAMILIAS_GENES.csv"), index=False, encoding="utf-8")
# conferencia: o agregado tem de bater com a soma do detalhe, familia a familia
for fam, grupo, crit, genes in FAM:
    if not genes: continue
    a = float(d.loc[d.familia == fam, "TPM"].iloc[0])
    b = round(float(pg.loc[pg.familia == fam, "TPM"].sum()), 1)
    assert abs(a - b) < 0.3, f"{fam}: agregado {a} != detalhe {b}"

# total de inibidores, contando cada gene uma unica vez
inib = set()
for fam, grupo, crit, genes in FAM:
    if grupo == "inibidor": inib |= genes
inib = sorted(inib)
ti = float(tpm.loc[inib].sum())

print("FAMILIAS CANONICAS — toda a contabilidade do artigo sai daqui\n")
print(f"{'família':38s} {'n':>4s} {'TPM':>10s} {'%':>8s} {'pos.':>6s}  critério")
for _, r in d.sort_values(["grupo", "TPM"], ascending=[True, False]).iterrows():
    print(f"{r.familia[:38]:38s} {r.n_genes:4d} {r.TPM:10.1f} {r.pct_biblioteca:8.4f} "
          f"{str(r.posicao_melhor):>6s}  {r.criterio[:44]}")
print(f"\nINIBIDORES, total de genes únicos: {len(inib)}, {ti:.1f} TPM "
      f"= {100*ti/TOTAL:.3f}% (menor que a soma das famílias: "
      f"alguns genes carregam mais de um domínio inibidor)")
json.dump({"TPM_total": TOTAL, "n_familias": len(d),
           "inibidores_genes_unicos": len(inib), "inibidores_TPM": round(ti,1),
           "inibidores_pct": round(100*ti/TOTAL, 4)},
          io.open(os.path.join(OUT, "FAMILIAS_resumo.json"), "w", encoding="utf-8"),
          indent=1, ensure_ascii=False)
print(f"\n-> {OUT}/FAMILIAS_CANONICAS.csv")
