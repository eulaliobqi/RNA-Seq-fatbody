# -*- coding: utf-8 -*-
"""
33 - Caracterizacao de dominios conservados: regulacao proteolitica,
     imunidade inata e melanizacao (pedido 7 do editor).

Regra do projeto: familia identificada por DOMINIO Pfam sempre que o dominio
for diagnostico. Onde nao existe dominio diagnostico (a cascata de
melanizacao, por exemplo, usa o mesmo PF00089 das digestivas), a atribuicao e
pelo nome do produto RefSeq, e isso vem declarado na coluna 'criterio'.

Cada modulo traz, alem da abundancia, o resultado dos testes de
enriquecimento do script 28 quando o conjunto e testavel.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os, io, json, re
import pandas as pd, numpy as np

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT  = os.path.join(BASE, "resultados", "imunidade"); os.makedirs(OUT, exist_ok=True)

tpm  = pd.read_csv(os.path.join(BASE, "resultados", "tpm_todas_bibliotecas.csv"),
                   index_col=0)["ID-18"]
pf   = pd.read_csv(os.path.join(BASE, "dados", "gene_to_pfam.csv"))
nom  = pd.read_csv(os.path.join(BASE, "dados", "gene_names_ncbi.csv"))
col_nome = [c for c in nom.columns if "desc" in c.lower() or "name" in c.lower()][-1]
nome = dict(zip(nom.iloc[:, 0], nom[col_nome].astype(str)))

TOTAL = float(tpm.sum())
rank  = tpm.rank(ascending=False, method="min").astype(int)

def por_pfam(*ids):
    """O arquivo gene_to_pfam.csv mistura NOME de dominio (Serpin) e ACESSO
    (PF00079), e nem todo gene traz os dois. Casar so pelo acesso subconta:
    Serpin devolve 45 genes por nome e 41 por acesso. Por isso cada familia
    e consultada pelas duas formas, como no script 23 do manuscrito."""
    v = pf.pfam_id.astype(str).str.upper()
    s = set()
    for i in ids: s |= set(pf[v == i.upper()].gene_id)
    return {g for g in s if g in tpm.index}

def por_nome(rx, excluir=None):
    s = {g for g, n in nome.items() if g in tpm.index and re.search(rx, str(n), re.I)}
    if excluir: s = {g for g in s if not re.search(excluir, str(nome.get(g, "")), re.I)}
    return s

# ------------------------------------------------------------- definicoes
MODULOS = {
 "Reconhecimento (PRR)": [
   ("PGRP - peptidoglicano",        "Pfam Amidase_2/PF01510",
      por_pfam("Amidase_2","PF01510")),
   ("beta-GRP / GNBP",              "nome RefSeq (beta-1,3-glucan-binding)",
      por_nome(r"beta-1,3-glucan.?binding|gram-negative bacteria.?binding")),
   ("lectina tipo C",               "Pfam Lectin_C/PF00059",
      por_pfam("Lectin_C","PF00059")),
   ("receptor scavenger SRCR",      "Pfam SRCR/PF00530", por_pfam("SRCR","PF00530")),
   ("galectina",                    "Pfam Gal-bind_lectin/PF00337",
      por_pfam("Gal-bind_lectin","PF00337")),
   ("hemocitina / von Willebrand D","Pfam VWD/PF00094", por_pfam("VWD","PF00094")),
 ],
 "Sinalizacao": [
   ("dominio TIR (via Toll)",       "Pfam TIR/PF01582", por_pfam("TIR","TIR_2","PF01582")),
   ("dominio morte (DD)",           "Pfam Death/PF00531", por_pfam("Death","PF00531")),
   ("Rel / NF-kB (Dorsal, Relish)", "Pfam RHD_DNA_bind/PF00554",
      por_pfam("RHD_DNA_bind","RHD_dimer","PF00554")),
   ("ankirina (Cactus/IkB)",        "Pfam Ank*/PF00023",
      por_pfam("Ank","Ank_2","Ank_4","Ank_5","PF00023","PF12796","PF13637")),
   ("STAT",                         "Pfam STAT_bind/PF02864",
      por_pfam("STAT_bind","STAT_int","PF02864","PF02865")),
 ],
 "Cascata proteolitica / melanizacao": [
   ("serino-protease com dominio CLIP", "Pfam CLIP/PF12032", por_pfam("CLIP","PF12032")),
   # PPO: nesta anotacao nenhum gene se chama "prophenoloxidase". Os dois PPOs
   # existem como SIMBOLO (gene-PPO1, gene-PPO2) e carregam Hemocyanin_N/M/C.
   # gene-Ppox NAO e fenoloxidase: tem Amino_oxidase (PF01593), e
   # protoporfirinogenio oxidase, da via do heme.
   ("profenoloxidase (PPO)",        "simbolo genico + Hemocyanin_N/M/C",
      {g for g in por_pfam("Hemocyanin_N","Hemocyanin_M","Hemocyanin_C",
                           "PF03723","PF03722","PF00372")
         if re.fullmatch(r"gene-PPO\d+", str(g), re.I)}),
   ("enzima/fator ativador de PPO", "nome RefSeq",
      por_nome(r"phenoloxidase.?activat")),
   ("serpina",                      "Pfam Serpin/PF00079", por_pfam("Serpin","PF00079")),
   ("decarboxilase de L-aminoacido aromatico (DDC)", "nome RefSeq",
      por_nome(r"aromatic-L-amino-acid decarboxylase")),
   ("yellow / royal jelly",         "Pfam Yellow/PF03022", por_pfam("Yellow","PF03022")),
 ],
 "Efetores": [
   ("lisozima",                     "Pfam Lys/Destabilase/PF00062",
      por_pfam("Lys","Destabilase","Glyco_hydro_25","PF00062","PF01374","PF18013")),
   ("peptideo antimicrobiano classico", "nome RefSeq",
      por_nome(r"gloverin|cecropin|attacin|lebocin|gallerimycin|moricin|defensin")),
   ("proteina de ligacao a lipopolissacarideo", "nome RefSeq",
      por_nome(r"lipopolysaccharide.?binding")),
   ("transferrina",                 "Pfam Transferrin/PF00405",
      por_pfam("Transferrin","PF00405")),
   ("ferritina",                    "Pfam Ferritin/PF00210",
      por_pfam("Ferritin","Ferritin_2","PF00210")),
 ],
 "Regulacao proteolitica geral": [
   ("proteassoma (subunidades)",    "Pfam Proteasome/PF00227",
      por_pfam("Proteasome","Proteasome_A_N","PF00227","PF10584")),
   ("ubiquitina",                   "Pfam ubiquitin/PF00240",
      por_pfam("ubiquitin","Ubiquitin_2","PF00240")),
   ("inibidor tipo Kazal",          "Pfam Kazal_1/Kazal_2", por_pfam("Kazal_1","Kazal_2","PF00050","PF07648")),
   ("inibidor tipo TIL",            "Pfam TIL/PF01826", por_pfam("TIL","PF01826")),
   ("alfa-2-macroglobulina",        "Pfam A2M/PF00207",
      por_pfam("A2M","A2M_N","A2M_N_2","A2M_comp","A2M_recep","PF00207")),
 ],
}

# ---------------------------------------------- enriquecimento do script 28
gse = pd.read_csv(os.path.join(BASE, "resultados", "enriquecimento",
                               "B01_gsea_ranque_tpm.csv"))
gse_pf = {c.split(":", 1)[1].upper(): (n, q) for c, n, q in
          zip(gse.conjunto, gse.NES, gse.q_BH) if c.startswith("PFAM:")}

linhas = []
print("MODULOS DE IMUNIDADE E REGULACAO PROTEOLITICA NO CORPO GORDUROSO\n")
for mod, itens in MODULOS.items():
    print(f"== {mod} ==")
    for rot, crit, genes in itens:
        if not genes:
            print(f"   {rot:42s} nenhum gene recuperado"); continue
        g = sorted(genes)
        s = float(tpm.loc[g].sum()); pct = 100 * s / TOTAL
        melhor = tpm.loc[g].idxmax(); pos = int(rank.loc[melhor])
        pfid = re.search(r"PF\d{5}", crit)
        nes = q = None
        if pfid and pfid.group(0).upper() in gse_pf:
            nes, q = gse_pf[pfid.group(0).upper()]
        linhas.append(dict(modulo=mod, familia=rot, criterio=crit, n_genes=len(g),
                           TPM=round(s, 1), pct_biblioteca=round(pct, 4),
                           melhor_gene=melhor, nome_melhor=nome.get(melhor, ""),
                           TPM_melhor=round(float(tpm.loc[melhor]), 1),
                           posicao_melhor=pos,
                           GSEA_NES=None if nes is None else round(nes, 2),
                           GSEA_q=None if q is None else f"{q:.2e}"))
        extra = f"  GSEA NES {nes:5.2f} q {q:.1e}" if nes is not None else ""
        print(f"   {rot:42s} n={len(g):4d}  {s:9.1f} TPM  {pct:7.4f}%  "
              f"pos.{pos:5d}{extra}")
    print()

d = pd.DataFrame(linhas)
d.to_csv(os.path.join(OUT, "C01_modulos_imunidade.csv"), index=False, encoding="utf-8")

# ------------------------------------------------- contraste central do artigo
dig = por_nome(r"\btrypsin|chymotrypsin|elastase|carboxypeptidase [AB]|aminopeptidase N",
               excluir=r"inhibitor")
clip = por_pfam("CLIP","PF12032")
print("CONTRASTE CENTRAL — o mesmo dominio catalitico, dois destinos")
for rot, g in [("proteases de tipo digestivo (nome RefSeq)", dig),
               ("serino-proteases CLIP (melanizacao)", clip)]:
    g = [x for x in g if x in tpm.index]
    s = tpm.loc[g].sum(); m = tpm.loc[g].idxmax()
    print(f"   {rot:44s} n={len(g):4d}  {s:9.1f} TPM  "
          f"{100*s/TOTAL:7.4f}%  melhor na posicao {int(rank.loc[m])}")

json.dump({"n_modulos": len(MODULOS), "n_familias": len(d),
           "TPM_total_biblioteca": TOTAL},
          io.open(os.path.join(OUT, "C02_resumo.json"), "w", encoding="utf-8"),
          indent=1, ensure_ascii=False)
print(f"\n-> {OUT}/C01_modulos_imunidade.csv  ({len(d)} familias)")
