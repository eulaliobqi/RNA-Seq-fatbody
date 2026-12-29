#!/usr/bin/env python
"""
09 - Composicao da amostra e transcritos abundantes sem anotacao (A6-A8, A16).

A6  fracao do transcriptoma atribuivel a proteina cuticular (integumento)
A7  fracao atribuivel a musculo da parede corporal
A8  marcadores negativos (bateria digestiva do intestino medio)
A16 transcritos abundantes sem dominio Pfam e sem nome informativo

A6 e A7 convertem em numero declarado o que antes era ressalva verbal sobre a
pureza da disseccao. A16 trata a ausencia de anotacao como resultado.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os
import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DADOS, OUT = os.path.join(BASE, "dados"), os.path.join(BASE, "resultados")
tpm = pd.read_csv(os.path.join(OUT, "tpm_todas_bibliotecas.csv"), index_col=0)
pfam = pd.read_csv(os.path.join(DADOS, "gene_to_pfam.csv"))
nomes = (pd.read_csv(os.path.join(DADOS, "gene_names_ncbi.csv"))
         .set_index("gene_id")["descricao_ncbi"].fillna(""))
CG, INT = "ID-18", [c for c in tpm.columns if c != "ID-18"]
med = tpm[INT].median(axis=1)
posto = tpm[CG].rank(ascending=False, method="min").astype(int)


def bloco(titulo, genes, nota=""):
    genes = [g for g in genes if g in tpm.index]
    s_cg = tpm.loc[genes, CG].sum()
    s_int = tpm.loc[genes, INT].sum(axis=0)
    print(f"\n-- {titulo} ({len(genes)} genes) {nota}")
    print(f"   corpo gorduroso : {s_cg:10.0f} TPM = {s_cg/1e4:6.2f}% do transcriptoma")
    print(f"   intestino medio : mediana {s_int.median()/1e4:6.2f}%  "
          f"(faixa {s_int.min()/1e4:.2f}-{s_int.max()/1e4:.2f}%)")
    print(f"   razao corpo gorduroso / mediana intestino: "
          f"{(s_cg/(s_int.median()+1e-9)):.1f}x")
    return {"componente": titulo, "n_genes": len(genes),
            "pct_corpo_gorduroso": s_cg / 1e4,
            "pct_mediana_intestino": s_int.median() / 1e4,
            "pct_min_intestino": s_int.min() / 1e4,
            "pct_max_intestino": s_int.max() / 1e4,
            "razao": s_cg / (s_int.median() + 1e-9)}

comp = []
print("=" * 72)
print("A6 / A7 / A8 - de que a biblioteca e feita")
print("=" * 72)

# ---- A6 integumento: proteina cuticular pelo consenso Rebers-Riddiford ----
cut_dom = pfam.loc[pfam.pfam_id == "Chitin_bind_4", "gene_id"].unique()
cut_nome = nomes[nomes.str.contains("cuticle|cuticular", case=False, na=False)].index
cut_curado = [g for g in tpm.index if g.startswith(("gene-CPR", "gene-Cpr",
                                                    "gene-Acp", "gene-Lcp"))]
cuticula = sorted(set(cut_dom) | set(cut_nome) | set(cut_curado))
comp.append(bloco("A6 proteina cuticular (integumento)", cuticula,
                  "[dominio Chitin_bind_4 + nome RefSeq 'cuticle' + rotulos CPR/Acp/Lcp]"))

# ---- A7 musculo da parede corporal ---------------------------------------
mus_pat = (r"troponin|myosin|tropomyosin|paramyosin|^actin|actin-\d|"
           r"muscle LIM|muscle-specific|titin|myophilin|calponin|flightin|"
           r"myosin light chain|myosin heavy chain")
musculo = sorted(nomes[nomes.str.contains(mus_pat, case=False, na=False,
                                          regex=True)].index)
comp.append(bloco("A7 musculo da parede corporal", musculo,
                  "[nome RefSeq de proteina contratil]"))

# ---- A8 bateria digestiva (controle negativo) ----------------------------
dig = sorted(pfam.loc[pfam.pfam_id.isin(
    ["Trypsin", "Trypsin_2", "Lipase", "Lipase_3", "Sugar_tr",
     "Peptidase_M14", "Propep_M14"]), "gene_id"].unique())
comp.append(bloco("A8 bateria digestiva (controle negativo)", dig,
                  "[Trypsin, Lipase, Sugar_tr, Peptidase_M14]"))

# ---- reserva, para a mesma escala ----------------------------------------
res = sorted(pfam.loc[pfam.pfam_id.isin(
    ["Hemocyanin_N", "Hemocyanin_M", "Hemocyanin_C"]), "gene_id"].unique())
# excluir as fenoloxidases, que compartilham o dominio mas nao sao reserva
res = [g for g in res if "PPO" not in g.upper()
       and "phenoloxidase" not in nomes.get(g, "").lower()]
comp.append(bloco("REF proteina de reserva (hexamerina)", res,
                  "[dominios Hemocyanin_N/M/C]"))

# ---- maquinaria de traducao ----------------------------------------------
rib = sorted(set(nomes[nomes.str.contains(r"ribosomal protein", case=False,
                                          na=False)].index)
             | {g for g in tpm.index if g.startswith(("gene-RpL", "gene-RpS",
                                                      "gene-RpLP", "gene-RpSA"))})
comp.append(bloco("REF proteina ribossomal (traducao)", rib,
                  "[nome RefSeq 'ribosomal protein' + rotulos RpL/RpS]"))

pd.DataFrame(comp).to_csv(
    os.path.join(OUT, "A6_A8_composicao_da_amostra.csv"), index=False)

# ---- A16 transcritos abundantes sem anotacao -----------------------------
print("\n" + "=" * 72)
print("A16 - transcritos abundantes sem anotacao funcional")
print("=" * 72)
com_pfam = set(pfam.gene_id.unique())
informativo = nomes[(nomes != "") &
                    (~nomes.str.startswith("uncharacterized"))].index
curado = {g for g in tpm.index if not g.startswith("gene-LOC")}
anotado = com_pfam | set(informativo) | curado

top500 = tpm[CG].sort_values(ascending=False).head(500).index
orfao = [g for g in top500 if g not in anotado]
tab = pd.DataFrame({
    "TPM_corpo_gorduroso": tpm.loc[orfao, CG],
    "TPM_mediana_intestino": med[orfao],
    "TPM_max_intestino": tpm.loc[orfao, INT].max(axis=1),
    "posto": posto[orfao],
    "pct_do_transcriptoma": tpm.loc[orfao, CG] / 1e4,
    "descricao_ncbi": [nomes.get(g, "") for g in orfao],
}).sort_values("TPM_corpo_gorduroso", ascending=False)
tab["razao_vs_intestino"] = (tab.TPM_corpo_gorduroso /
                             (tab.TPM_mediana_intestino + 1))
tab.to_csv(os.path.join(OUT, "A16_abundantes_sem_anotacao.csv"),
           index_label="gene_id")

print(f"\ngenes sem dominio Pfam e sem nome informativo entre os 500 mais "
      f"expressos: {len(orfao)}")
print(f"somam {tab.TPM_corpo_gorduroso.sum()/1e4:.2f}% do transcriptoma "
      f"do corpo gorduroso")
pd.set_option("display.width", 240)
print("\n-- os 15 mais abundantes --")
print(tab.head(15).round(1).to_string())

# quantos genes do genoma inteiro nao tem anotacao nenhuma
print(f"\ncobertura da anotacao no genoma: {len(anotado)}/{len(tpm)} genes "
      f"({len(anotado)/len(tpm)*100:.1f}%) tem dominio Pfam ou nome informativo")
