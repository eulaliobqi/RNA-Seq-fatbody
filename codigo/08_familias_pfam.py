#!/usr/bin/env python
"""
08 - Inventario de familias genicas por dominio Pfam (A9-A15).

Regra do projeto: familia SEMPRE por dominio Pfam, nunca por nome de gene.
Nesta anotacao a maioria dos genes so tem rotulo LOC; filtrar por nome
devolve lista vazia sem erro. O nome RefSeq (de 05_nomes_refseq.py) entra
apenas como conferencia cruzada, nunca como criterio de selecao.

Para cada familia sai uma tabela com todos os membros e, no fim, uma tabela
agregada com a fracao do transcriptoma que cada familia ocupa.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os
import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DADOS, OUT = os.path.join(BASE, "dados"), os.path.join(BASE, "resultados")
FAMOUT = os.path.join(OUT, "familias")
os.makedirs(FAMOUT, exist_ok=True)

tpm = pd.read_csv(os.path.join(OUT, "tpm_todas_bibliotecas.csv"), index_col=0)
pfam = pd.read_csv(os.path.join(DADOS, "gene_to_pfam.csv"))
nomes = (pd.read_csv(os.path.join(DADOS, "gene_names_ncbi.csv"))
         .set_index("gene_id")["descricao_ncbi"].fillna(""))
CG, INT = "ID-18", [c for c in tpm.columns if c != "ID-18"]
TOTAL = tpm[CG].sum()
posto = tpm[CG].rank(ascending=False, method="min").astype(int)

FAMILIAS = {
    # --- A9 reserva ---
    "A9_hexamerinas_reserva":      ["Hemocyanin_N", "Hemocyanin_M", "Hemocyanin_C"],
    # --- A10 transporte de lipidio ---
    "A10_LLTP_vitelogenina":       ["Vitellogenin_N", "DUF1943"],
    "A10_receptor_lipoforina":     ["Ldl_recept_a"],
    # --- A11 eixo do hormonio juvenil ---
    "A11_JHBP":                    ["JHBP"],
    "A11_carboxilesterase_JHE":    ["COesterase"],
    "A11_epoxido_hidrolase_JHEH":  ["Abhydrolase_1"],
    # --- A12 imunidade humoral ---
    "A12_CLIP_serinoproteases":    ["CLIP"],
    "A12_lectinas_C":              ["Lectin_C"],
    "A12_TIR_Toll":                ["TIR", "TIR_2"],
    "A12_serpinas":                ["Serpin"],
    "A12_peptideos_antimicrobianos": ["Cecropin", "Attacin_N", "Attacin_C",
                                      "Gloverin", "Moricin"],
    "A12_dominio_Ig":              ["Ig_3", "I-set"],
    "A12_transferrina_ferritina":  ["Transferrin", "Ferritin"],
    "A12_fenoloxidase_Cu":         ["Cu-oxidase", "Cu-oxidase_2", "Cu-oxidase_3"],
    # --- A13 cuticula ---
    "A13_proteinas_cuticulares":   ["Chitin_bind_4"],
    "A13_ligacao_quitina_outros":  ["Chitin_bind_2", "CBM_14"],
    # --- A14 destoxificacao ---
    "A14_citocromo_p450":          ["p450"],
    "A14_glutationa_transferase":  ["GST_N", "GST_C", "GST_N_3", "GST_N_4",
                                    "GST_C_2", "GST_C_3", "GST_C_6"],
    "A14_UDP_glicosiltransferase": ["UDPGT"],
    "A14_transportador_ABC":       ["ABC_tran"],
    # --- A15 digestao (controle negativo) ---
    "A15_tripsinas":               ["Trypsin", "Trypsin_2"],
    "A15_lipases":                 ["Lipase", "Lipase_3"],
    "A15_transportador_acucar":    ["Sugar_tr"],
    "A15_carboxipeptidase":        ["Peptidase_M14", "Propep_M14"],
    # --- referencia ---
    "REF_proteassoma":             ["Proteasome", "Proteasome_A_N"],
    "REF_ribossomo":               ["Ribosomal_L2", "Ribosomal_S3_C",
                                    "Ribosomal_L22", "Ribosomal_S7"],
}

resumo = []
for nome_fam, doms in FAMILIAS.items():
    genes = sorted(pfam.loc[pfam.pfam_id.isin(doms), "gene_id"].unique())
    genes = [g for g in genes if g in tpm.index]
    # os dominios Hemocyanin_* marcam a SUPERFAMILIA, que inclui as
    # fenoloxidases de artropode (Burmester 2002). PPO nao e reserva.
    if nome_fam == "A9_hexamerinas_reserva":
        genes = [g for g in genes if "PPO" not in g.upper()
                 and "phenoloxidase" not in nomes.get(g, "").lower()]
    if nome_fam == "A12_fenoloxidase_Cu":
        extra = [g for g in tpm.index if "PPO" in g.upper()]
        genes = sorted(set(genes) | set(extra))
    if not genes:
        print(f"[AVISO] {nome_fam}: nenhum gene para {doms}")
        continue
    sub = pd.DataFrame({
        "TPM_corpo_gorduroso": tpm.loc[genes, CG],
        "TPM_mediana_intestino": tpm.loc[genes, INT].median(axis=1),
        "TPM_min_intestino": tpm.loc[genes, INT].min(axis=1),
        "TPM_max_intestino": tpm.loc[genes, INT].max(axis=1),
        "posto_no_corpo_gorduroso": posto[genes],
        "pct_do_transcriptoma": tpm.loc[genes, CG] / TOTAL * 100,
        "descricao_ncbi": [nomes.get(g, "") for g in genes],
        "dominios": [",".join(sorted(pfam.loc[pfam.gene_id == g, "pfam_id"]
                                     .unique())) for g in genes],
    }).sort_values("TPM_corpo_gorduroso", ascending=False)
    sub["razao_vs_mediana_intestino"] = (
        sub.TPM_corpo_gorduroso / (sub.TPM_mediana_intestino + 1))
    sub.to_csv(os.path.join(FAMOUT, f"{nome_fam}.csv"), index_label="gene_id")

    soma = sub.TPM_corpo_gorduroso.sum()
    soma_int = tpm.loc[genes, INT].sum(axis=0)
    resumo.append({
        "familia": nome_fam, "dominios": ";".join(doms),
        "n_genes": len(genes),
        "n_genes_TPM_maior_1": int((sub.TPM_corpo_gorduroso > 1).sum()),
        "TPM_somado_corpo_gorduroso": soma,
        "pct_transcriptoma_corpo_gorduroso": soma / TOTAL * 100,
        "pct_transcriptoma_mediana_intestino": soma_int.median() / 1e6 * 100,
        "razao_familia": (soma / 1e6) / (soma_int.median() / 1e6 + 1e-9),
        "gene_mais_alto": sub.index[0],
        "TPM_do_mais_alto": sub.TPM_corpo_gorduroso.iloc[0],
    })

res = pd.DataFrame(resumo).sort_values(
    "pct_transcriptoma_corpo_gorduroso", ascending=False)
res.to_csv(os.path.join(OUT, "A9_A15_resumo_familias.csv"), index=False)

pd.set_option("display.width", 260); pd.set_option("display.max_colwidth", 42)
print("== fracao do transcriptoma do corpo gorduroso por familia ==")
print(res[["familia", "n_genes", "n_genes_TPM_maior_1",
           "pct_transcriptoma_corpo_gorduroso",
           "pct_transcriptoma_mediana_intestino", "razao_familia"]]
      .round(3).to_string(index=False))
print(f"\n{len(res)} familias escritas em {FAMOUT}")
