#!/usr/bin/env python
"""
11 - Organizacao genomica das hexamerinas e separacao das fenoloxidases.

Duas coisas que o filtro por dominio sozinho nao resolve:

1. Os dominios Hemocyanin_N/M/C definem a SUPERFAMILIA da hemocianina, que
   inclui as fenoloxidases de artropode alem das hexamerinas (Burmester 2002,
   DOI 10.1007/s00360-001-0247-7). Os genes PPO1 e PPO2 desta anotacao caem
   no filtro por dominio e NAO sao proteinas de reserva. Precisam sair da
   contagem de hexamerina e entrar na de imunidade.

2. Burmester (2015), DOI 10.1016/j.ibmb.2014.11.009, mostra que cinco dos seis
   genes de hexamerina de Manduca sexta estao agrupados em ~45 kb, com sintenia
   conservada em varios genomas de lepidoptero. Da para testar isso aqui com as
   coordenadas da propria anotacao.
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
fc = pd.read_csv(os.path.join(DADOS, "gene_counts.txt"), sep="\t", comment="#")
CG, INT = "ID-18", [c for c in tpm.columns if c != "ID-18"]

dom = sorted(pfam.loc[pfam.pfam_id.isin(
    ["Hemocyanin_N", "Hemocyanin_M", "Hemocyanin_C"]), "gene_id"].unique())
print(f"genes com dominio da superfamilia da hemocianina: {len(dom)}")

# coordenadas: featureCounts concatena os exons com ';'
def lim(v, f):
    return f(int(x) for x in str(v).split(";"))

co = fc[fc.Geneid.isin(dom)].set_index("Geneid")
reg = pd.DataFrame({
    "cromossomo": [str(co.loc[g, "Chr"]).split(";")[0] for g in dom],
    "inicio": [lim(co.loc[g, "Start"], min) for g in dom],
    "fim": [lim(co.loc[g, "End"], max) for g in dom],
    "TPM_corpo_gorduroso": [tpm.loc[g, CG] for g in dom],
    "TPM_mediana_intestino": [tpm.loc[dom, INT].median(axis=1)[g] for g in dom],
    "nome_refseq": [nomes.get(g, "") for g in dom],
}, index=dom)

# separar fenoloxidase de hexamerina
e_ppo = (reg.index.str.contains("PPO", case=False) |
         reg.nome_refseq.str.contains("phenoloxidase|tyrosinase", case=False))
reg["classe"] = np.where(e_ppo, "fenoloxidase (imunidade)", "hexamerina (reserva)")
reg = reg.sort_values(["classe", "cromossomo", "inicio"])
reg.to_csv(os.path.join(OUT, "A9_superfamilia_hemocianina.csv"),
           index_label="gene_id")

pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 46)
print("\n== reparticao da superfamilia ==")
print(reg[["classe", "cromossomo", "inicio", "fim",
           "TPM_corpo_gorduroso", "nome_refseq"]].round(1).to_string())

for cl, sub in reg.groupby("classe"):
    s = sub.TPM_corpo_gorduroso.sum()
    print(f"\n{cl}: {len(sub)} genes, {s:.1f} TPM = {s/1e4:.3f}% do transcriptoma")

hexa = reg[reg.classe == "hexamerina (reserva)"]
print("\n== agrupamento genomico das hexamerinas ==")
for c, sub in hexa.groupby("cromossomo"):
    sub = sub.sort_values("inicio")
    ext = (sub.fim.max() - sub.inicio.min()) / 1000
    print(f"\n  cromossomo {c}: {len(sub)} genes, {sub.TPM_corpo_gorduroso.sum():.0f} TPM")
    # agrupar vizinhos a menos de 100 kb
    grp, atual = [], [sub.index[0]]
    for i in range(1, len(sub)):
        if sub.inicio.iloc[i] - sub.fim.iloc[i - 1] < 100_000:
            atual.append(sub.index[i])
        else:
            grp.append(atual); atual = [sub.index[i]]
    grp.append(atual)
    for k, bloco in enumerate(grp, 1):
        b = sub.loc[bloco]
        e = (b.fim.max() - b.inicio.min()) / 1000
        print(f"    bloco {k}: {len(bloco)} genes em {e:.1f} kb, "
              f"{b.TPM_corpo_gorduroso.sum():.0f} TPM "
              f"({b.TPM_corpo_gorduroso.sum()/1e4:.2f}% do transcriptoma)")
        for g in bloco:
            print(f"       {g:22s} {b.loc[g,'inicio']:>10,}  "
                  f"{b.loc[g,'TPM_corpo_gorduroso']:9.1f} TPM  {b.loc[g,'nome_refseq']}")
