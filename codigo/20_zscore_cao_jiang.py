#!/usr/bin/env python
"""
20 - Genes correlacionados com a biblioteca, criterio de Cao & Jiang (2017).

Cao X & Jiang H (2017) BMC Genomics 18:796, DOI 10.1186/s12864-017-4147-y,
construiram um atlas de 67 bibliotecas de M. sexta em que 52 NAO TINHAM
REPLICA. No lugar de expressao diferencial usaram:

   z = (x - mu) / s   sobre os valores de expressao do gene em TODAS as
                      bibliotecas
   "genes correlacionados com aquela biblioteca" = z > 1,5 E expressao > 1

Este script aplica o mesmo criterio a ID-18, dando um segundo criterio
PUBLICADO e independente, ao lado do criterio do projeto (TPM > 5; log2 >= 2;
acima de todas as 12 do intestino). Onde os dois concordam, a atribuicao nao
depende do limiar escolhido.

Saida: resultados/A25_zscore_cao_jiang.csv
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os
import numpy as np, pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DADOS, OUT = os.path.join(BASE, "dados"), os.path.join(BASE, "resultados")
tpm = pd.read_csv(os.path.join(OUT, "tpm_todas_bibliotecas.csv"), index_col=0)
CG, MG = "ID-18", [c for c in tpm.columns if c != "ID-18"]

nomes = {}
d = pd.read_csv(os.path.join(DADOS, "gene_names_ncbi.csv"))
nomes = dict(zip(d["gene_id"], d["descricao_ncbi"].astype("object").fillna("")))
for g in tpm.index:
    if not nomes.get(g) and not g.startswith("gene-LOC"):
        nomes[g] = g.replace("gene-", "")

# z-score por gene, sobre as 13 bibliotecas
mu = tpm.mean(axis=1)
sd = tpm.std(axis=1, ddof=1)
z = (tpm[CG] - mu) / sd.replace(0, np.nan)

corr = (z > 1.5) & (tpm[CG] > 1)
print(f"Criterio de Cao & Jiang (z > 1,5 e TPM > 1):")
print(f"  genes correlacionados com ID-18: {corr.sum()}")
print(f"  somam {tpm.loc[corr, CG].sum():.0f} TPM "
      f"= {100*tpm.loc[corr, CG].sum()/1e6:.2f}% do transcriptoma")

# criterio do projeto
proj = (tpm[CG] > 5) & (np.log2((tpm[CG] + 1) / (tpm[MG].mean(axis=1) + 1)) >= 2) \
       & (tpm[CG] > tpm[MG].max(axis=1))
print(f"\nCriterio do projeto (TPM>5; log2>=2; acima das 12):")
print(f"  genes: {proj.sum()}")
print(f"  somam {tpm.loc[proj, CG].sum():.0f} TPM "
      f"= {100*tpm.loc[proj, CG].sum()/1e6:.2f}%")

ambos = corr & proj
print(f"\nCONCORDANCIA entre os dois criterios: {ambos.sum()} genes")
print(f"  somam {tpm.loc[ambos, CG].sum():.0f} TPM "
      f"= {100*tpm.loc[ambos, CG].sum()/1e6:.2f}% do transcriptoma")
print(f"  {100*ambos.sum()/proj.sum():.1f}% dos genes do criterio do projeto "
      f"tambem passam no de Cao & Jiang")
print(f"  {100*ambos.sum()/corr.sum():.1f}% dos de Cao & Jiang "
      f"tambem passam no do projeto")

res = pd.DataFrame({
    "nome_refseq": [nomes.get(g, "") for g in tpm.index],
    "TPM_corpo_gorduroso": tpm[CG].round(2),
    "TPM_medio_intestino": tpm[MG].mean(axis=1).round(2),
    "TPM_max_intestino": tpm[MG].max(axis=1).round(2),
    "z_score": z.round(3),
    "correlacionado_CaoJiang": corr,
    "criterio_do_projeto": proj,
    "ambos": ambos,
})
res.sort_values("TPM_corpo_gorduroso", ascending=False).to_csv(
    os.path.join(OUT, "A25_zscore_cao_jiang.csv"))

# quanto das familias centrais passa nos dois
print("\n== famílias centrais sob os dois critérios ==")
pfam = pd.read_csv(os.path.join(DADOS, "gene_to_pfam.csv"))
cg_, cd_ = pfam.columns[0], pfam.columns[-1]
por_dom = pfam.groupby(cd_)[cg_].apply(lambda s: sorted(set(s))).to_dict()
sup = pd.read_csv(os.path.join(OUT, "A9_superfamilia_hemocianina.csv"))
FAM = {
  "hexamerinas (reserva)": list(sup[sup.classe.str.startswith("hexamerina")].gene_id),
  "proteína cuticular (Chitin_bind_4)": por_dom.get("Chitin_bind_4", []),
  "serino-protease CLIP": por_dom.get("CLIP", []),
  "serpinas": sorted(set(por_dom.get("Serpin", [])) | set(por_dom.get("PF00079", []))),
  "TIL / antitripsina-like": sorted(set(por_dom.get("TIL", [])) | set(por_dom.get("PF01826", []))),
}
for rot, genes in FAM.items():
    g = [x for x in genes if x in tpm.index]
    if not g: continue
    n_c = int(corr.reindex(g).fillna(False).sum())
    n_p = int(proj.reindex(g).fillna(False).sum())
    n_a = int(ambos.reindex(g).fillna(False).sum())
    print(f"  {rot:38s} n={len(g):3d}  CaoJiang={n_c:3d}  projeto={n_p:3d}  ambos={n_a:3d}")
