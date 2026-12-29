#!/usr/bin/env python
"""
Perfil do transcriptoma do corpo gorduroso de larva de Anticarsia gemmatalis
(biblioteca ID-18), comparado de forma descritiva com as 12 bibliotecas de
intestino medio do mesmo experimento.

Sem replica do corpo gorduroso: tudo aqui e descritivo. Nao ha teste de
hipotese, nao ha p-valor, nao ha gene "diferencialmente expresso".
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os
import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DADOS = os.path.join(BASE, "dados")
OUT = os.path.join(BASE, "resultados")
os.makedirs(OUT, exist_ok=True)

# ---- contagens do featureCounts --------------------------------------------
fc = pd.read_csv(os.path.join(DADOS, "gene_counts.txt"), sep="\t", comment="#")
fc.columns = [c.replace(".bam", "") for c in fc.columns]
comp = fc.set_index("Geneid")["Length"]
cnt = fc.set_index("Geneid")[[c for c in fc.columns if c.startswith("ID-")]]
ordem = ["ID-1", "ID-2", "ID-3", "ID-5", "ID-7", "ID-8",
         "ID-9", "ID-10", "ID-12", "ID-14", "ID-15", "ID-16", "ID-18"]
cnt = cnt[ordem]
INT = ordem[:-1]          # intestino medio
CG = "ID-18"              # corpo gorduroso

print(f"genes anotados: {len(cnt)}")
print(f"bibliotecas: {len(ordem)} ({len(INT)} intestino medio + 1 corpo gorduroso)")
print("\n== leituras atribuidas por biblioteca (milhoes) ==")
print((cnt.sum(axis=0) / 1e6).round(2).to_string())

# ---- TPM (corrige comprimento; comparavel entre tecidos) -------------------
rpk = cnt.div(comp / 1000, axis=0)
tpm = rpk / rpk.sum(axis=0) * 1e6
tpm.to_csv(os.path.join(OUT, "tpm_todas_bibliotecas.csv"))

detect = (tpm > 1).sum(axis=0)
print("\n== genes com TPM > 1 por biblioteca ==")
print(detect.to_string())

# ---- perfil do corpo gorduroso ---------------------------------------------
cg = tpm[CG].sort_values(ascending=False)
top = cg.head(50).to_frame("TPM_corpo_gorduroso")
top["TPM_mediana_intestino"] = tpm.loc[top.index, INT].median(axis=1)
top["razao"] = top["TPM_corpo_gorduroso"] / (top["TPM_mediana_intestino"] + 1)
top.to_csv(os.path.join(OUT, "top50_expressos_corpo_gorduroso.csv"))
print("\n== 25 genes mais expressos no corpo gorduroso ==")
print(top.head(25).round(1).to_string())

print(f"\nos 50 genes mais expressos somam "
      f"{cg.head(50).sum() / 1e6 * 100:.1f}% do transcriptoma do corpo gorduroso")
print(f"os 10 mais expressos somam {cg.head(10).sum() / 1e6 * 100:.1f}%")

# ---- enriquecimento descritivo: corpo gorduroso vs mediana do intestino ----
med = tpm[INT].median(axis=1)
expressos = tpm.index[(tpm[CG] > 5) | (med > 5)]
tab = pd.DataFrame({
    "TPM_corpo_gorduroso": tpm.loc[expressos, CG],
    "TPM_mediana_intestino": med[expressos],
    "TPM_min_intestino": tpm.loc[expressos, INT].min(axis=1),
    "TPM_max_intestino": tpm.loc[expressos, INT].max(axis=1)})
tab["log2_razao"] = np.log2((tab["TPM_corpo_gorduroso"] + 1) /
                            (tab["TPM_mediana_intestino"] + 1))
# so conta como "exclusivo do corpo gorduroso" quando supera ate o maior
# valor do intestino, o que protege contra a falta de replica
tab["acima_de_todo_o_intestino"] = tab["TPM_corpo_gorduroso"] > tab["TPM_max_intestino"]
tab["abaixo_de_todo_o_intestino"] = tab["TPM_corpo_gorduroso"] < tab["TPM_min_intestino"]
tab = tab.sort_values("log2_razao", ascending=False)
tab.to_csv(os.path.join(OUT, "corpo_gorduroso_vs_intestino.csv"))

alto = tab[(tab["log2_razao"] >= 2) & tab["acima_de_todo_o_intestino"]]
baixo = tab[(tab["log2_razao"] <= -2) & tab["abaixo_de_todo_o_intestino"]]
print(f"\n== genes testaveis (TPM>5 em algum lado): {len(tab)} ==")
print(f"  mais altos no corpo gorduroso (log2 >= 2 e acima de todas as 12 "
      f"bibliotecas de intestino): {len(alto)}")
print(f"  mais baixos (log2 <= -2 e abaixo de todas as 12): {len(baixo)}")
print("\n-- 20 genes com maior razao a favor do corpo gorduroso --")
print(alto.head(20).round(1).to_string())
alto.to_csv(os.path.join(OUT, "genes_altos_corpo_gorduroso.csv"))
baixo.to_csv(os.path.join(OUT, "genes_baixos_corpo_gorduroso.csv"))

with open(os.path.join(OUT, "resumo_numerico.md"), "w", encoding="utf-8") as fh:
    fh.write("# Corpo gorduroso ID-18 — números\n\n")
    fh.write(f"- Genes anotados no genoma: {len(cnt)}\n")
    fh.write(f"- Leituras atribuídas a ID-18: {cnt[CG].sum() / 1e6:.2f} M\n")
    fh.write(f"- Genes com TPM > 1 em ID-18: {int(detect[CG])} "
             f"(intestino médio: {int(detect[INT].min())}–{int(detect[INT].max())})\n")
    fh.write(f"- Os 10 genes mais expressos somam "
             f"{cg.head(10).sum() / 1e6 * 100:.1f}% do transcriptoma\n")
    fh.write(f"- Os 50 mais expressos somam {cg.head(50).sum() / 1e6 * 100:.1f}%\n")
    fh.write(f"- Genes testáveis (TPM > 5 em algum tecido): {len(tab)}\n")
    fh.write(f"- Mais altos no corpo gorduroso (log2 ≥ 2 e acima das 12 "
             f"bibliotecas de intestino): {len(alto)}\n")
    fh.write(f"- Mais baixos (log2 ≤ −2 e abaixo das 12): {len(baixo)}\n")
print(f"\nescrito em {OUT}")
