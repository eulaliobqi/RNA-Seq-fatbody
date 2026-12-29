#!/usr/bin/env python
"""
06 - Estrutura de abundancia do transcriptoma do corpo gorduroso (A1-A4).

Descreve a COMPOSICAO INTERNA da biblioteca: quantos genes ocupam que fracao
do TPM, quao concentrado e o transcriptoma, e de que categorias funcionais
amplas ele e feito. Nada aqui compara grupos - e descricao de uma amostra,
que e o que um desenho sem replica permite afirmar.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os
import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, "resultados")
tpm = pd.read_csv(os.path.join(OUT, "tpm_todas_bibliotecas.csv"), index_col=0)
CG = "ID-18"
INT = [c for c in tpm.columns if c != CG]


def gini(x):
    x = np.sort(np.asarray(x, dtype=float))
    n = len(x)
    if x.sum() == 0:
        return np.nan
    return (2 * np.arange(1, n + 1) - n - 1).dot(x) / (n * x.sum())


def shannon(x):
    p = np.asarray(x, dtype=float)
    p = p[p > 0] / p.sum()
    return -(p * np.log(p)).sum()


def n_para_fracao(x, frac):
    s = np.sort(np.asarray(x, dtype=float))[::-1]
    return int(np.searchsorted(np.cumsum(s) / s.sum(), frac) + 1)


# ---- A2: metricas de concentracao por biblioteca --------------------------
linhas = []
for col in tpm.columns:
    v = tpm[col].values
    s = np.sort(v)[::-1]
    tot = s.sum()
    linhas.append({
        "biblioteca": col,
        "tecido": "corpo gorduroso" if col == CG else "intestino medio",
        "genes_TPM_maior_1": int((v > 1).sum()),
        "pct_top10": 100 * s[:10].sum() / tot,
        "pct_top50": 100 * s[:50].sum() / tot,
        "pct_top100": 100 * s[:100].sum() / tot,
        "pct_top1pct_genes": 100 * s[:len(s) // 100].sum() / tot,
        "n_genes_50pct_TPM": n_para_fracao(v, 0.50),
        "n_genes_90pct_TPM": n_para_fracao(v, 0.90),
        "gini": gini(v),
        "shannon_H": shannon(v),
        "genes_efetivos_expH": np.exp(shannon(v)),
    })
conc = pd.DataFrame(linhas)
conc.to_csv(os.path.join(OUT, "A2_concentracao_por_biblioteca.csv"), index=False)

print("== A2: concentracao do transcriptoma por biblioteca ==")
pd.set_option("display.width", 250)
print(conc.round(1).to_string(index=False))
print("\n-- resumo --")
cgr = conc[conc.biblioteca == CG].iloc[0]
itr = conc[conc.biblioteca != CG]
for k in ["pct_top10", "pct_top50", "n_genes_50pct_TPM", "n_genes_90pct_TPM",
          "gini", "genes_efetivos_expH"]:
    print(f"  {k:22s} CG={cgr[k]:10.1f}   intestino {itr[k].min():.1f}-{itr[k].max():.1f}")

# ---- A1: curva posto-abundancia (dados para a figura) ---------------------
curvas = {}
for col in tpm.columns:
    s = np.sort(tpm[col].values)[::-1]
    curvas[col] = np.cumsum(s) / s.sum() * 100
pd.DataFrame(curvas).iloc[:2000].to_csv(
    os.path.join(OUT, "A1_curva_tpm_acumulado.csv"), index_label="posto")

# ---- A3: classes de abundancia -------------------------------------------
cortes = [-0.001, 0, 1, 10, 100, 1000, np.inf]
rot = ["zero", "0-1", "1-10", "10-100", "100-1000", ">1000"]
cls = []
for col in tpm.columns:
    f = pd.cut(tpm[col], bins=cortes, labels=rot)
    g = tpm[col].groupby(f, observed=False)
    cls.append(pd.DataFrame({
        "biblioteca": col, "classe": rot,
        "n_genes": g.size().reindex(rot).values,
        "pct_do_TPM": (g.sum().reindex(rot).values / tpm[col].sum() * 100),
    }))
classes = pd.concat(cls, ignore_index=True)
classes.to_csv(os.path.join(OUT, "A3_classes_de_abundancia.csv"), index=False)

print("\n== A3: classes de abundancia no corpo gorduroso ==")
print(classes[classes.biblioteca == CG].round(2).to_string(index=False))
print("\n== A3: mesma tabela, mediana das 12 de intestino medio ==")
mi = classes[classes.biblioteca != CG].groupby("classe", observed=False)[
    ["n_genes", "pct_do_TPM"]].median().reindex(rot)
print(mi.round(2).to_string())

print(f"\nescrito em {OUT}: A1_curva_tpm_acumulado.csv, "
      f"A2_concentracao_por_biblioteca.csv, A3_classes_de_abundancia.csv")
