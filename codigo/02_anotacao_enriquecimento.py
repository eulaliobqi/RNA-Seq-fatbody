#!/usr/bin/env python
"""
Anotacao funcional do perfil do corpo gorduroso (ID-18).

Enriquecimento de dominios Pfam e de termos GO entre os genes mais altos no
corpo gorduroso, contra o universo dos genes testaveis. Teste exato de Fisher
bilateral, correcao de Benjamini-Hochberg.

Aviso de metodo: sem replica do corpo gorduroso, a lista de entrada nao vem de
um teste estatistico, e sim de um corte descritivo (razao >= 4x e acima de
todas as 12 bibliotecas de intestino). O enriquecimento diz o que essa lista
tem de comum, nao que haja diferenca significativa entre tecidos.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os
import numpy as np
import pandas as pd
from scipy import stats

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DADOS = os.path.join(BASE, "dados")
OUT = os.path.join(BASE, "resultados")

tab = pd.read_csv(os.path.join(OUT, "corpo_gorduroso_vs_intestino.csv"), index_col=0)
universo = set(tab.index)
alto = set(tab.index[(tab["log2_razao"] >= 2) & tab["acima_de_todo_o_intestino"]])
baixo = set(tab.index[(tab["log2_razao"] <= -2) & tab["abaixo_de_todo_o_intestino"]])
print(f"universo {len(universo)} | altos {len(alto)} | baixos {len(baixo)}")


def enriquece(mapa, conjunto, universo, rotulo, min_n=5):
    uni = mapa[mapa["gene_id"].isin(universo)]
    linhas = []
    for termo, g in uni.groupby(uni.columns[1]):
        genes = set(g["gene_id"])
        if len(genes) < min_n:
            continue
        a = len(genes & conjunto)
        b = len(genes) - a
        c = len(conjunto) - a
        d = len(universo) - len(genes) - c
        if a == 0:
            continue
        odds, p = stats.fisher_exact([[a, b], [c, d]])
        linhas.append(dict(termo=termo, n_no_termo=len(genes), n_no_conjunto=a,
                           esperado=len(genes) * len(conjunto) / len(universo),
                           razao=odds, pvalue=p,
                           genes=";".join(sorted(genes & conjunto)[:15])))
    df = pd.DataFrame(linhas).sort_values("pvalue")
    if len(df):
        m = len(df)
        df["padj"] = np.minimum.accumulate(
            (df["pvalue"].values * m / np.arange(1, m + 1))[::-1])[::-1]
        df["padj"] = df["padj"].clip(upper=1)
    df.to_csv(os.path.join(OUT, f"enriquecimento_{rotulo}.csv"), index=False)
    return df


pfam = pd.read_csv(os.path.join(DADOS, "gene_to_pfam.csv"))
pfam = pfam[~pfam["pfam_id"].str.startswith("PF")]   # usa o nome, nao o acesso
go = pd.read_csv(os.path.join(DADOS, "gene_to_go_curado.csv"))
print("colunas GO:", go.columns.tolist())

for nome, conj in (("alto_no_corpo_gorduroso", alto), ("baixo_no_corpo_gorduroso", baixo)):
    for mapa, rot in ((pfam, "pfam"), (go.iloc[:, :2].rename(
            columns={go.columns[0]: "gene_id"}), "go")):
        df = enriquece(mapa, conj, universo, f"{rot}_{nome}")
        sig = df[df["padj"] < 0.05] if "padj" in df else df.head(0)
        print(f"\n== {rot.upper()} enriquecido entre os genes {nome.replace('_', ' ')} "
              f"== {len(sig)} com padj<0,05 de {len(df)} testados")
        if len(sig):
            print(sig.head(15)[["termo", "n_no_termo", "n_no_conjunto",
                                "esperado", "razao", "padj"]].round(3).to_string(index=False))
print(f"\nescrito em {OUT}")
