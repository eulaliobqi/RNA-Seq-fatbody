#!/usr/bin/env python
"""Da nome aos termos GO e monta as tabelas finais do artigo exploratorio."""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DADOS = os.path.join(BASE, "dados")
OUT = os.path.join(BASE, "resultados")

# ---- nomes e namespaces do GO ----------------------------------------------
nome, ns = {}, {}
with open(os.path.join(DADOS, "go-basic.obo"), encoding="utf-8") as fh:
    cur = {}
    for linha in fh:
        linha = linha.rstrip("\n")
        if linha == "[Term]":
            cur = {}
        elif linha.startswith("id: GO:"):
            cur["id"] = linha[4:]
        elif linha.startswith("name: ") and "id" in cur:
            nome[cur["id"]] = linha[6:]
        elif linha.startswith("namespace: ") and "id" in cur:
            ns[cur["id"]] = {"biological_process": "PB", "molecular_function": "FM",
                             "cellular_component": "CC"}.get(linha[11:], linha[11:])
print(f"{len(nome)} termos GO lidos")

for lado in ("alto_no_corpo_gorduroso", "baixo_no_corpo_gorduroso"):
    f = os.path.join(OUT, f"enriquecimento_go_{lado}.csv")
    df = pd.read_csv(f)
    df.insert(1, "nome", df["termo"].map(nome))
    df.insert(2, "dominio", df["termo"].map(ns))
    df.to_csv(f, index=False)
    sob = df[(df["padj"] < 0.05) & (df["razao"] > 1)].sort_values("padj")
    sob.to_csv(os.path.join(OUT, f"enriquecimento_go_{lado}_sobre.csv"), index=False)
    print(f"\n== GO super-representados entre os genes {lado.replace('_', ' ')} "
          f"({len(sob)} termos, padj<0,05 e razao>1) ==")
    print(sob.head(20)[["termo", "nome", "dominio", "n_no_termo", "n_no_conjunto",
                        "esperado", "razao", "padj"]].to_string(index=False, max_colwidth=46))

for lado in ("alto_no_corpo_gorduroso", "baixo_no_corpo_gorduroso"):
    df = pd.read_csv(os.path.join(OUT, f"enriquecimento_pfam_{lado}.csv"))
    sob = df[(df["padj"] < 0.05) & (df["razao"] > 1)].sort_values("padj")
    sob.to_csv(os.path.join(OUT, f"enriquecimento_pfam_{lado}_sobre.csv"), index=False)
    print(f"\n== Pfam super-representados entre os genes {lado.replace('_', ' ')} "
          f"({len(sob)}) ==")
    print(sob.head(20)[["termo", "n_no_termo", "n_no_conjunto", "esperado",
                        "razao", "padj"]].round(3).to_string(index=False))
print(f"\nescrito em {OUT}")
