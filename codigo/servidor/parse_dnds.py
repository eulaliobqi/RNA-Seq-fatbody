# -*- coding: utf-8 -*-
"""Le a saida do yn00 e monta a tabela de dN/dS, marcando o que nao se pode usar.

Criterio declarado: um par so entra na interpretacao se dS < 1. Acima disso as
substituicoes sinonimas estao saturadas -- varias ja aconteceram no mesmo sitio
-- e o estimador devolve dS enorme com erro padrao da mesma ordem ou maior
(aqui, dS ~ 4,2 com e.p. ~ 7,2), o que torna omega = dN/dS um numero sem
significado. Esses pares sao reportados, mas marcados, nunca interpretados.
"""
import re, io, sys, os

SAI = sys.argv[1] if len(sys.argv) > 1 else "yn00_saida.txt"
NOMES = [l.strip() for l in io.open("reserva_canonica.txt") if l.strip()]

linhas = []
dentro = False
for ln in io.open(SAI, encoding="utf-8", errors="replace"):
    if "(B) Yang & Nielsen" in ln: dentro = True; continue
    if not dentro: continue
    m = re.match(r"\s*(\d+)\s+(\d+)\s+([\d.]+)\s+([\d.]+)\s+([\d.-]+)\s+"
                 r"([\d.]+)\s+([\d.-]+)\s+([\d.-]+)\s*\+-\s*([\d.-]+)\s+"
                 r"([\d.-]+)\s*\+-\s*([\d.-]+)", ln)
    if not m: continue
    i, j = int(m.group(1)) - 1, int(m.group(2)) - 1
    linhas.append({"gene_a": NOMES[i], "gene_b": NOMES[j],
                   "dN": float(m.group(8)), "dN_ep": float(m.group(9)),
                   "dS": float(m.group(10)), "dS_ep": float(m.group(11)),
                   "omega": float(m.group(7)), "t": float(m.group(5))})

import pandas as pd
t = pd.DataFrame(linhas)
t["dS_saturado"] = (t.dS >= 1.0) | (t.dS_ep >= t.dS)
t = t.sort_values(["dS_saturado", "omega"])

io.open("H01_dnds_pares.csv", "w", newline="").write(t.to_csv(index=False))
us = t[~t.dS_saturado]
print(f"{len(t)} pares; {len(us)} com dS < 1 e erro padrao menor que a estimativa\n")
print("== pares utilizaveis, por omega crescente ==")
print(us[["gene_a","gene_b","dN","dS","omega"]].to_string(index=False,
      float_format=lambda x: f"{x:.4f}"))
print(f"\n  omega mediano entre os utilizaveis: {us.omega.median():.4f}")
print(f"  faixa: {us.omega.min():.4f} a {us.omega.max():.4f}")
print(f"  todos abaixo de 1? {bool((us.omega < 1).all())}")
print(f"\n== descartados por dS saturado: {len(t) - len(us)} pares ==")
print(f"  dS de {t[t.dS_saturado].dS.min():.2f} a {t[t.dS_saturado].dS.max():.2f}; "
      f"erro padrao ate {t[t.dS_saturado].dS_ep.max():.2f}")
import json
json.dump({"n_pares": len(t), "n_utilizaveis": len(us),
           "criterio": "dS < 1 e erro padrao de dS menor que a estimativa",
           "omega_mediano": round(float(us.omega.median()), 4),
           "omega_min": round(float(us.omega.min()), 4),
           "omega_max": round(float(us.omega.max()), 4),
           "todos_abaixo_de_1": bool((us.omega < 1).all()),
           "metodo": "Yang & Nielsen (2000), yn00 do PAML"},
          io.open("H02_resumo.json", "w"), indent=1)
