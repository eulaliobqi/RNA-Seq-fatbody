#!/usr/bin/env python
"""
13 - Quanto da biblioteca pode ser epiderme? Um limite por regra de tres.

Okamoto S, Futahashi R, Kojima T, Mita K & Fujiwara H (2008), BMC Genomics
9:396, DOI 10.1186/1471-2164-9-396, mediram a composicao de ESTs da epiderme
de Bombyx mori: de 6.653 sequencias uteis de epiderme EM MUDA (epM), "48% das
sequencias expressas vieram de 92 genes de proteina cuticular". Na epiderme de
larva EM ALIMENTACAO (epV3, 5o instar dia 3), praticamente so proteinas RR-1
sao expressas - ou seja, a fracao de proteina cuticular e bem menor.

Se a nossa biblioteca contem epiderme carregada junto na disseccao, e se a
epiderme de A. gemmatalis se parece com a de B. mori nesse aspecto, entao:

    fracao de epiderme na biblioteca  ~=  (% de PC na biblioteca) / (% de PC na epiderme)

Isso da um limite de ordem de grandeza, nao uma medida. As premissas estao
listadas na saida e precisam ir para o texto junto com o numero.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, "resultados")
comp = pd.read_csv(os.path.join(OUT, "A6_A8_composicao_da_amostra.csv"))
pc = comp[comp.componente.str.contains("cuticular")].iloc[0]
pc_cg, pc_int = pc.pct_corpo_gorduroso, pc.pct_mediana_intestino

print("=" * 70)
print("Limite superior da fracao de epiderme na biblioteca ID-18")
print("=" * 70)
print(f"\nproteina cuticular no corpo gorduroso : {pc_cg:.2f}% do TPM")
print(f"proteina cuticular no intestino medio : {pc_int:.2f}% (mediana) "
      f"- a linha de base de um tecido sem epiderme")
liq = pc_cg - pc_int
print(f"excesso atribuivel a epiderme         : {liq:.2f} pontos percentuais")

CENARIOS = [
    ("epiderme em muda (epM, Okamoto 2008)", 48.0,
     "48% dos ESTs sao proteina cuticular"),
    ("epiderme em alimentacao, cenario medio", 20.0,
     "premissa nossa: so RR-1 expresso, fracao bem menor que em muda"),
    ("epiderme em alimentacao, cenario baixo", 10.0,
     "premissa nossa, limite inferior plausivel"),
]
print("\n-- fracao de epiderme implicada, por cenario --")
linhas = []
for nome, pc_epi, nota in CENARIOS:
    f = liq / pc_epi * 100
    print(f"  {nome:42s} PC na epiderme = {pc_epi:4.1f}%  ->  "
          f"{f:5.1f}% da biblioteca")
    print(f"      ({nota})")
    linhas.append({"cenario": nome, "pct_PC_na_epiderme": pc_epi,
                   "pct_epiderme_na_biblioteca": f, "nota": nota})
pd.DataFrame(linhas).to_csv(
    os.path.join(OUT, "A6b_limite_fracao_epiderme.csv"), index=False)

print("\n-- conferencia pelo outro lado: musculo --")
mu = comp[comp.componente.str.contains("musculo")].iloc[0]
print(f"  musculo no corpo gorduroso: {mu.pct_corpo_gorduroso:.2f}%, "
      f"no intestino {mu.pct_mediana_intestino:.2f}% "
      f"(o intestino tem musculatura visceral)")
print(f"  excesso atribuivel a parede corporal: "
      f"{mu.pct_corpo_gorduroso - mu.pct_mediana_intestino:.2f} pontos")

print("\n-- PREMISSAS, que precisam ir para o texto --")
for i, p in enumerate([
    "a epiderme de A. gemmatalis tem composicao semelhante a de B. mori",
    "o intestino medio serve de linha de base para proteina cuticular",
    "todo o excesso de proteina cuticular vem de epiderme carregada junto,",
    "   e nenhum dele e expressao propria do corpo gorduroso - o que e FALSO",
    "   em algum grau: em B. mori, corpus allatum e glandula protoracica",
    "   expressam MAIS genes de proteina cuticular que a epiderme larval",
    "   (Fu et al. 2023). O numero e portanto um LIMITE SUPERIOR.",
], 1):
    print(f"  {p}" if p.startswith("   ") else f"  {i}. {p}")
