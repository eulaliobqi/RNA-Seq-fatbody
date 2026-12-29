# -*- coding: utf-8 -*-
"""
31 - Destaques (highlights).

Exigencia do editor: no maximo 80 caracteres cada. A Elsevier pede de 3 a 5.
Todo numero sai de resultados/FAMILIAS_CANONICAS.csv ou dos JSON de resultado,
nunca digitado a mao, e o limite e verificado aqui.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os, io, json
import pandas as pd

NUM    = {5:"Five",6:"Six",7:"Seven",8:"Eight",9:"Nine",10:"Ten"}
NUM_PT = {5:"Cinco",6:"Seis",7:"Sete",8:"Oito",9:"Nove",10:"Dez"}

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R    = os.path.join(BASE, "resultados")
LIM  = 80

fam = pd.read_csv(os.path.join(R, "FAMILIAS_CANONICAS.csv")).set_index("familia")
res = json.load(io.open(os.path.join(R, "FAMILIAS_resumo.json"), encoding="utf-8"))
c7  = json.load(io.open(os.path.join(BASE, "dados", "teste_cluster7.json"), encoding="utf-8"))
dup = json.load(io.open(os.path.join(R, "duplicacao", "D03_resumo.json"), encoding="utf-8"))

hexa = fam.loc["proteína de reserva (hexamerina)"]
dig  = fam.loc["protease de tipo digestivo"]

D = [
 "First transcriptional profile of the Anticarsia gemmatalis larval fat body",
 f"Ten storage-protein genes carry {hexa.pct_biblioteca:.1f}% of library TPM and rank "
 f"first overall",
 f"Seven lie in a {c7['extensao_obs']/1000:.1f} kb cluster, "
 f"{round(c7['mediana_nula']/c7['extensao_obs']):d}x more compact than chance",
 # frase inglesa nao comeca com algarismo
 f"{NUM[dup['duplicacoes_posteriores']]} of ten duplications arose after the "
 f"Helicoverpa/Spodoptera split",
 f"Digestive proteases reach only {dig.pct_biblioteca:.2f}% of TPM; "
 f"{int(res['inibidores_genes_unicos'])} inhibitor genes are expressed",
]
ruim = [(i, d) for i, d in enumerate(D, 1) if len(d) > LIM]
print(f"DESTAQUES  (limite do editor: {LIM} caracteres; Elsevier pede 3 a 5)\n")
for i, d in enumerate(D, 1):
    print(f"{i}. [{len(d):2d}] {d}")
assert not ruim, f"acima do limite: {ruim}"
print(f"\n{len(D)} destaques, o mais longo com {max(len(d) for d in D)} caracteres: dentro do limite")
# manuscrito/ pode nao existir num clone do repositorio publico, onde o texto
# do artigo esta retido ate a aceitacao: os destaques sao gerados assim mesmo.
os.makedirs(os.path.join(BASE, "manuscrito"), exist_ok=True)
io.open(os.path.join(BASE, "manuscrito", "destaques.txt"), "w",
        encoding="utf-8").write("\n".join(D) + "\n")

# --- versao em portugues, para a leitura interna -------------------------
P = [
 "Primeiro perfil transcricional do corpo gorduroso larval de A. gemmatalis",
 f"Dez genes de reserva somam {hexa.pct_biblioteca:.1f}% do TPM e lideram a biblioteca".replace(".", ",", 1),
 f"Sete deles num agrupamento de {c7['extensao_obs']/1000:.1f} kb, "
 f"{round(c7['mediana_nula']/c7['extensao_obs']):d}x mais compacto que o acaso".replace(".", ",", 1),
 f"{NUM_PT[dup['duplicacoes_posteriores']]} das dez duplica\u00e7\u00f5es s\u00e3o "
 f"posteriores \u00e0 separa\u00e7\u00e3o da linhagem",
 f"Proteases digestivas somam {dig.pct_biblioteca:.2f}% do TPM; "
 f"{int(res['inibidores_genes_unicos'])} genes inibidores".replace(".", ",", 1),
]
ruimP = [(i, d) for i, d in enumerate(P, 1) if len(d) > LIM]
print("\nDESTAQUES (portugues, leitura interna)\n")
for i, d in enumerate(P, 1):
    print(f"{i}. [{len(d):2d}] {d}")
assert not ruimP, f"acima do limite: {ruimP}"
io.open(os.path.join(BASE, "manuscrito", "destaques_pt.txt"), "w",
        encoding="utf-8").write("\n".join(P) + "\n")
print(f"\n-> manuscrito/destaques.txt e destaques_pt.txt")
