# -*- coding: utf-8 -*-
"""
32 - Seleciona as proteinas para predicao de estrutura e monta o FASTA.

Criterio de selecao, declarado:
  (a) as tres proteinas de reserva que o artigo discute como resultado novo;
  (b) os quatro inibidores de protease mais abundantes do orgao.
O alvo de maior interesse e gene-LOC142980378: e o transcrito de inibidor
mais abundante da biblioteca (posicao 130) e NAO TEM ANOTACAO. Se a estrutura
o identificar, e resultado novo; se nao, fica registrado como nao identificado.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os, io, json, urllib.request, time
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EST  = os.path.join(BASE, "estrutura"); os.makedirs(EST, exist_ok=True)

ALVOS = {
 # proteinas de reserva (sequencias ja estao no FASTA da filogenia)
 "gene-LOC142979297": "proteina de reserva, posicao 1 da biblioteca",
 "gene-LOC142979310": "AJHSP1 - atribuida a hexamerina ligante de riboflavina pela filogenia",
 "gene-LOC142979612": "sem nome - atribuida a arilforina por composicao e filogenia",
 # inibidores de protease
 "gene-LOC142980378": "inibidor mais abundante do orgao (pos. 130) - SEM ANOTACAO",
 "gene-LOC142982924": "tipo inibidor C de triptase de sanguessuga",
 "gene-LOC142972827": "proteina inibidora de metaloproteinase induzivel",
 "gene-LOC142979903": "tipo antiquimotripsina-1 (serpina)",
}

# --- o que ja temos: proteinas de reserva, do FASTA da filogenia ----------
seqs, nome, buf = {}, None, []
def guarda():
    if nome: seqs[nome] = "".join(buf)
for ln in io.open(os.path.join(BASE, "filogenia", "hexamerinas.faa"), encoding="utf-8"):
    if ln.startswith(">"):
        guarda(); nome = ln[1:].strip(); buf = []
    else: buf.append(ln.strip())
guarda()
ja = {}
for h, s in seqs.items():
    p = h.split("|")
    if len(p) > 1 and p[1] in ALVOS: ja[p[1]] = s
print(f"proteinas de reserva ja disponiveis: {len(ja)}")

# --- as demais: buscar no NCBI pelo mapa gene -> proteina ----------------
mapa = json.load(io.open(os.path.join(BASE, "dados", "mapa_gene_proteina.json"),
                         encoding="utf-8"))
falta = [g for g in ALVOS if g not in ja]
print(f"a buscar no NCBI: {len(falta)}")
EFETCH = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
          "?db=protein&id={}&rettype=fasta&retmode=text")
for g in falta:
    acc = mapa.get(g) or mapa.get(g.replace("gene-", ""))
    if isinstance(acc, list): acc = acc[0]
    if isinstance(acc, dict): acc = acc.get("protein") or acc.get("protein_id")
    if not acc:
        print(f"  {g}: sem acesso de proteina no mapa"); continue
    try:
        req = urllib.request.Request(EFETCH.format(acc),
                                     headers={"User-Agent": "python-urllib/seq-fetch"})
        txt = urllib.request.urlopen(req, timeout=40).read().decode()
        s = "".join(l.strip() for l in txt.split("\n")[1:] if l and not l.startswith(">"))
        if s: ja[g] = s; print(f"  {g}: {acc}, {len(s)} aa")
        time.sleep(0.4)
    except Exception as e:
        print(f"  {g}: falhou ({e})")

# --- escreve o FASTA ------------------------------------------------------
with io.open(os.path.join(EST, "alvos.faa"), "w", encoding="utf-8") as f:
    for g, d in ALVOS.items():
        if g in ja: f.write(f">{g} {d}\n{ja[g]}\n")
tab = pd.DataFrame([{"gene": g, "descricao": ALVOS[g], "n_aa": len(ja[g])}
                    for g in ALVOS if g in ja])
tab.to_csv(os.path.join(EST, "alvos.csv"), index=False, encoding="utf-8")
print(f"\n{len(tab)} de {len(ALVOS)} alvos prontos")
print(tab.to_string(index=False))
print(f"-> {EST}/alvos.faa")
