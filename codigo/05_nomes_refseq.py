#!/usr/bin/env python
"""
05 - Resolve os identificadores gene-LOCxxxxxxxxx para o nome oficial do produto
RefSeq, consultando o NCBI Gene (E-utilities esummary).

Motivo: na anotacao GCF_050436995.1 dois tercos dos genes so tem rotulo LOC.
Sem isso, todo o artigo fala de "gene-LOC142979297" e a identificacao de
familia depende so de dominio Pfam. O nome oficial e uma informacao
independente, obtida da fonte primaria, e serve de conferencia cruzada da
atribuicao por dominio.

Saida: dados/gene_names_ncbi.csv  (gene_id, entrez_id, descricao, cromossomo)
Rodar uma vez; o arquivo e cacheado e nao precisa ser refeito.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os, sys, time, json, urllib.request, urllib.parse

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DADOS = os.path.join(BASE, "dados")
SAIDA = os.path.join(DADOS, "gene_names_ncbi.csv")

import pandas as pd

fc = pd.read_csv(os.path.join(DADOS, "gene_counts.txt"), sep="\t", comment="#")
genes = fc["Geneid"].tolist()
locs = {g: g.replace("gene-LOC", "") for g in genes if g.startswith("gene-LOC")}
print(f"{len(genes)} genes no total; {len(locs)} com rotulo LOC a resolver")

URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
LOTE = 400
reg = {}
ids = list(locs.values())
chaves = list(locs.keys())

for i in range(0, len(ids), LOTE):
    bloco_id = ids[i:i + LOTE]
    dados = urllib.parse.urlencode({
        "db": "gene", "id": ",".join(bloco_id), "retmode": "json"}).encode()
    for tentativa in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(URL, data=dados),
                                        timeout=120) as r:
                res = json.loads(r.read().decode())["result"]
            break
        except Exception as e:
            print(f"  tentativa {tentativa+1} falhou: {e}", file=sys.stderr)
            time.sleep(5 * (tentativa + 1))
    else:
        print(f"  BLOCO {i} PERDIDO", file=sys.stderr)
        continue
    for uid in res.get("uids", []):
        g = res[uid]
        reg[uid] = (g.get("description", ""), str(g.get("chromosome", "")))
    print(f"  {min(i+LOTE, len(ids))}/{len(ids)} resolvidos", flush=True)
    time.sleep(0.4)          # limite de 3 req/s sem chave de API

linhas = []
for gid, uid in locs.items():
    desc, cromo = reg.get(uid, ("", ""))
    linhas.append({"gene_id": gid, "entrez_id": uid,
                   "descricao_ncbi": desc, "cromossomo": cromo})
# genes que ja tem nome curado entram com o proprio rotulo
for g in genes:
    if not g.startswith("gene-LOC"):
        linhas.append({"gene_id": g, "entrez_id": "",
                       "descricao_ncbi": "", "cromossomo": ""})

df = pd.DataFrame(linhas).set_index("gene_id").loc[genes].reset_index()
df.to_csv(SAIDA, index=False)
n_ok = (df.descricao_ncbi.fillna("") != "").sum()
n_unc = df.descricao_ncbi.fillna("").str.startswith("uncharacterized").sum()
print(f"\nescrito {SAIDA}")
print(f"  descricoes obtidas: {n_ok}")
print(f"  das quais 'uncharacterized': {n_unc}")
print(f"  informativas: {n_ok - n_unc}")
