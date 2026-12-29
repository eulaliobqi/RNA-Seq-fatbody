#!/usr/bin/env python
"""
10 - Composicao de aminoacidos das proteinas de reserva e dos transcritos
abundantes sem anotacao (A17).

Hexamerinas de lepidoptero se dividem em duas classes pela composicao da
propria proteina: arilforinas, ricas em residuos aromaticos (Phe + Tyr), e
hexamerinas ricas em metionina. A separacao e por composicao, nao por
filogenia, e por isso pode ser feita aqui, a partir das sequencias RefSeq.

Tambem baixa as sequencias dos transcritos abundantes sem dominio Pfam, para
registrar comprimento e composicao - o unico retrato possivel deles hoje.

Saida: dados/proteinas_selecionadas.faa
       dados/mapa_gene_proteina.json
       resultados/A17_composicao_aa.csv
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os, sys, time, json, urllib.request, urllib.parse
import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DADOS, OUT = os.path.join(BASE, "dados"), os.path.join(BASE, "resultados")
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
FAA = os.path.join(DADOS, "proteinas_selecionadas.faa")
MAPA = os.path.join(DADOS, "mapa_gene_proteina.json")

tpm = pd.read_csv(os.path.join(OUT, "tpm_todas_bibliotecas.csv"), index_col=0)
pfam = pd.read_csv(os.path.join(DADOS, "gene_to_pfam.csv"))
CG = "ID-18"

hexa = sorted(pfam.loc[pfam.pfam_id.isin(
    ["Hemocyanin_N", "Hemocyanin_M", "Hemocyanin_C"]), "gene_id"].unique())
orf = pd.read_csv(os.path.join(OUT, "A16_abundantes_sem_anotacao.csv"))
orf = orf.nlargest(12, "TPM_corpo_gorduroso")["gene_id"].tolist()
alvos = [g for g in hexa + orf if g.startswith("gene-LOC")]
grupo = {g: ("hexamerina" if g in hexa else "sem anotacao") for g in alvos}
print(f"{len(alvos)} genes alvo ({len(hexa)} com dominio Hemocyanin, "
      f"{len(orf)} abundantes sem anotacao)")


def eutil(prog, params):
    """Chamada ao E-utilities com nova tentativa; None se falhar de vez."""
    for t in range(4):
        try:
            req = urllib.request.Request(
                EUTILS + prog, data=urllib.parse.urlencode(params).encode())
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.read().decode()
        except Exception as e:
            print(f"  tentativa {t+1}: {e}", file=sys.stderr)
            time.sleep(4 * (t + 1))
    return None


# ---- gene -> proteina: um elink por gene, para nao perder o vinculo -------
# (um unico elink com varios ids devolve os linksets colapsados e o vinculo
#  gene->proteina se perde; por isso o laco gene a gene)
if not os.path.exists(MAPA):
    mapa = {}
    for g in alvos:
        uid = g.replace("gene-LOC", "")
        txt = eutil("elink.fcgi", {"dbfrom": "gene", "db": "protein", "id": uid,
                                   "retmode": "json",
                                   "linkname": "gene_protein_refseq"})
        prots = []
        if txt:
            for ls in json.loads(txt).get("linksets", []):
                for db in ls.get("linksetdbs", []):
                    prots += db.get("links", [])
        if prots:
            mapa[g] = str(sorted(set(prots))[0])   # uma isoforma por gene
        else:
            print(f"  {g}: sem proteina RefSeq ligada")
        time.sleep(0.4)
    json.dump(mapa, open(MAPA, "w"), indent=1)
    print(f"proteinas localizadas para {len(mapa)}/{len(alvos)} genes")
mapa = json.load(open(MAPA))

# ---- baixar cada sequencia, gravando o gene_id no cabecalho --------------
if not os.path.exists(FAA):
    with open(FAA, "w") as fh:
        for g, pid in mapa.items():
            fa = eutil("efetch.fcgi", {"db": "protein", "id": pid,
                                       "rettype": "fasta", "retmode": "text"})
            if not fa or not fa.lstrip().startswith(">"):
                print(f"  {g}: efetch falhou", file=sys.stderr)
                continue
            ls = fa.strip().split("\n")
            fh.write(f">{g}|{ls[0][1:]}\n{''.join(ls[1:])}\n")
            time.sleep(0.4)
    print(f"escrito {FAA}")

# ---- ler o FASTA ---------------------------------------------------------
seqs, cab, buf = {}, None, []
for ln in open(FAA):
    if ln.startswith(">"):
        if cab:
            seqs[cab] = "".join(buf)
        cab, buf = ln[1:].strip(), []
    else:
        buf.append(ln.strip())
if cab:
    seqs[cab] = "".join(buf)
print(f"{len(seqs)} sequencias lidas")

AROM = set("FY")
linhas = []
for h, s in seqs.items():
    gene = h.split("|")[0]
    resto = h.split("|", 1)[1].split()
    s = s.replace("X", "").upper()
    n = len(s)
    if n == 0:
        continue
    c = {a: s.count(a) for a in set(s)}
    linhas.append({
        "gene_id": gene,
        "grupo": grupo.get(gene, ""),
        "proteina": resto[0],
        "produto": " ".join(resto[1:]).split("[")[0].strip(),
        "comprimento_aa": n,
        "TPM_corpo_gorduroso": tpm.loc[gene, CG] if gene in tpm.index else np.nan,
        "pct_aromaticos_FY": 100 * sum(c.get(a, 0) for a in AROM) / n,
        "pct_Met": 100 * c.get("M", 0) / n,
        "pct_Phe": 100 * c.get("F", 0) / n,
        "pct_Tyr": 100 * c.get("Y", 0) / n,
        "pct_Cys": 100 * c.get("C", 0) / n,
        "pct_His": 100 * c.get("H", 0) / n,
    })

df = pd.DataFrame(linhas).sort_values(["grupo", "TPM_corpo_gorduroso"],
                                      ascending=[True, False])
df.to_csv(os.path.join(OUT, "A17_composicao_aa.csv"), index=False)
pd.set_option("display.width", 260); pd.set_option("display.max_colwidth", 46)
print("\n== composicao de aminoacidos ==")
print(df.round(2).to_string(index=False))

# ---- classificacao pelos limiares publicados -----------------------------
# Limiares de Tojo S, Liu Y & Zheng Y (2012), "Dynamics of Storage Proteins in
# Lepidoptera", DOI 10.2174/978160805401511201010032:
#   arilforina                      : > 15 mol% de aminoacidos aromaticos
#   hexamerina muito rica em Met    : 5,8-12 mol% de Met
#   hexamerina moderadamente rica   : 3,4-5,4 mol% de Met
# Burmester T (2015), DOI 10.1016/j.ibmb.2014.11.009, da ~20% de Phe+Tyr para
# arilforinas e descreve cinco classes de hexamerina em Lepidoptera.
def classe(fy, met):
    if fy > 15:
        return "arilforina (>15% aromaticos)"
    if 5.8 <= met <= 12:
        return "muito rica em Met (5,8-12%)"
    if 3.4 <= met <= 5.4:
        return "moderadamente rica em Met (3,4-5,4%)"
    return "nao classificada pelos limiares"


h = df[df.grupo == "hexamerina"].copy()
if len(h):
    h["classe_Tojo2012"] = [classe(r.pct_aromaticos_FY, r.pct_Met)
                            for _, r in h.iterrows()]
    print("\n== proteinas de reserva classificadas pelos limiares publicados ==")
    for _, r in h.iterrows():
        print(f"   {r.gene_id:22s} {r.TPM_corpo_gorduroso:9.1f} TPM  "
              f"aromaticos={r.pct_aromaticos_FY:5.2f}%  Met={r.pct_Met:4.2f}%  "
              f"-> {r.classe_Tojo2012}")
        print(f"   {'':22s} nome RefSeq: {r.produto}")
    h.to_csv(os.path.join(OUT, "A17_hexamerinas_classificadas.csv"), index=False)
    print(f"\n   soma do TPM das 'muito/moderadamente ricas em Met': "
          f"{h[h.classe_Tojo2012.str.contains('Met')].TPM_corpo_gorduroso.sum():.0f}")
    print(f"   soma do TPM das arilforinas                        : "
          f"{h[h.classe_Tojo2012.str.startswith('aril')].TPM_corpo_gorduroso.sum():.0f}")
    o = df[df.grupo == "sem anotacao"]
    print(f"\n   mediana de aromaticos: hexamerinas {h.pct_aromaticos_FY.median():.2f}% "
          f"| sem anotacao {o.pct_aromaticos_FY.median():.2f}%")
    print(f"   mediana de Met       : hexamerinas {h.pct_Met.median():.2f}% "
          f"| sem anotacao {o.pct_Met.median():.2f}%")
