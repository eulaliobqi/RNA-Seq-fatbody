# -*- coding: utf-8 -*-
"""Microssintenia do agrupamento de hexamerinas entre lepidopteros.
Roda NO SERVIDOR. Para cada especie: posicao dos ortologos reciprocos (RBH)
dos 10 genes de reserva de A. gemmatalis, no genoma da outra especie, mais a
vizinhanca, para testar se o agrupamento se conserva.
O RBH casa por SIMBOLO de gene (coluna gene_anticarsia / gene_outro)."""
import os, re, glob, json, sys
D   = os.path.expanduser("~/comparativa_lepidoptera")
GEN = f"{D}/ncbi_dataset/data"

def posicoes(acc):
    """simbolo de gene -> (scaffold, inicio, fim, fita); e a ordem por scaffold"""
    gff = f"{GEN}/{acc}/genomic.gff"
    if not os.path.exists(gff): return {}, {}
    porgene, ordem = {}, {}
    for ln in open(gff, encoding="utf-8", errors="ignore"):
        if ln.startswith("#"): continue
        c = ln.rstrip("\n").split("\t")
        if len(c) < 9 or c[2] != "gene": continue
        g = re.search(r"gene=([^;\s]+)", c[8])
        if not g: continue
        nome = g.group(1)
        porgene.setdefault(nome, (c[0], int(c[3]), int(c[4]), c[6]))
        ordem.setdefault(c[0], []).append((int(c[3]), nome))
    for k in ordem: ordem[k].sort()
    return porgene, ordem

RESERVA = ["LOC142976188","LOC142976192","LOC142979283","LOC142979297",
           "LOC142979310","LOC142979311","LOC142979323","LOC142979612",
           "LOC142979613","LOC142979614"]

ag_pos, ag_ordem = posicoes("GCF_050436995.1")
print(f"A. gemmatalis: {sum(1 for g in RESERVA if g in ag_pos)}/10 localizados",
      file=sys.stderr)

saida = {"Anticarsia_gemmatalis": {"ortologos":
    [dict(gene_ag=g, gene_ortologo=g, scaffold=ag_pos[g][0], inicio=ag_pos[g][1],
          fim=ag_pos[g][2], fita=ag_pos[g][3]) for g in RESERVA if g in ag_pos]}}

for f in sorted(glob.glob(f"{D}/rbh/*.tsv")):
    acc = os.path.basename(f).replace(".tsv","").split("_vs_")[1]
    pos, ordem = posicoes(acc)
    if not pos:
        print(f"  {acc}: sem GFF", file=sys.stderr); continue
    par, det = {}, {}
    for ln in open(f, encoding="utf-8", errors="ignore"):
        c = ln.rstrip("\n").split("\t")
        if len(c) < 2 or c[0] == "gene_anticarsia": continue
        par[c[0]] = c[1]
        if len(c) >= 4: det[c[0]] = (c[2], c[3])
    enc = []
    for g in RESERVA:
        o = par.get(g)
        if o and o in pos:
            sc, i, fi, fita = pos[o]
            pid, bs = det.get(g, ("",""))
            enc.append(dict(gene_ag=g, gene_ortologo=o, scaffold=sc, inicio=i,
                            fim=fi, fita=fita, identidade=pid, bitscore=bs))
    porsc = {}
    for e in enc: porsc.setdefault(e["scaffold"], []).append(e)
    blocos = []
    for sc, lst in porsc.items():
        lst.sort(key=lambda x: x["inicio"])
        # quantos genes OUTROS existem dentro do intervalo: mede a compactacao
        dentro = [n for p, n in ordem.get(sc, [])
                  if lst[0]["inicio"] <= p <= lst[-1]["fim"]]
        blocos.append(dict(scaffold=sc, n=len(lst), inicio=lst[0]["inicio"],
                           fim=lst[-1]["fim"], extensao=lst[-1]["fim"]-lst[0]["inicio"],
                           genes_no_intervalo=len(dentro),
                           genes=[x["gene_ag"] for x in lst],
                           ortologos=[x["gene_ortologo"] for x in lst]))
    blocos.sort(key=lambda b: -b["n"])
    saida[acc] = dict(n_rbh_total=len(par), n_reserva_com_ortologo=len(enc),
                      ortologos=enc, blocos=blocos)
    b = blocos[0] if blocos else {}
    print(f"  {acc}: {len(par)} RBH; {len(enc)}/10 com ortologo; maior bloco "
          f"{b.get('n',0)} genes em {b.get('extensao',0):,} pb "
          f"({b.get('genes_no_intervalo',0)} genes no intervalo)", file=sys.stderr)
print(json.dumps(saida, indent=1))
