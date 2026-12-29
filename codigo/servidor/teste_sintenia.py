# -*- coding: utf-8 -*-
"""Teste de permutacao: o agrupamento das hexamerinas e mais compacto do que
o acaso? Nulo: sortear, no mesmo genoma, o mesmo numero de genes dentro de um
mesmo scaffold, e medir a extensao que ocupam. Roda NO SERVIDOR."""
import os, re, glob, json, sys
import random
D   = os.path.expanduser("~/comparativa_lepidoptera")
GEN = f"{D}/ncbi_dataset/data"
random.seed(1); N_PERM = 20000

def ordem_genes(acc):
    o = {}
    gff = f"{GEN}/{acc}/genomic.gff"
    if not os.path.exists(gff): return o
    for ln in open(gff, encoding="utf-8", errors="ignore"):
        if ln.startswith("#"): continue
        c = ln.rstrip("\n").split("\t")
        if len(c) < 9 or c[2] != "gene": continue
        g = re.search(r"gene=([^;\s]+)", c[8])
        if g: o.setdefault(c[0], []).append((int(c[3]), int(c[4]), g.group(1)))
    for k in o: o[k].sort()
    return o

sint = json.load(open(os.path.expanduser("~/sintenia_bruta.json"), encoding="utf-8"))
print(f"{'especie/acesso':20s} {'n':>3s} {'extensao obs.':>14s} {'mediana nula':>13s} "
      f"{'p':>9s}")
saida = {}
for acc, d in sint.items():
    bl = d.get("blocos") or []
    if acc == "Anticarsia_gemmatalis":
        orts = d["ortologos"]
        porsc = {}
        for e in orts: porsc.setdefault(e["scaffold"], []).append(e)
        bl = []
        for sc, lst in porsc.items():
            lst.sort(key=lambda x: x["inicio"])
            bl.append(dict(scaffold=sc, n=len(lst), inicio=lst[0]["inicio"],
                           fim=lst[-1]["fim"], extensao=lst[-1]["fim"]-lst[0]["inicio"]))
        bl.sort(key=lambda b: -b["n"])
        acc_g = "GCF_050436995.1"
    else:
        acc_g = acc
    if not bl: continue
    b = bl[0]; n = b["n"]
    if n < 2: continue
    # Em A. gemmatalis o maior bloco inclui o gene distante (444 kb): o teste
    # usa o bloco contiguo, por isso mede o agrupamento, nao o outlier.
    ordem = ordem_genes(acc_g)
    if not ordem: continue
    # nulo: escolher um scaffold com probabilidade proporcional ao nº de genes,
    # sortear n genes nele e medir a extensao
    scs = [(k, v) for k, v in ordem.items() if len(v) >= n]
    pesos = [len(v) for _, v in scs]
    tot = sum(pesos); cum = []
    a = 0
    for w in pesos: a += w; cum.append(a)
    import bisect
    nulos = []
    for _ in range(N_PERM):
        r = random.randrange(tot); i = bisect.bisect_right(cum, r)
        _, lst = scs[i]
        amostra = random.sample(lst, n)
        amostra.sort()
        nulos.append(amostra[-1][1] - amostra[0][0])
    nulos.sort()
    obs = b["extensao"]
    menores = bisect.bisect_right(nulos, obs)
    p = (menores + 1) / (N_PERM + 1)
    med = nulos[len(nulos)//2]
    saida[acc] = dict(n_genes=n, extensao_obs=obs, mediana_nula=med,
                      p_unilateral=p, scaffold=b["scaffold"])
    print(f"{acc:20s} {n:3d} {obs:14,} {med:13,} {p:9.2e}")
json.dump(saida, open(os.path.expanduser("~/teste_sintenia.json"),"w"), indent=1)
