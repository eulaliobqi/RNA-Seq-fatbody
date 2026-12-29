# -*- coding: utf-8 -*-
"""Teste do agrupamento CONTIGUO de 7 genes de reserva em 57.766 pb
(NC_134760.1: 6.517.664-6.575.430), excluido o gene distante LOC142979323."""
import os, re, random, bisect, json
GFF = os.path.expanduser("~/comparativa_lepidoptera/ncbi_dataset/data/GCF_050436995.1/genomic.gff")
random.seed(7); N = 200000
ordem = {}
for ln in open(GFF, encoding="utf-8", errors="ignore"):
    if ln.startswith("#"): continue
    c = ln.rstrip("\n").split("\t")
    if len(c) < 9 or c[2] != "gene": continue
    g = re.search(r"gene=([^;\s]+)", c[8])
    if g: ordem.setdefault(c[0], []).append((int(c[3]), int(c[4])))
for k in ordem: ordem[k].sort()
n, obs = 7, 6575430 - 6517664
scs = [(k, v) for k, v in ordem.items() if len(v) >= n]
pesos = [len(v) for _, v in scs]; tot = sum(pesos)
cum = []; a = 0
for w in pesos: a += w; cum.append(a)
nulos = []
for _ in range(N):
    r = random.randrange(tot); i = bisect.bisect_right(cum, r)
    am = sorted(random.sample(scs[i][1], n))
    nulos.append(am[-1][1] - am[0][0])
nulos.sort()
men = bisect.bisect_right(nulos, obs); p = (men+1)/(N+1)
# tambem: quantos genes de QUALQUER tipo cabem nesse intervalo
dentro = sum(1 for i, f in ordem["NC_134760.1"] if 6517664 <= i <= 6575430)
print(f"agrupamento contiguo: {n} genes de reserva em {obs:,} pb no NC_134760.1")
print(f"  genes anotados de qualquer tipo no intervalo: {dentro}")
print(f"  mediana da extensao nula ({N:,} permutacoes): {nulos[N//2]:,} pb")
print(f"  percentil 0,1% do nulo: {nulos[N//1000]:,} pb")
print(f"  p unilateral: {p:.3g}  (limite de resolucao: {1/(N+1):.3g})")
json.dump(dict(n_genes=n, extensao_obs=obs, genes_no_intervalo=dentro,
               mediana_nula=nulos[N//2], p=p, n_perm=N, limite_p=1/(N+1)),
          open(os.path.expanduser("~/teste_cluster7.json"),"w"), indent=1)
