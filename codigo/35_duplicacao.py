# -*- coding: utf-8 -*-
"""
35 - Duplicacao genica e diversificacao das proteinas de reserva (pedido 3).

Tres perguntas, cada uma com um criterio explicito:

 (1) MODO de duplicacao: tandem ou dispersa? Pela posicao no genoma.
 (2) IDADE RELATIVA de cada duplicacao: anterior ou posterior a separacao
     entre Anticarsia e as demais linhagens? Pelo criterio topologico — se
     dois parálogos de A. gemmatalis sao irmaos entre si, a duplicacao e
     POSTERIOR a separacao; se cada um agrupa com ortologos de outras
     especies, a duplicacao e ANTERIOR e o que se ve sao ortologos antigos.
 (3) DIVERGENCIA entre parálogos, pela identidade no alinhamento e pela
     distancia de verossimilhanca da propria arvore ML.

O suporte estatistico de cada no vem do IQ-TREE (SH-aLRT e UFBoot).
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os, io, re, json, itertools
import pandas as pd, numpy as np
from Bio import Phylo

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT  = os.path.join(BASE, "resultados", "duplicacao"); os.makedirs(OUT, exist_ok=True)

# ----------------------------------------------------- alinhamento e arvore
def le_fasta(p):
    d, n, b = {}, None, []
    for ln in io.open(p, encoding="utf-8"):
        if ln.startswith(">"):
            if n: d[n] = "".join(b)
            n = ln[1:].strip(); b = []
        else: b.append(ln.strip())
    if n: d[n] = "".join(b)
    return d

aln = le_fasta(os.path.join(BASE, "filogenia", "hexamerinas_trim.faa"))
AG  = {k: v for k, v in aln.items() if k.startswith("Anticarsia")}
print(f"alinhamento aparado: {len(aln)} sequencias, {len(next(iter(aln.values())))} colunas")
print(f"parálogos de A. gemmatalis: {len(AG)}")

def gid(h):
    p = h.split("|"); return p[1] if len(p) > 1 else h

# ----------------------------------------------- (3) identidade par a par
pares = []
for a, b in itertools.combinations(sorted(AG), 2):
    sa, sb = AG[a], AG[b]
    comp = [(x, y) for x, y in zip(sa, sb) if x != "-" and y != "-"]
    if not comp: continue
    ident = 100 * sum(x == y for x, y in comp) / len(comp)
    pares.append(dict(gene_A=gid(a), gene_B=gid(b), colunas_comparadas=len(comp),
                      identidade_pct=round(ident, 2)))
dp = pd.DataFrame(pares).sort_values("identidade_pct", ascending=False)

# ------------------------------- distancia de verossimilhanca, do IQ-TREE
md = os.path.join(BASE, "filogenia", "hexamerinas_ml.mldist")
if os.path.exists(md):
    linhas = io.open(md, encoding="utf-8").read().split("\n")
    n = int(linhas[0].strip()); rot, M = [], []
    for ln in linhas[1:n+1]:
        c = ln.split(); rot.append(c[0]); M.append([float(x) for x in c[1:]])
    M = np.array(M)
    ix = {r: i for i, r in enumerate(rot)}
    def dml(a, b):
        # os rotulos do IQ-TREE podem vir truncados: casa pelo id do gene
        ka = next((r for r in rot if gid(a) in r), None)
        kb = next((r for r in rot if gid(b) in r), None)
        if ka and kb: return round(float(M[ix[ka], ix[kb]]), 4)
        return None
    dp["dist_ML"] = [dml(f"x|{r.gene_A}", f"x|{r.gene_B}") for _, r in dp.iterrows()]

# ----------------------------------------------- (1) posicao no genoma
pos = pd.read_csv(os.path.join(BASE, "dados", "posicoes_hexamerinas.tsv"), sep="\t")
pos = pos[~pos.gene.str.match(r"PPO\d")].copy()          # PPO nao e proteina de reserva
pos["gene_id"] = "gene-" + pos.gene
pos = pos.sort_values(["scaffold", "inicio"]).reset_index(drop=True)
tpm_g = {g: float(tpm_sp.get(g, 0)) for g in pos.gene_id} if False else None

print("\nARRANJO NO GENOMA")
blocos = []
for sc, g in pos.groupby("scaffold"):
    g = g.sort_values("inicio")
    ini, fim = int(g.inicio.min()), int(g.fim.max())
    span = fim - ini
    # vizinhanca: distancia ate o gene seguinte do mesmo conjunto
    dist = g.inicio.shift(-1) - g.fim
    print(f"  {sc}: {len(g)} genes, {ini:,}-{fim:,} = {span:,} pb")
    for _, r in g.iterrows():
        print(f"     {r.gene_id:20s} {int(r.inicio):>10,}-{int(r.fim):<10,} fita {r.fita}")
    if len(g) > 1:
        d = dist.dropna()
        print(f"     espacamentos entre vizinhos: "
              f"{', '.join(f'{int(x):,} pb' for x in d)}")
    blocos.append(dict(scaffold=sc, n_genes=len(g), inicio=ini, fim=fim, extensao_pb=span))
pb = pd.DataFrame(blocos)
pb.to_csv(os.path.join(OUT, "D04_arranjo_genomico.csv"), index=False, encoding="utf-8")

# modo de duplicacao: tandem se o vizinho mais proximo do mesmo conjunto
# estiver a menos de 100 kb; disperso em caso contrario
LIM = 100_000
modo = {}
for sc, g in pos.groupby("scaffold"):
    g = g.sort_values("inicio").reset_index(drop=True)
    for i, r in g.iterrows():
        viz = []
        if i > 0:      viz.append(r.inicio - g.loc[i-1, "fim"])
        if i < len(g)-1: viz.append(g.loc[i+1, "inicio"] - r.fim)
        d = min(viz) if viz else None
        modo[r.gene_id] = ("tandem" if d is not None and d < LIM else "dispersa", d)
print(f"\n  criterio: tandem = vizinho do mesmo conjunto a menos de {LIM:,} pb")
n_tan = sum(1 for v in modo.values() if v[0] == "tandem")
print(f"  {n_tan} de {len(modo)} genes em arranjo tandem")

# -------------------------------------- (2) idade relativa pela topologia
arv = Phylo.read(os.path.join(BASE, "filogenia", "hexamerinas_ml.treefile"), "newick")
arv.root_at_midpoint()
folhas = {f.name: f for f in arv.get_terminals()}
ag_folhas = [f for n, f in folhas.items() if n.startswith("Anticarsia")]

def irmao_de(f):
    """o clado irmao imediato da folha f, e seu suporte"""
    cam = arv.get_path(f)
    if len(cam) < 2: return None, None, None
    pai = cam[-2]
    irmaos = [c for c in pai.clades if c is not f]
    if not irmaos: return None, None, None
    irm = irmaos[0]
    sp = sorted({t.name.split("|")[0] for t in irm.get_terminals()})
    sup = pai.name or (str(pai.confidence) if pai.confidence else "")
    return [t.name for t in irm.get_terminals()], sp, sup

linhas = []
print("\nIDADE RELATIVA DE CADA DUPLICACAO (criterio topologico)")
for f in sorted(ag_folhas, key=lambda x: x.name):
    nomes, sp, sup = irmao_de(f)
    if nomes is None: continue
    so_ag = sp == ["Anticarsia_gemmatalis"]
    veredito = ("duplicação POSTERIOR à separação de linhagens "
                "(parálogo irmão é da própria espécie)") if so_ag else \
               ("duplicação ANTERIOR à separação "
                "(irmão imediato é de outra espécie)")
    md, dd = modo.get(gid(f.name), ("?", None))
    linhas.append(dict(gene=gid(f.name), irmao=";".join(gid(x) for x in nomes[:3]),
                       especies_irma=";".join(sp), suporte=sup,
                       duplicacao=("posterior" if so_ag else "anterior"),
                       arranjo=md, dist_vizinho_pb=(None if dd is None else int(dd))))
    print(f"  {gid(f.name):20s} irmão: {','.join(sp)[:46]:46s} sup {sup}")
    print(f"  {'':20s} -> {veredito}")
dt = pd.DataFrame(linhas)

dp.to_csv(os.path.join(OUT, "D01_divergencia_paralogos.csv"), index=False, encoding="utf-8")
dt.to_csv(os.path.join(OUT, "D02_idade_duplicacoes.csv"), index=False, encoding="utf-8")

print("\nDIVERGENCIA ENTRE PARALOGOS (os 8 pares mais proximos)")
print(dp.head(8).to_string(index=False))
print(f"\nidentidade: mediana {dp.identidade_pct.median():.1f}%, "
      f"intervalo {dp.identidade_pct.min():.1f}-{dp.identidade_pct.max():.1f}%")
n_post = (dt.duplicacao == "posterior").sum()
print(f"\nduplicações posteriores à separação de linhagens: {n_post} de {len(dt)}")
json.dump({"n_paralogos": len(AG), "n_pares": len(dp),
           "identidade_mediana": float(dp.identidade_pct.median()),
           "duplicacoes_posteriores": int(n_post), "total_avaliado": int(len(dt))},
          io.open(os.path.join(OUT, "D03_resumo.json"), "w", encoding="utf-8"),
          indent=1, ensure_ascii=False)
print(f"-> {OUT}")
