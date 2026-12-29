# -*- coding: utf-8 -*-
"""
28 - Enriquecimento funcional COM inferencia estatistica.

O desenho tem n = 1 e nao admite expressao diferencial. Admite, porem, uma
pergunta estatistica legitima e diferente:

    "entre os transcritos deste orgao, quais funcoes estao concentradas no
     topo da distribuicao de abundancia, mais do que o acaso explicaria?"

Isso nao compara condicoes nem amostras: compara a posicao dos genes de um
conjunto funcional contra a distribuicao nula de posicoes dentro da MESMA
biblioteca. A hipotese nula e a permutacao dos rotulos de gene.

Dois testes complementares:
  (a) GSEA por ranque -- estatistica de Kolmogorov-Smirnov ponderada
      (Subramanian et al. 2005), nulo por 10.000 permutacoes dos rotulos.
      Usa todos os genes, sem ponto de corte arbitrario.
  (b) ORA -- Fisher exato unilateral sobre um corte declarado, como
      confirmacao. O corte e explicito e o resultado e reportado com ele.

Ambos corrigidos por Benjamini-Hochberg. Saida em resultados/enriquecimento/.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os, sys, io, json
import numpy as np, pandas as pd
from scipy import stats

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT  = os.path.join(BASE, "resultados", "enriquecimento"); os.makedirs(OUT, exist_ok=True)
RNG  = np.random.default_rng(1)
N_PERM = 10000
MIN_N, MAX_N = 10, 500          # tamanho do conjunto funcional admitido

# ---------------------------------------------------------------- dados
tpm = pd.read_csv(os.path.join(BASE, "resultados", "tpm_todas_bibliotecas.csv"),
                  index_col=0)["ID-18"]
g2go = pd.read_csv(os.path.join(BASE, "dados", "gene_to_go_curado.csv"))
g2pf = pd.read_csv(os.path.join(BASE, "dados", "gene_to_pfam.csv"))

# nomes dos termos GO, do proprio .obo (sem rede)
nome_go, ns_go = {}, {}
cur = {}
for ln in io.open(os.path.join(BASE, "dados", "go-basic.obo"), encoding="utf-8"):
    ln = ln.rstrip("\n")
    if ln == "[Term]": cur = {}
    elif ln.startswith("id: GO:"): cur["id"] = ln[4:]
    elif ln.startswith("name: "): cur["name"] = ln[6:]
    elif ln.startswith("namespace: "): cur["ns"] = ln[11:]
    elif ln == "" and cur.get("id"):
        nome_go[cur["id"]] = cur.get("name", cur["id"])
        ns_go[cur["id"]] = cur.get("ns", "?")
        cur = {}

# universo: genes com TPM definido E com alguma anotacao
anot = set(g2go.gene_id) | set(g2pf.gene_id)
univ = [g for g in tpm.index if g in anot]
t = tpm.loc[univ].sort_values(ascending=False)
print(f"universo: {len(t)} genes anotados com TPM "
      f"({(t>0).sum()} detectados, {(t>5).sum()} acima de 5 TPM)")

# o peso do GSEA e o TPM; usar log1p evita que os 2 primeiros genes dominem
peso = np.log1p(t.values)
idx = {g: i for i, g in enumerate(t.index)}
N = len(t)

def conjuntos(df, col, rotulo):
    d = df[df.gene_id.isin(idx)].groupby(col)["gene_id"].apply(set).to_dict()
    return {f"{rotulo}:{k}": v for k, v in d.items() if MIN_N <= len(v) <= MAX_N}

SETS = {}
SETS.update(conjuntos(g2go, "go_id", "GO"))
SETS.update(conjuntos(g2pf, "pfam_id", "PFAM"))
print(f"conjuntos testaveis ({MIN_N}-{MAX_N} genes): {len(SETS)}")

# ------------------------------------------------- (a) GSEA por ranque
# O escore de KS ponderado so pode atingir seu extremo NAS posicoes dos genes
# do conjunto: entre dois acertos, a curva "dentro" e constante e a curva
# "fora" cresce, de modo que a diferenca so decresce. Basta entao avaliar a
# diferenca em cada acerto e imediatamente antes dele -- O(n) em vez de O(N),
# e o resultado e exato, nao aproximado.
def es_lote(P):
    """ES de varios conjuntos de uma vez. P: (B, n) de posicoes ORDENADAS."""
    B, n = P.shape
    if n == 0 or n >= N: return np.zeros(B)
    W = np.cumsum(peso[P], axis=1)          # (B,n) soma acumulada dos pesos
    tot = W[:, -1:]                          # (B,1)
    tot = np.where(tot <= 0, 1.0, tot)
    k = np.arange(1, n + 1)[None, :]         # quantos acertos ate aqui
    fora = N - n
    d_em    = W / tot - (P + 1 - k) / fora           # logo apos o k-esimo acerto
    W_ant   = np.concatenate([np.zeros((B, 1)), W[:, :-1]], axis=1)
    d_antes = W_ant / tot - (P - k + 1) / fora       # imediatamente antes dele
    d = np.concatenate([d_em, d_antes], axis=1)
    j = np.argmax(np.abs(d), axis=1)
    return d[np.arange(B), j]

def es(pos):
    return float(es_lote(np.asarray(pos, dtype=np.int64)[None, :])[0])

print(f"GSEA: {N_PERM} permutacoes por tamanho de conjunto...")
res = []
tamanhos = sorted({len(v) for v in SETS.values()})
nulo = {}
LOTE = 1000
for k, n in enumerate(tamanhos):
    amostras = np.empty(N_PERM)
    feito = 0
    while feito < N_PERM:
        b = min(LOTE, N_PERM - feito)
        P = np.sort(np.argpartition(RNG.random((b, N)), n, axis=1)[:, :n], axis=1)
        amostras[feito:feito+b] = es_lote(P)
        feito += b
    nulo[n] = amostras
    if (k+1) % 25 == 0 or k == len(tamanhos)-1:
        print(f"  nulos: {k+1}/{len(tamanhos)} tamanhos", flush=True)

for nome, genes in SETS.items():
    pos = np.array(sorted(idx[g] for g in genes))
    e = es(pos); nl = nulo[len(pos)]
    # p unilateral na direcao observada, com correcao de continuidade
    p = ((np.sum(nl >= e) + 1) / (N_PERM + 1)) if e > 0 else ((np.sum(nl <= e) + 1) / (N_PERM + 1))
    nes = (e - nl.mean()) / (nl.std() if nl.std() > 0 else 1)
    med = float(np.median([idx[g] for g in genes]))
    res.append(dict(conjunto=nome, n_genes=len(pos), ES=e, NES=nes, p=p,
                    ranque_mediano=med, ranque_mediano_pct=100*med/N,
                    TPM_soma=float(t.loc[list(genes)].sum())))

r = pd.DataFrame(res)
# Benjamini-Hochberg
o = r.p.values.argsort(); q = np.empty(len(r)); m = len(r)
mn = 1.0
for k in range(m-1, -1, -1):
    mn = min(mn, r.p.values[o[k]] * m / (k+1)); q[o[k]] = mn
r["q_BH"] = q
r["termo"] = [nome_go.get(c.split(":",1)[1], c.split(":",1)[1]) if c.startswith("GO:")
              else c.split(":",1)[1] for c in r.conjunto]
r["dominio"] = [ns_go.get(c.split(":",1)[1], "Pfam") if c.startswith("GO:") else "Pfam"
                for c in r.conjunto]
r = r.sort_values("NES", ascending=False)
r.to_csv(os.path.join(OUT, "B01_gsea_ranque_tpm.csv"), index=False, encoding="utf-8")

sig = r[(r.q_BH < 0.05) & (r.NES > 0)]
print(f"\nGSEA: {len(sig)} conjuntos com q < 0,05 e NES > 0 "
      f"(de {len(r)} testados)")
print(f"{'conjunto':52s} {'n':>4s} {'NES':>6s} {'q':>9s}")
for _, x in sig.head(18).iterrows():
    print(f"{x.termo[:50]:52s} {x.n_genes:4d} {x.NES:6.2f} {x.q_BH:9.2e}")

# ------------------------------------------------- (b) ORA confirmatorio
CORTE = 100.0      # TPM; declarado, nao otimizado
fg = set(t[t >= CORTE].index); bg = set(t.index)
print(f"\nORA: primeiro plano = {len(fg)} genes com TPM >= {CORTE:.0f}; "
      f"fundo = {len(bg)}")
ro = []
for nome, genes in SETS.items():
    a = len(genes & fg); b = len(genes) - a
    c = len(fg) - a; d = len(bg) - len(genes) - c
    if a < 3: continue
    odds, p = stats.fisher_exact([[a, b], [c, d]], alternative="greater")
    ro.append(dict(conjunto=nome, n_no_conjunto=len(genes), n_no_topo=a,
                   esperado=len(genes)*len(fg)/len(bg), odds=odds, p=p))
ro = pd.DataFrame(ro)
o = ro.p.values.argsort(); q = np.empty(len(ro)); m = len(ro); mn = 1.0
for k in range(m-1, -1, -1):
    mn = min(mn, ro.p.values[o[k]] * m / (k+1)); q[o[k]] = mn
ro["q_BH"] = q
ro["termo"] = [nome_go.get(c.split(":",1)[1], c.split(":",1)[1]) if c.startswith("GO:")
               else c.split(":",1)[1] for c in ro.conjunto]
ro = ro.sort_values("p")
ro.to_csv(os.path.join(OUT, "B02_ora_fisher.csv"), index=False, encoding="utf-8")
sg = ro[ro.q_BH < 0.05]
print(f"ORA: {len(sg)} conjuntos com q < 0,05")
for _, x in sg.head(12).iterrows():
    print(f"{x.termo[:50]:52s} {x.n_no_topo:3d}/{x.n_no_conjunto:3d} "
          f"esp.{x.esperado:6.1f} OR {x.odds:6.2f} q {x.q_BH:8.2e}")

# ------------------------------------------- concordancia entre os dois
cg = set(sig.conjunto); co = set(sg.conjunto)
json.dump({"n_universo": int(N), "n_conjuntos": len(SETS), "n_perm": N_PERM,
           "corte_ORA_TPM": CORTE, "gsea_sig": len(cg), "ora_sig": len(co),
           "ambos": len(cg & co), "so_gsea": len(cg - co), "so_ora": len(co - cg)},
          io.open(os.path.join(OUT, "B03_resumo.json"), "w", encoding="utf-8"),
          indent=1, ensure_ascii=False)
print(f"\nconcordancia: {len(cg & co)} conjuntos significativos nos DOIS testes "
      f"({len(cg-co)} so GSEA, {len(co-cg)} so ORA)")
print(f"-> {OUT}")
