# -*- coding: utf-8 -*-
"""
36 - Anotacao KEGG e enriquecimento de vias (pedido 1 do editor).

O InterProScan nao fornece KEGG (licenca), por isso a atribuicao de KO foi
feita com KofamScan (perfis HMM com limiar adaptativo por KO, Aramaki et al.
2020) sobre o proteoma representativo, no servidor. Aqui o KO e levado ao
nivel de GENE, ligado as vias pelo mapa oficial do KEGG, e as vias sao
testadas com os MESMOS dois testes do script 28:
  GSEA por ranque de TPM (permutacao) e ORA (Fisher), ambos com BH.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os, io, re, json
import numpy as np, pandas as pd
from scipy import stats

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D    = os.path.join(BASE, "dados")
OUT  = os.path.join(BASE, "resultados", "kegg"); os.makedirs(OUT, exist_ok=True)
RNG  = np.random.default_rng(1); N_PERM = 10000
MIN_N, MAX_N = 10, 500

tpm = pd.read_csv(os.path.join(BASE,"resultados","tpm_todas_bibliotecas.csv"),
                  index_col=0)["ID-18"]
p2g = pd.read_csv(os.path.join(D,"proteina_para_gene.tsv"), sep="\t")
ko  = pd.read_csv(os.path.join(D,"ko_significativos.tsv"), sep="\t", header=None,
                  names=["marca","proteina","KO","limiar","escore","evalue","definicao"])
ko["proteina"] = ko.proteina.str.strip()
g2ko = ko.merge(p2g, left_on="proteina", right_on="protein_id", how="inner")[["gene","KO","definicao"]]
g2ko = g2ko[g2ko.gene.isin(tpm.index)].drop_duplicates()
print(f"KO atribuidos: {len(ko)} proteinas -> {g2ko.gene.nunique()} genes, "
      f"{g2ko.KO.nunique()} KOs distintos")

# --- KO -> via ------------------------------------------------------------
kv = pd.read_csv(os.path.join(D,"ko_para_via.tsv"), sep="\t", header=None,
                 names=["ko","via"])
kv = kv[kv.via.str.startswith("path:map")]
kv["KO"] = kv.ko.str.replace("ko:", "", regex=False)
kv["via"] = kv.via.str.replace("path:", "", regex=False)
nomes = dict(pd.read_csv(os.path.join(D,"vias_kegg.tsv"), sep="\t", header=None,
                         names=["via","nome"]).values)
gv = g2ko.merge(kv[["KO","via"]], on="KO", how="inner")
print(f"genes ligados a alguma via: {gv.gene.nunique()}; vias distintas: {gv.via.nunique()}")

# --- universo e conjuntos -------------------------------------------------
univ = sorted(set(g2ko.gene))                   # genes COM KO: o fundo correto
t = tpm.loc[univ].sort_values(ascending=False)
peso = np.log1p(t.values); idx = {g:i for i,g in enumerate(t.index)}; N = len(t)
SETS = {v: set(g) & set(idx) for v, g in gv.groupby("via")["gene"].apply(set).items()}
SETS = {v: g for v, g in SETS.items() if MIN_N <= len(g) <= MAX_N}
print(f"universo: {N} genes com KO | vias testaveis ({MIN_N}-{MAX_N}): {len(SETS)}")

def es_lote(P):
    B, n = P.shape
    if n == 0 or n >= N: return np.zeros(B)
    W = np.cumsum(peso[P], axis=1); tot = W[:, -1:]
    tot = np.where(tot <= 0, 1.0, tot)
    k = np.arange(1, n+1)[None, :]; fora = N - n
    d_em = W/tot - (P + 1 - k)/fora
    W_ant = np.concatenate([np.zeros((B,1)), W[:, :-1]], axis=1)
    d_antes = W_ant/tot - (P - k + 1)/fora
    d = np.concatenate([d_em, d_antes], axis=1)
    j = np.argmax(np.abs(d), axis=1)
    return d[np.arange(B), j]

tam = sorted({len(v) for v in SETS.values()})
nulo = {}
for n in tam:
    a = np.empty(N_PERM); f = 0
    while f < N_PERM:
        b = min(1000, N_PERM - f)
        P = np.sort(np.argpartition(RNG.random((b, N)), n, axis=1)[:, :n], axis=1)
        a[f:f+b] = es_lote(P); f += b
    nulo[n] = a
print(f"nulos calculados para {len(tam)} tamanhos")

res = []
for v, genes in SETS.items():
    pos = np.array(sorted(idx[g] for g in genes))
    e = float(es_lote(pos[None,:])[0]); nl = nulo[len(pos)]
    p = ((np.sum(nl >= e)+1)/(N_PERM+1)) if e > 0 else ((np.sum(nl <= e)+1)/(N_PERM+1))
    nes = (e - nl.mean())/(nl.std() or 1)
    s = float(t.loc[list(genes)].sum())
    res.append(dict(via=v, nome=nomes.get(v, v), n_genes=len(pos), NES=nes, p=p,
                    TPM=round(s,1), pct_do_universo=round(100*s/float(t.sum()),3)))
r = pd.DataFrame(res)
o = r.p.values.argsort(); q = np.empty(len(r)); m = len(r); mn = 1.0
for k in range(m-1, -1, -1):
    mn = min(mn, r.p.values[o[k]]*m/(k+1)); q[o[k]] = mn
r["q_BH"] = q
r = r.sort_values("NES", ascending=False)

# --- ORA ------------------------------------------------------------------
CORTE = 100.0
fg = set(t[t >= CORTE].index); bg = set(t.index)
ro = []
for v, genes in SETS.items():
    a = len(genes & fg); b = len(genes)-a; c = len(fg)-a; d = len(bg)-len(genes)-c
    if a < 3: continue
    odds, p = stats.fisher_exact([[a,b],[c,d]], alternative="greater")
    ro.append(dict(via=v, nome=nomes.get(v,v), n_na_via=len(genes), n_no_topo=a,
                   esperado=round(len(genes)*len(fg)/len(bg),1), odds=odds, p=p))
ro = pd.DataFrame(ro)
o = ro.p.values.argsort(); q = np.empty(len(ro)); m = len(ro); mn = 1.0
for k in range(m-1,-1,-1):
    mn = min(mn, ro.p.values[o[k]]*m/(k+1)); q[o[k]] = mn
ro["q_BH"] = q; ro = ro.sort_values("p")

# --- filtro de mapas que nao se aplicam a um inseto -----------------------
# O KEGG nomeia muitos mapas por doenca humana (Parkinson, prion, Alzheimer) ou
# por organismo de outro reino (Calvin cycle, MAPK - plant, Methane metabolism).
# Eles aparecem enriquecidos porque compartilham o conteudo genico de
# fosforilacao oxidativa, proteassoma e ribossomo, ou enzimas conservadas.
# Reportar "doenca de Parkinson enriquecida em corpo gorduroso de lagarta"
# seria artefato de nomenclatura, nao resultado. Ficam marcados, nao apagados.
NAO_APLICA = (r"disease|cancer|carcinogen|diabet|infection|sclerosis|ataxia|"
 r"addiction|depression|alcohol|virus|viral|influenza|hepatitis|tuberculosis|"
 r"malaria|leishman|toxoplasm|amoebiasis|salmonella|shigell|pertussis|"
 r"legionell|staphyloc|yersinia|cardiomyopathy|atheroscler|asthma|arthritis|"
 r"lupus|graft|myocard|ischemi|neurodegener|prion|huntington|alzheimer|"
 r"parkinson|amyotrophic|thyroid horm|insulin resist|cocaine|amphetamine|"
 r"morphine|nicotine|thermogenesis|cardiac|platelet|osteoclast|adipocytokine|"
 r"endocannabinoid|synap|long-term|taste|olfactory|salivary|gastric|"
 r"pancreatic secretion|bile|renin|aldosterone|vascular|hematopo|"
 r"- plant|calvin|methane|photosynth|carbon fixation|prokaryot|collecting duct")
for _t in (r, ro):
    _t["nao_se_aplica"] = _t.nome.str.contains(NAO_APLICA, case=False, regex=True, na=False)

# Os CSV so sao gravados DEPOIS da marca, senao a coluna nao chega ao disco.
# Ate 29/12/2026 o script dizia "ficam nos CSV, com a marca" e gravava antes
# de marcar, de modo que nenhum CSV publicado trazia a coluna.
r.to_csv(os.path.join(OUT,"E01_kegg_gsea.csv"), index=False, encoding="utf-8")
ro.to_csv(os.path.join(OUT,"E02_kegg_ora.csv"), index=False, encoding="utf-8")

sg = r[(r.q_BH < 0.05) & (r.NES > 0) & (~r.nao_se_aplica)]
so = ro[(ro.q_BH < 0.05) & (~ro.nao_se_aplica)]
print(f"\nmapas marcados como nao aplicaveis a inseto: "
      f"{int(r.nao_se_aplica.sum())} no GSEA, {int(ro.nao_se_aplica.sum())} no ORA "
      f"(ficam nos CSV, com a marca, mas fora do texto)")
print(f"\nGSEA: {len(sg)} vias com q < 0,05 e NES > 0")
print(f"{'via':52s} {'n':>4s} {'NES':>6s} {'q':>9s}")
for _, x in sg.head(16).iterrows():
    print(f"{x.nome[:50]:52s} {x.n_genes:4d} {x.NES:6.2f} {x.q_BH:9.2e}")
print(f"\nORA (TPM >= {CORTE:.0f}): {len(so)} vias com q < 0,05")
for _, x in so.head(12).iterrows():
    print(f"{x.nome[:50]:52s} {x.n_no_topo:3d}/{x.n_na_via:3d} esp.{x.esperado:6.1f} "
          f"OR {x.odds:6.2f} q {x.q_BH:8.2e}")
json.dump({"genes_com_KO": int(g2ko.gene.nunique()), "KOs": int(g2ko.KO.nunique()),
           "vias_testadas": len(SETS), "gsea_sig": len(sg), "ora_sig": len(so),
           "ambos": len(set(sg.via) & set(so.via))},
          io.open(os.path.join(OUT,"E03_resumo.json"),"w",encoding="utf-8"),
          indent=1, ensure_ascii=False)
print(f"\nconcordancia: {len(set(sg.via) & set(so.via))} vias nos dois testes")
print(f"-> {OUT}")
