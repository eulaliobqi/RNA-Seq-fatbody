#!/usr/bin/env python
"""
16 - Filogenia das hexamerinas (B1).

Alinhamento multiplo com FAMSA (pyfamsa) e arvore de neighbor-joining com
distancia de maxima verossimilhanca (Bio.Phylo), com suporte por bootstrap.

Objetivo: testar se as atribuicoes feitas por dominio Pfam + composicao de
aminoacidos (script 10) se sustentam contra sequencias NOMEADAS de outros
lepidopteros. Em particular:
  - os genes que o RefSeq chama BJHSP/AJHSP agrupam com ortologos de mesmo
    nome em outras especies?
  - as duas arilforinas identificadas por composicao agrupam com arilforinas
    nomeadas?
  - o modelo suspeito LOC142979614 ("arylphorin", 1.227 aa) se comporta como
    arilforina?

NOTA DE METODO: NJ sobre distancias nao substitui maxima verossimilhanca. O
script 17 gera os comandos de IQ-TREE para refazer isto no servidor com
selecao de modelo e bootstrap ultrarrapido. Esta arvore e suficiente para
atribuicao de familia, que e o uso pretendido, e NAO para inferencia sobre
a historia evolutiva da familia.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os, random
from collections import Counter
import numpy as np
from pyfamsa import Aligner, Sequence
from Bio import Phylo
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FILO = os.path.join(BASE, "filogenia")
FAA = os.path.join(FILO, "hexamerinas.faa")
N_BOOT = 200
random.seed(1); np.random.seed(1)

# ---- ler -----------------------------------------------------------------
seqs, cab, buf = {}, None, []
for ln in open(FAA):
    if ln.startswith(">"):
        if cab:
            seqs[cab] = "".join(buf)
        cab, buf = ln[1:].strip(), []
    else:
        buf.append(ln.strip())
seqs[cab] = "".join(buf)
print(f"{len(seqs)} sequencias lidas de {FAA}")

rot = {}
for h in seqs:
    p = h.split("|")
    esp = p[0]
    sig = esp.split("_")
    sig = (sig[0][0] + "." + sig[1][:4]) if len(sig) > 1 else esp[:6]
    desc = p[2] if len(p) > 2 else ""
    curto = (desc.replace("basic_juvenile_hormone-suppressible_protein", "BJHSP")
                 .replace("acidic_juvenile_hormone-suppressible_protein", "AJHSP")
                 .replace("methionine", "Met").replace("storage_protein", "SP")
                 .replace("arylphorin_subunit", "aryl")
                 .replace("arylphorin", "aryl").replace("hemocyanin_subunit", "Hc")
                 .replace("-like", "").replace("_precursor", "")[:26])
    alvo = "**" if esp == "Anticarsia_gemmatalis" else ""
    base = f"{alvo}{sig}_{p[1][:12]}_{curto}"
    # garantir rotulo unico (o truncamento pode colidir)
    cand, k = base, 2
    while cand in set(rot.values()):
        cand = f"{base}~{k}"; k += 1
    rot[h] = cand

# ---- alinhar -------------------------------------------------------------
al = Aligner(guide_tree="upgma", threads=4)
msa = al.align([Sequence(rot[h].encode(), s.encode()) for h, s in seqs.items()])
nomes = [s.id.decode() for s in msa]
mat = [s.sequence.decode() for s in msa]
L = len(mat[0])
print(f"alinhamento: {len(nomes)} sequencias x {L} colunas")
with open(os.path.join(FILO, "hexamerinas_alinhadas.faa"), "w") as fh:
    for n, s in zip(nomes, mat):
        fh.write(f">{n}\n{s}\n")

# colunas informativas (<=50% de lacuna)
cols = [j for j in range(L)
        if sum(1 for s in mat if s[j] != "-") >= len(mat) * 0.5]
print(f"colunas com <=50% de lacuna: {len(cols)}")


def distancias(colunas):
    """distancia-p corrigida por Poisson, ignorando pares com lacuna"""
    n = len(mat)
    D = np.zeros((n, n))
    arr = [np.frombuffer(s.encode(), dtype="S1") for s in mat]
    idx = np.array(colunas)
    sub = np.vstack([a[idx] for a in arr])
    for i in range(n):
        for j in range(i + 1, n):
            ok = (sub[i] != b"-") & (sub[j] != b"-")
            m = ok.sum()
            if m < 30:
                d = 2.5
            else:
                p = (sub[i][ok] != sub[j][ok]).sum() / m
                p = min(p, 0.94)
                d = -np.log(1 - p)
            D[i, j] = D[j, i] = d
    return D


D = distancias(cols)
dm = DistanceMatrix(nomes, [[D[i][j] for j in range(i + 1)] for i in range(len(nomes))])
arvore = DistanceTreeConstructor().nj(dm)

# ---- bootstrap -----------------------------------------------------------
print(f"bootstrap ({N_BOOT} replicas)...", flush=True)
TODOS = frozenset(nomes)

def biparticoes(t):
    """A arvore de NJ e NAO ENRAIZADA: o que se compara entre replicas sao
    biparticoes, nao clados. Cada no interno divide as folhas em dois lados;
    normalizamos escolhendo sempre o lado que contem a primeira folha em
    ordem alfabetica, para que o mesmo split tenha a mesma chave."""
    ancora = min(TODOS)
    bp = set()
    for c in t.get_nonterminals():
        lado = frozenset(l.name for l in c.get_terminals())
        if 1 < len(lado) < len(TODOS) - 1:
            bp.add(lado if ancora in lado else TODOS - lado)
    return bp
contagem = Counter()
for b in range(N_BOOT):
    amostra = [random.choice(cols) for _ in cols]
    Db = distancias(amostra)
    dmb = DistanceMatrix(nomes, [[Db[i][j] for j in range(i + 1)]
                                 for i in range(len(nomes))])
    tb = DistanceTreeConstructor().nj(dmb)
    for b_ in biparticoes(tb):
        contagem[b_] += 1
    if (b + 1) % 50 == 0:
        print(f"  {b+1}/{N_BOOT}", flush=True)

ancora = min(TODOS)
for c in arvore.get_nonterminals():
    lado = frozenset(l.name for l in c.get_terminals())
    if 1 < len(lado) < len(TODOS) - 1:
        chave = lado if ancora in lado else TODOS - lado
        c.confidence = round(100 * contagem[chave] / N_BOOT)
arvore.root_at_midpoint()

sup_vals = [c.confidence for c in arvore.get_nonterminals()
            if c.confidence is not None]
print(f"\nsuporte de bootstrap atribuido a {len(sup_vals)} nos internos; "
      f"mediana {int(np.median(sup_vals))}%, "
      f"{sum(1 for v in sup_vals if v >= 70)} nos com >= 70%")

# o Bio.Phylo concatena nome interno + confianca no newick, o que torna o
# arquivo impossivel de reler; limpar os nomes internos antes de gravar
for c in arvore.get_nonterminals():
    c.name = None
Phylo.write(arvore, os.path.join(FILO, "hexamerinas_nj.nwk"), "newick")
print(f"\narvore escrita em {os.path.join(FILO, 'hexamerinas_nj.nwk')}")

# ---- onde caem os nossos genes ------------------------------------------
print("\n== vizinho mais proximo de cada gene de A. gemmatalis ==")
print("   (menor distancia no alinhamento, excluindo os proprios genes nossos)")
nossos = [i for i, n in enumerate(nomes) if n.startswith("**")]
outros = [i for i, n in enumerate(nomes) if not n.startswith("**")]
for i in nossos:
    ordem = sorted(outros, key=lambda j: D[i][j])[:3]
    print(f"\n  {nomes[i]}")
    for j in ordem:
        print(f"      d={D[i][j]:.3f}  {nomes[j]}")
