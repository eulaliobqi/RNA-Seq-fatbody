#!/usr/bin/env bash
# dN/dS par a par entre os dez genes de proteina de reserva de A. gemmatalis.
#
# Por que par a par (yn00) e nao um modelo de ramos: a pergunta aqui e se as
# duplicatas recentes mostram sinal de selecao purificadora ou de relaxamento,
# e com dez sequencias de uma unica especie o metodo de Yang & Nielsen (2000)
# responde isso sem supor uma topologia de ramos que nao podemos testar.
set -euo pipefail
source ~/miniforge3/etc/profile.d/conda.sh

D=~/dnds; mkdir -p $D; cd $D
GTF=~/rnaseq-Anticarsia-GORE3/genome_annotation/GCF_050436995.1_RS_2026_04.fixed.gtf
GEN=~/rnaseq-Anticarsia-GORE3/genome_annotation/genoma.fa
FILO=~/filogenia_hexamerina/hexamerinas_trim.faa

echo "== 1. extraindo CDS do genoma =="
conda activate ngs 2>/dev/null || conda activate rnaseq-tools
gffread "$GTF" -g "$GEN" -x cds_todos.fna -y prot_todos.faa 2>&1 | tail -3
grep -c ">" cds_todos.fna | xargs echo "   transcritos com CDS:"
conda deactivate

echo "== 2. escolhendo um transcrito por gene =="
conda activate analysis
python - <<'PY'
import re, os
RES = [l.strip() for l in open(os.path.expanduser("~/reserva_canonica.txt")) if l.strip()]
assert len(RES) == 10

def ler(p):
    s, nome, buf = {}, None, []
    for ln in open(p):
        if ln.startswith(">"):
            if nome: s[nome] = "".join(buf)
            nome, buf = ln[1:].split()[0], []
            cab = ln[1:].rstrip()
            s.setdefault("__cab__", {})[nome] = cab
        else: buf.append(ln.strip())
    if nome: s[nome] = "".join(buf)
    return s

cds = ler("cds_todos.fna"); cds.pop("__cab__", None)
# O gffread grava so o ID do transcrito no cabecalho, sem atributo de gene.
# O mapa transcrito -> gene sai do proprio GTF: transcript_id "..."; gene_id "...".
GTF = os.path.expanduser(
    "~/rnaseq-Anticarsia-GORE3/genome_annotation/GCF_050436995.1_RS_2026_04.fixed.gtf")
t2g = {}
with open(GTF) as fh:
    for ln in fh:
        if ln.startswith("#"): continue
        c = ln.split("\t")
        if len(c) < 9 or c[2] != "CDS": continue
        t = re.search(r'transcript_id "([^"]+)"', c[8])
        g = re.search(r'gene_id "([^"]+)"', c[8])
        if t and g: t2g[t.group(1)] = re.sub(r"^gene-", "", g.group(1))
print(f"   mapa transcrito->gene: {len(t2g)} transcritos")
def gene_de(t):
    return t2g.get(t)

por_gene = {}
for t, sq in cds.items():
    g = gene_de(t)
    if g in RES and len(sq) % 3 == 0 and len(sq) >= 300:
        # o transcrito mais longo representa o gene
        if g not in por_gene or len(sq) > len(por_gene[g][1]):
            por_gene[g] = (t, sq)

faltam = [g for g in RES if g not in por_gene]
print(f"   CDS valido para {len(por_gene)}/10 genes" +
      (f"; sem CDS: {faltam}" if faltam else ""))

TAB = {}
bases = "TCAG"
aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
k = 0
for a in bases:
    for b in bases:
        for c in bases:
            TAB[a+b+c] = aas[k]; k += 1

with open("reserva_cds.fna", "w") as fn, open("reserva_prot.faa", "w") as fa:
    for g in RES:
        if g not in por_gene: continue
        t, sq = por_gene[g]
        sq = sq.upper().replace("U", "T")
        if sq[-3:] in ("TAA", "TAG", "TGA"): sq = sq[:-3]   # yn00 nao quer o stop
        pr = "".join(TAB.get(sq[i:i+3], "X") for i in range(0, len(sq), 3))
        if "*" in pr:
            print(f"   AVISO {g}: stop interno, descartado"); continue
        fn.write(f">{g}\n{sq}\n"); fa.write(f">{g}\n{pr}\n")
print(f"   gravados: {sum(1 for _ in open('reserva_prot.faa') if _.startswith('>'))} genes")
PY
conda deactivate

echo "== 3. alinhando as proteinas =="
conda activate phylogeny 2>/dev/null || conda activate phylo
mafft --localpair --maxiterate 1000 --quiet reserva_prot.faa > reserva_prot_aln.faa
conda deactivate
conda activate analysis
python - <<'PY'
# retrotraducao: o alinhamento de proteina vira alinhamento de codons.
# Feito a mao porque nao ha pal2nal no servidor; a regra e simples -- cada
# residuo consome um codon, cada lacuna consome um tripleto de lacunas.
def ler(p):
    s, n, b = {}, None, []
    for ln in open(p):
        if ln.startswith(">"):
            if n: s[n] = "".join(b)
            n, b = ln[1:].split()[0], []
        else: b.append(ln.strip())
    if n: s[n] = "".join(b)
    return s
aln = ler("reserva_prot_aln.faa"); cds = ler("reserva_cds.fna")
out = {}
for g, pa in aln.items():
    nt, i, saida = cds[g], 0, []
    for r in pa:
        if r == "-": saida.append("---")
        else:
            saida.append(nt[i:i+3]); i += 3
    out[g] = "".join(saida)
L = {len(v) for v in out.values()}
assert len(L) == 1, f"comprimentos divergentes: {L}"
print(f"   alinhamento de codons: {len(out)} sequencias x {L.pop()//3} codons")
# PHYLIP sequencial, que e o que o yn00 le
with open("reserva_codon.phy", "w") as f:
    f.write(f" {len(out)} {len(next(iter(out.values())))}\n")
    for g, sq in out.items(): f.write(f"{g[:20]:<22s}{sq}\n")
PY
conda deactivate

echo "== 4. yn00 (Yang & Nielsen 2000) =="
cat > yn00.ctl <<'CTL'
      seqfile = reserva_codon.phy
      outfile = yn00_saida.txt
      verbose = 1
        icode = 0
    weighting = 0
   commonf3x4 = 0
CTL
conda activate kerson-paper
yn00 yn00.ctl 2>&1 | tail -3
conda deactivate
echo
echo "== pronto: ~/dnds/yn00_saida.txt =="
