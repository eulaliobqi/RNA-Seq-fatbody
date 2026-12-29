# -*- coding: utf-8 -*-
"""
30 - Pacote de submissao ao NCBI (BioProject / BioSample / SRA).

O editor exige deposito dos dados brutos e numero de acesso. Este script gera
as planilhas no formato do portal de submissao do NCBI, preenchidas com o que
esta CONFERIDO na fonte e com [PENDENTE] explicito no que so o autor sabe.

Nenhum valor plausivel e inventado. Em especial, o modelo do sequenciador nao
e afirmado: o prefixo do instrumento e registrado como evidencia e a escolha
fica para o autor confirmar com a Macrogen.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os, io, json, csv, gzip, sys

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SUB  = os.path.join(BASE, "submissao_SRA"); os.makedirs(SUB, exist_ok=True)
HD   = r"E:\Eulalio\RNA-Seq_A_gemmatalis_GORE3"
P = "[PENDENTE]"

est = json.load(io.open(os.path.join(BASE, "resultados",
                 "estatisticas_sequenciamento.json"), encoding="utf-8"))

# --- md5 reconferidos agora + os oficiais da Macrogen --------------------
md5_ofi = {"ID-18_1.fastq.gz": "a133dc776a704cc5360bc18c7be455b8",
           "ID-18_2.fastq.gz": "bba7e8e65a512ac2c35f7e9cc5c9975f"}
md5_cal = {}
f = os.path.join(BASE, "dados", "md5_ID18_limpo.txt")
if os.path.exists(f):
    for ln in io.open(f, encoding="utf-8", errors="ignore"):
        p = ln.split()
        if len(p) == 2 and p[1].strip("*").endswith(".gz"):
            md5_cal[p[1].strip("*")] = p[0]

print("CONFERENCIA DE INTEGRIDADE")
todos_ok = True
for k, v in md5_ofi.items():
    c = md5_cal.get(k)
    if c is None:
        print(f"  {k}: md5 ainda nao recalculado"); todos_ok = False
    elif c == v:
        print(f"  {k}: OK  recalculado agora == md5sum.txt da Macrogen")
    else:
        print(f"  {k}: DIVERGE  {c} != {v}"); todos_ok = False

# --- primeiro cabecalho, como evidencia do instrumento -------------------
cab = None
r1 = os.path.join(HD, "ID-18_1.fastq.gz")
if os.path.exists(r1):
    with gzip.open(r1, "rt") as fh: cab = fh.readline().strip()
inst = cab.split(":")[0].lstrip("@") if cab else "?"
corrida = cab.split(":")[1] if cab else "?"
flow = cab.split(":")[2] if cab else "?"
lane = cab.split(":")[3] if cab else "?"
print(f"\nEVIDENCIA DO CABECALHO\n  {cab}")
print(f"  instrumento={inst}  corrida={corrida}  flowcell={flow}  lane={lane}")

# ----------------------------------------------------- BioProject
bp = f"""BioProject — campos para o portal do NCBI
(https://submit.ncbi.nlm.nih.gov/subs/bioproject/)

Título
  Fat body transcriptome of fifth-instar Anticarsia gemmatalis larvae

Descrição pública
  Single-library RNA-seq characterisation of the larval fat body (with
  associated integument) of Anticarsia gemmatalis (Lepidoptera: Erebidae),
  the velvetbean caterpillar. The library was sequenced alongside a midgut
  protease-inhibitor experiment but lies outside that design: it has no
  biological replicate and no paired treatment, and is reported as a
  descriptive, within-library abundance profile. It provides the first
  transcriptional baseline for this organ in this species, including its
  storage-protein (hexamerin) repertoire and its endogenous protease
  inhibitor complement.

Tipo de dado      Transcriptome or Gene expression
Escopo            Monoisolate
Organismo         Anticarsia gemmatalis (taxid 100861)   <- CONFERIR o taxid no portal
Relevância        Agricultural
Publicação        {P} vincular após aceite (PMID/DOI)

Instituição       Universidade Federal de Viçosa, Viçosa, Minas Gerais, Brasil
Financiamento     {P} agência e número de processo
"""
io.open(os.path.join(SUB, "01_BioProject.txt"), "w", encoding="utf-8").write(bp)

# ----------------------------------------------------- BioSample (Invertebrate 1.0)
cols = ["sample_name","sample_title","organism","isolate","breed","host",
        "isolation_source","collection_date","geo_loc_name","tissue","age",
        "dev_stage","sex","lat_lon","description"]
vals = ["AgemFB_ID18",
        "Anticarsia gemmatalis larval fat body (with associated integument)",
        "Anticarsia gemmatalis",
        f"{P} identificação da colônia/linhagem",
        "not applicable","not applicable",
        f"{P} dieta e origem da colônia (ex.: colônia de laboratório, dieta artificial)",
        f"{P} data da coleta, formato AAAA-MM-DD",
        "Brazil: Vicosa, Minas Gerais",
        "fat body with associated integument",
        f"{P} idade dentro do 5o instar (horas ou dias apos a ecdise)",
        "fifth (final) larval instar",
        f"{P} sexo, ou 'not determined'",
        f"{P} latitude e longitude, ou 'not applicable' se colônia de laboratório",
        ("Fat body dissected from a single fifth-instar larva. The dissection did "
         "not separate the integument: cuticular protein transcripts account for "
         "2.04% of library TPM, so the sample is described throughout as fat body "
         "with associated integument.")]
with io.open(os.path.join(SUB, "02_BioSample.tsv"), "w", encoding="utf-8", newline="") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(cols); w.writerow(vals)

# ----------------------------------------------------- SRA metadata
scol = ["biosample_accession","library_ID","title","library_strategy",
        "library_source","library_selection","library_layout","platform",
        "instrument_model","design_description","filetype","filename",
        "filename2","md5_filename","md5_filename2"]
sval = [f"{P} sai após o BioSample ser aceito","ID-18",
        "RNA-seq of Anticarsia gemmatalis fat body, fifth larval instar",
        "RNA-Seq","TRANSCRIPTOMIC",
        f"{P} 'PolyA' ou 'cDNA' — depende do kit usado pela Macrogen",
        "paired","ILLUMINA",
        f"{P} confirmar com a Macrogen (cabeçalho {inst}, flowcell {flow})",
        ("Total RNA from the fat body of a single fifth-instar larva. "
         "Stranded paired-end library, 2x151 bp. Strandedness determined "
         "empirically as reverse (featureCounts -s 2; Salmon library type ISR, "
         "compatible fragment ratio 1.00). Sequenced by Macrogen."),
        "fastq","ID-18_1.fastq.gz","ID-18_2.fastq.gz",
        md5_ofi["ID-18_1.fastq.gz"], md5_ofi["ID-18_2.fastq.gz"]]
with io.open(os.path.join(SUB, "03_SRA_metadata.tsv"), "w", encoding="utf-8", newline="") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(scol); w.writerow(sval)

# ----------------------------------------------------- instruções
ins = f"""COMO DEPOSITAR — passo a passo

ARQUIVOS A ENVIAR (e só estes)
  {HD}\\ID-18_1.fastq.gz   md5 {md5_ofi['ID-18_1.fastq.gz']}
  {HD}\\ID-18_2.fastq.gz   md5 {md5_ofi['ID-18_2.fastq.gz']}

  ATENÇÃO — NÃO enviar os arquivos de
  E:\\Eulalio\\RNA-Seq_pupa_A_gemmatalis_GORE3\\18_*.fastq.gz
  Apesar do nome parecido, são da amostra 18 do experimento de PUPA
  (tratamento GORE3), não da ID-18 FatBody da larva. Provas: flowcell
  25HG5CLT4 lane 5, contra 23NNGLLT4 lane 4 desta; e aquela pasta contém
  as amostras 4, 6 e 11, que não existem no experimento da larva.

ORDEM
  1. BioProject  submit.ncbi.nlm.nih.gov/subs/bioproject/   -> 01_BioProject.txt
  2. BioSample   submit.ncbi.nlm.nih.gov/subs/biosample/    -> 02_BioSample.tsv
                 pacote "Invertebrate 1.0"
  3. SRA         submit.ncbi.nlm.nih.gov/subs/sra/          -> 03_SRA_metadata.tsv
                 enviar os 2 fastq.gz por Aspera ou FTP

O QUE FALTA PREENCHER ({P})
  - data de coleta e origem/linhagem da colônia
  - idade dentro do 5o ínstar
  - sexo (ou "not determined")
  - kit de preparo da biblioteca (define library_selection)
  - modelo do sequenciador — confirmar com a Macrogen
  - agência e número de processo do financiamento

DEPOIS
  Inserir o número de acesso em:
    - Declaração de disponibilidade de dados do manuscrito
    - Métodos, seção de sequenciamento
  Pode-se pedir ao NCBI que o acesso só se torne público na data da publicação.

NÚMEROS CONFERIDOS (vão para os Métodos)
  pares brutos ...................... {est['pares_brutos']:,}
  pares após filtragem .............. {est['pares_pos_filtragem']:,}  ({est['pct_retido_apos_filtragem']}%)
  leituras atribuídas a genes ....... {est['leituras_atribuidas_a_genes']:,}  ({est['pct_atribuido']}%)
  comprimento ....................... 2 x 151 pb
  genoma de referência .............. {est['genoma_referencia']}
""".replace(",", ".")
io.open(os.path.join(SUB, "00_INSTRUCOES.txt"), "w", encoding="utf-8").write(ins)

print(f"\n-> {SUB}")
for f in sorted(os.listdir(SUB)): print(f"   {f}")
if not todos_ok:
    print("\nAVISO: md5 ainda incompleto; rode de novo quando terminar.")
