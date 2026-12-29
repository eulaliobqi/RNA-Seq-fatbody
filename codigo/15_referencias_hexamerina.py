#!/usr/bin/env python
"""
15 - Monta o conjunto de sequencias para a filogenia das hexamerinas (B1).

Junta:
  (a) as 10 hexamerinas de A. gemmatalis (dominio Hemocyanin_N/M/C, sem as PPO)
  (b) hexamerinas NOMEADAS de outros lepidopteros, buscadas no NCBI Protein
  (c) uma hemocianina de artropode como grupo externo

Rationale (Burmester 2015, DOI 10.1016/j.ibmb.2014.11.009): a atribuicao de
classe dentro das hexamerinas de lepidoptero se faz por filogenia contra
sequencias nomeadas, complementada por composicao de aminoacidos. A composicao
ja foi feita em 10_sequencias_reserva.py; falta a arvore.

Saida: filogenia/hexamerinas.faa  (pronto para MAFFT + IQ-TREE no servidor)
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os, sys, time, json, urllib.request, urllib.parse
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DADOS, OUT = os.path.join(BASE, "dados"), os.path.join(BASE, "resultados")
FILO = os.path.join(BASE, "filogenia")
os.makedirs(FILO, exist_ok=True)
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def eutil(prog, params):
    for t in range(4):
        try:
            req = urllib.request.Request(
                EUTILS + prog, data=urllib.parse.urlencode(params).encode())
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.read().decode()
        except Exception as e:
            print(f"    tentativa {t+1}: {e}", file=sys.stderr)
            time.sleep(4 * (t + 1))
    return None


# ---- (a) as nossas -------------------------------------------------------
sup = pd.read_csv(os.path.join(OUT, "A9_superfamilia_hemocianina.csv"))
nossas = sup[sup.classe.str.startswith("hexamerina")]
faa_nosso = os.path.join(DADOS, "proteinas_selecionadas.faa")
seqs, cab, buf = {}, None, []
for ln in open(faa_nosso):
    if ln.startswith(">"):
        if cab:
            seqs[cab] = "".join(buf)
        cab, buf = ln[1:].strip(), []
    else:
        buf.append(ln.strip())
if cab:
    seqs[cab] = "".join(buf)
nosso_map = {h.split("|")[0]: s for h, s in seqs.items()}

# ---- (b) referencias nomeadas de outros lepidopteros ---------------------
# Consultas por especie + termo; so sequencias RefSeq/GenBank com nome proprio.
CONSULTAS = [
    ("Manduca sexta",        '"Manduca sexta"[Organism] AND (arylphorin[Title] OR hexamerin[Title] OR "storage protein"[Title])'),
    ("Bombyx mori",          '"Bombyx mori"[Organism] AND (arylphorin[Title] OR hexamerin[Title] OR "storage protein"[Title])'),
    ("Spodoptera exigua",    '"Spodoptera exigua"[Organism] AND (hexamerin[Title] OR "storage protein"[Title])'),
    ("Spodoptera frugiperda",'"Spodoptera frugiperda"[Organism] AND (arylphorin[Title] OR hexamerin[Title] OR "storage protein"[Title])'),
    ("Helicoverpa armigera", '"Helicoverpa armigera"[Organism] AND (arylphorin[Title] OR hexamerin[Title] OR "storage protein"[Title])'),
    ("Trichoplusia ni",      '"Trichoplusia ni"[Organism] AND ("juvenile hormone-suppressible"[Title] OR "juvenile hormone suppressible"[Title] OR arylphorin[Title] OR hexamerin[Title])'),
    # Os nomes BJHSP/AJHSP da nossa anotacao sao propagados pelo pipeline
    # automatico do NCBI a varios lepidopteros. Trazer esses ortologos
    # nomeados permite testar se os nossos genes de fato se agrupam com genes
    # que carregam o mesmo nome em outras especies.
    ("JHSP nomeadas",        'juvenile hormone suppressible protein'),
    ("Hyphantria cunea",     '"Hyphantria cunea"[Organism] AND ("storage protein"[Title] OR hexamerin[Title])'),
    ("Galleria mellonella",  '"Galleria mellonella"[Organism] AND (hexamerin[Title] OR "larval hemolymph protein"[Title] OR "storage protein"[Title])'),
    ("Corcyra cephalonica",  '"Corcyra cephalonica"[Organism] AND (hexamerin[Title] OR arylphorin[Title])'),
    ("GRUPO EXTERNO",        '"Limulus polyphemus"[Organism] AND hemocyanin[Title] AND subunit[Title]'),
]
MAX_POR_ESPECIE = 6
MAX_JHSP = 14

refs = {}
for especie, termo in CONSULTAS:
    lim = MAX_JHSP if especie == "JHSP nomeadas" else MAX_POR_ESPECIE
    txt = eutil("esearch.fcgi", {"db": "protein", "term": termo,
                                 "retmax": str(lim * 3),
                                 "retmode": "json"})
    ids = json.loads(txt)["esearchresult"].get("idlist", []) if txt else []
    if not ids:
        print(f"  {especie:24s} nenhuma sequencia")
        continue
    time.sleep(0.4)
    fa = eutil("efetch.fcgi", {"db": "protein", "id": ",".join(ids[:lim * 3]),
                               "rettype": "fasta", "retmode": "text"})
    n = 0
    for bloco in fa.split("\n>"):
        bloco = bloco.lstrip(">").strip()
        if not bloco:
            continue
        linhas = bloco.split("\n")
        titulo, seq = linhas[0], "".join(linhas[1:])
        # filtrar fragmentos e isoformas parciais
        if len(seq) < 450 or "partial" in titulo.lower():
            continue
        if "LOW QUALITY" in titulo:
            continue
        if "receptor" in titulo.lower():       # receptor nao e hexamerina
            continue
        bruto = titulo.split()[0]
        if "|" in bruto:                       # sp|P20613.2|NOME, pdb|4L37|A
            partes = [x for x in bruto.split("|") if x]
            acc = partes[1] if len(partes) > 1 else partes[0]
            extra = partes[2] if len(partes) > 2 else ""
        else:
            acc, extra = bruto, ""
        desc = " ".join(titulo.split()[1:]).split("[")[0].strip()
        if not desc:
            desc = extra or "sem_descricao"
        if bruto.startswith("pdb"):            # estruturas: cadeias redundantes
            continue
        if especie == "JHSP nomeadas":
            org = titulo.split("[")[-1].rstrip("]") if "[" in titulo else "?"
            esp = "_".join(org.split()[:2])
        else:
            esp = especie.replace(" ", "_")
        rot = f"{esp}|{acc}|{desc[:48].replace(' ', '_')}"
        if acc in {r.split("|")[1] for r in refs}:
            continue
        if rot not in refs:
            refs[rot] = seq
            n += 1
        if n >= lim:
            break
    print(f"  {especie:24s} {n} sequencias")
    time.sleep(0.4)

# ---- escrever ------------------------------------------------------------
saida = os.path.join(FILO, "hexamerinas.faa")
with open(saida, "w") as fh:
    for g in nossas.gene_id:
        if g in nosso_map:
            nome = nossas.set_index("gene_id").loc[g, "nome_refseq"]
            nome = (nome or "sem_nome").replace(" ", "_")[:48]
            fh.write(f">Anticarsia_gemmatalis|{g}|{nome}\n{nosso_map[g]}\n")
    for rot, seq in refs.items():
        fh.write(f">{rot}\n{seq}\n")

n_nosso = sum(1 for g in nossas.gene_id if g in nosso_map)
print(f"\nescrito {saida}")
print(f"  {n_nosso} sequencias de A. gemmatalis")
print(f"  {len(refs)} sequencias de referencia")
print(f"  {n_nosso + len(refs)} no total")
