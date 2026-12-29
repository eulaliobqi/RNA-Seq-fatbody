# -*- coding: utf-8 -*-
"""Leva a transcriptomica comparativa ao manuscrito: metodos 2.11, resultados
3.14 e Tabela 8, nos dois idiomas, gerados dos CSVs de resultados/comparativa/.

Os arquivos conteudo*.js usam quebras CRLF e guardam os acentos como sequencias
de escape \\uXXXX literais; por isso toda insercao vai com \\r\\n e o texto e
montado com escapes, nao com os caracteres.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import io, os, re, json, csv

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CMP  = os.path.join(BASE, "resultados", "comparativa")
MAN  = os.path.join(BASE, "manuscrito")

MAPEADO = {"Bombyx_mori": "87,70", "Helicoverpa_armigera": "90,89",
           "Spodoptera_frugiperda": "89,63", "Trichoplusia_ni": "76,31"}

cor = list(csv.DictReader(io.open(os.path.join(CMP, "G01_correlacao.csv"),
                                  encoding="utf-8")))
res = list(csv.DictReader(io.open(os.path.join(CMP, "G02_reserva_entre_especies.csv"),
                                  encoding="utf-8")))

def num(x, lang, casas=4):
    """1234.5 -> '1,234.5' (en) ou '1.234,5' (pt). Mantem as casas decimais para
    que rho e os limites do IC saiam com a mesma precisao em toda a coluna."""
    s = f"{float(x):,.{casas}f}"
    return s if lang == "en" else s.replace(",", "\x00").replace(".", ",").replace("\x00", ".")

def inteiro(x, lang):
    s = f"{int(x):,}"
    return s if lang == "en" else s.replace(",", ".")

# --------------------------------------------------------------- Tabela 8
def tabela8(lang):
    cab = (["Species", "SRA run", "Reads mapped (%)", "1:1 orthologues",
            "Spearman \u03c1", "95% CI", "p"] if lang == "en" else
           ["Esp\u00e9cie", "Corrida SRA", "Leituras mapeadas (%)",
            "Ort\u00f3logos 1:1", "\u03c1 de Spearman", "IC 95%", "p"])
    linhas = []
    for r in cor:
        e = r["especie"]
        m = MAPEADO[e] if lang == "pt" else MAPEADO[e].replace(",", ".")
        linhas.append([e.replace("_", " "), r["corrida"], m,
                       inteiro(r["n_1para1_com_TPM"], lang),
                       num(r["spearman_rho"], lang),
                       f'{num(r["ic95_inf"], lang)}\u2013{num(r["ic95_sup"], lang)}',
                       "< 10\u207b\u00b3\u2070\u2078"])
    cap = ("Comparative transcriptomics against public larval fat body libraries. "
           "Each library was quantified against the transcriptome of its own species, "
           "so no cross-species mapping bias is introduced; the comparison is made "
           "afterwards, through reciprocal-best-hit orthologues that are 1:1 in both "
           "directions. \u03c1 is Spearman's rank correlation between per-gene TPM in "
           "the Anticarsia gemmatalis fat body library and in each public library, over "
           "those 1:1 pairs. The confidence interval comes from resampling the GENES "
           "with replacement (2,000 resamples): the unit of replication is the gene, "
           "not the animal, and n = 1 library per species throughout. p is reported as "
           "a bound because the exact value underflows double precision. Spodoptera "
           "exigua was dropped: assembly GCA_902829305.4 carries no transcriptome."
           if lang == "en" else
           "Transcript\u00f4mica comparativa contra bibliotecas p\u00fablicas de corpo "
           "gorduroso larval. Cada biblioteca foi quantificada contra o transcriptoma "
           "da pr\u00f3pria esp\u00e9cie, de modo que nenhum vi\u00e9s de mapeamento "
           "entre esp\u00e9cies \u00e9 introduzido; a compara\u00e7\u00e3o vem depois, "
           "por ort\u00f3logos de melhor acerto rec\u00edproco que s\u00e3o 1:1 nos dois "
           "sentidos. \u03c1 \u00e9 a correla\u00e7\u00e3o de ranque de Spearman entre "
           "o TPM por gene na biblioteca de corpo gorduroso de Anticarsia gemmatalis e "
           "em cada biblioteca p\u00fablica, sobre esses pares 1:1. O intervalo de "
           "confian\u00e7a vem de reamostrar os GENES com reposi\u00e7\u00e3o (2.000 "
           "reamostragens): a unidade de replica\u00e7\u00e3o \u00e9 o gene, n\u00e3o o "
           "animal, e h\u00e1 n = 1 biblioteca por esp\u00e9cie. p \u00e9 dado como "
           "limite porque o valor exato ultrapassa a precis\u00e3o dupla. Spodoptera "
           "exigua foi descartada: a montagem GCA_902829305.4 n\u00e3o traz "
           "transcriptoma.")
    return cab, linhas, cap

# --------------------------------------------------------------- Tabela 9
def tabela9(lang):
    ESP = ["Bombyx_mori", "Helicoverpa_armigera", "Spodoptera_frugiperda",
           "Trichoplusia_ni"]
    por = {}
    for r in res:
        por.setdefault(r["gene_anticarsia"], {})[r["especie"]] = r
    # Genes de reserva que nao tem ortologo 1:1 em NENHUMA das quatro especies
    # nao aparecem em G02. Precisam de linha mesmo assim: a ausencia e o
    # resultado, nao uma falha de recuperacao.
    import pandas as pd
    ag = pd.read_csv(os.path.join(BASE, "resultados",
                                  "tpm_todas_bibliotecas.csv"), index_col=0)["ID-18"]
    pos = ag.rank(ascending=False, method="min").astype(int)
    # Derivada do dominio Pfam, nunca digitada: a lista digitada trouxe
    # LOC142979903 (uma SERPINA, PF00079) no lugar de LOC142979613.
    _pf = pd.read_csv(os.path.join(BASE, "dados", "gene_to_pfam.csv"))
    _U  = _pf.pfam_id.astype(str).str.upper()
    _s  = set()
    for _d in ["HEMOCYANIN_N", "HEMOCYANIN_M", "HEMOCYANIN_C",
               "PF03723", "PF03722", "PF00372"]:
        _s |= set(_pf[_U == _d].gene_id)
    RESERVA = sorted({re.sub(r"^gene-", "", g) for g in _s
                      if g in ag.index and not re.match(r"gene-PPO\d+", g)})
    assert len(RESERVA) == 10, f"esperava 10 de reserva, achei {len(RESERVA)}"
    for g in RESERVA:
        if g not in por:
            k = f"gene-{g}"
            if k in ag.index:
                por[g] = {"_so_tpm": {"TPM_anticarsia": float(ag[k]),
                                      "pos_na_biblioteca_AG": int(pos[k])}}
    ordem = sorted(por, key=lambda g: int(
        next(iter(por[g].values()))["pos_na_biblioteca_AG"]))
    cab = ([ "Gene", "TPM", "Rank in library"] + [e.replace("_", " ") for e in ESP]
           if lang == "en" else
           ["Gene", "TPM", "Posi\u00e7\u00e3o na biblioteca"]
           + [e.replace("_", " ") for e in ESP])
    linhas = []
    for g in ordem:
        qq = next(iter(por[g].values()))
        ln = [g, inteiro(round(float(qq["TPM_anticarsia"])), lang),
              inteiro(qq["pos_na_biblioteca_AG"], lang)]
        for e in ESP:
            ln.append(inteiro(por[g][e]["pos_entre_1para1_outro"], lang)
                      if e in por[g] else "\u2014")
        linhas.append(ln)
    cap = ("Where each storage-protein gene's orthologue ranks in the other species. "
           "TPM and rank in library are for the Anticarsia gemmatalis fat body library "
           "(15,773 genes). The four right-hand columns give the orthologue's rank "
           "among that species' 1:1 pairs (10,682\u201311,389 genes), which is not a "
           "rank in that library either; ranks are comparable across columns only as "
           "positions within comparable sets. An em dash means the gene has no 1:1 "
           "orthologue in that species, which is the expected outcome for a recent "
           "paralogue and is itself informative: LOC142976188, 99.55% identical to "
           "LOC142976192, is absent from all four."
           if lang == "en" else
           "Onde cai o ort\u00f3logo de cada gene de prote\u00edna de reserva nas "
           "outras esp\u00e9cies. O TPM e a posi\u00e7\u00e3o na biblioteca s\u00e3o da "
           "biblioteca de corpo gorduroso de Anticarsia gemmatalis (15.773 genes). As "
           "quatro colunas \u00e0 direita d\u00e3o a posi\u00e7\u00e3o do ort\u00f3logo "
           "entre os pares 1:1 daquela esp\u00e9cie (10.682\u201311.389 genes), que "
           "tamb\u00e9m n\u00e3o \u00e9 posi\u00e7\u00e3o naquela biblioteca; as "
           "posi\u00e7\u00f5es s\u00f3 se comparam entre colunas como lugares dentro de "
           "conjuntos compar\u00e1veis. O travess\u00e3o indica que o gene n\u00e3o tem "
           "ort\u00f3logo 1:1 naquela esp\u00e9cie, o que \u00e9 o esperado para um "
           "par\u00e1logo recente e \u00e9 informativo em si: LOC142976188, 99,55% "
           "id\u00eantico a LOC142976192, falta nas quatro.")
    return cab, linhas, cap

def esc(x):
    """texto -> literal JS com acentos como \\uXXXX, como no resto do arquivo"""
    return json.dumps(x, ensure_ascii=True)

def insere_tabelas(arq, lang):
    if not os.path.exists(arq):            # clone publico sem manuscrito/
        print(f"  {os.path.basename(arq)}: ausente, pulado"); return
    s = io.open(arq, encoding="utf-8", newline="").read()
    if '"Table 8."' in s or '"Tabela 8."' in s:
        print(f"  {os.path.basename(arq)}: Tabelas 8 e 9 ja presentes, pulado"); return
    rot = "Table" if lang == "en" else "Tabela"
    blocos = []
    for n, (cab, linhas, cap) in [(8, tabela8(lang)), (9, tabela9(lang))]:
        blocos.append("{n:%s,\r\n cap:%s,\r\n head:%s,\r\n rows:%s}" % (
            esc(f"{rot} {n}."), esc(cap), esc(cab), esc(linhas)))
    m = re.search(r"tables:\s*\[", s); i = m.end(); niv = 1; j = i
    while niv:
        if s[j] == "[": niv += 1
        elif s[j] == "]": niv -= 1
        j += 1
    s = s[:j-1] + ",\r\n" + ",\r\n".join(blocos) + "\r\n" + s[j-1:]
    io.open(arq, "w", encoding="utf-8", newline="").write(s)
    print(f"  {os.path.basename(arq)}: Tabelas 8 e 9 inseridas")

for arq, lang in [("conteudo4.js", "en"), ("conteudo_pt4.js", "pt")]:
    insere_tabelas(os.path.join(MAN, arq), lang)
print("\nTabelas 8 e 9 saem de resultados/comparativa/, nao de valores digitados")
