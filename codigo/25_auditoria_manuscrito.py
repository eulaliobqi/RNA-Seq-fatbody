#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
25 - Auditoria do manuscrito: confere cada numero contra os CSVs e verifica
que nenhum resultado de intestino medio sobrou no texto.

Sai com codigo 1 se qualquer verificacao falhar.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os, io, json, re, sys
import pandas as pd, numpy as np, docx

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, "resultados"); SAI = os.path.join(OUT, "somente_CG")
DOC = os.path.join(BASE, "manuscrito",
                   "Santos_et_al_Anticarsia_fat_body_transcriptome.docx")

d = docx.Document(DOC)
texto = "\n".join(p.text for p in d.paragraphs)
for t in d.tables:
    for r in t.rows:
        texto += "\n" + " | ".join(c.text for c in r.cells)

tpm = pd.read_csv(os.path.join(OUT, "tpm_todas_bibliotecas.csv"), index_col=0)["ID-18"]
TOT = tpm.sum(); rank = tpm.rank(ascending=False, method="min").astype(int)
G = json.load(open(os.path.join(SAI, "perfil_geral.json")))
comp = pd.read_csv(os.path.join(SAI, "composicao.csv")).set_index("grupo")
ini = pd.read_csv(os.path.join(SAI, "inibidores.csv")).set_index("grupo")
pro = pd.read_csv(os.path.join(SAI, "proteases.csv")).set_index("grupo")
atr = pd.read_csv(os.path.join(OUT, "A20_atribuicao_hexamerinas.csv"))

ok = fail = 0
def conf(rotulo, agulha, esperado=None):
    """agulha: string que precisa estar no texto. esperado: valor de referencia."""
    global ok, fail
    pres = agulha in texto
    if pres:
        ok += 1; print(f"  OK   {rotulo:52s} '{agulha}'")
    else:
        fail += 1; print(f"  FALHA {rotulo:51s} '{agulha}' NAO ESTA NO TEXTO"
                         + (f" (CSV diz {esperado})" if esperado is not None else ""))
    return pres

def exige(cond, rotulo, motivo=""):
    """verificacao logica, sem procurar string no texto"""
    global ok, fail
    if cond: ok += 1; print(f"  OK   {rotulo}")
    else:    fail += 1; print(f"  FALHA {rotulo}" + (f" -- {motivo}" if motivo else ""))
    return bool(cond)

print("=" * 86)
print("1. PERFIL GERAL DA BIBLIOTECA")
print("=" * 86)
conf("genes anotados", f"{G['genes_anotados']:,}".replace(",", ","), G['genes_anotados'])
conf("genes detectados", f"{G['detectados']:,}", G['detectados'])
conf("genes TPM>1", f"{G['TPM_maior_1']:,}", G['TPM_maior_1'])
conf("genes TPM>5", f"{G['TPM_maior_5']:,}", G['TPM_maior_5'])
conf("top10 %", f"{G['top10_pct']:.2f}%", G['top10_pct'])
conf("top50 %", f"{G['top50_pct']:.2f}%", G['top50_pct'])
conf("top100 %", f"{G['top100_pct']:.2f}%", G['top100_pct'])
conf("genes p/ 50% do TPM", str(G['genes_50pct']), G['genes_50pct'])
conf("genes p/ 90% do TPM", str(G['genes_90pct']), G['genes_90pct'])
conf("Gini", f"{G['gini']:.4f}", G['gini'])
conf("Shannon", f"{G['shannon_H']:.3f}", G['shannon_H'])
conf("genes efetivos", str(G['genes_efetivos']), G['genes_efetivos'])

print("\n" + "=" * 86)
print("2. COMPOSICAO FUNCIONAL")
print("=" * 86)
for g, lab in [("proteína ribossomal","ribossomal"),
               ("proteína de reserva (hexamerina)","reserva"),
               ("proteína cuticular (integumento)","cuticular"),
               ("músculo da parede corporal","musculo"),
               ("protease de tipo digestivo","digestiva")]:
    r = comp.loc[g]
    # o texto usa 2 casas nas fracoes grandes e 3 na digestiva (0,113%)
    casas = 3 if r.pct_da_biblioteca < 1 else 2
    conf(f"{lab}: %", f"{r.pct_da_biblioteca:.{casas}f}%", r.pct_da_biblioteca)
    conf(f"{lab}: n genes", str(int(r.n_genes)), int(r.n_genes))

print("\n" + "=" * 86)
print("3. PROTEINAS DE RESERVA")
print("=" * 86)
conf("TPM total da reserva", f"{atr.TPM.sum():,.0f}".replace(",", ","), atr.TPM.sum())
for _, r in atr.head(6).iterrows():
    conf(f"{r.gene_id[-9:]} TPM", f"{r.TPM:,.0f}".replace(",", ","), r.TPM)
    conf(f"{r.gene_id[-9:]} aromaticos", f"{r.aromaticos_pct:.2f}", r.aromaticos_pct)
    conf(f"{r.gene_id[-9:]} Met", f"{r.Met_pct:.2f}", r.Met_pct)
met = atr[atr.classe_por_composicao.str.contains("Met")].TPM.sum()
ary = atr[atr.classe_por_composicao.str.contains("arilforina")].TPM.sum()
conf("Met-rich somados", f"{met:,.0f}".replace(",", ","), met)
conf("arilforinas somadas", f"{ary:.0f}", ary)
conf("razao Met/arilforina", f"{met/ary:.0f}-fold", round(met/ary))

print("\n" + "=" * 86)
print("4. INIBIDORES E PROTEASES")
print("=" * 86)
# A partir de 28/12/2026 toda contagem de familia sai de FAMILIAS_CANONICAS.csv
# (codigo/34). Os CSV de somente_CG guardam definicoes antigas e nao servem
# mais de referencia: era exatamente essa duplicidade que produzia divergencia.
CAN = pd.read_csv(os.path.join(OUT, "FAMILIAS_CANONICAS.csv")).set_index("familia")
RESU = json.load(io.open(os.path.join(OUT, "FAMILIAS_resumo.json"), encoding="utf-8"))
for chave, lab in [("inibidor: serpina","serpina"), ("inibidor: TIL","TIL"),
                   ("inibidor: Kazal","Kazal"), ("inibidor: pró-domínio I29","I29"),
                   ("lisozima","lisozima"),
                   ("peptídeo antimicrobiano clássico","AMP")]:
    r = CAN.loc[chave]
    conf(f"inib {lab}: n", str(int(r.n_genes)), int(r.n_genes))
    conf(f"inib {lab}: TPM", f"{r.TPM:,.0f}", r.TPM)
conf("inibidores: total de genes únicos", str(RESU["inibidores_genes_unicos"]),
     RESU["inibidores_genes_unicos"])
conf("inibidores: % da biblioteca", f"{RESU['inibidores_pct']:.3f}",
     RESU["inibidores_pct"])
dig = pd.read_csv(os.path.join(SAI, "proteases_digestivas.csv"), index_col=0)
conf("digestivas: n genes", str(len(dig)), len(dig))
conf("digestivas: TPM", f"{dig.TPM.sum():,.0f}".replace(",", ","), dig.TPM.sum())
conf("digestivas: %", f"{100*dig.TPM.sum()/TOT:.3f}%", round(100*dig.TPM.sum()/TOT,3))
conf("digestivas: melhor rank", str(int(dig.posicao_no_ranking.min())),
     int(dig.posicao_no_ranking.min()))

# --- guardas de regressao acrescentados em 29/12/2026 ----------------------
# 1. O conjunto "protease digestiva" e o unico definido por NOME RefSeq. Onze
#    antiquimotripsinas (serpinas, PF00079) entravam por "chymotrypsin" sem
#    dizer "inhibitor", inflando a bateria em 371 TPM e pondo uma serpina na
#    posicao 363 como a "protease digestiva mais abundante". Nenhum gene desse
#    conjunto pode carregar dominio de serpina.
_pf = pd.read_csv(os.path.join(BASE, "dados", "gene_to_pfam.csv"))
_serp = set(_pf[_pf.pfam_id.astype(str).str.upper().isin(["PF00079", "SERPIN"])].gene_id)
_intru = sorted(set(dig.index) & _serp)
exige(not _intru, "nenhuma serpina no conjunto 'protease digestiva'",
   f"{len(_intru)} serpina(s) dentro do conjunto: {_intru[:4]}")
# 2. Os dois conjuntos nao podem divergir: 23 e 34 definem a mesma familia.
exige(int(CAN.loc["protease de tipo digestivo"].n_genes) == len(dig),
   "23 e 34 concordam no n de proteases digestivas",
   f"34 diz {int(CAN.loc['protease de tipo digestivo'].n_genes)}, 23 diz {len(dig)}")
# 3. O numero de vias KEGG do texto tem de sair do E03_resumo.json, nao de uma
#    contagem anterior a exclusao dos mapas de doenca humana (eram 79 antes).
_kg = json.load(io.open(os.path.join(OUT, "kegg", "E03_resumo.json"), encoding="utf-8"))
conf("KEGG: vias por permutacao", str(_kg["gsea_sig"]), _kg["gsea_sig"])
conf("KEGG: vias por sobre-representacao", str(_kg["ora_sig"]), _kg["ora_sig"])
conf("KEGG: vias nos dois testes", str(_kg["ambos"]), _kg["ambos"])
# 4. A contagem de sorteios do teste de permutacao e men, nao men+1: o +1 do
#    numerador de p e a propria observacao somada ao nulo.
_c7 = json.load(io.open(os.path.join(BASE, "dados", "teste_cluster7.json"), encoding="utf-8"))
_men = round(_c7["p"] * (_c7["n_perm"] + 1)) - 1
conf("sorteios tao compactos quanto o observado", f"{_men} of {_c7['n_perm']:,}", _men)
for chave, lab in [("protease tipo tripsina (todas)","tripsina"),
                   ("serino-protease com domínio CLIP","CLIP"),
                   ("peptidase C1 (catepsina)","catepsina"),
                   ("carboxipeptidase M14","carboxipeptidase")]:
    r = CAN.loc[chave]
    conf(f"{lab}: n", str(int(r.n_genes)), int(r.n_genes))
    conf(f"{lab}: TPM", f"{r.TPM:,.0f}", r.TPM)

print("\n" + "=" * 86)
print("5. AUSENCIA DE RESULTADOS DE INTESTINO MEDIO")
print("=" * 86)
# O que precisa estar AUSENTE nao e a palavra "midgut" -- o intestino medio e
# o contexto publicado que justifica o trabalho, e citado como tal na Introducao
# e na Discussao. O que precisa estar ausente sao RESULTADOS NOSSOS de intestino:
# valores das 12 bibliotecas, razoes entre tecidos, e qualquer afirmacao de
# especificidade ou enriquecimento que exija a comparacao que o desenho nao tem.
PROIBIDO = [
    (r"fat body\s*/\s*midgut",            "razão entre tecidos"),
    (r"\d+\s*(-|\s)?fold\s+(higher|lower|more|less)\s+than.{0,30}midgut", "razão explícita"),
    (r"(times|fold)\s+(the\s+)?midgut",   "razão explícita"),
    (r"midgut (library|libraries)",        "nossas bibliotecas de intestino"),
    (r"(12|twelve)\s+(midgut\s+)?librar", "as 12 bibliotecas"),
    (r"compared (with|to) the midgut",     "comparação entre tecidos"),
    (r"midgut (TPM|mean|median|value)",    "valores de intestino"),
    (r"\bID-(?!18)\d+\b",                 "outra biblioteca nomeada"),
    (r"(is|are|was|were)\s+(significantly\s+)?(enriched|over-?expressed|up-?regulated)\s+in\s+the\s+fat\s+body", "alegação de enriquecimento"),
    (r"fat-body-(specific|enriched)(?!\.| ?Such| or)", "alegação de especificidade"),
    # Um p-valor NAO e proibido por si: o trabalho tem testes de permutacao e
    # de Fisher sobre conjuntos de genes, em que a unidade de replicacao e o
    # gene. O que continua proibido e p-valor de EXPRESSAO DIFERENCIAL, que
    # exigiria replicacao biologica inexistente.
    (r"\bpadj\b|log2\s*fold|\bDESeq|\bedgeR\b", "estatística de expressão diferencial"),
    # "differentially expressed" aparece legitimamente ao descrever o estudo
    # PUBLICADO de intestino medio, que e o contexto do trabalho. So e problema
    # se a frase for sobre a NOSSA biblioteca.
    (r"(differentially expressed|significantly (up|down)-?regulated)(?![^.]*\((?:[A-Z]|de |da |dos ))"
     r"(?![^.]*\b(has been|have been|was|were) (described|reported|shown|documented))",
     "expressão diferencial"),
    (r"p\s*[<=][^.]{0,40}\b(higher|lower|greater|increase|decrease)\s+(in|than)",
     "p-valor ligado a comparação de abundância"),
]
achados = []
for rx, motivo in PROIBIDO:
    for m in re.finditer(rx, texto, re.I):
        ctx = texto[max(0,m.start()-70):m.end()+70].replace("\n"," ")
        achados.append((motivo, m.group(0), ctx))
if achados:
    print(f"  {len(achados)} ocorrencia(s) PROIBIDA(S):")
    for motivo, g, ctx in achados[:12]:
        print(f"    [{motivo}] '{g}'")
        print(f"       ...{ctx}...")
    fail += len(achados)
else:
    ok += 1
    print("  OK   nenhum resultado proprio de intestino medio, nenhuma razao entre")
    print("       tecidos, nenhuma alegacao de enriquecimento ou especificidade e")
    print("       nenhuma estatistica de expressao diferencial no manuscrito.")
    n_mid = len(re.findall(r"midgut", texto, re.I))
    print(f"\n  ('midgut' aparece {n_mid}x, todas como contexto da literatura")
    print("   publicada ou na ressalva explicita de que a comparacao nao foi feita)")

print("\n" + "=" * 86)
print("6. MARCADORES DE PENDENCIA DECLARADOS")
print("=" * 86)
pend = re.findall(r"⚠️?\s*\[?PENDING[^\]]*\]?", texto)
outros = texto.count("⚠")
print(f"  {len(pend)} marcadores [PENDING] explicitos; {outros} marcadores ⚠ no total")
for p in pend: print(f"    - {p[:96]}")

# ---- transcriptomica comparativa (conferida contra G01/G02) ----------------
print("\n" + "=" * 86)
print("H. TRANSCRIPTOMICA COMPARATIVA")
print("=" * 86)
import csv as _csv
_cmp = os.path.join(BASE, "resultados", "comparativa")
if os.path.isdir(_cmp):
    _cor = list(_csv.DictReader(io.open(os.path.join(_cmp, "G01_correlacao.csv"),
                                        encoding="utf-8")))
    for _r in _cor:
        _e = _r["especie"].replace("_", " ")
        for _c, _rot in [("spearman_rho", "rho"), ("ic95_inf", "IC inf"),
                         ("ic95_sup", "IC sup")]:
            _v = f'{float(_r[_c]):.3f}'
            if _v in texto: ok += 1; print(f"  OK   {_e} {_rot} = {_v}")
            else: fail += 1; print(f"  FALHA {_e} {_rot} = {_v} nao esta no texto")
        _n = f'{int(_r["n_1para1_com_TPM"]):,}'
        if _n in texto: ok += 1; print(f"  OK   {_e} 1:1 = {_n}")
        else: fail += 1; print(f"  FALHA {_e} 1:1 = {_n} nao esta no texto")
    # a ressalva do parologo recente tem de estar declarada
    for _frase, _q in [("1:1", "ortologia 1:1"),
                       ("LOC142976188", "o gene sem parceiro 1:1"),
                       ("provisional", "as correspondencias como provisorias")]:
        if _frase in texto: ok += 1; print(f"  OK   declara {_q}")
        else: fail += 1; print(f"  FALHA nao declara {_q}")
    # Todo gene apresentado como proteina de reserva TEM de carregar dominio de
    # hemocianina. Esta checagem existe porque uma lista digitada a mao colocou
    # LOC142979903 -- uma serpina (PF00079) -- entre as dez proteinas de reserva,
    # e o erro so apareceu quando o seu "ortologo" em B. mori saiu como serpin-9.
    _pf = pd.read_csv(os.path.join(BASE, "dados", "gene_to_pfam.csv"))
    _U  = _pf.pfam_id.astype(str).str.upper()
    _hem = set()
    for _d in ["HEMOCYANIN_N", "HEMOCYANIN_M", "HEMOCYANIN_C",
               "PF03723", "PF03722", "PF00372"]:
        _hem |= set(_pf[_U == _d].gene_id)
    _g2 = list(_csv.DictReader(io.open(os.path.join(_cmp,
               "G02_reserva_entre_especies.csv"), encoding="utf-8")))
    _nomes = sorted({r["gene_anticarsia"] for r in _g2})
    _maus = [g for g in _nomes if f"gene-{g}" not in _hem]
    if _maus:
        fail += 1
        print(f"  FALHA sem dominio de hemocianina, logo NAO sao de reserva: {_maus}")
        for _m in _maus:
            _d = sorted(_pf[_pf.gene_id == f"gene-{_m}"].pfam_id.unique())
            print(f"        {_m} tem: {_d}")
    else:
        ok += 1
        print(f"  OK   os {len(_nomes)} genes da Tabela 9 carregam dominio de hemocianina")

    # e proibido chamar isso de expressao diferencial entre especies
    for _rx in [r"differentially expressed between species",
                r"upregulated in Anticarsia", r"downregulated in Anticarsia"]:
        if re.search(_rx, texto, re.I):
            fail += 1; print(f"  FALHA texto sugere expressao diferencial: {_rx}")
        else: ok += 1
else:
    print("  (resultados/comparativa/ ausente, secao pulada)")

# ---- dN/dS entre os parologos (conferido contra H01/H02) -------------------
print("\n" + "=" * 86)
print("I. dN/dS ENTRE OS PAROLOGOS DE RESERVA")
print("=" * 86)
_dn = os.path.join(BASE, "resultados", "dnds")
if os.path.isdir(_dn):
    _pares = list(_csv.DictReader(io.open(os.path.join(_dn, "H01_dnds_pares.csv"),
                                          encoding="utf-8")))
    _rj = json.load(io.open(os.path.join(_dn, "H02_resumo.json"), encoding="utf-8"))
    _uso = [p for p in _pares if str(p["dS_saturado"]).lower() == "false"]

    # 1. CSV e JSON tem de concordar entre si antes de qualquer coisa
    if len(_uso) == _rj["n_utilizaveis"] and len(_pares) == _rj["n_pares"]:
        ok += 1; print(f"  OK   CSV e JSON concordam: {len(_uso)} de {len(_pares)} pares")
    else:
        fail += 1
        print(f"  FALHA CSV diz {len(_uso)}/{len(_pares)}, JSON diz "
              f"{_rj['n_utilizaveis']}/{_rj['n_pares']}")

    # "ainda nao incorporado" e "o texto contradiz os dados" sao coisas
    # diferentes e nao podem virar a mesma falha. Se NENHUM valor de dN/dS
    # aparece no texto, a analise simplesmente ainda nao entrou no manuscrito:
    # isso e pendencia declarada, nao erro. Se ALGUM aparece, entao o texto
    # afirma o resultado, e dai todos os valores sao conferidos sem indulgencia.
    _marcas = [f'{float(p["omega"]):.4f}' for p in _uso] + \
              [f'{_rj[c]:.4f}' for c in ("omega_min", "omega_max", "omega_mediano")]
    _no_texto = [m for m in _marcas if m in texto]

    if not _no_texto:
        print("  PENDENTE o dN/dS esta calculado em resultados/dnds/ mas ainda nao")
        print("           aparece no texto. Rode codigo/40_dnds_manuscrito.py para")
        print("           inserir os paragrafos de 2.8 e 3.13 e a Tabela 10; esta")
        print("           secao passa a conferir cada numero depois disso.")
        _incorporado = False
    else:
        _incorporado = True
        # 2. todo omega utilizavel tem de bater com o CSV
        for _p in sorted(_uso, key=lambda x: float(x["omega"])):
            _w = f'{float(_p["omega"]):.4f}'
            _par = f'{_p["gene_a"]}/{_p["gene_b"]}'
            if _w in texto: ok += 1; print(f"  OK   omega {_w} ({_par}) confere")
            else: fail += 1; print(f"  FALHA omega {_w} ({_par}) nao esta no texto")

        # 3. os extremos e a mediana, que o texto afirma em palavras
        for _c, _rot in [("omega_min", "omega minimo"), ("omega_max", "omega maximo"),
                         ("omega_mediano", "omega mediano")]:
            _v = f'{_rj[_c]:.4f}'
            if _v in texto: ok += 1; print(f"  OK   {_rot} = {_v}")
            else: fail += 1; print(f"  FALHA {_rot} = {_v} nao esta no texto")

    # 4. a afirmacao central -- selecao purificadora -- so vale se todos < 1.
    #    Se algum omega passar de 1 e o texto continuar dizendo "purifying",
    #    isso e uma contradicao, e e exatamente o que esta checagem pega.
    _todos_abaixo = all(float(p["omega"]) < 1 for p in _uso)
    _diz_purificadora = bool(re.search(
        r"purifying selection|sele\u00e7\u00e3o purificadora", texto, re.I))
    if _todos_abaixo == _rj["todos_abaixo_de_1"]:
        ok += 1; print(f"  OK   todos os omega utilizaveis < 1: {_todos_abaixo}")
    else:
        fail += 1; print("  FALHA CSV e JSON discordam sobre omega < 1")
    if _diz_purificadora and not _todos_abaixo:
        fail += 1; print("  FALHA texto afirma selecao purificadora mas ha omega >= 1")
    elif _diz_purificadora:
        ok += 1; print("  OK   a afirmacao de selecao purificadora e sustentada")

    # 5. o criterio de exclusao TEM de estar declarado: sem ele, mostrar so 5 de
    #    45 pares seria escolher os pares que convem. So exigivel depois que a
    #    analise entra no texto.
    if _incorporado:
        for _frase, _q in [("dS < 1", "o limiar de dS"),
                           ("saturated", "a saturacao dos sitios sinonimos"),
                           ("45", "o total de pares examinados")]:
            if _frase in texto: ok += 1; print(f"  OK   declara {_q}")
            else: fail += 1; print(f"  FALHA nao declara {_q}")

    # 6. e proibido ler isto como selecao positiva ou neofuncionalizacao
    for _rx in [r"positive selection on (the )?(young|recent|new) (copies|duplicates)",
                r"neofunctionali[sz]ation of the (young|recent) (copies|duplicates)",
                r"\bomega\s*>\s*1\b"]:
        if re.search(_rx, texto, re.I):
            fail += 1; print(f"  FALHA texto sugere selecao positiva: {_rx}")
        else: ok += 1
else:
    print("  (resultados/dnds/ ausente, secao pulada)")

# ---- J. REFERENCIAS: lista unica, toda citada, toda citacao com entrada ----
# Acrescentado em 29/12/2026. Motivo: a lista vinha em DOIS blocos alfabeticos
# (19 biologicas, depois 13 de ferramenta), 12 entradas nunca eram citadas no
# corpo, e "Yang and Nielsen (2000)" era citada SEM entrada na lista. Nenhuma
# revista Elsevier aceita qualquer das tres coisas, e nenhuma das 117
# verificacoes anteriores olhava para isso.
print("\n" + "=" * 86)
print("J. REFERENCIAS")
print("=" * 86)

import unicodedata as _ud
_paras = [p.text.strip() for p in d.paragraphs]
try:
    _i = _paras.index("References"); _j = _paras.index("Figure captions")
    _refs = [r for r in _paras[_i + 1:_j] if len(r) > 40]
except ValueError:
    _refs = []

if not _refs:
    fail += 1; print("  FALHA nao achei o bloco de referencias no documento")
else:
    exige(len(_refs) >= 30, f"a lista tem {len(_refs)} entradas")

    def _chave(r):
        return "".join(c for c in _ud.normalize("NFD", r)
                       if _ud.category(c) != "Mn").lower()
    _ordenada = sorted(_refs, key=_chave)
    exige(_refs == _ordenada,
          "lista em UMA unica sequencia alfabetica",
          "ha mais de um bloco alfabetico, ou uma entrada fora de ordem: "
          + next((f"'{a[:28]}' antes de '{b[:28]}'"
                  for a, b in zip(_refs, _refs[1:]) if _chave(a) > _chave(b)), ""))

    # corpo = tudo antes do titulo 'References'
    _corpo = "\n".join(_paras[:_i])
    _naocit = []
    for _r in _refs:
        _m = re.match(r"((?:de |van |von )?[A-Z][\w\u00c0-\u024f'\u2010\u2011-]+)", _r)
        _sob = re.sub(r"^(?:de|van|von) ", "", _m.group(1)) if _m else _r[:12]
        _an = re.search(r",\s*(\d{4})[a-z]?\.", _r)
        _ano = _an.group(1) if _an else "????"
        _rx = _sob.replace("\u2010", ".").replace("\u2011", ".") + r"[^)\n]{0,40}?" + _ano
        if not re.search(_rx, _corpo):
            _naocit.append(f"{_sob} {_ano}")
    exige(not _naocit, f"toda entrada da lista e citada no corpo ({len(_refs)} entradas)",
          "nunca citadas: " + ", ".join(_naocit))

    # e o inverso: citacao autor-ano no corpo sem entrada na lista
    _lista = " || ".join(_refs)
    _sementrada, _ja = [], set()
    for _m in re.finditer(r"([A-Z][\w\u00c0-\u024f'\u2010\u2011-]+"
                          r"(?:\s+(?:and|&)\s+[A-Z][\w\u00c0-\u024f'-]+|\s+et\s+al\.)?)"
                          r"[,\s]*\(?(\d{4})[a-z]?\)?", _corpo):
        _c = f"{_m.group(1)} {_m.group(2)}"
        if not (1960 <= int(_m.group(2)) <= 2027) or _c in _ja: continue
        _ja.add(_c)
        _sob = re.split(r"\s+(?:and|&|et)\s+", _m.group(1))[0].split(" ")[0]
        if not re.search(_sob.replace("\u2010", ".").replace("\u2011", ".")
                         + r"[^|]{0,400}?" + _m.group(2), _lista):
            _sementrada.append(_c)
    exige(not _sementrada, "toda citacao do corpo tem entrada na lista",
          "citadas sem entrada: " + ", ".join(_sementrada))

print("\n" + "=" * 86)
print("K. FIGURAS")
print("=" * 86)
# As figuras ja carregaram numeros que o texto tinha corrigido (n = 181
# inibidores na Figura 2; 0,11% e posicao 363 na Figura 5C). Nada volta a
# ser digitado a mao: o que a legenda afirma e conferido contra os CSV.
import glob as _glob
_FG = pd.read_csv(os.path.join(OUT, "FAMILIAS_GENES.csv"))
_tri = _FG[_FG.familia == "protease tipo tripsina (todas)"]
exige(len(_tri) == 321, "Figura 5B: 321 genes com dominio de tripsina",
      f"sao {len(_tri)}")
exige(int((_tri.TPM > 0).sum()) == 116,
      "Figura 5B: 116 desses genes detectados", f"sao {int((_tri.TPM>0).sum())}")
_top3 = 100 * _tri.TPM.sort_values(ascending=False).head(3).sum() / _tri.TPM.sum()
exige(abs(_top3 - 57.5) < 0.1, "Figura 5B: os tres maiores dao 57,5% da familia",
      f"dao {_top3:.1f}%")
_res = json.load(io.open(os.path.join(OUT, "FAMILIAS_resumo.json"), encoding="utf-8"))
exige(int(_res["inibidores_genes_unicos"]) == 187,
      "Figura 2: 187 genes inibidores unicos", f"sao {_res['inibidores_genes_unicos']}")
# suporte da Figura 4: o intervalo citado sai dos nos que atribuem a classe
from Bio import Phylo as _Ph
_a = _Ph.read(os.path.join(BASE, "filogenia", "hexamerinas_ml.treefile"), "newick")
_ex = [c for c in _a.get_terminals() if c.name.startswith("GRUPO_EXTERNO")]
_a.root_with_outgroup(*_ex)
_pai = {}
for _pp in _a.find_clades():
    for _ff in _pp.clades: _pai[_ff] = _pp
_sh, _uf, _nos = [], [], set()
for _c in _a.get_terminals():
    if not _c.name.startswith("Anticarsia"): continue
    _q = _pai.get(_c)
    while _q is not None and all(f.name.startswith("Anticarsia")
                                 for f in _q.get_terminals()):
        _q = _pai.get(_q)
    if _q is None or not _q.name or "/" not in str(_q.name): continue
    _nos.add(id(_q))
    _x, _y = str(_q.name).split("/"); _sh.append(float(_x)); _uf.append(float(_y))
exige(len(_nos) == 6, "Figura 4: seis nos atribuem classe aos dez genes",
      f"sao {len(_nos)}")
exige(abs(min(_sh) - 95.1) < 0.05 and abs(max(_sh) - 100) < 0.05,
      "Figura 4: SH-aLRT 95,1-100 nesses nos", f"e {min(_sh)}-{max(_sh)}")
exige(abs(min(_uf) - 96) < 0.05 and abs(max(_uf) - 100) < 0.05,
      "Figura 4: UFBoot 96-100 nesses nos", f"e {min(_uf)}-{max(_uf)}")
conf("o texto cita o intervalo de SH-aLRT conferido", "95.1\u2013100")
# enriquecimento: o que a Figura 6 e a secao 3.12 afirmam
_g = pd.read_csv(os.path.join(OUT, "enriquecimento", "B01_gsea_ranque_tpm.csv"))
_o = pd.read_csv(os.path.join(OUT, "enriquecimento", "B02_ora_fisher.csv"))
_go_n = int(_g.conjunto.str.startswith("GO:").sum())
_pf_n = len(_g) - _go_n
exige(len(_g) == 7264 and _go_n == 6560 and _pf_n == 704,
      "3.12: 7.264 conjuntos = 6.560 GO + 704 Pfam",
      f"{len(_g)} = {_go_n} + {_pf_n}")
_sg = _g[(_g.q_BH < 0.05) & (_g.NES > 0)]; _so = _o[_o.q_BH < 0.05]
_amb = set(_sg.conjunto) & set(_so.conjunto)
exige(len(_sg) == 525 and len(_so) == 670 and len(_amb) == 403,
      "3.12: 525 / 670 / 403 conjuntos enriquecidos",
      f"{len(_sg)} / {len(_so)} / {len(_amb)}")
_ambpf = sum(1 for c in _amb if not c.startswith("GO:"))
exige(len(_amb) - _ambpf == 380 and _ambpf == 23,
      "3.12: dos 403, 380 GO e 23 Pfam", f"{len(_amb)-_ambpf} e {_ambpf}")
_kg = pd.read_csv(os.path.join(OUT, "kegg", "E01_kegg_gsea.csv"))
_ko = pd.read_csv(os.path.join(OUT, "kegg", "E02_kegg_ora.csv"))
exige("nao_se_aplica" in _kg.columns and "nao_se_aplica" in _ko.columns,
      "KEGG: a marca de via nao aplicavel chega ao CSV", "coluna ausente")
if "nao_se_aplica" in _kg.columns:
    _k1 = _kg[(_kg.q_BH < 0.05) & (_kg.NES > 0) & (~_kg.nao_se_aplica)]
    _k2 = _ko[(_ko.q_BH < 0.05) & (~_ko.nao_se_aplica)]
    exige(len(_k1) == 38 and len(_k2) == 19 and len(set(_k1.via) & set(_k2.via)) == 14,
          "3.12: 38 / 19 / 14 vias KEGG",
          f"{len(_k1)} / {len(_k2)} / {len(set(_k1.via)&set(_k2.via))}")
# cobertura da anotacao, pela definicao do codigo/09
_pf = pd.read_csv(os.path.join(BASE, "dados", "gene_to_pfam.csv"))
_nmf = pd.read_csv(os.path.join(BASE, "dados", "gene_names_ncbi.csv"))
_cn = [c for c in _nmf.columns if "desc" in c.lower() or "name" in c.lower()][-1]
_tpm = pd.read_csv(os.path.join(OUT, "tpm_todas_bibliotecas.csv"), index_col=0)["ID-18"]
_ix = set(_tpm.index)
_nn = pd.Series({k: ("" if pd.isna(v) else str(v))
                 for k, v in zip(_nmf.iloc[:, 0], _nmf[_cn])}).reindex(sorted(_ix)).fillna("")
_inf = set(_nn[(_nn != "") & (~_nn.str.startswith("uncharacterized"))].index)
_sem = _ix - (set(_pf.gene_id) & _ix) - _inf - {g for g in _ix if not str(g).startswith("gene-LOC")}
exige(len(_ix) == 15773 and len(set(_pf.gene_id) & _ix) == 12303 and len(_inf) == 5583
      and len(_sem) == 2238,
      "Figura 6A: 15.773 genes, 12.303 com Pfam, 5.583 com nome, 2.238 sem nada",
      f"{len(_ix)} / {len(set(_pf.gene_id)&_ix)} / {len(_inf)} / {len(_sem)}")

# o .docx tem de carregar uma imagem por legenda: a lista de figuras estava
# digitada no build.js e, depois da renumeracao, o Word saiu com uma a menos
import zipfile as _zf
for _doc, _lbl in ((DOC, "EN"), (os.path.join(BASE, "manuscrito",
                   "Santos_et_al_corpo_gorduroso_Anticarsia_PT.docx"), "PT")):
    if not os.path.exists(_doc):
        exige(False, f"{_lbl}: o .docx existe", "arquivo ausente"); continue
    _im = [n for n in _zf.ZipFile(_doc).namelist() if n.startswith("word/media/")]
    exige(len(_im) == 7, f"{_lbl}: as sete figuras embutidas no .docx",
          f"{len(_im)} imagens")
exige("figura ausente" not in texto, "EN: nenhuma figura faltando no .docx",
      "ha marcador de figura ausente")

# os sete arquivos, em ordem de aparicao, nos tres formatos
for _n in range(1, 8):
    _m = _glob.glob(os.path.join(BASE, "figuras_en", f"Figure_{_n}_*.tif"))
    exige(len(_m) == 1, f"Figura {_n}: um TIFF em figuras_en/",
          f"{len(_m)} arquivos")
    if _m:
        _b = _m[0][:-4]
        exige(all(os.path.exists(_b + _e) for _e in (".pdf", ".png")),
              f"Figura {_n}: PDF e PNG junto do TIFF", "falta formato")
        _pdf = open(_b + ".pdf", "rb").read()
        exige(b"/Type3" not in _pdf and b"/FontFile2" in _pdf,
              f"Figura {_n}: PDF com fonte embutida, sem Type 3", "fonte irregular")

print("\n" + "=" * 86)
print(f"RESULTADO: {ok} verificacoes OK, {fail} falha(s)")
print("=" * 86)
sys.exit(1 if fail else 0)
