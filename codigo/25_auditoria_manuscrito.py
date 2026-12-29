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
        fail += 1; print(f"  FALHA{rotulo:52s} '{agulha}' NAO ESTA NO TEXTO"
                         + (f" (CSV diz {esperado})" if esperado is not None else ""))
    return pres

def exige(cond, rotulo, motivo=""):
    """verificacao logica, sem procurar string no texto"""
    global ok, fail
    if cond: ok += 1; print(f"  OK   {rotulo}")
    else:    fail += 1; print(f"  FALHA{rotulo}" + (f" -- {motivo}" if motivo else ""))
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

print("\n" + "=" * 86)
print(f"RESULTADO: {ok} verificacoes OK, {fail} falha(s)")
print("=" * 86)
sys.exit(1 if fail else 0)
