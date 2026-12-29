# -*- coding: utf-8 -*-
"""
27 - Auditoria da versao em portugues.

Tres verificacoes:
  A. os numeros do texto PT batem com os do texto EN (que ja passou por 25);
  B. os numeros-chave continuam batendo com os CSV de origem;
  C. nenhum resultado proprio de intestino medio voltou ao texto, em portugues.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os, re, sys, io, docx, pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EN = os.path.join(BASE, "manuscrito", "Santos_et_al_Anticarsia_fat_body_transcriptome.docx")
PT = os.path.join(BASE, "manuscrito", "Santos_et_al_corpo_gorduroso_Anticarsia_PT.docx")

def texto(p):
    d = docx.Document(p)
    t = [x.text for x in d.paragraphs]
    for tb in d.tables:
        for row in tb.rows:
            t += [c.text for c in row.cells]
    return "\n".join(t), d

tEN, dEN = texto(EN)
tPT, dPT = texto(PT)
ok = fail = 0

# Linhas de metadado da pagina de rosto e da nota dos destaques: a contagem de
# palavras e o comprimento do destaque mais longo diferem entre os idiomas por
# construcao, e nao sao conteudo cientifico. Ficam fora da comparacao.
METADADO = re.compile(
    r"(Word count|Palavras no corpo|Abstract:\s*\d+\s*words|Resumo:\s*\d+\s*palavras|"
    r"highlights; longest|destaque mais longo|caracteres, dentro do limite|"
    r"characters, within the)[^\n]*")

def num_set(t, lang):
    """numeros do texto, normalizados: 1.234,56 (pt) e 1,234.56 (en) -> 1234.56"""
    t = METADADO.sub(" ", t)
    out = set()
    for m in re.finditer(r"(?<![A-Za-z])\d[\d.,\u00a0]*\d|(?<![A-Za-z])\d", t):
        s = m.group(0).replace("\u00a0", "")
        if lang == "pt":
            s = re.sub(r"\.(?=\d{3}(\D|$))", "", s).replace(",", ".")
        else:
            s = re.sub(r",(?=\d{3}(\D|$))", "", s)
        try:
            v = float(s)
        except ValueError:
            continue
        out.add(round(v, 4))
    return out

print("=" * 80)
print("A. OS NUMEROS DO TEXTO PT BATEM COM OS DO TEXTO EN")
print("=" * 80)
nEN, nPT = num_set(tEN, "en"), num_set(tPT, "pt")
# numeros que so existem num dos dois (fora os de secao/ano/contagem de palavras)
# anos, limite de palavras do Frontiers e as proprias contagens de palavras
# dos dois documentos sao metadados, nao afirmacoes sobre os dados
META = {350.0, 328.0, 360.0, 4788.0, 5409.0}
IGNORA = lambda v: (1900 <= v <= 2100) or v in META
so_pt = {v for v in nPT - nEN if not IGNORA(v)}
so_en = {v for v in nEN - nPT if not IGNORA(v)}
print(f"  numeros distintos: EN {len(nEN)}, PT {len(nPT)}")
if so_pt:
    print(f"  FALHA  {len(so_pt)} numero(s) no PT que nao existem no EN: {sorted(so_pt)[:14]}")
    fail += 1
else:
    ok += 1
    print("  OK   nenhum numero do PT e estranho ao EN (nada foi inventado na traducao)")
if so_en:
    print(f"  AVISO {len(so_en)} numero(s) do EN ausentes no PT: {sorted(so_en)[:14]}")
else:
    ok += 1
    print("  OK   nenhum numero do EN se perdeu na traducao")

print("\n" + "=" * 80)
print("B. NUMEROS-CHAVE CONFERIDOS CONTRA OS CSV")
print("=" * 80)
CG = os.path.join(BASE, "resultados", "somente_CG")
import json
E = json.load(io.open(os.path.join(CG, "perfil_geral.json"), encoding="utf-8"))

def conf(rotulo, valor, casas=0):
    """o valor, no formato de numero portugues, precisa aparecer no texto PT"""
    global ok, fail
    v = float(valor)
    s = f"{v:,.{casas}f}".replace(",", "\u00a7").replace(".", ",").replace("\u00a7", ".")
    alt = s.replace(".", "\u00a0")        # milhar como espaco fino (figuras/tabelas)
    if s in tPT or alt in tPT or s.replace(".", "") in tPT:
        ok += 1; print(f"  OK   {rotulo:46s} {s}")
    else:
        fail += 1; print(f"  FALHA {rotulo:46s} {s} nao encontrado no texto PT")

for rot, chave, casas in [
    ("genes anotados", "genes_anotados", 0),
    ("genes detectados", "detectados", 0),
    ("genes TPM > 1", "TPM_maior_1", 0),
    ("genes TPM > 5", "TPM_maior_5", 0),
    ("fracao TPM nos 10 do topo (%)", "top10_pct", 2),
    ("fracao TPM nos 50 do topo (%)", "top50_pct", 2),
    ("fracao TPM nos 100 do topo (%)", "top100_pct", 2),
    ("genes para 50% do TPM", "genes_50pct", 0),
    ("genes para 90% do TPM", "genes_90pct", 0),
    ("coeficiente de Gini", "gini", 4),
    ("entropia de Shannon", "shannon_H", 3),
    ("numero efetivo de genes", "genes_efetivos", 0),
]:
    if chave in E: conf(rot, E[chave], casas)

comp = pd.read_csv(os.path.join(CG, "composicao.csv"), encoding="utf-8")
for _, r in comp.iterrows():
    g = str(r["grupo"])[:38]
    conf(f"{g} (% da biblioteca)", r["pct_da_biblioteca"], 2)
    conf(f"{g} (n de genes)", r["n_genes"], 0)
    conf(f"{g} (posicao do melhor)", r["melhor_posicao"], 0)

print("\n" + "=" * 80)
print("C. NENHUM RESULTADO PROPRIO DE INTESTINO MEDIO (em portugues)")
print("=" * 80)
PROIBIDO = [
    (r"corpo gorduroso\s*/\s*intestino",                  "razão entre tecidos"),
    (r"(vezes|razão de)\s+.{0,20}intestino",              "razão explícita"),
    (r"bibliotecas?\s+de\s+intestino",                    "nossas bibliotecas de intestino"),
    (r"(12|doze)\s+bibliotecas",                          "as 12 bibliotecas"),
    (r"comparad[oa]s?\s+(com|ao)\s+o?\s*intestino",       "comparação entre tecidos"),
    (r"intestino\s+(médio\s+)?(TPM|média|mediana)",       "valores de intestino"),
    (r"\bID-(?!18)\d+\b",                                 "outra biblioteca nomeada"),
    (r"enriquecid[oa]s?\s+no\s+corpo\s+gorduroso",        "alegação de enriquecimento"),
    (r"específic[oa]s?\s+do\s+corpo\s+gorduroso(?!\s*\.|\s*ou|\s*;)", "alegação de especificidade"),
    # p-valor de permutacao e legitimo neste trabalho (ver codigo/25); o que
    # continua proibido e estatistica de expressao diferencial, que exigiria
    # replicacao biologica inexistente.
    (r"\bpadj\b|log2\s*fold|\bDESeq|\bedgeR\b", "estatistica de expressao diferencial"),
    (r"\bpadj\b|\bFDR\b|log2\s*fold|log₂",                "estatística de expressão diferencial"),
]
ach = []
for rx, motivo in PROIBIDO:
    for m in re.finditer(rx, tPT, re.I):
        ctx = tPT[max(0, m.start()-70):m.end()+70].replace("\n", " ")
        ach.append((motivo, m.group(0), ctx))
if ach:
    print(f"  {len(ach)} ocorrencia(s) PROIBIDA(S):")
    for motivo, g, ctx in ach[:10]:
        print(f"    [{motivo}] '{g}'\n       ...{ctx}...")
    fail += len(ach)
else:
    ok += 1
    print("  OK   nenhum resultado proprio de intestino medio, nenhuma razao entre")
    print("       tecidos, nenhuma alegacao de enriquecimento ou especificidade e")
    print("       nenhuma estatistica de expressao diferencial na versao PT.")
    n = len(re.findall(r"intestino", tPT, re.I))
    print(f"\n  ('intestino' aparece {n}x, todas como contexto da literatura publicada)")

print("\n" + "=" * 80)
print("D. ESTRUTURA DO DOCUMENTO PT")
print("=" * 80)
imgs = sum(1 for s in dPT.part.related_parts.values() if "image" in str(s.content_type))
print(f"  paragrafos: {len(dPT.paragraphs)} | tabelas: {len(dPT.tables)} | imagens: {imgs}")
# O esperado vem do documento EN, nao de um numero fixo: assim a checagem
# continua valida a cada figura ou tabela que se acrescente.
imgs_en = sum(1 for x in dEN.part.related_parts.values()
              if "image" in str(x.content_type))
for n, esperado in [("tabelas", len(dEN.tables)), ("imagens", imgs_en)]:
    v = len(dPT.tables) if n == "tabelas" else imgs
    if v == esperado: ok += 1; print(f"  OK   {n}: {v} (igual ao EN)")
    else: fail += 1; print(f"  FALHA {n}: {v}, o EN tem {esperado}")
pend = re.findall(r"⚠️?\s*\[?PENDENTE[^\]]*\]?", tPT)
print(f"\n  {len(pend)} marcadores [PENDENTE]; {tPT.count('⚠')} marcadores ⚠ no total")
for p in pend: print(f"    - {p[:94]}")

print("\n" + "=" * 80)
print(f"RESULTADO: {ok} verificacoes OK, {fail} falha(s)")
print("=" * 80)
sys.exit(1 if fail else 0)
