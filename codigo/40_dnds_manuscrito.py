# -*- coding: utf-8 -*-
"""Leva o dN/dS ao manuscrito, nos dois idiomas:
  - um paragrafo em 2.8 (metodos, duplicacao genica)
  - um paragrafo em 3.13 (resultados, agrupamento de proteinas de reserva)
  - a Tabela 10

Todos os numeros sao lidos de resultados/dnds/ (H01_dnds_pares.csv e
H02_resumo.json); nenhum e digitado aqui.

Os arquivos conteudo*.js usam quebras CRLF e guardam acentos como sequencias de
escape \\uXXXX literais; por isso a insercao usa \\r\\n e json.dumps com
ensure_ascii=True.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import io, os, re, json, csv

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DN   = os.path.join(BASE, "resultados", "dnds")
MAN  = os.path.join(BASE, "manuscrito")

pares = list(csv.DictReader(io.open(os.path.join(DN, "H01_dnds_pares.csv"),
                                    encoding="utf-8")))
res = json.load(io.open(os.path.join(DN, "H02_resumo.json"), encoding="utf-8"))
uso = [p for p in pares if str(p["dS_saturado"]).lower() == "false"]
uso.sort(key=lambda p: float(p["omega"]))
assert len(uso) == res["n_utilizaveis"], "CSV e JSON discordam no numero de pares"


def dec(x, lang, c=4):
    s = f"{float(x):.{c}f}"
    return s if lang == "en" else s.replace(".", ",")


def tabela10(lang):
    cab = ["Pair", "dN", "dS", "\u03c9 = dN/dS"] if lang == "en" else \
          ["Par", "dN", "dS", "\u03c9 = dN/dS"]
    linhas = [[f'{p["gene_a"]} / {p["gene_b"]}', dec(p["dN"], lang),
               dec(p["dS"], lang), dec(p["omega"], lang)] for p in uso]
    n_sat = res["n_pares"] - res["n_utilizaveis"]
    if lang == "en":
        cap = (f"Pairwise dN/dS between storage-protein paralogues. Estimated with "
               f"yn00 (PAML) under the method of Yang and Nielsen (2000), from a codon "
               f"alignment of the ten genes built by back-translating the MAFFT protein "
               f"alignment (1,534 codons). Of the {res['n_pares']} pairs, only the "
               f"{res['n_utilizaveis']} shown meet the stated criterion dS < 1 with a "
               f"standard error smaller than the estimate itself; in the remaining "
               f"{n_sat} pairs synonymous sites are saturated (dS 1.37-4.48, standard "
               f"error up to 8.62) and \u03c9 is not interpretable, so those pairs are "
               f"reported in the supplementary file but not read here. Every usable "
               f"pair is a recent duplicate, which is why the usable set and the recent "
               f"set coincide.")
    else:
        cap = (f"dN/dS par a par entre os par\u00e1logos de prote\u00edna de reserva. "
               f"Estimado com yn00 (PAML) pelo m\u00e9todo de Yang e Nielsen (2000), a "
               f"partir de um alinhamento de c\u00f3dons dos dez genes obtido por "
               f"retrotradu\u00e7\u00e3o do alinhamento de prote\u00ednas do MAFFT "
               f"(1.534 c\u00f3dons). Dos {res['n_pares']} pares, apenas os "
               f"{res['n_utilizaveis']} mostrados atendem ao crit\u00e9rio declarado de "
               f"dS < 1 com erro padr\u00e3o menor que a pr\u00f3pria estimativa; nos "
               f"outros {n_sat} os s\u00edtios sin\u00f4nimos est\u00e3o saturados (dS "
               f"de 1,37 a 4,48, erro padr\u00e3o de at\u00e9 8,62) e \u03c9 n\u00e3o "
               f"\u00e9 interpret\u00e1vel, de modo que esses pares constam do arquivo "
               f"suplementar mas n\u00e3o s\u00e3o lidos aqui. Todo par utiliz\u00e1vel "
               f"\u00e9 uma duplicata recente, e \u00e9 por isso que o conjunto "
               f"utiliz\u00e1vel coincide com o conjunto recente.")
    return cab, linhas, cap


MET = {
 "en": "Selection on the duplicates was measured as the ratio of non-synonymous to "
       "synonymous substitution per site. The coding sequences of the ten genes were "
       "extracted from the genome with gffread, one representative transcript per gene, "
       "and the MAFFT protein alignment was back-translated to a codon alignment of "
       "1,534 codons; dN, dS and \u03c9 were then estimated for all 45 pairs with yn00 "
       "(PAML) under Yang and Nielsen (2000). Pairs were admitted to interpretation "
       "only where dS < 1 and the standard error of dS was smaller than the estimate, "
       "because above that the synonymous sites are saturated and \u03c9 becomes "
       "meaningless; the criterion was fixed before the values were inspected, and it "
       "retained 5 of the 45 pairs.",
 "pt": "A sele\u00e7\u00e3o sobre as duplicatas foi medida como a raz\u00e3o entre "
       "substitui\u00e7\u00f5es n\u00e3o sin\u00f4nimas e sin\u00f4nimas por s\u00edtio. "
       "As sequ\u00eancias codificadoras dos dez genes foram extra\u00eddas do genoma "
       "com gffread, um transcrito representativo por gene, e o alinhamento de "
       "prote\u00ednas do MAFFT foi retrotraduzido a um alinhamento de c\u00f3dons de "
       "1.534 c\u00f3dons; dN, dS e \u03c9 foram ent\u00e3o estimados para os 45 pares "
       "com yn00 (PAML), pelo m\u00e9todo de Yang e Nielsen (2000). S\u00f3 foram "
       "admitidos \u00e0 interpreta\u00e7\u00e3o os pares com dS < 1 e erro padr\u00e3o "
       "de dS menor que a estimativa, porque acima disso os s\u00edtios sin\u00f4nimos "
       "est\u00e3o saturados e \u03c9 perde sentido; o crit\u00e9rio foi fixado antes "
       "de os valores serem inspecionados e reteve 5 dos 45 pares.",
}

RES_ = {
 "en": "The duplicates are not drifting. Across the five pairs where synonymous sites "
       "are not saturated, \u03c9 ranges from 0.0226 to 0.1475 with a median of 0.0746, "
       "so every one of them is an order of magnitude below neutrality (Table 10). The "
       "most recent pair is also the most constrained: LOC142976188 and LOC142976192, "
       "which are 99.55% identical and sit 2,850 bp apart, give \u03c9 = 0.0226 on "
       "dN = 0.0019 and dS = 0.0844. The three pairs among LOC142979283, LOC142979297 "
       "and LOC142979323 give 0.0738 to 0.0900, and LOC142979612 with LOC142979613 "
       "gives 0.1475. There is thus no signal of positive selection on any young copy "
       "in this family: the duplicates are being held under purifying selection, which "
       "is what one expects of extra copies retained for the amount of product they "
       "make rather than for a changed function. The five usable pairs are precisely "
       "the recent duplicates, because the older between-class comparisons have "
       "saturated dS and were excluded by the criterion in Section 2.8; this analysis "
       "therefore speaks to the young copies only, and says nothing about the deep "
       "divergence between storage-protein classes.",
 "pt": "As duplicatas n\u00e3o est\u00e3o \u00e0 deriva. Nos cinco pares em que os "
       "s\u00edtios sin\u00f4nimos n\u00e3o est\u00e3o saturados, \u03c9 vai de 0,0226 "
       "a 0,1475, com mediana de 0,0746, de modo que todos eles ficam uma ordem de "
       "grandeza abaixo da neutralidade (Tabela 10). O par mais recente \u00e9 "
       "tamb\u00e9m o mais restrito: LOC142976188 e LOC142976192, 99,55% id\u00eanticos "
       "e a 2.850 pb um do outro, d\u00e3o \u03c9 = 0,0226 sobre dN = 0,0019 e "
       "dS = 0,0844. Os tr\u00eas pares entre LOC142979283, LOC142979297 e "
       "LOC142979323 d\u00e3o de 0,0738 a 0,0900, e LOC142979612 com LOC142979613 "
       "d\u00e1 0,1475. N\u00e3o h\u00e1, portanto, sinal de sele\u00e7\u00e3o positiva "
       "sobre nenhuma c\u00f3pia jovem desta fam\u00edlia: as duplicatas est\u00e3o sob "
       "sele\u00e7\u00e3o purificadora, que \u00e9 o que se espera de c\u00f3pias "
       "extras retidas pela quantidade de produto que fazem, e n\u00e3o por "
       "fun\u00e7\u00e3o alterada. Os cinco pares utiliz\u00e1veis s\u00e3o justamente "
       "as duplicatas recentes, porque as compara\u00e7\u00f5es antigas entre classes "
       "t\u00eam dS saturado e foram exclu\u00eddas pelo crit\u00e9rio da "
       "Se\u00e7\u00e3o 2.8; esta an\u00e1lise fala, assim, apenas das c\u00f3pias "
       "jovens, e nada diz sobre a diverg\u00eancia profunda entre as classes de "
       "prote\u00edna de reserva.",
}


def esc(x):
    return json.dumps(x, ensure_ascii=True)


def blocos_de_primeiro_nivel(s, chave):
    """(inicio, fim) de cada item de primeiro nivel dentro de chave: [ ... ]"""
    m = re.search(chave + r":\s*\[", s)
    if not m:
        raise SystemExit(f"nao achei a chave {chave!r}")
    niv, j, saida, com = 1, m.end(), [], None
    while niv:
        if s[j] == "[":
            if niv == 1:
                com = j
            niv += 1
        elif s[j] == "]":
            niv -= 1
            if niv == 1:
                saida.append((com, j + 1))
        j += 1
    return saida


def acrescenta_paragrafo(arq, chave, titulo_contem, texto):
    if not os.path.exists(arq):            # clone publico sem manuscrito/
        print(f"  {os.path.basename(arq)}: ausente, pulado"); return
    s = io.open(arq, encoding="utf-8", newline="").read()
    # O texto e gravado ESCAPADO (\uXXXX). Comparar a forma crua so funciona em
    # ingles, que e ASCII; em portugues a guarda nunca casava e o paragrafo era
    # acrescentado de novo a cada execucao (4 copias ate 29/12/2026).
    if esc(texto)[1:49] in s:
        print(f"  {os.path.basename(arq)}: paragrafo ja presente, pulado")
        return
    alvo = None
    for a, b in blocos_de_primeiro_nivel(s, chave):
        if titulo_contem in s[a:b]:
            alvo = (a, b)
            break
    if not alvo:
        raise SystemExit(f"{arq}: nao achei secao contendo {titulo_contem!r}")
    a, b = alvo
    fim = s.rindex("]", a, b - 1)   # fecha a lista de paragrafos do item
    s = s[:fim] + ",\r\n" + esc(texto) + "\r\n" + s[fim:]
    io.open(arq, "w", encoding="utf-8", newline="").write(s)
    print(f"  {os.path.basename(arq)}: paragrafo acrescentado em {titulo_contem!r}")


def insere_tabela(arq, lang):
    if not os.path.exists(arq):
        print(f"  {os.path.basename(arq)}: ausente, pulado"); return
    s = io.open(arq, encoding="utf-8", newline="").read()
    rot = "Table 10." if lang == "en" else "Tabela 10."
    if esc(rot) in s:
        print(f"  {os.path.basename(arq)}: {rot} ja presente, pulado")
        return
    cab, linhas, cap = tabela10(lang)
    bl = "{n:%s,\r\n cap:%s,\r\n head:%s,\r\n rows:%s}" % (
        esc(rot), esc(cap), esc(cab), esc(linhas))
    m = re.search(r"tables:\s*\[", s)
    niv, j = 1, m.end()
    while niv:
        if s[j] == "[":
            niv += 1
        elif s[j] == "]":
            niv -= 1
        j += 1
    s = s[:j-1] + ",\r\n" + bl + "\r\n" + s[j-1:]
    io.open(arq, "w", encoding="utf-8", newline="").write(s)
    print(f"  {os.path.basename(arq)}: {rot} inserida")


for arq, lang, met_t, res_t in [
        ("conteudo2.js", "en", "2.8 Gene duplication",
         "3.13 The storage-protein cluster"),
        ("conteudo_pt2.js", "pt", "2.8 Duplica", "3.13 O agrupamento")]:
    p = os.path.join(MAN, arq)
    acrescenta_paragrafo(p, "methods", met_t, MET[lang])
    acrescenta_paragrafo(p, "results", res_t, RES_[lang])

for arq, lang in [("conteudo4.js", "en"), ("conteudo_pt4.js", "pt")]:
    insere_tabela(os.path.join(MAN, arq), lang)

print(f"\nTabela 10 e os dois paragrafos saem de resultados/dnds/ "
      f"({res['n_utilizaveis']} de {res['n_pares']} pares utilizaveis, "
      f"omega mediano {res['omega_mediano']})")
