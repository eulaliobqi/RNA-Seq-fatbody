# -*- coding: utf-8 -*-
"""
38 - Regenera a Tabela 4 do manuscrito a partir de FAMILIAS_CANONICAS.csv.

A tabela era mantida a mao e divergiu da fonte (Kazal 42 contra 45, I29 33
contra 34, pacifastina 5 contra 7, catepsina 25 contra 28, carboxipeptidase 40
contra 42, total 181 contra 187). A partir daqui ela e gerada, nos dois
idiomas, e nao ha onde a divergencia reaparecer.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os, io, json, re
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R    = os.path.join(BASE, "resultados")
fam  = pd.read_csv(os.path.join(R, "FAMILIAS_CANONICAS.csv")).set_index("familia")
res  = json.load(io.open(os.path.join(R, "FAMILIAS_resumo.json"), encoding="utf-8"))

ROTULO = {  # chave canonica -> (rotulo EN, rotulo PT)
 "inibidor: serpina":            ("Serpin", "Serpina"),
 "inibidor: TIL":                ("TIL / antitrypsin-like", "TIL / tipo antitripsina"),
 "inibidor: Kazal":              ("Kazal", "Kazal"),
 "inibidor: pró-domínio I29":    ("I29 propeptide (cathepsin)", "pró-domínio I29 (catepsina)"),
 "inibidor: tireoglobulina tipo 1": ("Thyroglobulin type 1", "Tireoglobulina tipo 1"),
 "inibidor: WAP":                ("WAP", "WAP"),
 "inibidor: pacifastina":        ("Pacifastin", "Pacifastina"),
 "inibidor: cistatina":          ("Cystatin", "Cistatina"),
 "inibidor: Kunitz/BPTI":        ("Kunitz / BPTI", "Kunitz / BPTI"),
 "inibidor: α2-macroglobulina":  ("\u03b12-macroglobulin", "\u03b12-macroglobulina"),
 "inibidor: antistasina":        ("Antistasin", "Antistasina"),
}
PROT = {
 "protease tipo tripsina (todas)": ("Trypsin-like (PF00089)", "Tipo tripsina (PF00089)"),
 "peptidase C1 (catepsina)":       ("Peptidase C1 (cathepsin)", "Peptidase C1 (catepsina)"),
 "serino-protease com domínio CLIP": ("CLIP-domain serine protease",
                                      "serino-protease com domínio CLIP"),
 "carboxipeptidase M14":           ("Carboxypeptidase (M14)", "Carboxipeptidase (M14)"),
 "aminopeptidase M1":              ("Aminopeptidase (M1)", "Aminopeptidase (M1)"),
 "peptidase M13":                  ("Peptidase M13", "Peptidase M13"),
 "protease de tipo digestivo":     ("Digestive-type (by RefSeq name)",
                                    "tipo digestivo (por nome RefSeq)"),
}
def num(x, lang):
    s = f"{x:,.0f}" if abs(x) >= 1000 else f"{x:,.0f}"
    return s.replace(",", ".") if lang == "pt" else s
def pct(x, lang):
    s = f"{x:.3f}"
    return s.replace(".", ",") if lang == "pt" else s

def linhas(lang):
    k = 0 if lang == "en" else 1
    L = [["Protease inhibitors" if k == 0 else "Inibidores de protease", "", "", "", ""]]
    sub = [(ROTULO[c][k], fam.loc[c]) for c in ROTULO if c in fam.index]
    sub.sort(key=lambda x: -x[1].TPM)
    for rot, r in sub:
        L.append([rot, num(r.n_genes, lang), num(r.TPM, lang),
                  pct(r.pct_biblioteca, lang), num(r.posicao_melhor, lang)])
    L.append([("Total (unique genes)" if k == 0 else "Total (genes únicos)"),
              num(res["inibidores_genes_unicos"], lang),
              num(res["inibidores_TPM"], lang), pct(res["inibidores_pct"], lang),
              num(fam.loc["inibidor: serpina"].posicao_melhor, lang)])
    L.append(["Proteases" if k == 0 else "Proteases", "", "", "", ""])
    sub2 = [(PROT[c][k], fam.loc[c]) for c in PROT if c in fam.index]
    sub2.sort(key=lambda x: -x[1].TPM)
    for rot, r in sub2:
        L.append([rot, num(r.n_genes, lang), num(r.TPM, lang),
                  pct(r.pct_biblioteca, lang), num(r.posicao_melhor, lang)])
    return L

for lang, arq in (("en", "conteudo4.js"), ("pt", "conteudo_pt4.js")):
    p = os.path.join(BASE, "manuscrito", arq)
    if not os.path.exists(p):
        print(f"  {arq}: ausente, pulado"); continue
    s = io.open(p, encoding="utf-8", newline="").read()
    # localizar a tabela cuja legenda fala de inibidores
    alvo = "Protease-inhibitor and protease families" if lang == "en" \
           else "Famílias de inibidor de protease e de protease"
    i = s.find(alvo)
    if i < 0:
        print(f"  {arq}: legenda da Tabela 4 nao encontrada, pulado"); continue
    j = s.index("rows:", i); k2 = s.index("[", j)
    n = 1; m = k2 + 1
    while n:
        if s[m] == "[": n += 1
        elif s[m] == "]": n -= 1
        m += 1
    novo = json.dumps(linhas(lang), ensure_ascii=False)
    s = s[:k2] + novo + s[m:]
    io.open(p, "w", encoding="utf-8", newline="").write(s)
    print(f"  {arq}: Tabela 4 regenerada ({len(linhas(lang))} linhas)")
print("\nTabela 4 passa a sair de FAMILIAS_CANONICAS.csv")
