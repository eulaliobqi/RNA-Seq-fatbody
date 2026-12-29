#!/usr/bin/env python
"""
19 - Inibidores de protease, proteases e eixo nutricional (A21-A24).

Motivacao aplicada: o grupo trabalha com inibidores de protease dirigidos as
proteases digestivas do intestino medio de A. gemmatalis. Duas perguntas que
este transcriptoma pode responder, e que nenhuma analise anterior cobriu:

 A21. Qual o repertorio de inibidores de protease ENDOGENOS do corpo gorduroso?
      O corpo gorduroso e o principal orgao secretor da hemolinfa; os
      inibidores que ele exporta sao o contraponto endogeno dos inibidores
      aplicados na dieta.
 A22. O corpo gorduroso expressa proteases do tipo digestivo? Se sim, um
      inibidor ingerido teria alvo fora do intestino.
 A23. O maquinario de percepcao de aminoacidos (TOR/GATA) esta presente e em
      que nivel? E a via pela qual a privacao de aminoacidos causada por um
      inibidor chegaria aos genes de reserva.
 A24. Que genes sao candidatos a LEITURA quantitativa do estado nutricional,
      e quais sao candidatos a modulacao?

NADA aqui e teste de hipotese: uma biblioteca, sem replica. Sao inventarios
de abundancia com razao descritiva contra as 12 bibliotecas de intestino.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os, re, json
import numpy as np, pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DADOS, OUT = os.path.join(BASE, "dados"), os.path.join(BASE, "resultados")
os.makedirs(os.path.join(OUT, "familias"), exist_ok=True)

# ---- TPM: usar a tabela canonica ja gerada pelo script 01 --------------
tpm = pd.read_csv(os.path.join(OUT, "tpm_todas_bibliotecas.csv"), index_col=0)
CG = "ID-18"
MG = [c for c in tpm.columns if c != CG]
assert len(MG) == 12, f"esperadas 12 bibliotecas de intestino, achei {len(MG)}"

pfam = pd.read_csv(os.path.join(DADOS, "gene_to_pfam.csv"))
col_g = [c for c in pfam.columns if "gene" in c.lower()][0]
col_d = [c for c in pfam.columns if c != col_g][-1]
por_dom = pfam.groupby(col_d)[col_g].apply(lambda s: sorted(set(s))).to_dict()
nomes = {}
fn = os.path.join(DADOS, "gene_names_ncbi.csv")
if os.path.exists(fn):
    d = pd.read_csv(fn)
    nomes = dict(zip(d["gene_id"], d["descricao_ncbi"].astype("object").fillna("")))
# para os genes que ja tinham simbolo proprio na anotacao (gene-Bcp, gene-Ldlr),
# o NCBI nao devolve descricao; usar o proprio simbolo como nome
for g in tpm.index:
    if not nomes.get(g) and not g.startswith("gene-LOC"):
        nomes[g] = g.replace("gene-", "") + " (símbolo da anotação)"

def nome(g):
    return nomes.get(g, "") or ""

def genes_por_dominio(doms):
    s = set()
    for d in doms:
        s |= set(por_dom.get(d, []))
    return sorted(s & set(tpm.index))

def genes_por_nome(padrao):
    rx = re.compile(padrao, re.I)
    return sorted(g for g in tpm.index if rx.search(nome(g)))

def resumo(genes, rotulo):
    if not genes:
        return None
    sub = tpm.loc[genes]
    cg = sub[CG].sum()
    mg = sub[MG].sum().mean()
    return {"familia": rotulo, "n_genes": len(genes),
            "TPM_corpo_gorduroso": round(cg, 2),
            "pct_do_transcriptoma": round(100 * cg / 1e6, 4),
            "TPM_medio_intestino": round(mg, 2),
            "razao_CG_sobre_IM": round(cg / mg, 1) if mg > 0.01 else np.nan}

def detalhe(genes, arquivo):
    sub = tpm.loc[genes, [CG] + MG].copy()
    sub.insert(0, "nome_refseq", [nome(g) for g in genes])
    sub.insert(1, "TPM_medio_intestino", sub[MG].mean(axis=1).round(2))
    sub = sub.rename(columns={CG: "TPM_corpo_gorduroso"})
    sub["razao"] = (sub.TPM_corpo_gorduroso /
                    sub.TPM_medio_intestino.replace(0, np.nan)).round(1)
    sub = sub.sort_values("TPM_corpo_gorduroso", ascending=False).round(2)
    sub.to_csv(os.path.join(OUT, "familias", arquivo))
    return sub

# ======================================================================
# A21 - inibidores de protease endogenos
# ======================================================================
INIBIDORES = {
    "serpina (PF00079)":            ["Serpin", "PF00079"],
    "Kunitz/BPTI":                  ["Kunitz_BPTI"],
    "Kazal":                        ["Kazal_1", "Kazal_2"],
    "TIL / antitripsina-like":      ["TIL", "PF01826"],
    "pacifastina":                  ["Pacifastin_I"],
    "alfa-2-macroglobulina":        ["A2M", "A2M_N", "A2M_N_2", "A2M_comp", "A2M_recep"],
    "cistatina":                    ["Cystatin"],
    "WAP (four-disulfide core)":    ["WAP"],
    "tireoglobulina tipo 1":        ["Thyroglobulin_1"],
    "pro-dominio I29 (catepsina)":  ["Inhibitor_I29"],
    "antistasina":                  ["Antistasin"],
}
print("=" * 78)
print("A21  INIBIDORES DE PROTEASE ENDOGENOS DO CORPO GORDUROSO")
print("=" * 78)
lin21 = []
todos_inib = set()
for rot, doms in INIBIDORES.items():
    g = genes_por_dominio(doms)
    todos_inib |= set(g)
    r = resumo(g, rot)
    if r:
        lin21.append(r)
        detalhe(g, f"A21_{rot.split()[0].replace('/','_')}.csv")
t21 = pd.DataFrame(lin21).sort_values("TPM_corpo_gorduroso", ascending=False)
print(t21.to_string(index=False))
tot = tpm.loc[sorted(todos_inib), CG].sum()
tot_mg = tpm.loc[sorted(todos_inib), MG].sum().mean()
print(f"\nTOTAL: {len(todos_inib)} genes, {tot:.1f} TPM "
      f"= {100*tot/1e6:.3f}% do transcriptoma; intestino {tot_mg:.1f} TPM "
      f"(razao {tot/tot_mg:.2f}x)")
t21.to_csv(os.path.join(OUT, "A21_inibidores_protease.csv"), index=False)

print("\n-- os 12 genes inibidores mais abundantes --")
di = detalhe(sorted(todos_inib), "A21_todos_inibidores.csv")
print(di[["nome_refseq", "TPM_corpo_gorduroso", "TPM_medio_intestino",
          "razao"]].head(12).to_string())

# ======================================================================
# A22 - proteases: o corpo gorduroso tem bateria digestiva?
# ======================================================================
PROTEASES = {
    "serino-protease tipo tripsina (PF00089)": ["Trypsin", "PF00089"],
    "serino-protease com dominio CLIP":        ["CLIP"],
    "peptidase C1 (catepsina tipo papaina)":   ["Peptidase_C1"],
    "peptidase A1 (aspartica)":                ["Asp", "TAXi_N", "TAXi_C"],
    "peptidase M13 / neprilisina":             ["Peptidase_M13", "Peptidase_M13_N"],
    "aminopeptidase N (M1)":                   ["Peptidase_M1", "ERAP1_C"],
    "carboxipeptidase (M14)":                  ["Peptidase_M14", "Propep_M14"],
}
print("\n" + "=" * 78)
print("A22  PROTEASES")
print("=" * 78)
lin22 = []
for rot, doms in PROTEASES.items():
    g = genes_por_dominio(doms)
    r = resumo(g, rot)
    if r:
        lin22.append(r)
        detalhe(g, f"A22_{rot.split()[0].replace('/','_')}.csv")
t22 = pd.DataFrame(lin22).sort_values("TPM_corpo_gorduroso", ascending=False)
print(t22.to_string(index=False))
t22.to_csv(os.path.join(OUT, "A22_proteases.csv"), index=False)

# as tripsinas, uma a uma: sao as do intestino ou outras?
tryp = genes_por_dominio(["Trypsin", "PF00089"])
dt = detalhe(tryp, "A22_tripsinas_detalhe.csv")
print(f"\n-- dominio tipo tripsina: {len(tryp)} genes --")
print("  no corpo gorduroso, os 10 mais expressos:")
print(dt[["nome_refseq", "TPM_corpo_gorduroso", "TPM_medio_intestino",
          "razao"]].head(10).to_string())
alto_im = dt[dt.TPM_medio_intestino > 100]
print(f"\n  genes tipo tripsina com >100 TPM no INTESTINO: {len(alto_im)}")
print(f"  soma no intestino: {alto_im.TPM_medio_intestino.sum():.0f} TPM")
print(f"  os mesmos genes no corpo gorduroso: "
      f"{alto_im.TPM_corpo_gorduroso.sum():.1f} TPM "
      f"({100*alto_im.TPM_corpo_gorduroso.sum()/alto_im.TPM_medio_intestino.sum():.2f}%)")

# ======================================================================
# A23 - percepcao de aminoacidos: TOR, GATA, transportadores
# ======================================================================
print("\n" + "=" * 78)
print("A23  PERCEPCAO DE AMINOACIDOS E CONTROLE DA SINTESE DE RESERVA")
print("=" * 78)
# NOTA DE METODO: a regra do projeto manda identificar MARCADOR DE TECIDO por
# dominio Pfam, nunca por nome. Ela nao se aplica aqui: os componentes de via de
# sinalizacao nao tem dominio Pfam que os distinga (raptor, Rheb e Akt nao se
# separam por dominio de centenas de outras proteinas com os mesmos dominios).
# Para estes, o identificador correto e o simbolo/ortologia da anotacao. Busca-se
# pelos DOIS: simbolo proprio da anotacao e descricao do RefSeq.
EIXO = {
    # (rotulo, simbolos exatos, regex sobre a descricao do RefSeq)
    "TOR e complexo (raptor, rictor, Rheb)":
        (["Tor", "raptor", "rictor", "Rheb", "Lst8", "Tsc1", "gig"],
         r"target of rapamycin|regulatory-associated protein of mTOR|rapamycin-insensitive companion"),
    "insulina: receptor, PI3K, Akt, foxo":
        (["InR", "chico", "Akt", "foxo", "Pi3K92E", "Pdk1"],
         r"insulin receptor|insulin-like peptide|protein kinase B|forkhead box protein O"),
    "tradução: S6k e 4E-BP (Thor)":
        (["S6k", "Thor"],
         r"ribosomal protein S6 kinase|4E-binding protein"),
    "fatores GATA":
        (["Gata-beta", "GATAd", "pnr", "srp", "grn"],
         r"GATA-binding|transcription factor GATA"),
    "transportadores de aminoácido":
        ([], r"amino acid transporter|solute carrier family 7|slimfast|proton-coupled amino acid"),
    "hormônio juvenil: receptor Met/Gce e Kr-h1":
        (["Kr-h1", "Met", "gce", "jhamt", "Jhe"],
         r"juvenile hormone (acid|esterase|epoxide|binding)|methoprene-tolerant|krüppel homolog|kruppel homolog"),
    "ecdisona: receptor e resposta":
        (["EcR", "usp", "Hr3", "Hr4", "ftz-f1", "br", "E74", "E75"],
         r"ecdysone receptor|ultraspiracle|ecdysone-induced protein"),
    "receptor de hexamerina / lipoforina":
        ([], r"hexamerin receptor|arylphorin receptor|lipophorin receptor|vitellogenin receptor"),
}
lin23 = []
for rot, (simbolos, rx) in EIXO.items():
    g = set()
    for sim in simbolos:
        alvo = "gene-" + sim
        g |= {x for x in tpm.index if x.lower() == alvo.lower()}
    if rx:
        g |= set(genes_por_nome(rx))
    g = sorted(g)
    r = resumo(g, rot)
    if r:
        lin23.append(r)
        d = detalhe(g, f"A23_{rot.split()[0].replace('/','_').replace(':','')}.csv")
        print(f"\n-- {rot}: {len(g)} genes --")
        print(d[["nome_refseq", "TPM_corpo_gorduroso", "TPM_medio_intestino",
                 "razao"]].head(6).to_string())
    else:
        print(f"  [sem genes] {rot}")
t23 = pd.DataFrame(lin23).sort_values("TPM_corpo_gorduroso", ascending=False)
print(t23.to_string(index=False))
t23.to_csv(os.path.join(OUT, "A23_eixo_nutricional.csv"), index=False)

# ======================================================================
# A24 - candidatos
# ======================================================================
print("\n" + "=" * 78)
print("A24  CANDIDATOS A LEITURA E A MODULACAO")
print("=" * 78)
cg = tpm[CG]
mg_med = tpm[MG].mean(axis=1)
mg_max = tpm[MG].max(axis=1)
cand = pd.DataFrame({
    "nome_refseq": [nome(g) for g in tpm.index],
    "TPM_corpo_gorduroso": cg.round(2),
    "TPM_medio_intestino": mg_med.round(2),
    "TPM_max_intestino": mg_max.round(2),
})
cand["razao"] = (cand.TPM_corpo_gorduroso /
                 cand.TPM_medio_intestino.replace(0, np.nan)).round(1)
# criterio do projeto: alto = acima de TODAS as 12 do intestino
cand["acima_de_todas_IM"] = cg > mg_max
sel = cand[(cand.TPM_corpo_gorduroso > 500) & cand.acima_de_todas_IM] \
        .sort_values("TPM_corpo_gorduroso", ascending=False)
sel.to_csv(os.path.join(OUT, "A24_candidatos.csv"))
print(f"genes com >500 TPM no corpo gorduroso E acima de todas as 12 "
      f"bibliotecas de intestino: {len(sel)}")
print(f"somam {sel.TPM_corpo_gorduroso.sum():.0f} TPM "
      f"= {100*sel.TPM_corpo_gorduroso.sum()/1e6:.2f}% do transcriptoma\n")
print(sel.head(20).to_string())
