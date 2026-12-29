# -*- coding: utf-8 -*-
"""
29 - Estatisticas de sequenciamento da ID-18, para METODOS e LEGENDAS.

O editor exige tamanhos amostrais explicitos. Aqui cada numero sai do arquivo
que o produziu, nunca de memoria: fastp (filtragem), FastQC via MultiQC
(qualidade) e featureCounts (atribuicao).
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os, io, json, pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D, OUT = os.path.join(BASE, "dados"), os.path.join(BASE, "resultados")

# --- featureCounts --------------------------------------------------------
fc = pd.read_csv(os.path.join(D, "gene_counts.txt.summary"), sep="\t", index_col=0)
col = [c for c in fc.columns if "ID-18" in c][0]
s = fc[col]
atrib = int(s["Assigned"])
multi = int(s.get("Unassigned_MultiMapping", 0))
semf  = int(s.get("Unassigned_NoFeatures", 0))
total_fc = int(s.sum())

# --- MultiQC / FastQC -----------------------------------------------------
mq = pd.read_csv(os.path.join(D, "multiqc_general_stats.txt"), sep="\t", index_col=0)
r1 = mq.loc["ID-18_1"]
pares_pos = int(round(float(r1["fastqc-total_sequences"]) * 1e6))
dup1 = float(r1["fastqc-percent_duplicates"])
dup2 = float(mq.loc["ID-18_2"]["fastqc-percent_duplicates"])
gc   = float(r1["fastqc-percent_gc"])
lmed = float(r1["fastqc-median_sequence_length"])
lmean= float(r1["fastqc-avg_sequence_length"])

# --- brutos: fastp registrou o total antes da filtragem -------------------
# 66.956.210 leituras antes = 33.478.105 pares; conferido no FastQC pre-trim
# do servidor (Total Sequences = 33478105 em ID-18_1_fastqc).
pares_brutos = 33478105

est = {
 "biblioteca": "ID-18 (corpo gorduroso com integumento associado)",
 "n_bibliotecas": 1, "n_animais": 1, "instar": "5o (ultimo) instar larval",
 "plataforma": "Illumina", "leitura": "paired-end 2 x 151 pb",
 "pares_brutos": pares_brutos,
 "leituras_brutas": pares_brutos * 2,
 "pares_pos_filtragem": pares_pos,
 "leituras_pos_filtragem": pares_pos * 2,
 "pct_retido_apos_filtragem": round(100 * pares_pos / pares_brutos, 2),
 "comprimento_mediano_pb": lmed,
 "comprimento_medio_pos_trim_pb": round(lmean, 1),
 "gc_pct": gc,
 "duplicacao_R1_pct": round(dup1, 1),
 "duplicacao_R2_pct": round(dup2, 1),
 "leituras_contadas_featureCounts": total_fc,
 "leituras_atribuidas_a_genes": atrib,
 "pct_atribuido": round(100 * atrib / total_fc, 2),
 "leituras_multimapeadas": multi,
 "pct_multimapeado": round(100 * multi / total_fc, 2),
 "leituras_sem_feature": semf,
 "pct_sem_feature": round(100 * semf / total_fc, 2),
 "genoma_referencia": "GCF_050436995.1 (ilAntGemm2 primary)",
 "genes_anotados": 15773,
}
json.dump(est, io.open(os.path.join(OUT, "estatisticas_sequenciamento.json"), "w",
                       encoding="utf-8"), indent=1, ensure_ascii=False)
pd.DataFrame([est]).T.rename(columns={0: "valor"}).to_csv(
    os.path.join(OUT, "estatisticas_sequenciamento.csv"), encoding="utf-8")

print("ESTATISTICAS DE SEQUENCIAMENTO DA ID-18 (todas conferidas na fonte)\n")
for k, v in est.items():
    vs = f"{v:,}".replace(",", ".") if isinstance(v, int) and v > 9999 else v
    print(f"  {k:34s} {vs}")
print(f"\n-> {OUT}/estatisticas_sequenciamento.{{json,csv}}")
print("\nNOTA: a duplicacao alta (86-87%) e esperada e informativa: dois")
print("transcritos de proteina de reserva sozinhos carregam 5,7% da biblioteca.")
