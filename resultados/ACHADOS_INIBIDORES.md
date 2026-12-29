# A21–A24 — resultados para a linha de inibidores de protease

Gerado por `codigo/19_inibidores_protease.py`. Todos os números saem de
`resultados/tpm_todas_bibliotecas.csv`; CG = ID-18, IM = média das 12 de
intestino médio.

---

## 1. O resultado central: o corpo gorduroso não tem bateria digestiva

Dos 320 genes com domínio tipo tripsina (PF00089), **59 carregam a bateria
digestiva do intestino** (>100 TPM lá), somando **113.565 TPM**.

> Esses mesmos 59 genes somam **12,4 TPM no corpo gorduroso — 0,01%** do que
> expressam no intestino médio.

Isso é um **negativo limpo e quantificado**: um inibidor dirigido às proteases
digestivas não encontra alvo expresso no corpo gorduroso. Qualquer efeito do
inibidor sobre este órgão tem de ser **indireto** — por via nutricional —, não
por inibição local. É a base para separar, no desenho experimental, efeito
direto de efeito sistêmico.

A família tipo tripsina no conjunto é 0,1× a do intestino. O que o corpo
gorduroso expressa desse domínio é outra coisa: proteases CLIP de melanização
(83,8×) e proteases tipo veneno (317×) — cascata imune, não digestão.

## 2. O corpo gorduroso é exportador de inibidores de protease

181 genes, **9.329 TPM = 0,93%** do transcriptoma. No conjunto a razão contra
o intestino é 1,03× — mas isso esconde a estrutura, porque as famílias se
separam nitidamente:

| família | n | TPM (CG) | razão CG/IM |
|---|---|---|---|
| serpina (PF00079) | 46 | 3.464 | 1,1 |
| **TIL / antitripsina-like** | 22 | 2.967 | **37,3** |
| Kazal | 42 | 2.764 | 2,6 |
| pró-domínio I29 | 33 | 1.451 | 0,4 |
| **pacifastina** | 5 | 115 | **52,7** |
| **α-2-macroglobulina** | 4 | 27 | **32,8** |
| **cistatina** | 4 | 78 | **16,3** |
| **Kunitz/BPTI** | 26 | 74 | **11,0** |

As famílias de inibidor **viesadas para o corpo gorduroso** (TIL, pacifastina,
α2M, cistatina, Kunitz) são exatamente as classes às quais pertencem os
inibidores usados em controle. Genes individuais de maior razão:

| gene | nome RefSeq | TPM (CG) | TPM (IM) | razão |
|---|---|---|---|---|
| `LOC142980378` | não caracterizado | 1.857 | **0,00** | só no CG |
| `LOC142982924` | leech-derived tryptase inhibitor C-like | 1.020 | 1,36 | 750 |
| `LOC142972827` | inducible metalloproteinase inhibitor protein | 860 | 7,15 | 120 |
| `LOC142983002` | não caracterizado | 475 | **0,00** | só no CG |
| `LOC142979903` | antichymotrypsin-1-like | 349 | 17,5 | 20 |

## 3. O aparato de percepção nutricional está presente, em nível de regulador

Todos os componentes do eixo insulina→TOR→tradução foram encontrados, em
abundância baixa, como se espera de componentes de sinalização e **não** de
efetores: `Rheb` 4,9 · `raptor` 4,4 · `rictor` 1,2 · `Lst8` 4,4 · `Tsc1` 4,4 ·
`InR` 5,0 · `Akt` 89,6 · `foxo` 10,0 · `S6k` 28,7 · `Thor` (4E-BP) 78,9.

Fatores **GATA** presentes e viesados para o corpo gorduroso: `Gata-beta` 24,5
(6,1×), `GATAd` 10,1 (8,4×). É a via pela qual, em *B. mori*, aminoácidos
controlam a transcrição de proteína de reserva.

⚠️ Nenhum receptor de hexamerina foi encontrado **por nome** na anotação. Não
se pode concluir ausência: pode ser um dos genes sem nome.

## 4. ⚠️ CORREÇÃO: a inferência sobre hormônio juvenil não se sustenta

O rascunho de 13/12 propôs que o perfil era "compatível com larva de último
ínstar com JH baixo", a partir da dominância de hexamerinas chamadas
*suprimíveis por hormônio juvenil*. **Dois achados desta rodada derrubam esse
argumento:**

1. Os nomes `BJHSP`/`AJHSP` desta anotação são **propagados pelo pipeline
   automático do NCBI** (o mesmo nome aparece em *Colias*, *Bombyx mandarina* e
   até no tricóptero *Hesperophylax*). A supressão por JH foi medida em
   *Trichoplusia ni* (Jones et al., 1993), não nesta espécie. O nome do gene,
   portanto, **não é evidência sobre o estado de JH aqui**.
2. `Kr-h1` — o gene de resposta direta a JH, o leitor canônico da via — está
   expresso a **82,4 TPM, ≈153× acima do intestino**. Isso argumenta que a
   sinalização por JH está **ativa**, não desligada.

Ao mesmo tempo, genes de resposta a 20-hidroxiecdisona estão elevados:
`Hr3` 109,6 (32,7×), `br` 55,3 (18,2×), `E78` 14,3 (356×).

**Conclusão honesta:** os dois eixos hormonais estão com genes de resposta
detectáveis e viesados para o corpo gorduroso. O dado **não permite** situar a
larva dentro do 5º ínstar, e a inferência de "JH baixo" deve ser retirada do
texto. O ínstar (5º) é agora registro de bancada, não inferência.

## 5. Candidatos

212 genes passam o critério duplo (>500 TPM no CG **e** acima de todas as 12
bibliotecas de intestino), somando **59,7%** do transcriptoma.
