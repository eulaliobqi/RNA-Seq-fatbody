# `resultados/` — o que é cada arquivo, e qual script o produz

Este diretório tem duas camadas: a **fase atual** (só corpo gorduroso, é o que
alimenta o manuscrito) e a **fase 1** (ainda com a comparação entre tecidos, mantida
por histórico). Elas convivem no mesmo lugar e **não devem ser lidas juntas**.

---

## ★ A fonte única de verdade

| arquivo | script | o que é |
|---|---|---|
| `FAMILIAS_CANONICAS.csv` | `34` | **a contabilidade do artigo inteiro sai daqui.** Uma linha por família gênica, com `n_genes`, `TPM`, `pct_biblioteca`, o gene mais abundante, a posição dele e — isto importa — o **critério** que definiu a família |
| `FAMILIAS_resumo.json` | `34` | total de inibidores contando cada gene uma única vez (187 genes, 0,935%) |

Nenhuma família é definida em outro lugar. As Tabelas 4, 8, 9 e 10 do manuscrito
são geradas destes arquivos pelos scripts `38`, `39` e `40`, não digitadas.

---

## Fase atual — alimenta o manuscrito

### `somente_CG/` — o perfil da biblioteca (script `23`)

| arquivo | conteúdo |
|---|---|
| `perfil_geral.json` | os números do resumo da biblioteca: genes detectados, concentração, Gini, Shannon, número efetivo de genes |
| `top15.csv` | os 15 transcritos mais abundantes → **Tabela 2** |
| `composicao.csv` | composição funcional por categoria → **Figura 2** |
| `comp_*.csv` | uma tabela por categoria da composição |
| `inibidores.csv`, `inibidores_todos.csv`, `inib_*.csv` | inibidores de protease por família → **Tabela 4**, **Figura 5A** |
| `proteases.csv`, `proteases_digestivas.csv` | proteases por família → **Figura 5B, C** |

### `enriquecimento/` — Gene Ontology (scripts `28`, `03`)

`B01_gsea_ranque_tpm.csv` (GSEA por ranque de TPM, 10.000 permutações) ·
`B02_ora_fisher.csv` (sobre-representação por Fisher, foreground TPM ≥ 100) ·
`B03_resumo.json` (7.264 conjuntos testados; 525 GSEA + 670 ORA, 403 nos dois).

### `kegg/` — vias KEGG (script `36`)

`E01_kegg_gsea.csv` · `E02_kegg_ora.csv` · `E03_resumo.json`
(7.211 genes com KO, 351 vias testáveis; **38** GSEA + 19 ORA, 14 nos dois).

Os dois CSV trazem a coluna **`nao_se_aplica`**, que marca os mapas nomeados por
doença humana ou por organismo de outro reino. Eles ficam marcados, não
apagados: aparecem enriquecidos por compartilharem conteúdo gênico de
fosforilação oxidativa, ribossomo e proteassoma, não por processo presente numa
lagarta. **Os 38 e os 19 já são pós-exclusão** — antes dela eram 79 e 49.

### `familias/` — uma tabela por família gênica (scripts `08`, `19`, `33`)

`A9_hexamerinas_reserva.csv`, `A10`–`A15` (lipoforina, vitelogenina, hormônio
juvenil, imunidade, cuticulares, detoxificação, proteases), `A21_*`
(as onze famílias de inibidor), `A22_*` (proteases), `A23_*` (eixo nutricional),
`REF_ribossomo.csv`, `REF_proteassoma.csv`.

### `sintenia/`, `duplicacao/`, `dnds/`, `comparativa/`

| arquivo | script | conteúdo |
|---|---|---|
| `sintenia/F01_microssintenia.csv` | `37` | o agrupamento nos seis genomas → **Tabela 7**, **Figura 6** |
| `duplicacao/D01`–`D04` | `35` | divergência entre parálogos, idade das duplicações, arranjo genômico |
| `dnds/H01_dnds_pares.csv` | `servidor/dnds_servidor.sh` + `40` | os 45 pares; as colunas `dS` e `dS_saturado` dizem quais são utilizáveis → **Tabela 10** |
| `dnds/H02_resumo.json` | `40` | 5 de 45 pares utilizáveis, ω mediano 0,0746 |
| `dnds/reserva_codon.phy` | — | alinhamento de códons que entrou no yn00 |
| `comparativa/G01_correlacao.csv` | `39` | ρ de Spearman contra as quatro espécies, com IC por bootstrap → **Tabela 8** |
| `comparativa/G02_reserva_entre_especies.csv` | `39` | onde cada ortólogo se posiciona nas outras espécies → **Tabela 9** |
| `comparativa/pares_*.csv` | `39` | os pares 1:1 por melhor acerto recíproco, espécie por espécie |

### Outros da fase atual

| arquivo | script | conteúdo |
|---|---|---|
| `A17_hexamerinas_classificadas.csv` | `09`, `17` | composição de aminoácidos dos dez genes → **Tabela 3** |
| `A20_atribuicao_hexamerinas.csv` | `17` | classe por composição, uma linha por gene |
| `A20b_hexamerinas_com_comprimento.csv` | `17` | idem, com o comprimento da proteína (a ressalva do modelo gênico estendido) |
| `A16_abundantes_sem_anotacao.csv` | `06` | os abundantes sem anotação funcional |
| `A21_inibidores_protease.csv`, `A22_proteases.csv` | `19` | inibidores e proteases, visão geral |
| `A25_zscore_cao_jiang.csv` | `20` | comparação com o conjunto de referência de Cao & Jiang (2017) |
| `estatisticas_sequenciamento.{csv,json}` | `29` | → **Tabela 1** |
| `imunidade/` | `33` | domínios de imunidade |
| `citacoes/metodos_verificados.tsv` | — | as citações de ferramenta conferidas no Crossref/PubMed em 28/12/2026 |
| `ACHADOS_INIBIDORES.md`, `CORRECOES_AUDITORIA.md` | — | notas de trabalho |

---

## ⚠ Fase 1 — histórico, **não alimenta o manuscrito**

Estes arquivos são anteriores a 28/12/2026, quando o desenho ainda incluía a
comparação com as doze bibliotecas de intestino médio. **O escopo atual declara
que essa comparação não produz resultado**, e a auditoria confere que nenhum
número dela voltou ao texto. Ficam aqui porque são registro, não porque valham
como resultado.

| arquivo | por que não usar |
|---|---|
| `NUMEROS_MANUSCRITO.json` | **obsoleto.** Nenhum script o lê. Guarda valores que **contradizem** os atuais: 82 ribossomais (hoje 79), 207 cuticulares (208), 583 proteases digestivas a 1,0% (182 a 0,076%), Kazal com 42 genes (45). Não é a contabilidade do artigo — essa é `FAMILIAS_CANONICAS.csv` |
| `resumo_numerico.md` | traz números de comparação entre tecidos (1.649 mais altos, 884 mais baixos no corpo gorduroso) que o escopo atual declara não existirem |
| `corpo_gorduroso_vs_intestino.csv` | razão de TPM entre tecidos; sem réplica, não sustenta inferência |
| `genes_altos_corpo_gorduroso.csv`, `genes_baixos_corpo_gorduroso.csv` | idem |
| `enriquecimento_go_*.csv`, `enriquecimento_pfam_*.csv` | enriquecimento sobre aqueles conjuntos entre tecidos. O enriquecimento do manuscrito é outro: `enriquecimento/`, contra o ranque de abundância |
| `tpm_todas_bibliotecas.csv` | **exceção: este continua em uso.** É a matriz de TPM das 13 bibliotecas, produzida por `01`, e a coluna `ID-18` é a entrada de `34`. As outras 12 colunas é que não produzem resultado |
| `A1`–`A6`, `A9_A15`, `top50_*`, `A2_concentracao_*`, `A3_classes_*`, `A5_*` | análise da fase 1; vários foram refeitos em `somente_CG/` |

A mesma ressalva vale, fora deste diretório, para `figuras/` (figuras da fase 1).
As figuras do manuscrito são as de `figuras_en/` e `figuras_pt/`. O rascunho da
fase 1 (`artigo.md`) está retido junto com o texto do manuscrito — ver a caixa no
topo do [`../README.md`](../README.md).

---

Ver [`../AUDITORIA.md`](../AUDITORIA.md) para o que foi reconferido de fora, e
[`../README.md`](../README.md) seção 6 para a ordem de execução.
