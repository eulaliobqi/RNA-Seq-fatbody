# Auditoria de veracidade — 29/12/2026

Auditoria independente de todo o projeto: cada número de destaque foi
**recalculado a partir dos arquivos brutos em `dados/`**, com código escrito do
zero para esta auditoria, sem reaproveitar nenhuma função de `codigo/`. O ponto
era justamente não deixar o projeto conferir a si mesmo: as rotinas
`25_auditoria_manuscrito.py` e `27_auditoria_PT.py` comparam o texto com os CSV,
mas não verificam se os CSV estão certos.

Resultado: **a grande maioria dos números confere exatamente.** Foram
encontrados **sete defeitos reais**, todos corrigidos nesta sessão, e dois deles
alteravam números publicados no manuscrito.

---

## 1. O que foi reconferido do zero e conferiu

Recalculado a partir de `dados/gene_counts.txt`, `gene_lengths.tsv`,
`gene_to_pfam.csv`, `gene_names_ncbi.csv`, `multiqc_general_stats.txt`,
`gene_counts.txt.summary` e `posicoes_hexamerinas.tsv`:

| afirmação | valor no texto | recalculado | |
|---|---|---|---|
| genes anotados | 15.773 | 15.773 | ✔ |
| genes detectados | 11.013 | 11.013 | ✔ |
| genes com TPM > 1 | 8.104 | 8.104 | ✔ |
| 10 mais abundantes | 14,35% | 14,35% | ✔ |
| 50 mais abundantes | 35,52% | 35,52% | ✔ |
| genes para 50% / 90% do TPM | 88 / 943 | 88 / 943 | ✔ |
| coeficiente de Gini | 0,9514 | 0,9514 | ✔ |
| entropia de Shannon H | 6,409 | 6,409 (nats) | ✔ |
| número efetivo exp(H) | 607 | 607,6 | ✔ |
| proteína de reserva | 10 genes, 6,60%, posição 1 | idem | ✔ |
| proteína ribossomal | 79 genes, 30,78%, posição 9 | idem | ✔ |
| proteína cuticular | 208 genes, 2,04%, posição 5 | idem | ✔ |
| músculo da parede corporal | 20 genes, 1,36%, posição 7 | idem | ✔ |
| inibidores de protease | 187 genes únicos, 9.346 TPM, 0,935% | 187 / 9.345,8 / 0,9346% | ✔ |
| as 11 famílias de inibidor, uma a uma | Tabela 4 | idem | ✔ |
| `LOC142980378` (inibidor sem anotação) | 1.857 TPM, posição 130 | idem | ✔ |
| pares brutos / pós-filtragem | 33.478.105 / 31.925.253 (95,36%) | idem | ✔ |
| duplicação R1 / R2, GC, comprimento | 86,6 / 87,2 / 47% / 146,4 nt | idem | ✔ |
| atribuição featureCounts | 51.917.334 (83,58%); 10,80% multi; 5,06% sem feature | idem | ✔ |
| agrupamento de 7 genes | 57.766 pb, 9 genes na janela, 5,90% do TPM | idem | ✔ |
| intervalos entre os 7 genes | 478 pb a 8.736 pb | idem (mín. 478, máx. 8.736) | ✔ |
| compactação | 159× a mediana nula | 9.185.454 / 57.766 = 159,0 | ✔ |
| dN/dS | 5 de 45 pares, ω 0,0226–0,1475, mediana 0,0746 | idem; mediana dos 5 confere | ✔ |
| ρ de Spearman, 4 espécies | 0,476–0,763, IC por bootstrap | idem | ✔ |
| posição dos ortólogos de `LOC142979612` | 8º, 7º, 4º, 1º | idem | ✔ |
| `LOC142979283` em *B. mori* | 3.560º | idem | ✔ |
| filogenia | 63 seq × 668 col, Q.PFAM+F+R4, logL −41.478,26 (ep 665,36) | idem, lido do `.iqtree` | ✔ |
| Met-ricas / arilforinas | 90× | 64.437,6 / 715,8 = 90,0 | ✔ |
| proteassoma no KEGG ORA | 36/40 genes, OR 110,3, q = 1,3 × 10⁻³⁴ | 36/40, 110,296, 1,26 × 10⁻³⁴ | ✔ |
| genes com KO / vias | 7.211 genes, 5.511 KO, 4.071 em 430 vias, 351 testáveis | idem | ✔ |
| resumo | 248 palavras (EN), 311 (PT) | idem | ✔ |
| destaques | 5, o mais longo com 78 caracteres | idem | ✔ |
| referências | 32, todas com DOI | 32; **os 32 DOI resolvem no Crossref** com primeiro autor e ano batendo | ✔ |

A regra central do projeto também foi testada diretamente: **nenhum dos dez
genes de proteína de reserva é serpina**, e os dez carregam domínio de
hemocianina (`PF00372`, `PF03722`, `PF03723`). `LOC142979903`, a serpina que já
entrara nessa lista uma vez, está fora. Confirmado gene a gene.

Sobre a entropia: o valor 6,409 está em **nats**, não em bits — é o que `exp(H)`
exige para dar o número efetivo de genes. O texto nunca diz "bits", então não há
erro de unidade; fica o registro porque o recálculo em bits dá 9,246.

---

## 2. Os sete defeitos encontrados

### 2.1 Onze serpinas contadas como proteases digestivas (**alterava o manuscrito**)

O conjunto "protease de tipo digestivo" é o único definido por **nome RefSeq**,
e com razão declarada: `PF00089` não distingue protease digestiva de protease de
melanização. Mas o padrão de busca incluía `chymotrypsin`, e
**`antichymotrypsin` casa com ele**. A exclusão era por `inhibitor`, palavra que
não aparece no nome dessas entradas.

Entraram onze antiquimotripsinas — serpinas (`PF00079`), isto é, **inibidores de
protease, o oposto exato de uma protease digestiva**. Os mesmos onze genes já
estavam contados na família "inibidor: serpina": eram contagem dupla.

Consequência direta: a protease digestiva apresentada como a mais abundante do
órgão, na posição 363, **era uma serpina** (`LOC142979903`,
`antichymotrypsin-1-like`, 349 TPM).

| | antes | depois |
|---|---|---|
| n de genes | 193 | **182** |
| TPM | 1.134 | **763** |
| % da biblioteca | 0,113% | **0,076%** |
| melhor posição | 363 (uma serpina) | **384** (`LOC142979967`, carboxipeptidase B) |

É exatamente o erro que a regra 1 do `CLAUDE.md` descreve, e que já tinha
acontecido uma vez com a lista de proteínas de reserva.

Corrigido em `codigo/34_familias_canonicas.py` e em
`codigo/23_somente_corpo_gorduroso.py` (ver 2.2), com a razão escrita no
critério que o próprio CSV publica. Propagado para o resumo, as seções 3.9, 4.1
e 5, a Tabela 4, os destaques e `abstract.md`, nos dois idiomas. O sentido do
argumento não muda — proteases digestivas continuam quase ausentes, e agora
**mais** ausentes do que o texto dizia.

### 2.2 A fonte única de verdade estava furada

`codigo/23_somente_corpo_gorduroso.py` mantinha uma **segunda definição
independente** da mesma família (linha 113), e
`codigo/25_auditoria_manuscrito.py` conferia o texto contra o CSV *dessa*
definição, não contra `FAMILIAS_CANONICAS.csv`. Por isso o erro 2.1 passou por
111 verificações sem acender nenhuma luz: as duas definições estavam igualmente
erradas, e a auditoria comparava uma com a outra.

Corrigido nos dois scripts, e a auditoria passou a **exigir que 23 e 34
concordem no número de genes** — se divergirem, falha.

### 2.3 "Nove dos 15 transcritos mais abundantes" (**alterava o manuscrito**)

A seção 3.3 afirmava que nove dos quinze transcritos mais abundantes são
proteínas ribossomais ou fatores de tradução. A Tabela 2 do próprio manuscrito
mostra **quatro**: `eEF1alpha1`, `RpS3A`, `RpL23` e `RpL7A`. Os outros onze são
proteínas de reserva (2), não caracterizados (3), `CPR21` e `CPR1` (cuticulares),
α-cristalina, troponina C, `Tua1` (tubulina) e `Hsc70-4` (chaperona).

O texto contradizia uma tabela do mesmo documento. Reescrito para quatro, com os
símbolos nomeados, e a frase passou a dizer o que o dado sustenta: o bloco
ribossomal se constrói por **amplitude** (79 genes), não por alguns transcritos
dominantes — que é, aliás, o argumento da seção.

### 2.4 KEGG: 43 vias onde o dado diz 38 (**alterava o manuscrito**)

A seção 3.11 dizia "43 pathways were enriched by the permutation test". O
`E03_resumo.json` diz 38, e a reexecução completa do `36_kegg.py` nesta sessão
confirma 38. São 79 antes de excluir os mapas de doença humana e de outros
reinos, e 38 depois. O número 43 não sai de lugar nenhum do pipeline atual.
Corrigido para 38 nos dois idiomas. ORA (19) e concordância (14) estavam certos.

### 2.5 O script do KEGG gravava os CSV antes de marcá-los

`36_kegg.py` imprimia "ficam nos CSV, com a marca", mas chamava `to_csv` nas
linhas 91 e 108 e só calculava a coluna `nao_se_aplica` na linha 128. **Nenhum
CSV publicado trazia a coluna**, de modo que ninguém conseguiria reproduzir a
contagem a partir dos arquivos do repositório — foi preciso reaplicar a regex à
mão para auditar o item 2.4. As duas chamadas foram movidas para depois da
marcação.

### 2.6 O gerador de manuscrito não era idempotente em português

`codigo/40_dnds_manuscrito.py` evita duplicar parágrafos comparando
`texto[:48]` com o conteúdo do arquivo. Mas o texto é gravado **escapado**
(`\uXXXX`). Em inglês, que é ASCII, as duas formas coincidem e a guarda
funciona; em português, com acento, **a guarda nunca casava** e os dois
parágrafos de dN/dS eram acrescentados de novo a cada execução.

Havia **quatro cópias** de cada um em `conteudo_pt2.js`. O corpo do texto em
português estava inflado em cerca de 600 palavras, e cada `node manuscrito/build.js`
piorava. As cópias excedentes foram removidas e a guarda passou a comparar a
forma escapada. Verificado: duas execuções seguidas agora dão o mesmo
documento (8.924 palavras).

### 2.7 "7 de 200.000 sorteios" eram 6

A seção 3.10 dizia que "only 7 of 200,000 draws were as compact or more". O
`teste_cluster7.py` calcula `p = (men + 1) / (N + 1)` e devolve
`p = 3,4999825 × 10⁻⁵`, logo `men = 6`. O sétimo do numerador é a **própria
observação somada ao nulo**, não um sorteio. Corrigido para 6, com a convenção
declarada na frase. O p-valor publicado (3,5 × 10⁻⁵) está certo.

### 2.8 Defeito de execução: os scripts quebravam no console padrão do Windows

Vinte e oito dos quarenta scripts imprimem acento ou `⚠` e morriam com
`UnicodeEncodeError` num console `cp1252`, que é o padrão do Windows. A
auditoria do manuscrito, por exemplo, abortava na seção 6 depois de já ter
passado por 111 verificações — e abortava com código de saída diferente de zero,
o que num CI passaria por falha de auditoria. Todos os 40 scripts receberam
três linhas que reconfiguram `sys.stdout` para UTF-8 quando possível. Deixaram
de depender de `PYTHONIOENCODING`.

---

## 3. Guardas acrescentados, para que não volte

Em `codigo/25_auditoria_manuscrito.py`:

1. nenhum gene do conjunto "protease digestiva" pode carregar domínio de serpina;
2. `23_somente_corpo_gorduroso.py` e `34_familias_canonicas.py` têm de concordar
   no número de genes da família;
3. os três números de KEGG do texto têm de sair de `kegg/E03_resumo.json`, e não
   de uma contagem anterior à exclusão dos mapas que não se aplicam a inseto;
4. a contagem de sorteios do teste de permutação é recalculada de
   `p × (N + 1) − 1`, para que o `+1` do numerador nunca volte a virar sorteio.

A auditoria passou de 111 para **117 verificações, 0 falhas**. A auditoria em
português segue com 32 verificações, 0 falhas.

---

## 4. O que ficou pendente, e por quê

~~**Onze das 32 referências não são citadas no corpo do texto.**~~
**RESOLVIDO em 29/12/2026, com a revista já escolhida (*J Insect Physiol*).** Ao
atacar isso a contagem subiu: eram **doze**, não onze — além dos onze artigos de
ferramenta, **Benjamini & Hochberg (1995)** também nunca era citada, embora o
procedimento apareça pelo nome nos Métodos. E a verificação no sentido inverso,
que não havia sido feita, achou mais dois defeitos:

- **`Yang and Nielsen (2000)` era citada no texto e não existia na lista.** Isso
  é mais grave que o anterior: uma citação sem entrada é erro de submissão em
  qualquer revista.
- **Quatro programas citados nos Métodos não tinham referência nenhuma:**
  FastQC, MultiQC, gffread e o próprio PAML — este último dá a versão de todos
  os outros programas e não dava a dele.
- **A lista estava em dois blocos alfabéticos**, 19 biológicas seguidas de 13 de
  ferramenta, resquício de quando as de ferramenta foram acrescentadas em bloco.
  Nenhuma revista Elsevier aceita isso.

A lista passou de 32 para **37 entradas**, em uma única sequência alfabética,
todas citadas, e toda citação do texto com entrada correspondente. Os quatro DOI
novos foram conferidos no Crossref. A versão do PAML (4.10.10) foi lida do
`conda-meta` do ambiente que `codigo/servidor/dnds_servidor.sh` ativa, não
digitada. A auditoria ganhou a seção **J. REFERÊNCIAS**, que verifica as três
coisas nos dois sentidos — e que foi testada negativamente, para não ser uma
guarda que nunca morde.

**`resultados/NUMEROS_MANUSCRITO.json` está obsoleto.** Nenhum script o lê e
nenhum número do manuscrito sai dele; ele guarda valores da fase anterior do
projeto (82 ribossomais, 207 cuticulares, 583 digestivas, 1,0%) que
**contradizem** os atuais. Foi deixado no lugar porque é registro histórico, mas
está marcado em `resultados/LEIAME.md` e não deve ser lido como se fosse a
contabilidade do artigo.

**`artigo.md` e `resultados/resumo_numerico.md` são da fase 1**, quando o
desenho ainda incluía a comparação com as 12 bibliotecas de intestino médio.
`resumo_numerico.md` traz números de comparação entre tecidos (1.649 mais altos,
884 mais baixos) que o escopo atual declara não existirem. Ambos estão
marcados como fase 1 e não alimentam o manuscrito.

**A predição estrutural continua bloqueada** pela GPU do servidor fora do
barramento PCIe (28/12). Nada no repositório depende dela.

---

## 5. Como refazer esta auditoria

```bash
python codigo/34_familias_canonicas.py      # fonte única de verdade, roda primeiro
python codigo/23_somente_corpo_gorduroso.py
python codigo/38_tabela_familias.py
python codigo/31_destaques.py
node  manuscrito/build.js
python codigo/41_figuras_revista.py         # as seis figuras, nos dois idiomas
python codigo/25_auditoria_manuscrito.py    # espera-se: 147 OK, 0 falhas
python codigo/27_auditoria_PT.py            # espera-se:  32 OK, 0 falhas
```

Os scripts de recálculo independente usados nesta auditoria não ficam no
repositório de propósito: uma auditoria que vira parte do projeto deixa de ser
independente na próxima vez. O que ficou são os quatro guardas da seção 3.


---

## Rodada de 29/12/2026 — as figuras

A auditoria anterior conferiu o texto e as tabelas contra os CSV, mas **não
olhou as figuras**. Olhando, duas delas publicavam número que o texto já tinha
corrigido:

| figura | trazia | valor conferido | origem do erro |
|---|---|---|---|
| Figura 2 | `n = 181` inibidores | **187** | `n_genes` digitado no script 24, linha 185 |
| Figura 5C | `0,11%` e posição `363` | **0,0763%** e posição **384** | `vals` e `ranks` digitados no script 24, linha 302 |

São os valores de antes da correção das onze serpinas. O texto, a Tabela 4 e o
`FAMILIAS_resumo.json` já diziam 187 / 0,0763% / 384 desde 28/12. A regra 2 do
projeto — nenhum número vai para o texto sem ser conferido no CSV — não estava
valendo dentro das figuras.

Um terceiro defeito é de natureza diferente: **a Figura 4 mostrava a árvore
errada**. Desenhava `hexamerinas_nj.nwk`, de neighbour-joining, enquanto os
Métodos, os Resultados e a própria legenda descrevem a árvore de máxima
verossimilhança do IQ-TREE (Q.PFAM+F+R4, lnL −41.478,26) e afirmavam que os nós
traziam SH-aLRT / bootstrap ultrarrápido. A figura não trazia suporte nenhum.
O arquivo certo, `hexamerinas_ml.treefile`, existia desde 28/12.

E uma correção de número: o manuscrito dizia SH-aLRT **95,5**–100 e UFBoot
96–100 para "todo nó que atribui um gene a uma classe". Os dois intervalos vêm
de conjuntos de nós diferentes (95,5 é o mínimo dos nós-pai; 96 é o mínimo dos
nós que unem o gene a uma referência). Sob um critério único — o menor clado
que contém o gene e ao menos uma referência nomeada de outra espécie, seis nós
— o intervalo é **95,1–100 e 96–100**. Corrigido no texto e na legenda.

### Guardas acrescentados (seção K da auditoria)

Recalculam da fonte, não do texto: 321 genes com domínio de tripsina, 116
detectados, 57,5% nos três maiores, 187 inibidores únicos, os seis nós de
atribuição e seu intervalo de suporte, e — para cada uma das seis figuras — a
existência do TIFF, do PDF e do PNG e a ausência de fonte Type 3 no PDF.
Testados negativamente: escondido o TIFF da Figura 6, a auditoria falha e
nomeia o arquivo.

### Segunda passada do mesmo dia — anotação, GO e KEGG

A pergunta que abriu esta passada foi: onde estão, no manuscrito, os resultados
de anotação, enriquecimento, GO e KEGG? Resposta: **só em texto corrido**.
A seção 3.12 é a mais densa em números do artigo inteiro e não tinha figura nem
tabela; a 3.11, sobre a fração não anotada, também não.

**Erro encontrado e corrigido.** Os Métodos e a seção 3.12 chamavam os 7.264
conjuntos testados de "conjuntos do Gene Ontology". Não são: **6.560 são termos
GO e 704 são domínios Pfam** — o script 28 sempre testou os dois juntos.
O mesmo valia para os 403 significativos nos dois testes: **380 GO e 23 Pfam**.
Corrigido nos dois idiomas.

**Renumeração obrigatória.** O enriquecimento é citado na seção 3.12 e a
sintenia só na 3.13. Pela ordem de aparição, o enriquecimento passou a ser a
**Figura 6** e a sintenia, a **Figura 7**. Conferido por leitura do `.docx`
pronto: a ordem de primeira citação no corpo é 1→7, sem salto, e as sete são
citadas.

**Dois números que pareciam errados e não estavam.** O `525` da seção 3.12 é
`q_BH < 0,05` **e** `NES > 0` (script 28, linha 145); recalcular só por `q_BH`
dá 617 e teria produzido uma correção falsa. O "um gene em sete sem domínio e
sem nome informativo" dá 2.238/15.773 = 14,2% = 1 em 7,0 pela definição do
próprio projeto (`codigo/09`, bloco A16); um regex mais estrito dá 1 em 5,2,
mas não é o critério usado no artigo.

**Dado estagnado no disco.** O `codigo/36_kegg.py` já gravava a coluna
`nao_se_aplica`, mas os CSV em `resultados/kegg/` eram anteriores à correção.
Reexecutado: a figura agora lê a marca do CSV em vez de repetir a regra.
As contagens não mudaram (38 / 19 / 14).

### Guardas acrescentados nesta passada

A seção K passou de seis para sete figuras e ganhou a conferência do
enriquecimento, toda recalculada da fonte: 7.264 = 6.560 GO + 704 Pfam;
525 / 670 / 403; dos 403, 380 GO e 23 Pfam; 38 / 19 / 14 vias KEGG com a marca
`nao_se_aplica` lida do CSV; e a cobertura da anotação (15.773 genes, 12.303
com Pfam, 5.583 com nome informativo, 2.238 sem nada).

### Um terceiro defeito do mesmo tipo, achado ao reconstruir o Word

O `manuscrito/build.js` trazia a **lista de figuras digitada**, e ela ainda
apontava para `fig_sintenia.png`. Depois da renumeração, o `.docx` saiu com
**seis imagens para sete legendas** e um marcador `[figura ausente]` no lugar
da sexta — sem erro, sem aviso. É a mesma falha que gerou os números errados
nas Figuras 2 e 5C: um valor digitado à mão onde havia uma fonte para ler.

Corrigido na raiz: o `build.js` agora **lê o diretório**, ordena por número e
**aborta** se a contagem não bater com a das legendas. Testado negativamente —
escondido o PNG da Figura 7, a construção para em vez de entregar um Word
incompleto. Guarda nova na seção K: o `.docx` de cada idioma tem de carregar
sete imagens, e o texto não pode conter o marcador de figura ausente.

**Resultado: 159 verificações OK, 0 falhas** (eram 147 na passada anterior e
121 antes das figuras). A auditoria do português segue em 32 OK, 0 falhas.
