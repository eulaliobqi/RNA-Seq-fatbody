# Estado do trabalho — 29/12/2026

> **29/12/2026.** Auditoria independente de veracidade de todo o projeto, com
> recálculo dos números a partir dos arquivos brutos: **sete defeitos reais**,
> todos corrigidos, três deles alterando números publicados (proteases
> digestivas, vias KEGG, e a contagem de ribossomais entre os 15 mais
> abundantes). Ver [`AUDITORIA.md`](AUDITORIA.md). O projeto foi publicado como
> repositório em https://github.com/eulaliobqi/RNA-Seq-fatbody

## Escopo

Caracterização descritiva do corpo gorduroso **apenas**, a partir de **uma única
biblioteca (ID-18)**. As 12 bibliotecas de intestino médio **não produzem nenhum
resultado**; o intestino médio aparece só como contexto da literatura publicada,
e a auditoria confere isso automaticamente.

Sem réplica não há expressão diferencial. Toda inferência nova desta sessão usa
uma unidade de replicação que existe: **o gene, não o animal**.

## Formato

Reescrito de Frontiers para **Elsevier**. Revista escolhida em **29/12/2026:
*Comparative Biochemistry and Physiology Part D: Genomics and Proteomics***
(CBPD). O guia dela e o do *J. Insect Physiol.* foram lidos na íntegra em
29/12/2026, pelo navegador (a ScienceDirect devolve 403 a busca automatizada).

O *J. Insect Physiol.* foi descartado pelo próprio guia: exige dado fisiológico
em trabalho de genômica funcional, e este manuscrito é só transcriptômico. O
registro do risco fica abaixo porque explica a troca.

### ⚠️ Risco de escopo, levantado pelo próprio guia

O guia diz que trabalhos de genômica funcional só são considerados se tratarem
diretamente de um problema fisiológico, e que **tipicamente devem conter dado
fisiológico, não apenas dado transcriptômico e bioinformática**. Diz ainda que
prioriza trabalhos que testam hipóteses fisiológicas amplas, e — na política
específica sobre pesticidas — que manuscritos que medem mudança transcriptômica
provavelmente **não são enviados para revisão**.

Este manuscrito é descritivo, só transcriptômico, sem nenhuma medida
fisiológica, e enquadrado em parte pelo controle por inibidores. Pelo texto do
guia, o risco de recusa na mesa seria alto. **Por isso a revista mudou para a
CBPD**, que aceita trabalho de genômica descritivo, ainda que peça que o
trabalho trate de uma questão fundamental e não seja puramente técnico.

### Métricas reais da revista, conferidas no guia

| exigência | guia da revista | manuscrito | situação |
|---|---|---|---|
| resumo | máx. **250** palavras | 248 | ok (os 200 que apareceram em busca são só para Methods Paper) |
| palavras-chave | **1 a 7** | 7 | ok — eram 8, saiu "serpin", redundante com "protease inhibitor" |
| destaques | **3 a 5**, máx. **85** caracteres | 5, máx. 78 | ok; falta enviar como arquivo editável com "highlights" no nome |
| **resumo gráfico** | **exigido na submissão**, ≥1328 px | **não existe** | ⚠️ pendente |
| limite de palavras do corpo | CBPD: **4.000–8.000** (fora as referências) | 8.217 | ⚠️ passa do teto; cortar ~220 palavras, ou mais se legendas e títulos de tabela contarem |
| limite de figuras/tabelas | **não há** para Regular Article; pede usar tabela com parcimônia e não duplicar o texto | 6 + **10** | ⚠️ 10 tabelas é muito; avaliar mover para suplementar |
| sombreamento em célula de tabela | **proibido** | removido em 29/12 | ok |
| estilo de referência | CBPD pede **numérico `[1]`, em ordem de aparição**, e **não** traz a cláusula de "qualquer estilo consistente" do *J. Insect Physiol.* | autor-data, alfabético | ⚠️ converter: renumerar por ordem de citação e trocar toda citação do corpo |
| toda referência citada, e vice-versa | exigido na lista de conferência | **37/37, nos dois sentidos** | ok (corrigido em 29/12) |
| dado de pesquisa | **Opção C: depósito e link no ato da submissão** | declaração diz "inserir na aceitação" | ⚠️ conflito: o link do SRA tem de existir **antes** de submeter |
| declaração de IA generativa | seção própria, texto prescrito, antes das referências | acrescentada em 29/12 | ok |
| unidades | SI | SI | ok |
| figuras | ≥300 dpi, ≥1063 px (coluna) e ≥2244 px (página), vetorial com fonte embutida | **7 figuras**, TIFF a 600 dpi (3.459–4.454 px) + PDF vetorial com fonte embutida, sem Type 3 | ok (refeitas em 29/12) |
| revisão | anônima simples | — | — |
| seções | CBPD lista Resumo, Introdução, Materiais e Métodos, Resultados, Discussão, Referências — **sem Conclusões** | há uma seção 5 Conclusões (156 palavras) | ⚠️ dobrar na Discussão |

| item | EN | PT |
|---|---|---|
| corpo do texto | 8.217 palavras | 9.078 |
| resumo | **248** (limite 250 das três revistas) | 311 (leitura interna) |
| figuras | 7 | 7 |
| tabelas | 10 | 10 |
| referências | **37**, todas verificadas e todas citadas | 37 |
| métodos / resultados | 11 / 14 seções | 11 / 14 |
| destaques | 5, máx. 78 caracteres (limite 80) | 5 |

## Auditoria

| script | resultado |
|---|---|
| `codigo/25_auditoria_manuscrito.py` | **159 verificações OK, 0 falhas** |
| `codigo/27_auditoria_PT.py` | **32 verificações OK, 0 falhas** |

A seção I confere o dN/dS contra `resultados/dnds/`: os cinco ω par a par, os
três extremos, a coerência entre CSV e JSON, e — o que importa mais — se a
afirmação de seleção purificadora é sustentada pelos valores, e se o critério de
exclusão está declarado. Sem essa última, mostrar 5 de 45 pares seria escolher
os que convêm. Ela também marca como falha qualquer menção a seleção positiva ou
neofuncionalização das cópias jovens, porque os dados dizem o contrário.

Distinção embutida: **"ainda não incorporado" não é "o texto contradiz os
dados"**. Se uma análise existe em CSV mas nenhum de seus números aparece no
texto, a auditoria imprime `PENDENTE` apontando o script que a incorpora, em vez
de somar falhas genéricas.

A auditoria PT deixou de fixar "5 tabelas, 5 figuras" e passou a comparar com o
próprio documento em inglês; e deixou de ler "v7.526" como separador de milhar.

## Referências (corrigido em 29/12/2026, segunda rodada)

A lista tinha três defeitos que nenhuma das 117 verificações anteriores olhava,
porque todas conferiam *números* e nenhuma conferia a *bibliografia*:

| defeito | antes | depois |
|---|---|---|
| entradas nunca citadas no corpo | **12** (11 de ferramenta + Benjamini & Hochberg) | 0 |
| citação no corpo sem entrada na lista | **1** (`Yang and Nielsen (2000)`, no método de dN/dS) | 0 |
| ordem da lista | **dois blocos alfabéticos**: 19 biológicas, depois 13 de ferramenta | uma única sequência |

Faltavam ainda quatro programas citados nos Métodos **sem referência nenhuma**:
FastQC, MultiQC, gffread e o próprio PAML. As cinco entradas novas (Andrews
2010, Ewels et al. 2016, Pertea & Pertea 2020, Yang & Nielsen 2000, Yang 2007)
tiveram os quatro DOI conferidos no Crossref. A versão do PAML (**4.10.10**) saiu
do `conda-meta` do ambiente `kerson-paper`, que é o que
`codigo/servidor/dnds_servidor.sh` ativa para rodar o `yn00` — não foi digitada.

A seção **J. REFERÊNCIAS** da auditoria passou a verificar as três coisas, nos
dois sentidos. A guarda foi testada negativamente: mover uma entrada para fora
de ordem faz a auditoria falhar e nomear o par trocado.

## Fonte única de verdade

`codigo/34_familias_canonicas.py` → `resultados/FAMILIAS_CANONICAS.csv`.
**Nenhuma família é definida em outro lugar.** As Tabelas 4, 8, 9 e 10 são
geradas de CSV pelos scripts 38, 39 e 40, não digitadas.

Regra que custou caro nesta sessão: **marcador de família sempre por domínio
Pfam, nunca por lista digitada.** Uma lista digitada à mão pôs
`LOC142979903` — que é uma **serpina** (`PF00079`) — entre as dez proteínas de
reserva, no lugar de `LOC142979613` (arilforina α, com os três domínios de
hemocianina). O erro só apareceu porque o "ortólogo" da serpina em *B. mori*
saiu como `serpin-9`. A auditoria agora confere que todo gene apresentado como
proteína de reserva carrega domínio de hemocianina.

## Análises concluídas nesta sessão

| análise | resultado |
|---|---|
| Filogenia ML (IQ-TREE 3.1.1) | Q.PFAM+F+R4, 63 seq × 668 col, logL −41.478,26; as 10 atribuições com SH-aLRT 95,5–100 / UFBoot 96–100 |
| Enriquecimento GO | 7.264 conjuntos; **525** GSEA + 670 ORA, 403 nos dois; assinatura inesperada de SRP/RE |
| KEGG | 7.211 genes com KO; **38** GSEA + 19 ORA após excluir mapas de doença humana (eram 79 e 49 antes da exclusão; o texto dizia 43, corrigido em 29/12) |
| Microssintenia | agrupamento de 57.766 pb, **159× mais compacto que o acaso** (p = 3,5 × 10⁻⁵); recuperado nas 5 outras espécies |
| Duplicação | **7 de 10 posteriores** à separação da linhagem; 9 de 10 em tandem |
| **dN/dS** | 5 de 45 pares utilizáveis (dS < 1); **ω de 0,0226 a 0,1475, mediana 0,0746, todos ≪ 1** → seleção purificadora |
| **Transcriptômica comparativa** | 4 espécies; ρ de Spearman 0,476–0,763, IC por bootstrap sobre genes |

### O achado principal da comparativa

Não é a família que muda entre espécies, é **qual parálogo carrega a carga**.
`LOC142979612` é só o 253º aqui, mas é o 8º, 7º, 4º e **1º** ortólogo mais
abundante em *B. mori*, *H. armigera*, *S. frugiperda* e *T. ni*. No sentido
inverso, `LOC142979283` é o 2º desta biblioteca (25.528 TPM) e cai para o
3.560º em *B. mori*. Casa com a duplicação recente: a capacidade de reserva foi
reconstruída sobre cópias novas.

**Ressalva declarada no texto:** ortologia 1:1 por melhor acerto recíproco é a
ferramenta errada para família de expansão recente. Dois dos dez genes
(`LOC142976188`, 99,55% idêntico a `LOC142976192`, e `LOC142979613`) não têm
parceiro 1:1 em nenhuma das quatro espécies. O padrão no nível da família é
robusto; as correspondências gene a gene são provisórias.

## Pendente

### Bloqueado por hardware
A **GPU do servidor caiu do barramento PCIe** (28/12, ~18h). `current_link_speed
= Unknown`, `current_link_width = 63` (0x3F) — o espaço de configuração devolve
`0xFFFF`. Sem erro AER registrado. A recuperação por software esgotou-se: o
`modprobe -r nvidia_drm` entrou em laço a 95% de CPU sem progredir e deixou o
módulo com refcount `-1`, o que bloqueia qualquer operação de módulo seguinte.
**Só sai com reinício**, e se o reinício não bastar, com corte de energia.
Script em `~/recupera_gpu.sh` (modo diagnóstico por padrão, `--executar` para agir).

Por isso ficaram de fora:
- predição estrutural (Boltz-2) dos 8 alvos, entre eles `LOC142980378` —
  o inibidor de protease mais abundante do órgão (1.857 TPM, 130ª posição) e
  **sem anotação**, que é o de maior valor científico;
- Foldseek contra o PDB e as métricas pLDDT/pTM, que dependem das estruturas.

Ao retomar, conforme a regra do projeto: `nvidia-smi -L` + teste curto de CUDA
**antes** de lançar carga, e um job de GPU por vez.

### Pendente de bancada (cada item marcado com `⚠` no manuscrito)
- de que tratamento veio a larva do ID-18;
- a posição dentro do 5º ínstar (alimentação ou vagância);
- se a dissecção separou o integumento (os dados dizem que não).

### Pendente de submissão
- BioProject / BioSample / acesso SRR a inserir na aceitação (pacote completo,
  md5 dos dois FASTQ conferidos contra o `md5sum.txt` da Macrogen);
- papéis CRediT por autor;
- fontes de financiamento e números de processo;
- escolher a revista e ajustar ao seu guia específico.

## Figuras refeitas (29/12/2026)

`codigo/41_figuras_revista.py` passou a ser o **único** gerador das sete
figuras, nos dois idiomas. Os scripts 22, 24 e a metade gráfica do 37 continuam
no repositório pelo histórico, mas escrevem em `figuras_v1/` e não
sobrescrevem mais nada.

Quatro defeitos reais foram achados nas figuras antigas, e nenhum deles era
estético:

1. **Número digitado à mão.** A Figura 2 trazia `n = 181` inibidores e a Figura
   5C trazia `0,11%` e posição `363` para as proteases digestivas — os valores
   de **antes** da correção das onze serpinas. O texto e a Tabela 4 já tinham
   sido corrigidos para 187, 0,0763% e posição 384; as figuras, não. Hoje
   nenhum número é digitado: tudo sai de `FAMILIAS_resumo.json` e dos CSV, e o
   script aborta se divergir.
2. **A Figura 4 era a árvore errada.** Desenhava `hexamerinas_nj.nwk`
   (neighbour-joining) enquanto o texto e a própria legenda descrevem a árvore
   de máxima verossimilhança do IQ-TREE, e afirmavam que os nós traziam
   SH-aLRT / bootstrap — que a figura não mostrava. Agora desenha
   `hexamerinas_ml.treefile`, com o suporte.
3. **Rótulo ambíguo.** Dois genes diferentes apareciam ambos como `BJHSP2`.
   Quem divide o nome de produto RefSeq recebe o locus entre parênteses.
4. **Forma.** PDF com fonte Type 3 (a Elsevier recusa), texto de 6,2 pt, paleta
   não segura para daltonismo e a Figura 6 fora da convenção de nome.

**Mudança de desenho, com base na literatura.** Weissgerber et al. (2015,
PLoS Biol, 10.1371/journal.pbio.1002128) e Streit & Gehlenborg (2014, Nat
Methods, 10.1038/nmeth.2807): barra serve para contagem e proporção; quando o
valor resume muitos pontos, mostre os pontos. Nos painéis A e B da Figura 5
isso não era cosmético — a barra dizia `n = 321` para as proteases tipo
tripsina, mas só **116** desses genes são detectados e os três maiores
respondem por **57,5%** do total. Agora cada gene é um ponto e o losango é o
total da família. As Figuras 1A (curva acumulada), 2 (proporção), 3B
(dispersão), 4 (árvore) e 6 (mapa genômico) já usavam a forma recomendada.

**Correção de número.** O manuscrito dizia que todo nó que atribui um gene a
uma classe marcou SH-aLRT 95,5–100 e UFBoot 96–100. Esses dois intervalos vêm
de conjuntos de nós diferentes. Sob um critério único e declarado — o menor
clado que contém o gene e ao menos uma referência nomeada de outra espécie,
que são seis nós — o intervalo é **SH-aLRT 95,1–100 e UFBoot 96–100**. O texto
e a legenda foram corrigidos, e a seção K da auditoria recalcula isso da
árvore.

### Figura 6 é nova (29/12/2026)

A seção 3.12 — enriquecimento GO e KEGG, a mais densa em números do artigo —
**não tinha figura nem tabela**, e a 3.11 (fração não anotada) também não. A
nova figura cobre as duas: (A) cobertura da anotação, (B) os dois testes de
enriquecimento um contra o outro, com o grupo secretório/RE destacado, e (C) as
14 vias KEGG enriquecidas pelos dois testes, já sem os mapas de doença humana.

Como o enriquecimento é citado na 3.12 e a sintenia só na 3.13, **a ordem de
aparição obrigou a renumerar**: enriquecimento é a Figura 6, sintenia passou a
ser a Figura 7. Conferido: a ordem de primeira citação no texto é 1→7 e todas
as sete são citadas.

**Mais um erro de rótulo corrigido.** O texto dizia "7.264 conjuntos do Gene
Ontology" nos Métodos e nos Resultados, mas **704 dos 7.264 são domínios Pfam**,
não termos GO (6.560 GO + 704 Pfam). O mesmo vale para os 403 significativos
pelos dois testes: 380 GO e 23 Pfam. Corrigido nos dois idiomas, com guarda na
seção K.

Conferido também, e **sem erro**: o "um gene em sete sem domínio e sem nome
informativo" da seção 3.9 dá 2.238/15.773 = 14,2% = 1 em 7,0 pela definição do
próprio projeto (`codigo/09`, bloco A16).

> **`artigo.md` está superado.** É o rascunho de 28/12, com numeração de
> figuras própria e sem as correções das duas passadas de auditoria. A versão
> que vale é o manuscrito em `manuscrito/conteudo*.js` → `.docx`. Não usar o
> `artigo.md` como fonte de número nenhum.

**Formatos.** Cada figura sai em PDF vetorial (fonte Arial embutida, nenhuma
Type 3), TIFF 600 dpi com compressão LZW e PNG 300 dpi para conferência.

## Reexecutar

```
python codigo/34_familias_canonicas.py     # fonte única de verdade, roda primeiro
python codigo/23_somente_corpo_gorduroso.py
python codigo/41_figuras_revista.py        # as SEIS figuras, nos dois idiomas
python codigo/31_destaques.py
python codigo/38_tabela_familias.py        # Tabela 4
python codigo/39_comparativa_manuscrito.py # Tabelas 8 e 9
python codigo/40_dnds_manuscrito.py        # Tabela 10 + 2.8 e 3.13
node manuscrito/build.js                   # sem argumento gera os dois idiomas
python codigo/25_auditoria_manuscrito.py   # 159 verificacoes OK, 0 falhas
python codigo/27_auditoria_PT.py            #  32 verificacoes OK, 0 falhas
```
