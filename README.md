# Transcriptoma do corpo gorduroso de larva de *Anticarsia gemmatalis*

[![auditoria](https://img.shields.io/badge/auditoria-117%20%2B%2032%20OK%2C%200%20falhas-success)](AUDITORIA.md)
[![licença](https://img.shields.io/badge/c%C3%B3digo-MIT-blue)](LICENSE)
[![dados](https://img.shields.io/badge/dados%20e%20texto-CC%20BY%204.0-blue)](LICENSE-dados)

Caracterização descritiva do transcriptoma do **corpo gorduroso** de larva da
**lagarta-da-soja** (*Anticarsia gemmatalis*, Lepidoptera: Erebidae), a partir
de uma única biblioteca de RNA-Seq (ID-18), com todo o código, os dados
intermediários, as figuras e o manuscrito que saem dela.

**Manuscrito:** *Storage proteins and a broad endogenous protease-inhibitor
repertoire dominate the larval fat body transcriptome of Anticarsia gemmatalis.*
Eulálio G. D. dos Santos *et al.* — em preparação, formato Elsevier.

> ### O que ainda não está aqui
>
> **O texto do manuscrito fica retido até a aceitação na revista.** O artigo
> ainda não foi submetido e este repositório é público, então `manuscrito/`,
> `abstract.md` e `artigo.md` entram num commit posterior.
>
> **O que está aqui é tudo o que sustenta o texto:** todo o código, todos os
> dados de entrada, todos os resultados intermediários em CSV, as seis figuras,
> a árvore filogenética e a auditoria completa. Qualquer número do artigo pode
> ser reproduzido ou contestado a partir do que está neste repositório — é
> exatamente para isso que ele existe. Os achados estão resumidos na
> [seção 4](#4-os-achados) e os valores auditados em
> [`AUDITORIA.md`](AUDITORIA.md).

---

## Índice

1. [Para que serve este repositório](#1-para-que-serve-este-reposit%C3%B3rio)
2. [O problema biológico, em três parágrafos](#2-o-problema-biol%C3%B3gico-em-tr%C3%AAs-par%C3%A1grafos)
3. [O que os dados são — e o que eles não permitem](#3-o-que-os-dados-s%C3%A3o--e-o-que-eles-n%C3%A3o-permitem)
4. [Os achados](#4-os-achados)
5. [Mapa do repositório](#5-mapa-do-reposit%C3%B3rio)
6. [Como reproduzir, do zero](#6-como-reproduzir-do-zero)
7. [De onde vem cada arquivo de `dados/`](#7-de-onde-vem-cada-arquivo-de-dados)
8. [A regra que não se negocia](#8-a-regra-que-n%C3%A3o-se-negocia)
9. [Auditoria](#9-auditoria)
10. [Limitações declaradas](#10-limita%C3%A7%C3%B5es-declaradas)
11. [Pendências](#11-pend%C3%AAncias)
12. [Como citar, licença, contato](#12-como-citar-licen%C3%A7a-contato)

---

## 1. Para que serve este repositório

Três públicos, três portas de entrada:

| se você quer… | comece por |
|---|---|
| **entender o achado** | a [seção 4](#4-os-achados) deste README |
| **conferir os números** | [`AUDITORIA.md`](AUDITORIA.md), depois [`resultados/LEIAME.md`](resultados/LEIAME.md) |
| **rodar de novo** | a [seção 6](#6-como-reproduzir-do-zero) |
| **ler o artigo** | ainda não disponível — ver a caixa acima |

Tudo que aparece no manuscrito — cada número, cada tabela, cada figura — é
gerado por um script deste repositório a partir dos arquivos de `dados/`.
**Nenhum número foi digitado à mão no texto.** Duas rotinas de auditoria
(`codigo/25` e `codigo/27`) conferem isso automaticamente e saem com erro se o
texto divergir do CSV de origem.

---

## 2. O problema biológico, em três parágrafos

**O órgão.** O corpo gorduroso é, numa larva de inseto, ao mesmo tempo o fígado,
o tecido adiposo e boa parte do sistema imune. É ele que faz o metabolismo
intermediário, que estoca a reserva que vai bancar a metamorfose inteira (a pupa
não se alimenta) e que fabrica os efetores humorais de imunidade. Na prática: se
o intestino médio sofre um déficit, é o corpo gorduroso que absorve a conta.

**A praga.** *Anticarsia gemmatalis* é o principal desfolhador da soja no
Brasil. Uma linha inteira de pesquisa de controle se apoia em **inibidores de
protease** — proteínas da planta, ou transgenes, que bloqueiam as proteases
digestivas do intestino médio da lagarta e a fazem passar fome. O grupo que
gerou estes dados trabalha nessa linha.

**A pergunta deste trabalho.** O corpo gorduroso de *A. gemmatalis* nunca tinha
sido descrito transcricionalmente. Sem uma linha de base, não dá para saber o
que esse órgão faz quando o intestino é atacado — nem se ele tem, ele próprio,
um repertório de inibidores de protease capaz de interferir no mecanismo. Este
trabalho estabelece essa linha de base.

---

## 3. O que os dados são — e o que eles não permitem

> **Uma biblioteca. Uma larva. Sem réplica. Sem contraste.**

Isso é o fato mais importante do repositório e precisa estar claro antes de
qualquer número. A biblioteca ID-18 foi sequenciada junto com um experimento de
inibidores de tripsina em intestino médio, mas ficou **fora do desenho**
(`réplica = NA`, `incluir_desenho = 0`). Ela é um recorte, não um braço
experimental.

**O que isso proíbe.** Não existe expressão diferencial neste projeto. Não
existe *fold change*, não existe `padj`, não existe "gene superexpresso no corpo
gorduroso". As doze bibliotecas de intestino médio do mesmo experimento **não
produzem nenhum resultado aqui** — o intestino médio aparece apenas como
contexto da literatura publicada, e a auditoria confere automaticamente que
nenhuma comparação entre tecidos voltou ao texto.

**O que isso permite.** Descrição de uma biblioteca: quem é abundante, em que
proporção, de que família, com que domínio, em que posição do genoma, e como
isso se compara com bibliotecas públicas de corpo gorduroso de outras espécies.

**Como o projeto contorna a falta de réplica.** Onde foi preciso inferir, a
unidade de replicação usada é **o gene, não o animal** — que é uma unidade que
de fato existe neste conjunto:

- enriquecimento funcional testado contra o **ranque de abundância**, não contra
  um contraste, com permutação dos rótulos dos genes (10.000 permutações);
- compactação do agrupamento gênico testada por **permutação de posições
  genômicas** (200.000 sorteios);
- correlação entre espécies com **IC por bootstrap sobre os genes** ortólogos;
- seleção sobre as duplicatas por **dN/dS par a par** entre parálogos.

---

## 4. Os achados

### 4.1 O órgão é uma fábrica de proteína de reserva

Os **dois transcritos mais abundantes de toda a biblioteca** são proteínas de
reserva. Dez genes da superfamília da hemocianina somam **6,60% do TPM**, e o
primeiro deles sozinho faz 3,2%.

A atribuição de classe desses dez não saiu da anotação: ela se apoia em três
linhas independentes e mutuamente consistentes — **domínio Pfam**, **composição
de aminoácidos** (critério de Tojo) e **filogenia de máxima verossimilhança**
(IQ-TREE 3, Q.PFAM+F+R4, 63 sequências × 668 colunas, SH-aLRT 95,5–100 /
UFBoot 96–100). Duas das dez atribuições **contradizem o nome do produto RefSeq**.

### 4.2 Sete desses dez genes estão num mesmo agrupamento genômico

Sete ocupam **57.766 pb** de um único cromossomo, separados por intervalos de
478 pb a 8.736 pb, e apenas nove genes anotados de qualquer tipo cabem nessa
janela. Isso é **159× mais compacto que o acaso** (p = 3,5 × 10⁻⁵, 200.000
permutações), e o mesmo agrupamento é recuperado em cinco outros lepidópteros
com genoma em nível de cromossomo.

### 4.3 Mas as cópias são novas, e estão sob seleção purificadora

**Sete das dez duplicações são posteriores** à separação da linhagem de
*Helicoverpa* e *Spodoptera*; nove das dez estão em tandem. E o dN/dS par a par
não mostra nenhum sinal de seleção positiva: nos cinco pares utilizáveis
(dS < 1), **ω vai de 0,0226 a 0,1475, mediana 0,0746 — todos muito menores que
1**. São cópias extras mantidas pela *quantidade* de produto que fazem, não por
função nova.

### 4.4 Não é a família que muda entre espécies: é qual parálogo carrega a carga

Comparando com bibliotecas públicas de corpo gorduroso de quatro espécies
(ρ de Spearman 0,476–0,763), o gene `LOC142979612` é só o **253º** aqui, mas o
ortólogo dele é o 8º em *B. mori*, o 7º em *H. armigera*, o 4º em
*S. frugiperda* e o **1º** em *T. ni*. No sentido inverso, `LOC142979283` é o 2º
desta biblioteca e cai para o 3.560º em *B. mori*. Casa com a duplicação
recente: a capacidade de reserva foi reconstruída sobre cópias novas.

### 4.5 O resultado que interessa ao controle por inibidor de protease

O corpo gorduroso expressa **187 genes de inibidor de protease, em onze
famílias estruturais**, somando 0,935% do TPM — incluindo serpinas, Kazal, TIL e
Kunitz/BPTI, que são justamente as classes usadas como agentes de controle.
O inibidor mais abundante do órgão, `LOC142980378` (1.857 TPM, 130ª posição),
**não tem anotação funcional** — é o alvo de maior valor científico do conjunto.

Ao mesmo tempo, **as proteases de tipo digestivo quase não existem aqui**: 182
genes somando 0,076% do TPM, a mais abundante na 384ª posição. As enzimas que os
inibidores da dieta foram desenhados para inibir praticamente não são expressas
neste órgão — enquanto o mesmo domínio catalítico (`PF00089`) é usado
abundantemente para melanização.

### 4.6 A amostra tem integumento junto

Proteína cuticular responde por **2,04%** do TPM, `gene-CPR21` é o 5º transcrito
mais abundante e cutícula é o 2º termo GO mais enriquecido. A dissecção **não
separou o integumento**, e o texto trata a amostra como *corpo gorduroso com
integumento associado* — nunca como corpo gorduroso puro.

---

## 5. Mapa do repositório

```
.
├── README.md             você está aqui
├── AUDITORIA.md          auditoria de veracidade, 29/12/2026 — leia antes de confiar num número
├── ESTADO.md             estado da sessão e pendências
│                         (abstract.md e artigo.md: retidos, ver caixa no topo)
│
├── codigo/               tudo que gera resultado, numerado na ordem em que surgiu
│   ├── 01–21             análise original (perfil, enriquecimento, famílias, filogenia)
│   ├── 22–27             manuscrito, figuras e as duas auditorias
│   ├── 28–37             as análises pedidas na revisão do editor
│   ├── 34                ★ FONTE ÚNICA DE VERDADE das famílias gênicas
│   ├── 38–40             geram as Tabelas 4, 8, 9 e 10 direto dos CSV
│   └── servidor/         o que roda no servidor: sintenia, dN/dS, agregação comparativa
│
├── dados/                só leitura. origem de cada arquivo na seção 7
├── resultados/           um subdiretório por análise + LEIAME.md explicando cada arquivo
│   ├── FAMILIAS_CANONICAS.csv    ★ a contabilidade do artigo inteiro sai daqui
│   ├── somente_CG/       os CSV do escopo atual (só corpo gorduroso)
│   ├── enriquecimento/   GO: GSEA por ranque + ORA
│   ├── kegg/             KEGG: idem, com os mapas inaplicáveis marcados
│   ├── familias/         uma tabela por família gênica
│   ├── sintenia/ duplicacao/ dnds/ comparativa/ imunidade/
│
├── figuras_en/ figuras_pt/   as 7 figuras do manuscrito (.tif 600 dpi, .pdf vetorial, .png), nos dois idiomas
├── figuras_v1/               figuras da versão anterior, mantidas só pelo histórico
├── figuras/                  figuras da fase 1; histórico
├── filogenia/                sequências, alinhamento aparado, árvore ML e log do IQ-TREE
├── manuscrito/               ★ o entregável — RETIDO ate a aceitacao (caixa no topo)
├── submissao_SRA/            pacote pronto para o portal do NCBI
└── estrutura/                preparo da predição estrutural (bloqueada, ver seção 11)
```

### As 6 figuras

| | o que mostra |
|---|---|
| **Figura 1** | estrutura de abundância: curva de TPM acumulado, Gini, concentração |
| **Figura 2** | composição funcional da biblioteca por categoria |
| **Figura 3** | o repertório de proteína de reserva: expressão, composição, posição genômica |
| **Figura 4** | filogenia ML da superfamília da hemocianina, com os dez genes marcados |
| **Figura 5** | proteases e inibidores de protease, por família |
| **Figura 6** | microssintenia do agrupamento em seis genomas lepidópteros |

### As 10 tabelas

Resumo da biblioteca (1) · os 15 transcritos mais abundantes (2) · os dez genes
de reserva com as três linhas de evidência (3) · famílias de inibidor e de
protease (4) · genes de percepção de nutriente e resposta hormonal (5) ·
bibliotecas públicas usadas na comparação (6) · microssintenia (7) ·
transcriptômica comparativa (8) · posição de cada ortólogo nas outras espécies
(9) · dN/dS par a par (10).

---

## 6. Como reproduzir, do zero

### Ambiente

```bash
# Python 3.11+ (testado em 3.13)
pip install -r requirements.txt
# Node 18+ para o montador do manuscrito
npm install            # instala a dependência 'docx'
```

Ferramentas externas, só para refazer as etapas que rodaram no servidor:
`IQ-TREE 3.1.1`, `MAFFT 7.526`, `trimAl`, `DIAMOND`, `PAML/yn00`,
`InterProScan`, `KofamScan`. **Nenhuma delas é necessária** para reproduzir o
manuscrito: as saídas estão versionadas em `filogenia/` e `dados/`.

### A ordem importa

`34` define as famílias; tudo que vem depois lê dele. Rodar fora de ordem produz
números inconsistentes, não um erro.

```bash
python codigo/34_familias_canonicas.py      # ★ fonte única de verdade, roda primeiro
python codigo/23_somente_corpo_gorduroso.py # perfil da biblioteca
python codigo/41_figuras_revista.py         # as 7 figuras, EN e PT
python codigo/31_destaques.py               # os 5 destaques, dos CSV
python codigo/38_tabela_familias.py         # Tabela 4
python codigo/39_comparativa_manuscrito.py  # Tabelas 8 e 9
python codigo/40_dnds_manuscrito.py         # Tabela 10 + seções 2.8 e 3.13

node  manuscrito/build.js                   # sem argumento, gera os dois idiomas

python codigo/25_auditoria_manuscrito.py    # espera-se: 117 OK, 0 falhas
python codigo/27_auditoria_PT.py            # espera-se:  32 OK, 0 falhas
```

**As quatro últimas linhas ainda não rodam neste repositório**, porque dependem
de `manuscrito/`, que está retido até a aceitação (ver a caixa no topo). As três
primeiras — que são as que produzem os números — rodam normalmente, e é delas
que sai `resultados/FAMILIAS_CANONICAS.csv`, a contabilidade do artigo inteiro.

Os scripts `38`, `39` e `40` **reescrevem** `manuscrito/conteudo*.js` no lugar e
são idempotentes: rodar duas vezes dá o mesmo arquivo. (Nem sempre foi assim —
ver [AUDITORIA.md §2.6](AUDITORIA.md).)

Os scripts `05` e `10` consultam o NCBI e gravam cache em `dados/`; rodam uma vez
só e podem ser pulados, porque o cache está versionado.

### Rodar o pipeline completo da fase 1

Os scripts `01`–`21` recalculam tudo desde `gene_counts.txt`, inclusive a matriz
de TPM de que `34` depende:

```bash
python codigo/01_perfil_corpo_gorduroso.py   # gera resultados/tpm_todas_bibliotecas.csv
python codigo/02_anotacao_enriquecimento.py
# … 03 a 21, na ordem
```

O enriquecimento (`28`) e o KEGG (`36`) são os mais demorados (permutação);
contam alguns minutos cada.

### `go-basic.obo`

É um download público de ~32 MB, não versionado aqui. Se precisar refazer a
nomeação dos termos GO:

```bash
curl -L -o dados/go-basic.obo https://purl.obolibrary.org/obo/go/go-basic.obo
```

---

## 7. De onde vem cada arquivo de `dados/`

Todos são **somente leitura**. Nenhum script escreve em `dados/`, exceto os dois
que gravam cache do NCBI (`05`, `10`).

| arquivo | origem |
|---|---|
| `gene_counts.txt`, `.summary` | `featureCounts v2.1.1 -s 2`, 13 bibliotecas, contra `GCF_050436995.1` |
| `gene_lengths.tsv` | comprimento efetivo por gene, do mesmo featureCounts |
| `salmon_ID-18_quant.sf` | Salmon ISR, quantificação independente para conferência cruzada |
| `multiqc_general_stats.txt` | MultiQC sobre o FastQC das 13 bibliotecas |
| `leituras_ID18.txt`, `md5_ID18_*.txt` | contagem bruta e md5 dos FASTQ, conferidos contra o `md5sum.txt` da Macrogen |
| `gene_to_pfam.csv` | InterProScan sobre o proteoma representativo (14.238 proteínas) |
| `gene_to_go_curado.csv` | termos GO do mesmo InterProScan |
| `gene_names_ncbi.csv` | nomes de produto RefSeq, via NCBI datasets |
| `proteina_para_gene.tsv`, `mapa_gene_proteina.json` | mapa proteína ↔ gene |
| `ko_significativos.tsv` | KofamScan contra os 28.036 HMM do KOfam, acima do limiar adaptativo de cada KO |
| `ko_para_via.tsv`, `vias_kegg.tsv` | mapeamento KO → via, da API do KEGG |
| `posicoes_hexamerinas.tsv` | coordenadas dos 12 genes da superfamília, do GFF de referência |
| `sintenia_bruta.json`, `teste_sintenia.json`, `teste_cluster7.json` | saídas de `codigo/servidor/`, rodadas no servidor |
| `sra_*.csv`, `sra_*.json` | busca e triagem das bibliotecas públicas de corpo gorduroso (Tabela 6) |
| `genomas_referencia.tsv` | os seis genomas usados na sintenia e na ortologia |
| `reserva_canonica.txt` | os dez genes de reserva, saída de `34` |
| `proteinas_selecionadas.faa` | sequências dos alvos da predição estrutural |
| `REGISTRO_BANCADA.md` | **registro de bancada**, informado pelo autor; não é inferência dos dados |

Genomas de referência (NCBI datasets): `GCF_050436995.1` *A. gemmatalis* ·
`GCF_030269925.1` *B. mori* · `GCF_030705265.1` *H. armigera* ·
`GCF_023101765.2` *S. frugiperda* · `GCF_003590095.1` *T. ni* ·
`GCF_014839805.1` *M. sexta*.

---

## 8. A regra que não se negocia

> **Marcador de família sempre por domínio Pfam. Nunca por nome de gene, nunca
> por lista digitada à mão.**

Não é preciosismo metodológico: é a lição de dois erros reais deste projeto.

**Primeiro.** Na anotação RefSeq `GCF_050436995.1`, quase todo gene se chama
`gene-LOC1429xxxxx`. Um filtro por `gene-Try*` ou por `"lipase"` casa com **zero
genes** e devolve uma figura em branco — **sem levantar erro nenhum**. Já
aconteceu uma vez.

**Segundo.** Uma lista digitada à mão pôs `LOC142979903` entre as dez proteínas
de reserva. `LOC142979903` é uma **serpina** (`PF00079`). O erro só apareceu
porque o "ortólogo" dela em *B. mori* saiu como `serpin-9`. Hoje a auditoria
exige que todo gene apresentado como proteína de reserva carregue domínio de
hemocianina.

**Terceiro, encontrado na auditoria de 29/12/2026.** O mesmo erro, de novo, pelo
outro lado: `antichymotrypsin` casa com o padrão `chymotrypsin` e não diz
"inhibitor". Onze serpinas entraram na bateria de proteases digestivas e uma
delas aparecia como "a protease digestiva mais abundante do órgão". Ver
[AUDITORIA.md §2.1](AUDITORIA.md).

Consequência prática: **`codigo/34_familias_canonicas.py` é o único lugar onde
uma família é definida.** Cada definição publica, no próprio CSV, o critério que
a produziu. Onde não existe domínio diagnóstico (ribossomais, cuticulares,
proteases digestivas), o critério é o nome RefSeq e isso **vem escrito na
saída**, com a razão.

---

## 9. Auditoria

Duas camadas.

**Automática, a cada execução.** `codigo/25_auditoria_manuscrito.py` abre o
`.docx` montado e confere, número por número, se cada valor do texto está no CSV
que deveria tê-lo produzido — 117 verificações. `codigo/27_auditoria_PT.py` faz
o mesmo para a versão em português e, além disso, compara os dois idiomas entre
si — 32 verificações. **As duas saem com código de erro se algo divergir.**

Elas também verificam coisas que não são números:

- que nenhum resultado próprio de intestino médio, nenhuma razão entre tecidos e
  nenhuma estatística de expressão diferencial voltou ao texto;
- que todo gene apresentado como proteína de reserva carrega domínio de
  hemocianina, e que nenhum gene do conjunto de proteases digestivas carrega
  domínio de serpina;
- que a afirmação de seleção purificadora é de fato sustentada pelos ω, e que o
  critério de exclusão dos pares está declarado — sem isso, mostrar 5 de 45
  pares seria escolher os que convêm;
- que as pendências declaradas continuam marcadas com `⚠` no texto.

Distinção embutida: **"ainda não incorporado" não é "o texto contradiz os
dados"**. Se uma análise existe em CSV mas nenhum de seus números chegou ao
texto, a auditoria imprime `PENDENTE` apontando o script que a incorpora, em vez
de somar falhas genéricas.

**Independente, 29/12/2026.** [`AUDITORIA.md`](AUDITORIA.md) registra uma
auditoria feita **de fora**: todo número de destaque foi recalculado a partir dos
arquivos brutos de `dados/`, com código escrito do zero, sem reaproveitar nenhuma
função de `codigo/` — porque as rotinas 25 e 27 conferem o texto contra os CSV,
mas não conferem se os CSV estão certos. Os 32 DOI das referências também foram
resolvidos no Crossref.

Resultado: a grande maioria dos números confere exatamente; **sete defeitos
reais** foram encontrados e corrigidos, três deles alterando números publicados.
Leia `AUDITORIA.md` antes de confiar num número que você tenha visto numa versão
anterior deste repositório.

---

## 10. Limitações declaradas

Estão na seção 4.5 do manuscrito, não escondidas:

1. **Uma biblioteca, um animal, sem réplica.** Tudo é descritivo. A variação
   entre indivíduos é desconhecida e não estimável a partir destes dados.
2. **A amostra é corpo gorduroso com integumento associado**, não corpo
   gorduroso puro (seção 4.6).
3. **Ortologia 1:1 por melhor acerto recíproco é a ferramenta errada para uma
   família de expansão recente.** Dois dos dez genes — `LOC142976188`, 99,55%
   idêntico a `LOC142976192`, e `LOC142979613` — não têm parceiro 1:1 em nenhuma
   das quatro espécies. O padrão no nível da família é robusto; **as
   correspondências gene a gene são provisórias**, e o texto diz isso.
4. **40 dos 45 pares de dN/dS são inutilizáveis** por saturação dos sítios
   sinônimos (dS ≥ 1). Os cinco apresentados são justamente as duplicatas
   recentes, e o critério de exclusão está declarado no texto.
5. **Mapas KEGG com nome de doença humana ou de outro reino foram excluídos da
   interpretação**, não apagados: aparecem enriquecidos por compartilharem
   conteúdo gênico de fosforilação oxidativa, ribossomo e proteassoma, não por
   nenhum processo presente numa lagarta. Ficam marcados nos CSV.
6. **Com 10.000 permutações, o menor p atingível é 1 × 10⁻⁴**, e depois da
   correção BH os q do GO saturam em 2,3 × 10⁻³. Valores nesse piso devem ser
   lidos como "no limite de resolução da permutação", não como probabilidade
   precisa — e o texto diz isso.

---

## 11. Pendências

**De bancada** (cada item marcado com `⚠` no manuscrito):

- de que tratamento veio a larva da ID-18;
- a posição **dentro** do 5º ínstar — em alimentação ou em vagância. Importa,
  porque a síntese de proteína de reserva se desliga na vagância;
- se a dissecção separou o integumento. Os dados dizem que não.

*Resolvido em 28/12/2026:* a larva estava no **5º ínstar** — informação do autor,
registrada em `dados/REGISTRO_BANCADA.md`. É registro de bancada, não inferência.

**Bloqueado por hardware.** A predição estrutural (Boltz-2) dos 8 alvos não
rodou: a GPU do servidor caiu do barramento PCIe em 28/12/2026. Entre os alvos
está `LOC142980378`, o inibidor de protease mais abundante do órgão e sem
anotação — o de maior valor científico. Dependem dela também o Foldseek contra o
PDB e as métricas pLDDT/pTM. Ver `ESTADO.md` e
`codigo/servidor/recupera_gpu.sh`. **Nada no repositório depende dessa etapa.**

**De submissão.**

- acessos BioProject / BioSample / SRR, a inserir na aceitação (o pacote está
  pronto em `submissao_SRA/`, com os md5 dos dois FASTQ conferidos);
- papéis CRediT por autor;
- fontes de financiamento e números de processo;
- escolher a revista (a família indicada é *J Insect Physiol* / *Insect Biochem
  Mol Biol* / *Comp Biochem Physiol*) e ajustar ao guia específico dela — o que
  inclui citar no texto os 11 artigos de ferramenta que hoje só aparecem na lista
  de referências. Ver [AUDITORIA.md §4](AUDITORIA.md).

---

## 12. Como citar, licença, contato

### Citar

Enquanto o artigo não sai, cite o repositório — ver [`CITATION.cff`](CITATION.cff).

### Licença

| o que | licença |
|---|---|
| código em `codigo/` e `manuscrito/build.js` | [MIT](LICENSE) |
| dados, resultados, figuras e texto do manuscrito | [CC BY 4.0](LICENSE-dados) |

Os genomas de referência e as bibliotecas públicas de RNA-Seq usadas na
comparação são do NCBI e seguem as condições de origem; os acessos estão na
seção 7 e na Tabela 6 do manuscrito.

### Transparência

Figuras, código e a primeira versão do manuscrito foram preparados com apoio de
um assistente de programação por IA (Claude, Anthropic). **Todos os dados,
resultados numéricos e citações da literatura foram verificados pelos autores
contra as fontes primárias** — e, em 29/12/2026, reverificados de forma
independente a partir dos arquivos brutos ([`AUDITORIA.md`](AUDITORIA.md)).

### Contato

Eulálio G. D. dos Santos — Departamento de Bioquímica e Biologia Molecular,
Universidade Federal de Viçosa, Viçosa, Minas Gerais, Brasil.
Correspondência pelo endereço institucional indicado no manuscrito.

### Projetos irmãos

- `nova-analise-GORE3` — intestino médio de larva, 12 bibliotecas, com desenho.
- `RNA-Seq-pupa-gore3` — pupa, 12 bibliotecas, 4 grupos.
- `interacao-rna-seq` — integração larva × pupa. **Não misturar com este
  projeto:** o que é de larva × pupa vai para lá.
