# Filogenia das hexamerinas

## Estado: **resolvida localmente**; a versão de máxima verossimilhança é opcional

| arquivo | o que é |
|---|---|
| `hexamerinas.faa` | 63 sequências: 10 de *A. gemmatalis* + 53 de referência (`codigo/15`) |
| `hexamerinas_alinhadas.faa` | alinhamento FAMSA, 1.807 colunas |
| `hexamerinas_nj.nwk` | árvore NJ com bootstrap de 200 réplicas (`codigo/16`) |
| `RODAR_NO_SERVIDOR.sh` | refaz por máxima verossimilhança (MAFFT + trimAl + IQ-TREE 2) |

## O que a árvore resolveu

Três linhas independentes de evidência concordam para todos os dez genes:
domínio Pfam, composição de aminoácidos e vizinhança filogenética.

| gene | TPM | composição diz | árvore diz (vizinho nomeado) | bootstrap |
|---|---|---|---|---|
| `LOC142979297` | 31.900 | muito rica em Met | *S. exigua* moderadamente rica em Met | 100% |
| `LOC142979283` | 25.528 | moderadamente rica em Met | *S. exigua* moderadamente rica em Met | 100% |
| `LOC142976192` | 3.514 | muito rica em Met | *S. exigua* / *M. sexta* **rica em Met** | 100% |
| `LOC142979323` | 2.166 | moderadamente rica em Met | *S. exigua* moderadamente rica em Met | 100% |
| `LOC142976188` | 1.329 | muito rica em Met | *S. exigua* / *M. sexta* **rica em Met** | 100% |
| `LOC142979310` | 861 | fora dos limiares | **ligante de riboflavina** (*S. exigua*, *C. cephalonica*) | 100% |
| `LOC142979612` | 713 | arilforina | arilforina α de *H. armigera* | 100% |
| `LOC142979311` | 7,5 | fora dos limiares | arilforina β de *H. armigera* | 100% |
| `LOC142979613` | 3,2 | arilforina | arilforina α de *T. ni* | 100% |
| `LOC142979614` | 0,6 | fora dos limiares | arilforina α de *T. ni* | 100% |

### Três ganhos sobre a versão anterior

1. **`LOC142979310` (AJHSP1) é uma hexamerina ligante de riboflavina**, a
   quinta classe de Burmester (2015). A composição não a classificava; a árvore
   sim, com 100% de bootstrap, agrupando-a com as ligantes de riboflavina de
   *S. exigua* e *C. cephalonica* e com os ortólogos AJHSP1 de *Colias*.
2. **`LOC142979614` é arilforina**, apesar de só 7,74% de aromáticos. A árvore
   a coloca com as arilforinas α de *T. ni* a 100% de bootstrap. Isso **confirma
   a suspeita de modelo gênico errado**: a proteína tem 1.227 aa contra ~700 das
   demais, e os ~500 resíduos excedentes diluem a fração de aromáticos. O gene é
   arilforina; a anotação é que está longa demais.
3. **`LOC142979612`, sem nome no RefSeq, é arilforina** — confirmado por
   composição (18,75%) *e* por árvore (100%).

### Ressalva de método

NJ sobre distância-p corrigida por Poisson não substitui máxima verossimilhança.
É suficiente para **atribuição de família**, que é o uso aqui, e não para
inferência sobre a história evolutiva da família. Para a figura final do artigo,
rodar `RODAR_NO_SERVIDOR.sh`.

⚠️ Os nomes `BJHSP`/`AJHSP` da anotação RefSeq de *A. gemmatalis* são
**propagados pelo pipeline automático do NCBI**, não resultados experimentais
nesta espécie. A supressão por hormônio juvenil foi demonstrada em
*Trichoplusia ni* (Jones et al., 1993), não aqui.
