# Plano de análises — abundância de genes no corpo gorduroso (ID-18)

Definido em 28/12/2026. Objetivo: sustentar um **artigo descritivo sobre a
abundância de genes** no corpo gorduroso de larva de *A. gemmatalis*. Uma
biblioteca, sem réplica, sem contraste: toda análise abaixo é descritiva por
construção, e nenhuma produz "gene diferencialmente expresso".

## Princípio que ordena o plano

O objeto do artigo é a **estrutura de abundância** do transcriptoma — quais
transcritos ocupam a biblioteca, em que proporção, e que famílias gênicas
respondem por essa ocupação. Isso é respondível com uma amostra só, porque é
composição interna, não comparação entre grupos. A comparação com intestino
médio entra como contexto e como controle de identidade do tecido, nunca como
teste.

## Camada 0 — anotação (pré-requisito de tudo)

| # | análise | por quê | estado |
|---|---|---|---|
| **A0** | Resolver os 10.484 rótulos `gene-LOC*` para o nome oficial do produto RefSeq via NCBI E-utilities | Sem isso o artigo inteiro fala de `LOC142979297`. O nome oficial é evidência independente do domínio Pfam e serve de conferência cruzada | ✅ `05_nomes_refseq.py` — 5.583 nomes informativos recuperados |

> Resultado que já mudou o texto: os dois transcritos mais abundantes são
> anotados pelo RefSeq como **basic juvenile hormone-suppressible protein 2**,
> não como "hexamerina" genérica. É a mesma família (hemocianina/hexamerina),
> mas o nome liga diretamente ao eixo do hormônio juvenil.

## Camada 1 — estrutura de abundância (o núcleo do artigo)

| # | análise | saída |
|---|---|---|
| **A1** ✅ | Curva posto–abundância e TPM acumulado | Figura 4A |
| **A2** ✅ | Métricas de concentração por biblioteca: % do TPM nos 10/50/100/1% genes do topo; nº de genes para 50% e 90% do TPM; Gini; entropia de Shannon; número efetivo de genes `exp(H)` | Tabela + Figura 4B |
| **A3** ✅ | Distribuição por classe de abundância: faixas de TPM (0; 0–1; 1–10; 10–100; 100–10³; >10³) com nº de genes e fração do TPM em cada faixa | Tabela + Figura 4C |
| **A4** ✅ | Fração do transcriptoma explicada por categoria funcional ampla (reserva, tradução/ribossomo, cutícula, músculo, mitocôndria, imunidade, digestão) | Figura 5 — é a resposta direta de "do que a biblioteca é feita" |

Justificativa: `A2`–`A4` descrevem a amostra sem precisar do comparador, o que
é exatamente o que um desenho de n=1 permite afirmar.

## Camada 2 — identidade e pureza do tecido

| # | análise | por quê |
|---|---|---|
| **A5** ✅ | Matriz de correlação de Spearman das 13 bibliotecas + agrupamento hierárquico + PCA sobre log-TPM | Mostra a ID-18 como grupo próprio. É o controle de qualidade que faltava |
| **A6** ✅ | **Quantificar a fração de integumento**: somar o TPM de todos os genes de proteína cuticular (domínio `Chitin_bind_4`/consenso R&R e nomes CPR) e declarar o percentual | Converte a limitação verbal da seção 3.5 em número |
| **A7** ✅ | **Quantificar a fração de músculo da parede corporal** (troponina, actina, miosina, tropomiosina) | Achado novo de 28/12: troponina C a 8.724 TPM. Não estava descrito |
| **A8** ✅ | Marcadores negativos: tripsinas, lipases, transportadores de açúcar — confirmar o chão | Controle positivo de que não é intestino médio |

## Camada 3 — inventário de famílias por domínio Pfam

Regra do projeto: **família sempre por domínio, nunca por nome de gene.** Para
cada família, uma tabela com todos os membros: TPM no corpo gorduroso, mediana
/ mínimo / máximo do intestino, razão, posto na biblioteca e nome RefSeq.

| # | família | domínios |
|---|---|---|
| **A9** ✅ | Hexamerinas / proteínas de reserva | `Hemocyanin_N`, `Hemocyanin_M`, `Hemocyanin_C` (12 genes) |
| **A10** ✅ | Transporte de lipídio e LLTP | `Vitellogenin_N`, `DUF1943`, `Ldl_recept_a` |
| **A11** ✅ | Eixo do hormônio juvenil | `JHBP` (62 genes), `COesterase` (JHE), `Abhydrolase_1` (JHEH) |
| **A12** ✅ | Imunidade humoral | `CLIP`, `Lectin_C`, `TIR`, `Serpin`, `Cecropin`, `Attacin_N/C`, `Gloverin`, `Moricin`, `Ig_3`, `I-set`, `Transferrin`, `Ferritin`, `Cu-oxidase` |
| **A13** ✅ | Cutícula | `Chitin_bind_4`, `Chitin_bind_2`, `CBM_14` |
| **A14** ✅ | Destoxificação | `p450`, `GST_N/C`, `COesterase`, `UDPGT`, `ABC_tran` |
| **A15** ✅ | Digestão (controle negativo) | `Trypsin`, `Lipase`, `Sugar_tr`, `Peptidase_M14` |

## Camada 4 — o que a anotação não cobre

| # | análise | por quê |
|---|---|---|
| **A16** ✅ | **Inventário dos transcritos abundantes sem anotação**: genes no topo da biblioteca sem domínio Pfam e sem nome informativo | Achado de 28/12: o 3º transcrito mais abundante (18.817 TPM, 1,9% da biblioteca) não tem nenhum domínio Pfam atribuído. Isso é resultado, não lacuna |
| **A17** ✅ | **Composição de aminoácidos das proteínas de reserva**: baixar as sequências RefSeq dos 12 genes com domínio Hemocyanin e calcular % de resíduos aromáticos (Phe+Tyr) e % de Met | É assim que se separa **arilforina** (rica em aromáticos) de **hexamerina rica em metionina**. Executa parte da etapa B1 do plano antigo sem precisar de filogenia |

## O que continua fora de alcance

| item | por quê | onde resolver |
|---|---|---|
| Filogenia das hexamerinas | exige alinhamento múltiplo + IQ-TREE; não há sequências de referência de outros lepidópteros no projeto | servidor |
| lncRNA / isoformas (StringTie) | exige os BAM, que não foram copiados | servidor |
| Comparação com corpo gorduroso de outro lepidóptero | exige baixar e reprocessar dado público | servidor |
| Réplica, tratamento, ínstar, protocolo de dissecção | bancada | caderno de bancada |

## Análises acrescentadas depois do plano inicial

| # | análise | motivo |
|---|---|---|
| **A6b** ✅ | Limite superior da fração de epiderme, por regra de três contra Okamoto et al. (2008) | a revisão de literatura trouxe o denominador que faltava (48% dos ESTs de epiderme em muda são proteína cuticular) |
| **A18** ✅ | Separação das fenoloxidases (`PPO1`, `PPO2`) das hexamerinas, e organização genômica do agrupamento | Burmester (2002): o domínio marca a superfamília, não a função |
| **A19** ✅ | Auditoria automática dos números do artigo contra os CSVs (`codigo/14`) | regra 2 do projeto |

### Deliberadamente **não** executado

| análise | por quê |
|---|---|
| índice τ de especificidade de tecido | Kryuchkova-Mostacci & Robinson-Rechavi (2017) advertem que um conjunto com tecidos proximamente relacionados em excesso enviesa toda métrica de especificidade. 12 intestinos + 1 corpo gorduroso é o caso de manual: τ marcaria os genes de corpo gorduroso como específicos por aritmética, não por biologia |
| classificação RR-1 / RR-2 das proteínas cuticulares | exigiria CutProtFam-Pred ou os pHMM correspondentes, não disponíveis localmente. Vale a pena: distinguiria epiderme em muda de epiderme em alimentação (Okamoto et al., 2008) e permitiria "datar" o tecido carregado junto |

## Ordem de execução

```
python codigo/05_nomes_refseq.py          # ✅ cache, rodar uma vez
python codigo/06_estrutura_abundancia.py  # A1–A4
python codigo/07_similaridade.py          # A5
python codigo/08_familias_pfam.py         # A9–A15
python codigo/09_composicao_tecido.py     # A6-A8, A16
python codigo/10_sequencias_reserva.py    # A17 (cache)
python codigo/11_figuras_novas.py         # Figuras 4–7
```
