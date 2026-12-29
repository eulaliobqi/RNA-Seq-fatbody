# Conclusões — corpo gorduroso (ID-18)

Revisado em 28/12/2026 (1ª versão: 13/12/2026). Base: `artigo.md`,
`resultados/` e a revisão de literatura de 28/12. Separado de propósito das
conclusões da integração larva × pupa (`D:\claude\interacao-rna-seq`).

Esta é **uma biblioteca, sem réplica e sem contraste**: tudo abaixo é
descrição. A posição da literatura é explícita — "na ausência de replicação
biológica, nenhuma inferência sobre a população pode ser feita e portanto
qualquer cálculo de valor-p é inválido" (Conesa et al., 2016, *Genome Biol*
17:13).

## A. O que mudou nesta revisão

| # | antes (13/12) | agora (28/12) |
|---|---|---|
| 1 | "o transcriptoma é concentrado, o que explica a duplicação de 86,6–87,2%" | **errado.** A ID-18 é a **menos** concentrada das 13 bibliotecas (14,4% do TPM nos 10 do topo, contra 16,0–36,7%). A duplicação continua sem explicação |
| 2 | "hexamerinas" genéricas | **basic/acidic juvenile hormone-suppressible protein 1 e 2**, nome oficial RefSeq, com classe atribuída por composição de aminoácidos |
| 3 | "12 genes com domínio Hemocyanin" | 10 hexamerinas + **2 fenoloxidases** (`PPO1`, `PPO2`), que compartilham o domínio da superfamília e não são reserva |
| 4 | imunidade "alta" | **dissociada**: cascata de melanização carregada, peptídeos antimicrobianos desligados |
| 5 | integumento como ressalva verbal | **2,04% do TPM**, com limite superior de ~4–10% da biblioteca atribuível a epiderme |

## B. O que os dados dizem

1. **A biblioteca é ampla e pouco concentrada.** 8.104 genes com TPM > 1,
   acima das 12 de intestino (5.796–7.830). Mas os 10 genes do topo somam só
   14,4% do TPM — o **menor valor das treze**. Gini 0,9514 contra mediana 0,9631
   no intestino; Shannon 6,409, a segunda maior. A diferença está na base: 7.250
   genes na faixa de 1–100 TPM, contra 5.627 na mediana do intestino.

2. **Um terço da biblioteca é mRNA de proteína ribossomal (31,07%)**, o dobro
   do intestino. Somado a 6,60% de proteína de reserva e 2,37% de proteassoma,
   é o retrato de um tecido com a maquinaria de síntese e renovação proteica
   mobilizada. Isso também resolve o paradoxo do item 1: a abundância está
   espalhada por ~82 genes ribossomais, não concentrada em poucos.

3. **A reserva é de hexamerina rica em metionina, não de arilforina.** Dez
   genes, 6,60% do TPM, 4.832× o intestino. Sete deles num agrupamento de
   **57,8 kb** num só cromossomo, carregando 5,90% da biblioteca — o mesmo
   arranjo sintênico descrito para *M. sexta* (Burmester, 2015). Pela
   composição de aminoácidos: ricas/moderadamente ricas em Met = **64.438 TPM**;
   arilforinas = **716 TPM**. Assimetria de 90× dentro da mesma família, e
   dentro do mesmo bloco genômico.

4. **O perfil de reserva aponta para título baixo de hormônio juvenil.** Os
   nomes RefSeq vêm de *Trichoplusia ni*, onde Jones et al. (1993) mostraram
   **por nuclear run-on** que BJHSP1, BJHSP2 e AJHSP1 são transcricionalmente
   suprimidas por JH, enquanto a arilforina **não** é. Nossa biblioteca mostra
   exatamente isso: os supressíveis por JH no topo (31.900 / 25.528 / 3.514 /
   2.166 / 1.329 TPM), as arilforinas quase silenciosas (713 / 3,2 TPM).
   Compatível com larva de último ínstar acumulando reserva. **É inferência a
   partir do dado — o ínstar continua não registrado.**

5. **Imunidade dissociada.** As proteases CLIP são nomeadas pelo RefSeq como
   *phenoloxidase-activating enzyme*; a maior está a **1.070 TPM** contra no
   máximo 28,5 em qualquer biblioteca de intestino (razão de família 215×). Já
   os peptídeos antimicrobianos somam **387 TPM (0,039%)**, o melhor deles na
   posição 842, e dois estão em zero — contra até 7.216 TPM no intestino médio.
   Via de melanização carregada, via efetora desligada: **não é assinatura de
   infecção**. A explicação mais econômica é desenvolvimental (preparação da
   cutícula pupal; cf. He et al., 2018, para HP2 em larva vagante sem infecção).

6. **A amostra tem integumento e um pouco de músculo.** Proteína cuticular =
   2,04% do TPM (98× o intestino); marcadores contráteis = 1,36% (3,4×). Isso é
   anatomia, não erro: Carvalho et al. (2013) descrevem o corpo gorduroso
   parietal **desta espécie** como lâmina de uma célula de espessura **abaixo
   do tegumento**. Descrever sempre como "corpo gorduroso com integumento
   associado".

7. **6,88% da biblioteca não tem anotação nenhuma.** 37 genes entre os 500 mais
   expressos sem domínio Pfam e sem nome informativo; o **terceiro transcrito
   mais abundante** (18.817 TPM) é um deles. Vários estão em zero em todas as 12
   bibliotecas de intestino. A composição de aminoácidos afasta a hipótese
   óbvia — não são hexamerinas não reconhecidas.

8. **A identidade da amostra está verificada.** Spearman da ID-18 contra o
   intestino: 0,315–0,491; entre intestinos: 0,722–0,949. O maior valor da
   ID-18 fica abaixo do menor intra-intestino. Na PCA separa-se a 4,1 desvios
   em PC1. Não é intestino médio mal rotulado.

## C. Novidade — verificada

**Nenhum transcriptoma de corpo gorduroso de *A. gemmatalis* foi publicado ou
depositado.** Nove buscas em cinco índices, mais leitura dos 41 experimentos
RNA-seq e dos 9 BioProjects de txid 129554 no NCBI: zero registros com "fat
body" em contexto transcriptômico. O que existe para o órgão nesta espécie é
morfologia (Carvalho et al., 2013). ⚠️ O eSummary do SRA não expõe atributos
completos de BioSample — isso exclui os metadados recuperados, não toda amostra
concebivelmente mal rotulada.

## D. O que decide

| Pergunta | O que decide | Quem |
|---|---|---|
| De que tratamento veio a larva do ID-18? | caderno de bancada | bancada |
| **Ínstar e idade?** — agora é o item mais importante: as seções 5.2 e 5.3 dependem inteiramente disso | caderno de bancada | bancada |
| A dissecção separou o integumento? | os dados dizem que não | bancada |
| A ID-17 existe? Seria réplica? | registro do sequenciamento | bancada |
| Fração de hexamerina comparável na literatura | ⚠️ não existe publicada em TPM; baixar manualmente o Additional file 6 de Cao & Jiang (2017) | análise |
| Filogenia das hexamerinas | servidor (MAFFT + IQ-TREE) | análise |

## E. O que não usar

1. ⚠️ A frase "proteína de reserva chega a 75% da proteína da hemolinfa" **não
   foi rastreada a nenhuma fonte**. Não usar.
2. ⚠️ Não comparar nossos 6,6% de TPM com os ~90% proteicos de *B. mori*
   (Wang et al., 2020) sem dizer que são grandezas diferentes.
3. ⚠️ Não calcular índice τ de especificidade neste desenho: 12 intestinos + 1
   corpo gorduroso é o caso de viés que Kryuchkova-Mostacci &
   Robinson-Rechavi (2017) advertem explicitamente.
4. ⚠️ O modelo gênico de `LOC142979614` ("arylphorin", 1.227 aa contra ~700 dos
   demais, 7,74% de aromáticos) é suspeito. Conferir antes de publicar.
