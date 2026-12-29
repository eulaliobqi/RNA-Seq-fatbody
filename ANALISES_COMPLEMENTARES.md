# Análises complementares possíveis com o transcriptoma de corpo gorduroso (ID-18)

Levantamento de literatura de 28/12/2026. Fontes: PubMed (via conector), Consensus,
Europe PMC. **Segundo o PubMed**, e com DOI de cada trabalho citado abaixo.

Critério de inclusão: a análise tem de ser **válida para uma biblioteca sem réplica
e sem contraste**. Tudo que exige expressão diferencial, WGCNA ou valor-p foi
excluído por construção (Conesa et al., 2016). O que entra aqui é inventário,
composição, classificação e descoberta — não comparação entre grupos.

## O que já existe (não repetir)

A0–A25 do `PLANO_ANALISES.md` estão executadas: nomes RefSeq, estrutura de
abundância, identidade do tecido, 7 famílias Pfam, composição de aminoácidos das
hexamerinas, inibidores, transcritos sem anotação, filogenia NJ.

## Material disponível, por camada

| material | onde | o que ainda não foi usado |
|---|---|---|
| `dados/salmon_ID-18_quant.sf` | **local** | **25.840 transcritos** para 15.773 genes (≈1,64 isoformas/gene); 15.054 com TPM > 0. Toda a análise do projeto é por gene |
| `dados/gene_counts.txt.summary` | **local** | **3.140.455 reads `NoFeatures`** (5,06% dos reads do BAM): mapeiam no genoma, caem fora de feature anotada |
| reads fora do BAM | servidor | ≈**1.735.923 reads (2,72%)** não estão no BAM — inferido de 63.850.506 reads do FastQC contra 62.114.583 somados pelo featureCounts. ⚠ Confirmar no log do STAR antes de usar o número |
| FASTQ, BAM | servidor | tudo que precisa de read, não de contagem |

---

# Camada A — só com o que está no disco

## A26. Uso de isoformas nas famílias de reserva e de inibidores
**Por quê.** O manuscrito inteiro fala de gene; o Salmon já entregou transcrito.
Para n=1 a pergunta legítima não é "mudou a isoforma", é **"qual isoforma carrega
o gene"**: fração do TPM do gene na isoforma dominante, por família. Em genes com
31.900 TPM isso não é detalhe.
**Fundamento.** Patro et al. (2017), Salmon — [DOI](https://doi.org/10.1038/nmeth.4197).
**Saída.** Uma coluna a mais nas tabelas de reserva e inibidores. Sem figura nova.

## A27. Classificar as hexamerinas nos **cinco tipos** de Burmester, não em dois
**Por quê — é o item mais forte da lista.** O projeto separou "rica em Met" de
"arilforina". Burmester (2015) mostra que Lepidoptera tem **cinco** tipos, não dois:
(i) arilforinas (~20% Phe+Tyr), (ii) **arilforina-like, parentes distantes**,
(iii) ricas em Met, (iv) moderadamente ricas em Met, (v) ligantes de riboflavina —
**que Lepidoptera perdeu**. Em *M. sexta*, dois genes (`Msex2.01691`, `Msex2.01693`)
não correspondem a hexamerina conhecida e só *lembram* arilforina; e `Msex2.01691`
é expresso sobretudo **no cérebro**, com função divergente.
**O que isso resolve aqui.** O `LOC142979614` marcado como suspeito no
`CONCLUSOES.md` (E4: 1.227 aa contra ~700, "arylphorin", 7,74% de aromáticos) pode
não ser modelo gênico longo demais — pode ser **arilforina-like**, a categoria que
o projeto não testou. Mesma observação vale para `LOC142979612` (712 TPM,
"uncharacterized").
**Fundamento.** Burmester (2015), *Insect Biochem Mol Biol* —
[DOI](https://doi.org/10.1016/j.ibmb.2014.11.009). Confirma também, de forma
independente, o agrupamento: em *M. sexta* **cinco dos seis genes estão em ~45 kb**
com sinteia conservada em vários genomas de lepidóptero — o nosso são 7 em 57,8 kb.
**Custo.** Baixo. As sequências já estão em `dados/proteinas_selecionadas.faa`;
falta acrescentar as referências dos cinco tipos ao alinhamento.

## A28. Hexamerina rica em Met como proteína de reconhecimento de padrão
**Por quê.** O achado de imunidade dissociada (melanização carregada a 1.070 TPM,
AMPs a 0,039%) está sem mecanismo. Liu et al. (2020) mostram em *Antheraea pernyi*
que uma hexamerina **rica em metionina**, sintetizada no corpo gorduroso, **liga
PAMPs e regula positivamente a ativação de profenoloxidase** na hemolinfa — ou seja,
age como proteína de reconhecimento. Nossa biblioteca tem exatamente as duas pontas
no topo: Met-rich a 64.438 TPM e a cascata de PPO carregada.
**Fundamento.** Liu et al. (2020), *Arch Insect Biochem Physiol* —
[DOI](https://doi.org/10.1002/arch.21648).
**O que fazer agora.** Nada de novo no dado: é **uma hipótese para a Discussão**,
que liga dois resultados hoje soltos. Declarar como hipótese, não como achado.

## A29. Viés de uso de códon nos genes de maior abundância
**Por quê.** 30,78% da biblioteca é proteína ribossomal e 6,60% é reserva. Um
transcriptoma assim dominado é o caso clássico para testar seleção traducional:
genes muito expressos tendem a viés de códon mais forte.
**Fundamento.** Lu & Chiu (2018), *Acta Biol Hung* —
[DOI](https://doi.org/10.1556/018.68.2018.1.5).
**Ressalva.** Mede-se viés em CDS, e abundância em TPM de **uma** amostra — a
correlação é descritiva. Não vira evidência de seleção com n=1.

## A30. Secretoma: que fração da biblioteca vai para a hemolinfa
**Por quê.** Hexamerina, serpina e inibidor TIL são proteínas de hemolinfa; o corpo
gorduroso é órgão secretor. Peptídeo-sinal (SignalP/TargetP) nos 500 genes do topo
converte "6,60% é reserva" em "X% da biblioteca codifica proteína exportada".
É a métrica que fecha o retrato de órgão biossintético.
**Fundamento.** O enquadramento vem da própria literatura de corpo gorduroso —
Li et al. (2019), *PLoS ONE*, inventário de corpo gorduroso por função
([DOI](https://doi.org/10.1371/journal.pone.0226039)); e Pascual et al. (2012),
que incluíram corpo gorduroso no pool de *S. exigua* —
[DOI](https://doi.org/10.1016/j.ibmb.2012.04.003).

## A31. Os 6,88% sem anotação, por estrutura em vez de por sequência
**Por quê.** O 3º transcrito mais abundante (18.817 TPM) não tem domínio Pfam, e a
composição de aminoácidos já afastou a hipótese de hexamerina. BLAST e Pfam já
falharam; o passo seguinte é **predição de estrutura** (AlphaFold/ESMFold) e busca
por similaridade estrutural, que acha homologia remota onde a sequência não acha.
**Ressalva.** É caro em GPU e o servidor tem a regra de **um job de GPU por vez**.

---

# Camada B — precisa dos FASTQ/BAM no servidor

## B1. lncRNA e transcritos novos — **3,14 milhões de reads já localizados**
**Por quê.** 5,06% dos reads do BAM caem fora de feature anotada. Isso não é perda:
é o material de StringTie + filtro de potencial codificante (CPC2/CNCI). Em
lepidóptero e em outros insetos o repertório de lncRNA é grande e responde a
hormônio juvenil.
**Fundamento.** Ding et al. (2026), *Commun Biol*, >10.000 lncRNAs em formigas, com
redirecionamento do perfil por JH — [DOI](https://doi.org/10.1038/s42003-026-10839-z);
Kan et al. (2026), 822 lncRNAs novos em *A. mellifera* —
[DOI](https://doi.org/10.3390/ijms27083426).
**Por que importa aqui.** O eixo de JH é o fio condutor da seção 3.4 (BJHSP1/2
suprimíveis por JH no topo). Se há lncRNA no mesmo eixo, ele está nesses 3,14 M.
**Nota de desenho.** Descoberta e inventário valem com n=1. Qualquer afirmação de
regulação **não** vale.

## B2. Reads não mapeados — vírus, e especificamente **AgMNPV**
**Por quê — o eixo mais específico desta espécie.** ≈1,74 M de reads (2,72%) não
estão no BAM. Em *A. gemmatalis* isso não é uma curiosidade: o AgMNPV é **o**
agente de controle biológico da espécie no Brasil, com 152 ORFs descritas
(Oliveira et al., 2013 — [DOI](https://doi.org/10.1186/1752-0509-7-87); Morgado
et al., 2017 — [DOI](https://doi.org/10.3390/v9060132)). E infecção **encoberta**
(latente/persistente) por baculovírus é descrita como **quase ubíqua** em criações
de laboratório de lepidópteros:
- Murillo et al. (2011): dois NPV reativados de estado encoberto numa criação de
  *S. exigua* — [DOI](https://doi.org/10.1099/vir.0.028027-0);
- Graham et al. (2015): qPCR quantificando carga encoberta ao longo do ciclo de
  vida de *S. exempta*, **maior nos ínstares iniciais e menor no último ínstar** —
  [DOI](https://doi.org/10.3390/insects6030746);
- Pascual et al. (2012): **descoberta de vírus de RNA novos por mineração** do
  transcriptoma de *S. exigua* — [DOI](https://doi.org/10.1016/j.ibmb.2012.04.003).

**Por que no corpo gorduroso.** É tecido-alvo de baculovírus: Feng et al. (2023)
mostram por snRNA-seq que **todas** as classes celulares do corpo gorduroso de
*B. mori* são infectáveis por BmNPV — [DOI](https://doi.org/10.4049/jimmunol.2300007).
**O que decide.** Montar os não mapeados e buscar contra genomas virais. Resultado
negativo também é resultado publicável aqui (baseline limpo).
**⚠ Não usar para explicar a duplicação.** A duplicação de 86,6% segue sem
explicação (`CONCLUSOES.md` A1); vincular as duas coisas sem o dado é especulação.

## B3. Metatranscriptômica microbiana — contraparte do artigo-companheiro
**Por quê.** Silva Júnior, Santos et al. (2026) já fizeram, **no intestino médio
desta mesma espécie e do mesmo grupo**, uma análise exploratória de transcritos
microbianos a partir do RNA-seq de intestino inteiro —
[DOI](https://doi.org/10.1002/arch.70223). A contraparte em corpo gorduroso é
complemento direto, e com expectativa oposta: tecido que deveria estar praticamente
estéril. Baixo sinal microbiano é o resultado esperado e informativo.

## B4. Mitogenoma completo a partir dos reads de RNA
**Por quê.** Recurso depositável e confirmação independente de identidade de espécie.
**Fundamento.** Forni et al. (2019) reconstruíram mitogenomas completos a partir de
RNA-seq, com divergência de 0–3,5% contra os obtidos de DNA, e mostraram que
tamanho da biblioteca e desenho (single/paired) não afetaram a montagem —
[DOI](https://doi.org/10.1038/s41598-019-51313-7). Precisaram preencher à mão
algumas lacunas de tRNA.

## B5. Variantes (SNP/indel) nos loci que importam para controle
**Por quê.** Lanzaro et al. (2024) caracterizaram **10 aminopeptidases N** de
*A. gemmatalis* e identificaram **sete** com ligação a Cry1Ac em larvas de **5º
ínstar** — o mesmo ínstar da ID-18 — [DOI](https://doi.org/10.3389/fphys.2024.1484489).
Genotipar a ID-18 nesses loci e nos de resistência a Bt dá uma ficha do indivíduo.
**Fundamento metodológico.** Pascual et al. (2012) extraíram SSR e SNV com uso de
marcador do mesmo tipo de dado — [DOI](https://doi.org/10.1016/j.ibmb.2012.04.003).
**⚠ Limite duro.** É **um indivíduo**. Isso é genótipo, não genética de população.
Nenhuma frequência alélica sai daqui.

## B6. Elementos transponíveis
**Por quê.** Pezenti et al. (2023) já descreveram os TEs do transcriptoma de
*A. gemmatalis*: **835 transcritos**, 71,2% retrotransposons, SINE3/5S e Gypsy as
superfamílias mais abundantes, e transcrição de TE **modulada por exposição a Bt** —
[DOI](https://doi.org/10.1139/gen-2022-0066). Existe base de comparação pronta,
da mesma espécie. Boa parte dos TEs cai justamente na fração `NoFeatures` (B1).
**Complemento.** Dias et al. (2022) fizeram o mesmo para microssatélites, com taxa
de SSR de 7,4–8,5% conforme a linhagem —
[DOI](https://doi.org/10.1159/000527049). Tian et al. (2019) dão a ferramenta para
extrair SSR polimórfico de transcriptoma —
[DOI](https://doi.org/10.3390/genes10110917).

---

# Camada C — precisa de dado externo ou de bancada

## C1. Corpo gorduroso de outros lepidópteros, por reprocessamento
**O que existe para baixar.**
- *M. sexta*: **67 conjuntos de RNA-seq** por tecido e estágio, com os genes mais
  abundantes já analisados — Cao & Jiang (2017), *BMC Genomics*
  [DOI](https://doi.org/10.1186/s12864-017-4147-y). É o comparador mais próximo do
  que fizemos, e o projeto já depende dele (item D do `CONCLUSOES.md`).
- *S. frugiperda*: atlas de **núcleo único** de intestino e corpo gorduroso, 27
  clusters no corpo gorduroso, incluindo **adipócito, hemócito e célula epitelial** —
  Sun et al. (2025), *Sci Data* [DOI](https://doi.org/10.1038/s41597-025-04520-z).
- *B. mori*: série temporal do corpo gorduroso na metamorfose — Peng et al. (2018),
  *IJMS* [DOI](https://doi.org/10.3390/ijms19113525).
**Como comparar sem violar o desenho.** Por **composição funcional** (fração do TPM
por categoria) e por correlação de posto, não por expressão diferencial.

## C2. snRNA-seq — resolveria a questão do integumento de vez
**Por quê.** A pendência "a dissecção separou o integumento?" hoje é respondida por
inferência (2,04% de proteína cuticular). Núcleo único responde por contagem de
células: os atlas de *B. mori* e *S. frugiperda* identificam **célula epitelial** e
**célula muscular** como clusters próprios dentro do corpo gorduroso — Feng et al.
(2023) [DOI](https://doi.org/10.4049/jimmunol.2300007); Sun et al. (2025)
[DOI](https://doi.org/10.1038/s41597-025-04520-z). Ou seja: **a literatura diz que
integumento e músculo junto é o normal do órgão**, o que reforça a nossa decisão de
quantificar em vez de ocultar.
**Protocolo.** Gupta et al. (2021) descrevem isolamento de núcleos de corpo gorduroso,
tecido frágil e difícil de dissociar — [DOI](https://doi.org/10.1080/19336934.2021.1978776).

## C3. Repertório de neuropeptídeos e seus receptores
**Por quê.** Alvo clássico de novo agente de controle, e ausente do nosso inventário.
**Fundamento.** Li et al. (2020) identificaram **32 neuropeptídeos e 39 receptores**
a partir de transcriptoma de um lepidóptero, por homologia e filogenia —
[DOI](https://doi.org/10.1016/j.gene.2020.144605).
**Ressalva.** Corpo gorduroso é tecido-alvo, não fonte: a maioria dos neuropeptídeos
vem de tecido neural. O que se espera achar aqui é **receptor**, não ligante.

## C4. Para onde a nota descritiva leva: RNAi contra proteína de reserva
**Por quê.** É a continuação natural de "6,60% do TPM em dez genes de reserva".
- Tang et al. (2010): dsRNA contra duas hexamerinas de *S. exigua* derrubou a
  sobrevivência para **38,7% e 24,3%**, e os autores propõem explicitamente
  desregular proteína de reserva como rota de controle —
  [DOI](https://doi.org/10.1186/1471-2199-11-65).
- Gao et al. (2024): `SfSP8` é a proteína de reserva central da tolerância à
  inanição em *S. frugiperda*; RNAi reduziu a tolerância e superexpressão em
  *Drosophila* transgênica aumentou — [DOI](https://doi.org/10.1007/s11033-024-09789-8).
**Entrega de dsRNA em lepidóptero (o gargalo real).**
- Dhandapani et al. (2022): nanopartícula protamina-lipídio-dsRNA, 39,5% de
  knockdown e 55% de mortalidade em *S. frugiperda* —
  [DOI](https://doi.org/10.1021/acs.jafc.2c00901);
- Zhu et al. (2023): microesferas de RNA por transcrição em círculo rolante, 81,7–88,1%
  de silenciamento em *Mythimna separata*, espécie tida como refratária a RNAi —
  [DOI](https://doi.org/10.1016/j.pestbp.2023.105680).
**Ligação com o artigo.** Os cinco genes com TPM nomeados na seção 3.4
(31.900 / 25.528 / 3.514 / 2.166 / 1.329) são a lista de alvos candidatos. Isso já
está no manuscrito como "nominates candidates"; a literatura acima é o que
transforma a frase em protocolo.

---

# Ordem recomendada

| prioridade | análise | onde | por quê primeiro |
|---|---|---|---|
| 1 | **A27** cinco tipos de hexamerina | local | resolve pendência E4 declarada; sequências já baixadas; muda texto do manuscrito |
| 2 | **A26** isoformas | local | dado já no disco, não usado |
| 3 | **B2** vírus nos não mapeados | servidor | específico da espécie; negativo também serve |
| 4 | **B1** lncRNA / 3,14 M reads | servidor | maior volume de dado inexplorado |
| 5 | **A28** hexamerina–PPO | escrita | custo zero, liga dois resultados soltos |
| 6 | **A30** secretoma | local | fecha o retrato de órgão secretor |
| 7 | **B4** mitogenoma | servidor | recurso depositável, barato |
| 8 | **C1** comparador externo | servidor | já é dependência declarada do projeto |

## Regras do servidor que se aplicam

Tudo da camada B roda lá, sob as regras do `CLAUDE.md` global: `screen -dmS`, um job
de GPU por vez, conferir `nvidia-smi` e `uptime` antes de lançar, CPU ≤ 16 dos 32
núcleos, encerrar a janela ao fim. A31 (predição de estrutura) e B1/B2 (montagem)
**não** devem ser enfileiradas juntas.

## O que esta lista não resolve

Nenhuma destas análises cria réplica, contraste ou valor-p. As três pendências de
bancada — tratamento de origem, posição dentro do 5º ínstar, protocolo de dissecção —
continuam abertas e nenhuma análise de bioinformática as substitui.

---

## Procedência das citações

As 28 referências com DOI acima vieram de consulta a PubMed, Consensus e Europe PMC
em 28/12/2026; **cada DOI foi lido da resposta do índice, não escrito de memória**.
Na primeira redação deste arquivo, 4 de 7 DOIs escritos de memória estavam errados
(apontavam para artigos existentes, porém outros) e foram substituídos pelos
verificados — razão pela qual nenhum DOI aqui deve ser reescrito sem reconsulta.

Exceção declarada: `Conesa et al. (2016)` e `Carvalho et al. (2013)` vêm da
bibliografia já montada do próprio projeto (`manuscrito/`), não desta busca.

Os números de dado próprio citados neste arquivo (25.840 transcritos; 3.140.455
reads `NoFeatures`; 2,72% fora do BAM; 15.054 transcritos com TPM > 0) foram
calculados de `dados/salmon_ID-18_quant.sf` e `dados/gene_counts.txt.summary` nesta
sessão. O de 2,72% é **inferência** por diferença entre FastQC e featureCounts e
está marcado com ⚠ no texto — conferir no log do STAR no servidor antes de publicar.
