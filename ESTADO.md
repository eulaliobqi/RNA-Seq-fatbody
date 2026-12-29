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

Reescrito de Frontiers para **Elsevier (formato genérico)**. A revista final
**não foi escolhida** — o usuário indicou a família (J Insect Physiol, Insect
Biochem Mol Biol, Comp Biochem Physiol) sem nomear uma. Isso está declarado com
`⚠️` na linha de tipo de artigo.

| item | EN | PT |
|---|---|---|
| corpo do texto | 8.061 palavras | 8.924 |
| resumo | **248** (limite 250 das três revistas) | 311 (leitura interna) |
| figuras | 6 | 6 |
| tabelas | 10 | 10 |
| referências | 32, todas verificadas | 32 |
| métodos / resultados | 11 / 14 seções | 11 / 14 |
| destaques | 5, máx. 78 caracteres (limite 80) | 5 |

## Auditoria

| script | resultado |
|---|---|
| `codigo/25_auditoria_manuscrito.py` | **117 verificações OK, 0 falhas** |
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

## Pendência de formatação (29/12/2026)

Onze das 32 referências — todas de ferramenta (fastp, featureCounts, Salmon,
InterProScan, KofamScan, DIAMOND, MAFFT, trimAl, ModelFinder, UFBoot2,
IQ-TREE 3) — não são citadas no corpo do texto: os Métodos citam cada programa
por nome e versão, sem autor-ano. A maioria das revistas da Elsevier exige que
toda referência da lista apareça no texto. Fica para resolver junto com a
escolha da revista.

## Reexecutar

```
python codigo/34_familias_canonicas.py     # fonte única de verdade, roda primeiro
python codigo/23_somente_corpo_gorduroso.py
python codigo/24_figuras_CG_en.py
python codigo/22_figuras_manuscrito_en.py
python codigo/31_destaques.py
python codigo/38_tabela_familias.py        # Tabela 4
python codigo/39_comparativa_manuscrito.py # Tabelas 8 e 9
python codigo/40_dnds_manuscrito.py        # Tabela 10 + 2.8 e 3.13
node manuscrito/build.js                   # sem argumento gera os dois idiomas
python codigo/25_auditoria_manuscrito.py   # 117 verificacoes OK, 0 falhas
python codigo/27_auditoria_PT.py            #  32 verificacoes OK, 0 falhas
```
