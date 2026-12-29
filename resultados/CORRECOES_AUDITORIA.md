# Correções que a auditoria encontrou no manuscrito

Levantadas em 28/12/2026, ao construir `resultados/FAMILIAS_CANONICAS.csv`
(script `codigo/34_familias_canonicas.py`), que passa a ser a fonte única de
todos os números de família do artigo.

Causa comum: existiam **definições concorrentes da mesma família** em scripts
diferentes, e `dados/gene_to_pfam.csv` mistura nome de domínio (`Serpin`) com
acesso (`PF00079`) — consultar só uma das formas subconta.

## 1. Erro factual: a "terceira profenoloxidase" não é uma fenoloxidase

O manuscrito diz: *"doze genes recuperados; três eram profenoloxidases (PPO1,
PPO2 e um terceiro gene PPO, somando 21,6 TPM)"*.

- `gene-Ppox` tem domínio **`Amino_oxidase` (PF01593)** e **não** tem domínio
  de hemocianina. É protoporfirinogênio oxidase, da via de biossíntese do
  heme — não é fenoloxidase.
- A busca por domínio recuperou **12 genes = 10 de reserva + PPO1 + PPO2**.
- Correto: **duas** PPOs, somando **14,07 TPM** (PPO1 = 1,10; PPO2 = 12,97).
- A aritmética do manuscrito também não fechava: 12 − 3 = 9, mas o texto
  seguia com 10 proteínas de reserva.
- **O 6,60% das proteínas de reserva não muda.**

## 2. Número sem origem reproduzível

Lisozima aparecia como "18 genes, 3.658 TPM". Nenhum script do projeto produz
esse valor. O cálculo (Pfam `Lys` + `Destabilase`) dá **20 genes, 3.662,7 TPM**.

## 3. Subcontagens por consultar só o nome, ou só o acesso, do domínio

| Família | No manuscrito | Canônico | Causa |
|---|---|---|---|
| Kazal | 42 genes, 2.764 TPM | **45 genes, 2.780,8 TPM** | faltavam PF00050/PF07648 |
| pró-domínio I29 | 33 genes, 1.451 TPM | **34 genes, 1.451,3 TPM** | idem |
| pacifastina | 5 genes, 115 TPM | **7 genes, 114,6 TPM** | idem |
| peptidase C1 | 25 genes, 1.720 TPM | **28 genes, 1.872,2 TPM** | faltava PF00112 |
| carboxipeptidase M14 | 40 genes, 876 TPM | **42 genes, 897,2 TPM** | faltavam acessos |
| tipo tripsina | 320 genes, 7.272 TPM | **321 genes, 7.272,6 TPM** | idem |
| **inibidores, total** | 181 genes, 0,933% | **187 genes, 9.345,8 TPM, 0,935%** | soma dos acima |

## 4. Troca de critério (domínio × nome) em peptídeos antimicrobianos

A regra do projeto manda identificar por domínio. O manuscrito usou o nome.

| | manuscrito (nome) | canônico (domínio) |
|---|---|---|
| peptídeo antimicrobiano | 19 genes, 352 TPM, posição 986 | **22 genes, 387,4 TPM, posição 842** |

Consequência: a razão entre proteína de reserva e peptídeos antimicrobianos
cai de **188×** para **170×** (66.022,7 / 387,4).

## 5. Comprimento anômalo em DOIS modelos gênicos, não um

O manuscrito ressalva só o `LOC142979614` (1.227 aa). Mediana das 48
referências nomeadas de lepidópteros: **726 aa**.

| gene | aa | razão | situação no manuscrito |
|---|---|---|---|
| `LOC142979612` | 1.387 | **1,91×** | apresentado como atribuição limpa — **falta a ressalva** |
| `LOC142979614` | 1.227 | 1,69× | já ressalvado |

Como 612, 613 e 614 são vizinhos no agrupamento, a explicação mais econômica é
**fusão de genes adjacentes no modelo**, não proteínas realmente longas.
Entra na análise de duplicação.

## Nada disso afeta as conclusões centrais
Proteínas de reserva a 6,60% na posição 1; proteases digestivas a 0,113% na
posição 363; agrupamento de 57,8 kb com 5,90%; as dez atribuições de classe,
agora com suporte de máxima verossimilhança. Todos confirmados.
