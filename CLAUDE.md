# CLAUDE.md — rna-seq-body-fat

Artigo **exploratório** do corpo gorduroso de *Anticarsia gemmatalis*, a partir
da biblioteca **ID-18** recortada do projeto da larva (`~/nova-analise-GORE3`),
onde ela estava fora do desenho (`replica NA`, `incluir_desenho 0`).

## O que este projeto é e o que não é

- **Uma biblioteca só, sem réplica e sem contraste.** Não existe expressão
  diferencial aqui. A comparação com as 12 bibliotecas de intestino médio é
  **descritiva**, por TPM, com critério duplo: universo TPM > 5; "alto" =
  log₂ razão ≥ 2 **e** acima de todas as 12 de intestino; "baixo" = ≤ −2 **e**
  abaixo de todas as 12.
- Formato realista com os dados de hoje: **nota descritiva**, não artigo
  completo. Ver a seção 6 do `artigo.md`.
- O que é de larva × pupa vai para `D:\claude\interacao-rna-seq`, não aqui.

## Regras deste projeto

1. **Marcador de tecido sempre por domínio Pfam, nunca por nome de gene.** Nesta
   anotação (RefSeq GCF_050436995.1) quase tudo se chama `gene-LOC1429xxxxx`;
   um filtro por `gene-Try*` ou `"lipase"` casa com zero genes e devolve uma
   figura em branco, sem erro. Isso já aconteceu uma vez.
2. **Nenhum número vai para o texto sem ser conferido no CSV.** Vale sobretudo
   para `padj`: nada de "< 10⁻³⁰" aproximado.
3. A amostra é **corpo gorduroso com integumento associado** — nunca "corpo
   gorduroso" puro. Cutícula é o 2º termo GO mais enriquecido entre os altos e
   `gene-CPR21`/`gene-CPR1` estão entre os cinco genes mais expressos.

## Estrutura

```
artigo.md    rascunho (faltam Resumo, Introdução e Discussão — exigem literatura)
README.md    origem exata de cada arquivo de dados/
codigo/      01 perfil TPM · 02 enriquecimento · 03 nomes GO · 04 figuras
dados/       só leitura, copiados do servidor
resultados/  13 tabelas
figuras/     3 figuras (.png e .pdf)
```

Reexecutar: `python codigo/01_*.py` … `04_*.py`, na ordem, a partir da raiz.

Manuscrito nos dois idiomas: `node manuscrito/build.js` (sem argumento gera os dois).
Figuras: `python codigo/41_figuras_revista.py` (as sete, nos dois idiomas).
Os scripts 22, 24 e a parte gráfica do 37 estão aposentados: escrevem em
`figuras_v1/` e não valem mais para o manuscrito.
Auditoria: `codigo/25_auditoria_manuscrito.py` (EN) e `codigo/27_auditoria_PT.py` (PT).
Estado atual e o que ficou pendente: `ESTADO.md`.

Manuscrito (inglês e português): `node manuscrito/build.js`. Ver `ESTADO.md`.

## Pendente de bancada

**Resolvido (28/12/2026):** a larva estava no **5º ínstar** — informação do
usuário, registrada em `dados/REGISTRO_BANCADA.md`. É registro de bancada, não
inferência a partir dos dados.

Continua em aberto, e cada item está marcado com `⚠` no manuscrito:

- de que tratamento veio a larva do ID-18;
- a posição **dentro** do 5º ínstar (em alimentação ou em vagância) — importa,
  porque a síntese de proteína de reserva se desliga na vagância;
- se a dissecção separou o integumento (os dados dizem que não: proteína
  cuticular a 2,04%, `gene-CPR21` na 5ª posição).

Nada disso bloqueia o texto: todos entraram como limitação declarada na seção 4.5.
