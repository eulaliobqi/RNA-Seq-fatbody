# Adequações pedidas pelo editor — registro de execução

Aberto em 28/12/2026, **consolidado em 28/12/2026 ao fim da sessão**.
Revista: **Elsevier**, família indicada pelo usuário (J Insect Physiol, Insect
Biochem Mol Biol, Comp Biochem Physiol). A revista específica **não foi
escolhida**, e isso está declarado com `⚠️` na linha de tipo de artigo.

Comparação transcriptômica: **só com dados públicos de outras espécies**, sem
reintroduzir as nossas bibliotecas de intestino médio (decisão do usuário).

Princípio que governa tudo: **n = 1, sem réplica → nunca haverá expressão
diferencial**. As análises novas admitem inferência legítima porque a unidade de
replicação é **o gene, não o animal**:

| Análise | Teste | Correção | Executado |
|---|---|---|---|
| Enriquecimento GO/KEGG | GSEA por ranque (permutação) + ORA (Fisher) | Benjamini–Hochberg | sim |
| Filogenia | SH-aLRT + bootstrap ultrarrápido (IQ-TREE 3.1.1) | — | sim |
| Seleção / duplicação | dN/dS par a par (yn00, PAML) | critério de dS declarado | sim |
| Sintenia | permutação da ordem gênica | empírica | sim |
| Estrutura 3D | pLDDT / pTM; Foldseek | — | **não — GPU caída** |
| Comparação entre espécies | ρ de Spearman, IC por bootstrap sobre genes | — | sim |

---

## Bloco 0 — itens OBRIGATÓRIOS do editor

- [x] **0.1a** FASTQ brutos corretos localizados.
      ⚠️ **ERRO GRAVE INTERCEPTADO:** os arquivos inicialmente indicados
      (`E:\Eulalio\RNA-Seq_pupa_.../18_*.fastq.gz`) são da amostra 18 do
      experimento de **pupa**, não da ID-18 do corpo gorduroso da larva. Provas:
      flowcell `25HG5CLT4:5` contra `23NNGLLT4:4` na planilha; a pasta contém as
      amostras 4, 6 e 11, inexistentes no experimento da larva. Os corretos são
      `E:\Eulalio\RNA-Seq_A_gemmatalis_GORE3\ID-18_{1,2}.fastq.gz`
      (cabeçalho `LH00129:576:23NNGLLT4:4`).
- [x] **0.1b** md5 dos **dois** arquivos conferidos contra o `md5sum.txt` da
      Macrogen: `ID-18_1 = a133dc776a704cc5360bc18c7be455b8`,
      `ID-18_2 = bba7e8e65a512ac2c35f7e9cc5c9975f`. 33.478.105 pares em cada.
- [x] **0.1c** Pacote de submissão pronto em `submissao_SRA/`.
      Falta só o acesso, que só existe depois de submeter.
- [x] **0.2** Tamanhos amostrais em Métodos (2.1) **e em todas as legendas**
      de figura e tabela, nos dois idiomas.
- [x] **0.3** Destaques: 5, o mais longo com **78 caracteres** (limite 80).
      `codigo/31_destaques.py` tem `assert` do limite e gera os dois idiomas.

## Bloco 1 — anotação funcional e vias (pedidos 1 e 7)
- [x] **1.1** KEGG por KofamScan: 7.211 genes com KO, 5.511 KOs, 4.071 genes em
      430 vias, 351 testáveis. 43 GSEA + 19 ORA após excluir mapas de doença
      humana e de outros reinos, que aparecem por conteúdo gênico compartilhado
      de OXPHOS/ribossomo/proteassoma — **artefato de nomenclatura, marcado e
      excluído da interpretação**.
- [x] **1.2** GO: 11.408 genes, 18.287 termos.
- [x] **1.3** Enriquecimento com inferência: universo 12.500, 7.264 conjuntos,
      10.000 permutações. **525 GSEA + 670 ORA, 403 nos dois.** Achado não
      previsto: direcionamento ao RE via SRP (56/64, razão de chances 111,1).
      Honestidade obrigatória: com 10.000 permutações o q da permutação **satura
      em 2,3 × 10⁻³**; os q de Fisher, que não têm esse piso, é que medem força.
- [x] **1.4** Domínios de regulação proteolítica, imunidade inata e melanização
      (`codigo/33`), com as contagens reconciliadas pela fonte canônica.

## Bloco 2 — evolução das proteínas de reserva (pedidos 3 e 4)
- [x] **2.1** Filogenia ML: IQ-TREE 3.1.1, Q.PFAM+F+R4 por BIC, 63 seq × 668
      colunas, logL −41.478,26. As 10 atribuições com SH-aLRT 95,5–100 e
      UFBoot 96–100.
- [x] **2.2** dN/dS par a par (yn00, PAML; HyPhy estava disponível mas yn00
      responde a pergunta com menos suposições). 5 de 45 pares utilizáveis;
      **ω de 0,0226 a 0,1475, mediana 0,0746, todos ≪ 1** → seleção purificadora.
      Os 40 descartados têm dS saturado (1,37–4,48, erro padrão até 8,62).
- [x] **2.3** Modo de duplicação e datação relativa: **7 de 10 posteriores** à
      separação da linhagem, **9 de 10 em tandem**. Par mais recente 99,55%
      idêntico, a 2.850 pb, distância ML 0,0044.

## Bloco 3 — genômica comparativa e sintenia (pedido 2)
- [x] **3.1** 7 genomas de lepidópteros em nível de cromossomo (NCBI).
- [x] **3.2** Ortologia por melhor acerto recíproco (DIAMOND 2.2.1):
      9.948–11.391 pares por espécie.
- [x] **3.3** Microssintenia + permutação: agrupamento de 57.766 pb com 7 genes
      (só 9 genes anotados de qualquer tipo na janela), **159× mais compacto que
      o acaso, p = 3,5 × 10⁻⁵** em 200.000 sorteios. Recuperado nas 5 outras
      espécies, 117–208× mais compacto, significativo em 4 das 5.

## Bloco 4 — estrutura 3D (pedido 5) — **BLOQUEADO**
- [ ] **4.1** Predição dos 8 alvos. Preparada (`estrutura/_servidor.faa`), fila
      montada, **não executada: a GPU do servidor caiu do barramento PCIe**.
- [ ] **4.2** Foldseek contra o PDB — depende de 4.1.
- [ ] **4.3** pLDDT/pTM por modelo — depende de 4.1.

O alvo de maior valor científico é `LOC142980378`: **o inibidor de protease mais
abundante do órgão** (1.857 TPM, 130ª posição) e **sem anotação**.

Diagnóstico da GPU: `current_link_speed = Unknown`, `current_link_width = 63`
(0x3F) — o espaço de configuração devolve `0xFFFF`. Sem erro AER registrado.
Recuperação por software esgotada: `modprobe -r nvidia_drm` entrou em laço a 95%
de CPU e deixou o módulo com refcount `-1`, o que bloqueia qualquer operação de
módulo seguinte. **Só sai com reinício**; se não bastar, com corte de energia.
Script em `codigo/servidor/recupera_gpu.sh` (diagnóstico por padrão,
`--executar` para agir). Ao retomar: `nvidia-smi -L` + teste curto de CUDA
**antes** de lançar carga, e um job de GPU por vez.

## Bloco 5 — transcriptômica comparativa (pedido 6)
- [x] **5.1** Bibliotecas públicas de corpo gorduroso no SRA, com o campo de
      tecido lido no **BioSample de cada corrida**. A conferência pegou erros
      reais: todas as candidatas de *M. sexta* e 2 de 3 de *H. armigera* eram
      intestino médio e foram rejeitadas. *S. exigua* caiu depois, porque a
      montagem GCA_902829305.4 não traz transcriptoma.
- [x] **5.2** Quantificação de cada biblioteca contra o transcriptoma da
      **própria espécie** (Salmon 1.10.3), para não introduzir viés de
      mapeamento. 76,31–90,89% mapeado.
- [x] **5.3** Comparação por ortólogos 1:1 com ρ de Spearman e IC por bootstrap
      **sobre genes**: 0,476 a 0,763 em 10.682–11.389 pares.

## Bloco 6 — reescrita e auditoria
- [x] **6.1** Reformatado para Elsevier: destaques antes do resumo, declarações
      no padrão (CRediT, conflito de interesse, financiamento, disponibilidade
      de dados, ética), referências em estilo Elsevier, resumo em **248
      palavras** (limite 250 das três revistas indicadas).
- [x] **6.2** Resultados novos incorporados nos dois idiomas: métodos 2.6 a 2.11,
      resultados 3.12 a 3.14, Figura 6, Tabelas 6 a 10.
- [x] **6.3** Auditoria: **EN 111 verificações OK / 0 falhas; PT 32 OK / 0
      falhas**. 32 referências, todas verificadas nesta sessão por Crossref ou
      NCBI; 0 em estilo antigo.

---

## Erros reais encontrados e corrigidos

Registro honesto do que a revisão pegou. Nenhum destes foi sinalizado pelo
editor: todos vieram de conferir número por número contra o CSV.

1. **A "terceira profenoloxidase" não existia.** O texto dizia "doze genes; três
   eram PPO" e depois "os dez restantes" — 12 − 3 = 9. A suposta terceira era
   `gene-Ppox`, protoporfirinogênio oxidase (`Amino_oxidase`, PF01593), **sem**
   domínio de hemocianina. Correto: duas PPO, 14,07 TPM.
2. **Número sem origem reproduzível:** "lisozima: 18 genes, 3.658 TPM" não saía
   de nenhum script. Correto, por domínio: 20 genes, 3.662,7 TPM.
3. **Subcontagens por consultar só nome ou só acesso** em `gene_to_pfam.csv`,
   que mistura as duas formas: Kazal 42→45, I29 33→34, pacifastina 5→7,
   catepsina 25→28, carboxipeptidase 40→42, tripsina 320→321, inibidores
   181→**187 genes, 9.345,8 TPM, 0,935%**.
4. **Troca de critério em AMP** (nome → domínio, conforme a regra do projeto):
   19/352/pos.986 → 22/386,6/pos.842. E a afirmação "nenhum gene de moricina ou
   defensina recuperável" era falsa: existem, a zero TPM.
5. **Dois modelos gênicos anômalos, não um.** `LOC142979612` (1.387 aa, 1,91× a
   mediana das referências) vinha apresentado como atribuição limpa.
6. **Referência bibliográfica errada.** A ref. 4 tinha autores e título
   incorretos. A real, verificada por Crossref: Carvalho, R.B.R., Andrade,
   F.G. de, Levy, S.M., Moscardi, F., Falleiros, Â.M.F., 2013. Braz. Arch. Biol.
   Technol. 56, 303–310. doi 10.1590/S1516-89132013000200016.
7. **`PF00881` na lista de peptídeos antimicrobianos** — é nitrorredutase.
   Removido; `PF01097` (defensina de inseto) posto no lugar.
8. **A Figura 5 contradizia o texto.** O `codigo/23`, que alimenta as figuras,
   usava listas de domínio mais estreitas que a fonte canônica: a figura
   mostrava 320 tripsinas e 25 catepsinas enquanto o texto dizia 321 e 28.
9. **Uma serpina entre as proteínas de reserva.** Uma lista que digitei à mão pôs
   `LOC142979903` (`PF00079`, serpina) no lugar de `LOC142979613` (arilforina α,
   com os três domínios de hemocianina). Chegou à Tabela 9. O sinal estava à
   vista: o "ortólogo" dela em *B. mori* saiu como `serpin-9`. Os 6,6023% não
   mudaram, porque o arquivo canônico sempre usou a lista correta por domínio.
10. **Legenda da Figura 1 com o universo errado:** trazia 12.500 genes (que é o
    universo *anotado* do enriquecimento) onde a figura mostra a biblioteca
    inteira, 15.773 genes com 11.013 detectados.
11. **O enriquecimento mudou na reexecução** e o texto ficara com os números
    antigos: 525 conjuntos GSEA, não 536, e o maior escore normalizado passou a
    ser ribossomo citosólico, não tradução.

Os erros 8, 9 e 11 agora têm verificação automática na auditoria, que os pegaria
de novo. O erro 9 gerou a regra mais dura do projeto: **marcador de família
sempre por domínio Pfam, nunca por lista digitada.**
