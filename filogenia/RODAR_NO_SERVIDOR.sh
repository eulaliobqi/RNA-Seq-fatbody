#!/usr/bin/env bash
# Filogenia de maxima verossimilhanca das hexamerinas - rodar NO SERVIDOR.
#
# A arvore de NJ gerada localmente (codigo/16) ja resolve a atribuicao de
# familia, com 100% de bootstrap nos clados que importam. Este script refaz a
# analise por maxima verossimilhanca, com selecao de modelo, que e o padrao
# esperado numa figura de artigo.
#
# Regras do projeto respeitadas aqui:
#   - rodar destacado em screen, nunca interativo
#   - teto de CPU em 16 dos 32 nucleos
#   - encerrar a sessao do screen ao fim e rodar screen -wipe
#
# Uso (defina SERVIDOR com o seu proprio destino, usuario@host):
#   SERVIDOR=usuario@host
#   scp filogenia/hexamerinas.faa "$SERVIDOR":~/filogenia_hexamerina/
#   ssh "$SERVIDOR"
#   cd ~/filogenia_hexamerina && bash RODAR_NO_SERVIDOR.sh
set -euo pipefail

DIR=~/filogenia_hexamerina
NOME=hexamerinas
THREADS=16          # metade dos 32 nucleos, conforme a politica de carga

mkdir -p "$DIR" && cd "$DIR"

# --- ambiente (mamba, nunca conda) ---------------------------------------
if ! command -v mafft >/dev/null || ! command -v iqtree2 >/dev/null; then
  echo ">> criando ambiente filo com mamba"
  mamba create -y -n filo -c bioconda -c conda-forge mafft iqtree trimal
fi
# shellcheck disable=SC1091
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate filo

echo ">> carga atual do servidor (nao lancar se estiver cheio):"
uptime

# --- alinhamento ----------------------------------------------------------
echo ">> MAFFT L-INS-i"
mafft --localpair --maxiterate 1000 --thread "$THREADS" \
      "${NOME}.faa" > "${NOME}_mafft.faa"

# --- limpeza de colunas ---------------------------------------------------
echo ">> trimAl (gappyout)"
trimal -in "${NOME}_mafft.faa" -out "${NOME}_trim.faa" -gappyout

# --- maxima verossimilhanca ----------------------------------------------
# -m MFP  : ModelFinder escolhe o modelo de substituicao
# -B 1000 : bootstrap ultrarrapido
# -alrt   : teste SH-aLRT, complementar ao bootstrap
echo ">> IQ-TREE 2"
iqtree2 -s "${NOME}_trim.faa" -m MFP -B 1000 -alrt 1000 \
        -T "$THREADS" -pre "${NOME}_ml" --seed 1

echo
echo ">> pronto. Arquivos principais:"
echo "   ${DIR}/${NOME}_ml.treefile    arvore com suportes"
echo "   ${DIR}/${NOME}_ml.iqtree      relatorio, inclui o modelo escolhido"
echo
echo ">> trazer de volta com:"
echo "   scp \"\$SERVIDOR\":${DIR}/${NOME}_ml.treefile filogenia/"
