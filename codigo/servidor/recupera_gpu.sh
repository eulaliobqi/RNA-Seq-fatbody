#!/usr/bin/env bash
# Recuperacao da GPU que caiu do barramento PCIe (RTX 5070 Ti, 0000:01:00.0).
#
# DIAGNOSTICO (28/12/2026 18:2x):
#   current_link_speed = Unknown, current_link_width = 63 (0x3F) -> o espaco de
#   configuracao devolve 0xFFFF, isto e, a placa esta presente eletricamente mas
#   nao responde mais a ciclos de configuracao. Modulos carregados, /dev/nvidia*
#   presentes, NENHUM processo com descritor aberto, sem erros AER registrados.
#   reset_method oferece "flr bus".
#
# USO:  sudo bash recupera_gpu.sh            -> so diagnostica, nao mexe em nada
#       sudo bash recupera_gpu.sh --executar -> tenta recuperar, em etapas
#
# As etapas vao da menos para a mais invasiva e PARAM assim que a GPU responder.
# Esta maquina nao tem GPU integrada: se a recuperacao falhar, o console local
# pode ficar sem video ate reiniciar. O acesso por ssh NAO depende disso.
set -u
DEV=0000:01:00.0
D=/sys/bus/pci/devices/$DEV
AGIR=0; [ "${1:-}" = "--executar" ] && AGIR=1

say(){ printf "\n\033[1m%s\033[0m\n" "$*"; }
ok(){  printf "  \033[32m%s\033[0m\n" "$*"; }
bad(){ printf "  \033[31m%s\033[0m\n" "$*"; }

gpu_viva(){ timeout 30 nvidia-smi -L >/dev/null 2>&1; }

say "0. estado atual"
printf "  enlace: speed=%s width=%s  power=%s\n" \
  "$(cat $D/current_link_speed 2>&1)" "$(cat $D/current_link_width 2>&1)" \
  "$(cat $D/power_state 2>&1)"
if gpu_viva; then ok "a GPU ja responde; nada a fazer"; nvidia-smi -L; exit 0; fi
bad "nvidia-smi nao obtem o handle do dispositivo"

# ---- seguranca: ninguem pode estar usando a placa --------------------------
say "1. conferindo que ninguem esta usando a GPU"
EM_USO=$(ls -l /proc/*/fd 2>/dev/null | grep -c nvidia)
if [ "$EM_USO" -ne 0 ]; then
  bad "ha $EM_USO descritor(es) aberto(s) em /dev/nvidia*; abortando"
  bad "feche os processos antes (fuser -v /dev/nvidia*)"; exit 1
fi
ok "nenhum descritor aberto"
if pgrep -x Xorg >/dev/null || systemctl is-active --quiet display-manager; then
  bad "ha servidor grafico ativo; pare-o antes (systemctl stop display-manager)"
  exit 1
fi
ok "nenhum servidor grafico ativo"

[ "$AGIR" -eq 0 ] && { say "modo diagnostico"; echo "  releia com --executar para tentar recuperar"; exit 0; }

# ---- etapa A: recarregar os modulos ----------------------------------------
say "A. recarregando os modulos do driver"
systemctl stop nvidia-persistenced 2>/dev/null
for m in nvidia_uvm nvidia_drm nvidia_modeset nvidia; do
  modprobe -r $m 2>&1 | sed 's/^/    /'
done
if lsmod | grep -q "^nvidia"; then
  bad "algum modulo nao descarregou:"; lsmod | grep "^nvidia" | sed 's/^/    /'
else
  ok "todos os modulos descarregados"
fi
modprobe nvidia && modprobe nvidia_uvm 2>/dev/null
sleep 3
if gpu_viva; then ok "RECUPERADA recarregando o driver"; nvidia-smi -L; exit 0; fi
bad "ainda nao responde (esperado: a falha e de hardware, nao de driver)"

# ---- etapa B: reset de funcao no PCIe --------------------------------------
say "B. reset de funcao (FLR) no PCIe"
for m in nvidia_uvm nvidia_drm nvidia_modeset nvidia; do modprobe -r $m 2>/dev/null; done
if [ -e $D/driver/unbind ]; then
  echo "$DEV" > $D/driver/unbind 2>&1 && ok "driver desvinculado"
fi
echo 1 > $D/reset 2>&1 && ok "reset emitido" || bad "o reset falhou"
sleep 5
printf "  enlace apos o reset: speed=%s width=%s\n" \
  "$(cat $D/current_link_speed 2>&1)" "$(cat $D/current_link_width 2>&1)"
modprobe nvidia && modprobe nvidia_uvm 2>/dev/null
sleep 3
if gpu_viva; then ok "RECUPERADA pelo reset de funcao"; nvidia-smi -L; exit 0; fi
bad "ainda nao responde"

# ---- etapa C: remover e reescanear o barramento ----------------------------
say "C. removendo do barramento e reescaneando"
for m in nvidia_uvm nvidia_drm nvidia_modeset nvidia; do modprobe -r $m 2>/dev/null; done
echo 1 > $D/remove 2>&1 && ok "dispositivo removido"
sleep 3
echo 1 > /sys/bus/pci/rescan 2>&1 && ok "barramento reescaneado"
sleep 5
if [ -d $D ]; then
  printf "  enlace apos o rescan: speed=%s width=%s\n" \
    "$(cat $D/current_link_speed 2>&1)" "$(cat $D/current_link_width 2>&1)"
else
  bad "o dispositivo nao reapareceu em $D"
fi
modprobe nvidia && modprobe nvidia_uvm 2>/dev/null
sleep 3
if gpu_viva; then ok "RECUPERADA pelo remove+rescan"; nvidia-smi -L; exit 0; fi

# ---- nada funcionou ---------------------------------------------------------
say "nenhuma etapa por software recuperou a placa"
cat <<'FIM'
  O proximo passo e reiniciar:            sudo reboot
  Se depois do reboot continuar caida, o estado so sai com corte de energia:
  desligar por completo (shutdown -h now), tirar da tomada por ~30 s e ligar.

  Antes de voltar a usar, conforme a regra do projeto:
      nvidia-smi -L  &&  teste curto de CUDA
  E so entao lancar carga, um job de GPU por vez.
FIM
exit 1
