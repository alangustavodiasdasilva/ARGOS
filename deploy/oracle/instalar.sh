#!/usr/bin/env bash
# Instala o ARGOS numa VM Ubuntu 24.04 (Oracle Cloud Always Free, ARM ou AMD) e deixa a
# varredura autônoma rodando como serviço: liga sozinha no boot e volta se cair.
#
# Uso, já dentro da VM e com o código em ~/ARGOS:
#     bash ~/ARGOS/deploy/oracle/instalar.sh
#
# O painel escuta só em 127.0.0.1 (não tem senha): nunca abra a porta 8765 na internet.
# Para ver do seu computador, use um túnel SSH (ver deploy/oracle/LEIA-ME.md).
set -euo pipefail

PROJETO="${PROJETO:-$HOME/ARGOS}"
VENV="$HOME/argos_venv"
DADOS="$HOME/argos_data"

[ -f "$PROJETO/pyproject.toml" ] || { echo "Não achei o código em $PROJETO"; exit 1; }

sudo apt-get update -y
sudo apt-get install -y python3-venv python3-pip git

python3 -m venv "$VENV"
"$VENV/bin/pip" install --upgrade pip
"$VENV/bin/pip" install -e "$PROJETO"
mkdir -p "$DADOS"

sudo tee /etc/systemd/system/argos.service >/dev/null <<EOF
[Unit]
Description=ARGOS: painel e varredura autonoma
After=network-online.target
Wants=network-online.target

[Service]
User=$USER
WorkingDirectory=$PROJETO
Environment=ARGOS_DATA_DIR=$DADOS
Environment=PORT=8765
ExecStart=$VENV/bin/argos painel --nao-abrir --varrer
Restart=always
RestartSec=30

[Install]
WantedBy=multi-user.target
EOF

sudo systemctl daemon-reload
sudo systemctl enable --now argos.service
sleep 5
systemctl --no-pager --lines=15 status argos.service || true
echo
echo "Pronto. Acompanhar: journalctl -u argos -f    Parar: sudo systemctl stop argos"
