# ARGOS na Oracle Cloud (Always Free)

Roda a varredura 24 h numa VM gratuita; o notebook fica só para olhar o painel.
Este roteiro ainda não foi executado numa VM real: foi escrito a partir de como o ARGOS
roda no Windows. Se algum passo falhar, anote a mensagem.

## 1. Criar a VM (no site da Oracle)

- Imagem: **Ubuntu 24.04** (traz Python 3.12, que o ARGOS exige).
- Forma: **VM.Standard.A1.Flex** (ARM), 2 OCPU e 12 GB já sobram. Se aparecer
  "out of capacity", tente outro domínio de disponibilidade ou outra hora do dia.
  A alternativa gratuita (VM.Standard.E2.1.Micro, 1 GB de RAM) é fraca demais para a análise.
- Chave SSH: deixe a Oracle gerar e **baixe a chave privada** (só aparece uma vez).
- Rede: mantenha o padrão (só a porta 22 aberta). Não abra a 8765.

## 2. Mandar o código (do notebook, no PowerShell)

Troque `CHAVE` pelo caminho da chave baixada e `IP` pelo IP público da VM.

```powershell
git -C "$HOME\OneDrive\Desktop\ARGOS" bundle create "$HOME\argos.bundle" main
scp -i CHAVE "$HOME\argos.bundle" ubuntu@IP:~
```

Para levar também o banco com o que já foi analisado (opcional; pare a varredura local antes):

```powershell
scp -i CHAVE C:\argos_data\argos.db ubuntu@IP:~
```

## 3. Instalar (dentro da VM)

```bash
ssh -i CHAVE ubuntu@IP
git clone ~/argos.bundle ~/ARGOS
mkdir -p ~/argos_data && [ -f ~/argos.db ] && mv ~/argos.db ~/argos_data/
bash ~/ARGOS/deploy/oracle/instalar.sh
```

Obs.: os relatórios gráficos antigos ficam no notebook; as análises novas geram os delas na VM.

## 4. Ver o painel (do notebook)

Deixe este comando aberto e acesse http://localhost:8765 no navegador:

```powershell
ssh -i CHAVE -N -L 8765:127.0.0.1:8765 ubuntu@IP
```

Antes, feche o painel local, que usa a mesma porta.

## Dia a dia

- Ver o que está fazendo: `journalctl -u argos -f`
- Parar / ligar: `sudo systemctl stop argos` / `sudo systemctl start argos`
- Atualizar o código: gere e envie o bundle de novo, depois na VM
  `cd ~/ARGOS && git pull ~/argos.bundle main && sudo systemctl restart argos`

A Oracle pode recolher VMs gratuitas que ficam ociosas por 7 dias; com a varredura ligada isso não acontece.
