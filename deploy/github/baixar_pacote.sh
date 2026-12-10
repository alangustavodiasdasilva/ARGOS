#!/usr/bin/env bash
# Baixa os JSON por estrela de uma release (fichas, auditoria) para uma pasta.
# Uma release do GitHub aceita no máximo 1000 arquivos, então os JSON vão empacotados (*.tar.gz).
# Enquanto a release ainda não tiver pacote, lê os arquivos soltos do formato antigo.
# Uso: bash deploy/github/baixar_pacote.sh <release> <pasta>
set -u
rel="$1"; dir="$2"
mkdir -p "$dir"; tmp=$(mktemp -d)
if gh release download "$rel" --pattern '*.tar.gz' --dir "$tmp" 2>/dev/null && ls "$tmp"/*.tar.gz >/dev/null 2>&1; then
  for t in "$tmp"/*.tar.gz; do tar -xzf "$t" -C "$dir" --no-same-owner || exit 1; done
else
  gh release download "$rel" --pattern 'TIC_*.json' --dir "$dir" --clobber || echo "nada guardado em $rel ainda"
fi
echo "$rel: $(find "$dir" -name 'TIC_*.json' | wc -l) arquivo(s)"
