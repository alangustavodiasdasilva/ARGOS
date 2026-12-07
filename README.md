# ARGOS

Sistema de investigação e detecção de variabilidade estelar com dados públicos do TESS.

> *Detectar é apenas o começo. Demonstrar é o objetivo.*

**Fase atual:** 1 — prova de conceito científica. Veja `docs/FASE0_PLANEJAMENTO.md`.

## Instalação (Windows)

O ambiente virtual e os dados ficam **fora do OneDrive** para evitar sincronização de GB de arquivos.

```powershell
py -3.12 -m venv C:\argos_venv
C:\argos_venv\Scripts\python.exe -m pip install -r requirements.lock
C:\argos_venv\Scripts\python.exe -m pip install -e . --no-deps
```

Diretório de dados: variável de ambiente `ARGOS_DATA_DIR` (padrão `C:\argos_data`).

## Uso

```powershell
argos baixar --alvo "CM Dra"
argos analisar --alvo "CM Dra"
argos diagnostico
```

## Testes

```powershell
pytest                 # unitários + científicos (usam cache local)
pytest --rede          # inclui testes que acessam o MAST
```
