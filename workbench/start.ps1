$ErrorActionPreference = 'Stop'
Set-Location -LiteralPath $PSScriptRoot
python run.py serve --port 8791
