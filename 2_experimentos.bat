@echo off
chcp 65001 >nul
cd /d "%~dp0"
echo Experimentos controlados E1-E3 (alguns minutos)...
python experimentos.py
start "" "saida\figuras"
pause
