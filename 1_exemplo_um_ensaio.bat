@echo off
chcp 65001 >nul
cd /d "%~dp0"
echo Simulando um ensaio SPT (areia media, 20 m de hastes)...
python exemplo.py --ell 20
start "" "saida\exemplo_ensaio.png"
pause
