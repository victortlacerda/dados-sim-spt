@echo off
chcp 65001 >nul
cd /d "%~dp0"
set N=100
set /p N=Casos por estrato (36 estratos; Enter = 100): 
python gerar_banco.py --n %N%
type saida\log_execucao.txt
pause
