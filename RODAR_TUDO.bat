@echo off
chcp 65001 >nul
cd /d "%~dp0"
echo === 1/5 testes fisicos ===
python -m pytest testes -q || goto erro
echo === 2/5 exemplo ===
python exemplo.py --ell 20 || goto erro
echo === 3/5 experimentos ===
python experimentos.py || goto erro
echo === 4/5 banco (3600 ensaios) ===
python gerar_banco.py || goto erro
echo === 5/5 analises ===
python analisar.py || goto erro
type saida\log_execucao.txt
start "" "saida\figuras"
echo Pronto.
pause
exit /b 0
:erro
echo ERRO - veja a mensagem acima.
pause
exit /b 1
