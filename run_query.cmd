@echo off
setlocal
pushd "%~dp0" || exit /b 2
chcp 65001 >nul
set "PYTHONUTF8=1"
set "PYTHONDONTWRITEBYTECODE=1"
python main.py
set "result=%ERRORLEVEL%"
popd
pause
exit /b %result%
