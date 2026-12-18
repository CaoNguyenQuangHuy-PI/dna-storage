@echo off
cd /d "%~dp0"
echo DNA storage web: http://127.0.0.1:8000  (dong cua so nay de tat)
.venv\Scripts\python.exe -m dnastore web
pause
