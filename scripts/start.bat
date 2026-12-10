@echo off
cd /d "%~dp0.."
if not exist ".venv\Scripts\python.exe" (
 echo Run scripts\install.bat first.
 pause
 exit /b 1
)
".venv\Scripts\python.exe" scripts\bootstrap.py
if errorlevel 1 exit /b 1
".venv\Scripts\python.exe" -m streamlit run app\main.py --server.address 127.0.0.1 --server.port 8501 --browser.gatherUsageStats false

