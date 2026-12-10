@echo off
cd /d "%~dp0.."
".venv\Scripts\python.exe" scripts\backup.py
if errorlevel 1 exit /b 1
git pull --ff-only
if errorlevel 1 exit /b 1
call scripts\install.bat

