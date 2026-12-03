@echo off
setlocal
cd /d "%~dp0"
set "PYTHONUTF8=1"
set "PYTHONDONTWRITEBYTECODE=1"
set "AMPDOCK_BUNDLED_PY=%USERPROFILE%\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe"
if exist "%AMPDOCK_BUNDLED_PY%" (
  "%AMPDOCK_BUNDLED_PY%" gui\launch.py %*
  goto finished
)
where py >nul 2>&1
if not errorlevel 1 (
  py -3 gui\launch.py %*
  goto finished
)
where python >nul 2>&1
if not errorlevel 1 (
  python gui\launch.py %*
  goto finished
)
echo AMPDock Repair requires Python 3.10 or newer.
cmd /c exit 1
:finished
set "AMPDOCK_EXIT=%ERRORLEVEL%"
if not "%AMPDOCK_EXIT%"=="0" pause
exit /b %AMPDOCK_EXIT%
