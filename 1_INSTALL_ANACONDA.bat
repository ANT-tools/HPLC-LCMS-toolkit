@echo off
setlocal EnableExtensions
cd /d "%~dp0"
echo ============================================================
echo HPLC / LC-MS Toolkit v6.1 - INSTALL INTO EXISTING CONDA ENV
 echo ============================================================
echo This does NOT create or modify a separate toolkit environment.
echo Please edit toolkit_env.bat if your existing environment is named differently.
call "%~dp0toolkit_env.bat"
call "%~dp0FIND_CONDA_EASY.bat"
if errorlevel 1 goto :fail
call "%CONDA_BAT%" activate "%HPLC_TOOLKIT_ENV%"
if errorlevel 1 (
    echo Environment "%HPLC_TOOLKIT_ENV%" was not found.
    echo Run 'conda env list', then edit toolkit_env.bat to match.
    goto :fail
)
python -c "import sys; assert sys.version_info >= (3,10), 'Python 3.10 or newer required';print('Using',sys.executable)"
if errorlevel 1 goto :fail
REM A conflicting rainbow package can be removed manually if validation fails.
python -m pip install -e .
if errorlevel 1 goto :fail
python -c "import PySide6, pyqtgraph, scipy, rainbow; assert callable(getattr(rainbow, 'read', None));print('Dependencies verified')"
if errorlevel 1 goto :fail
echo.
echo SUCCESS. Open run_gui.py in Spyder with this same Python interpreter,
echo or double-click 2_START_TOOLKIT.bat.
pause
exit /b 0
:fail
echo.
echo Setup failed. No new Conda environment was created.
pause
exit /b 1
