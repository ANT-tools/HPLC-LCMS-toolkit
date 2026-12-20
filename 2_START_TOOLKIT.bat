@echo off
setlocal EnableExtensions
cd /d "%~dp0"
call "%~dp0FIND_CONDA_EASY.bat"
if errorlevel 1 goto :fail
call "%CONDA_BAT%" activate hplc_lcms_056
if errorlevel 1 goto :fail
python "%~dp0run_gui.py"
if errorlevel 1 goto :fail
exit /b 0
:fail
echo.
echo Unable to launch the toolkit. Make sure 1_INSTALL_ANACONDA.bat
 echo was completed successfully, then try again.
pause
exit /b 1
