@echo off
setlocal EnableExtensions
cd /d "%~dp0"
call "%~dp0toolkit_env.bat"
call "%~dp0FIND_CONDA_EASY.bat"
if errorlevel 1 goto :fail
call "%CONDA_BAT%" activate "%HPLC_TOOLKIT_ENV%"
if errorlevel 1 goto :fail
python "%~dp0run_gui.py"
if errorlevel 1 goto :fail
exit /b 0
:fail
echo.
echo Cannot launch with Conda environment "%HPLC_TOOLKIT_ENV%".
echo Edit toolkit_env.bat or open run_gui.py in Spyder with your existing interpreter.
pause
exit /b 1
