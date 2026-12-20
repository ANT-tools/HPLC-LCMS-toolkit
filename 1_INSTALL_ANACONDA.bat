@echo off
setlocal EnableExtensions
cd /d "%~dp0"
echo ============================================================
echo HPLC / LC-MS Toolkit v0.5.6 - ONE-TIME ANACONDA SETUP
echo ============================================================
echo This installs a PRIVATE Conda environment named hplc_lcms_056.
echo It does not change your existing Anaconda environments.
echo You need an Internet connection on this first run.
echo.
call "%~dp0FIND_CONDA_EASY.bat"
if errorlevel 1 goto :fail
echo Found Conda at "%CONDA_BAT%"
echo.
call "%CONDA_BAT%" create -n hplc_lcms_056 python=3.11 pip -y
if errorlevel 1 (
    echo.
    echo Conda could not create a new environment. If this environment
    echo already exists, the script will try to activate it.
)
call "%CONDA_BAT%" activate hplc_lcms_056
if errorlevel 1 goto :fail
python -c "import sys; assert sys.version_info[:2] == (3, 11), 'Expected Python 3.11'; print(sys.version)"
if errorlevel 1 goto :fail
echo.
echo Installing toolkit packages; this first-time step may take a while.
python -m pip install --upgrade pip
if errorlevel 1 goto :fail
REM The unrelated package 'rainbow' shadows the needed 'rainbow-api'.
python -m pip uninstall -y rainbow
python -m pip install -e .
if errorlevel 1 goto :fail
python -c "import rainbow, scienceplots, rdkit, PySide6, pyqtgraph; assert callable(getattr(rainbow, 'read', None)), 'Incorrect rainbow package'; print('All imports OK; chromatography reader:', rainbow.__file__)"
if errorlevel 1 goto :fail
echo.
echo ============================================================
echo SUCCESS: All dependencies installed and verified.
echo From now on double-click 2_START_TOOLKIT.bat to open the GUI.
echo ============================================================
pause
exit /b 0
:fail
echo.
echo Setup could not finish. Please send the FIRST ERROR shown above.
echo Do not run the GUI until the environment installs successfully.
pause
exit /b 1
