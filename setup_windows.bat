@echo off
setlocal
cd /d "%~dp0"

if not exist .venv\Scripts\python.exe (
    py -m venv .venv
)
call .venv\Scripts\activate.bat

python -m pip install --upgrade pip

REM Two different PyPI distributions use the import name "rainbow".
REM Remove both, then let this project install the correct chromatography
REM package (rainbow-api) declared in pyproject.toml.
python -m pip uninstall -y rainbow rainbow-api >nul 2>&1
pip install -e .

REM Verify that the imported module is really rainbow-api and exposes
REM the chromatography reader before reporting a successful installation.
python -c "import rainbow; assert callable(getattr(rainbow,'read',None)), 'Wrong rainbow package imported'; print('rainbow-api verified:', getattr(rainbow,'__file__','unknown'))"
if errorlevel 1 (
    echo.
    echo ERROR: rainbow-api verification failed.
    echo Please send the output above so the HPLC dependency can be diagnosed.
    pause
    exit /b 1
)

echo.
echo Installation complete and rainbow-api verified.
echo Run run_windows.bat to start the toolkit.
pause
