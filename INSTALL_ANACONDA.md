# Installing v0.4.2 with Anaconda Prompt (Windows)

This is the recommended installation route if Windows blocks the supplied `.bat` helpers.

## 1. Extract the release ZIP
For example:

```text
D:\Analysis tools\HPLC_LCMS_Toolkit_v0.5.2
```

Open **Anaconda Prompt**.

## 2. Change into the extracted toolkit folder

```bat
cd /d "D:\Analysis tools\HPLC_LCMS_Toolkit_v0.5.2"
```

Adjust the path to match your machine.

## 3. Create a dedicated environment

```bat
conda create -n lcms-toolkit python=3.12 -y
conda activate lcms-toolkit
```

If you already created this environment for an earlier release, simply run:

```bat
conda activate lcms-toolkit
```

## 4. Remove the unrelated `rainbow` package if present

```bat
python -m pip uninstall -y rainbow
```

The HPLC dependency we need is called `rainbow-api` on PyPI but imports as `rainbow`. Installing the unrelated package named `rainbow` can shadow it.

## 5. Install/update dependencies

```bat
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

This installs PySide6, pyqtgraph, RDKit, `rainbow-api`, SciencePlots, and the other toolkit dependencies.

## 6. Install the toolkit into the environment

```bat
python -m pip install -e .
```

## 7. Verify the key packages

```bat
python -c "import rainbow, scienceplots, rdkit, PySide6, pyqtgraph; print('Dependencies OK'); print('rainbow:', rainbow.__file__)"
```

The reported `rainbow` path should point into the active `lcms-toolkit` environment's `site-packages` folder.

## 8. Launch

```bat
python run_gui.py
```

You can also launch the installed entry point:

```bat
hplc-lcms-toolkit
```

## Updating to a newer source release
Activate the same environment, change into the newly extracted version, then run:

```bat
conda activate lcms-toolkit
python -m pip uninstall -y rainbow
python -m pip install -r requirements.txt --upgrade
python -m pip install -e .
python run_gui.py
```

## Troubleshooting
Open **Help → System diagnostics…** inside the program and use **Copy diagnostics**. It reports package versions and identifies the common `rainbow`/`rainbow-api` collision.

SciencePlots is configured with the `no-latex` override by default, so a LaTeX installation is not required unless you explicitly choose to disable that override.
