# OligoHunter v6.2.0 — Terminal initiators and end-group modifications

## Why two mechanisms exist

When predicting MS oligomer signals, a full **terminal building block** is not the
same as a cap applied to an existing chain. In addition to monomer repeat length
`n`, the toolkit tracks `total_residues`.

Let `M` be the neutral mass of the chosen repeat molecule, `W` be the exact mass
of H2O, `B_N`/`B_C` be masses of attached terminal building-block molecules,
and `D_N`/`D_C` be mass increments from end-capping existing termini:

- **Unmodified**: `n M - (n-1) W`.
- **N-terminal pyroglutamyl or N-acetyl-AA block**: `n M + B_N - n W`.
- **C-terminal amino-acid methyl ester block**: `n M + B_C - n W`.
- **Both additional end blocks**: `n M + B_N + B_C - (n+1) W`.
- **Acetyl cap on an existing amino end**: `n M - (n-1) W + D_N`.
- **Methyl esterification of an existing carboxyl end**: `n M - (n-1) W + D_C`.
- **Mixed blocks/caps**: add all selected masses, and remove exactly one
  additional water for each **full building block**.

If complete formulas are present, the toolkit uses atom counts first, subtracts
`H2O` in integer counts, then calculates the monoisotopic mass from the product
formula. Those formulas also drive optional isotope predictions. A mass-only
custom group yields an m/z target but disables theoretical formula-isotope
comparison for that target.

### Common end groups

| Selection | Formula used | Term | Effect | Example with Ala repeats |
|---|---|---|---|---|
| Pyroglutamic acid, N terminal | C5H7NO3 | full block | +1 residue, −H2O | pGlu–Ala₂ (3 total residues) |
| N-acetyl group, N terminal | +C2H2O | cap | end modification only | Ac–Ala₂ (2 total residues) |
| N-acetylglycine, N terminal | C4H7NO3 | full block | +1 residue, −H2O | Ac-Gly–Ala₂ (3 residues) |
| Methyl ester at existing C terminus | +CH2 | cap | end modification only | Ala₂–OMe (2 residues) |
| Glycine methyl ester, C terminus | C3H7NO2 | full block | +1 residue, −H2O | Ala₂–Gly-OMe (3 residues) |

The N-acetyl-AA and methyl-AA-ester *building block* presets are generated from
all amino acids in the library, including user-defined entries. Only one
N-terminal and one C-terminal group may be selected. Building blocks are
modelled as possessing the required reactive group for a conventional amide
coupling; the program does **not** predict whether coupling actually proceeds.

### Working in Spyder

1. Open a run in **Mass spectrum**, choose **OligoHunter**, and define the
   monomer (e.g. amino-acid library → Ala).
2. Click **Initiators / terminal caps…** beneath the molecule summary.
3. Choose **N terminus** and/or **C terminus**. Select a catalog preset or a
   custom complete building block / additive cap. Custom groups accept a
   formula or a neutral exact mass in Da; provide a short plot label.
4. Optionally select **Also search the unmodified oligomer series**. The
   original search remains unchanged when both selections are `None`.
5. Set minimum/maximum **n**. This counts **only the repeated base monomers**;
   a terminal building block contributes one additional residue. `n=2` with
   pGlu therefore searches pGlu–Ala₂, not pGlu–Ala.
6. Run OligoHunter. Use **Basic** (now includes terminal identity/formula)
   or **Full** table mode to review formula, neutral mass, expected m/z,
   observed signal, source of evidence, and total residue count. Export Excel
   or CSV; Excel retains complete group settings, CSV preserves them in the
   interpretation text file. Annotating a modified target uses the full
   `pGlu–Ala₂` label rather than stripping its terminal identity.
7. **Save session** to preserve N/C selectors, custom groups and the results.

`examples/SYNTHETIC_terminal_target_masses.csv` provides predicted formulas
and m/z targets for several glycine end-group series. It contains **no measured
instrument data** and must not be used as evidence of detection.

### Interpretation / limits

- A target mass matching the spectrum is a **candidate**, not proof of a
  covalently connected peptide or successful initiator incorporation.
- Free initiator (`n=0` for a full terminal building block) is **not** included
  in the oligomer series; n starts at 1. Search it as a separate manual/formula
  mass if desired.
- The prediction assumes one specified group per end and ordinary amide
  condensation, unless a group is explicitly modelled as an atom-count cap.
  Unusual chemistries (cyclization, side-chain coupling, deprotection, hydrolysis,
  different leaving groups, acid/base counterions, or alternative adducts)
  require the corresponding **actual product formula** and may not follow this
  generic rule.
- The standard ion predictions are `[M+zH]^{z+}` and `[M−zH]^{z−}`.
  Sodium/potassium/ammonium adducts, multiply charged adduct variants and
  charge-dependent response factors are not automatically searched here.
- Enantiomerism, regioisomers, different linkages and isomeric sequences of
  identical formula cannot be resolved by MS1 mass matching alone.
- For custom molecules, ensure the supplied neutral formula describes the
  actual free terminal reagent or exact cap delta—not a salt or counterion.
- Existing `.hplcms` sessions without terminal configuration reopen with
  default free ends; keep a backup before writing sessions with a new version.

## Testing

Run `python tools/check_v620_terminal_initiators_windows.py` from your
Analysis Engines Conda prompt. It checks exact formula mass predictions,
PySide6 widget construction, current GUI terminal controls, and session state
without reading any proprietary instrument datasets.

Unit tests run with `PYTHONPATH=src python -m pytest -q`.
Actual Qt dialog interaction, Agilent `.D` runs, result annotations and exports
still require manual confirmation on your Windows/Spyder installation.
