# v6.3.0 — Amino-acid amides and NH₃-loss oligomerization

## Purpose
OligoHunter can now predict products formed from **primary α-carboxamide monomers** (amino acid–CONH₂), where peptide-bond-forming substitution of the amide is *modeled* as elimination of one NH₃ per new backbone linkage. It does not infer whether this is a favorable or observed mechanism, or prove product identity from an MS1 signal.

## Using it in Spyder

1. Keep using the existing **Analysis Engines** interpreter and open `run_gui.py` from the extracted v6.3.0 source folder.
2. Load the MS run and choose **OligoHunter → Target definition → Amino-acid amides (−NH₃)**.
3. Choose glycine, alanine, valine, etc. from the separate amide library selector. The screen shows the *amidated* monomer formula/mass, not the original free acid formula/mass.
4. Choose the oligomer length (including n=1 if the monomer signal is required), isotope matching and target tolerance; run OligoHunter.
5. For amides from multiple monomer types, choose **Mixed AA amides (−NH₃)** and check the selected amino acids. As in the existing mixed mode, MS1-identical permutations collapse to a composition.
6. Use **Initiators / terminal caps…** if applicable. The formula-based target series and per-target total-residue counts remain available in CSV/Excel and annotation exports.
7. Save your `.hplcms` analysis session to retain target mode, selections and OligoHunter results; older sessions and all six original target-definition modes remain supported.

## Exact mass model

Alpha-acid monomer (free acid): `R–CH(NH₂)–COOH`. Alpha-carboxamide monomer: `R–CH(NH₂)–CONH₂`.

`Formula(amidated monomer) = Formula(free-acid monomer) − O + N + H`

For **n** identical alpha-amino-acid amides, assuming one amide-exchange loss per new *backbone* peptide bond:

`M(product_n) = n × M(amide monomer) − (n−1) × M(NH₃)`

Exact neutral NH₃ = `17.026549` Da (computed from the same atomic masses used elsewhere in the toolkit).

The result is an N-terminal amine, C-terminal **–CONH₂** peptide. No extra NH₃ loss is applied at n=1. For the same peptide sequence and residue count, the NH₃-exchange formula is exactly the standard **free-acid peptide formula − O + N + H** (i.e., ordinary peptide with C-terminal amidation).

Examples (neutral formulas, exact masses; calculated rather than measured):

| Predicted species | Formula | Exact neutral mass (Da) |
| --- | --- | ---: |
| Gly–NH₂ (glycinamide) | C₂H₆N₂O | 74.048013 |
| Gly₂–NH₂ | C₄H₉N₃O₂ | 131.069477 |
| Gly₃–NH₂ | C₆H₁₂N₄O₃ | 188.090940 |
| Ala₂–NH₂ | C₆H₁₃N₃O₂ | 159.100777 |

Use the toolkit's expected `[M+H]⁺` or `[M−H]⁻` column for actual MS search values; the formulas above are **neutral**, not m/z.

## Amide-exchange oligomers with terminal initiators

**A full terminal block adds one separate residue.** The number `n` continues to mean the count of amidated amino-acid monomers, not the combined residue count.

- N-terminal **pGlu** or an **N-acetylated free-acid** starter: coupling the starter **COOH** to the chain alpha amine is modeled as **one extra H₂O loss**. For example, `pGlu–Ala₂–NH₂` has three total residues.
- C-terminal amino-acid **methyl ester** block: coupling the block's free alpha amine to an amide-chain acyl group is modeled as **one extra NH₃ loss**, so `Ala₂–Gly-OMe` has three total residues and an ester C terminus.
- Direct **N-acetyl cap**: net `+C₂H₂O` to the chain's N terminus; no extra residue or additional bond-forming loss.
- Direct **C-methyl ester cap**: converts the amide terminus from `–CONH₂` to `–COOCH₃`. This is **not** `+CH₂` relative to the amidated chain; the net formula difference is `+C +H +O −N`. Relative to the *free-acid* peptide, the methyl ester differs by `+CH₂`.
- Custom terminal modifications are **formula/mass assumptions**. The toolkit cannot infer reactive sites or coupling chemistry from an empirical formula alone; for N-blocks it assumes acid-like coupling and for C-blocks amide substitution. Verify structures before using predicted species as assignments.

## Accuracy and interpretation limits

- For Asp/Glu, and for amides containing other nucleophilic/reactive side chains, multiple regiochemical products can have the same elemental formula. Only the **alpha-backbone** hypothesis is enumerated here.
- Side-chain amides in Asn/Gln are retained. The new amide-conversion operation is assigned to the **alpha-carboxyl** group only.
- Do not confuse **NH₃ loss during proposed solution-phase polymer formation** with **NH₃ neutral loss from an ion in the MS source or MS/MS**. An m/z match, even with compatible isotope pattern, is insufficient to establish covalent oligomer formation, terminal-group identity, or chain order.
- Counterions, salts, hydrates, alternative adducts (Na⁺, K⁺), hydrolysis, cyclization, and alternate mechanisms require separate targets/analyses; this search uses ordinary `[M±zH]` predictions.
- In the terminal dialog, "Also search without end modifiers" retains the amide monomer chemistry; it does **not** add a free-acid product series.

## Validation

Tests include all 20 canonical monomer carboxamide formulas, n=1/2/3/20, mixed compositions, functional terminal chemistry (pGlu, acetyl caps, C methyl ester conversion, C-terminal ester blocks), original H₂O formula regression, CSV/Excel metadata, synthetic signal matching, GUI state wiring. The live PySide6/Spyder controls and import of experimental files require Windows testing in the Analysis Engines environment.

If the model chemistry requires **partial amidation**, ester-to-amide exchange with **methanol** loss, or a mixture of free acids and carboxamides in the same chain, this release does not attempt to enumerate every alternative. Those would need an explicit chemistry definition before extending the target generator.
