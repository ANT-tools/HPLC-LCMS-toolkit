# OligoHunter v0.2 — interpretation and evidence guide

## What OligoHunter is doing

For a standard condensation series built from a molecular unit of neutral mass `x`:

`M_n = n*x - (n-1)*18.010565 Da`

When a molecular formula is available, OligoHunter applies the same water loss at the elemental-composition level and recalculates the exact neutral mass from the oligomer formula.

The expected m/z is then calculated for the selected polarity and absolute charge.

## Mass-window evidence classes

**Strong local signal**  
A positive target-window peak is at least five times the local median background in the aggregated spectrum (`S/B >= 5`).

**Persistent signal**  
A positive target-window signal occurs in at least 50% of raw scans, but it does not meet the strong-local-signal criterion. This class cannot be evaluated from a pre-aggregated CSV spectrum because its individual scans are no longer available.

**Mass-window signal**  
A positive signal occurs within the selected mass tolerance, but local S/B and/or persistence evidence is weaker.

**No signal**  
No positive intensity was found inside the selected tolerance window.

These are evidence descriptions, not chemical identifications.

## Isotope evidence

Formula-based isotope matching is optional and remains supporting evidence.

OligoHunter calculates nominal M/M+1/M+2... centroids and relative abundances from natural isotope probabilities, then searches those positions using the same mass tolerance.

**Pattern supported** means at least two informative isotope peaks were found and the current envelope-ratio score is >=70/100.

**Partial support** means one or more informative isotope peaks were found but the complete criterion was not met.

**No supporting isotopes** means the theoretical isotope pattern was not sufficiently visible. A weak oligomer can still be reported by the mass-window search.

## Relative intensity

`Relative intensity` is normalized to the strongest target-window peak in the current OligoHunter search, which is assigned 100. It is not percent composition and is not TIC-normalized abundance.

## Mixed amino-acid compositions

MS1 cannot distinguish sequences that have identical elemental compositions. OligoHunter therefore collapses permutations and reports the number of possible ordered sequences. A `Gly2 Ala` trimer, for example, represents Gly-Gly-Ala, Gly-Ala-Gly and Ala-Gly-Gly unless other evidence distinguishes them.

## Recommended interpretation

Use OligoHunter as a triage/search tool. Inspect weak hits in the spectrum, compare blanks where appropriate, and use stronger orthogonal evidence (isotopic pattern, MS/MS, standards, chromatography, reaction logic) when available.
