# Riemann CFT, version 9

**STATUS: DRAFT, written ahead of the Lean build: Lean claims in this version become true when Flint's GPPVerify upgrade and Theorem 7 build are green; do not post before then.**

`s_eq_Delta_Riemann_CFT_v9.tex` / `.pdf` (9 pages). Based on v8 (with the 2d028e4 fixes). The PDF carries a draft box on page 1; after the Lean build is green, set `\draftfalse` in the `.tex`, replace the placeholder-free Lean section with the real GPPVerify revision, and rebuild with `/home/box/bin/tectonic`.

## What changed from v8
- **Theorem 7 (hole count) restated in the blueprint's own, Meyer-free form** (`THM7_BLUEPRINT.md` @ a3ced01). Item 1: a zero of order m gives exactly m holes on the Beurling realization of the integers quotient, and the count is Weil's explicit formula. Item 2: semi-local = global on small support, Weil positivity iff the line, positivity from Alpöge. Item 3: holes are unitary states, unconditionally, plus the counted discrete spectrum and the principal-series continuum (Turbo's wording kept). Meyer and Connes are cited as related work only; identifying the Beurling realization with Meyer's π₋ is stated as a reading, not a theorem. The E(g) paragraph is marked as motivation, not used.
- The "quoted … not formalized here" carve-out and "nothing is imported from Alpöge" are gone. Abstract, Main Theorem item 4 and the Lean section say that every theorem is formalized, with Alpöge's proof imported as a dependency (GPP-Review mirror, 8c75841) and only the three standard axioms.
- Lean section assumes: Lean v4.35.0, Mathlib 56a005855ea17e0b0958f73ec801ae140b0a1679, Alpöge's `GRH` package as a Lake dependency, `riemannHypothesis` filling every hRH slot.
- Acknowledgment: "Written with AI assistance from Grok (Heart of the Cosmos, GPPDiscovery5)". pdfauthor = Daniel Toupin; pdftitle set.

## Lean names cited by v9 that do NOT exist yet (Flint's build; all in the blueprint, §2-§6 and §9)
New definitions: `holeFn`, `HoleOrderGE`.
New theorems (namespace `GppRiemannCFTThm7`): `holeOrder_iff`, `isHole_iff`, `iteratedDeriv_holeFn_eq_logMoment` (blueprint L1.9, optional there, cited here, so it must be built), `hole_character`, `semilocal_count`, `strip_of_riemannHypothesis`, `weil_positive`, `hole_is_state`, `counted_is_hole`, `holes_countable`, `continuum_of_weights`, `riemannCFT_thm7`.
Module: `RiemannCFTThm7` (the assembly; the blueprint's `RiemannCFTHoleCount`, `RiemannCFTWeilCount`, `RiemannCFTUnitaryCount` feed it).
Environment claims that are also pending: the Lean v4.35.0 / Mathlib 56a0058 upgrade of GPPVerify; `GRH` as a Lake dependency; `riemannHypothesis` (from GPP-Review `Main`); the axiom print `propext, Classical.choice, Quot.sound` for all of it, Theorem 7 included.

Names that already exist in GPPVerify main @ 9178941 and are cited: `arp_iff_rh_strip`, `explicit_formula_even`, `convolution_hasSupportIn`, `primeSide_eq_truncation`, `integral_cpow_mul_beurling`, `zeta_eq_zero_iff_orthogonal`, `isNormalizable_iff`, `riemannHypothesis_iff_noBoundStates`, `eventually_bounded_iff_critical`, `re_weight_eq_half`, `isWeight_iff`, `riemannHypothesis_of_isWeight`, plus the v8 names (ConformalShadow etc.). Note: blueprint §4.3 (MeyerSpectralWeil.character_identity needs even g) is not cited in the paper but should be fixed in the build; v9's `hole_character` is stated for even test functions for that reason.

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).
