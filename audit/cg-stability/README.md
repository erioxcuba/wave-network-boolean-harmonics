# CG — Independent harmonic stability audit

Independent checks for the corrected first technical note. No new training, no original model or manuscript files, no dependency on C15.

## Reproduce

From this directory, with Python, NumPy and mpmath:

```sh
sha256sum -c SHA256SUMS
python check_stability.py --g7 g7_runs
```

The script evaluates exact continuous damped-string formulas, verifies them with 65-digit differentiation and independent 128-node quadrature, constructs concrete counterexamples, and examines the saved states just before update 499 of G7. It regenerates `stability_results.json` and prints the diagnostic output. The reference data are the 25 original G7 NPZ files from commit `4c43f6d054beaa24f329516ec88841a28fd9979c` on `experiment/g7-confirmation`, reused unchanged; their SHA256 values are recorded in the JSON.

The data diagnostics are conditional frozen-endpoint comparisons, not additional independent training runs. All results and their limitations appear in `AUDITORIA_ESTABILIDAD_CG.md`.
