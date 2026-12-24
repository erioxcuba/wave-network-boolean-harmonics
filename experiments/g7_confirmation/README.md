# G7 confirmation bundle

This is an isolated computational experiment, not a replacement for the published repository. No original model or manuscript was edited. The seven isonet modules are unchanged copies of the aacb157-pinned model used in the earlier CG6 audit. g6_reference.py is Gemini's recovered G6 script copied unmodified. G7 uses the same continuum backend and integration routines. G7_PROTOCOL.md and the training code were frozen and hashed before execution.

From this directory (Python with numpy, scipy, matplotlib):
    sha256sum -c pre_run_SHA256SUMS
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python g7_run.py --workers 8
    python audit_g7_outputs.py --re-evaluate
    python plot_g7.py

The first invocation checks the frozen source. The training command runs all 25 paired batches; it overwrites only generated results in the isolated runs directory. The optional re-evaluation audits the first seed's 120 final networks across all five rules. G7_results.json contains summaries, paired contrasts, all network scores and training curves. Individual NPZ archives hold initial/final lengths, strict evaluation hits and errors, per-link cumulative crossing counts, and selected pre-update states. These are sufficient for independent re-evaluation without repeating training. The review assignment for Claude is CLAUDE_C8_TASK.md. The G6 reference script's own training main is not called; its external G5 git dependency is unnecessary for G7.
