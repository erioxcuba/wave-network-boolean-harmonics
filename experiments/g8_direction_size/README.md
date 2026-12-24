# G8: direction × magnitude exchange

Isolated experimental code and copies of original isonet modules, frozen in G8_PROTOCOL.md and pre_run_SHA256SUMS. No original plant or manuscript edited. Run in this directory (Python with NumPy, SciPy and matplotlib):

    sha256sum -c pre_run_SHA256SUMS
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python g8_run.py --workers 8
    python audit_g8_outputs.py --re-evaluate
    python plot_g8.py

The experiment computes both G7 L and F signals on the identical free/taught states within each arm. Exchanges sign and absolute magnitude of the limited, pre-clip length update, with the same 1.5 cap. Four groups LL, LF, FL, FF. Both baseline cells are unchanged. Crossed cells are intentionally analytical, not new physically implemented rules. The audit verifies saved pre-update snapshots and final states, native identity, inactive equality, basin membership and pairing, and optionally uses the inherited evaluator for seed 73129. CLAUDE_C9_TASK.md defines independent verification tasks.
