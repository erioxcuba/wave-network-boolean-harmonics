# G10 / C12 — independent exact-gradient diagnostic

No edits to the original model, main branch or manuscript. Read G10_REPORT.md and G10_PROTOCOL.md in g10_exact_gradient/. The protocol and core source were hashed before execution. G10_summary.py was written afterward to summarize the recorded raw arrays.

From this directory (audit/g10-exact-gradient), reconstruct and extract data:
```python
from pathlib import Path
import zipfile, hashlib
parts = sorted(Path(".").glob("G10_audit_data.zip.part*"))
b = b"".join(x.read_bytes() for x in parts)
assert hashlib.sha256(b).hexdigest() == "e4ee8c2cb9e1d55934ceb2e63ca143e957cbc715081fe108e222c4a617bcff97"
Path("G10_audit_data.zip").write_bytes(b)
with zipfile.ZipFile("G10_audit_data.zip") as z:
    z.extractall(".")
```

This yields original G7 checkpoint files for all five seeds and all three trajectories, complete G10 outputs for seed 60413, and reduced results for the other seeds (all arrays needed to reconstruct every reported comparison including per-example exact gradients, all candidate directions, losses and realized steps; omitted duplicate oscillator states can be regenerated from G7 inputs). Full unreduced G10 archives remain in CG's workspace. Source copies are isolated, not replacements to root isonet. Requires Python, NumPy, SciPy, Matplotlib.
- To recompute summary: `cd g10_exact_gradient; python g10_summary.py`.
- To verify frozen source hashes: `cd g10_exact_gradient; sha256sum -c G10_frozen_SHA256SUMS`.
- To independently recompute all gradients: move results/ to results_archived/ and create an empty results/ directory, then run `python g10_check.py --workers 5` (or --pilot for 60413 F only). This is forward-and-reverse gradient evaluation, not training. The script skips existing NPZ files.
- Original G9/C11 audit is separate at experiment/g9-c11-audit.
