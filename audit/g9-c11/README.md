# G9 completed — C11 independent review
All 100 runs are complete. This branch does not alter original model or manuscript. Download this directory or clone this branch. 
- G9_preflight_review.zip: original frozen input/source archive, including isonet copy and G8 reference states.
- runs/91009_*.npz: all original checkpoint files for prespecified independent reevaluation seed 91009, ten policies.
- G9_all_final_states.zip.part00 ... part05: concatenated ZIP binary chunks. Contains all 100 per-run JSONs, other 90 final-state NPZ files (L0, cuts, extrema, L_final, hits, angles, outputs, crossings), aggregated results, logs and reference replay. Other 90 full training traces are retained by CG, not included here. This compact upload is sufficient for prescribed 91009 checkpoint-level verification and all-seed statistics.
- G9_REPORT.md and G9_PROTOCOL.md: provisional results and preregistered protocol. The archive report's description of the larger Library package differs from this compact GitHub upload.
Reconstruct in this directory with Python:
```python
from pathlib import Path
import zipfile, hashlib
p = Path(".")
parts = sorted(p.glob("G9_all_final_states.zip.part*"))
b = b"".join(x.read_bytes() for x in parts)
assert hashlib.sha256(b).hexdigest() == "03218c1ad0139da59092a128332c00f88e60929fe2c0e45994d4b1f1cfc18962"
(p / "G9_all_final_states.zip").write_bytes(b)
for name in ("G9_preflight_review.zip", "G9_all_final_states.zip"):
    with zipfile.ZipFile(name) as z:
        z.extractall(p)
```
For C11 use the original frozen source inside G9_preflight_review.zip. No additional training requested.
