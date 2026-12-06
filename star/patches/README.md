# Patch Bundles

Prototype diff bundles in `patches/` consolidate individual root-cause fixes constructed across two verification passes.

| File | Target Tree | Contents |
|---|---|---|
| `ALL-rustar2.diff` | `rustar-aligner` `32fbbc1` | All 67 `rustar` patches merged across 22 source files |
| `ALL-STAR2.diff` | STAR `2.7.11b` | All 13 STAR patches merged across 14 source files, repairing STAR's own defects |
| `ALL-rustar.diff` | `rustar-aligner` `32fbbc1` | First-pass bundle of 43 `rustar` patches; second-pass fixes (`<ID>/fix.diff` for masked root causes) apply cleanly on top of this baseline |

For single-cause testing, per-witness diffs live at `../<ID>/fix.diff` (`rustar`) or `../<ID>/fix_star.diff` (STAR) and apply cleanly via `patch -p1`. Running `../code/scripts/patch_build.sh` automates patched builds—for instance, `NAME=ALL2 PATCHES=ALL-rustar2 code/scripts/patch_build.sh`.

Once applied, target output divergences vanish. However, `rustar` maintainers have not reviewed these experimental changes, and 10 of `rustar`'s 813 unit tests fail under `ALL-rustar2.diff` because existing assertions expect pre-patch behavior ([`../REPORT.md`](../REPORT.md), section 5). These four `rustar` diffs—[ALN-17](../ALN-17/), [ALN-37](../ALN-37/), [SOLO-02](../SOLO-02/), and [SOLO-16](../SOLO-16/)—emulate STAR bugs or format inconsistencies solely to confirm attribution and are not intended for upstream adoption. Under `ALL-STAR2.diff`, STAR resolves its own crashes and calculation errors.
