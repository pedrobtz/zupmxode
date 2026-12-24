## Submission

This is a new submission. It is not to be sent while `zumir` is off CRAN:
the package imports it and links to it, and `DESCRIPTION` reaches it through
`Remotes:`. Until then zupmxode is installed from r-universe (the README says
how). Remove `Remotes:` and the `github-packages` input of the `rchk` job
in `.github/workflows/native-checks.yaml` before submitting.

## What the package does at run time

zupmxode turns a model into native code at run time, through `zumir`'s
MIR just-in-time compiler. Nothing is downloaded, and what is compiled is
only the model the user passes in the session. Where the system refuses
writable and executable memory, `zumir_tier()` reports it and the model runs
on MIR's interpreter instead; the process is never ended. The bundled
`liblsoda` (MIT) is patched to write nothing to `stdout` or `stderr` and
never to call `abort()`; the patches are listed in `CLAUDE.md` and
`tools/vendor/liblsoda.sh`, and CI rebuilds the tree and compares it byte
for byte. Its authors are in `Authors@R` and `inst/COPYRIGHTS`.

## Test environments

The checks run in CI through `pedrobtz/r-actions`, which replaces
win-builder, the macOS builder and R-hub:

* `R CMD check --as-cran` on macOS (R release), Windows (R release and
  R-devel) and Ubuntu (R release and oldrel-1).
* R-devel in CRAN-like Linux containers (`cran-special`).
* Without suggested packages (`nosuggests`) and without long doubles
  (`nold`).
* ASan and UBSan, valgrind, thread checks, LTO, rchk, gctorture and
  compiler static analysers.

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.

## Method references

Higham (2005) <doi:10.1137/04061101X>, Petzold (1983)
<doi:10.1137/0904010> and Dormand and Prince (1980)
<doi:10.1016/0771-050X(80)90013-3> are cited in the Description field.
