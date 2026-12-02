## Submission

Update of KRIS 1.1.6 (on CRAN) to 1.1.14. It fixes the NOTE about old-style
citEntry() and personList() in CITATION, bugs in read.bed(), cal.pc.linear(),
cal.pc.projection() and xxt(), and errors in the documentation. See NEWS.md.

## Test environments

* local macOS (arm64), R 4.1.3
* GitHub Actions: macOS release; Windows release and devel; Ubuntu devel,
  release (4.6.2) and oldrel-1 (4.5.3)
* win-builder: R-release (4.6.2) and R-devel

## R CMD check results

0 errors | 0 warnings | 0 notes

## Reverse dependencies

KRIS has one reverse dependency on CRAN, FILEST 1.1.2. `R CMD check --as-cran`
gives the same result with KRIS 1.1.6 and with this version: examples run, no
new errors, warnings or NOTEs. FILEST uses cal.pc.linear(),
cal.pc.projection(), fst.hudson(), plot3views() and write.bed(). No exported
function was removed or renamed. The fix to cal.pc.projection() changes the
projected scores of cases (control scores are unchanged); the default
data.type was set to "snp", which is how the function already behaved, so
FILEST's calls keep the same scaling.
