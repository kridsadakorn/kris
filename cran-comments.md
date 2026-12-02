## Submission

Update of KRIS 1.1.6 (on CRAN) to 1.1.12. It fixes the NOTE about old-style
citEntry() and personList() in CITATION, bugs in read.bed(), cal.pc.linear(),
cal.pc.projection() and xxt(), and errors in the documentation. See NEWS.md.

## Test environments

* local macOS (arm64), R 4.1.3
* GitHub Actions: macOS release; Windows release and devel; Ubuntu devel,
  release (4.6.2) and oldrel-1 (4.5.3)
* win-builder: R-devel (TODO: result)

## R CMD check results

0 errors | 0 warnings | 0 notes on GitHub Actions.

Locally there were 2 NOTEs, both caused by the local machine and not by the
package: "unable to verify current time", and README.md/NEWS.md "cannot be
checked without 'pandoc' being installed".

Some runs show a NOTE that the DOI <doi:10.1101/gr.154831.113> returned HTTP
403 for the automated check. The DOI is valid and opens in a browser.

## Reverse dependencies

KRIS has one reverse dependency on CRAN, FILEST 1.1.2. `R CMD check --as-cran`
gives the same result with KRIS 1.1.6 and KRIS 1.1.12: examples run, no new
errors, warnings or NOTEs. FILEST uses cal.pc.linear(), cal.pc.projection(),
fst.hudson(), plot3views() and write.bed(). No exported function was removed
or renamed. The fix to cal.pc.projection() changes the projected scores of
cases (control scores are unchanged); the default data.type was set to "snp",
which is how the function already behaved, so FILEST's calls keep the same
scaling.
