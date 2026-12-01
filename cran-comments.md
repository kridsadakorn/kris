## Submission

Update of KRIS 1.1.6 (on CRAN) to 1.1.11. It fixes the NOTE about old-style
citEntry() and personList() in CITATION, bugs in read.bed(), cal.pc.linear()
and xxt(), and errors in the documentation. See NEWS.md.

## Test environments

* local macOS (arm64), R 4.1.3
* GitHub Actions (commit aaec234, all passed): macOS release; Windows release
  and devel; Ubuntu devel, release (4.6.2) and oldrel-1 (4.5.3)
* TODO win-builder devel
* TODO rhub

## R CMD check results

Local, `--as-cran`: 0 errors, 0 warnings, 2 NOTEs, both caused by the local
machine and not by the package:

* "unable to verify current time"
* "Files 'README.md' or 'NEWS.md' cannot be checked without 'pandoc' being
  installed"

Some runs also show a NOTE that the DOI <doi:10.1101/gr.154831.113> returned
HTTP 403 for the automated check. The DOI is valid and opens in a browser.

TODO: add the win-builder and rhub results.

## Reverse dependencies

KRIS has one reverse dependency on CRAN, FILEST 1.1.2. `R CMD check --as-cran`
gives the same result with KRIS 1.1.6 and KRIS 1.1.11: examples run, no new
errors, warnings or NOTEs. FILEST uses cal.pc.linear(), cal.pc.projection(),
fst.hudson(), plot3views() and write.bed(). No exported function was removed
or renamed.
