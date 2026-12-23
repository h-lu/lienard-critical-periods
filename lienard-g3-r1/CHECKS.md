# Reproduction guide
Use a clean writable extraction on Linux x86-64 with GNU Bash, coreutils, gzip, a C++17/20 compiler with binary64 arithmetic, Python 3 (assertions enabled), and SymPy. The paper was built using pdfLaTeX, AMS packages, geometry, Latin Modern, TikZ, mathtools, booktabs, microtype and hyperref.

```sh
sha256sum --strict --quiet -c MANIFEST.sha256
bash reproduce.sh full
bash build.sh
```

The full run checks the symbolic and rational calculations, exact subdivision geometry, zero-strength face, quartic boxes, sextic companion partitions, boundary and contact certificates. The arithmetic replays run both standard and directed rounding. All certificate data and mathematical solver sources are retained unchanged from the manuscript version. The public distribution omits internal review records and the historical archive; the wrapper runs the unchanged certificate and mathematical checks rather than historical-review consistency checks.

To run subsets: `bash reproduce.sh exact`, `bash reproduce.sh quartic`, `bash reproduce.sh companion`, `bash reproduce.sh boundary`, or `bash reproduce.sh contacts`. These checks do not substitute for the analytic arguments in the paper. The full run can take considerable time. Do not use fast math, disable assertions, or change rounding settings. Rebuilding the PDF may produce different bytes on a different TeX toolchain; save the original PDF before rebuilding.
