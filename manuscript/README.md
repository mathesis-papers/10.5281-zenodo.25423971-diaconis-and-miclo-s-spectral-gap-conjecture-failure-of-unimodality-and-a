# Diaconis and Miclo's spectral-gap conjecture: failure of unimodality and a square-root law

Build the self-contained note with `tectonic note.tex` (Tectonic 0.17.0)
or run `pdflatex note.tex` twice with Latin Modern and xurl installed.
The bibliography is included. The Tectonic build uses SOURCE_DATE_EPOCH=1797638400.

Run `python3 check.py` with Python 3.8 or later. The standard-library
checker uses rational intervals. It checks five root windows, four Schur
margins for each window at two parameters, the middle quartic signs,
the odd-order bound, ten weighted moment bounds and the signs locating
the two-coordinate eigenvalue. A failed inequality raises an exception.

The pinned Lean declaration linked in Section 6 proves the refutation via
the order-11 example. Sections 3 to 5 give written proofs of the quotient
factorization, the two counterexample families, the optimized square-root
comparison and the example showing its dependence on the speed count.

Haobo Ma and Wenlin Zhang. Licensed under CC BY 4.0.
