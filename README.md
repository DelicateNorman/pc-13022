# PC-13022 · Inverse standard maps · partial result

[Proof](submission/proof.pdf) · [Source](submission/proof.md) · [Log and independent normalizations](log.md) · [Check output](check_output.txt)

The main result (Theorem 2) is generic non-realizability for each fixed nonconstant angle function. The McMillan example includes the pure quadratic direction. Theorem 1 reduces realization to convergence of the unique normalized formal solution: the odd kick and first harmonic need no separate growth estimates. This leaves open which input pairs satisfy convergence, including the general constant-angle case.

## Checks

Run with assertions enabled. The reference environment used Python 3.12.3, SymPy 1.14.0 and mpmath 1.3.0.

~~~sh
python3 -I submission/check.py
python3 -I submission/replay.py
python3 -I submission/fourier.py
~~~

The first command calls the independent Cartesian normalizer in forward.py and the inverse cosine solver, with exact rational coefficients. The second uses elliptic functions and harmonic-orbit iteration at 135 decimal digits. The third compares a 185-digit Fourier calculation with direct differentiation at the cycle points. None is required for the proof.

To regenerate the PDF use Pandoc and pdfLaTeX.

~~~sh
cd submission
pandoc proof.md -s --number-sections -V geometry:margin=0.8in -V fontsize=11pt -V fontfamily=amsfonts -V colorlinks=true -o proof.tex
pdflatex -halt-on-error proof.tex
pdflatex -halt-on-error proof.tex
~~~

[Selected timestamped operations](trace/actions.jsonl) document the development and verification steps. [Revision checks](trace/revision.jsonl) give additional excerpts. Both logs are partial.
