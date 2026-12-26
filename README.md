# PC-13022 · Inverse standard maps

[Proof](submission/proof.pdf) · [Source](submission/proof.md) · [Log and independent normalizations](log.md) · [Check output](check_output.txt)

Theorem 1 gives a necessary and sufficient Taylor coefficient test on the even kick and the prescribed angle. It is an infinite test. The unknown odd coefficients and the normalized first angular harmonic need no separate growth estimates. Theorem 2 gives generic nonrealizability for every fixed nonconstant angle function. The McMillan example includes a fixed quadratic perturbation direction.

## Checks

Run with assertions enabled. The reference environment used Python 3.12.3, SymPy 1.14.0 and mpmath 1.3.0.

~~~sh
python3 -I submission/check.py
python3 -I submission/replay.py
~~~

The first command calls the independent Cartesian normalizer in forward.py and the inverse cosine solver, with exact rational coefficients. The second uses elliptic functions and harmonic-orbit iteration at 135 decimal digits. Neither is required for the proof.

To regenerate the PDF use Pandoc and pdfLaTeX.

~~~sh
cd submission
pandoc proof.md -s --number-sections -V geometry:margin=0.8in -V fontsize=11pt -V fontfamily=amsfonts -V colorlinks=true -o proof.tex
pdflatex -halt-on-error proof.tex
pdflatex -halt-on-error proof.tex
~~~

[Selected timestamped operations](trace/actions.jsonl) document the development and verification steps. This is a partial action log.
