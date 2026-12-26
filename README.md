# PC-6820 · Thermal angular acceleration of fixed-size Rytov pinwheels

[Proof](submission/proof.pdf) · [Source](submission/proof.md) · [Work log](log.md) · [Check output](check_output.txt)

In the specified continuum gold model, the initial acceleration tends exponentially to zero at every fixed temperature as the symmetry order tends to infinity. The proof applies to equal repeated arms independently of their widths, gaps and pitch. It gives explicit spatial and thermal bounds, a signed expression with a convergent operator iteration and examples including shrinking arm or gap fractions. At 300 K for the stated inputs, 14 or more arms imply an upper bound of 0.0095 rad/s², and 20 or more imply a bound of 2.0 × 10⁻⁹ rad/s².

These numbers bound the magnitude. We do not report simulated signed accelerations for the continuum spirals. The Drude model and exact rotation symmetry are essential modeling choices, and the large-arm-count limit is a continuum statement.

## Checks

Use Python with assertions enabled. The reference setup was Python 3.12.3, python-flint 0.9.0, NumPy 2.5.5 and SciPy 1.18.1.

~~~sh
python3 -I submission/check.py
OPENBLAS_NUM_THREADS=1 python3 -I submission/replay.py
~~~

The first script uses ball arithmetic for the admissibility of the exponential-moment parameter and the numerical upper bounds. It rejects four altered records. The second compares direct Planck integration, angular Bessel sums, a finite reciprocal channel model and geometry-comparison identities, including deliberately reversed residual signs. The numerical matrices are dimensionless controls, independent of the analytic continuum proof. Small floating-point discrepancies can vary across platforms.

To rebuild the document with Pandoc and pdfLaTeX, run

~~~sh
cd submission
pandoc proof.md -s --number-sections -V geometry:margin=0.8in -V fontsize=11pt -V fontfamily=amsfonts -V colorlinks=true -o proof.tex
pdflatex -halt-on-error proof.tex
pdflatex -halt-on-error proof.tex
~~~

[Selected timestamped operations](trace/actions.jsonl) document the development and verification steps. This is a partial action log.
