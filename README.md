# robin

Supplement and programs for the paper *Sharp upper bounds for Robin eigenvalues* by Michael Levitin, Iosif Polterovich, and Denis Vinokurov.

* [`LPV-robin-supplement-v1.pdf`](LPV-robin-supplement-v1.pdf): the supplement *Robin Pólya inequalities for disks, rectangles, cuboids, and cylinders, and a counterexample in dimension three*. It contains the proofs of the results for disks, rectangles and thin annuli announced in the paper, and the construction of the three-dimensional counterexample.
* [`verification/`](verification): the programs for the computer-assisted parts of these proofs.
* [`figures/`](figures): the scripts producing the figures of the paper and of the supplement.

## Verification programs

| Program | Statement in the supplement | Arithmetic | Result |
|---|---|---|---|
| `verify_disk.py` | Proposition S2.15: $N_{\ast}(4k-1/4)\ge k+1$ for all integers $2\le k<K$, where $K=1\,000\,211$ | Python integers | 7313 steps, ending at $K$; shifted blocks needed at 13 steps |
| `verify_rectangles_nonneg.py --part 1` | Lemma SD.6: the one-dimensional inequalities for $D$, $E_6$ and $E_1$ | Arb, 80 bits | 198, 190 and 686 cells; margins greater than 0.00118, 0.00061 and 0.00069 |
| `verify_rectangles_nonneg.py --part 2` | §SD.1.4: the compact range $1\le\ell\le6$, $0\le\beta\le44$, $1\le k\le230$ | Arb, 80 bits | 1011 boxes; margin greater than 0.00315 |
| `verify_rectangles_neg.py` | Lemma SD.15: $\widetilde D\ge0$ and $\widetilde E_1\ge0$ for $0<\omega<300$, $0<B<2\omega+4\pi$, with $B>\omega$ if $\omega\ge45$ | Arb, 80 bits | 25 495 boxes; margins greater than 0.068 and 0.0052 |
| `robin_bcc.cpp` | Lemma S6.4: positive definiteness of the $201\times201$ matrices at the eight vertices of each of the 819 cubes | signed 64-bit integers | 6552 matrices; smallest scaled pivot 1 957 598 |

The methods are described in Appendix SG of the supplement. In the fourth row, the corner $\omega\le1$, $B\le1$ is excluded from the computation: it is treated analytically in the proof of the lemma.

`robin_intervals.py` contains the code shared by the two rectangle programs: verified enclosures of the Robin eigenvalues of an interval, for either sign of the parameter. Binary64 numbers are used only as exact dyadic values of the parameters and as approximations to the roots; both endpoints of every enclosure are checked in ball arithmetic before it is used.

`robin_bcc.cpp` checks before each multiplication that no overflow can occur. It also checks that the set $X$ has 201 points, that $1000\sum_n v_n=7641$, and that the covering consists of 819 cubes.

Every program stops with an error if a check fails. Otherwise the Python programs print `all checks passed` (for the disk, the summary of the run), and the C++ program prints a line beginning with `PASS`.

### Running the programs

`verify_disk.py` needs Python 3.8 or later and nothing else. The rectangle programs also need [python-flint](https://github.com/flintlib/python-flint), which provides Arb ball arithmetic. `robin_bcc.cpp` needs a C++17 compiler and the standard library only.

```
pip install python-flint
cd verification
python verify_disk.py
python verify_rectangles_nonneg.py --output results/rectangles_nonneg.json
python verify_rectangles_neg.py --output results/rectangles_neg.json
c++ -O3 -std=c++17 robin_bcc.cpp -o robin_bcc
./robin_bcc
```

The Python programs take a few seconds in total, and the C++ program about half a minute. The folder [`verification/results`](verification/results) contains the output of a run with Python 3.13 and python-flint 0.9.0, and the output of the C++ program.

### An additional check

`sanity_check.py` is not part of any proof. It compares the verified enclosures of the one-dimensional eigenvalues with a finite-difference discretisation, and evaluates the two inequalities of `verify_rectangles_neg.py` at random points of their range. It needs NumPy in addition to python-flint.

## Figures

`figures/make_figures.py` produces the figures of the paper as PDF files in the current folder. It needs NumPy, SciPy and Matplotlib. `figures/make_fig_domain.py` produces the figure of the supplement, as a PDF file and a PNG file in the current folder. It needs NumPy and Matplotlib. The figures are illustrations and are not used in any proof.

## Credits

The Python programs were produced by Claude Fable 5.2, and the C++ program by ChatGPT.
