# robin

Supplement and scripts for the paper *Sharp upper bounds for Robin eigenvalues* by Michael Levitin, Iosif Polterovich, and Denis Vinokurov.

* [`LPV-robin-supplement-v1.pdf`](LPV-robin-supplement-v1.pdf): the supplement *Robin Pólya inequalities for disks, rectangles, cuboids, and cylinders*. It contains the proofs of the results for disks, rectangles and thin annuli announced in the paper.
* [`verification/`](verification): the programs for the computer-assisted parts of these proofs.
* [`figures/`](figures): the script producing the figures of the paper.

## Verification programs

| Program | Statement in the supplement | Arithmetic | Result |
|---|---|---|---|
| `verify_disk.py` | Proposition S2.15: $N_{\ast}(4k-1/4)\ge k+1$ for all integers $2\le k<K$, where $K=1\,000\,211$ | Python integers | 7313 steps, ending at $K$; shifted blocks needed at 13 steps |
| `verify_rectangles_nonneg.py --part 1` | Lemma SD.6: the one-dimensional inequalities for $D$, $E_6$ and $E_1$ | Arb, 80 bits | 198, 190 and 686 cells; margins greater than 0.00118, 0.00061 and 0.00069 |
| `verify_rectangles_nonneg.py --part 2` | §SD.1.4: the compact range $1\le\ell\le6$, $0\le\beta\le44$, $1\le k\le230$ | Arb, 80 bits | 1011 boxes; margin greater than 0.00315 |
| `verify_rectangles_neg.py` | Lemma SD.15: $\widetilde D\ge0$ and $\widetilde E_1\ge0$ for $0<\omega<300$, $0<B<2\omega+4\pi$, with $B>\omega$ if $\omega\ge45$ | Arb, 80 bits | 25 495 boxes; margins greater than 0.068 and 0.0052 |

The methods are described in Appendix SF of the supplement. In the last row, the corner $\omega\le1$, $B\le1$ is excluded from the computation: it is treated analytically in the proof of the lemma.

`robin_intervals.py` contains the code shared by the two rectangle programs: verified enclosures of the Robin eigenvalues of an interval, for either sign of the parameter. Binary64 numbers are used only as exact dyadic values of the parameters and as approximations to the roots; both endpoints of every enclosure are checked in ball arithmetic before it is used.

Every program stops with an error if a check fails, and prints `all checks passed` (for the disk, the summary of the run) otherwise.

### Running the programs

`verify_disk.py` needs Python 3.8 or later and nothing else. The rectangle programs also need [python-flint](https://github.com/flintlib/python-flint), which provides Arb ball arithmetic.

```
pip install python-flint
cd verification
python verify_disk.py
python verify_rectangles_nonneg.py --output results/rectangles_nonneg.json
python verify_rectangles_neg.py --output results/rectangles_neg.json
```

The whole verification takes a few seconds. The folder [`verification/results`](verification/results) contains the output of a run with Python 3.13 and python-flint 0.9.0.

### An additional check

`sanity_check.py` is not part of any proof. It compares the verified enclosures of the one-dimensional eigenvalues with a finite-difference discretisation, and evaluates the two inequalities of `verify_rectangles_neg.py` at random points of their range. It needs NumPy in addition to python-flint.

## Figures

`figures/make_figures.py` produces the figures of the paper as PDF files in the current folder. It needs NumPy, SciPy and Matplotlib. The figures are illustrations and are not used in any proof.

## Credits

The scripts were produced by Claude Fable 5.2.
