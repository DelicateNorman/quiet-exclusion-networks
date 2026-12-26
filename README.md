# Quiet exclusion networks

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers.

[Research note](proof.pdf) · [Source](proof.tex) · [Numerical illustration](mesh.png)

The open symmetric exclusion process is driven between full and empty reservoirs. The question concerns the fraction of sites with stationary mean occupation below x in an asymptotically noise-minimizing network. Our proposed results give the limiting distribution and two-sided bounds of order x^(3/2). A homogeneous local profile predicts a particular leading coefficient. Its validity is open.

## Reproduction

Use Python 3.12, NumPy and SciPy. We tested 3.12.3, NumPy 2.5.5 and SciPy 1.18.1. Run `sh run.sh` with assertions enabled. Compare with [output.txt](output.txt).

- [verify.py](verify.py) uses only standard library integer and rational arithmetic. It verifies the upper and lower certificates in Section 10.
- [simplex.py](simplex.py) independently checks the reference bounds by exact integration on triangles.
- [direct.py](direct.py) uses full tilted Markov matrices, smaller two-particle systems, an ODE solver and independent special-function quadrature. These tests use floating point.
- [controls.py](controls.py) exercises 21 rejection cases including violations of the claimed numerical bounds with structurally valid trial arrays.

Run `python3 -B figure.py` with Matplotlib 3.11.2 to regenerate the illustration. Use `latexmk -pdf proof.tex` with TeX Live including newtx for the paper.

## Certificate format

Run `python3 -B verify.py trial.json`. The input is a JSON object with two arrays, both in units of 10^(-10). Section 10 gives the formulas for interpreting the array values on triangular meshes.

- `primal` is a 193 by 193 symmetric integer matrix with zero perimeter.
- `stream` is a 192 by 192 antisymmetric integer matrix. There is no zero-boundary requirement for the stream function.

A successful run checks the rational inequalities implying 0.1517 < C < 0.1520, conditional on the mathematical argument. The certificate concerns the leading noise scale. The proposed endpoint limit is a separate open question.

To generate a new trial, run `OPENBLAS_NUM_THREADS=1 python3 -B fit.py alternative.json` and check the resulting file. This numerical search solves a generalized eigenvalue problem and reweights the grid masses. Its output may vary with the linear algebra implementation. The supplied [trial](trial.json) can be checked without running the search.

See [audit.md](audit.md) and [log.md](log.md) for the scope and development history.
