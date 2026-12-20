# Strict interlacing on polarized Jacobi–Stirling diagonals

[Read the manuscript](polarized.pdf) · [LaTeX source](polarized.tex)

Every adjacent pair on a fixed-degree diagonal strictly interlaces. This holds after any nonnegative translation and extends to independent parameters on the polarized diagonal. Corollary 11 proves [Xie's trivariate Conjecture 6.2](https://doi.org/10.5281/zenodo.24698277). The proof uses the nonpositive pencil and the large-order theorem of Tang and Ding. The finite part treats the entire positive half-line. See the paper for the exact dependency and the distinction from comparisons at fixed order.

## Certifying the parameter interval

Use python-flint 0.9.0. The files in `pencil-cert` contain nodes and trial brackets. No supplied sign or approximation to a zero is trusted.

```sh
python -B -u pencil_check.py pencil-cert --jobs 8
```

The program reconstructs every coefficient by integer recurrence and checks the events using ball arithmetic. For the first thirty orders it also checks all signs by clearing denominators. The tests reject malformed and incorrect brackets. The expected totals are 796 sweeps, 253,066 interior nodes, and 3,257,714 events. The SHA-256 of the concatenated lowercase file digests in order by insertion count, then axis, is

```
81379dfe1bc382c0661e5021b1ee39031cb6965995e391015d5e45a94a5c918e
```

For a quick test use `--last 30`. To regenerate all the data from scratch use a new directory name. The trial grids from fresh runs need not be identical. A successful replay is the test.

```sh
python -B -u sweep.py run 2 399 8 fresh
python -B -u pencil_check.py fresh --jobs 8
```

[Generation record](runs/pencil1.txt) · [Independent replay](runs/pencil-check.txt)

## Direct integer check for the unshifted comparison

Only the Python standard library is needed for this additional test.

```sh
python -B -u verify.py cert --jobs 6
```

The verifier reconstructs integer coefficients and evaluates dyadic endpoints for 398 diagonals, 10,646,301 roots and 21,292,602 endpoint tests. The summary digest is

```
010552e43eca0d9ae364564b4d34ff1a260239e6f718b74571c69a4382437d5d
```

To regenerate these data install python-flint 0.9.0. Use an empty directory and leave the distributed certificate in place.

```sh
python -B controls.py
mkdir newcert
python -B -u bracket.py --last 399 --jobs 6 --save newcert
python -B -u verify.py newcert --jobs 6
```

[Bracket generation](runs/diagonal-v1.txt) · [Integer replay](runs/verified-01.txt)

## Integrity and typesetting

The file `SHA256SUMS` lists the SHA-256 digest of every other file as distributed. Check it before generating new outputs. On systems with GNU coreutils run `sha256sum -c SHA256SUMS`. Work in the extracted directory. All commands use Python 3 with assertions enabled. The recorded runs used Python 3.13.7. Timings and parallel completion order can vary.

For a new PDF, create an empty build directory and run the two passes below. The supplied PDF is in the top directory.

```sh
mkdir build
pdflatex -interaction=nonstopmode -halt-on-error -no-shell-escape -output-directory=build polarized.tex
pdflatex -interaction=nonstopmode -halt-on-error -no-shell-escape -output-directory=build polarized.tex
```
