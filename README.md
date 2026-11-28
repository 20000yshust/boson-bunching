# Finite-size scaling of anomalous two-port boson bunching with photon labels

Niles Yang

[Research manuscript (PDF)](article.pdf) · [中文详细证明（PDF）](verification-zh.pdf)

The paper studies how the largest two-port bunching enhancement changes when each photon has a private orthogonal label. It gives the finite-size scaling at the critical tag weight and exact-arithmetic examples for finite networks.

## Check the finite examples

From the repository root, run the following command with Python 3. It uses the standard library.

```sh
python src/finite_checks.py
```

The verifier imports [the permanent routines](zh-verification/check.py). Figure 1 can be regenerated with NumPy and Matplotlib installed.

```sh
python src/make_figure.py
```

## Rebuild the manuscripts

From the repository root, enter the source directory. The English paper uses pdfLaTeX with REVTeX 4.2. The Chinese proof uses Typst with Libertinus Serif and Noto Sans SC.

```sh
cd src
pdflatex article.tex
pdflatex article.tex
typst compile verification-zh.typ
```
