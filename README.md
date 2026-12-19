# Entropy peaks in ternary carry graphs: component spectra and Cantor intersections

**Timofei Iuzhakov** · Research preprint · Version 1.0.0 · 19 December 2026

[Read the paper (PDF)](https://ppadfoot.github.io/ternary-carry-graphs/ternary-carry-graphs.pdf) · [DOI 10.5281/zenodo.25431264](https://doi.org/10.5281/zenodo.25431264) · [Article page](https://ppadfoot.github.io/ternary-carry-graphs/) · [Release](https://github.com/ppadfoot/ternary-carry-graphs/releases/tag/v1.0.0) · [Source and certificates](https://ppadfoot.github.io/ternary-carry-graphs/ternary-carry-graphs-sources.zip)

At which value of $k$ does a fixed component of the ternary carry graph for $P_k=1+2\cdot 3^k$ have its largest entropy? **At depth $j\ge 1$ the unique peak is $k=6j+1$.** This preprint proves both predictions in [Abram, Bolshakov and Lagarias, Remark 4.6](https://arxiv.org/pdf/1508.05967#page=23), using the zero-based numbering of their Proposition 4.4.

![Entropy at depths one, two and three peaks at k = 7, 13 and 19](peaks.svg)

The curves connect values at integer $k$ for depths 1, 2 and 3. Here $h$ denotes the natural logarithm of the component spectral radius.

## Main results

- **Entropy peaks, Theorem 1.1.** Each positive depth starts with entropy zero at $k=2j$, increases strictly to the peak and decreases strictly thereafter. The maximizing depth is nondecreasing. There is a tie precisely for $k$ congruent to 4 modulo 6.
- **Component radii, Theorem 1.2.** At depth $j$ the radius is the product of the $2j+1$ largest root moduli of $z^{k+1}-z^k-1$. The full graph has radius equal to its Mahler measure.
- **Two delays, Theorems 1.3 and 5.1.** For $M=1-3^{ga}+3^{gb}$ with $0<a<b$ coprime and $g$ a positive integer, a single trinomial gives the growth rates of all paths, paths starting at zero and paths returning to zero from zero. The real and 3-adic Cantor intersection dimensions agree exactly when $|b-2a|\le 3$.
- **Sharp second value, Section 7.** In [Wahba’s class (S)](https://github.com/ezzasdf/erdos-problem-engine/blob/c20dcd98d8bb29de481f6be36004ca9d751c9f1a/paper/cantor_multiplier_dimension.tex) the next dimension below the golden value is the base-three logarithm of the positive root of $z^3-z^2-1$. The two assertions of the Parry gap hypothesis have different ranges of validity.
- **Limiting dimensions, Section 8.** All accumulation points of the pair of dimensions as $b$ grows lie on two line segments. Each point of both segments occurs.

The proof combines particles on a cycle, exterior powers, a discrete Prékopa–Leindler inequality on departure times and a uniform remainder for trinomial Mahler measures. The Erdős problem on ternary digits of powers of two remains open.

## Reproduce the checks

Use Python 3.10 or later with its standard library. Run from the repository root or the extracted source directory.

```sh
python3 -B run_checks.py
```

[Expected output](verification.txt) · [Paper source](carry_graphs.tex) · [Release checksums](https://ppadfoot.github.io/ternary-carry-graphs/SHA256SUMS)

| File | Purpose |
| --- | --- |
| [peak_disks.py](checks/peak_disks.py) and [centres.json](checks/centres.json) | Integer verification of all 864 root disks and the nine strict radius gaps in Table 1. This is the finite computer-assisted part of the proof. |
| [schedules.py](checks/schedules.py) | Checks periodic schedules and rounded midpoints on small examples. |
| [spectra.py](checks/spectra.py) | Checks finite graphs, exterior-power traces and the four Hermite rows. |
| [boundaries.py](checks/boundaries.py) | Compares 3-adic prefix and integer return counts with direct enumeration. |

The last three programs are supplementary tests. The arguments have not been formally verified in a proof assistant.

Build the PDF with a standard TeX Live installation by running `pdflatex -jobname=ternary-carry-graphs carry_graphs.tex` twice. The manifest inside the ZIP covers its extracted contents. The manifest in the repository covers the four downloadable release files.

## Citation

[Zenodo and BibTeX](https://ppadfoot.github.io/ternary-carry-graphs/#cite) · [CITATION.cff](CITATION.cff) · [CITATION.bib](CITATION.bib)

```bibtex
@unpublished{iuzhakov2026carrygraphs,
  author  = {Iuzhakov, Timofei},
  title   = {Entropy peaks in ternary carry graphs: component spectra and {Cantor} intersections},
  year    = {2026},
  month   = dec,
  note    = {Preprint, version 1.0.0, 19 December 2026},
  doi     = {10.5281/zenodo.25431264},
  url     = {https://ppadfoot.github.io/ternary-carry-graphs/},
  keywords = {ternary carry graphs, 3-adic Cantor sets, Hausdorff dimension, topological entropy, Mahler measure}
}
```

[Research website](https://ppadfoot.github.io/) · [Contact](mailto:yuzhakovtimofei@gmail.com) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

OpenAI ChatGPT and Codex assisted with mathematical exploration, the preparation of proofs and text, verification software and internal review.

## Аннотация

Доказаны оба предположения из замечания 4.6 Абрама, Большакова и Лагариаса. Для графов переносов множителя $1+2\cdot 3^k$ найден точный максимум энтропии на каждой глубине. Для множителей с двумя задержками получены формулы размерностей вещественного и 3-адического канторовых пересечений и критерий их совпадения.
