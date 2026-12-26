# The Kertész line for the square-lattice random-cluster model with $1<q\le 4$

Peiwei Wu and Qian Peng  
Version 1.1.0 · December 27, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Lean 4 companion](kertesz-line-q4-lean4-l108.tar.xz) · [Citation](CITATION.cff) · [Checksums](SHA256SUMS.txt)

**Citation.** Peiwei Wu and Qian Peng, *The Kertész line for the square-lattice random-cluster model with $1<q\le 4$* (2026). [Zenodo concept DOI 10.5281/zenodo.25667680](https://doi.org/10.5281/zenodo.25667680) · [First release, 1.0.0](https://doi.org/10.5281/zenodo.25667681) · [Repository](https://github.com/zxcipo753/kertesz-line-square-lattice-random-cluster)

Version 1.1.0 adds a [partial Lean 4 formalization](#scope-of-the-lean-4-formalization). The statements and proofs in the paper are unchanged.

## Results

The field $t$ gives each ghost bond parameter $1-e^{-t}$. Only ordinary open bonds count as steps of a path. Write $H_{\mathrm K}(p)$ for the infimum of the fields at which the origin has positive probability of belonging to an infinite ordinary cluster. The free and ghost-wired thresholds agree.

For each fixed real $1<q\le4$, Theorem 1 gives

$$
H_{\mathrm K}(p)\asymp \frac{1}{L^2\pi(L)}
\qquad\text{as}\quad p\uparrow p_{\mathrm c}=\frac{\sqrt q}{1+\sqrt q}.
$$

Here $L$ is the first positive integer radius at which the zero-field full-plane probability of an internal horizontal square crossing falls below a fixed sufficiently small threshold. The function $\pi$ is the critical zero-field one-arm probability.

- Theorem 2 gives one-arm and two-point estimates on either side of this scale. At small multiples there is exponential decay on scale $L$. At large multiples there is a unique infinite ordinary cluster, whose density is comparable to $\pi(s)$ for the first radius $s$ with $ts^2\pi(s)\ge1$. The latter estimates also hold at $p=p_{\mathrm c}$ for every positive field.
- For FK-Ising, Corollary 1 gives the field exponent $15/8$ in the sense of two-sided bounds. Theorem 3 proves uniform buffered rectangle crossing estimates, polynomial arm and connection bounds and absence of ordinary percolation on the threshold curve for $1/2<p<p_{\mathrm c}$.
- Corollary 2 quantifies the change near the Ising line as $p$ approaches $p_{\mathrm c}$. For relative field changes of size $\epsilon\le1/2$, buffered crossings persist up to scale $L/\epsilon$. Below the line ordinary arms decay exponentially beyond a polynomial multiple of $L$. Above it the same holds for dual arms, and the infinite-cluster density divided by $\pi(L)$ lies between two powers of $\epsilon$ up to constants.
- The results leave the limiting amplitude undetermined. The positive-field threshold statement of Theorem 3 is specific to $q=2$. The exponent formula using [Pei, Corollary 10.1](https://doi.org/10.5281/zenodo.25617083) and the four-state logarithmic correction in Section 1.2 are deductions conditional on the separate zero-field estimates cited there.

The main estimates use [Duminil-Copin and Manolescu's planar scaling relations](https://doi.org/10.1017/fmp.2022.16). Sections 5–8 adapt the crossing exploration in [Pei, Lemma 8](https://doi.org/10.5281/zenodo.25583069) and the circuit method in [Wu and Peng, Section 7](https://doi.org/10.5281/zenodo.25645897). Section 10 combines a spin-pinning comparison based on the [Griffiths–Hurst–Sherman inequality](https://doi.org/10.1063/1.1665211) with [Köhler-Schindler and Tassion's crossing theorem](https://doi.org/10.1215/00127094-2022-0015).

## Scope of the Lean 4 formalization

The companion proves positive association and stochastic comparison for finite random-cluster measures and singleton cancellation at every order in the cluster-label expansion. Two results connect the finite calculations to the paper.

- In (4), `Ghost.response` proves the derivative identity for finite ensembles of component sizes with a common total size and nonzero partition sum. The passage from a graph with boundary wiring to these ensembles remains analytic.
- In (16), `Projection.residual` proves the covariance bound for nonnegative increasing observables on a product of finite distributive lattices. The joint weight must be nonnegative and log-supermodular, with positive row masses. The construction of the ordered coupling and the adaptive inequality (17) remain analytic.

**The main estimate (1) is an input to the calculation of the Ising powers.** The forward calculation also assumes the zero-field one-arm and thermal-length estimates. The inverse calculation uses forward bounds at two test points and monotonicity. The geometry and infinite-volume arguments needed for Theorems 1–3 and Corollaries 1–2 remain outside Lean.

### Two hypotheses in the Lean statements

The following qualifications complete the summaries in `LEAN_BUNDLE/SCOPE.md`. Both hypotheses appear in the source and in `LEAN_BUNDLE/logs/statements.log`.

1. **Strict mark gain** (`Ghost.uniform`, Sections 3.2 and 7). For $q>1$, $\delta>0$, $0\le v\le K$ and $w\ge v+\delta$, let $u_q(y)=(y-1)/(y+q-1)$. Then

   $$
   0 < \frac{q(e^\delta-1)}{(e^{K+\delta}+q-1)(e^K+q-1)}
   \le u_q(e^w)-u_q(e^v).
   $$

   The strict inequality needs a positive increment. At $\delta=0$ the displayed lower bound vanishes.

2. **Axial to radial log rate** (`Ising.radial`, Corollary 1). Assume $G(n)>0$ for every $n\in\mathbb N$, including $0$, and $\log G(n)/n\to -m$ as $n\to\infty$. If $G(n)\le F(n)\le 8n\sqrt{G(2n)}$ for every $n\ge 1$, then $\log F(n)/n\to -m$. The application to Ising correlations supplies the axial limit and these bounds.

## Reproduction

### Checking the archive

From the package directory, verify the seven files listed in the manifest, then extract the archive into a fresh directory.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
mkdir lean-check
tar -xJf kertesz-line-q4-lean4-l108.tar.xz -C lean-check
python3 -I -B lean-check/LEAN_BUNDLE/check_bundle.py
~~~

The Python checker verifies the file inventory, checksums, recorded checks and decompressed export. It does not run a proof checker. The archive preserves the original bundle, including its copy of the [first release](https://doi.org/10.5281/zenodo.25667681) in `reference/`.

The archived logs from the remote Lean 4.35.0 run record the replay of 13 modules containing 97 named theorems. Nanoda checked 29,470 declarations including dependencies. The only axioms in the export are `propext`, `Classical.choice` and `Quot.sound`. See `verification.json`, `logs/axioms.log` and `logs/nanoda.log` inside `LEAN_BUNDLE/`.

### Manuscript and finite checks

Run the following commands in the package directory with Tectonic and Python 3.8 or later. The new PDF goes into `build/` so the supplied PDF keeps its original checksum.

~~~sh
mkdir -p build
tectonic --outdir build main.tex
python3 -I -B -W error verify.py
~~~

The bibliography and vector figure are included in the source. Tectonic may need to fetch TeX packages on the first build. The program uses the Python standard library with assertions enabled. A successful run ends with **PASS - finite checks only**.

## What the Python checks cover

- At $q=4$ the program compares free and ghost-wired probabilities on small graphs. An eight-bond cycle illustrates the importance of letting the annulus grow.
- At $q=3/2,2,3,4$ it checks the ordered boundary partitions on three bonds. For each weight it sums 98,304 parameter-labeled joint assignments on a six-site ladder. It checks the ghost sum, the coefficient in (4), the cancellation bound through moment order eight and 4,032 mark-gain witnesses. It tests (16) on all upper sets of every three-ordinary-bond projection for a specified crossing event. It minimizes the query cost in (17) for three block partitions.
- On rectangles of 3 by 2, 2 by 3 and 3 by 3 faces with vertical end bonds omitted, it checks the representation of crossing components by alternating paths and preservation of the selected primal prefix under one flip above it. It tests selected rounding, collar, path and absorption inequalities.
- For (25) it compares 15 Ising spin laws with 245,760 parameter-labeled joint assignments under two boundary conditions. Separate spin sums test the variance comparison and the second moment of the field density in Corollary 2. An independent sum over ordinary configurations of a seven-edge path checks the failure of the same finite-graph likelihood bound at $q=4$.

The optional command **python3 -I -B -W error verify.py --cegar** runs a time-limited search for failures of the first set of comparison and increment tests. Its count varies by machine. It skips the remaining suites.

The stopped-path conditional law, estimates uniform in scale and all infinite-volume conclusions are proved analytically. No theorem depends on a computed certificate.

## License

The manuscript and companion program are distributed under the [Creative Commons Attribution 4.0 International license](LICENSE).
