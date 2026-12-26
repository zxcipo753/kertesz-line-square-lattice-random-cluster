# The Kertész line for the square-lattice random-cluster model with $1<q\le 4$

Peiwei Wu and Qian Peng  
December 27, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py)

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

## Reproduction

Run the following commands in this directory with Tectonic and Python 3.8 or later.

~~~sh
tectonic -X compile main.tex
python3 -I -B -W error verify.py
~~~

The bibliography and vector figure are included in the source. Tectonic may need to fetch TeX packages on the first build. The program uses the Python standard library with assertions enabled. A successful run ends with **PASS - finite checks only**.

## What the checks cover

- At $q=4$ the program compares free and ghost-wired probabilities on small graphs. An eight-bond cycle illustrates the importance of letting the annulus grow.
- At $q=3/2,2,3,4$ it checks the ordered boundary partitions on three bonds. For each weight it sums 98,304 parameter-labeled joint assignments on a six-site ladder. It checks the ghost sum, the coefficient in (4), the cancellation bound through moment order eight and 4,032 mark-gain witnesses. It tests (16) on all upper sets of every three-ordinary-bond projection for a specified crossing event. It minimizes the query cost in (17) for three block partitions.
- On rectangles of 3 by 2, 2 by 3 and 3 by 3 faces with vertical end bonds omitted, it checks the representation of crossing components by alternating paths and preservation of the selected primal prefix under one flip above it. It tests selected rounding, collar, path and absorption inequalities.
- For (25) it compares 15 Ising spin laws with 245,760 parameter-labeled joint assignments under two boundary conditions. Separate spin sums test the variance comparison and the second moment of the field density in Corollary 2. An independent sum over ordinary configurations of a seven-edge path checks the failure of the same finite-graph likelihood bound at $q=4$.

The optional command **python3 -I -B -W error verify.py --cegar** runs a time-limited search for failures of the first set of comparison and increment tests. Its count varies by machine. It skips the remaining suites.

The stopped-path conditional law, estimates uniform in scale and all infinite-volume conclusions are proved analytically. No theorem depends on a computed certificate.

## License

The manuscript and companion program are distributed under the [Creative Commons Attribution 4.0 International license](LICENSE).
