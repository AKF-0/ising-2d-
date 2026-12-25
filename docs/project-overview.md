# Ising model research overview

How does a magnetic field change energy fluctuations? How much information survives at a boundary? These notes study the nearest-neighbour ferromagnetic Ising model on the square lattice. One comparison uses planar carpets to isolate the effect of geometry.

**AKF-0** · [Topics](#research-topics) · [Free energy](results.md) · [Boundary growth](boundary-growth.md) · [Compare 2D and 3D](results.md#4-comparison-with-the-three-dimensional-ising-model) · [Coefficients](../data/D.csv) · [Examples](../results/examples.csv)

## Manuscripts

The [uniform-field paper](../paper/field-series.pdf) develops the series and its critical behavior. The [layered-disorder paper](../paper/layered-disorder.pdf) studies which bond statistics determine the response to a weak field.

To rebuild the drafts, run `latexmk -pdf field-series.tex layered-disorder.tex` in `paper/`. Both sources include their bibliographies.

## Research topics

Topics 01–10 and 15–16 summarize work in progress. Each note identifies the assumptions behind its estimates and the scope of the calculations. Topics 11–14 link to longer arguments in the research notes.

| No. | Topic | Research question |
|---|---|---|
| 01 | [Energy and magnetization](critical-fluctuations.md#01-energy-fluctuations) | How does weighting large magnetizations change the critical energy variance? |
| 02 | [Fermionic Gaussian rank](transfer-matrices.md#02-gaussian-rank) | How many Gaussian states does the dominant strip eigenvector require? |
| 03 | [Layer order on carpets](lattice-geometry.md#03-layer-order) | Can a change in layer order put two graphs of equal volume in different phases? |
| 04 | [Critical magnetization distribution](critical-fluctuations.md#04-high-moments) | Can one special function describe the tail of the moment sequence? |
| 05 | [Specific heat from individual coefficients](critical-fluctuations.md#05-thermal-derivatives) | Can a single high-field coefficient reveal the logarithmic singularity? |
| 06 | [Partition function per site](partition-function.md#06-field-interpolation) | How accurately can two strong-field coefficients and zero-field data predict the field dependence? |
| 07 | [Variational bounds](transfer-matrices.md#07-matrix-bounds) | Can a pair of small matrices bracket the free energy? |
| 08 | [Disagreement clusters](partition-function.md#08-disagreement-clusters) | What does it cost to exclude clusters above a given area? |
| 09 | [Winding on tilted cylinders](lattice-geometry.md#09-winding-on-cylinders) | Which terms first distinguish a cylinder from the plane? |
| 10 | [Local conservation laws](transfer-matrices.md#10-local-conservation-laws) | Which finite-range operators commute with an auxiliary transfer matrix? |
| 11 | [Lee–Yang zeros below the critical temperature](results.md#5-spontaneous-magnetization-and-the-residual-measure) | What remains after removing the uniform contribution of spontaneous magnetization? |
| 12 | [Boundary Pfaffians](boundary-growth.md#a-parity-constraints-on-a-rectangular-cut) | How many linear parity checks suffice for one Pfaffian per sector? |
| 13 | [Boundary spectrum and Hankel rank](boundary-growth.md#c-the-strong-field-spectral-limit) | What does the strong-field spectral limit imply for finite recurrences? |
| 14 | [Mixed derivatives](results.md#71-a-restriction-on-mixed-differential-relations) | Can the formal pressure and its mixed derivatives satisfy a polynomial relation? |
| 15 | [Layered disorder](layered-disorder.md) | Can matching all bond statistics through a prescribed order still leave the mean susceptibility undetermined? |
| 16 | [Paths to criticality](critical-paths.md) | How do the temperature and field scales enter the leading logarithm in the specific heat? |

For Topic 15, run [the exact marginal checks](../scripts/check_layered.py) with `python -B scripts/check_layered.py`. For three-dimensional zero-field coefficients see the [cubic lattice project](https://github.com/AKF-0/ising-3d).

Topic 01 includes a [comparison of two constraints](conditional-variance.md) and a [finite-size crossover](crossover.md) for the square lattice and the Curie–Weiss model. Run `python -B scripts/check_crossover.py --jobs 4` to reproduce the tables.

For examples from Topics 03, 05 and 06, run [the script](../scripts/topic_examples.py) with `python -B scripts/topic_examples.py`. It uses the standard library and the existing coefficient table.

For related work on Topic 14, see the [fixed-field result of Luo and Tian](https://arxiv.org/abs/2611.08033) and the [mixed-derivative argument in the Ising in a field collection](https://github.com/certainpineapple/Ising-in-a-field/blob/main/papers/algebra/main.tex).

## Free energy on the square lattice

We study the thermodynamic free energy per site of the nearest-neighbour ferromagnetic Ising model in a uniform magnetic field. For $K=\beta J\ge0$, $H=\beta|h|$ and $u=e^{-4K}$, the expansion reads

$$
\boxed{
 \beta f_{\rm 2D}(K,H)=-2K-\log(2\cosh H)
 +\sum_{n=1}^{\infty}\frac{D_n(u)}{n}\,\xi^n
}
\qquad
 \xi=\frac{1-u}{4\cosh^2 H}.
$$

The series converges absolutely and uniformly for every positive temperature and real field, including zero field and the critical point. Every coefficient has a finite formula in terms of the lattice weights. The [manuscript](results.md) derives the formula for arbitrary order. The [table](../data/D.csv) supplies the first 26 polynomials, comprising 377 integers.

The first rows illustrate how the lattice enters the expansion,

$$
D_1=1+u,\qquad D_2=3+6u+5u^2,\qquad D_3=10+30u+45u^2+31u^3.
$$

## Boundary growth in a bulk field

The [companion note](boundary-growth.md) asks how much information about a boundary survives when a new row is added. It gives four results for the square lattice.

| Question | Result |
|---|---|
| [How many parity checks are needed?](boundary-growth.md#a-parity-constraints-on-a-rectangular-cut) | Exactly $\lfloor(w-1)/2\rfloor\lfloor h/2\rfloor$ extra bits for one principal Pfaffian per linear sector on a $w\times h$ rectangle with $w\ge4$. |
| [Can all horizontal distances be summed?](boundary-growth.md#b-a-scalar-equation-for-growth) | At correction order $k$, the first $2k+2$ distance coefficients suffice. A scalar growth equation eliminates the one-site density. |
| [What happens in a strong field?](boundary-growth.md#c-the-strong-field-spectral-limit) | Part of the projected spectrum converges after rescaling to a semicircle distribution. The leading poles sum to a square root. |
| [Can a finite linear recurrence reproduce the length sequence?](boundary-growth.md#d-infinite-rank-after-summing-over-sectors) | At fixed positive coupling its Hankel rank is infinite outside an at most countable set of positive field values. |

The full kernel in the growth equation still requires increasing depth with order. See the [comparison with earlier work](boundary-growth.md#related-work-and-scope) for the scope of these claims. Priority has not been established.

## Comparison with the three-dimensional model

[Li, Li, Qi and Sun](https://github.com/DavetheSlayer/3d-ising-formalization-evidence/blob/7684b6cec54a9375f7e52d24d1ed847e0a1ce588/Ising-Galois.pdf) derive a series for the simple cubic lattice. The two constructions share the variable $\xi$ and the moment representation, but the lattice determines the polynomials. Here $w=\operatorname{sech}^2 H$.

| Shared question | This work · 2D | Li et al. · 3D |
|---|---|---|
| Lattice and observable | Square lattice, free energy per site $f_{\rm 2D}$ | Simple cubic lattice, pressure per site $\psi_{\rm 3D}=-\beta f_{\rm 3D}$ |
| Domain | All positive temperatures and real uniform fields, including zero field and criticality | Same domain for the cubic lattice |
| Coupling term in $-\beta f$ | $2K$ | $3K$ |
| Coefficient at order $n$ in the correction to $\beta f$ | $D_n(u)/n$, with $D_n\in\mathbb Z[u]$ of degree at most $n$ | $\mathrm{Pal}_n(u)/n$, with $\mathrm{Pal}_n\in\mathbb Z[u]$ of degree at most $2n$ |
| Finite extraction from local weights | Connected supports and rectangle differences | Kummer trace and cyclic norm |
| Moment representation | Moments of $\cos^2(\theta/2)$ from square-lattice Lee–Yang zeros | Same function of the cubic-lattice zeros |
| Error in $\beta f$ after $N$ terms of the moment series | At most $w^{N+1}/\sqrt N$ | At most $w^{N+1}/\sqrt N$ |
| Ordered-phase zero-field moment tail | Leading term $m_{0,\rm 2D}/\sqrt{\pi N}$ | Leading term $m_{0,\rm 3D}/\sqrt{\pi N}$ |
| Susceptibility above the critical temperature | Sum of the normalized moments, including order zero | Same identity with cubic-lattice moments |

[Section 4](results.md#4-comparison-with-the-three-dimensional-ising-model) compares the two full series, then checks the planar limit of the anisotropic cubic model. The moment-series error bounds above use the same truncation rule. In 2D, Chebyshev reconstruction from the same $N$ inputs gives a second approximation with a uniform error bound of $1/(N+1)$ in $\beta f$.

## Evaluate the free energy

Python 3.9 or later suffices. The free-energy programs use only the standard library. Enter $u=e^{-4\beta J}$ and $z=e^{-2\beta|h|}$ as fractions or finite decimals in $(0,1]$. Set `--z 1` for zero field.

```sh
python -B src/pressure.py --u 1/2 --z 1/2 --order 26 --quantity beta-f
```

```text
Chebyshev     -0.84685228550655 <= beta*f <= -0.84685228495464
Moments       -0.84685945858200 <= beta*f <= -0.83870499833399
Intersection  -0.84685228550655 <= beta*f <= -0.84685228495464
```

The program encloses $\beta f$ with rational arithmetic and outward rounding. Divide by $\beta$ to recover the free energy per site. Omitting `--quantity beta-f` returns the dimensionless pressure $p=-\beta f$ used in the [12 reference cases](../results/examples.csv).

## Reproduce the results

```sh
python -B scripts/verify.py
python -B scripts/examples.py
python -B scripts/generate.py --order 26 --jobs 4
```

The first command checks independent small-lattice enumerations, local recursions and inequalities. The second reproduces the example intervals. The third regenerates every coefficient from rectangular spin weights and compares the results with the table. See Section 9 of the manuscript for the scope of each check.

For the [boundary checks](boundary-growth.md#reproduction), run `python -B scripts/check_boundary.py`. Pass `--real` to include 20 additional floating-point strip checks if NumPy is available.

## Attribution and licensing

These research notes by **AKF-0** have not undergone peer review.

- Code and scripts are licensed under [MIT](../LICENSE).
- The notes, manuscripts, README and accompanying data, where copyright applies, are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) ([legal code](https://creativecommons.org/licenses/by/4.0/legalcode)).
- For attribution, credit AKF-0, cite the title above, link to the [repository](https://github.com/AKF-0/ising-2d-) and license, and indicate any changes. External works retain their respective licenses.
