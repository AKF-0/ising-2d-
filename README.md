# Studies of the Ising Model

This repository collects research notes, numerical checks and code on the Ising model. Current topics include free energy, boundary correlations and the effect of a magnetic field.

**AKF-0** · [Read the manuscript](docs/results.md) · [Compare 2D and 3D](docs/results.md#4-comparison-with-the-three-dimensional-ising-model) · [Coefficients](data/D.csv) · [Examples](results/examples.csv)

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

The series converges absolutely and uniformly for every positive temperature and real field, including zero field and the critical point. Every coefficient has a finite formula in terms of the lattice weights. The [manuscript](docs/results.md) derives the formula for arbitrary order. The [table](data/D.csv) supplies the first 26 polynomials, comprising 377 integers.

The first rows illustrate how the lattice enters the expansion,

$$
D_1=1+u,\qquad D_2=3+6u+5u^2,\qquad D_3=10+30u+45u^2+31u^3.
$$

## Boundary growth in a bulk field

The [companion note](docs/boundary-growth.md) asks how much information about a boundary survives when a new row is added. It gives four results for the square lattice.

| Question | Result |
|---|---|
| [How many parity checks are needed?](docs/boundary-growth.md#a-parity-constraints-on-a-rectangular-cut) | Exactly $\lfloor(w-1)/2\rfloor\lfloor h/2\rfloor$ extra bits for one principal Pfaffian per linear sector on a $w\times h$ rectangle with $w\ge4$. |
| [Can all horizontal distances be summed?](docs/boundary-growth.md#b-a-scalar-equation-for-growth) | At correction order $k$, the first $2k+2$ distance coefficients suffice. A scalar growth equation eliminates the one-site density. |
| [What happens in a strong field?](docs/boundary-growth.md#c-the-strong-field-spectral-limit) | Part of the projected spectrum converges after rescaling to a semicircle distribution. The leading poles sum to a square root. |
| [Can a finite linear recurrence reproduce the length sequence?](docs/boundary-growth.md#d-infinite-rank-after-summing-over-sectors) | At fixed positive coupling its Hankel rank is infinite outside an at most countable set of positive field values. |

The full kernel in the growth equation still requires increasing depth with order. See the [comparison with earlier work](docs/boundary-growth.md#related-work-and-scope) for the scope of these claims. Priority has not been established.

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

[Section 4](docs/results.md#4-comparison-with-the-three-dimensional-ising-model) compares the two full series, then checks the planar limit of the anisotropic cubic model. The moment-series error bounds above use the same truncation rule. In 2D, Chebyshev reconstruction from the same $N$ inputs gives a second approximation with a uniform error bound of $1/(N+1)$ in $\beta f$.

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

The program encloses $\beta f$ with rational arithmetic and outward rounding. Divide by $\beta$ to recover the free energy per site. Omitting `--quantity beta-f` returns the dimensionless pressure $p=-\beta f$ used in the [12 reference cases](results/examples.csv).

## Reproduce the results

```sh
python -B scripts/verify.py
python -B scripts/examples.py
python -B scripts/generate.py --order 26 --jobs 4
```

The first command checks independent small-lattice enumerations, local recursions and inequalities. The second reproduces the example intervals. The third regenerates every coefficient from rectangular spin weights and compares the results with the table. See Section 9 of the manuscript for the scope of each check.

For the [boundary checks](docs/boundary-growth.md#reproduction), run `python -B scripts/check_boundary.py`. Pass `--real` to include 20 additional floating-point strip checks if NumPy is available.

## Attribution and licensing

This is a research manuscript by **AKF-0**. It has not undergone peer review.

- Code and scripts are licensed under [MIT](LICENSE).
- The manuscript, README and accompanying data, where copyright applies, are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) ([legal code](https://creativecommons.org/licenses/by/4.0/legalcode)).
- For attribution, credit AKF-0, cite the title above, link to the [repository](https://github.com/AKF-0/ising-2d-) and license, and indicate any changes. External works retain their respective licenses.
