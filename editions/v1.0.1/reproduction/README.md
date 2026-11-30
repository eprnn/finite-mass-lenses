# Computational supplement for the finite-mass lens theorem

Run with Python 3.12, python-flint 0.9.0 and mpmath 1.4.1. The script reads no data files and writes no files.

```sh
uv run --no-project --python 3.12 --with python-flint==0.9.0 --with mpmath==1.4.1 python reproduce.py
```

Expected output

```text
K=0.01, K/lambda=0.015, w=3: gap bound 0.326223241 (>0.3262)
K=100, K/lambda=150, w in [1,3]: disk upper 0.003366890 (<0.00337)
Free amplitude and lambda=1 identities: five frequency checks passed
K=1 ring R=1/32: sampled maximum 0.0004714350984351
K=1 ring R=32: sampled maximum 0.0006525276687478
On-axis ring to equal-mass point, K=1, R=1, w=3: 1.218413315
Matched off-axis R=32 disk: rigorous upper bound ~ 0.001026860626 (rounded)
Focusing disk >37.9; equal-mass point <21.8 at w=1
Off-axis w=1: |F(Y=0.5)|=1.700643474, |F(Y=0.75)|=1.567197291
Off-axis w=1: aligned free-amplitude complex residual <1e-45
```

The normalization divides both physical complex strains by the unlensed A strain and sets B's central logarithmic coefficient to `lambda = 2/3` in B dimensionless mass units. The physical central mass is the same in both models. Thus the additional budget `K` corresponds to a physical ratio `K/lambda` relative to B's central mass. With zero extra mass, radial rescaling by `sqrt(lambda)` gives the exact bare relation

```text
physical_B(w) = lambda * exp(-i*w*log(lambda)/2) * physical_A(w).
```

A single time shift and a free amplitude factor `1/lambda` give exact equality throughout the band. With the physical amplitude tied to distance, the shift alone leaves the magnitude gap `(1-lambda)*abs(F_A(w))`. The numerical identity checks sample the exact algebraic relation.

At `K=0.01`, Arb encloses the bare gap minus the interior, boundary and tail estimates at `w=3`. The analytic estimates apply to every admissible mass placement and delay. At `K=100` the uniform disk has radius squared `R²=K/(1-lambda)=300`. Applying the on-axis contour bound `1/[w*R²*(1-1/R²)^3]` at its band maximum `w=1` gives the exact rational upper bound used in the script. This is an achievable continuum bound for one disk; the calculation does not measure the optimum over lenses. Printed decimals are rounded summaries. The comparisons against `0.3262` and `0.00337` use intervals and rational arithmetic respectively.

The two ring controls use `K=1` and the five sample frequencies `1, 1.5, 2, 2.5, 3`. The small ring is compared to the gauged combined point mass and the distant ring to the bare B central point. The compact-integral calculations agree at 35 and 55 decimal digits. Sampled maxima are numerical controls, with no continuum or optimization claim.

The numerical checks accompany the analytic proof of positive separation for each fixed finite budget with tied amplitude.

## Off-axis control at the fixed reference offset

For the uniform disk, the effective A offset after removing a constant phase is $Y=y_B/\lambda$. Matching $y_A=1/2$ requires $y_B=1/3$. Holding the raw offsets equal at $1/2$ instead gives $Y=3/4$. At $w=1$ Arb certifies that the magnitudes of these two **limiting** waveforms differ by more than 0.10. A time shift preserves magnitude, so even one such inequality separates the two limits. The analytic disk convergence supplies the limiting interpretation. The script evaluates the exact rational upper bound for the matched R=32 disk.

In the gauge with point potential $m\log r$, the complex point-lens amplification has the closed form

$$
F_m(w,y)=e^{\pi wm/4+q\log(w/2)}\,\Gamma(1-q)\,
{}_1F_1(q;1;iwy^2/2),\qquad q=iwm/2.
$$

With zero extra mass, $m_B=\lambda$ and $w_B=w/\lambda$. Taking $y_B=\sqrt{\lambda}\,y_A$ makes both $q$ and $iwy^2/2$ identical on the two sides of the comparison. Only the factor $e^{-iw\log\lambda/2}$ from the logarithm and the physical strain factor $\lambda$ remain. A time shift and a free multiplier $c=1/\lambda$ cancel them exactly at all band frequencies. The complex residual computed at $w=1$ is an interval sanity check of that algebraic identity. This shifted-source control is distinct from the uniform disk's matched offset $y_B=\lambda y_A$. The off-axis checks follow the stated disk geometry and offset proofs, and do not test a free multiplier at a fixed, different offset.
