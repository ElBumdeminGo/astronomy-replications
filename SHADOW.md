# When does plate normalization erase an Earth-shadow deficit?

**It erases the comparison between plates. A comparison within a plate survives exactly when the two observed regions have different shadow exposure and both have positive effective area-time.** If the entire plate sees only one illumination regime, an unknown plate rate can absorb any change in the shadow rate. A plate cut by the shadow boundary can still be informative.

The question comes from [Project Lost Light](https://www.researchhub.com/lostlight) and the [VASCO replication guidance](https://vasconsite.wordpress.com/2026/07/11/replications-validations-and-exciting-developments/). This note quantifies the tradeoff between global normalization and conditioning on each plate total. It gives a closed-form threshold for the largest plate-to-plate variation under which a global deficit remains significant. The results concern a model and synthetic counts. No historical plates enter the calculations.

![Worst-case deficit probabilities as plate rates vary](sensitivity.png)

## Two counterexamples

Both CSVs have four plates with 200 effective exposure units each. The shadow fractions are 1, 0.8, 0.2 and 0. The cells equal their assumed means to isolate the effects of the design. These are constructed examples, not random realizations.

| Quantity | [No shadow effect](confounded.csv) | [30% suppression](suppressed.csv) |
|---|---:|---:|
| Plate rates in order | 0.5, 0.5, 1.5, 1.5 | 1, 1, 1, 1 |
| Total shadow counts / all counts | 240 / 800 | 280 / 680 |
| Global one-sided p, assuming equal rates | 1.38 × 10⁻³⁰ | 0.00000239 |
| Largest rate ratio retaining global significance at 5% | 2.512 | 1.327 |
| Within-plate one-sided p | 0.5274 | 0.00546 |
| Within-plate 95% interval for the shadow rate ratio | 0.775–1.284 | 0.530–0.923 |

In the first example, the shadow covers more of the plates with fewer detections per unit exposure. Allowing the actual threefold rate variation raises the worst-case pooled p to **0.5174**. In the second, conditioning discards two plates but retains a clear contrast in the other two. Allowing a factor of 1.05 residual spatial bias widens the second interval to **0.505–0.970**.

## 1. Model and input

Each plate $i$ has two disjoint regions chosen before examining candidate counts. The first spends at least as much time in shadow as the comparison region. Use one CSV row per independent plate.

| Column | Meaning |
|---|---|
| plate | Unique identifier |
| a, b | Nonnegative effective solid angle × exposure time in the two regions, weighted by independent detection completeness. Use the same units throughout. |
| x, y | Raw nonnegative integer detections. A zero-exposure region must have zero detections. |
| u, v | Optional exposure-weighted mean fractions of time spent in umbra, with $0\le v\le u\le1$. Defaults are 1 and 0. |

Use time fractions for exposures, never as fractional event counts. A flash of unknown time is assigned once, according to its position. For example, two regions may experience 80% and 10% shadow on average. At each position assume the unsuppressed event intensity is constant in time after known exposure corrections. If a fraction $f$ of exposure is in shadow, the integrated rate multiplier is $h(f,\rho)=1-f+f\rho$.

Assume mutually independent Poisson counts with means

$$
\mu_{Xi}=\lambda_i d_i a_i h(u_i,\rho),\qquad
\mu_{Yi}=\lambda_i b_i h(v_i,\rho).
$$

Here $\rho>0$ is a common multiplicative shadow effect on the **total modeled detection rate**. The null is $\rho=1$ and the targeted alternative is $\rho<1$. Plate rates $\lambda_i$ are positive. A residual spatial bias $d_i$ on the first region lies in $[1/\Delta,\Delta]$. At $\Delta=1$ the effective exposures fully account for differential sensitivity. This model cannot distinguish astrophysical events from photographic artifacts.

## 2. What a plate total removes

Set $n_i=X_i+Y_i$. Dividing the joint Poisson mass by the mass of its sum gives independent conditional counts

$$
X_i\mid n_i\sim\mathrm{Binomial}(n_i,p_i),\qquad
p_i=\frac{d_i a_i h(u_i,\rho)}{d_i a_i h(u_i,\rho)+b_i h(v_i,\rho)}.
$$

The nuisance rate $\lambda_i$ cancels. On mixed plates the log odds have derivative

$$
\frac{\partial}{\partial\log\rho}\log\frac{p_i}{1-p_i}
=\frac{\rho(u_i-v_i)}{h(u_i,\rho)h(v_i,\rho)}.
$$

This is positive for $u_i>v_i$. With calibrated spatial response, local Fisher information for $\log\rho$ at the null is

$$
I=\sum_i n_i p_i(1-p_i)(u_i-v_i)^2.
$$

A pure plate has $p_i=0$ or $1$. If both groups have the same duty cycle, the ratio is constant. In either case any change in $\rho$ can be offset by changing that plate's free baseline rate. Zero-count plates also contribute no conditional information. Conversely a nonempty mixed plate with unequal duty cycles has positive information **for fixed spatial bias**. An unconstrained spatial bias can mimic a deficit even on a mixed plate.

At equal group sizes and fixed count, changing from a clean split to duty cycles of 0.8 and 0.1 leaves only $0.7^2=49\%$ of the original information. Thus a moving boundary favors designs with both a large usable area and a large illumination contrast.

The statistic is the sum of X on informative plates. Convolve the individual binomial distributions to obtain its exact finite-sample law. Decreasing any $d_i$ shifts this sum down, so the largest lower-tail probability occurs at $d_i=1/\Delta$ for all plates. For a two-sided interval invert both inclusive tails at $\alpha/2$, maximizing the right tail at $\Delta$ and the left tail at $1/\Delta$. This gives conservative coverage for every permitted bias vector. With partial duty cycles even the limiting rates may fail to fit, producing an empty confidence set. The count sum need not be sufficient for partial duty cycles.

## 3. A sharp sensitivity threshold for the global test

For the global test condition only on $N=\sum_i n_i$ and include every plate, even zero-count plates. Bound the ratio of the highest to lowest baseline rate by $\Gamma\ge1$. At the null the pooled count $K=\sum_i X_i$ is binomial with success probability

$$
P=\frac{\sum_i w_i A_i}{\sum_i w_i(A_i+b_i)},\qquad
A_i=a_i/\Delta,\qquad 1\le w_i\le\Gamma,
$$

after taking the worst spatial biases and dividing baseline rates by their minimum. Smaller $P$ means a larger chance of observing $K\le k$.

**Computing the sharp bound.** For any proposed share $q$, the sign of $P-q$ is the sign of $\sum_i w_i z_i$, where $z_i=(1-q)A_i-qb_i$. This linear expression is minimized by setting $w_i=\Gamma$ when $z_i<0$ and 1 otherwise. At the optimum $q=P_{\min}$ the negative terms form a prefix sorted by $A_i/(A_i+b_i)$. Evaluating all prefixes after one sort gives the exact minimum in $O(m\log m)$ for $m$ plates. The minimizing weights are admissible, so the bound is attained.

**Inverting the test.** If $k<N$, define $q_*$ as the $1-\alpha$ quantile of a Beta distribution with shapes $k+1,N-k$. The binomial CDF at $k$ is $\alpha$ for this share. Hence the worst-case p-value is at most $\alpha$ exactly when $P_{\min}\ge q_*$. Evaluate the $z_i$ at $q_*$ and divide the total positive contribution by the magnitude of the negative contribution.

$$
\boxed{\displaystyle \Gamma_* =
\frac{\sum_i \max(z_i,0)}{\sum_i \max(-z_i,0)}}
$$

For $\Gamma\le\Gamma_*$ the pooled deficit survives every permitted configuration. Above it a permitted rate pattern removes significance. A zero denominator means no finite tipping point. A ratio below 1, or $k=N$, means even the equal-rate specification fails. This is a sensitivity diagnostic. It does not estimate actual plate variation.

## 4. Reproduction and calibration

Run the following after installing the [requirements](requirements.txt).

~~~sh
python shadow.py confounded.csv --gamma 3
python shadow.py suppressed.csv --gamma 1.5 --delta 1.05
python demo.py
python -m unittest -v test_shadow
~~~

The CLI emits the two one-sided p-values, the tipping ratio, a two-sided interval, and the rejection cutoffs. A cutoff of −1 means never reject. A null gamma limit means there is no admissible bound giving significance. A null interval means the confidence set is empty. Power uses the specified alternative (default 0.7), the observed plate totals and unbiased spatial response. It is conditional planning power, not a probability that the hypothesis is true.

If requiring both tests, the smaller of the two cutoffs governs after subtracting shadow-only events from the pooled cutoff. This controls size whenever the conditional test is valid. The joint calculation is omitted if a nonempty plate has two positive exposures and equal duty cycles, since then its omitted count is random. Do not select the smaller p-value after seeing the data.

[demo.py](demo.py) samples 100,000 synthetic datasets per test and row with seed 20261226. The global experiment draws all cells jointly conditional on the grand total. The within-plate experiment draws labels conditional on each plate total. These columns have different conditioning and do not estimate joint power.

| Generating process | Assumed Γ | Global rejection frequency | Within-plate rejection frequency |
|---|---:|---:|---:|
| No deficit, threefold baseline variation | 1 | 100.000% | 4.364% |
| Same null | 3 | 4.720% | 4.415% |
| 30% deficit, equal rates | 1 | 99.837% | 81.395% |
| Same deficit | 1.5 | 9.812% | 81.279% |

The maximum Monte Carlo standard error is about 0.16 percentage points per cell. Tests independently enumerate small event assignments and all corners of a nuisance-parameter box and check interval inversion. The implementation uses double precision and direct convolution. Very small tails can underflow, decisions at equality are sensitive to rounding, and extreme exposure ratios or very large counts require a different numerical implementation.

## 5. Relation to the astronomical dispute

The [original analysis](https://doi.org/10.1088/1538-3873/ae0afe) motivates the pooled comparison. [Watters et al.](https://doi.org/10.1017/pasa.2026.10230) examine spatial nonuniformity. [Hill](https://donalhill.github.io/poss-transients/) uses matched control plates and highlights clumping. [Davis's analysis code](https://doi.org/10.5281/zenodo.24520238) already includes a plate-conditioned sum of binomials. The contribution here is the explicit joint sensitivity calculation for plate and spatial bias, the closed-form tipping rule, and the effect of unequal time fractions on information. No priority claim is made.

Independence, known exposure maps and the chosen bounds are substantive assumptions. The sensitivity factors do not repair clustered counts, errors in observation times, self-calibrated masks, or a changing mix of sources and artifacts. For a future survey, use independent controls, matched-placebo checks, recovery injections and a prespecified response to failed diagnostics. See the [prospective study design](DESIGN.md). These exercises cannot settle whether historical flashes were physically real.
