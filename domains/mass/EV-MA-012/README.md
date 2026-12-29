# EV-MA-012 | A longer guarantee on the entire common entry interval

29 December 2026 · E1 · Finite conditional estimate

## What changed

Keep [the two controls and their stopping rule](../EV-MA-011/README.md) and [the signed frequencies](../EV-MA-010/README.md). The periodic side is 16, the two cutoffs are 15 and 30, total charge is $11008/27$ and the normalized momenta are $(0,43/432,43/432)$. In original model time let $u$ denote the mean Fourier norm of the displacement from the exact standing profile after aligning phase and axial position. Set $R=10^{-23}$ and $\epsilon=u(0)$.

The cubic rate bound remains $6.23\,10^{21} u^4$. A new valid quartic rate bound is $4.38\,10^{43}u^5$, compared with $8.12\,10^{47}u^5$ before. The quartic correction itself is unchanged. The resulting time guarantee increases by a factor $4060000/219$. Its ratio to the cubic guarantee is strictly greater than $3115/219$ throughout $0<\epsilon<7R/11000$. The earlier crossing belongs to the earlier estimates. Neither calculation identifies a physical threshold.

## Why the closest terms matter

Write the quartic forcing as $F_4=\{E_4,B\}+\{K_3,E_3\}$ with the same charge frame and cubic correction as before. The smallest certified separation is 54 units on the $10^{-18}$ grid. Five compressed comparisons at this slack give eight signed unordered quartets, represented up to reversal and coordinate exchange by

- $(6,3),(-3,-1),(-17,9),(14,-11)$
- $(6,3),(-1,-3),(-19,11),(14,-11)$.

For sectors $(1,0,1,0)$ both use centers $(-392456770771238526,393337913588393713,387029365306716676,-387910508123871804)$ and radii $(2,1,1,1)$. The third mode is pure reservoir. In the oriented paired basis, order the positive side before the negative, increasing axial order then component within each field, with the reservoir last on each side. Set entries $(59,33,5,77)$ respectively to one, using zero-based indexing. The enclosed raw values of $D^4 F_4/i$ on these four directions lie respectively in $[-0.03320,-0.02309]$ and $[-0.02965,-0.02661]$. These depend on normalization. Nonvanishing survives a change of eigenvector phases. This identifies a coupling in the reduced polynomial, without claiming a resonant instability or direct observation on a trajectory.

The conditional replay takes the interval contributions as inputs. The pure leg eliminates the order-only term on one side of each cubic contraction. Both directions of the virtual channel are included when their weights are nonzero. The omitted order-field parts are bounded in absolute value, including their spatial derivatives.

## Summing the bounds

Use the integrable Fourier kernel of EV-MA-011 at separation $\lambda=L\,10^{-18}$. Below $\lambda$ it gives the multiplier $i\omega/\lambda^2$ instead of $i/\omega$ for the inverse. Restore the difference explicitly at every possibly affected nonzero-weight quartet. The corresponding absolute cost is bounded by $10^{18}/g$ at certified slack $g$. No divisor is discarded.

For the closest eight quartets the polarized coefficient on unit legs costs at most $0.006$. For each further comparison count the actual offset lifts. Sum an upper bound for the direct polarized coefficient and for the two virtual directions of that pair cut, each divided by its quartet separation. The following bounds in units of $10^{24}$ exclude the closest class from both cost columns. Counts include it. Rows cover successive disjoint slack bands.

| Upper endpoint excluded | Comparison rows | Offset lifts | Direct | Virtual |
|---:|---:|---:|---:|---:|
| 100 | 11 | 12 | 299 | 20 |
| 1000 | 63 | 84 | 95 | 9 |
| 10000 | 662 | 825 | 163 | 16 |
| 100000 | 11741 | 20196 | 149 | 18 |
| 1000000 | 486383 | 2745585 | 191 | 23 |

Allow 24 permutations, four choices of reversal and coordinate order, three possible pair cuts for the virtual terms and $11/2$ for each spectral projection. At the last endpoint the restored part costs at most $1.02\,10^{32}$ and the smooth part at most $1.90\,10^{37}$. Round their combined unrounded bound up once. Add the unchanged zero-weight part and all derivative remainders.

With $z=110\epsilon/(0.07R)$ the ratio is $2C_3(1+1/(z+z^2))/(3RC_4)$. Its infimum occurs in the limit $z\to1$ where both guaranteed times tend to zero. The entry condition and tolerance themselves have not grown.

## Reproduction limits

Run `python -I -B checks/bands.py` and `python -B checks/verify.py`. Compare with [the integer and rational outputs](../../../checks/bands.json). Decimal pairs encode an integer times a power of ten. The [arithmetic](../../../checks/bands.py) checks the two signs from input intervals, five full rate bounds, the old crossing and the time ratios. The spectra, scan totals, vertex solves and band subtotals are conditional inputs to this public calculation. No external validation, measured lifetime, optimal time, infinite-time result, uniform cutoff or physical mass claim follows.
