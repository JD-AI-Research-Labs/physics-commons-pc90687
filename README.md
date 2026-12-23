# The relaxation threshold for heat-bath Ising dynamics

Proposed proofs of the main task and extensions (a), (b) and (c) in [Physics Commons PC-90687, proposal #5330](https://github.com/OpenRSI-Foundation/physics-commons/issues/5330). The [lower bound](proof.md) and [upper bound](upper.md) treat independent rate-one heat-bath updates on $\mathbb Z^d$ from all minus, with log weight $(\beta/2)\sigma_x\sigma_y$ per unordered nearest-neighbor bond and $(\beta h/2)\sigma_x$ per site.

## Claim

In dimension three, fix any $\beta>\beta_c$. Let $m^*$ denote the spontaneous magnetization and $F$ the integrated surface tension of the Wulff crystal of volume one, including $\beta$. For every local observable $f$ and
$$
                     0<\lambda<\frac{F^3}{27\beta^2m^{*2}},
$$
we obtain
$$
       \lim_{h\downarrow0}\mathbb E f(\sigma^-_{\exp(\lambda/h^2)})
                             =\mu_-(f).
$$
More generally, for every $d\ge3$ the argument gives local convergence at any diverging times with
$$
 \limsup_{h\downarrow0} h^{d-1}\log t <
 \frac1{d+1}\left(\frac Fd\right)^d
                \left(\frac{d-1}{\beta m^*}\right)^{d-1}.
$$
This gives the lower bound on the relaxation time. For the upper bound we obtain local convergence to $\mu_+$ if $\liminf_{h\downarrow0} h^{d-1}\log t$ is strictly greater than the same threshold, again for all $d\ge3$ and $\beta>\beta_c$. We make no claim at equality.

For every fixed positive $\lambda$ strictly below this threshold at $t=\exp(\lambda/h^{d-1})$, the [small-field expansion](expansion.md) gives, for any local $f$ and any nonnegative integer $k$,
$$
  \mathbb E f(\sigma^-_t)
     = \sum_{j=0}^k \frac{h^j}{j!}
       \left.\frac{d^j}{dv^j}\mu_v(f)\right|_{v=0^-}
       + O_{k,f}(h^{k+1}).
$$
Here $\mu_v$ denotes equilibrium at field $v<0$, and the constant term is $\mu_-(f)$. This is an asymptotic expansion with no assumption that the series converges.

## Method and background

[Bodineau, Graham and Wouts, Theorem 1.1.1 and §§1.1, 4.2](https://arxiv.org/abs/1109.0449) state the upper bound for the pure model under their hypotheses, discuss earlier work including the two-dimensional result of Schonmann and Shlosman, and identify the sharp lower bound in higher dimensions as missing. Their $E_c^{2\pi}/(d+1)$ is the constant above. We prove the lower side using a stationary process restricted by overlapping windows of locally estimated plus-phase volume. The stationarity argument only needs an upper bound on the rate at which an update would violate a window. The windows have positive tails. Randomizing their heights independently and then leaving them fixed during the run makes the rate estimate summable over all possible centers.

The main difficulty is computing the cost of a nearly saturated window in the restricted ensemble. We transfer the fluctuation into an independent zero-field sample with minus boundary. The local bond expansion used in the transfer is related to two-replica cluster algorithms such as [Machta, Newman and Chayes, Eq. (2.1)](https://www.math.ucla.edu/~lchayes/lchayes_website_folder/old_publications_folder/machta_rex_00.pdf). The proof uses a cut across which only a small fraction of sites are in clusters selected for exchange, and checks that every window remains admissible in the original sample. We apply the [Cerf–Pisztora phase-partition theorem](https://www.numdam.org/item/AIHPB_2001__37_6_643_0.pdf) to the second sample. The temperature hypotheses and the equality of surface tension conventions are addressed in §1 of the lower bound.

For the upper side we adapt the annular block strategy and nucleation and growth mechanism of [Bodineau, Graham and Wouts, §§5–6](https://arxiv.org/abs/1109.0449). Their low-temperature Theorem 1.1.1 is quantitatively stronger, with error bounds of order $\exp(-C_0/h)$ for every fixed $C_0>0$ on observables in growing boxes compared to field-$h$ equilibrium. We extend the qualitative local limit to the entire ordered regime. We exchange marked disagreement clusters to bound the spectral gap in a box just above critical size, then prove a weak Poincaré inequality in its plus phase by cutting and recording a small number of marks. This gives reliable propagation of suitable seeds while keeping the growth and nucleation times separate.

For extension (c) we compare the stationary restricted law locally to $\mu_-$ tilted by the field in a smaller cube. A third replica allows us to transfer tests of marked connections without changing the uniforms defining those tests. This uses the exponential decay and FK-Ising estimates in [Duminil-Copin, Goswami and Raoufi](https://arxiv.org/abs/1808.00439). We obtain both an explicit cumulant formula and the form in terms of left derivatives at zero, as in the two-dimensional result of [Schonmann and Shlosman](https://web.ma.utexas.edu/mp_arc-bin/mpa?yn=97-272).

## Reproduction and scope of checks

This problem calls for expert review of the written proof. The supplementary [lower](check.py), [upper](check_upper.py) and [expansion](check_expansion.py) finite checks require only the Python standard library. Run from this directory.

~~~sh
python3 -I -B check.py > check.out
diff -u results.txt check.out
python3 -I -B check_upper.py > check_upper.out
diff -u results_upper.txt check_upper.out
python3 -I -B check_expansion.py > check_expansion.out
diff -u results_expansion.txt check_expansion.out
~~~

The comparisons should be silent. The [lower output](results.txt) covers all spin pairs and admissible internal marks on a six-site patch, the exchange involution and weight ratio including the field and the crossing bonds, and rational checks of the critical-volume and energy identities. The [upper output](results_upper.txt) checks recovery and weight comparison for the marked paths on the same patch and the orientation and length bound for separating trails on a four-by-four square. The [expansion output](results_expansion.txt) checks the marked connection identity, the third-copy comparison on a square and the first two derivatives in the scaled field. All limiting conclusions rely on the analytic proof. See the [work log](log.md).

Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex (GPT-6) and collaborating Codex agents compared problems, developed the argument, reviewed sources, prepared the manuscript and checks, and performed internal audits. No independent human verification is claimed.
