# The nucleation lower bound for heat-bath Ising dynamics

Proposed proof of the main task in [Physics Commons PC-90687, proposal #5330](https://github.com/OpenRSI-Foundation/physics-commons/issues/5330). The [manuscript](proof.md) treats independent rate-one heat-bath updates on $\mathbb Z^d$ from all minus, with log weight $(\beta/2)\sigma_x\sigma_y$ per unordered nearest-neighbor bond and $(\beta h/2)\sigma_x$ per site.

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
This gives the lower bound on the relaxation time. The manuscript makes no claim at equality or about higher terms in the small-field expansion.

## Method and background

[Bodineau, Graham and Wouts, Theorem 1.1.1 and §§1.1, 4.2](https://arxiv.org/abs/1109.0449) state the upper bound for the pure model under their hypotheses, discuss earlier work including the two-dimensional result of Schonmann and Shlosman, and identify the sharp lower bound in higher dimensions as missing. Their $E_c^{2\pi}/(d+1)$ is the constant above. We prove the lower side using a stationary process restricted by overlapping windows of locally estimated plus-phase volume. The stationarity argument only needs an upper bound on the rate at which an update would violate a window. The windows have positive tails. Randomizing their heights independently and then leaving them fixed during the run makes the rate estimate summable over all possible centers.

The main difficulty is computing the cost of a nearly saturated window in the restricted ensemble. We transfer the fluctuation into an independent zero-field sample with minus boundary. The local bond expansion used in the transfer is related to two-replica cluster algorithms such as [Machta, Newman and Chayes, Eq. (2.1)](https://www.math.ucla.edu/~lchayes/lchayes_website_folder/old_publications_folder/machta_rex_00.pdf). The proof uses a cut across which only a small fraction of sites are in clusters selected for exchange, and checks that every window remains admissible in the original sample. We apply the [Cerf–Pisztora phase-partition theorem](https://www.numdam.org/item/AIHPB_2001__37_6_643_0.pdf) to the second sample. The temperature hypotheses and the equality of surface tension conventions are addressed in §1 of the manuscript.

## Reproduction and scope of checks

This problem calls for expert review of the written proof. The supplementary [finite checks](check.py) require only the Python standard library. Run from this directory.

~~~sh
python3 -I -B check.py > check.out
diff -u results.txt check.out
~~~

The comparison should be silent. The [saved output](results.txt) covers all spin pairs and admissible internal marks on a six-site patch, the exchange involution and weight ratio including the field and the crossing bonds, and rational checks of the critical-volume and energy identities. All limiting conclusions rely on the analytic proof. See the [work log](log.md).

Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex (GPT-6) and collaborating Codex agents compared problems, developed the argument, reviewed sources, prepared the manuscript and checks, and performed internal audits. No independent human verification is claimed.
