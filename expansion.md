# Expansion below the nucleation threshold

We use the model and notation of [the lower bound](proof.md). This note treats extension (c) of [PC-90687](https://github.com/OpenRSI-Foundation/physics-commons/issues/5330) in each $d\ge3$. Fix $\beta>\beta_c$, a local function $f$ and $0<\lambda<E_* /(d+1)$. Write $\langle\,\cdot\,\rangle_-^{\rm T}$ for joint cumulants in the zero-field minus state. For every integer $k\ge0$ we obtain, at $t=\exp(\lambda/h^{d-1})$,
$$
 \mathbb E f(\sigma^-_t)
  = \sum_{j=0}^k\frac{(\beta h/2)^j}{j!}
      \sum_{x_1,\ldots,x_j\in\mathbb Z^d}
          \langle f,\sigma_{x_1},\ldots,\sigma_{x_j}\rangle_-^{\rm T}
        +O_{k,f}(h^{k+1}).                                      \tag{A1}
$$
The zeroth term is $\mu_-(f)$. All coefficient sums converge absolutely. The coefficient of $h^j$ also equals the $j$th left field derivative of the equilibrium expectation at zero divided by $j!$, matching the form of the two-dimensional result of [Schonmann and Shlosman](https://web.ma.utexas.edu/mp_arc-bin/mpa?yn=97-272) as presented in [Schonmann, Theorem 2(i)](https://ems.press/content/book-chapter-files/27232).

The key is a comparison with a pure minus sample tilted only in a mesoscopic cube. First we control the probability of many long marked connections between two pure copies. Then we transfer such events from the restricted ensemble. In this transfer a **third** sample is used for the exchange, so the first pair's marks in the test region survive on the output pair. Excessive costs on the outer cut give an event of the original kind at a larger scale and higher density. To terminate the iteration we first establish estimates for fixed positive densities.

Write $\Lambda_l=[-l,l]^d\cap\mathbb Z^d$, $n=\lfloor1/h\rfloor$, $N=n^{d-1}$, $\alpha=(d-1)/d$, and
$$
      Z_D(s)=\sum_{x\in D}\frac{s_x+m}{2m},\qquad m=m^*.
$$
Use maximum-norm distances unless otherwise indicated. All constants in exponential bounds are positive and can decrease from line to line. Superpolynomially small means $O(n^{-B})$ for every fixed $B>0$.

## 1. Pure copies and long connections

We use [Duminil-Copin, Goswami and Raoufi](https://arxiv.org/abs/1808.00439), abbreviated DGR, at their inverse temperature $\beta/2$, so the FK-Ising parameter is $1-e^{-\beta}>p_c$. Their Theorem 1.1 gives exponential decay of the pure-state spin covariance. We use also the following estimates.

* The probability that a vertex is in a finite FK cluster reaching distance $l$ is at most $C e^{-cl}$, by DGR (1.10).
* By DGR Proposition 1.5, uniformly over boundary conditions on a cube of radius $4l$, the law of the edges in the concentric cube of radius $l$ is within $C l^d\exp[-c(\log l)^{1+c}]$ in total variation of the infinite FK law there. Indeed use the ordered coupling of free and wired, bounding the probability of any difference by summing their single-edge probability differences. Every other boundary law and the infinite marginal are sandwiched by these two. This estimate also applies conditionally on the edges outside the larger cube by the FK spatial Markov property.
* We use the good-box estimate DGR (3.1), in the form that except with probability $C e^{-cl}$ the FK cube $\Lambda_l$ has a cluster meeting all faces and containing every open path of diameter at least $l$ inside the cube. This holds uniformly over exterior conditions at distance $2l$ from the center. Only paths of diameter at least $l$ are needed.

Color the infinite FK cluster minus and each finite cluster by an independent fair spin. The resulting law is $\mu_-$ by Edwards–Sokal. One can also obtain this construction as the limit of wired cubes colored minus at their boundary, using the first two estimates. Indeed couple the central edge sets as above. A fixed central site whose infinite-volume cluster is finite and contained well inside this region has the identical cluster in both samples. To compare a site in the infinite cluster one can use the ordered coupling with finite wired above infinite, in which the site is also wired in the finite cube. Consequently for spins in $\Lambda_l$ the finite zero-field minus law with boundary pinned on $\partial_{\rm in}\Lambda_{8l}$ agrees with $\mu_-$ up to total variation error smaller than every inverse power of $l$.

For two independent $\mu_-$ samples let $G$ be the disagreement graph of [§2 of the lower bound](proof.md#2-a-disagreement-graph) with independent edge uniforms. Then
$$
                  \Pr_G(x\longleftrightarrow y)
                =\tfrac12\operatorname{Cov}_{\mu_-}(\sigma_x,\sigma_y)
                    \quad(x\ne y).                              \tag{A2}
$$
In a finite box with common minus boundary, conditional on the disagreement set, agreement spins and marks, the orientations of the components are independent fair signs. Take the expectation of the product of the spin differences at $x,y$. To pass to infinite volume first truncate connections at distance $L$ from $x$, then use nonpercolation from §2 of the lower bound to let $L$ increase. In particular a marked path from a specified point to distance $a$ has probability at most $C e^{-ca}$.

Fix a small $\epsilon>0$. We will work with scales $n^\epsilon/2\le l\le n$ and
$$
                a=\lfloor n^\gamma\rfloor,\qquad
                        0<\gamma<\epsilon/(2d^2).
$$
For any marked pair let $M_l$ count the sites of $\Lambda_l$ with marked connections to distance at least $a$ from themselves. Paths can be tested locally up to the first such distance.

**Pure estimates.** For all large $n$, on the indicated scales,
$$
 \begin{split}
 \Pr_G(M_l\ge u)&\le e^{-c u^\alpha}
                       &&(n^\epsilon/10\le u\le\#\Lambda_l),\\
 \mu_-( Z_{\Lambda_l}\ge\theta l^d)&\le e^{-c_\theta l^{d-1}}
                       &&(\text{each fixed }\theta>0).             \tag{A3}
 \end{split}
$$

### 1.1. Large finite FK clusters

We first bound the number of sites in $\Lambda_l$ within distance $a$ of a finite FK cluster of diameter at least $a$. The probability that this count is at least $u$, in the range of (A3) or with the lower endpoint multiplied by any fixed positive constant, is at most $e^{-c u^\alpha}$.

Tile the lattice by cells of a fixed large integer side $b$ indexed by $\mathbb Z^d$. Call a cell good if for every site $x$ of the cell the cube $\Lambda_b(x)$ has the good-box property above. For any prescribed $j$ distinct cells, the probability they are all bad is bounded by
$$
                    (C b^d e^{-cb})^{j/C_d}.
$$
Indeed select a separated subfamily by residue classes so that the doubled boxes of one cell avoid the tests for all other selected cells. Use successive conditioning, the union bound and DGR (3.1). Good cubes at neighboring centers have their spanning clusters connected. A path spanning one cube in the direction of the shift contains a subpath in the overlap of diameter at least $2b-1$. Hence a finite cluster of diameter at least $a>4b$ can visit no cell of an infinite nearest-neighbor component of good cells. At any visited vertex the path to distance $b$ belongs to the spanning cluster if its cell is good.

Collect the cells of all such finite clusters meeting $\Lambda_{l+a}$. Add all good-cell components meeting this collection, which are finite by the preceding observation. The resulting finite set has a bad endpoint on every edge of its boundary in the cell lattice. For each nearest-neighbor component fill all finite complementary components and retain its external edge boundary. These boundaries are subsets of the original boundary, with distinct edges for different components. Each bounds a finite connected set with connected complement.

We spell out the counting. A boundary of $j$ edges as above is connected in the adjacency where two edges share a unit square. Otherwise the edges of a single adjacency component have even parity on every unit square and hence on every closed walk, by commuting coordinate steps and canceling backtracks. Their parity along paths from a fixed point would define a binary function constant on each of the two connected sides of the boundary, contradicting that only a proper nonempty subset of the boundary edges changes its value. Thus there are at most $C_d^j$ such boundaries containing a given edge, by a doubled tree traversal. Their filled sets have volume at most $C_d j^{1/\alpha}$ by the lattice isoperimetric inequality (or apply ordinary isoperimetry to the union of unit cubes). Their diameters are at most $C_d j$ since every occupied coordinate layer has a boundary edge in a transverse direction. In particular $j\ge c_b a$ since each component contains a collected cluster. Each has a point within $C_d(l+a+1)$ of zero in cell coordinates, so a first boundary edge has at most $C_d(l+a+j+1)^d$ choices.

Write $J$ for the total boundary size. Since each boundary edge has a bad endpoint and a cell has at most $2d$ incident edges, any specified family of distinct boundary edges has probability at most $2^J(C b^d e^{-cb})^{J/(2d C_d)}$ of satisfying this requirement. Counting ordered compositions of $J$, boundary shapes and first edges costs at most $C_d^J e^{o(J)}$, uniformly since each $j\ge c_b a$ and $\log n=o(a)$. Take $b$ large once and then $n$ sufficiently large. Thus the probability of a family of total size at least $J$ is at most $C e^{-cJ}$.

The count including the $a$-neighborhood is at most
$$
                         C_b (J^{1/\alpha}+a^d J).
$$
Indeed the covered cells are in the filled sets, and a point outside them in the neighborhood must be near a boundary edge. Since $a^d=o(u^{1/d})$ on the stated range, a count at least $u$ forces $J\ge c_b u^\alpha$. This proves the claimed bound.

### 1.2. Local tests

In the FK coloring temporarily color all clusters of diameter at least $a$ minus. This approximation is local. For a queried site explore to distance $a$, coloring minus if the cluster reaches that distance, and otherwise use the exact diameter of the explored cluster. Give smaller clusters independent fair signs, for instance by an independent site coin at the lexicographically first site. Use the same coins for the original coloring. A marked connection test to distance $a$ changes only within the neighborhoods bounded in §1.1, for one of the two copies. Its approximated version uses spins, FK edges and independent randomizations within distance $2a+1$. Its probability under the pure pair is at most $C e^{-ca}$ by (A2) and DGR (1.10), using a union bound over the tested sites.

For centers separated by $30a$, any specified $j$ approximated tests are simultaneously positive with probability at most $q_n^j$, where $q_n$ is smaller than every inverse power of $n$. Indeed the uniform conditional FK comparison at radii $3a,12a$ applies to both copies and the local randomizations are independent in disjoint neighborhoods. If at least $u/2$ tests are positive, there is a separated subset of at least $c u/a^d$ centers. Counting their positions costs at most $(C n^d)^j$ for $j$ such centers. Since $u/a^d\gg u^\alpha$, this proves the first estimate in (A3) together with §1.1.

For the spin sum, (1.10) gives mean of the approximated spin equal to $-m+o(1)$, and the same holds conditionally on the far exterior of its comparison box by the FK comparison. Split $\Lambda_l$ into residue classes of spacing $30a$. Within a class, bounded differences from the successive conditional means satisfy the bounded-increment martingale inequality. A fixed positive deviation of the average in any class costs at most $C a^d e^{-c_\theta(l/a)^d}$ after summing over the classes. The probability of a fixed positive fraction of changed sites is bounded by §1.1. This gives the second estimate of (A3).

## 2. Fixed-density estimates for the restricted ensemble

Use the torus, randomized thresholds and measures $\pi_u$ of [§7 of the lower bound](proof.md#7-from-stationary-exit-rates-to-local-relaxation). Denote the law averaged over the thresholds by $\bar\pi$. We write $u_j$ when referring to a particular threshold, reserving $u$ without subscript below for a count threshold. All stated local estimates hold around any given site, uniformly in its position relative to the cells. The cap parameter $R$ will be taken sufficiently large but fixed.

We record two direct consequences of the lower proof.

1. For any fixed $\eta>0$, any given complete cell $C_i$ satisfies
$$
                  \bar\pi\big(z_i(\sigma)\ge\eta\big)
                                       \le e^{-c_\eta N}.          \tag{A4}
$$
This holds for all sufficiently large $R$ depending on $\eta$. In fact it holds with thresholds frozen. Recenter at $i$ and use this event in place of $H$ in §§4–6 of the lower bound. On this event at least $\eta-\delta$ in central charge is removed, with $\delta=R^{-d-2}$, so the proof of simultaneous admissibility is unchanged. The first lower bound in (11) becomes $\eta-o(1)$ since the whole cell is exchanged, while upper bounds still use $V+1/R$. Thus the positive coefficient in §6 multiplies $\eta$ instead of $V-\epsilon_R$, yielding (A4). If the event is impossible the estimate is immediate.
2. There is a fixed $c_0>0$, which can be made smaller as needed, such that for any prescribed cube $D$ of radius at most $4c_0 n$, with probability at least $1-e^{-cN}$ under the joint law of thresholds and spins, **every** filling of $D$ is admissible. Indeed for each $j$ and all fixed threshold vectors we have
$$
                        \pi_u(W_j\ge V/2)\le e^{-cN}.
$$
To obtain this without choosing $\eta$ depending on $R$, apply the very same proof of (A4) directly to $W_j\ge V/2$, using central charge at least $V/2-\epsilon_R$ and the corresponding first lower bound in (11). Here $\epsilon_R$ is the summable tail in §5 of the lower bound. Changing the cube can increase $W_j$ by at most
$$
                  L_j=\frac1{mn^d}\sum_{x\in D}w(j,i(x)),
$$
where $i(x)$ is the cell of $x$. We have $\max_j L_j\le V/4$ if $c_0$ is small enough, and $\sum_j L_j\le C_R$. Freeze the other thresholds. With $1/R<V/4$, the law at any value of $u_j$ is bounded above by twice that at $u_j=V+1/R$, by the last tail bound and conditioning. For each configuration the interval of $u_j$ with $u_j-L_j\le W_j\le u_j$ has length at most $L_j$ and requires $W_j\ge V/2$. Integrating and summing gives the assertion.

Call the second event safety in $D$. It depends only on the thresholds and the exterior spins. Given these variables on the safe event the entire interior has its ordinary field-$h$ Gibbs distribution. In particular any comparison by a local change inside $D$ that starts on this event may use the usual Gibbs weight ratios. The probability of failure of safety need be paid only once per comparison.

### 2.1. Propagation to smaller cubes

For any fixed sufficiently small $\theta>0$, for suitable $c_0>0$ and all sufficiently large $R$,
$$
        \bar\pi\{Z_{\Lambda_l}\ge\theta l^d\}\le e^{-c_\theta l^{d-1}},
           \qquad n^\epsilon/2\le l\le4c_0n.                     \tag{A5}
$$
First take $c_0 n\le l\le4c_0n$ for any small fixed $c_0$. With probability at least $1-e^{-cN}$ each axis-parallel subbox of an intersected cell has excess at least $-\eta n^d$, for any fixed $\eta>0$. This follows from the volume-order residual argument (9) in the lower bound, using the $e^{O_R(N)}$ comparison before (9) without further conditioning. More explicitly, on a fixed grid of positive-volume subboxes we can discard all fixed deviations in any finite list of the identities at cost $e^{-c' n^d}$. A negative excess bounded away from zero in units of $n^d$ would yield a limiting translation-invariant Gibbs state of mean less than $-m$ by compactness, so is excluded by a finite list with fixed positive tolerances. Approximate arbitrary subboxes by a sufficiently fine fixed grid. By (A4) the complete cells also have excess below $\eta n^d$ except with probability $e^{-cN}$. Decomposing each omitted part into boundedly many subboxes proves (A5) for these radii on choosing $\eta$ small in terms of $\theta,c_0$, and $R$ large thereafter.

For smaller $l$ write $H_l=\{Z_{\Lambda_l}\ge\theta l^d\}$. It suffices to show
$$
       \bar\pi(H_l\setminus H_{4l})\le e^{-c_\theta l^{d-1}}
                 \qquad (n^\epsilon/2\le l<c_0 n),                \tag{A6}
$$
and sum over increasing radii by factors of four. We give the proof with explicit dependence of the choices on $\theta$. Suppose (A6) fails, and pass to a sequence on which this event has probability $e^{-o(l^{d-1})}$. Impose safety in $\Lambda_{4l}$ and condition on the resulting event, retaining probability $e^{-o(l^{d-1})}$. Draw $\sigma$ from this conditioned law and independently draw $\eta'$ from the zero-field law on $\Lambda_{4l}$ with inner boundary fixed minus.

Upon rescaling by $l$, the estimates (7) of the lower bound apply in $(-4,4)^d$. Indeed before the rare conditioning, and given the safe exterior, the law in the cube is ordinary Gibbs. The field and boundary comparison to the ordinary zero-field minus law with exterior fixed minus costs at most $e^{O(l^{d-1})}$ since $hl$ is bounded. Thus all fixed local residuals still concentrate at volume order, as before. In particular, with probability tending to one the first sample has $Z\ge-o(l^d)$ on every rectangular subbox, and the second has $Z=o(l^d)$ there in absolute value. The local law of the first sample as viewed from a uniform point of $\Lambda_{4l}$ is subsequentially a mixture of pure states with plus fraction at most $C_d\theta$, since $H_{4l}$ fails. The joint local law is the product with the pure minus state in the second coordinate.

Mark disagreements. By §2 of the lower bound, for a sufficiently large **fixed** distance $a_0=a_0(\theta)$ the expected number of sites connected to distance $a_0$ inside the cube is at most $C_d\theta l^d$. Use the exchange of §5 of the lower bound at an integer radius between $2l$ and $3l$, with buffer $a_0$. By averaging there is a fixed radius at which, with probability at least $1/2$, the subbox estimates hold and the number of selected cut sites is at most $C_d'\theta l^{d-1}$. Marks outside that cut can be forgotten. The exchange is allowed by safety and transfers at least $(\theta-o(1))l^d$ excess to the minus sample. The log ratio of input to output weights is at most
$$
                         C(\theta+c_0)l^{d-1},
$$
where the first term is from the crossing bonds and the second bounds the field change by $C h l^d$. The constant is independent of $\theta,c_0,R$. The probability that the second sample has the transferred excess is at most $\exp[-F(\theta/2)^\alpha l^{d-1}+o(l^{d-1})]$ by (2) of the lower bound. Summing the injective comparison in the original joint measure, as in (13) there, contradicts the assumed probability if first $\theta$ is small enough and then $c_0$ is small enough. This proves (A6) and (A5). The safety estimate and the initial-scale application of (A4) allow $R$ to be fixed last.

### 2.2. A fixed positive density of marked connections

Use now the graph between $\sigma$ at $\bar\pi$ and an independent $\eta$ at $\mu_-$, with the torus lifted locally. For any fixed $\xi>0$, after the preceding choices with sufficiently small $\theta$ and $R$ sufficiently large,
$$
      \Pr(M_l\ge\xi l^d)\le e^{-c_\xi l^{d-1}}
                 \qquad(n^\epsilon/2\le l\le c_0n).              \tag{A7}
$$
Indeed, a contrary sequence with exceptional probability $e^{-o(l^{d-1})}$ can be restricted to safety and both spin excesses at most $\theta l^d$ by (A3) and (A5). Empirical pair laws from such events limit to Gibbs laws for two uncoupled zero-field copies. To see this use (9) in the lower bound with cylinder tests involving both copies, resampling one spin at a time. Given both exteriors and safety, the laws before the rare conditioning are independent Gibbs laws, and removing the first field costs $e^{O(l^{d-1})}$. The volume-order bounds still apply, also for the difference between any fixed local mark statistic and its conditional mean using independent edge uniforms. Thus one may choose exceptional realizations with all empirical identities valid in the limit, then use compactness, as in the proof of (7).

Each such pair Gibbs law dominates $\mu_-\otimes\mu_-$ by comparison in finite cubes. Each mean exceeds $-m$ by at most $C\theta$, so by the monotone coupling the probability of any spin discrepancy on a fixed set of $j$ sites is at most $Cj\theta$. Choose first a fixed distance $a_1$ with pure connection probability below $\xi/(4\cdot3^d)$ and then $\theta$ sufficiently small for this estimate on $\Lambda_{a_1}$. Testing connection to $a_1$ with the same uniforms now contradicts the claimed density of connections to $a\ge a_1$. This proves (A7).

## 3. Sparse connections and a third sample

Take $\epsilon=1/(10d)$, $r=\lceil n^\epsilon\rceil$ and $a$ as in §1. Let $P(l,u)$ denote the probability of $M_l\ge u$ for the pair $\sigma,\eta$ of §2.2. We show that
$$
                         P(r,r/2)\le e^{-c r^\alpha}.              \tag{A8}
$$

For $r\le l\le4r^2$, $r/2\le u\le\#\Lambda_l$, and a fixed $A>1$, we claim
$$
 P(l,u)\le P(4l,Au)+e^{-c_0' N}
       +C l\exp\{C A u/l+C h l^d-c u^\alpha\}.                    \tag{A9}
$$
The last $c$ is the constant in the pure estimate (A3). The constant $C$ is independent of the density cutoff in (A7). The safety estimate is valid here since $4r^2=o(n)$.

To prove this, draw independently a third sample $\zeta$ with law $\mu_-$. Keep the edge uniforms used to mark the original pair $\sigma,\eta$ unchanged. They are auxiliary independent variables. With **separate** uniforms mark disagreements between $\sigma,\zeta$. Unless the first term on the right of (A9) occurs for this latter graph, fewer than $Au$ sites in $\Lambda_{4l}$ connect to distance $a$ there. For some integer radius $2l\le j\le3l$ at most $Au/l$ of these sites are on the inner vertex boundary of $\Lambda_j$. Retain the second graph's marks internal to $\Lambda_j$. Select all its disagreement components meeting $\Lambda_{j-a}$ including isolates. At most $Au/l$ selected sites are on the cut. For each fixed $j$ this last test uses only retained marks. We can bound the original probability by summing these tests over all possible $j$, along with the first term and the probability of failure of safety in $\Lambda_{4l}$.

On each of these events exchange $\sigma$ and $\zeta$ at the selected sites, with the original pair's uniforms and $\eta$ untouched. As in (12) in the lower bound this is injective, and the log weight cost is at most $C Au/l+C h l^d$. Safety allows all changes of the first sample, and the conditional law of $\zeta$ given its exterior uses zero field. The fully exchanged core contains $\Lambda_{l+a}$. Therefore if the input $\sigma,\eta$ had $M_l\ge u$, the output third sample paired with $\eta$ has this property with the **original** uniforms. Sum out the retained marks of the exchange and drop all constraints on the output first sample. The probability remaining is bounded by the pure-pair estimate (A3). This proves (A9).

Set $A=4^{2d}$. Fix $\xi>0$ so small that $C A \xi^{1/d}<c/2$ in (A9) and $\xi<1/A$, and make the choices of §2 for this $\xi$. Starting at $(r,r/2)$, replace $(l,u)$ by $(4l,Au)$ until $u/l^d\ge\xi$. The density multiplies by $4^d$ at each step, so the final radius is at most $4r^2$ and the threshold does not exceed $\#\Lambda_l$. Before stopping we have
$$
                 C A u/l=C A (u/l^d)^{1/d}u^\alpha
                               \le(c/2)u^\alpha,\qquad
                 h l^d=o(1).
$$
The stopping probability is bounded by (A7). Summing (A9) over $O(\log n)$ steps now proves (A8).

## 4. Local comparison from both sides

Let $\nu_{r,h}$ be the infinite minus state tilted by the field in $\Lambda_r$ only,
$$
     \nu_{r,h}(ds)=
       \frac{\exp[(\beta h/2)\sum_{x\in\Lambda_r}s_x]}
            {\mu_-(\exp[(\beta h/2)\sum_{x\in\Lambda_r}\sigma_x])}
                       \,\mu_-(ds).
$$
Its density is bounded by $e^{C h r^d}=1+o(1)$. For every fixed support $S$,
$$
       \big\|\bar\pi|_S-\nu_{r,h}|_S\big\|_{\rm TV}
                                         \le e^{-c r^\alpha}.      \tag{A10}
$$
To see this take independent samples and mark disagreements within $\Lambda_r$. By (A8) and the density bound, the chance of any marked component meeting both $S$ and the inner vertex boundary of $\Lambda_r$ is at most $2e^{-c r^\alpha}$. Such a component would have at least $r/2$ vertices, each connecting to distance $a$, since $S$ is fixed. Exclude also failure of safety in $\Lambda_r$. On the remainder exchange all disagreement components meeting $S$, including isolates. This event is invariant and the exchange preserves the weight exactly. The fields inside agree and no changed site touches the outside. This proves (A10).

For increasing local $f$, the true dynamics satisfies
$$
                  \mathbb E f(\sigma^-_t)
                          \le \nu_{r,h}(f)+O_{B,f}(n^{-B})         \tag{A11}
$$
for every $B>0$. Indeed use the comparison with the stationary restricted process from §7 of the lower bound on the same torus, choosing $R$ large enough also for (15) there. The expected number of rejected rings is exponentially small in $N$ since the exponent $c$ in (15) exceeds $(d+1)\lambda$. The periodic coupling error on a fixed support is exponentially small in $t$. The stationary sample averaged over the thresholds has law $\bar\pi$, so (A10) applies.

For a matching lower estimate evolve a finite cube $\Lambda_{8r}$ with inner boundary fixed minus and field $h$ only in $\Lambda_r$, zero elsewhere, from all minus. Attractiveness makes its expectation of $f$ a lower bound. It has equilibrated by $t$ up to an error smaller than any inverse power of $n$. For example, in each unit time interval the probability of exactly one ring at each free site with uniform below the minimum probability of resampling minus is at least $e^{-C r^d}$. This couples every initial condition to the same all-minus output. The stationary marginal on $\Lambda_r$ is the zero-field finite minus marginal tilted exactly as above. By the finite-volume comparison in §1 its total variation distance from the infinite minus marginal before tilting is superpolynomially small in $r$. The bounded tilt keeps this property. Thus
$$
                  \mathbb E f(\sigma^-_t)
                          =\nu_{r,h}(f)+O_{B,f}(n^{-B})             \tag{A12}
$$
for every $B>0$. The conclusion extends by linearity to every local $f$, since the indicators of all spins plus on each subset of a finite support form a basis.

## 5. Coefficients

For every fixed $j\ge1$ the joint cumulant in (A1) is exponentially small in the largest distance of the $j$ sites from the fixed support, with constants allowed to depend on $j,f$. We prove this uniformly also for finite cubes pinned minus at any field $v\le0$.

Indeed their two-spin covariance is bounded above by the infinite pure zero-field covariance. Reverse all spins and start in a larger box with plus boundary at zero field. Increase the field on the smaller box to $-v$ and force its boundary plus by sending the field there to infinity. The covariance of two spins cannot increase under this operation by the [Griffiths–Hurst–Sherman inequality, e.g. Theorem 3.6 here](https://arxiv.org/abs/1205.6610), since the derivative with respect to each added field is a nonnegative multiple of a third cumulant. Then exhaust with the larger box. Exponential decay follows from DGR Theorem 1.1.

This gives exponentially small covariance across a gap between two groups of boundedly many sites, for all bounded functions on the groups. Indeed for any such function $g$ on a set $I$, the linear function $L_g=\|g\|_\infty\sum_{x\in I}\sigma_x$ makes both $L_g\pm g$ increasing. Apply positive association to $L_g\pm g$ and $L_w\pm w$ for the two functions, adding the two equal-sign or the two opposite-sign inequalities. This bounds the absolute covariance by that of $L_g,L_w$.

If the largest distance is $L$, there is a gap of at least $L/j$ between successive distances in the list starting with zero. This splits the variables into two nonempty groups at least that far apart. In the finite moment formula for the joint cumulant, replace each moment by the product of its two group moments. The error is exponentially small, and the resulting cumulant vanishes because it is the mixed derivative of the logarithm of a factorized moment generating function. This proves the claim and absolute summability, with exponentially small tails beyond $\Lambda_r$.

In a finite cube with minus boundary the $j$th derivative of the expectation of $f$ in the uniform field $v$ is $(\beta/2)^j$ times the cumulant with $j$ copies of the spin sum over the free sites, by adjoining a source for $f$ in the logarithm of the normalizer. On each compact field interval ending at zero the preceding bounds give uniform bounds on every such derivative. The derivatives converge pointwise by local convergence and uniform summability, and uniformly by the next derivative bound. Thus the equilibrium expectation with the minus choice at zero is smooth up to zero from the left, with the derivatives stated in (A1).

For a scalar $v$ replace $h$ in the tilt by $v$ at fixed $r$. The $j$th derivative of the resulting expectation is $(\beta/2)^j$ times the cumulant with $j$ copies of the spin sum, in the tilted state. By the finite moment formula the derivative is bounded by $C_{j,f}r^{dj}$ uniformly for real $v$. Taylor expand through order $J-1$, with $J>k+1$ sufficiently large that $J(1-d\epsilon)>k+1$. The remainder is $O((h r^d)^J)=O(h^{k+1})$. At zero tilt the coefficients through that fixed order are bounded uniformly by the preceding summability, and the sums through order $k$ can be extended to the full lattice at superpolynomially small cost. Combining with (A12) proves (A1).
