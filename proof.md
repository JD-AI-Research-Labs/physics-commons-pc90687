# A sharp lower bound on the relaxation time in a vanishing field

We consider [PC-90687](https://github.com/OpenRSI-Foundation/physics-commons/issues/5330) in dimension $d\ge3$. At inverse temperature $\beta$, the log Gibbs weight has terms $(\beta/2)\sigma_x\sigma_y$ for each unordered nearest-neighbor bond and $(\beta h/2)\sigma_x$ for each site. Sites are resampled from their conditional distributions at independent rate-one clocks. The initial state is all minus.

**Theorem.** Fix any $\beta>\beta_c$. Write $m=m^*>0$ for the spontaneous magnetization and $F$ for the anisotropic perimeter of the unit-volume Wulff crystal, with the factor $\beta$ included in the surface tension as in the question. Put
$$
 b_*=\frac{(d-1)F}{d\beta m},\qquad V=b_*^d,\qquad
 E_* = F V^{(d-1)/d}-\beta m V.
$$
For $t=t(h)\to\infty$ with
$$
           \limsup_{h\downarrow0} h^{d-1}\log t < E_* /(d+1),
$$
the infinite-volume law at time $t$ converges locally to the zero-field minus state $\mu_-$. In particular in dimension three the threshold in this lower bound is $F^3/(27\beta^2m^2)$.

We bound the rate of exit from a restricted, reversible finite-volume system. The restriction caps local amounts of plus phase. To estimate the probability of a near exit, we use a local comparison that preserves all the caps at once. The main step exchanges a region with a second sample drawn at zero field. We exchange whole clusters of a bond process on the disagreements of the samples. In the background minus phase these clusters do not percolate. This lets us find a cut with negligible surface cost. The second sample then pays the Wulff cost of all the plus phase transferred to it.

## 1. Equilibrium inputs and normalization

We use the following results for nearest-neighbor Ising at zero field.

* For $\beta>\beta_c$ the translation-invariant Gibbs states are mixtures of $\mu_+$ and $\mu_-$. See [Bodineau, Theorem 2.1 and §2.3](https://arxiv.org/abs/math/0409079), including equality of the free and wired FK percolation densities. The two pure states are mixing. For example, the minus state is the minimal Gibbs state by attractiveness, hence extremal and tail trivial. To see the last step, conditioning on a tail event of probability in $(0,1)$ would decompose it into Gibbs states, which must each have the same probabilities of increasing cylinder events by minimality. Tail triviality gives mixing by conditioning local functions on the outside of growing boxes. Stochastic comparisons here follow by the common uniform coupling of single-site heat-bath updates in finite volumes, followed by limits.
* In a fixed open cube $B=(-a,a)^d$ with $a$ a positive integer, let $\nu_n$ be the zero-field Ising law on $[-an,an]^d\cap\mathbb Z^d$ with its inner vertex boundary fixed minus. Use coordinates divided by $n$. Define the signed excess of spins $s$ on any rescaled region $C$ by
$$
            z_n(s,C)=n^{-d}\sum_{x/n\in C}\frac{s_x+m}{2m}.
                                                                  \tag{1}
$$
For a fixed finite collection of subboxes in $B$ (faces at the boundary are allowed), the vector of excesses under $\nu_n$ satisfies the large deviation upper bound at speed $n^{d-1}$ with good rate
$$
 \inf\{\mathcal F(P):\ P\subset B,\quad |P\cap C|=z_C
                                 \text{ for every indicated }C\}. \tag{2}
$$
Here $|\,\cdot\,|$ denotes volume, $P$ is the plus region, and $\mathcal F$ is anisotropic perimeter on the whole space with tension $\tau$. It includes the cost at $\partial B$, and is infinite for sets of infinite perimeter.

For clarity, (2) follows from [Cerf and Pisztora, 2001, Theorems 1.1 and 1.3, Corollary 1.9](https://www.numdam.org/item/AIHPB_2001__37_6_643_0.pdf). Their Potts bond cost for unlike spins is one, with FK probability $1-e^{-\beta}$, exactly our convention. The slab hypothesis for $q=2$ holds in every $d\ge3$ by the slab theorem of Bodineau, also proved in [Severo, Theorem 1.1](https://arxiv.org/abs/2312.06831). Equality of the two percolation densities is given above. The FK density is $m$ by coloring the wired cluster plus and the others independently. The whole boundary is assigned one color, minus. Their discretization gives the cube and boundary just specified. The minimum rate is zero and their surface functional counts internal interfaces once and charges the plus trace at the boundary once. Their Corollary 1.9 identifies the tension with the spin partition-function definition.

Indeed take their local averaging length $\lceil(\log n)^2\rceil$ for large $n$. By Theorem 1.1 the smoothed spin density is within arbitrarily small integrated error of $+m$ in the plus phase and $-m$ in the minus phase, with the tie region negligible, except with superexponentially small probability at this speed. Smoothing changes integrals on each subbox by $o(1)$ deterministically by the volume of the face strips. Thus the raw excesses are exponentially equivalent to the corresponding volumes of the empirical plus region. The volume maps are continuous in the phase-partition metric, proving (2) by Theorem 1.3. In particular these excesses tend to zero in probability, since only the empty plus region has zero cost. We also use the Wulff inequality
$\mathcal F(P)\ge F|P|^{(d-1)/d}$, in the normalization of [Bodineau, Graham and Wouts, §§3.3–4.2](https://arxiv.org/abs/1109.0449).

## 2. A disagreement graph

Take two spin configurations $\sigma,\eta$ at the same inverse temperature. Write $D=\{x:\sigma_x\ne\eta_x\}$. On an edge internal to $D$ the joint interaction factor is
$$
 e^{\beta\sigma_x\sigma_y}
       = e^{-\beta}\big[1+(e^{2\beta}-1)\mathbf1_{\sigma_x=\sigma_y}\big].
                                                                  \tag{3}
$$
Mark that edge open if the second term is chosen. Conditional on the spins, use independent markings of probability $1-e^{-2\beta}$ on eligible edges (both ends in $D$ and equal first spins), all others closed. One can expand only a specified set of edges. For edges with just one end in $D$ the joint interaction factor is one.

**Lemma.** For independent $\mu_-$ samples with this marking on all edges there is almost surely no infinite open cluster.

**Proof.** The bond marginal is translation invariant and has the finite-energy property. We detail this because the eligibility constraint is spin dependent. First work in a finite box with both boundaries minus. Sum over orientations $\sigma_x$ at sites in $D$. Given $D$, the spins off $D$ and the open edges, each component on $D$ (including isolates) has two choices. Up to normalization the weight is
$$
 2^{k(D,\omega)}(e^{2\beta}-1)^{|\omega|}
 e^{-\beta |E(D)|}
 \prod_{\{x,y\}\subset D^c,\ x\sim y} e^{\beta\sigma_x\sigma_y},
$$
where $\omega\subset E(D)$ is the open set, $E(D)$ consists of all edges internal to $D$, and $k(D,\omega)$ counts components in $(D,\omega)$. For any fixed bulk edge, force it open by adding any missing endpoints to $D$, discarding their agreement spins, and adding the edge. The weight ratio is bounded below by a positive constant depending only on $d,\beta$. Indeed only boundedly many interaction factors and at most two added vertices and one merger affect the component count and weight. There are boundedly many preimages, and all other edge marks are unchanged. Closing the edge is also possible with a uniform lower bound by deleting just that edge. Thus, conditional on the other marks, both probabilities are bounded away from zero. The same inequalities pass to the limit first against cylinder events and then against the entire remaining edge sigma field.

By the Burton–Keane theorem, as stated in [Grimmett, Theorem 2](https://arxiv.org/abs/math/0504292), there is at most one infinite component. The pair of samples with independent edge uniforms is mixing, hence ergodic. A unique infinite component would have a common first spin. Its two possible orientations are interchanged by swapping replicas, with the edge marks unchanged. The two orientation events are translation invariant and disjoint, so by symmetry and ergodicity both have probability zero. This proves the lemma.

## 3. The restricted ensemble

Take $n=\lfloor1/h\rfloor$ so $hn\to1$. Use periodic boxes of side $nM$, where the integer $M$ tends to infinity. Partition into $M^d$ cells of $n^d$ sites each. In rescaled coordinates they are unit cubes $C_i=i+[0,1)^d$ indexed by the cell torus. Let $R$ be a large fixed integer, $\delta=R^{-d-2}$ and set
$$
 q_i(s)=(z_n(s,C_i)-\delta)_+,\qquad
 w(j,i)=\exp[-(\operatorname{dist}_\infty(j,i)-R)_+],\qquad
 W_j(s)=\sum_i w(j,i)q_i(s),                                    \tag{4}
$$
using periodic distance. Let $A$ be the event $W_j\le V$ at every center $j$. Denote by $\pi$ the Gibbs measure on this torus at field $h$ conditioned on $A$. It is well defined since all minus is allowed. Under $A$ the mean spin over the entire torus is at most
$$
                    -m+2m\left(\delta+\frac{V}{(2R+1)^d}\right). \tag{5}
$$
Indeed $z_n(s,C_i)\le q_i+\delta$ and summing the caps counts each charge with total coefficient at least $(2R+1)^d$ for large $M$.

One spin update changes each $W_j$ by at most $1/(mn^d)$. Our main estimate is
$$
 \limsup_{R\to\infty}\ \limsup_{h\downarrow0}
 \frac1{n^{d-1}}\log\pi\{W_0\ge V-1/(mn^d)\}\ \le -E_*            \tag{6}
$$
for any such sequence of tori. In (6) and its proof we take $n\to\infty$ at fixed $R$ first. The positive tails of $w$ matter even though their contribution from beyond radius $2R$ is negligible. For any two cells within $5R$ of zero the ratio of their weights at **every** center lies between $e^{-10R}$ and $e^{10R}$ by the triangle inequality.

Write $H$ for the event in (6). In proving the inner limit it suffices to treat subsequences on which $\pi(H)\ge e^{-C_R n^{d-1}}$ for some finite constant $C_R$, since otherwise the upper bound is automatic. Set
$$
        Q=\pi(\,\cdot\,|H),\qquad B=(-5R,5R)^d,
        \qquad \mathcal I=\{-5R,\ldots,5R-1\}^d.
$$
Use a lift of the torus in this region and let $\nu_n$ be as in §1 for this $B$. Half-open face conventions change the quantities in (1) by $O_R(1/n)$. All restrictions below to the cells of $\mathcal I$ refer to the half-open cubes in (4).

## 4. Local equilibrium near the cap

We need two consequences of conditioning on $H$. First, **uniformly** over axis-parallel subboxes $C$ in the union of the cells of $\mathcal I$,
$$
 z_n(\sigma,C)\ge-o(1)\quad\text{under }Q,\qquad
 |z_n(\eta,C)|\le o(1)\quad\text{under }\nu_n                      \tag{7}
$$
with probability tending to one. Second, if the origin is sampled uniformly in those cells, every subsequential local limit of $\sigma$ under $Q$ is a mixture $(1-p)\mu_-+p\mu_+$ with
$$
                          p\,|B|\le 5^d V+|B|\delta .             \tag{8}
$$

To prove this, fix the exterior of the block of complete cells $\mathcal I$ under $\pi$. Every filling with $q_i=0$ throughout the block is admissible, since such a replacement can only decrease each window. Under the zero-field measure with ordinary fixed minus exterior on this block the probability of such a filling tends to one. For example, the finite minus law is stochastically below the infinite minus state by conditioning on the exterior, and the latter obeys the ergodic theorem on each growing cell. Comparing field energies and boundary interactions costs $O_R(n^{d-1})$ in log weight, uniformly in the exterior spins. Hence the block marginal of $\pi$ is bounded above by $e^{O_R(n^{d-1})}$ times this ordinary zero-field minus law. Conditioning further on $H$ retains the same form of bound by the choice of subsequence.

Here is a local way to use this comparison. For any bounded cylinder function $g$ independent of the spin at zero, average the translates of
$$
 g(\sigma)\left[\sigma_0-\tanh\left(\frac{\beta}{2}
                                      \sum_{y\sim0}\sigma_y\right)\right]
                                                                  \tag{9}
$$
over sites in any fixed positive-volume subbox (in rescaled coordinates), ignoring a fixed-width boundary strip to stay inside the block. Under the ordinary zero-field measure, the probability of a fixed positive deviation in absolute value is at most $C e^{-c n^d}$. Indeed split the sites into finitely many residue classes at spacing larger than twice the dependence radius plus two. Conditional on the complement of a class, the terms of that class are independent, centered and bounded. Apply the bounded-variable exponential inequality and sum over classes. This concentration therefore also holds under $Q$.

The empirical distribution of local spin configurations in the subbox is asymptotically translation invariant by its vanishing boundary-to-volume ratio. Every subsequential distributional limit of the random empirical measures is supported on zero-field Gibbs states. Indeed the configuration space is compact, and (9) vanishes in the limit simultaneously for the countable family of cylinder indicators away from zero. By invariance the same holds at every site. These one-site conditional laws determine the finite-volume Gibbs conditionals by their strictly positive flip ratios. Thus the limits are supported on the mixtures in §1. In particular every limiting magnetization is at least $-m$. This proves the first assertion of (7) for each fixed subbox. The second follows from (2). Both are uniform by approximating the faces by a fixed fine grid, using boundedness of the spin density, then refining the grid. In particular we may take deterministic errors tending to zero with probability tending to one.

For the whole block, taking expectations gives the stated local mixture. Partition its $10R$ cells per side into groups of side $2R$. On each group the total charge is at most $V$ because it fits in a window of unit weights. Thus
$\sum_{i\in\mathcal I}z_n(\sigma,C_i)\le5^d V+|B|\delta$.
The expected left side tends to $p|B|$ in a subsequential local limit. This proves (8).

## 5. Finding a cut and exchanging clusters

Sample $\sigma\sim Q$ and independently $\eta\sim\nu_n$. Deep inside $B$ the local laws of $\eta$ approach $\mu_-$ uniformly as distance from the boundary diverges, by monotonicity between a growing box with minus boundary and the infinite minus state. Therefore the pair as viewed from a uniform site of the block has subsequential local limits
$$
             ((1-p)\mu_-+p\mu_+)\otimes\mu_-
$$
with (8). Mark disagreement edges within the block by (3). For fixed integer $a\ge1$ call a site long if it connects by these edges to distance at least $a$ in maximum norm. Let $N_a$ count long sites. By §2, the corresponding probability $\rho_a$ under two independent minus states tends to zero as $a\to\infty$. Since the event is local for fixed $a$, (8) gives
$$
 \limsup_{n\to\infty} n^{-d}\mathbb E N_a
                   \le 5^d V+|B|\delta+|B|\rho_a .
$$
Choose $a=a(R)$ large enough that $|B|\rho_a\le1$. With probability at least $3/4$ for large $n$, $N_a\le C n^d$ for a constant independent of $R$ (here and below constants may depend on $d,\beta$). Intersect with (7). Among the integer radii $3Rn\le r\le4Rn$ there is then one with at most $C n^{d-1}/R$ long sites on the boundary of
$K_r=[-r,r]^d\cap\mathbb Z^d$, by disjointness of these boundaries.

For each fixed $r$ retain only the marks on bonds internal to $K_r$. Select the open components on $D\cap K_r$ meeting $K_{r-a}$, **including isolated disagreements there**. If the preceding boundary estimate holds, at most $C n^{d-1}/R$ boundary sites are selected. Thus there is a deterministic $r$ such that the event of this last selection bound together with (7) has probability at least $1/[2(Rn+1)]$ under $Q\otimes\nu_n$ with marks on internal bonds alone. Indeed in the full marking the union over radii has probability at least $1/2$, and each selection event uses only its own internal marks.

For this fixed radius exchange $\sigma$ and $\eta$ at every selected site, writing the outputs as $\sigma',\eta'$. The operation is an involution since $D$ and the open bonds are unchanged. Internally the joint zero-field factors **including** the mark probabilities are unchanged by (3). Only bonds across the boundary with a selected endpoint can cost interaction weight. At each the loss in log weight is at most $2\beta$, hence the total is at most $C' n^{d-1}/R$ with $C'$ independent of $R$. No marks are imposed on these crossing bonds.

We verify that $\sigma'$ still lies in $A$. For brevity set $z_i(s)=z_n(s,C_i)$. In $K_{r-a}$ the two samples have been fully exchanged, and the shell to radius $r$ has $O_R(a n^{d-1})$ sites. Thus (7) gives for $i\in\mathcal I$
$$
 z_i(\sigma')= z_i(\sigma)-z_n(\sigma,C_i\cap n^{-1}K_{r-a})
                           +o(1)\le z_i(\sigma)+o(1),             \tag{10}
$$
where a rescaled lattice box in (1) means its underlying rectangular region. The same upper bound for increments holds for $q_i$. Charges outside $\mathcal I$ are unchanged. For all cells of index norm at most $2R$, $q_i(\sigma')=0$ for large $n$ since these cells have been fully replaced. On $H$ their original charges sum to at least $V-\epsilon_R-o(1)$, where $\epsilon_R\to0$. Indeed the discarded weighted tail is bounded by
$$
 \epsilon_R=\frac{1+m}{2m}
              \sum_{j\in\mathbb Z^d,\ \|j\|_\infty>2R}
                   e^{R-\|j\|_\infty}.
$$
For each window the ratio bound following (6) makes this loss outweigh all possible increases in (10), for fixed sufficiently large $R$ and then large $n$. Therefore $\sigma'\in A$ simultaneously for every window, regardless of torus size.

We record the information transferred to $\eta'$. Uniformly for this exchange,
$$
 \begin{split}
 Z(\eta')&:=\sum_{i\in\mathcal I} z_i(\eta')\ \ge V-\epsilon_R-o(1),\\
 \sum_{i\in J} z_i(\eta')&\le V+|B|\delta+o(1)
      \quad\text{for every }J\subset\mathcal I
               \text{ lying in a unit-weight window}.
 \end{split}                                                     \tag{11}
$$
Indeed $z_i(\eta')$ is the excess of $\sigma$ on the exchanged inner part of $C_i$, up to $o(1)$, since $\eta$ has negligible excess throughout. It is at least $-o(1)$ and at most $z_i(\sigma)+o(1)$ by (7), partitioning the remainder into finitely many boxes. On the central cells it equals $z_i(\sigma)\ge q_i(\sigma)-o(1)$. This proves (11).

The log weight of the input divided by that of the output under $\pi\otimes\nu_n$ with the internal marks is bounded above by
$$
        n^{d-1}\big(C'/R+\beta m(hn)Z(\eta')+o(1)\big).           \tag{12}
$$
In fact the field contribution is exactly
$(\beta h/2)\sum_x(\sigma_x-\sigma'_x)
=\beta m h n^d (Z(\eta')-Z(\eta))$
and $Z(\eta)=o(1)$. Summing the injective comparison on the chosen event, with $\mathcal D_n$ denoting the conditions (11) with the deterministic vanishing tolerances, gives
$$
 \frac{\pi(H)}{2(Rn+1)}
   \le e^{n^{d-1}(C'/R+o(1))}
       \mathbb E_{\nu_n}\!\left[
         \mathbf1_{\mathcal D_n}
         e^{n^{d-1}\beta m(hn)Z(\eta)}\right].                    \tag{13}
$$
Here we enlarged the image to all pairs with first sample admissible and second satisfying (11), and summed out the marks. This is why the cost of the atypical conditioning on the entire large torus does not enter (13).

## 6. The surface bound

By (2), the limsup of the logarithm of the expectation in (13) divided by $n^{d-1}$ is at most
$$
 \sup_P\{\beta m |P|-\mathcal F(P)\},                              \tag{14}
$$
where $P\subset B$ has finite perimeter, $|P|\ge V-\epsilon_R$, and its volume in every group $J$ as in (11) is at most $V+|B|\delta$. To see this directly, partition the bounded range of $Z$ into closed intervals of arbitrarily small mesh, bound the exponential by its largest value on each interval and use the closed-set upper bound with slightly enlarged tolerances. Send the tolerances and mesh to zero by compactness of rate sublevels. There are finitely many constraints at fixed $R$, and $hn\to1$.

Every axis-parallel cube of side $R$ intersects only cells lying in one unit-weight window, up to null sets. In each coordinate the indices run over at most $R+1$ consecutive integers. In particular every piece of $P$ cut out by such a cube has volume at most $V+|B|\delta$. Partition space by a translated grid of these cubes. The sum of perimeters of the pieces exceeds $\mathcal F(P)$ by at most $C |P|/R$ for some translation. Indeed for almost every translation the old perimeter gives no mass to grid faces and the new contributions are twice the corresponding coordinate tensions times the slice areas of $P$ on those faces. This is the ordinary slicing formula for sets of finite perimeter, or follows by restricting the distributional derivative to half-spaces at Lebesgue points of the slices. Averaging the areas over a uniform translation gives $|P|/R$ in each coordinate direction by Fubini.

Applying the Wulff inequality to each piece $P_j$ yields
$$
 \mathcal F(P)\ge F\sum_j |P_j|^{(d-1)/d}-C |P|/R
     \ge \left(\frac{F}{(V+|B|\delta)^{1/d}}-\frac C R\right)|P|.
$$
Thus the difference $\mathcal F(P)-\beta m|P|$ is at least
$$
         \left(\frac{F}{(V+|B|\delta)^{1/d}}
                         -\frac C R-\beta m\right)(V-\epsilon_R).
$$
The coefficient is positive for large $R$, since $F/V^{1/d}-\beta m=\beta m/(d-1)$. As $R\to\infty$ the displayed bound tends to $E_*$. This proves (6) by (13).

## 7. From stationary exit rates to local relaxation

We may first prove the assertion for $t=\exp(\lambda/h^{d-1})$ with $0<\lambda<E_* /(d+1)$. Use a torus of side $nM$ with $M=\lceil c_d t/n\rceil$, say $c_d=12ed$. Start the heat-bath dynamics there at law $\pi$, rejecting updates that would leave $A$. This process is stationary by detailed balance, with no irreducibility requirement. Before any rejection it coincides under common clocks and uniforms with unrestricted dynamics from the same sample.

A rejection needs a pre-update cap within $1/(mn^d)$ of $V$. We must count possible updates per cap carefully because the weights in (4) have no compact support. An update of a distant cell could in principle cross a cap with arbitrarily small slack.

Randomize the caps independently, taking $u_j$ uniform on $[V,V+\gamma]$ with $\gamma=1/R$, before sampling initial spins. For that fixed vector $u$, replace $A$ by $A_u=\{W_j\le u_j\ \forall j\}$, and $\pi$ by $\pi_u$. Keep $u$ fixed throughout the dynamics. Put $\Delta=1/(mn^d)$. By (6), for any fixed
$$
                         (d+1)\lambda<c<E_*,
$$
all sufficiently large fixed $R$, and then sufficiently small $h$,
$$
                   \pi_u(W_j\ge u_j-2\Delta)\le e^{-c n^{d-1}}
                                     \quad\text{for all }u,j .  \tag{15}
$$
Indeed the proof of (6) applies to any sequences of centers and thresholds, after recentering at the chosen cell. Replace $V$ in upper estimates on charges and in (8) and the upper constraint in (11) by $V+\gamma$. Keep the same lower estimates, with $2\Delta$ as the vanishing tolerance in $H$. The zero-charge filling and the proof that every window decreases in §5 are unchanged. The coefficient in §6 still tends to $F/V^{1/d}-\beta m$ before multiplying by $V-\epsilon_R$. This gives the stated uniformity by taking a contradicting sequence if necessary.

Fix all thresholds except $u_j$. Partition its interval into subintervals $[a,b]$ of length at most $\Delta$, using at most $1+\gamma/\Delta$ intervals. Write $\pi_s$ for the conditional Gibbs law when this threshold equals $s$. For $s\in[a,b]$,
$$
 \pi_s(\cdot)=\pi_b(\cdot\mid W_j\le s)\le2\pi_b(\cdot)
$$
by (15). For an update of a site in cell $i$ to cross this cap we require $s-w(j,i)\Delta\le W_j\le s$. For each configuration the set of such values of $s$ has length at most $w(j,i)\Delta$, and the event implies $W_j\ge b-2\Delta$. Integrating first on $[a,b]$ and then summing intervals yields
$$
 \mathbb E_u\pi_u\{u_j-w(j,i)\Delta\le W_j\le u_j\}
             \le 4w(j,i)e^{-c n^{d-1}}
$$
for large $n$. Thus the expected number of rejected rings up to time $t$, averaged also over thresholds, is at most
$$
        4t(nM)^d \sup_i\sum_j w(j,i)\, e^{-c n^{d-1}}=o(1).
$$
Here we used stationarity at each fixed $u$, rate-one clocks, the summable weight bound at fixed $R$, and $h^{d-1}n^{d-1}\to1$. In particular the chance of any rejection tends to zero.

Under the common clock coupling, the unrestricted process from all minus is below the unrestricted process from the sample with law $\pi_u$. Consequently its expected spin, equal at all sites by translation invariance, is bounded above by the stationary spatial average in (5) with $V+\gamma$ in place of $V$, plus twice the rejection probability. This uses the comparison only up to the first rejection, and averaging over sites and $u$ needs no translation invariance of the restricted process.

The same local upper bound transfers to the infinite lattice with $o(1)$ error. Indeed a discrepancy due to the periodic boundary at time $t$ at a fixed site requires a chronological path of rings of length at least $k=\lfloor nM/3\rfloor$ with consecutive sites neighbors. Its probability is bounded by $(2d)^k t^k/k!$ by the ordered-time integral, including for repeated sites by Poisson factorial moments. This tends to zero by $k!\ge(k/e)^k$ and our choice of $c_d$. Letting $R\to\infty$ gives an upper limit of $-m$.

Finally the law from all minus increases stochastically in time by attractiveness and the semigroup property. At any diverging sequence of times its lower limit on increasing local functions is bounded below by $\mu_-$. Indeed compare first to zero-field dynamics from all minus in a fixed box with minus exterior. This process converges to the finite minus law, and the boxes may then exhaust the lattice. At the exponential times just treated the one-site upper bound forces equality of every local limit with $\mu_-$, since a monotone coupling on any finite set with matching single-site means is equal almost surely. For the other times in the theorem choose an exponential time as above eventually larger than $t(h)$ and apply monotonicity again. This proves convergence for every local observable.
