# The upper bound throughout the ordered regime

Use the model and conventions of [the lower bound](proof.md). The following argument addresses the remaining side of the relaxation threshold for all $\beta>\beta_c$. We use the strategy of [Bodineau, Graham and Wouts, §§5–6](https://arxiv.org/abs/1109.0449), denoted by BGW, of annular block updates, nucleation near the critical size and growth on a rescaled lattice. BGW, Theorem 1.1.1, give a quantitatively stronger low-temperature theorem for the pure model, comparing expectations of observables on growing boxes with their field-$h$ equilibrium values. In particular their §5.4 uses a stronger block property involving connected components of spins. We replace this part of the proof. Our conclusion concerns convergence of local observables, without the quantitative error estimate in BGW.

**Theorem.** For every $d\ge3$, $\beta>\beta_c$ and
$$
              \liminf_{h\downarrow0} h^{d-1}\log t(h)> E_* /(d+1)
$$
the infinite-volume dynamics from all minus at time $t(h)$ converges locally to $\mu_+$.

Here $n=\lfloor1/h\rfloor$, $N=n^{d-1}$, $m=m^*$ and $W_b$ denotes the open Wulff crystal of volume $b^d$ centered at zero. Put
$$
 U(v)=Fv^{(d-1)/d}-\beta m v,\qquad
 V=b_*^d,\qquad E_*=U(V)=\max_{v\ge0} U(v).
$$
All fixed constants may depend on $d,\beta$. A bound $e^{-cN}$ means some fixed $c>0$ for large $n$, possibly decreased at later occurrences. The notation $o(N)$ always takes $h\downarrow0$ after the geometric scales in the assertion are fixed.

## 1. Static estimates in crystals

Discretize $W_b$ as in Cerf–Pisztora, with lattice sites whose rescaled maximum-norm distance from this open set is strictly less than $1/n$. Pin its inner vertex boundary minus and call the remaining sites $D_b$. Equivalently, on $D_b$ use ordinary minus exterior. To check the boundary convention see Cerf–Pisztora pp. 651 and 657, with the maximum-norm distance explicit on p. 657. A lattice site strictly inside the open set has all neighbors at distance strictly less than $1/n$ from the set. Thus every inner vertex boundary site of the discretization lies outside the open set at distance less than $1/n$ from its surface, and receives its prescribed color. These domains are nested. The same convention applies to translates by lattice vectors. A fixed convex body with nonempty interior is a Lipschitz domain, and the number of sites in a fixed microscopic neighborhood of its scaled boundary is $O(N)$. This follows also by bounding a boundary strip between homothetic copies using an inscribed ball.

Use $z(s,D)=n^{-d}\sum_{x\in D}(s_x+m)/(2m)$ for a lattice set $D$. Let $\pi_D$ be the field-$h$ Gibbs measure with minus exterior. We recall the phase-partition estimates of [§1 of the lower bound](proof.md#1-equilibrium-inputs-and-normalization). The same [Cerf–Pisztora theorems](https://www.numdam.org/item/AIHPB_2001__37_6_643_0.pdf) apply to these crystals and to the Lipschitz annulus between two of them with the inner boundary plus and the outer one minus. The two boundary pieces are disjoint and relatively open in the boundary. Theorems 1.1 and 1.3 give both upper and lower bounds for the excess in a crystal. In fact at zero field its rate at speed $N$ is exactly $Fv^{(d-1)/d}$ on $[0,b^d]$ and infinite otherwise, by the Wulff inequality and centered smaller copies realizing equality. Including or removing the pinned sites changes $z$ by $O(1/n)$. Tilting by $\exp(\beta m(hn)Nz)$ gives rate
$$
        U(v)-\min_{0\le w\le b^d}U(w)
              \qquad\text{for }\pi_{D_b}.                       \tag{U1}
$$
This bounded tilt follows by a finite mesh of the range of $z$ and the large deviation bounds.

In the annulus $W_b\setminus\overline{W_s}$, $0<s<b$, take the plus region together with the filled inner crystal. If their total volume is $v$, the surface cost including the boundary charges is at least $Fv^{(d-1)/d}$, with equality for the concentric crystal. Indeed the plus trace at the outer boundary and the minus trace at the inner boundary are precisely the extra perimeter of the extended set. Thus the same tilted formula holds on $[s^d,b^d]$ for $s^d$ plus the excess in the annulus. In particular if $U(s^d)<U(b^d)$, its bulk is minus in the sense that the expected excess in every fixed subregion with negligible boundary tends to zero. This follows from the phase-partition upper bound and uniqueness of the minimizing partition, since $U$ is strictly concave and the minimum is at $s^d$. Likewise the whole crystal is minus in this sense when $U(b^d)>0$.

## 2. Mixing from arbitrary states in a box just above critical size

For every $\varepsilon>0$ there is $b>b_*$ with $U(b^d)>0$ such that the continuous-time single-site spectral gap on $D_b$ with minus exterior satisfies
$$
                         \operatorname{gap}\ge e^{-\varepsilon N}. \tag{U2}
$$

Choose a large fixed integer $k$ and radii $r_j=jb/k$, $0\le j\le k$. After choosing $k$, choose $b>b_*$ so close to $b_*$ that $U(b^d)>U(r_{k-1}^d)$ and $r_{k-1}<b_*$. For $1\le j\le k-1$ the blocks are
$$
                   A_j=D_{r_{j+1}}\setminus D_{r_{j-1}},
                        \qquad D_0=\varnothing .
$$
Write $D=D_b$ and $\pi=\pi_D$. Consider a sweep of exact heat-bath updates of the blocks in order $k-1,\ldots,1$.

### 2.1. Overlap in one sweep

Fix $\xi>0$. We show that after updating down to $j$ the marginal on $D\setminus D_{r_j}$ dominates $e^{-(k-j)\xi N}$ times the corresponding $\pi$ marginal restricted to a set of $\pi$ probability $1-o(1)$. The exceptional set can depend on the initial configuration, with its probability bound uniform. Start before the sweep with the vacuous marginal on $D\setminus D_{r_k}$.

For the step from $j+1$ to $j$, let $Y$ be the spins on $D\setminus D_{r_{j+1}}$. In the incoming measure replace its $Y$ marginal by the equilibrium marginal, keeping the conditional law of the inner spins given $Y$ arbitrary where previously undefined. Write $G$ for the high-probability set of $Y$ given by induction. We will compare the following two samples.

* Draw $Y$ from equilibrium. Retain the incoming spins on $D_{r_{j-1}}$ conditional on $Y$, and sample the block $A_j$ from its Gibbs law given both boundaries, obtaining $\sigma$.
* Independently given $Y$, draw $\eta$ from $\pi$ conditional on $Y$.

In any fixed closed subannulus strictly between radii $r_{j-1}$ and $r_j$, both samples have expected excess tending to zero. For $\eta$ this follows from §1. For $\sigma$, holding $Y$ fixed, replacing the inner boundary by all plus increases the conditional block law in stochastic order. Next increase the law of $Y$ from the equilibrium marginal to the marginal under $\pi$ with $D_{r_{j-1}}$ pinned plus. This is an increase by monotonicity, and the block law given the inner plus boundary is increasing in $Y$. Updating with these larger boundaries produces exactly the block marginal under $\pi$ with $D_{r_{j-1}}$ pinned plus. Increase the pinned region a little further to the inside of a Cerf–Pisztora annulus with inner radius $s$ strictly between $r_{j-1}$ and the subannulus, chosen so $U(s^d)<U(b^d)$. Such an $s$ exists by the choice of radii. More explicitly, on the annulus in $W_b$ take the discretization in §1, fix its inner boundary plus and its outer boundary minus, and fill its hole with plus. Its outer boundary is the original pinned boundary for large $n$. All sites of $D_{r_{j-1}}$ are in the filled hole. Thus it dominates the preceding law by pinning additional plus sites. Section 1 gives the upper estimate. For the lower estimate both samples dominate the ordinary zero-field minus law in the block $A_j$, since the latter has the smallest possible boundary and a smaller field. This last law converges locally to $\mu_-$ deep in the subannulus, uniformly there.

Mark internal bonds of $A_j$ in this pair by [the disagreement expansion](proof.md#2-a-disagreement-graph). For fixed integer $a\ge1$ the expected fraction of sites in the subannulus that connect to distance $a$ tends to the corresponding probability $\rho_a$ for independent minus states. To see the independence assertion, conditional on $Y$ and the two inner boundaries, couple each block sample from below to a zero-field minus sample on $A_j$, using independent couplings. These two lower samples are independent also unconditionally. The expected number of spin differences from them is $o(n^d)$ in a slightly larger closed subannulus by the preceding magnetization estimates. For fixed $a$ this changes only an expected $o(n^d)$ of the local indicators when using the same edge uniforms. We have $\rho_a\to0$ by the disagreement lemma.

Fix any $\zeta>0$. In that subannulus take a family of $\asymp n$ nested homothetic cuts with disjoint sets of sites on the outer side adjacent to the cut, each set of size $O(N)$. Call these the cut boundaries. For instance use level sets of the gauge of $W_1$ with level spacing a sufficiently large constant in lattice units. The gauge is Lipschitz since $W_1$ contains a ball. In the following comparison use only marks on the outer part of $A_j$ for each cut, leaving crossing edges unmarked. Select all open components of disagreements on this outer part meeting the sites beyond a fixed microscopic buffer of the cut toward the outside, including isolated disagreements there. Use buffer width $a$ in maximum-norm distance from the cut boundary. Thus a selected boundary site must connect to distance at least $a$. All disagreements in $A_j\setminus D_{r_j}$ are selected. By averaging the preceding connection estimates over the disjoint boundaries and choosing $a$ large enough, there is a deterministic cut for which the probability of more than $\zeta N$ selected boundary sites is arbitrarily small for large $n$. Here one can first mark all internal edges and then forget marks outside the chosen outer part. The selection uses only retained marks.

For any event $H$ on $D\setminus D_{r_j}$ with $\pi(H)\ge q>0$, take that error smaller than $q/4$. With probability at least $q/2$ we have $\eta\in H$, $Y\in G$ and at most $\zeta N$ such boundary sites. Swap at all selected sites. This exchanges the target marginal exactly, since $Y$ was common. It preserves the interaction with $Y$ in the joint weight, the two identical field terms jointly, and all expanded interior interactions by (3) of the lower bound. Only cut bonds at the selected boundary can cost weight, at most $4d\beta\zeta N$ in total log weight. Conditional on $Y$ and the inner spins the operation is an involution. Hence
$$
             \Pr(\sigma\in H,\ Y\in G)\ge (q/2)e^{-4d\beta\zeta N}.
$$
Restoring the actual incoming law costs at most the preceding domination factor on $G$. Choose $4d\beta\zeta<\xi$. The claimed pointwise domination now holds off a set of probability $o(1)$. Otherwise take $H$ to be the points on which it fails along a subsequence of equilibrium masses at least some fixed $q>0$, contradicting the last estimate. This proves the induction. At $j=1$ the entire interior is refreshed conditional on $Y$, so the same domination actually holds on all of $D$ after the sweep, by the induction hypothesis on $Y$.

### 2.2. Comparison to single-site updates

Any two sweep outputs have overlap at least $\tfrac12 e^{-k\xi N}$ for large $n$, by intersection of the preceding high-probability sets. The uniform random-scan block kernel raised to power $k-1$ includes the prescribed sweep with fixed positive probability. Its action contracts oscillation by a factor at most $1-c_k e^{-k\xi N}$ by coupling on the common mass. Applying this to eigenfunctions gives a random-scan block spectral gap at least $c'_k e^{-k\xi N}$.

The inverse single-site gap within each block, uniformly in its frozen spins, is at most a polynomial in $n$ times $e^{C L_j}$, where $L_j$ is the maximum number of cut edges in a linear ordering of that block. Indeed change the sites of one configuration to those of another in order. At a path step use the complementary configuration formed by putting the old values on the updated prefix and the new values elsewhere. The two input configurations can be recovered from the current and complementary ones at fixed step. Their weight product divided by that of these latter two is at most $e^{2\beta L_j}$ since only internal edges crossing the prefix matter. Telescoping differences of functions, using Cauchy–Schwarz and summing the complementary weight proves the bound, since each single-site flip rate is bounded below for $h\le1$.

There are orderings with $\max_j L_j/N$ arbitrarily small by choosing $k$ large, uniformly for $b$ close to $b_*$. Order by projection onto a direction not normal to any facet of the crystal. Only countably many directions are excluded, since distinct facets have disjoint relative interiors of positive area on a surface of finite area. The cut edges lie in a fixed-width lattice strip around the cutting hyperplane. Thicken their endpoints into unit cubes. Upon rescaling, their volume is bounded by $C/n$ times the largest parallel section area of a shell of thickness $O(1/k+1/n)$ about a homothetic copy of $W_1$ of bounded scale. These areas tend uniformly to zero as the thickness goes to zero. Otherwise pass to limits of scale and plane offset, translate sections to a common plane and use bounded convergence off the limiting intersection of that plane with the crystal boundary. A plane intersecting the interior meets the boundary only on the relative boundary of its convex section, of zero plane area. A supporting plane with positive section area would define a facet. The limiting intersection therefore has zero plane area in every case, also at scale zero.

The block Dirichlet form is an average of conditional variances. Applying the within-block bounds to it gives (U2) by first taking $k$ large, then $\xi$ small. In particular for any $\varepsilon'>\varepsilon$ the distance to equilibrium after time $e^{\varepsilon' N}$ is smaller than $e^{-C N}$ for every fixed $C$, uniformly in the initial state. This follows from $L^2$ contraction since the minimum stationary mass is at least $e^{-O(n^d)}$.

## 3. A plus region with a moving boundary

Fix $b$ as obtained in (U2) and choose $v_0$ strictly between $V$ and $b^d$. For a domain $D$ with
$$
               D_{b-\omega}\subseteq D\subseteq D_{b+\omega},
                                                                  \tag{U3}
$$
including arbitrary choices in the intervening layer, write
$$
        G_D=\{z(\sigma,D)\ge v_0\},\qquad \widehat\pi_D=\pi_D(\cdot\mid G_D).
$$
All statements are invariant under joint translation. We will take the fixed positive width $\omega$ sufficiently small depending on the accuracies needed. By (U1),
$$
       \pi_{D_b}(G_{D_b})\ge \exp[-(U(b^d)+o(1))N]
                              \ge e^{-E_* N}.                   \tag{U4}
$$
The second inequality uses $U(b^d)<E_*$.

Here are two estimates on $\widehat\pi_D$, uniform in (U3).

**Concentration.** Given any $\delta>0$, for small enough $\omega$,
$$
          \widehat\pi_D\{z(\sigma,D)\le b^d-\delta\}\le e^{-cN}.    \tag{U5}
$$
In particular the probability of being within one flip of leaving $G_D$ is exponentially small.

To prove this, use the zero-field minus measures first. Couple the configurations increasingly under domain enlargement by conditioning the added sites to be minus. Since the contribution from the varying shell is bounded in absolute value by $C\omega+o(1)$, the zero-field tail at $v$ is at most the tail in the larger crystal at $v-C\omega-o(1)$ and at least that in the smaller at $v+C\omega+o(1)$. By §1 the logarithmic upper bound for the former divided by $N$ tends to at most $-Fv^{(d-1)/d}$ as $\omega\downarrow0$, for $v\in[v_0,b^d]$. The lower bound tends to at least this same number for $v<b^d$, by use of a slightly larger open threshold. The bounds hold uniformly in the intervening domains, taking the limit in $n$ first. To tilt by $e^{\beta m(hn)Nz}$, partition $[v_0,b^d-\delta]$ into small fixed intervals and use the tail estimate at each left endpoint. This gives logarithmic upper bound $-\inf_{v_0\le v\le b^d-\delta} U(v)$ for the unnormalized numerator after sending the width and mesh to zero. For the denominator use just the tail at any $v\in(v_0,b^d)$ and let $v\uparrow b^d$ to get a lower bound $-U(b^d)$. Since $U$ is strictly decreasing above $V$, we have (U5) for sufficiently small fixed $\omega$.

**Typical pairs.** Take independent $\sigma,\eta$ at $\widehat\pi_D$, and mark all disagreement edges within $D$. Given $\kappa>0$, choose $a$ large enough, then $\omega$ small enough. Except on a set of probability at most $e^{-cN}$,
1. in either configuration, for every coordinate half-space $H$,
$$
       |z(s,D\cap H)-n^{-d}\#(D\cap H)|\le\kappa,                 \tag{U6}
$$
where $\#$ counts lattice sites, and
2. at most $\kappa n^d$ vertices belong to open components of maximum-norm diameter at least $2a$.

Here is a compactness proof of these exponential estimates. Take $\omega\to0$ along a hypothetical sequence of failures of the bound, choosing $n$ arbitrarily large at each fixed width. By (U5), for every fixed accuracy in the total excess, after decreasing the width the event of a deficit beyond that accuracy already has probability at most $e^{-cN}$, uniformly in the domain. More precisely, for an accuracy $1/j$ choose widths small enough for (U5) at this accuracy and, if the desired conclusion fails, choose such a width with no positive exponential rate for the exceptional probability. If $c_j$ is the exponent in (U5) at this accuracy, one can take $n$ arbitrarily large there with exceptional probability at least $e^{-\min(c_j,1)N/2}$. After enforcing the total-excess requirement for both samples the exception still has probability at least $e^{-N}$. This gives a sequence of putative exceptions with both excesses at least $b^d-o(1)$.

For the spin pair, the conditioned measure has density at most $e^{O(N)}$ relative to the product of ordinary zero-field minus laws on $D$. This follows by the same denominator lower bound just used, for any fixed $v\in(v_0,b^d)$, and the bounded field tilt on the surface scale. For empirical pair measures over $D$, the single-site argument of (9) in [the lower bound](proof.md) applies also to the pair. Test a resampling of either replica against cylinder indicators involving both, independent of the bit being resampled. The fraction of sites too close to the boundary for any fixed test tends to zero as $\omega\to0$, by (U3). Under the product zero-field law each fixed positive deviation of the averaged residual costs $e^{-c n^d}$ by splitting into residue classes. Thus we can choose exceptional samples along the sequence on which all these countably many empirical identities hold in the limit, using a diagonal choice of $n$.

In the same choice we can replace the empirical average of each fixed local marked event by that of its conditional probability given the spins, with vanishing error. Indeed the markings use independent uniforms, and disjoint neighborhoods are conditionally independent, giving the same volume-order concentration. Every limit of the empirical spin-pair measures is a Gibbs state for the two copies with no coupling. It is stochastically dominated by $\mu_+\otimes\mu_+$ by finite-volume comparison with plus boundaries. Both spin means are at least $m$ by the total excess condition, hence both equal $m$. The domination forces equality of the entire pair law by a monotone coupling.

The same empirical argument on either part of a coordinate cut gives a Gibbs limit when its limiting volume is positive. For a varying cut first pass to a limiting offset in rescaled coordinates and approximate it with fixed rational offsets. Each limiting mean is at most $m$, so the total mean forces equality on both parts, which proves (U6). A part of vanishing volume contributes $o(1)$ deterministically. Finally every site in a component as in part 2 connects to distance $a$. The limiting fraction connecting that far is at most $\rho_a$, now using spin reversal and §2 of the lower bound. Choose $a$ with $b^d\rho_a<\kappa/2$ to rule out the other exception as well. This contradiction proves both estimates.

## 4. Relaxation of typical plus samples

Reject updates leaving $G_D$ and let $\mathcal E_D$ be the resulting Dirichlet form with stationary law $\widehat\pi_D$. For each fixed $\varepsilon>0$, by taking $\omega$ sufficiently small, we have
$$
 \operatorname{Var}_{\widehat\pi_D}(f)
       \le e^{\varepsilon N}\mathcal E_D(f)
                        +e^{-cN}\|f\|_\infty^2                   \tag{U7}
$$
uniformly in (U3). We prove this by exchanging a typical pair along a path. Unlike the full gap in (U2), it suffices to discard an exponentially small fraction of pairs.

Enclose all domains in a fixed rescaled cube $[-L,L]^d$. Fix a small $\ell>0$. Divide the cube into slabs perpendicular to the first axis, of width between $\ell$ and $2\ell$, allowing each internal dividing plane to vary in its own band of width $\ell/4$ about its initial position (the initial widths can be chosen in the middle of the indicated range). Use lattice planes between consecutive layers. Take $\kappa$ small depending on $\ell$, and use §3 for $a,\omega$. Work with a typical marked pair from that section.

For every band choose a dividing plane crossing at most $C(\kappa/\ell)N$ open edges of components of diameter at least $2a$, by averaging over the possible planes. Delete the marks of these crossing open edges for all the chosen planes, recording them. Their total number is at most $C\kappa\ell^{-2}N$. The components in the remaining disagreement graph, including isolates, can each be assigned to a slab so as to lie within $2a$ lattice units of it. Indeed the originally large components have been cut at each plane and the others were already small. Assign using the least first coordinate of the component. Use deterministic choices in ties.

Swap the two replicas on these components, one site at a time, in order of assigned slabs from left to right. Within a slab use increasing second coordinate with a fixed tie rule. The current two configurations both remain in $G_D$ throughout. Between slabs, the exchanged part agrees on disagreements with a coordinate half-space up to $O(aN)$ sites. By (U6) the combined prefix and complementary suffix have excess at least $b^d-2\kappa-O(\omega)-o(1)$. During a slab at most $C\ell n^d+O(aN)$ additional sites are modified. Take $\ell$, then $\kappa,\omega$ sufficiently small for the fixed positive margin $b^d-v_0$.

For completeness we bound the path congestion including the marks. At a path step let $s,t$ be the current first and second configurations. In addition to the recorded seam edges, erase the remaining open marks crossing between the swapped and unswapped vertices. These additional edges are confined to the current slab enlarged by $2a$, in a fixed-width strip of lattice layers about the current second coordinate. There are at most $C\ell N+o(N)$ possible positions, since the first and second axes differ. Denote the retained open set by $\omega'$.

* The pair $s,t$ with marks $\omega'$ is admissible. Relative to its joint marked weight the original weight is at most
$$
                     \exp\{C(\ell+\kappa\ell^{-2})N+o(N)\}.
$$
Indeed $D$ as a domain is unchanged and so is the disagreement set. In expansion (3) the closed term is independent of orientation. Each erased open edge gives just the extra factor $e^{2\beta}-1$. The common exterior spins are minus, and the sum of the two field energies is unchanged.
* The original marked pair is recovered from $s,t,\omega'$, the plane locations, the two erased edge sets and the step index. Restore the seam-deleted graph by adding back the second erased set. This gives the assigned slabs and site order, hence the swaps to reverse. Then restore the first erased set. The choices of positions of the planes, slab, current layer and step index are polynomial in $n$ at fixed $\ell$. Given these, the second erased set has at most $2^{C\ell N+o(N)}$ choices. There are at most $C\ell^{-1}N$ potential positions on the seams for the first erased set. By the binomial bound the logarithm of its number of choices divided by $N$ tends to zero as $\kappa\downarrow0$ at fixed $\ell$.

Thus for any fixed directed flip of the first configuration, the sum of original marked weights using it is bounded by the stationary weight of its starting state times $e^{\varepsilon N/2}$ for sufficiently small $\ell$, then $\kappa,\omega$ and large $n$. In fact after summing the data just counted, sum over all compatible current marks and all second configurations. The former have conditional probabilities summing to one, and the latter have total stationary probability one. Telescoping $f$ along the first configuration's path, Cauchy–Schwarz costs at most the polynomial path length. Every used flip rate is bounded away from zero. Applying this comparison to half the squared difference of two independent copies proves (U7), including the indicated error for the discarded pairs.

**Consequence.** For any fixed $\delta>0$, choose (U7) with $\varepsilon<\delta$ and the corresponding small $\omega$. Uniformly for initial laws bounded by $C_0\widehat\pi_D$ for a fixed $C_0$, the ordinary dynamics in $D$ with minus exterior after time $T=e^{\delta N}$ is within $e^{-cN}$ in total variation of $\widehat\pi_D$, provided $\delta$ is smaller than the exponent in the one-flip boundary estimate of (U5). The latter exponent can be fixed first at a fixed positive margin above $v_0$, independently of the subsequent shrinking of $\omega$. For the rejecting process the density remains bounded by $C_0$, and its variance has derivative minus twice the Dirichlet form. Applying (U7) to the evolving density gives the conclusion for this process by integration. A rejection during $[0,T]$ has probability at most $C_0 T\#D$ times the stationary one-flip boundary probability by stationarity and comparison of starting laws. This proves the consequence for the ordinary process.

## 5. Reliable propagation

It suffices first to prove the theorem at time $t=e^{\lambda N}$, for fixed $\lambda>E_* /(d+1)$. Choose $s>0$ small enough that
$$
                          (d+1)(\lambda-s)>E_* .
$$
Use (U2) with $\varepsilon<s$ and fix the resulting $b$ and some $v_0$ as in §3. Choose a growth time exponent $0<\delta<s$ as in the consequence of §4. In particular the growth time may have much smaller exponent than the nucleation trial time. We may prescribe an arbitrarily small fixed accuracy $\kappa_0>0$ in (U5) for $D_b$.

Use translates of $D_b$ centered at the sublattice $a_n\mathbb Z^d$, $a_n=\lfloor\alpha n\rfloor$ with small fixed $\alpha>0$. We call the subscripts of these centers their indices, and use all successor shifts $v\in\{-2,-1,0,1,2\}^d$, including zero. For each such shift the original and shifted domains, and their union and intersection, lie between $D_{b-\omega}$ and $D_{b+\omega}$ around the original center for small enough $\alpha$. This follows by the inscribed-ball property of the crystal and the bounded discretization error. Connect the domains by adding all missing sites then removing surplus ones, one at a time. Every intermediate domain obeys (U3).

On this deterministic route run ordinary dynamics in the current domain for time $T=e^{\delta N}$ before the first change and after each change, adding sites at minus and discarding removed sites. Pad the route with unchanged steps so that all shifts have the same total duration $S=(\lceil C n^d\rceil+1)T$ with fixed sufficiently large $C$. All spins outside the current domain are kept minus for this auxiliary evolution. Under the graphical coupling a true process initially dominating this one continues to do so.

For an initial law bounded by a fixed constant times $\widehat\pi_{D_b}$, the output at each target is within $e^{-cN}$ of its translated conditioned law. Here are details of the comparison at a single change. Transfer $\widehat\pi_D$ by inserting one minus site or dropping one site. Except for mass $e^{-cN}$ the new configuration lies in $G_{D'}$ by (U5), because $z$ changes by $O(n^{-d})$. On this event its measure is bounded by a fixed constant times $\widehat\pi_{D'}$. Indeed, using unnormalized Gibbs weights relative to all minus, corresponding weights differ by bounded factors by finite energy and have at most two preimages. The same argument applies from $D'$ to $D$, including the bound on mass lost, so the two restricted normalizers have bounded ratio. Normalize the transferred good part and apply §4. Transition kernels do not increase total variation distance, so adding the errors of the polynomially many steps proves the output claim.

For a small fixed $p>0$, there is an increasing set of good seed configurations on $D_b$ satisfying the following three properties.
* Its $\widehat\pi_{D_b}$ probability is at least $1-p/2$.
* Every good configuration has $z(\sigma,D_b)\ge b^d-\kappa_0$.
* Starting in any good configuration, for each shift the auxiliary output is good at the translated center with probability at least $1-p$.

To prove this, put $q=p/2$, let $m_0=5^d$ count the shifts and let $B_0$ be the event of violating the second requirement. Given $B_j$, take $B_{j+1}$ to be $B_0$ together with the states for which at least one shift has probability greater than $p$ of output in the translated $B_j$. These sets are decreasing in the spin order by attractiveness, and increasing in $j$. For large $n$, $B_0$ has conditioned probability less than $q/2$. If $B_j$ has probability at most $q$ then, for each shift, its set of offending starting states has probability less than $q/(2m_0)$. Otherwise start the auxiliary process conditioned on that set. Its input density bound $2m_0/q$ is fixed, so the output probability of $B_j$ is at most $q+e^{-cN}<p$, a contradiction. This proves the induction and the complement of the eventual fixed point has all required properties. The choice of $n$ here may depend on $p,\kappa_0$, and the constants in the route, but is independent of the iteration index.

## 6. Nucleation trials and arrival

Use $K=\lfloor t/S\rfloor$ growth steps. Thus $\log K=(\lambda-\delta+o(1))N$. A seed trial runs pure minus-boundary dynamics in a translated $D_b$ from all minus, over $J=\lceil e^{sN}/S\rceil$ steps. It finishes good with probability at least $\tfrac12 e^{-E_*N}$ by (U2), (U4) and §5 for small $p$. During the first $\lfloor K/2\rfloor$ steps use disjoint such intervals of $J$ steps, each with simultaneous trials at indices of maximum norm at most $\lfloor K/8\rfloor$ on a sufficiently spaced fixed sublattice of indices. The trial boxes in each interval are disjoint. The trials use disjoint Poisson clocks or time increments, hence are independent. Their number is bounded below by
$$
 c K^d\lfloor K/(2J)\rfloor
          =\exp\{[d(\lambda-\delta)+\lambda-s+o(1)]N\}.
$$
By the choice of $s$ the exponent exceeds $E_*$. With probability tending to one there is a success. Use the first successful time and a deterministic tie rule. The true infinite system is good at the selected center by monotonicity. The future update randomness is fresh.

We include the propagation argument to avoid accumulating errors by a union bound along an exponential number of time steps. Suppose the selected index is $x$ and $H$ steps remain until step $K$. Write $H=2l$ or $2l+1$. Choose a deterministic path of indices $g_0=x,\ldots,g_{2l}=0$ with coordinate increments of absolute value at most one, possible since $H\ge K/2$ and $\|x\|_\infty\le K/8$. Use the square of vertices $(i,j)\in\{0,\ldots,l\}^2$ directed east and north. Assign vertex $(i,j)$ to index
$$
                       g_{i+j}+(i-j)e_1
$$
at time step $i+j$ after selection. Both outgoing moves are allowable shifts. Declare a vertex failed if the true system there is good and one of its outgoing auxiliary moves, started from its actual local state with the same future update randomness, fails to give a good target. Thus any path from the initial corner using only edges with nonfailed tails carries goodness to its end.

Given the history through a level, each failure probability on that level is at most $2p$. The events for vertices sufficiently separated on a level are conditionally independent since their auxiliary evolutions use disjoint sets of clocks and uniforms. There is a fixed $b_0$ independent of $l,n,p$ such that from any $r$ vertices on a level we can select at least $r/b_0$ with this separation, by taking a residue class of $i$. Successive conditioning therefore bounds the probability that any specified $r$ vertices across the square all fail by $(2p)^{r/b_0}$.

If the final corner is unreachable, color the reached vertices black and the others white. Regard vertices as centers of unit tiles. Orient each internal tile edge separating colors with black on its left. There is a directed interface trail from the bottom or right boundary to the top or left boundary. Indeed the oriented edges balance at interior junctions. Along the boundary arc from the initial to final corner via bottom and right there is one more black-to-white than white-to-black transition, hence one more entering than exiting interface. Pair incoming and outgoing edges at each interior junction to obtain the trail without repeated edges.

At least half of this trail's steps go up or left, since the final value of $y-x$ is greater than its initial value in planar coordinates. Each such step crosses an east or north edge from black to white, whose tail must have failed. A tail accounts for at most two steps. A trail of length $r$ therefore requires at least $r/4$ distinct failures. There are at most $C(r+1)4^r$ candidate trails of that length, since the starting value of $x-y$ is at most $r$ and the starting point lies on one of two sides. Hence the probability of nonarrival is at most
$$
                   \sum_{r\ge1}C(r+1)4^r(2p)^{r/(4b_0)},
$$
which tends to zero as $p\downarrow0$, uniformly in square size. If there is one remaining step, use the zero shift with failure probability at most $p$.

At time $KS$ the system is thus good at index zero with probability tending to one in the successive limits $n\to\infty$ then $p\downarrow0$. Its law is translation invariant, so the expected spin equals the expectation of the spatial average on $D_b$. Goodness bounds this average below by
$$
                   -m+2m\,(b^d-\kappa_0)/(b^d+o(1)).
$$
Letting $\kappa_0\downarrow0$ gives a lower limit of $m$, also at all later times by attractiveness from all minus. The infinite-volume process is stochastically bounded above by the equilibrium plus state at field $h$ (the maximal Gibbs state, which is stationary). As $h\downarrow0$ that state converges to $\mu_+$ by monotonicity and the Gibbs conditionals. Stationarity follows also by first taking the finite plus boxes in equilibrium and using finite propagation as in §7 of the lower bound. Therefore every limit is below $\mu_+$ with identical one-site means, forcing equality by monotone coupling. Choosing $\lambda$ strictly between the threshold and the liminf in the theorem concludes the proof.
