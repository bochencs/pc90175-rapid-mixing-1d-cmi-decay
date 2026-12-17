# Conditional information in rapidly mixing one-dimensional jump processes

## 1. Result

**Theorem.** Let a fixed translation-invariant list of finite-range bounded-rate continuous-time jump rules act on a finite alphabet $\Sigma$ in one dimension. Suppose that

* on every sufficiently large ring of $N$ sites the law at time $t$ from every initial state is within $C N^k e^{-\gamma t}$ in total variation of the same stationary law $\pi_N$, with $\gamma>0$ and constants independent of $N$,
* on sufficiently large intervals, using the rules whose update support is contained in the interval, the chain is irreducible for every frozen exterior,
* the ring laws have a local limit $\pi$ with full local support.

Then there are $K,\kappa>0$ depending only on the process such that for all adjacent intervals $A,B,C'$ of positive lengths
$$
 I_\pi(A:C'\mid B)\le K e^{-\kappa |B|}.
$$
Here $H(p)=-\sum_x p(x)\log p(x)$ in nats and $I(A:C'\mid B)=H(AB)+H(BC')-H(B)-H(ABC')$. We use the complete word on $B$. No reversibility or separate invariance under local terms is required.

This answers PC-90175 affirmatively. The following two steps are useful separately.

1. The stationary law has a sampling map from independent spatial columns with an exponentially decaying **stopping radius**. This means that for each site $j$ one can determine its output after inspecting columns within distance $D_j$ of $j$. For each $r$, whether $D_j=r$ and the output on this event are measurable from those columns of distance at most $r$, and $\Pr(D_j\ge r)\le L_0 e^{-b r}$ uniformly in $j$ for $r\ge1$. The construction may use a fixed spatial grid.
2. Add one short interval of the actual dynamics to this sampling map. In two copies conditioned on a common word on $B$, a simultaneous refresh allows an exchange of the right halves of the inputs. A stopping-radius estimate and a conditional probability bound give an exponentially small failure probability. Summing the single-site entropy differences in both directions then removes the exterior lengths.

The first step builds on Bérard's proof for synchronous probabilistic cellular automata [3], especially the reduction in the number of possible inputs before a final coupling and the repeated trials in a growing region. Continuous time allows arbitrarily fast propagation. We use moving boundaries driven by Poisson clocks, disjoint intervals at decreasing time scales, and a final use of frozen-interval irreducibility in each trial. All estimates for these changes are proved below.

## 2. Clocks, propagation and coupling

The singleton alphabet case is immediate. Group $m$ consecutive original sites into a block, with $m$ at least the rule range $R$ and large enough for frozen irreducibility on one such block. Write $Q=|\Sigma|^m$. Through Section 6 lengths are in blocks. The final conditioning argument returns to the original sites.

Each proposal has a fixed window containing everything it may read or update. Use independent Poisson proposals at constant dominating rates, with independent marks to implement the local transition probabilities, including rejected proposals. Equivalently one can list finitely many deterministic local maps, one per input pattern and possible output, acting as the identity on other patterns, with the specified rates. Discard rules with empty update support and retain the original rule supports for frozen dynamics. Proposal decisions on a finite interval with fixed boundaries then use precisely the prescribed frozen rules when all other proposals are suppressed.

Group proposals on one block into a vertex stream and those using two consecutive blocks into the stream on their edge, according to the window. Superposition is implemented by a mark selecting a proposal type. Edge streams have identical rate $\lambda$ and mark distribution up to translation. Null proposals can make $\lambda>0$. All clocks are independent. On the line the local dynamics is well defined. To see this, an influence across $d$ successive edges within time $t$ requires proposals in chronological order along these edges. For a specified direction the expected number of such tuples is $(\lambda t)^d/d!$, by independence and the volume of the ordered time simplex. The nearest-neighbor geometry permits deletion of backtracking by taking first passages. For a fixed finite target there are just two incoming directions. Sending $d$ to infinity shows that each finite target almost surely needs only a finite random window of the initial state and clocks for each fixed finite time. The same argument compares finite and infinite constructions by using common clocks inside an interval.

For clarity, $\pi$ is invariant under spatial shifts by uniqueness on each ring, which follows from the mixing bound. It is invariant under the line dynamics as well. For a fixed target and time $t$, restrict to the target enlarged by $d$ blocks on either side and suppress crossings of the outer edges. On sufficiently large rings and on the line this changes the output probabilities by at most $2(\lambda t)^d/d!$. At fixed $d$ the restricted experiment uses only a fixed finite initial marginal, which converges. Pass to the ring limit in stationarity and then let $d\to\infty$.

Choose a fixed integer $v$ sufficiently large. Write $p(t)=\lceil vt\rceil$. For any fixed interval $J$ and $t\ge1$, delete all proposals across its two outer edges. In the resulting isolated interval the word on $J$ minus $p(t)$ blocks at each end agrees with that of **every** evolution using the same initial word and internal clocks there, except on an internal clock event of probability at most $C_1 e^{-b_1t}$. Indeed even arbitrary changes at the two end blocks have to traverse at least $p(t)$ internal edges to reach the retained part. Use the union bound and $d!\ge (d/e)^d$ (integrate $\log x$ up to $d$). For example $v>2e\lambda+2$ makes the ordered-path probability at most $2^{-p(t)}$ per side. The bound is independent of $|J|$. It also applies when $J$ stays inside a changing domain, with arbitrary events confined to the exterior and the endpoints. We call the absence of the two ordered paths the *shielding event*. It is checked solely from the internal clocks. Increase $v$ as necessary so that for a rate-$\lambda$ Poisson variable over time $t$, the probability of more than $vt$ rings is at most $e^{-b_1t}$, decreasing $b_1>0$ if necessary. This follows by the exponential moment $\exp(\lambda t(e-1))$ at parameter one.

**Interior comparison.** For two arbitrary initial states on $J$, the laws of any target inside the retained part at time $t$ for the isolated process are within
$$
 C_2(1+|J|)^k e^{-b_2 t} \tag{1}
$$
in TV. Extend the two words to a common ring of at most $C_3(1+|J|)$ blocks, large enough for the hypothesis, with an exterior margin of at least two blocks. By shielding the error in each comparison to the ring is at most $C_1 e^{-b_1t}$. Use the ring mixing bound twice (ring size in original sites) and take $b_2\le\min(b_1,\gamma)$. This also works for a subinterval embedded in larger dynamics with unrestricted internal clocks, including given exterior schedules as above. Increase constants freely in (1). Replacing the output by a cemetery symbol on failure of shielding costs at most another $2C_1e^{-b_1t}$ in the pairwise comparison.

For finite probability vectors $\mu_x$ indexed by finitely many inputs, one may couple all outputs to be equal in a subset $F$ of the alphabet with probability at least
$$
 \sum_{y\in F}\min_x\mu_x(y).
$$
Use the common subprobability on $F$ and sample from each normalized residual on the remaining event. If all vectors are within $\epsilon$ in TV of one of them, $\mu_*$, the sum is at least $\mu_*(F)-|F|\epsilon$, since a single coordinate differs by at most $\epsilon$. It is also at least $\mu_*(F)-n\epsilon$ for $n$ inputs, by bounding the pointwise deficit by the sum of positive deficits and summing over $F$. For two laws on the full alphabet the common mass equals $1-\|\mu_1-\mu_2\|_{\rm TV}$, with TV half the $\ell^1$ distance.

In any of these couplings one can fill in clocks or trajectories conditional on the coupled output. Indeed an event of positive probability can be sampled by repeating the original finite-time experiment until it occurs. Zero-probability outputs are never needed. For each fixed input the unconditional distribution of its clocks remains the prescribed one. All constructions below use finite random tables when the spatial region is finite, with independent uniform random seeds. The table sizes need not be practical.

## 3. The time slab and its moving boundaries

Let $T$ be a large integer. We specify the time scales here. Constants $D>1$ (an integer) and $P>0$ will be fixed below, independently of $T$. Put
$$
 t_i=\lfloor \sqrt T /D^i\rfloor,\quad i\ge0,\qquad
 r=\#\{i\ge0:t_i\ge T^{1/4}\},\qquad
 S=\sum_{i<r} t_i,\quad L=\lfloor T/(\log T)^P\rfloor,\quad t_*=S+L .
$$
Thus $S\le 2\sqrt T$ and $S=o(L)$. After $t_*$ run $n=\lfloor T/(s+u+1)\rfloor$ trials consisting of three successive periods of lengths
$$
 s=\lceil a_1\log T\rceil,\qquad u=\lceil a_2\log\log T\rceil,\qquad 1 .
$$
Here $a_1,a_2$ will be fixed sufficiently large. The slab ends at $t_*+n(s+u+1)$. Constants implicit in bounds are independent of $T$ for fixed choices of these parameters.

Use spatial cells of $W+2$ blocks, $W=100(v+1)T$. Each starts with a shrinking interval of $W$ blocks called a core, followed by two blocks of a growing gap. There is a boundary edge at each end of each live core. Use the following exact representation of the dynamics.

* Give each end of each core its own independent rate-$\lambda$ marked clock. While active it replaces the ordinary clock of the current boundary edge. At a ring, transfer the endpoint block of the core to the gap, with its present value, and then execute the marked proposal on the original edge, now inside the gap. This transfer occurs even for a null proposal.
* At time $t_*$ trim each core by exactly $\max(0,h-j)$ further blocks at an end with $j$ previous removals, where $h=\lceil 4v t_*\rceil$. Do this on both sides. At the start of the last unit of **each** trial transfer one additional block from each end into its gap. Deterministic transfers just reassign blocks, without changing spins. If any removal would leave fewer than two blocks, dissolve the core, passing all remaining blocks to the neighboring gaps and merging those gaps. In the case of a ring still execute its proposal on the original edge. The end clocks of a dissolved core cease to be used.
* All vertices and all nonboundary edges use their ordinary clocks. All boundary times, positions and dissolutions depend only on the independent end streams and the deterministic timetable.

To verify the law, on a finite periodic array of cells the active edge streams at any instant are distinct, with the same rates and marks as the original edges. Between deterministic changes the next event has the usual exponential race distribution. At an event or deterministic change the future increments of the assigned clocks are fresh by exponential memorylessness, as is also seen by restarting the independent races after each change. The same reasoning applies to the marked proposals on their edges before reclassification. Thus the spin process has exactly its original generator. Given the end streams, the still-used ordinary clocks have independent Poisson laws on their assigned space-time regions, since the assignment uses none of them. More explicitly, conditional on the end streams, each ordinary stream is restricted to deterministic disjoint time sets for the regions in which it is used, so independent increments apply.

In particular a core can be simulated first, independently of all other cores, using ordinary internal clocks and discarding blocks as scheduled. Its values at transfers are inputs to the gaps. Given those values and the end streams, the gaps have ordinary internal clocks and the specified admissions and boundary proposals. Group gaps that eventually merge and simulate each group separately. Their ordinary clocks and the cores' ordinary clocks are on disjoint regions of space-time.

This description also defines the slab on the line. In detail, the probability $p_T$ of dissolution of a given core tends to zero, since with probability $1-o(1)$ each end stream has at most $2vT$ rings over the slab, and the extra removals are at most $h+n$ per end. These events of dissolution are independent over cells. Almost surely every group of merging gaps is finite, bounded by surviving cores. On a ring of many cells one may couple any finite neighborhood to the line by matching its clocks up to and including surviving cores on both sides. The probability such cores are missing before the wrap tends to zero. On the other hand the usual ring dynamics converges locally for this fixed time by the ordered-path bound of Section 2. This proves equality of the two line kernels, for any initial configuration (extend larger and larger common initial windows to the rings).

We next couple the slab for all initial words, first in the cores and then in the gaps. Conditioning on end streams throughout leaves all the ordinary internal clocks available. The point of the asymmetric transfer rule is that no gap ever supplies a spin to a core.

## 4. Coupling all inputs in a core

Fix a surviving core and condition on its end streams. Assume at each end at most $vS$ rings up to $S$ and at most $v t_*$ up to $t_*$. The unconditional probability of violation tends to zero. The core at $t_*$ is then exactly the original core minus $h$ blocks per end.

**First $S$ units.** Within the fixed interval $I$ obtained by deleting $\lceil vS\rceil+2$ blocks at each end of the original core, we maintain a deterministic union of intervals on which all inputs agree except on a failure event. Call these intervals locked. Initially none is locked. We describe the update of this certificate and a coupling for one stage of integer duration $t=t_i$. All of $I$ remains internal to the core.

Choose a constant $0<\delta<1$ with $\delta\log Q<b_2/2$ and an integer $F>2v+3$. In every unlocked run of $I$, pack as many disjoint intervals of length $Ft$ as fit, starting at its left edge. For each such interval $J$ consider the isolated process and the central $\lfloor\delta t\rfloor$ output blocks (either rounding of the center). Record a cemetery symbol instead if shielding fails. By (1) and the common mass bound on the ordinary output words, a coupling over **all** input words on $J$ makes these outputs equal and noncemetery with failure probability at most
$$
 C_1e^{-b_1 t}+ Q^{\lfloor\delta t\rfloor} C_2(1+Ft)^k e^{-b_2t}
 \le C_4 e^{-b_4 t}
$$
for some $b_4>0$. Fill the internal clock tables conditional on this output. Use independent tables in the disjoint intervals. Use common ordinary clocks for every input everywhere else, including all edges between intervals.

For each input run the actual evolution with these clocks, using its word at the start of the stage to select the entry in each table. For a given original input this table index is determined by the previous stages, before using any randomness of this stage. Thus each marginal uses the correct independent clocks. The shielding condition on the selected internal clocks ensures that, on success, the true central words coincide for all inputs even with arbitrary action across the interval edges. This last point is why the failure symbol was included in the coupling.

For each old locked interval retain its interior after deleting $vt$ blocks from both ends, taking it empty if necessary. The internal clocks there and throughout that old interval are common, so by the ordered-path estimate the retained word stays locked except on an event of probability at most $C_1 e^{-b_1t}$ per old interval. This works simultaneously for all starting inputs. Declare the retained interiors and the new central intervals locked. The total failure probability through all stages is $o(1)$ by a union bound over at most $O(Tr)$ tests with $t\ge T^{1/4}$. The declared sets are deterministic even on failure.

Here is the count of residual freedom. Let $U_i$ be the unlocked length and $N_i$ one plus the number of unlocked runs before stage $i$. Erosion loses at most $2vt_iN_i$ locked blocks. The number of packed intervals is at least $U_i/(Ft_i)-N_i$, at most $U_i/t_i$. Each gains at least $\delta t_i/2$ for large $T$. Erosion alone does not increase the number of unlocked runs except possibly at the two outer endpoints of $I$. To account for these endpoints, keep the first and last blocks of $I$ permanently unlocked. This is automatic because new locked intervals have positive margins and initially all blocks are unlocked. Thus, for $\rho=\delta/(2F)$ and $C_5=2v+2$,
$$
 U_{i+1}\le(1-\rho)U_i+C_5t_iN_i,\qquad
 N_{i+1}\le N_i+U_i/t_i. \tag{2}
$$
Choose $A_0\ge4C_5$ and then an integer $D$ so large that $A_0/D\le\rho/2$ and $1/D\le1/4$. Since $t_{i+1}\le t_i/D$,
$$
 U_{i+1}+A_0t_{i+1}N_{i+1}
 \le (1-\rho/2)(U_i+A_0t_iN_i).
$$
There are at least $c_D\log T$ stages for a fixed $c_D>0$ and all large $T$, by the defining inequality for $t_i$. The initial potential is $O(T)$. Thus $U_r=O(T^{1-d})$ for some $0<d<1/2$. The surviving core outside $I$ at $S$ has only $O(S)$ blocks. On success the number of distinct words at $S$, as the original core input varies over all $Q^W$ possibilities, is at most
$$
 Q^{O(T^{1-d})}. \tag{3}
$$

**Next $L$ units.** The target at $t_*$ is padded by at least $vL$ blocks on each side inside the core just before the deterministic trim, hence throughout these $L$ units. Use (1) on the fixed interval consisting of the target and $vL$ blocks per side. Its internal ordinary clocks are unrestricted. Pairwise TV distances of the target laws, conditional on the end streams, are bounded by $C_6(1+W)^k e^{-b_2 L}$. Given the entire previous coupling, couple the target from all distinct current words by common mass, now using the **number of inputs** bound. On the success in (3) the failure probability is at most
$$
 Q^{O(T^{1-d})} C_6(1+W)^k e^{-b_2 L}=o(1)
$$
for any fixed $P$, since $T^{1-d}=o(L)$. This conditional construction preserves the ordinary future law for every input separately. Fill in the transferred values by the corresponding conditioned trajectories.

After the trim at $t_*$ run common clocks in the remaining core. Thus with probability $1-o(1)$ a given core survives and its entire word at $t_*$ and every subsequent value passed to either gap are independent of the choice of initial word, in the sense of one table constant over all inputs. Earlier transfers, including those made by the trim itself, may still differ.

## 5. Coupling in a growing gap

Consider a gap between two surviving cores with the preceding successful couplings and end count bounds. At $t_*$ the gap has exactly $M=2+2h=O(L)$ blocks. All subsequent admissions and marked events are fixed and common to every input. Condition on the core tables and end streams. The gap has grown monotonically, and its width remains $O(T)$ since it is contained in two neighboring cells and their intervening gap. Its conditional dynamics has independent ordinary internal clocks.

A trial is good for these schedules if both ends have at most $vs$ rings in the first period and $vu$ in the second, and neither has a ring in the last unit. Count these conditions on the original independent end streams, even if a core would later dissolve. Their indicators are independent across trials with probability bounded below by a constant $p_0>0$ for all large $T$ (the last condition has probability $e^{-2\lambda}$). With probability $1-o(1)$ at least $p_0 n/2$ trials are good, by the variance bound $n$ and Chebyshev's inequality. Intersection with the other high-probability events uses a union bound, so no independence after conditioning on success is needed.

We prove a uniform bound on pairwise TV contraction on a good trial, for arbitrary two starting words, conditional on the stated common boundary data.

**First period.** Let $J$ be the gap at the start. Use (1) to couple the two words at the end of this period on $J$ minus $vs$ blocks on each side. Its entire interior has ordinary clocks. Admissions may affect endpoints but cannot spoil the shielding comparison. For $a_1>(k+1)/b_2$ and large $T$ the cost $C(1+O(T))^k e^{-b_2s}$ is less than $1/2$. Thus with probability at least $1/2$ the central interval agrees. The remaining left and right strips each have length between $vs$ and $2vs$, including the newly admitted blocks. All these intervals are much longer than $2vu$ since $M$ grows faster than $\log T$ and $u=o(s)$.

**Second period.** On success take the partition at the start of the second period into the left strip, the agreed central interval and the right strip. Target the interiors of **all three** after deleting $vu$ blocks per end from each. For each input the joint output law on these targets differs by at most $3 C_1 e^{-b_1u}$ from the product of the three isolated laws. Use the same internal clocks in those three fixed intervals and the union bound for shielding. The central isolated laws coincide because their initial words coincide. Each strip contributes pairwise TV at most $C_2(1+2vs)^k e^{-b_2u}$ by (1). The product-law TV is bounded by the sum, by coupling the factors independently. For $a_2>(k+1)/b_2$ and large $T$ the resulting pairwise distance, including both comparison errors, is less than $1/2$. Couple the joint targets and fill in the rest conditionally. With conditional probability at least $1/2$ the only possible discrepancies now lie in four intervals of total length at most $8vu$ (six deleted margins and at most $2vu$ admissions).

**Last unit.** A fresh block from each core is admitted at the start. These two guards already agree, and no further end rings occur during this unit. We give a uniform lower bound for matching the remaining four intervals, denoted together by $E$. Every block of $E$ has both neighbors within the gap, thanks to the guards. The agreement outside $E$ must also be preserved.

Divide the unit into halves. First set all even-indexed blocks in $E$ to a fixed standard word, then all odd-indexed ones. In each half, for its active blocks allow exactly their private proposal types, namely all rules updating only sites of that block, even when reading neighbors. Require the event that all other proposal types whose windows meet $E$ or its immediate neighbors are silent. This event is used only for a lower bound on the coupling probability. All proposals still have their original marginal laws. One can use the separate thinned streams of Section 2 for this operation. All relevant private proposals are present, since their windows are inside the gap. The neighbors of active blocks are frozen in that half. Their private streams are disjoint, and a rule reading a neighboring block can read no other active block. For any frozen exterior and starting word the probability of reaching the standard word in a half unit is bounded below by a constant $p_*>0$. Indeed there is a finite allowed path by irreducibility, there is positive probability of one specified proposal in each of successive disjoint time slots along that path and no other private proposals, and only finitely many words and relevant boundary values occur.

The total rate to silence is at most $C_7 |E|$ by locality. Use separate clocks in the two replicas for the constrained streams and common clocks on the untouched remainder. On the prescribed events no outside discrepancy arises and no second-half active update changes an even block. Both replicas agree everywhere with probability at least $e^{-C_8 |E|}$ for a fixed constant $C_8$, by multiplying the silence probabilities and the private bounds in both copies. This proof also applies when some prescribed starting words already agree.

Combining the three periods gives a success probability at least $\tfrac14 e^{-8 C_8 vu}\ge(\log T)^{-b_3}$ for some fixed $b_3>0$ and large $T$. On bad trials with unequal starting words any coupling is allowed. After agreement of the whole gap at a trial boundary, use common clocks forever. Consequently for schedules with enough good trials, each pair of inputs at $t_*$ has final TV distance at most
$$
 (1-(\log T)^{-b_3})^{p_0 n/2}
 \le \exp[-c_8 T/(\log T)^{b_3+1}]. \tag{4}
$$
Only a pairwise coupling has been used to establish (4). Now choose $P>b_3+2$. None of the constants needed for $b_3$ depended on $P$, since only the width upper bound $O(T)$ and $M/\log T\to\infty$ were used. The common mass estimate over $Q^M$ inputs gives a *single* coupling of final gap words, with failure probability bounded by $Q^M$ times (4), which tends to zero. Use a fresh seed for this coupling. Earlier admissions can be simulated by ordinary gap clocks up to $t_*$ for each initial word. Conditional on the cores the later coupling has the correct marginal for every gap input at $t_*$. No conditioning on each other’s gap outcomes occurs.

The argument defines local random maps even on failures. Simulate each core using its own seed, including its end streams. For dissolved cores or unsuitable schedules one may use ordinary conditional clocks. For each group of eventually merged gaps use a seed at its leftmost gap, distinct from all core seeds. Given the neighboring and intervening core tables, use the good-case construction above for a single unmerged gap with suitable data, and ordinary internal clocks otherwise. This choice is made from schedules and core tables alone. The conditional kernels for every fixed initial word are correct in either case. All final values in the group depend only on that seed, the initial gap words, and the participating cores including the two surviving boundary cores. The seed can supply countably many uniforms.

All choices can be measurable, for instance by lexicographically ordering finite words and using the common-mass construction, whose probabilities are integrals of measurable finite-clock experiments over independent seeds. This proves that a fixed gap between consecutive original cores has, with probability $1-o(1)$, surviving neighbors and a final output constant over all initial configurations.

## 6. Exponential stopping radius

Index cells by $z\in\mathbb Z$, with the initial gap to the right of core $z$ in cell $z$. For a requested output cell $z$ inspect cells from $z-1$ to the left until a surviving core is found, and from $z+1$ to the right until a surviving core is found, including $z$ itself in the inspected interval. Let $R_z$ be the maximum of the distances to these two survivors. In this search survival means solely absence of dissolution. All relevant seeds, including those for the groups of gaps meeting cell $z$, are inside the inspected interval. Indeed a surviving core retains at least two of its own blocks, and no group can cross it. The construction therefore supplies a table for the output cell as a function of the initial cell words in that interval. Define $J_z$ to be empty if this table is constant and otherwise the entire inspected interval of cell indices.

For $j\ge1$,
$$
 \Pr(R_z>j)\le 2p_T^j,\qquad \Pr(J_z\ne\varnothing)=o(1).
$$
The first assertion uses independent core schedules. For the second, with probability tending to one the three cores $z-1,z,z+1$ survive and couple, and both intervening gaps couple, by Sections 4 and 5. These suffice for constancy even though the final cell can contain pieces of both gaps. In particular, by Cauchy–Schwarz and the uniform second moment of $R_z$ for $p_T\le1/2$, $\mathbb E|J_z|=o(1)$. Fix $T$ so large that $\sup_z\mathbb E|J_z|<1$ and $p_T<1/2$. By the exponential tail and $|J_z|\le 2R_z+1$, there exists $\eta>0$ with
$$
 \beta=\sup_z\mathbb E\sum_{w\in J_z} e^{\eta |w-z|}<1,\qquad
 B_0=\sup_z\mathbb E e^{\eta R_z}<\infty .
$$
For example the expectations at zero increase by at most
$\mathbb E[(2R_z+1)(e^{\eta R_z}-1)]$, uniformly tending to zero by geometric summation.

Stack independent copies of this slab backwards in time, collecting all seeds at a given cell into one independent column. Start with $\mathcal P_0=\{z\}$ and let $\mathcal P_{d+1}$ be the union of $J_y$ for $y\in\mathcal P_d$ in the next fresh slab. The sets are finite at every depth. At each depth reveal only the seed components for that slab, even at spatial columns previously visited. Thus the full current slab is independent of the set of its requested cells. By independence from the previously inspected slabs, the triangle inequality, and counting repeats as an upper bound,
$$
 \mathbb E\sum_{y\in\mathcal P_d}e^{\eta|y-z|}\le\beta^d .
$$
Hence the search terminates almost surely, since $\Pr(\mathcal P_d\ne\varnothing)\le\beta^d$. The resulting output is evaluated forward through the inspected tables, with no need for any earlier input. The probability that any query reads a column at cell distance at least $j$ from $z$ is at most
$$
 \sum_{d\ge0}\mathbb E\sum_{y\in\mathcal P_d}
   e^{\eta(|y-z|-j)} B_0
 \le \frac{B_0 e^{-\eta j}}{1-\beta}.
$$
This includes inspections for tables that turn out to be constant. Within a slab use the stated nearest-survivor search and finite table evaluations, so deciding if an inspection leaves a given ball requires no data beyond that ball.

This gives local stopping certificates.

The outputs on any finite set have law $\pi$ there. To see this, start an independent $\pi$ configuration $d$ slabs in the past, and apply the same random maps. Stationarity and the correct slab kernel give law $\pi$. The outputs coincide with the constructed ones if the finitely many searches terminate within $d$ slabs, an event of probability tending to one.

The grid can now be converted to columns at original sites by placing each cell's seed column at its leftmost site, using constant columns elsewhere. Taking the greatest distance in original sites queried in the search for a given site (including its own cell seed) gives the claimed $D_j$ and constants $L_0,b>0$ by the fixed cell length. For a prescribed radius, the event of termination without ever requesting data outside that radius is a countable union over finite termination depths, each test using just the prescribed columns. Taking successive differences yields the local events for each exact radius. These certificates are simultaneous for all sites off a null set. This proves step 1.

## 7. A refresh and an exchange under conditioning

Return to original sites. Write $Z$ for the sample of Section 6. The coding tail bound is $\Pr(D_j\ge r)\le L_0e^{-br}$.
Use bounded-rate independent Poisson proposals, thinned by independent uniform marks, for all translated rules. All auxiliary randomness below is independent of the initial coding columns. The line evolution is well defined by Section 2. By stationarity, evolving $Z$ for time $\tau>0$ gives $Y$ with law $\pi$.

Use translation invariance to take $B=[1,\ell]$ and $M=\lfloor\ell/d\rfloor$ consecutive disjoint cells of length $d=2q+6R+2$, starting at 1. In each cell use its central $2q$ sites $H$ for a trial and let its cut be the edge through the middle of $H$. Take the integer $q$ sufficiently large for frozen-interval irreducibility and for the estimate below. For each trial, call the proposal processes whose nonempty update support lies inside $H$ its internal processes. Call the trial isolated if all **other** proposal processes whose read/update windows intersect the $R$-neighborhood of $H$ have no proposals during the last time interval. The sets of processes used by different trials are disjoint, including the internal processes. Isolation events are independent, with failure probabilities tending uniformly to zero as $\tau\downarrow0$ for fixed $q$.

On isolation, all inputs needed outside $H$ for the internal processes are frozen. No external process reads or changes $H$. Replace the internal proposal realization on such a trial by a sample from its time-$\tau$ kernel $K_e(z,y)$ for initial word $z$ and frozen exterior $e$. There are finitely many relevant exteriors. Every entry is positive, since any prescribed path of positive-rate transitions has positive probability in positive time. With $Q_0=|\Sigma|^{2q}$ and $0<\alpha<\min(1,Q_0\min_{e,z,y}K_e(z,y))$, write
$$
K_e(z,y)=\alpha/Q_0+(1-\alpha)K'_e(z,y)
$$
for a stochastic kernel $K'_e$. Use an independent Bernoulli variable of parameter $\alpha$ and independent random marks to sample this decomposition. Success means a uniform output on $H$ independent of all initial spins. Nonisolated trials use the original proposals. This replacement leaves the final law unchanged by independence and the isolation condition.

Preassign all proposals to columns by the leftmost site of their windows, and the extra trial variables to the leftmost site of $H$. They all lie inside their own cells whenever they occur in the trial tests or internal processes.

### Two replicas and exchange

Write $\lambda_0$ for the joint independent input law, including the coding columns and all last-interval randomness. On two copies take the probability law
$$
d\mathbb Q=\frac{\mathbf1\{Y^1_B=Y^2_B\}}{\pi(Y^1_B)}\,d\lambda_0^1 d\lambda_0^2
$$
where $\pi(y_B)$ denotes the cylinder probability. Full support makes the denominator positive. For any fixed first input the integral of the density over the second is one, and the same holds in reverse. Equivalently, draw $B$ once and condition two independent replicas on it. Each full input marginal is exactly $\lambda_0$.

Call a trial successful if both copies are isolated and both use their uniform branch. Let $U$ be the union of **all** successful trial intervals $H$. A cut is admissible if its trial is successful and for each $j\notin U$ both coding intervals $[j-D_j^i,j+D_j^i]$, $i=1,2$, lie on the same side of this cut as $j$.

When there is at least one admissible cut, exchange the two replicas' entire input columns strictly to the right of the leftmost admissible cut. Otherwise do nothing. This map preserves $\mathbb Q$. To verify it, first fix an admissible cut. Its isolation tests in both copies remain true, because all processes tested there are silent in both copies. Its internal proposals are unused. Its two uniform marks and success indicators stay on the left and still determine its two outputs. Other trials have their tests, processes and extra variables either retained or exchanged as a whole. Hence $U$ is unchanged.

For every $j\notin U$, the certificates determining its two initial spins and radii are either both retained or exchanged. No spin from $U$ is used in computing the final law outside $U$, since those holes are isolated and have uniform outputs. Outside the cut trial no effective proposal crosses the cut, and the trial's outputs coincide in both copies throughout $H\subset B$. Consequently the final outcomes are retained on the left and exchanged on the right, with the same common $B$.

The complete set of admissible cuts is unchanged, since it depends only on $U$ and the two radii at each site outside $U$ in a symmetric way. These facts hold up to null sets, which can be discarded simultaneously for all finitely many fixed swaps since each preserves $\lambda_0^1\otimes\lambda_0^2$. For each choice of cut $i$ and word $w$ let $E_{i,w}$ be the event of common word $w$ and selection of $i$, including an identity choice for no admissible cut. Write $S_i$ for the corresponding fixed swap. We proved $S_i^{-1}E_{i,w}=E_{i,w}$ up to null sets. Thus for every measurable event $F$, the product measure of $S_i^{-1}F\cap E_{i,w}$ equals that of $F\cap E_{i,w}$. Multiply by $1/\pi(w)$ and sum over $(i,w)$. This proves the assertion. Only the set of admissible cuts must be preserved by the exchange. The sufficient tests used to estimate their probability next need not be invariant.

## 8. Probability of no admissible cut

For one copy call a cut bad if **any** site outside its own $H$ has a coding interval crossing the cut. The probability that at least $M/8$ cuts are bad is $O(e^{-c\ell})$ for sufficiently large fixed $q$. Here and below finitely many small $\ell$ are absorbed in the constants. Indeed, the probability that a witness lies outside $[1-\ell,2\ell]$ is at most $2L_0 e^{-b\ell}/(1-e^{-b})$ by summing the tails.

For the remaining witnesses the radii $r$ are at least $q$. Select a disjoint subfamily of their coding intervals greedily by decreasing radius. Every discarded interval intersects a selected interval of equal or larger radius, hence is contained in its triple dilation. As the distinct cut midpoints are spaced at least one apart, a triple dilation contains at most $6r+1\le7r$ cut midpoints. Thus on the indicated obstruction event, in the absence of a distant witness, the selected radii sum to at least $M/56$.

For any fixed disjoint family with prescribed centers and radii, independence of the local stopping events bounds the probability by $\prod_r L_0 e^{-br}$ with multiplicity. By exponential weighting, a union bound over choices of centers and radii, dropping the disjointness constraint **after** bounding each event, gives
$$
 e^{-bM/112}\left(1+\sum_{r\ge q} L_0 e^{-br/2}\right)^{3\ell}.
$$
Since $M\ge \ell/(2d)$ for $\ell\ge 2d$, choose $q$ large enough that $3\sum_{r\ge q}L_0 e^{-br/2}< b/(448d)$. Since $\log(1+x)\le x$, the displayed bound is then at most $e^{-b\ell/(448d)}$. This proves the estimate.

Choose $\tau>0$ small enough that the chance of isolation failure in a trial is at most $1/64$. Writing $F_0$ for the failure count, independence gives $\mathbb E[2^{F_0}]\le(1+1/64)^M$. Thus the probability of at least $M/8$ failures is at most $2^{-M/8}(1+1/64)^M$, which decays exponentially since $(1+1/64)^8<2$. Under $\mathbb Q$, a union bound over both copies for these two estimates shows, except with exponentially small probability, there are at least $M/2$ trials isolated in both copies and bad in neither copy. Call this collection $G$. It is measurable from the initial coding columns and isolation tests.

Condition on these columns, the isolation tests, all proposals, all trial variables outside $G$, and the common $B$ word. Before conditioning on the final word, under the product input law all split samplers in $G$ are independent, and each affects only its own interval. For fixed common word $w$, the two conditions $Y_B^i=w$ are the intersection of the local output tests on each trial in $G$ with a condition determined by the already fixed data. On that intersection the density defining $\mathbb Q$ is the constant $1/\pi(w)$. Hence the split indicators there remain conditionally independent across trials and copies, with probabilities $\alpha/(Q_0 K_e(z,y))\ge\alpha/Q_0$ of the uniform branch.

A simultaneous success in $G$ ensures admissibility because that hole is omitted from the tests and no site outside it crosses. Thus the remaining failure probability is at most $(1-(\alpha/Q_0)^2)^{M/2}$. In total
$$
 \mathbb Q(\text{no admissible cut})\le C e^{-c\ell}.
$$

## 9. Conditional information and uniformity

Under $\mathbb Q$ the word $(Y_A^1,Y_B^1,Y_{C'}^2)$ has law $\pi_B\pi_{A|B}\pi_{C'|B}$. The first output after the exchange has law $\pi$ and agrees with that word on the three blocks whenever there is an admissible cut. Thus the TV distance between the true joint law and the conditional product is bounded by $C e^{-c\ell}$, uniformly in the exterior lengths.

Use this estimate first for single-site exteriors and denote the actual TV distance by $\epsilon$. The two laws have the same $(B,C')$ marginal. Draw that marginal once and couple the two versions $X,\widetilde X$ of the left site optimally conditionally on it. Their disagreement probability is $\epsilon$, by summing the conditional TV distances. Their conditional entropies given $(B,C')$ differ by at most
$$
 h_2(\epsilon)+\epsilon\log|\Sigma|,\qquad
 h_2(x)=-x\log x-(1-x)\log(1-x).
$$
Indeed the entropy of either given the other and the common data is bounded by first specifying disagreement, then specifying the symbol on disagreement. Apply the entropy chain rule in both directions. The difference of the two conditional entropies is the single-site endpoint CMI $f(\ell)$, since the conditional product gives $H_\pi(A\mid B)$. We have $h_2(x)\le x\log(1/x)+x\le 3\sqrt{x}$ on $[0,1]$ by continuity and $\log y\le y-1$ applied to $1/(1-x)$ and $1/\sqrt{x}$. Hence $f(\ell)\le K_1 e^{-\kappa\ell}$ for some $K_1,\kappa>0$.

Finally the entropy chain rule, adding the nearest sites first on both sides, gives
$$
 I_\pi(A:C'\mid B)=\sum_{i=0}^{|A|-1}\sum_{j=0}^{|C'|-1} f(\ell+i+j)
 \le \frac{K_1e^{-\kappa\ell}}{(1-e^{-\kappa})^2}.
$$
Indeed if $H_n$ is the entropy of $n$ consecutive spins then $f(n)=2H_{n+1}-H_n-H_{n+2}$ by stationarity, and the double sum telescopes to the four defining block entropies. This proves the theorem. $\square$

## Context and references

Gopalakrishnan [1, §§4–5 and Appendices C–D] poses the motivating question and analyzes obstructions including string order and a class of binary hidden Markov laws. Travers [2, Theorem 2] proves exponential entropy-rate convergence under path mergeability. Neither a hidden-state bound nor a representation of conditional dependence by a product observable enters the proof above. Bérard [3, §1.3 and Lemmas 5–9] supplies the discrete-time precedent for the coupling strategy and discusses the continuous-time propagation obstacle. A related space-time Gibbs theorem of Douglas and Mghirbi [5, Theorem 3.1] concerns strictly positive synchronous cellular automata. The recovery argument of Rosa-Ruiz et al. [4, Theorem 3.3] assumes frustration-freeness. Here stationarity is used for the complete evolution only. Bakshi et al. [6, Theorem 1.2] treat high-temperature quantum Gibbs states. The citation list identifies background and methodological precedents. No result from these sources is required as a black box.

1. Sarang Gopalakrishnan, *Thermodynamic cost of locally maintaining a steady state*, [arXiv:2610.38925v1](https://arxiv.org/abs/2610.38925v1), 2026.
2. Nicholas F. Travers, *Exponential Bounds for Convergence of Entropy Rate Approximations in Hidden Markov Models Satisfying a Path-Mergeability Condition*, [arXiv:1211.6181v2](https://arxiv.org/abs/1211.6181v2), 2014 revision.
3. Jean Bérard, *Coupling from the past for exponentially ergodic one-dimensional probabilistic cellular automata*, [arXiv:2106.07219v2](https://arxiv.org/abs/2106.07219v2), [doi:10.1214/23-EJP1013](https://doi.org/10.1214/23-EJP1013).
4. Paul Rosa-Ruiz, Matteo Scandi, Ángela Capel and Álvaro M. Alhambra, *Static features from mixing in short- and long-range Lindbladians: Markov property and correlations*, [arXiv:2610.36058](https://arxiv.org/abs/2610.36058); [arXiv:2606.28054v2](https://arxiv.org/abs/2606.28054v2), 2026.
5. Seth Douglas and Nidhal Mghirbi, *Exponential ergodicity and the space–time Gibbs states of one-dimensional probabilistic cellular automata*, version 1.3.1, [doi:10.5281/zenodo.24793263](https://doi.org/10.5281/zenodo.24793263), December 2026.
6. Ainesh Bakshi, Allen Liu, Ankur Moitra and Ewin Tang, *A Dobrushin condition for quantum Markov chains: Rapid mixing and conditional mutual information at high temperature*, [arXiv:2510.08542v1](https://arxiv.org/abs/2510.08542v1), 2025; see also [arXiv:2610.11235](https://arxiv.org/abs/2610.11235), [arXiv:2605.16904](https://arxiv.org/abs/2605.16904), [arXiv:2510.11424](https://arxiv.org/abs/2510.11424), [arXiv:1206.4983](https://arxiv.org/abs/1206.4983), and [arXiv:2602.14618](https://arxiv.org/abs/2602.14618).
