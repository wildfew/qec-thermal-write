# Exact thermal encoding of three-dimensional quantum memories with unknown write noise

**Qiwei Zhang and Weijian Liu**

## Abstract

Passive quantum memories can have long equilibrium lifetimes once their stabilizer syndromes follow the Gibbs law. An unobserved noisy write can disrupt that law across the entire register. We give a perfect sampler for the pre-write syndrome of an already encoded state, using reference trials of a write process with unknown, independent bounded-support Pauli faults. Connected components of a decoding history represent the full Gibbs law. A nonnegative extension implements inverse noise convolution through Bernoulli factories. For the native recursive code of Balasubramanian, Davydova, and Lin and the Cartesian nested layer codes of Yuan, one matched noisy write prepares the exact Gibbs syndrome in an expected linear number of local reference calls, which is optimal. At inverse temperature $\beta$, the worst-case admissible rate has order $e^{-\beta B_*}$, where $B_*$ is the largest number of checks a single allowed fault label can flip. The entire logical register retains a stretched-exponential lifetime under local Davies dynamics. If the final rate changes outside the reference trials, the worst-case syndrome error in total variation approaches one.

<a id="sec-introduction"></a>
## I. Introduction

A passive quantum memory stores an encoded state under continuous contact with a thermal bath and uses recovery at readout [1]. The four-dimensional toric code provides a landmark model of thermal self-correction [2, 3]. Two-dimensional local stabilizer Hamiltonians face an energy-barrier obstruction [4]. The three-dimensional constructions of Balasubramanian, Davydova, and Lin (BDL) [5] and Yuan [6] give a different regime. Both admit stretched-exponential storage bounds when the initial syndrome is sampled from the Gibbs law. This initialization must produce the equilibrium distribution of defects while preserving an arbitrary logical state, including its entanglement with a reference.

Several approaches to Gibbs preparation use structure beyond geometric locality. Bergamaschi, Gheissari, and Liu use controlled block dynamics to prepare within-sector Gibbs states under local correctability and sparse metacheck hypotheses [7]. Code Swendsen–Wang gives global Gibbs sampling under a matroid hypothesis and covers the four-dimensional toric code [8]. Thermal-phase encoding circuits relate approximate local preparation to correlation decay [9]. The decoder of BDL already yields connected histories for the Peierls argument of Ref. [5]. Here we use the local decoding tables to enumerate the legal syndrome space by compatible history components. For a growing seed, we sample before testing seed legality and retain the rare legal syndromes with nonzero seed. This construction uses the physical check list and the local decoding tables as its input.

An intended thermal write can be implemented by choosing a syndrome and applying its Pauli representative. Even for independent checks, adding a small fixed error rate to each check biases the full distribution. If the Gibbs bit rate is $u<1/2$ and the independent write-flip rate is $p>0$, the probability of an all-one string of length $m$ is larger than its Gibbs probability by the factor $[1+p(1-2u)/u]^m$. The required pre-write law is obtained by applying the inverse of the syndrome-noise convolution to the target Gibbs distribution. Inverse Pauli kernels generally have signed coefficients. Probabilistic error cancellation and spacetime noise inversion use signed weights to construct unbiased estimates of observables [10, 11, 12, 13]. Here the inverse has to give an ordinary probability law over physical write instructions.

We represent the action of the inverse by nonnegative polymer weights and generate those weights from Pauli probe outcomes through Bernoulli factories. A reference trial can use the complete write layer even when individual faults overlap and are inaccessible in isolation. With matched reference and final noise, the written syndrome is exactly Gibbs. The admissible fault rate has the same low-temperature exponent as the positivity limit for an individual fault that flips the maximum number of checks. For the two code families, a local-stochastic estimate along the write path controls logical faults, and stability of the native decoders transfers the Gibbs preparation guarantee to the full logical register.

[Theorems 1 and 2](#thm-gibbs) give sampling guarantees under explicit history and access assumptions. [Theorem 3](#thm-lifetime) uses the native decoders of Refs. [5, 6]. [Section VII](#sec-lower-bounds) gives the local-call lower bound, the low-temperature threshold comparison, and the obstruction when the final fault law changes after the trials. The [proof guide](#proof-guide) lists the ingredients for each result.

<a id="sec-model"></a>
## II. Write model and guarantees

Let $S_j$ denote the commuting checks of an $N$-qubit Calderbank–Shor–Steane (CSS) code [14, 15]. We use the physical check list, including its redundancies, and measure energy in units of a single violated check. The Hamiltonian and Gibbs syndrome law are
$$
H=\sum_j (I-S_j)/2,\qquad
\pi_\beta(s)=Z_\beta^{-1}e^{-\beta|s|}\quad (s\in\mathcal S),
\tag{1}
$$
where the legal syndrome space $\mathcal S=\operatorname{im}S$ is the image of the Pauli syndrome map $S$. All binary sums are modulo two. We use $q=e^{-\beta}$ throughout. Each legal syndrome eigenspace has the logical dimension $2^k$. The isometry $V$ encodes the $k$-qubit logical register into the zero-syndrome subspace. Its input can be entangled with an external reference. Fix a Pauli recovery representative $R(s)$ with $S(R(s))=s$ and $R(0)=I$.

**Final write.** The protocol draws a classical syndrome $T$ and applies $R(T)$ as a layer of single-qubit Paulis. The net fault after the desired operation has Pauli label $E=\sum_i E_i$ modulo phase. Each label is independent, with support in a known $W_i$ of size at most a constant $h$. Each qubit belongs to at most a constant $H_0$ of these supports. The laws of $E_i$ are unknown and can differ across locations, with $\Pr(E_i\ne0)\le p_0$ for a known positive design cap $p_0$. Individual Pauli labels may have zero probability. Let $B_*$ be the maximum of $|S(a)|$ over Pauli labels $a$ supported on any one $W_i$. It is uniformly bounded for bounded check degree. A bounded-depth, bounded-fan-in Clifford write circuit with independent internal Pauli faults gives such a decomposition after propagation through the ideal circuit. The effective laws must be the same for all programmed $T$ and independent of the logical input and reference observations. The final fault is fresh and remains unobserved. This is an active preparation stage on an already encoded input. The final syndrome is $S_{\rm f}=T+S(E)$.

**Reference access.** A reference trial uses fresh faults from the same process, with a known ideal operation. Trusted Pauli eigenstate preparation and Pauli readout give the commutation sign of a specified constant-support Pauli with the trial fault, after accounting for the known ideal action. For a Clifford circuit one can prepare product eigenstates for the pulled-back Pauli on its input support. Trials may probe the whole process. With independently accessible local faults they may instead query individual locations. All reference trials can take place before the logical state occupies the register. The parallel-round bounds require independent outcomes for simultaneous compatible probes, as specified in [Section V](#sec-complexity). [Appendix C](#appendix-c) extends the model to stable state preparation and measurement errors with identifiable probe axes and a positive contrast bound.

<a id="fig-write"></a>

![Three panels show the decoding history, the reference-trial factories, and the single physical thermal write followed by storage.](figures/thermal-write.svg)

**Figure 1. Thermal encoding with matched reference trials.** (a) Local constraints give a polymer representation of legal syndromes. (b) Local parity probes supply the means used by the inverse-convolution factories. (c) The marked perfect sampler draws $T$. The write $R(T)$ followed by the fresh fault $E$ gives the full Gibbs syndrome law. Passive storage begins after this write.

<a id="thm-gibbs"></a>
**Theorem 1 (Perfect sampling from local histories).** Suppose the legal syndromes are in bijection with binary histories $x$ of $M$ bits under projection to their designated finest-level syndrome $s$. Assume that the local constraints have bounded scope and incidence, each accepts the all-zero assignment, and $|x|\le C|s|$ for a size-independent constant $C$. Then at sufficiently large fixed $\beta$ there is a perfect sampler for $\pi_\beta$ using an expected $O(M\log(2M))$ graph and local-table operations. The same conclusion holds when a polynomial-time seed legality test is needed, provided the relaxed histories still have a one-to-one finest-level projection and the weight bound, and each component containing a nonzero seed bit contains $\Omega(\log M)$ nonzero finest-level bits.

<a id="thm-noisy-write"></a>

**Theorem 2 (Perfect thermal encoding under unknown write noise).** Assume the histories of Theorem 1, bounded check weights and qubit degrees, and the write and reference model above. At sufficiently large $\beta$ there is a constant $c_{\rm w}>0$, independent of $\beta$ and system size, such that $p_0\le c_{\rm w}e^{-\beta B_*}$ suffices for a perfect sampler of a pre-write law $\nu$ satisfying

$$
T\sim\nu,\quad T\ \text{independent of the final }E
\quad\Longrightarrow\quad T+S(E)\sim\pi_\beta .
$$

The sampler uses an expected $O(M)$ local reference calls with separately accessible locations, or $O(\log(2M))$ whole-write rounds with independent compatible probes. In both cases it uses an expected $O(M\log(2M))$ graph and local-table operations and time comparisons.

**Computation model.** In Theorem 2, $M$ counts the extended history graph and the support table. Known design probabilities are exactly sampleable or specified by computable rational enclosures. For both sampling theorems, if those enclosures can be computed in polynomial bit time, a fixed-budget sampler attains total variation (TV) error at most $\varepsilon$ with $\operatorname{poly}(M,\log(1/\varepsilon))$ bit operations. [Section V](#sec-complexity) gives interface-specific costs. [Section VII.A](#sec-call-bound) identifies a matching low-temperature exponent for the uniform rate cap.

<a id="thm-lifetime"></a>
**Theorem 3 (Whole-register lifetime).** For BDL's native recursive tower with geometric embedding as in Secs. 3–5 of Ref. [5], and Yuan's Cartesian nesting of layer-code seeds in Theorem 11 of Ref. [6], take the thermal write of Theorem 2. At each sufficiently large fixed $\beta$ and sufficiently small fixed $p_0$, there is a recovery channel $\mathcal D$, independent of the storage time, such that for sufficiently large $N$,
$$
\sup_{0\le t\le e^{cD_N}}\,
\frac12\|\mathcal D\circ\Phi_t^\beta\circ\mathcal W-\mathrm{id}_L\|_\diamond
\le \varepsilon+e^{-c'D_N}.
\tag{2}
$$
Here $\mathcal W$ is the complete thermal-writing channel, $\Phi_t^\beta$ is the storage semigroup, and $\mathrm{id}_L$ is the identity on the entire logical register. The exponents are $D_N=N^\eta$ for some $\eta>0$ in BDL and $D_N=L_0^{D-2}\log L_0=\widetilde\Omega(N^{(D-2)/D})$ for Cartesian nesting of dimension $D\ge3$ and seed linear size $L_0$. The bath can be a native single-qubit Pauli bath with Metropolis, Glauber, or fixed-spectrum Ohmic rates [16, 17, 18]. The result also holds for the local coherent Davies model in [Appendix E](#appendix-e). One may take $\varepsilon=0$ with perfect sampling. The bound also controls the entanglement infidelity for a maximally entangled state of the complete logical register and an equal-dimensional reference [19, 20]. For Yuan's three-dimensional codes, this protects all $\widetilde\Theta(N^{1/3})$ encoded qubits at once.

<a id="sec-histories"></a>
## III. From coarse-graining histories to the full Gibbs law

The legal syndrome constraint is global when imposed directly on the check bits. A decoding history supplies auxiliary variables with local compatibility tests. Weight contraction then gives a sampling penalty for large connected components. For example, if a check list has $J$ disjoint nonempty parity relations, independent check proposals with violation probability $q/(1+q)$ satisfy all of them with probability at most $(1+q)^{-J}$. A parity on $b\ge1$ bits is even with probability $[1+((1-q)/(1+q))^b]/2\le1/(1+q)$. The history construction samples in its constrained representation directly.

Make a graph by turning the scope of each local history constraint into a clique. For a history $x$, restrict its support to one connected component $K$ in this graph. Each constraint sees either its original input or zero, so the restriction is still a satisfying history. Conversely, components separated by at least one unoccupied vertex can be combined. Call a connected nonempty support a *polymer* if putting ones on it and zeros elsewhere satisfies the local constraints. This gives an abstract polymer model [21]. Compatible collections of polymers are disjoint with no edge between them. Each polymer contributes a finest-level syndrome $\tau_K$, and its activity is $w(K)=e^{-\beta|\tau_K|}$. The bound $|K|\le C|\tau_K|$ beats the exponential growth in the number of connected sets at large enough $\beta$. Low-activity bounds also underlie efficient sampling by contour expansions and polymer dynamics [22, 23]. The perfect sampling proof in [Appendix D](#appendix-d) does not require listing all connected sets and adapts the anchored proposals of Blanca, Cannon, and Perkins [24].

In the BDL tower, the local decoding step in each CSS sector gives a correction $f_i$ and a legal coarser syndrome $s_{i-1}$ from the finer $s_i$, with
$$
s_i=\delta_i^1 f_i+\mathcal F_{i-1}^2s_{i-1},\qquad
|s_{i-1}|\le \rho_i|s_i|,\qquad \rho_i\in\{1/2,1\}.
\tag{3}
$$
The replication half-step has $\rho_i=1/2$, the dual half-step has $\rho_i=1$, and the two sectors exchange the half-steps. The local image and cleaning arguments in [Appendix A](#appendix-a) establish these maps for legal syndromes of every weight. Recording their finite tables and the cochain identities gives a unique history. A correction bit that is one must read a nonzero input bit and each input bit influences at most a constant number of outputs. Together with contraction over pairs of levels, this gives $\sum_i(|s_i|+|f_i|)\le 4(1+b)|s_{\rm top}|$ for a constant $b$. Each pair of replacements at least doubles the number of qubits, and the checks have bounded degree. Thus $M=O(N)$.

In Yuan's Cartesian tower, the forward half-step cleans the $X$ blocks with the prescribed transport bound and then minimizes terminal weight in each $Q$ block. The dual half-step uses the local homotopy and a parity projection. We include the $X$- and cleaned $Q$-block image tests among the local constraints. A legal seed syndrome can be lifted through the cochain maps to witness the legality of the finest-level syndrome. With the seed test deferred, [Appendix B](#appendix-b) establishes the same contraction factor $\kappa<1$ for every connected component of the relaxed histories. At the chosen tower height $\ell$, a component with a nonzero seed bit must have at least $\kappa^{-\ell}=\Theta(\log L_0)=\Theta(\log N)$ nonzero finest-level bits. The number of variables summed across the half-steps is linear in $N$. In a forward half-step, Definition 35 and Eqs. (47)–(49) of Ref. [6] assign each coarse qubit $q_{\rm c}$ its own disjoint degree-one layer coordinates $Y^0(q_{\rm c})$. That layer is nonempty by the inclusion $q_{\rm c}\mapsto\mathbf 1^{q_{\rm c}}$ and is obtained as a coordinate hull of incident check boxes. It contains a thickened terminal box with $s_{\rm thick}^D$ vertices, so the fine qubit count is at least $s_{\rm thick}^D$ times the coarse count. The transpose half-step has the same growth since CSS duality preserves the qubit count. The constraint table at a half-step has size proportional to the finer qubit count by bounded degree and block size. A geometric sum gives $M=O(N)$ for the two sectors, including $O(N)$ write-support data.

To impose the growing seed's legality, generate a sample in the relaxed history space. Accept it immediately if the seed is zero. Test other seeds by binary linear algebra and restart if the test fails. If the graph degree is at most $\Delta$ and each activity is bounded by $\lambda^{|K|}$, deletion of a specified polymer injects configurations containing it into configurations without it and gives an occurrence probability at most its activity. A fixed root belongs to at most $\Delta^{2(j-1)}$ connected sets of size $j$ by encoding depth-first walks. Thus the probability of a nonzero seed is bounded by
$$
M\sum_{j\ge h_*}\Delta^{2(j-1)}\lambda^j,
\qquad h_*=\Omega(\log M).
\tag{4}
$$
By taking $\lambda$ sufficiently small and fixed, this bound is $O(M^{-q_{\rm seed}})$ for any prescribed $q_{\rm seed}$. The test then adds negligible expected work even if its worst-case cost is polynomial. Conditioning on passing the test retains the full Gibbs law on the legal syndromes, including the rare legal configurations with nonzero seed.

The same history also provides a recovery representative. Starting with a valid seed correction $u_0$, lift with $u_i=f_i+\iota^1_{i-1}u_{i-1}$ using the appropriate degree-one inclusion, $\mathcal F^1$ in BDL. This uses $O(M)$ sparse operations plus seed recovery. The BDL seed table has constant size. The layer-code seeds [25, 26] in Yuan's Theorem 75 [6] admit a linear-time recovery in the stability window. A binary solve supplies a syndrome representative on inputs outside the window if needed. The running time of a specified stable seed decoder is separate for general seeds in Yuan's Theorem 11.

<a id="sec-deconvolution"></a>
## IV. A positive sampler for the inverse write convolution

An unknown fault changes the intended syndrome by a random translation. Even when every translation is local, composing the inverse factors can produce negative terms. The binary check energy supplies positive local moments that reproduce these translations after summing over auxiliary marks.

Let $\mu$ be the syndrome law of the physical write fault. Each small local Pauli channel has strictly positive Fourier attenuations, so $\mu$ has a convolution inverse on the legal syndrome space. Consequently the only candidate for a pre-write law is $\nu=\mu^{-1}*\pi_\beta$. Two facts make this inverse usable. It factors into signed kernels on constant-size supports that are accessible through reference probes, and the Gibbs weight gives a positive representation of the sum over those signed kernels.

Pauli attenuations are standard observables in learning local noise [27, 28, 29]. For independently addressable locations, the attenuation for a Pauli character $\chi$ at location $i$ is $\lambda_i(\chi)=\mathbb E\chi(E_i)\in[1-2p_0,1]$. For complete-layer access one measures $\Lambda(\chi)=\prod_i\lambda_i(\chi|_{W_i})$. Let $\mathcal A$ be the set of distinct nonempty subsets of the known supports $W_i$. If $\chi_T$ denotes $\chi$ restricted to a qubit set $T$, define
$$
\ell_A(\chi|_A)=\prod_{T\subseteq A}\Lambda(\chi_T)^{(-1)^{|A|-|T|}}
\quad (A\in\mathcal A).
\tag{5}
$$
Inclusion–exclusion cancels every original factor whose support fails to contain $A$, and $\Lambda(\chi)=\prod_A\ell_A(\chi|_A)$. Each $\ell_A$ is positive and uniformly close to one. Its evaluation in the sampler uses constant-support probes. The complete-layer interface can thus implement the inverse without identifying the individual fault probabilities. Write $i$ for either type of factor, $\ell_i$ for its attenuation, and $G_i$ for its local phase-free Pauli group. Its inverse Fourier kernel is
$$
b_i(a)=|G_i|^{-1}\sum_{\chi\in\widehat G_i}\frac{\chi(a)}{\ell_i(\chi)}.
\tag{6}
$$
It satisfies $b_i(0)>0$, $\sum_a b_i(a)=1$, and $|b_i(a)/b_i(0)|=O(p_0)$ for $a\ne0$. Push the factors forward by the syndrome map and convolve them to obtain $\mu^{-1}$.

For a nonzero label $a$ of factor $i$, let $D(i,a)$ be the set of checks it flips, and let $I_j=\{(i,a): j\in D(i,a)\}$. Conditional on the syndrome bit $s_j$, draw a random subset $L_j$ of $I_j$ with inclusion probabilities
$$
\Pr(C\subseteq L_j\mid s_j)=r^{|C|}\exp\!\left[-\beta\bigl((s_j\oplus(|C|\bmod 2))-s_j\bigr)\right],
\tag{7}
$$
where $r>0$ is a sufficiently small known constant. The $L_j$ are independent given $s$. At each factor choose either no mark or one mark $(a,\sigma)$ with $a\ne0$ and $\sigma=\pm1$. For a positive design constant $m$ that dominates every $|b_i(a)/b_i(0)|$, the mark probabilities are
$$
\alpha_i(a,\sigma)=\frac{m+\sigma b_i(a)/b_i(0)}{2r^{|D(i,a)|}},\qquad
\alpha_i(0)=1-m\sum_{a\ne0}r^{-|D(i,a)|}.
\tag{8}
$$
A mark multiplies the weight by $F_i=1+\sigma\prod_{j\in D(i,a)}{\bf1}_{(i,a)\in L_j}$, which is in $\{0,1,2\}$. An unmarked factor uses $F_i=1$. Expanding $\prod_i F_i$ and summing the signs in each term cancels the offset $m$. The moment in Eq. (7) supplies the exact change in energy at each check, giving
$$
e^{-\beta|s|}\Big(\prod_i b_i(0)\Big)
 \mathbb E_{a,\sigma,L\mid s}\prod_i F_i
=\sum_{(a_i)}\Big(\prod_i b_i(a_i)\Big)e^{-\beta|s+\sum_i S(a_i)|}.
\tag{9}
$$
For $s\in\mathcal S$, the right side divided by $Z_\beta$ is $\nu(s)$. The left side establishes nonnegativity for every $s$. Zero noise reduces the inverse to the identity, giving the Gibbs law directly.

Represent the marks as extra history vertices, connecting alternatives at one factor and turning each group of marks incident to a check into a clique with that check. Shared local randomness then belongs to one polymer. After removing a constant background factor, the activity of an extended polymer $K$ is
$$
w_*(K)=e^{-\beta|\tau_K|}
 \prod_{(i,a,\sigma)\in A(K)}
      \frac{\alpha_i(a,\sigma)}{\alpha_i(0)}
 \mathbb E_{L\mid\tau_K}\prod_{i:(i,a,\sigma)\in A(K)}F_i,
\tag{10}
$$
where $A(K)$ is the set of marks in $K$. Each operation in Eq. (7) involves a constant-size table. If $\alpha_i(a,\sigma)/\alpha_i(0)\le B/2$, $2B\le\lambda$, and $e^{-\beta/C}\le\lambda$, then even a single realization of the nonnegative estimator in Eq. (10) is bounded by $\lambda^{|K|}$. The extended graph has bounded degree. If a component contains a nonzero seed bit, the history remaining after removal of the marks has at least one component subject to the original seed weight bound. The delayed seed test therefore applies to the marked model as well. The resulting marginal is the inverse convolution against the full physical Gibbs law.

The unknown part of the activity can be implemented by reference trials. Sampling a local character $\chi$ with probability proportional to $1/\ell_i(\chi)$ gives, for $a\ne0$,
$$
\frac{b_i(a)}{b_i(0)}
=\mathbb E_\chi\!\left[\chi(a)(1-\ell_i(\chi))\right].
\tag{11}
$$
A strict positive offset in Eq. (8) gives finite margins for the required coin probabilities and their complements. The ratios in the resulting factories can be formed from signed trial means and use independent fresh trials. Classical Bernoulli factories transform unknown input probabilities into specified output probabilities [30, 31, 32]. We use the fast doubling construction of Nacu and Peres [33]. Linear Bernoulli factories also admit near-optimal query bounds [34]. [Appendix C](#appendix-c) proves the identities, gives explicit parameter choices and a factory for these ratios, and treats unknown probe contrast.

<a id="sec-complexity"></a>
## V. Trial cost and bounded computation

Reference-call cost depends on how often a proposal needs marks and how concentrated its probe requests are across the device. The ancestor sampler explores only the proposals that can affect the output at the sampling time.

The main sampler explores a Poisson process of envelope proposals with activity $a(K)=\lambda^{|K|}$. It starts with the proposals alive at time zero and recursively reveals earlier proposals that can block their births. The exploration is subcritical. It visits an expected $O(M)$ total proposal support and bounds the largest per-factor probe workload by $O(\log(2M/\delta))$ with probability at least $1-\delta$. The forward pass applies Eq. (10) to the proposals in birth order, keeping only mutually compatible proposals alive at each update. This is the loss-network construction of Ferrari, Fernández, and Garcia [35] with a local percolation oracle for the envelope proposals and reference factories for thinning ([Appendix D](#appendix-d)).

A local reference call is one channel use on a designated fault location when those locations are individually accessible. Whole-layer access uses constant-support Pauli probes. Two probe sets are incompatible if they share real fault labels, state preparation or readout resources, or input support through an ideal Clifford light cone. Under bounded support, bounded-depth local reference controls, and independent local instruments, these conflicts define a graph of bounded degree. Color this graph and advance one pending probe per factor in each color class during its turn. Repeated queries for a factor use independent outcomes. This accounting requires that probes counted as independent have no shared random instrument component or common drift. A strictly serial whole-write interface can use one complete layer per requested probe, giving an expected $O(M)$ complete invocations. [Table I](#table-cost) distinguishes local calls, parallel rounds, and total physical-location uses.

<a id="table-cost"></a>
**Table I. Preparation resources and lifetime exponents.** Sampling costs are for one thermal write given the block tables and check list, including rejection of illegal seeds. The constants may depend on the fixed inverse temperature, the support and degree bounds, and the graph and factory parameters.

| Code family or reference interface | Scale or expected resource |
| --- | --- |
| BDL native recursive code | $M=O(N)$ and $D_N=N^\eta$ for some $\eta>0$ |
| Yuan Cartesian nesting of layer-code seeds, $D\ge3$ | $M=O(N)$ and $D_N=L_0^{D-2}\log L_0$ |
| Independently accessible local locations | $O(M)$ local reference calls and $O(\log(2M))$ parallel reference rounds |
| Whole write, compatible probes in parallel | $O(\log(2M))$ full-layer trials and $O(N\log(2M))$ physical-location uses for layers covering all $N$ sites |
| Whole write, one requested probe per call | $O(M)$ full-layer trials |
| Classical sampling, either interface | $O(M\log(2M))$ graph and table operations and time comparisons |

The discrete-time bounding process, based on coupling from the past [36, 37], also yields a fixed-budget sampler with forward updates and no continuous-time comparisons. Coalescence gives a TV error at most $\delta/2$ after $t=\lceil4M\log(2M/\delta)\rceil$ updates from the empty configuration. Coupling each approximate known-probability coin and each truncated reference factory to its ideal counterpart adds at most $\delta/2$ with polynomial bit cost. When seed rejection is needed, run at most $J=\lceil\log_2(4/\varepsilon)\rceil$ independent attempts with $\delta=\varepsilon/(4J)$ each. The legal-seed probability is at least $1/2$ at the working parameters. One can also cap the probe workload, giving at most $O(J\log(2M/\varepsilon))$ parallel rounds, or $O(\log(2M/\varepsilon))$ when seed rejection is absent. The graph and probability computations, binary seed test, and timeout handling fit the bit budget of Theorems 1 and 2. A budget failure can return zero. Convolution with the actual write noise contracts TV distance.

<a id="sec-lifetime"></a>
## VI. From the written syndrome to a memory lifetime

### A. Logical faults in the write

The exact sampler fixes the final syndrome marginal. To control the logical state as well, split the actual net fault into pure single-qubit Pauli steps in a fixed order, using identity steps to make the schedule deterministic. A bounded-support label contributes at most $2h$ such steps. This is a path through errors with the correct net Pauli, irrespective of the physical order of faults. After step $j$ the syndrome is $T_j=S_{\rm f}+S(E_{>j})$, where the suffix is a sum of independent functions of the original location labels.

For any fixed set of checks $U$, the equilibrium law satisfies $\Pr_{\pi_\beta}(U\subseteq\operatorname{supp}s)\le q^{|U|}$. Translating $U$ from ones to zeros takes out the factor $q^{|U|}$, and the remaining weight is bounded by the partition function on the resulting coset. The partition function on any coset of a binary linear space is at most that on the space because $q^{|s|}$ has nonnegative Fourier coefficients. A suffix fault satisfies $\Pr(U\subseteq\operatorname{supp}S(E_{>j}))\le (b_0p_0^{1/B_0})^{|U|}$, where one check can touch at most $b_0$ fault supports and one support can touch at most $B_0$ checks. To see this, choose a witness fault for each flipped check. At least $|U|/B_0$ distinct fault locations are needed and there are at most $b_0^{|U|}$ witness choices. For no active checks the suffix syndrome is zero. Assigning each bit of $U$ to one of the two sources of $T_j$ and applying Cauchy–Schwarz gives
$$
\Pr(U\subseteq\operatorname{supp}T_j)
\le u_*^{|U|},\qquad
u_*=e^{-\beta/2}+\sqrt{b_0p_0^{1/B_0}}.
\tag{12}
$$
This permits correlation between the two sources and between the CSS sectors.

A syndrome is unstable for a Pauli step $P$ if $R(s+S(P))^\dagger P R(s)$ implements a nontrivial logical Pauli on the code space. By Lemma 5.2 of Ref. [5], a pure single-qubit step is logically trivial if its sector has zero level-two syndrome. A nonzero level-two bit forces a component with at least $2^{k_{\rm lev}-1}$ occupied top-level bits when the top is level $2k_{\rm lev}$. Counting such components from a level-two anchor and applying Eq. (12) gives probability $e^{-\Omega(N^\eta)}$.

For Cartesian nesting, Yuan's stability criterion (Theorem 11 and Eqs. (19)–(23) of Ref. [6], drawing on the renormalization analysis of Ref. [38]) gives a radius of order $L_0^{D-2}$ in seed syndrome weight, with a fixed margin for the change in one local step. Suppose a set of $r_0$ seed bits is occupied. The history components meeting those bits have total size $m\ge\kappa^{-\ell}r_0$ and contain at least $m/C$ distinct occupied top-level bits. Root each component at one of the specified seed bits. For fixed seed set and total $m$, choosing roots, assigning component sizes, and recording their depth-first walks give $\exp(O(m))$ candidates. Each candidate costs at most $u_*^{m/C}$ by Eq. (12). Summing over $m$ and the $r_0$-bit sets multiplies the bound by at most $\exp(O(r_0\log L_0))$. For sufficiently small $u_*$, $r_0=\Omega(L_0^{D-2})$ and $\kappa^{-\ell}=\Theta(\log L_0)$ give a tail $e^{-\Omega(L_0^{D-2}\log L_0)}$.

A union bound over the $O(N)$ path steps leaves a bad-write probability $e^{-\Omega(D_N)}$. On a path with all logical increments trivial, the intermediate representatives cancel and the output equals the action of $R(S_{\rm f})V$ on the input. We can couple the actual write with ideal Gibbs encoding by using the same $S_{\rm f}$ in each branch. Their half-diamond distance is bounded by the bad-write probability. More generally, ideal write channels whose sampling laws are $\nu$ and $\widetilde\nu$ have diamond distance exactly $2\|\nu-\widetilde\nu\|_{\rm TV}$. A syndrome measurement attains the lower bound and the triangle inequality gives the upper bound. Appending the common actual fault process and bath contracts this distance.

### B. Passive dynamics

A native jump $P$ takes $s$ to $s+S(P)$ with energy difference $\omega=|s+S(P)|-|s|$. The Metropolis and Glauber rates per Pauli clock are $\min(1,e^{-\beta\omega})$ and $(1+e^{\beta\omega})^{-1}$. An Ohmic bath may use $J(\omega)=j_0\omega e^{-(\omega/\omega_c)^2}$ for $\omega>0$ and rate $J(\omega)/(e^{\beta\omega}-1)$, with the zero-frequency limit and negative-frequency rates fixed by continuity and detailed balance. Here $j_0,\omega_c>0$ are size independent. The sign convention is $\omega>0$ for absorption. For a Hamiltonian written as $-\sum_j S_j$, the inverse temperature representing the same Gibbs law is $\beta/2$.

In an independent Pauli Davies bath [18, 39], the frequency projection of a jump acts by selection on a definite syndrome, followed by the Pauli. Waiting terms and the corresponding Lamb shifts are scalar within each syndrome block. Jump statistics are independent of the logical and reference input. The syndrome chain is reversible with stationary law $\pi_\beta$ by detailed balance. Recovery measures the final syndrome, inverts its representative, and applies $V^\dagger$. Equilibrium estimates for stabilizer memories can bound the incidence of logically unstable transitions [40, 41]. The equilibrium local-stochastic bound with parameter $q$ can be used in the same component counting argument as Eq. (12). The stable-source criteria from Lemma 5.2 of Ref. [5] and the proof of Theorem 11 of Ref. [6] then give Gibbs probability $O(e^{-aD_N})$ for pure single-qubit unstable sources. This applies to the local tables used for the write and readout. For a $Y$ jump, the logical increment factors into two increments, for $X$ and then $Z$, so instability implies a pure-sector unstable source either directly or after a bounded-weight syndrome translation. Such a translation changes Gibbs weights by at most a fixed factor at fixed $\beta$. Counting the translations and the $O(N)$ jump clocks gives the conservative bound $O_\beta(tN^2 e^{-aD_N})$ on the expected number of bad jumps.

Writing $d_\diamond$ for half the diamond distance to the logical identity, the result is
$$
1-F_e(t)\ \le\ d_\diamond(t)\
\le \varepsilon+e^{-a_1D_N}+C_\beta tN^2e^{-a_2D_N}.
\tag{13}
$$
Since $D_N/\log N\to\infty$, taking $t\le e^{cD_N}$ with sufficiently small $c$ proves Eq. (2). The guarantee is for the channel averaged over the sampled syndrome, the final write fault, and the bath. In the local coherent Davies model, [Appendix E](#appendix-e) bounds the bath contribution by $O_\beta(tN\zeta_N)$, where $\zeta_N\le\operatorname{poly}(N)e^{-aD_N}$ is the total Gibbs weight of unstable syndrome blocks. This bound is uniform in the reference dimension.

<a id="sec-lower-bounds"></a>
## VII. What reference access can and cannot determine

<a id="sec-call-bound"></a>
### A. A linear call bound and the low-temperature rate scale

Consider an arbitrary adaptive preparation protocol with the same final-output requirement, allowing entangled probes, quantum memory, and joint measurements. Charge one local reference call per physical position used once. For the lower bound we can give the protocol the realized reference Pauli label at each called position. Conditioned on these labels it can simulate the action of the corresponding Pauli channels on any probes, so this access is at least as informative as quantum measurements on those channels. The final label is independent and unobserved, and the protocol can prepare an arbitrary pre-write quantum state. Pauli conjugation permutes the syndrome projectors by translation, so its pre-write syndrome law alone determines the final syndrome marginal.

Let $Q_0$ be a fault-free device. For each position $i$ with a Pauli inducing a nonzero syndrome $a_i$, let $Q_i$ apply that Pauli with probability $p\in(0,\min\{p_0,1/2\})$ at $i$ in both reference trials and the final write, with no faults elsewhere. Denote the respective pre-write laws by $\nu_0$ and $\nu_i$, and set $\pi_\beta^{a_i}(s)=\pi_\beta(s+a_i)$. The unique solution to the exact final target constraint is
$$
\nu_0=\pi_\beta,\qquad
\nu_i-\nu_0=\frac{p}{1-2p}(\pi_\beta-\pi_\beta^{a_i}).
\tag{14}
$$
A check flipped by $a_i$ is violated with probability at most $q=e^{-\beta}$ under $\pi_\beta$, by the bound in [Section VI](#sec-lifetime). Observing that check gives $\|\pi_\beta-\pi_\beta^{a_i}\|_{\rm TV}\ge1-2q$.

On a $Q_0$ run let $T_i$ be the random number of reference calls to $i$. Couple the two protocols by sharing all choices and outcomes conditional on their fault labels. They coincide until a nonzero reference label at $i$ first appears. Conditional on the $Q_0$ run, the probability of a difference is at most $1-(1-p)^{T_i}\le pT_i$. This argument covers adaptive locations, batched calls, and random stopping. For an almost surely terminating exact protocol with $q<1/2$, it follows that
$$
\mathbb E_0 T_i\ge\frac{1-2q}{1-2p}.
\tag{15}
$$
For output TV error at most $\varepsilon$ on both devices, the convolution inverse for $Q_i$ has $\ell^1$ operator norm at most $(1-2p)^{-1}$. The same argument gives the lower bound $[p(1-2q)-2(1-p)\varepsilon]/[p(1-2p)]$ on $\mathbb E_0 T_i$. The stabilizer rank $N-k$ is bounded by the number of sites touched by any check. Both native families have $k=o(N)$, so summing Eq. (15) gives $\Omega(N)$ local calls for exact sampling, already on the fault-free device. The bound matches the $O(N)$ local-call upper bound of Theorem 2 for both native families when locations are individually accessible. It counts physical positions even when queried in parallel.

The positivity boundary determines the low-temperature exponent. Consider one allowed fault label, with every other location noiseless. This can be a single-qubit Pauli or a Pauli on one allowed fault support. Write $a_i$ for its syndrome. Set $A=\operatorname{supp}a_i$, $b=|A|\ge1$, and $p_c=q^b/(1+q^b)$. Let $C_+$ and $C_-$ be the events that every bit in $A$ is zero and one, respectively. Translation by $a_i$ exchanges these events and $\pi_\beta(C_-)=q^b\pi_\beta(C_+)$. The unique pre-write law for fault probability $p$ has
$$
\nu_p(C_-)=\pi_\beta(C_+)\frac{(1-p)q^b-p}{1-2p}.
\tag{16}
$$
For $p_c<p<1/2$ the right side is negative. Conversely, $\pi_\beta(s+a_i)/\pi_\beta(s)\le q^{-b}$ for every $s\in\mathcal S$, so inversion gives nonnegative mass pointwise for $p\le p_c$. Thus $p_c$ is the exact positivity boundary in this single-fault model. If an admissible label flips $B_*$ checks, using it alone bounds any uniform exact rate cap above by $q^{B_*}/(1+q^{B_*})$. Together with the sufficient cap $c_{\rm w}q^{B_*}$ in Theorem 2, this gives a sharp low-temperature exponent for the support class. The prefactors of the two bounds can differ substantially. [Figure 2](#fig-threshold) shows the single-fault boundary for three values of $b$.

<a id="fig-threshold"></a>

![Log-scale plot of the exact positivity boundary against inverse temperature for faults that flip one, two, or three checks.](figures/positivity-boundary.svg)

**Figure 2. Exact single-fault positivity boundary.** The curves give $p_c(\beta)=1/(1+e^{\beta b})$ for $b$ flipped checks, in units of one violated check. Each curve is a positivity boundary for its isolated fault. Theorem 2 attains the same exponential scale for the worst-case fault support.

At $p=p_c$ the event $C_-$ has zero probability, while for $0<p<p_c$ its probability is positive. In fact one protocol cannot halt almost surely and realize Eq. (16) on a rate set containing an interior point and accumulating at $p_c$ from below. At the interior point there is a positive probability of producing $C_-$ within some finite reference budget. In the augmented label-access model, pad the reference fault stream at this location to that finite length. The probability of the finite-budget event is a nonnegative sum over binary strings, with coefficients given by the protocol's conditional event probabilities. It is continuous in $p$ and positive everywhere in $(0,1)$ because at least one coefficient is positive. It then has a positive limit at $p_c$, whereas the probability in Eq. (16) tends to zero. This is a Bernoulli-factory boundary obstruction [30].

There is also a quantitative bound near the boundary. Compare $p=p_c/2$ to $p'=(1-\delta)p_c$. At sufficiently low temperature and fixed bounded $b$, $\pi_\beta(C_+)\ge1-bq$. The two probabilities of $C_-$ in Eq. (16) are $\Theta(q^b)$ and $\Theta(\delta q^b)$. The directed binary relative entropy for this event is $\Omega(q^b\log(1/\delta))$ as $\delta\to0$. The stopped transcript relative entropy, as in sequential change-of-measure arguments [42], is at most $\mathbb E_{p}T_i$ times the single-call binary relative entropy, which is $O(q^b)$ for this pair of rates. The chain rule for relative entropy followed by data processing gives $\mathbb E_{p}T_i=\Omega(\log(1/\delta))$. There is a stronger cost at a near-boundary device. Compare $p'=(1-\delta)p_c$ with $p''=(1-2\delta)p_c$. The two event probabilities in Eq. (16) are $\Theta(\delta q^b)$ and their ratio $\nu_{p''}(C_-)/\nu_{p'}(C_-)$ tends to two. The binary divergence in the direction $p'$ to $p''$ is $\Omega(\delta q^b)$, since for $z\downarrow0$ the divergence from a Bernoulli mean $z$ to $cz$ is $(c-1-\log c)z+O(z^2)$ uniformly for $c$ near two. A single reference use has divergence $O(\delta^2 q^b)$ by the Bernoulli chi-squared upper bound. The stopped change of measure therefore requires $\mathbb E_{p'} T_i=\Omega(\delta^{-1})$ for a protocol valid at both rates.

<a id="sec-drift"></a>
### B. Drift absent from all reference trials

Suppose two devices agree throughout all trials and all active preparation, with a change in the noise taking effect only at the final unobserved write. The pre-write distribution $\nu$ must then be the same for both devices. Comparing a fault-free final write with one that adds a nonzero syndrome $a$ with probability $p$ gives
$$
2\varepsilon\ge
\big\|\pi_\beta-\pi_\beta*[(1-p)\delta_0+p\delta_a]\big\|_{\rm TV}
\ge p(1-2q)
\tag{17}
$$
if both devices are to attain TV error $\varepsilon$. The first inequality follows from the triangle inequality and convolution contraction.

For either native family the discrepancy tends to one for a class of local final laws. The alternatives below use independent single-site faults with a common rate $p$ in a fixed positive-width interval $I=[p_{\min},p_{\max}]\subset(0,1/2)$ within the permitted rate cap. Among the at least $N-k$ nontrivial checks, choose a set $J$ of $L=\Theta(N)$ mutually disjoint checks by greedy packing, using the bounds on check weight and degree. In each check choose one site and an anticommuting Pauli. The final drift independently applies each chosen Pauli with the same unknown probability $p$. On the $J$ syndrome the drift adds independent Bernoulli$(p)$ bits. It may also affect checks outside $J$.

Let $f(s)=|s\cap J|$ and $\bar f=\mathbb E_{\pi_\beta} f\le qL$. For $|\theta|\le\theta_0$ with fixed $\theta_0>0$, the tilted law $\pi_\theta\propto e^{\theta f}\pi_\beta$ is the history law with activities $w_\theta(K)=e^{\theta f(\tau_K)}w(K)$, conditioned on legal seed when needed. Since $f(\tau_K)\le |K|$, sufficiently large $\beta$ gives the same low-activity envelope uniformly in $\theta$. In the relaxed space the chain in Appendix [D.2](#app-d-chain) has a spectral gap at least $1-e^{-1/(4M)}$ from its common-update coalescence bound. To see this, apply the coalescence estimate to a nonconstant eigenfunction and take the $t$-th root of the bound as $t\to\infty$.

Adding or deleting $K$ changes $f$ by at most $|K|$. The probability of containing $K$ is at most $w_\theta(K)$ and a deletion there occurs with probability $|K|/(2M)$ per update. Reversibility bounds the Dirichlet form by $(2M)^{-1}\sum_K |K|^3w_\theta(K)=O(1)$ by anchored counting. Poincaré's inequality gives variance $O(M)$. Conditioning on legal seed increases this bound by at most the reciprocal of the legality probability. Indeed the conditional variance is at most the conditional square deviation about the unconditioned mean. The legality probability is at least $1/2$ uniformly in the tilt by Eq. (4). Integrating the tilted variance twice gives $\log\mathbb E_{\pi_\beta}e^{\theta(f-\bar f)}\le C M\theta^2$ on $[-\theta_0,\theta_0]$. For $w=C_0\sqrt{N\log N}$ with sufficiently large fixed $C_0$, the Gibbs window $G=\{|f-\bar f|\le w\}$ has probability $1-O(N^{-2})$, using $M=O(N)$.

Conditional on pre-write count $x$, the post-drift count is a sum of $x$ independent Bernoulli$(1-p)$ bits and $L-x$ independent Bernoulli$(p)$ bits. Hoeffding's inequality gives conditional probability $O(N^{-2})$ of $G$ if the mean $(1-2p)x+pL$ differs from $\bar f$ by more than $2w$. The pre-write counts whose means fall within $2w$ of $\bar f$ lie in the interval of center and half-width

$$
c_p=\frac{\bar f-pL}{1-2p},\qquad
\frac{2w}{1-2p}.
\tag{18}
$$

The derivative satisfies $|dc_p/dp|=(L-2\bar f)/(1-2p)^2\ge (1-2q)L$. An equally spaced grid in $I$ with spacing $C_1w/L$ for a sufficiently large constant $C_1$ therefore gives $\Omega(N/w)$ disjoint intervals. The shared pre-write law assigns one of them probability $O(w/N)$. For its rate $p$, the final probability of $G$ is $O(w/N)+O(N^{-2})$, while the Gibbs probability is $1-O(N^{-2})$. Hence the worst-case final error obeys

$$
\sup_{p\in I}\big\|\nu*\mu_p-\pi_\beta\big\|_{\rm TV}
\ \ge\ 1-O\!\left(\sqrt{\frac{\log N}{N}}\right).
\tag{19}
$$

Here $\mu_p$ is the law of the unobserved drift on the selected sites. The supremum permits the worst rate to depend on the shared pre-write law and on $N$.

<a id="sec-discussion"></a>
## VIII. Discussion and finite checks

The protocol uses the same physical check list for preparation and for storage. The history construction addresses the dependencies among those checks, and the reference trials supply exactly the biased coins needed by noise inversion. Exact matching is a statement about the final syndrome. The bound on logical faults comes from a second argument, which uses the probability of unstable transitions along both the write path and the storage dynamics.

The initialization problem in BDL's Sec. 1.3 asks for native-bath thermalization inside a logical sector from an easy-to-prepare state [5]. Here active preparation supplies the equilibrium initial condition from a code-space input. Whether the native bath preserves a register initialized at zero syndrome remains open in the setting studied here. The calculation in Section VII applies when the reference data cannot distinguish the final laws. It quantifies the limitation for reproducing the Gibbs syndrome. The logical lifetime under undetected drift and thermal writing with program-dependent fault laws are separate questions.

The threshold scale comes from the Boltzmann penalty for the checks flipped by a single allowed label. The prefactor, probe contrast, and validity of the matched-process model matter for finite-temperature implementation. The exact sampler uses the reference signs directly. Complementary work on Pauli-channel learning, state-preparation and measurement gauge freedom, and device drift gives tools for assessing such a reference interface [27, 28, 29, 43, 44, 45]. Quantum Gibbs samplers and quasi-local Gibbs-state evolutions address preparation of full thermal states [46, 47, 48, 49].

The storage guarantee combines a thermal write with the native decoder stability of Refs. [5, 6]. It concerns an unperturbed stabilizer Hamiltonian. Cubic, welded, layer, and cored product codes illustrate the separate roles of energy barriers, thermal defect probabilities, and dynamics [26, 50, 51, 52, 53, 54, 55, 56, 57]. Recent results on a modified three-dimensional recursive code and the four-dimensional toric code examine stability to Hamiltonian perturbations in their respective settings [58, 59]. Geometric locality and the check relations constrain equilibrium memory behavior [60, 61]. The present preparation method tests a reference process whose law matches the final write.

**Finite checks.** Two redundant CSS examples have 8 and 16 legal syndromes and verify 1,032 and 1,536 instances of the mark identity, respectively. Rational arithmetic gives exactly zero final-syndrome TV distance with matched noise. A separate finite graph check verifies detailed balance, the history bijection, and contraction of the bounding update. In a 32-state example started from zero syndrome, at $q=10^{-4}$ and time $24$ the certified lower bounds for the ratio of one check's marginal to $q$ are $1.000001173$ for Glauber and $1.000026383$ for Metropolis. The local-rule fixtures test simplified graphs for the three block inequalities of Appendix A. Further checks verify 1,524 check-moment identities at $r=q/(8d_*)$, the single-fault positivity boundary for $b=1,2,3,4$, and finite drift bounds for independent checks.

### Code and data availability

The [companion repository files](README.md) include the finite-instance fixtures, reference outputs, and commands. The scripts generate their inputs internally and require Python 3.10 or newer with its standard library. From the repository root, run

~~~sh
python -I -B code/reproduce.py
~~~

The fixtures audit local identities and finite transition rules. The asymptotic estimates follow from the proofs.

### AI Use Disclosure

OpenAI Codex was used for English drafting and technical editing, literature checks, and preparation and verification of the companion code and figures. The authors are responsible for the accuracy, integrity, and final content of the manuscript.

<a id="proof-guide"></a>
## Proof guide

| Result | Proof dependencies |
| --- | --- |
| History-to-Gibbs sampling | [Section III](#sec-histories) gives the component bijection and deferred seed test. [Appendix D](#appendix-d) gives the exact samplers and resource bounds. |
| Unknown-noise compensation and rate cap | [Section IV](#sec-deconvolution) gives the positive marks. [Appendix C](#appendix-c) proves the identity, the $e^{-\beta B_*}$ bound, and the probe factories. [Appendix D](#appendix-d) turns their coin costs into sampling bounds. |
| Native BDL and Cartesian histories | [Appendix A](#appendix-a) gives the BDL legal-syndrome tables. [Appendix B](#appendix-b) proves contraction component by component with the Cartesian seed test deferred. |
| Logical storage | [Section VI](#sec-lifetime) bounds unstable increments along the write path and at equilibrium. [Appendix E](#appendix-e) extends the storage estimate to coherent local Davies couplings. |
| Lower bounds | [Section VII.A](#sec-call-bound) uses single-location alternatives and the exact inversion boundary. [Section VII.B](#sec-drift) uses a tilted Gibbs window and a grid of unprobed rates. |

<a id="appendix-a"></a>
## Appendix A. Local tables for all legal syndromes in the BDL tower

**Lemma A.1.** At each half-step of the construction in Secs. 3.2 and 4 of Ref. [5], there are local tables that send any legal pure-sector syndrome $s_i=\delta_i^1e$ to a correction $f_i$ and a legal $s_{i-1}$ satisfying Eq. (3). The replication half-step reduces syndrome weight by at least a factor of two and the dual half-step does not increase it. The sizes and incidence degrees of the tables are uniformly bounded, and zero is mapped to zero. The error $e$ is used only to prove that the local table inputs are attainable.

### A.1. Dual half-step

For each fine $Z$ block $C_z$, the top local cohomology is one-dimensional and its class is the syndrome parity. The inclusion $\mathcal F^2$ places a coarse bit at a fixed fine representative of this class. Set $s_{i-1,z}$ to the parity of $s_i$ on $C_z$. The residual $s_i|_{C_z}+\mathcal F^2(s_{i-1})|_{C_z}$ lies in $\operatorname{im}\delta_z^1$ and can be corrected by a fixed linear right inverse of that block map. The $Z$ blocks have no outgoing coupling. To see that the coarse syndrome is legal, take the parity $e'_q$ of the witness $e$ on each corresponding $Q$ block. Each $g^1_{qz}$ maps a $Q$ basis element to a single fine check in its incident $Z$ block. The parities then give $\delta^1_{i-1}e'=s_{i-1}$. The coarse syndrome uses parities of disjoint sets, so it does not increase the weight. This is the blockwise reduction of BDL Eqs. (129)–(144).

### A.2. Replication half-step

The interblock differential is triangular, $X\to Q\to Z$. Its restriction to an $X$ block gives $s_x=\delta_x^1(e|_{C_x^1})$. BDL Lemma 4.8 therefore applies to the whole local image. To see the feasibility of its local construction, split the piece for each coarse face $j$ into the four regions $0,1,L,R$ of the two copies and the lateral regions. The vector of face totals modulo two is the coboundary on the link graph of $x$, whose edges index faces and whose vertices index shared interfaces. The vertex value witnessing the coboundary is the parity of $e$ on the shared interface. An error supported away from the interfaces contributes even parity to its own face. Solve the finite link-graph system for one interface assignment and place it on the central qubits of one copy of the entire $X$ block. Choose that copy to maximize the sum of the original face-region parity bits over all its faces, and call it copy 0. The center correction makes the total parity of each face even, changes only its copy-0 region parity, and creates no $Q$-block syndrome.

Within each of the four regions pair defects using the internal paths of BDL Sec. 4.3.1. Let $a_0,a_1,a_L,a_R$ be the leftover parities for one face. They sum to zero modulo two. A crossing from a copy to a lateral region costs one unit of exported syndrome, and a crossing between lateral regions costs two. If $a_0=a_1$, pair the two copy leftovers through a lateral region when they exist and match the two lateral leftovers directly when they exist. If $a_0\ne a_1$, pair the one copy leftover with the one lateral leftover. The cost for the face is at most $\sum_b a_b-(a_0\oplus a_1)$. The inequality $a_0-(a_0\oplus a_1)\le a_1$ bounds the sum of these costs over all faces. The copy-1 parities were unaltered, and their total was no greater than the original total in copy 0. Thus the export cost is at most $|s_x|$. Selecting the zero center solution and zero paths on a zero input, and fixing deterministic ties elsewhere, gives a table for each $X$ block. The aggregate correction $f_X$ leaves $s^{(1)}=s_i+\delta_i^1 f_X$ supported on the $Q,Z$ blocks with $|s^{(1)}|\le|s_i|$.

Now $e+f_X$ restricts to a local 1-cocycle on each $X$ block. Since $H^1(C_x)=0$, a local coboundary removes this restriction. Extend the corresponding stabilizer through the native interblock map to obtain a witness $e^{(1)}$ on the $Q$ blocks, with $\delta_i^1 e^{(1)}=s^{(1)}$. It follows that the cleaned $Q$ input $s^{(1)}|_{C_q^2}$ belongs to the local image of $\delta_q^1$. Its table reads the original $Q$ block and the incident $X$ data.

For the bound in the $Q$ table, take any local preimage $u$ of the cleaned $Q$ input. The $Q$ block is a pair of subdivided stars joined by transverse edges at the paired terminals. Only terminal bits contribute to $g^1_{qz}u$. Terminal pairs of type $01$ or $10$ each have a transverse defect. Complementing $u$ leaves the local coboundary unchanged. Use the choice with at least as many $00$ pairs as $11$ pairs, and match the $11$ pairs injectively to $00$ pairs. In each copy, the path between the two matched terminals has odd coboundary. Paths for distinct matches use disjoint star branches, and none uses a transverse edge. Each occupied terminal bit is therefore accounted for by a distinct defect, so $|u|_{\rm terminals}\le|s^{(1)}\restriction_{C_q^2}|$. The table selects a fixed such $f_q$ and returns zero on zero input. Adding these corrections leaves $s^{(2)}=s^{(1)}+\delta_i^1\sum_q f_q$ supported on the $Z$ blocks and $|s^{(2)}|\le |s^{(1)}|$.

The witness $e^{(2)}=e^{(1)}+\sum_q f_q$ is a local 1-cocycle on each connected $Q$ block and hence is constant there. The degree-one inclusion $\mathcal F^1$ sends a coarse $q$ bit to that block's all-ones vector. The downward coupling from the $Q$ block goes to $Z$ blocks with $C_z^1=0$, so this degree-one representative has no additional $Z$ term. For the resulting coarse cochain $a$ the cochain-map relation gives
$$
s^{(2)}=\delta_i^1\mathcal F^1 a=\mathcal F^2(\delta_{i-1}^1a).
\tag{A1}
$$
Since $\mathcal F^2$ sends coarse checks to disjoint pairs of fine checks, the unique coarse syndrome $s_{i-1}=\delta^1_{i-1}a$ is read locally and has weight $|s^{(2)}|/2$. The net correction is $f_i=f_X+\sum_q f_q$. Interchanging the two CSS sectors exchanges the roles of the half-steps. These steps use the native blocks and cochain maps of BDL Secs. 3.2 and 4 and apply at every syndrome weight.

### A.3. History and stability

Record each table locally, together with each row of Eq. (3), and the finite legality and recovery table at level two. A legal finest-level syndrome determines its history by the local tables. Conversely, the row identities and a legal seed produce a witness for the finest-level syndrome by cochain lifting. This argument also applies to the restriction to any connected component, because the variable scopes are cliques and the seed table has constant size. Every component obeys the weight contraction. Tables may reject inputs outside their local image domains. No legal input is removed by this restriction.

For storage, use the level-two recovery rule of BDL Sec. 5.1.1 and the read and write neighborhoods of their Sec. 4.1.2. In the replication step, $f_x$ reads its own block and $f_q$ reads its own block and the incident $X$ data. In the dual step the parity and correction read only the fine $Z$ block. For the stability proof fix a local right inverse of the zero-to-one coboundary on each $X$ block to choose the auxiliary stabilizer cleaning from the witness. In particular, the zero-cochains used for stabilizer cleaning lie in their corresponding $X$ blocks and their global coboundaries stay in the native block neighborhoods, as required in their Eqs. (207)–(209). When the descended perturbation has a radius-two local witness, use the BDL seed rule of Sec. 5.1.1 that corrects that error class. The same rule is used in writing and readout. Compiling the block rules with fixed local tie choices retains the support argument of their Lemma 5.2. This use of the native stability proof is specific to the recursive tower of BDL Secs. 3–5.

<a id="appendix-b"></a>
## Appendix B. Component contraction in the relaxed Cartesian history space

**Lemma B.1.** In the Cartesian tower of Yuan (Theorems 41, 45, and 46 of Ref. [6]), leave seed legality untested. The following local constraints define a unique history when a satisfying history exists. They accept every legal top syndrome. On every satisfying history and on every restriction to a single connected component, each complete step obeys $|\tau|\le\kappa|\sigma|$, where $\sigma$ and $\tau$ are the fine and coarse syndromes and $\kappa=\mathfrak t/s_{\rm thick}^{D-2}<1$ for thickening parameter $s_{\rm thick}$ and transfer constant $\mathfrak t$.

In a forward half-step, impose $\sigma^x\in\operatorname{im}\delta^x$ on each $X$ block and use Yuan's $X$-transport minimizer $f^x$. Then impose
$$
\rho^q=\sigma^q+\sum_{x\prec q}{\rm res}^{q} f^x\in\operatorname{im}\delta^q
\tag{B1}
$$
on each $Q$ block and choose a local preimage $f^q$ with minimum terminal weight. Fix ties with zero output on zero input. Set $f=\sum_x f^x+\sum_q f^q$ and take $\tau=\pi(\sigma+\delta f)$ with the prescribed coarse projection, enforcing $\sigma+\delta f=\iota\tau$ row by row. In the dual half-step take $f=\phi_*\sigma$ and $\tau=\pi_*\sigma$ from Yuan's local homotopy and projection. Enforce the row identity with $\iota_*$.

For a legal input $\sigma=\delta e$, block triangularity gives $\sigma^x=\delta^x e^x$. Since $H^1(Y(x))=0$, $e^x+f^x=\delta^x h^x$ for a local zero-cochain $h^x$. By functoriality of the restrictions, $\rho^q=\delta^q(e^q+\sum_{x\prec q}{\rm res}^q h^x)$, so the second table also has a solution. Adding $f^q$ leaves a constant cochain $a_q$ on each $Q$ block. Terms in the $Z$ syndrome from length-two restrictions of $h^x$ cancel in pairs by the incidence identity for the coboundary squared. The residual is then $\iota(\delta a)$. This verifies the last constraint on legal inputs, with legal coarse syndrome. The dual identities follow from the strong deformation retract on legal coboundaries. These are the native maps of Yuan Eqs. (59)–(67), (96)–(98).

Only local constraints are needed for the contraction. The disjoint $s_{\rm thick}^D$-fold replication of the nonzero coarse bits and the cleaned-block identities give
$$
s_{\rm thick}^D|\tau|
=|\sigma+\delta f|
\le |\sigma|^Z+\sum_q |f^q|_{\mathcal T(q)},
\tag{B2}
$$
where $\mathcal T(q)$ is the disjoint set of terminals used for the $Q$-to-$Z$ restrictions, and $|\sigma|^Z$ is the weight in the $Z$ blocks. Let $B_q=|\mathcal T(q)|/s_{\rm thick}^D$. For a $Q$-block edge cochain $\gamma$, use the transport cost $\Psi^q(\gamma)=B_q\mathbb E|\langle\gamma,P(U,V)\rangle|$, with $U,V$ independent uniform terminals and $P(U,V)$ the coordinate-ordered path. The parity on a path is subadditive in $\gamma$. For $\gamma=\delta^q f^q$ it is the difference between the endpoint values. If $b=|f^q|_{\mathcal T(q)}/|\mathcal T(q)|$, terminal minimization gives $b\le1/2$ by comparison with the complement. Hence
$$
\Psi^q(\delta^q f^q)=2B_q b(1-b)\ge |f^q|_{\mathcal T(q)}/s_{\rm thick}^D.
\tag{B3}
$$
Yuan's terminal-coordinate count (Lemma 59) bounds the probability of hitting a fixed edge by $1/(B_q s_{\rm thick}^{D-1})$. The union bound yields the transport inequality $\Psi^q(\gamma)\le s_{\rm thick}^{-(D-1)}|\gamma|$ of Yuan Lemma 60. For an $X$-block image input, the local construction of Yuan Lemma 65 gives
$$
\sum_{q\succ x}\Psi^q({\rm res}^q f^x)
\le \mathfrak t\, s_{\rm thick}^{-(D-2)}|\sigma^x|.
\tag{B4}
$$
Its assumption is precisely the first local image test. The estimate uses the coordinate homotopy on the $X$ block and does not require a witness for the complete input. Applying subadditivity to Eq. (B1) and using Eqs. (B2)–(B4) yields
$$
|\tau|\le s_{\rm thick}^{-D}|\sigma|^Z+s_{\rm thick}^{-(D-1)}|\sigma|^Q
     +\mathfrak t\,s_{\rm thick}^{-(D-2)}|\sigma|^X\le\kappa|\sigma|.
\tag{B5}
$$
The dual projection takes parities of disjoint blocks and can only reduce the weight. Each complete step contains one contracting half-step. Because the blocks, row supports, and incidence degrees are bounded, every test or map has a finite local Boolean table or a sparse row. Restricting to a connected component preserves all these constraints, even if its seed is illegal. Reinstating seed legality and lifting the seed witness back to the top proves that the conditioned histories represent precisely the native legal syndromes. The forward tie rules depend only on the prescribed $X$ or cleaned $Q$ data, so adding an included coarse syndrome, supported in the $Z$ blocks, leaves them unchanged. The dual homotopy annihilates the included coarse syndrome. These choices retain the passthrough and local support properties used in Yuan's stability argument.

<a id="appendix-c"></a>
## Appendix C. Positive activities and reference factories

### C.1. Local inverse factors

For a phase-free Pauli $a\in G_i$ and a character $\chi$ of $G_i$, $\chi(a)=\pm1$ is the commutation sign. Preparing a matching Pauli eigenstate, running the reference channel, and correcting the readout by the known ideal sign gives an outcome with mean $\lambda_i(\chi)$ for local access. For whole-layer access the mean is $\Lambda(\chi)$. Independence of the real labels makes this mean the product of the attenuations on the intersections with their supports. At most $hH_0$ locations contribute to a probe of size at most $h$, hence $\Lambda(\chi_T)\ge (1-2p_0)^{hH_0}$ for every probe in Eq. (5).

In $\log\ell_A$, for any position with $W_i$ missing a qubit of $A$, pair subsets in Eq. (5) that include and exclude that qubit. That position's terms cancel. A nonempty $A$ is contained in at most $H_0$ supports. This gives
$$
|\log\ell_A(\chi|_A)|\le 2^hH_0[-\log(1-2p_0)].
\tag{C1}
$$
For the product of all $\ell_A$, one can formally include all nonempty subsets of the qubits because the extra factors equal one. The coefficient of an arbitrary nonempty $T$ in the total logarithm is $\sum_{A\supseteq T}(-1)^{|A|-|T|}$, which vanishes except for the full set. The empty-set contribution is zero because $\Lambda(1)=1$. This proves the global factorization. Trivial coordinates cancel in the same way and every factor obeys $\ell_i(1)=1$. Each qubit occurs in at most $O(H_0 2^h)$ inverse factors. Equation (6) then gives positive $b_i(0)$ as the average of positive reciprocal attenuations and gives mass one at the trivial character. Character orthogonality and Eq. (C1) bound $|b_i(a)/b_i(0)|=O(p_0)$ for nonzero $a$. The convolution identity follows by multiplying Fourier transforms on the full Pauli group and pushing forward to the syndrome group.

### C.2. Positivity and envelopes

Let $d_*=\max(1,\max_j|I_j|)$. Each mark flips at most $B_*$ checks, since a synthetic factor's support is contained in some original $W_i$. Both bounds are size independent. Write $t_j(C)$ for the right side of Eq. (7). For any $C\subseteq I_j$, inclusion–exclusion defines
$$
\Pr(L_j=C\mid s_j)=\sum_{U\supseteq C}(-1)^{|U|-|C|}t_j(U).
\tag{C2}
$$
Going from $C$ to a superset $U$ changes the parity at this check at most once. The ratio of their energy multipliers is at most $e^\beta$. Thus the absolute sum over strict supersets is at most $t_j(C)e^\beta[(1+r)^{d_*}-1]$. Taking $r=q/(8d_*)$ makes the bracketed correction times $e^\beta$ at most $e^{1/8}/8<1/2$. The inverted probabilities are nonnegative and sum to $t_j(\varnothing)=1$.

Set the mark offset to $m=2c_1p_0$, with fixed $c_1$ bounding both $|b_i(a)/b_i(0)|/p_0$ and $|1-\ell_i(\chi)|/p_0$. For Eq. (8) the two signs sum to $m/r^{|D(i,a)|}$ and the no-mark probability completes the normalization. Take $p_0$ small enough that $\alpha_i(0)\ge1/2$ and $\alpha_i(a,\sigma)/\alpha_i(0)\le B/2$. An admissible choice is $B=\lambda/2$ and
$$
p_0\le c_2\lambda r^{B_*}/(1+\max_i |G_i|),
\tag{C3}
$$
for sufficiently small fixed $c_2$. Here $\lambda$ satisfies the polymer counting and seed-tail conditions, using the degree of the extended graph. Take $\beta$ large enough that $e^{-\beta/C}\le\lambda$. The envelope parameter $\lambda$ can be fixed independently of $\beta$. Substituting $r=q/(8d_*)$ into Eq. (C3) gives $p_0\le c_{\rm w}q^{B_*}$ after fixing the local degree and support bounds. This proves the rate scale in Theorem 2. When $B_*\ge1$, $u_*$ in Eq. (12) tends to zero within this rate scale as $\beta\to\infty$, so the storage criterion also holds for sufficiently large $\beta$.

For Eq. (9), expand the product by selecting either 1 or $F_i-1$ from each factor. Factors using 1 have mark probabilities summing to one. For the other factors, averaging $\sigma \alpha_i(a,\sigma)$ gives $b_i(a)/(b_i(0)r^{|D(i,a)|})$. At a given check, all those selected factors that flip it use different members of $I_j$. Its inclusion moment contributes one power of $r$ per use, cancelling the denominators, and the parity of their number gives the energy shift. This establishes Eq. (9), including labels with $D(i,a)=\varnothing$. The normalization on $\mathcal S$ follows because convolution of the pushed-forward kernels preserves mass. For Eq. (10), all active marks at one check belong to one component. The check's conditional law is determined by its bit, which is zero if the check vertex lies outside that component. The no-mark factors contribute a common product $\prod_i\alpha_i(0)$, and all remaining terms factor over components. Removing marks from $K$ gives a satisfying history of weight at most $C|\tau_K|$, so $|K|\le C|\tau_K|+|A(K)|$. This proves the envelope bound for the marked weights.

### C.3. Exact ratios from signed outcomes

For Eq. (11) draw $\chi$ uniformly and accept it with probability $1/(2\ell_i(\chi))$, retrying with fresh draws. This gives the desired tilted law. Multiplying $\chi(a)(1-\ell_i(\chi))$ by the unnormalized tilt and summing over characters subtracts $\sum_\chi\chi(a)=0$ for $a\ne0$, proving Eq. (11).

Write $\ell_i(\chi)=P/Q$ with $P,Q$ strictly positive means of independent signed probes, or products of such means. This also includes $\ell_i=\lambda_i$ by taking $Q=1$. Every product in Eq. (5) uses a fixed number of independent probes. A character-acceptance coin uses $Q/(2P)$. Conditional on the accepted character, with $v=\sigma\chi(a)$, draw a coin of probability
$$
\frac{Q/2+v(Q-P)/(2m)}{Q}
=\frac12+\frac{v(1-\ell_i(\chi))}{2m}.
\tag{C4}
$$
Equation (C1) and the design choice of $m$ keep this probability in $[1/4,3/4]$. Multiply the resulting bit by an independent bit with known probability $m/[r^{|D(i,a)|}\alpha_i(0) B]$. The known probability is at most one because the sum over the sign pair of the activity ratios is at most $B$. The marginal success probability is $\alpha_i(a,\sigma)/[\alpha_i(0) B]$.

More generally, to realize $N_c/D_c$, suppose $N_c$ and $D_c-N_c$ are affine in the available means and both exceed a known positive constant. For either affine form $L=\ell_0+\sum_j\ell_j x_j$, choose a rational $C_c$ greater than twice its absolute coefficient sum and large enough for both forms. Mix the constant sign and signs of mean $x_j$ with probabilities $|\ell_j|/C_c$, using signs of the coefficients, and a fair sign for the remaining probability. The output sign has mean $L/C_c$. Its negative bit has unknown probability $x=(1-L/C_c)/2$ in a fixed interval strictly below $1/2$ and bounded away from zero. The fast linear Bernoulli factory of Nacu and Peres [33] produces a bit of probability $2x$ with a uniform exponential tail in the number of input bits. Complement to produce $L/C_c$. To turn the two bits into a categorical draw, use a Bernoulli race [62]. Randomly choose between $N_c$ and $D_c-N_c$, flip the corresponding bit, and repeat until success. The probability of choosing $N_c$ on success is $N_c/D_c$, and the success probability per trial is $D_c/(2C_c)$, uniformly positive. Strict positive margins for $Q/(2P)$ follow by taking $|\ell_i-1|\le1/4$ and using a common positive lower bound on $P,Q$. Equation (C4) has strict margins by construction. All mixtures, product probes, and rejection loops have uniform exponential moments for their probe counts at fixed parameters.

For a candidate polymer with proposal envelope $g(K)$, use the known prescreen probability $e^{-\beta|\tau_K|}(2B)^{|A(K)|}/g(K)$. On passing, sample the involved $L_j$, then for each active mark use the coin just constructed and an independent coin of probability $F_i/2$. Accept only if all coins pass. Its marginal probability is $w_*(K)/g(K)$. Membership, prescreening, and conflict tests can avoid unnecessary trials in the forward ancestor pass. For a common update of several initial states, first complete the candidate's coins independently of the state, then reuse the same accepted candidate or empty proposal in each trajectory.

### C.4. Stable preparation and measurement error

Under state-preparation and measurement noise, identifiable Pauli quantities can depend on the reference frame and accessible circuits [43, 44]. Here allow unknown preparation and measurement imperfections with a stable contrast on the selected Pauli $P_{\rm ax}$. Choose a fair sign $z$, issue preparation instruction $z$ with actual state $\rho_z$, then run either a matched zero-use or one-use reference circuit in the same ideal frame and record $zY$ for readout $Y=\pm1$. The readout can be represented by an expectation operator $Q_{\rm ax}$. If it is of the form $q_0I+q_P P_{\rm ax}$, off-axis components of preparation do not matter. Alternatively one can require that the traceless preparation difference $\rho_+-\rho_-$ have only the selected Pauli component and allow arbitrary stable readout. In both cases the sign choice cancels the additive readout bias.

When both ends can have off-axis components, apply a uniformly random Pauli $R_{\rm tw}$ after preparation and additionally multiply the recorded sign by $\chi_{P_{\rm ax}}(R_{\rm tw})$. Character orthogonality removes all other Pauli components. This implementation needs the specified Pauli conjugation. A fixed Pauli error in that conjugation independent of its instruction and the reference circuit length can be absorbed in the contrast. With the selected axis isolated, the zero-use and one-use means are
$$
\mathbb E W_0=A,\qquad \mathbb E W_1=A\Lambda_{\rm ax},
\tag{C5}
$$
where $\Lambda_{\rm ax}$ is the relevant local or whole-layer attenuation. With noiseless conjugation the contrast is $A=q_P\operatorname{Tr}[P_{\rm ax}(\rho_+-\rho_-)]/2$. The model assumes a known positive lower bound $A_*$ on all contrasts, whose values can otherwise vary with probe and position. The zero-use and one-use circuits must share the preparation, readout, and ideal Pauli frame. Without isolated axes their means can mix several attenuations.

Use $A\Lambda_{\rm ax}/A$ in place of each attenuation and form numerator and denominator products from fresh trials. For a whole-layer factor each probe contributes a one-use mean to one product and a zero-use mean to the other. Thus $P,Q\ge [A_*(1-2p_0)^{hH_0}]^{2^h}$ is a common lower bound. The same ratio constructions apply. In particular, the method does not need to generate an exact coin of probability $(1-\Lambda_{\rm ax})/2$ from the imperfect instruments. At $0<A<1$, finite signed observation sequences can all have positive probability both when $\Lambda_{\rm ax}=1$ and when $\Lambda_{\rm ax}<1$ in the supported interval. Absolute continuity up to almost sure stopping prevents a universal exact factory for a coin that is zero at the first setting and positive at the second. The offset in Eq. (C4) avoids this boundary.

<a id="appendix-d"></a>
## Appendix D. Perfect samplers and resource bounds

### D.1. Local proposals

Let the history graph have $M$ vertices and maximum degree at most $\Delta\ge2$. At an anchor vertex $v$, start an exploration with $v$ active. Test each previously unqueried neighbor of an active vertex independently with probability $r_{\rm p}=1/(2\Delta)$ of being active, and continue only from active vertices. The final connected set $K$ has probability
$$
g_v(K)=r_{\rm p}^{|K|-1}(1-r_{\rm p})^{|\partial K|}
\ge r_{\rm p}^{-1}[r_{\rm p}(1-r_{\rm p})^\Delta]^{|K|}.
\tag{D1}
$$
Here $\partial K$ is the external vertex boundary. The number tested has a uniform exponential tail, by domination by a branching process with bounded offspring and mean below one. Testing membership requires only the constraints meeting $K$. As in the percolation proposals of Blanca, Cannon, and Perkins [24], discard nonmembers and thin the others using their desired probability divided by $g_v(K)$. Take
$$
0<\lambda\le
\min\{r_{\rm p}(1-r_{\rm p})^\Delta,\ (4\Delta^2)^{-1},\ [8(\Delta+1)]^{-1}\},
\tag{D2}
$$
decreasing it further if needed for Eq. (4). Then $a(K)=\lambda^{|K|}\le g_v(K)$ for every anchor $v\in K$. For no write noise take $\beta$ such that $w(K)\le a(K)$. With noise, use $w_*(K)\le a(K)$ from Appendix C. Write $w'$ for the appropriate activity.

<a id="app-d-chain"></a>
### D.2. Discrete-time sampler and finite bit budget

Choose a uniform vertex $v$ at each step. With probability $1/2$ attempt to delete the current polymer covering $v$, staying put if there is none. With the other half of the coin, draw a proposal using Eq. (D1) thinned by $w'(K)/g_v(K)$, and insert it if compatible with the current state. The total transition probability to add $K$ when possible is $|K|w'(K)/(2M)$ and the reverse deletion probability is $|K|/(2M)$, giving detailed balance for the product activities. Positive-weight configurations communicate through the empty configuration, and the chain has a self-loop.

For the common random updates, keep the collection $B_{\rm com}$ of known common polymers and a set $U$ containing the support of every uncertain polymer of every trajectory. Start with $B_{\rm com}=\varnothing$ and $U$ equal to the full graph. Delete any known common polymer covering a deletion vertex $v$, and delete $v$ from $U$. A common proposal already present or conflicting with $B_{\rm com}$ introduces no uncertainty. A proposal compatible with $B_{\rm com}$ at distance greater than one from $U$ enters every trajectory and is recorded as common. Otherwise include the proposal support in $U$. These rules preserve the invariant including for a trajectory that already contains an uncertain proposal. The output is common as soon as $U=\varnothing$.

The expected growth of $|U|$ from insertions is at most
$$
\frac{1}{2M}\sum_{u\in U}\sum_{K:\operatorname{dist}(u,K)\le1}|K|^2 w'(K).
\tag{D3}
$$
The inner sum is at most $(\Delta+1)\lambda(1+\Delta^2\lambda)/(1-\Delta^2\lambda)^3\le1/2$, using the connected-set count from [Section III](#sec-histories) and Eq. (D2). The deletion contribution is $-|U|/(2M)$. Iteration gives
$$
\Pr(U_t\ne\varnothing)\le M e^{-t/(4M)}.
\tag{D4}
$$
As a coupling-from-the-past (CFTP) sampler in the sense of Propp and Wilson [36], start with a backward window of length $\lceil4M\log(2M)\rceil$. If it fails to coalesce, double the window, keep all existing update maps, and fill only the newly added earlier interval. A trajectory started in equilibrium at any earlier time still has the equilibrium law at time zero, and the successful suffix sends every such trajectory to the same state. More explicitly, the finite-window equilibrium trajectory agrees with the first detected CFTP output except on the event that no window examined within its horizon coalesces, whose probability tends to zero by Eq. (D4). Thus the CFTP output is exactly distributed according to the target. A known polymer's insertion and deletion cost $O(|K|)$, amortized over its updates. Percolation exploration and verification give a uniform second moment per update, and replays reuse the results. A window of length $t$ costs $O(M+t)$ in second-moment norm. Multiplying by the square root of the previous window's failure probability from Eq. (D4) and summing over doublings gives $O(M\log(2M))$ expected graph work.

For parallel calls, a given mark vertex $z$ satisfies $\sum_v\Pr_v(z\in K)=\mathbb E_z |K|=O(1)$. In independent site percolation the connection probability conditional on the anchor being active is symmetric in the two endpoints. A factor has only a constant number of mark vertices, so the count $Q_i$ of probes for it in one update satisfies $\mathbb E e^{\theta Q_i}\le1+C/M$ for fixed positive $\theta$. The maximum over factors in a window of $t$ independent updates exceeds $C'(t/M+\log(2M/\delta))$ with probability at most $\delta$. Replaying or coalescence testing uses no new probes. The same second-moment summation for window doubling gives $O(\log(2M))$ expected parallel rounds. The ancestor construction below improves the total number of local trials.

The bounded-bit sampler uses this discrete chain from the empty state instead of doubling windows. To make a branch based on a known real probability, a fair-bit uniform random variable can be compared with rational enclosures of the threshold. Truncating this comparison after a given precision contributes a probability error of the order of the final enclosure width. At the supported fixed parameters, the known probabilities are products and ratios of at most $O(M)$ local expressions, with denominators bounded below by $e^{-O(M)}$. Thus, for any precision request, polynomially many bits suffice. The mixing error is controlled by Eq. (D4).

Here is a bit implementation of the linear factories needed by Appendix C. Use the lower and upper Bernstein coefficients in Lemmas 8–9 of Ref. [33] with a rational clipping margin, before their integer rounding. Begin at a fixed dyadic stage large enough that all coefficients lie in $[0,1]$, then double the stage size. For the chosen compact interval below the linear boundary, their coefficient compatibility and exponential convergence hold. Let $a_n(k)\le b_n(k)$ be those coefficients at stage $n$ and $k$ heads. At a later stage $n$ following stage $m$, condition on the observed total $k$ at $n$. The conditional $m$-stage counts have the hypergeometric law. Let $A$ and $B$ be the hypergeometric averages of $a_m$ and $b_m$. The probability of reaching this stage conditional on $k$ is $B-A$. If reached, stop with output 1 with probability $(a_n(k)-A)/(B-A)$, stop with output 0 with probability $(B-b_n(k))/(B-A)$, and otherwise continue. These disjoint decisions form a probability distribution by compatibility, and induction gives the prescribed conditional probabilities of having stopped with each outcome. At the first stage use $A=0$, $B=1$. A zero denominator is reached with probability zero. Each hypergeometric average uses $O(n)$ terms made from binomial coefficients of bit size $O(n)$. Square roots and exponentials in the explicit coefficient envelopes can be evaluated by rational enclosures. The exponential tail permits truncation at $n=O(\log(1/\delta_{\rm f}))$ for factory error budget $\delta_{\rm f}$. Enclose the hypergeometric averages to width $O(\tau^2)$ so the denominator enclosure has width at most $\tau/2$, and abort if its certified lower endpoint is at most $\tau$. An abort then implies $B-A\le3\tau/2$, so it has probability at most $3\tau/2$ per stage after averaging over the heads count. Otherwise division gives a categorical threshold to error $O(\tau)$ with polynomial bit work. Taking $\tau$ of order the per-factory budget divided by the number of stages bounds the total precision error. This avoids the need to represent binary input strings as exponentially large subsets.

In one bounded attempt, the number of candidate marks is at most $O(Mt)$. Taking the reference and arithmetic errors per candidate of order $\delta/(Mt)$ and coupling all coin outcomes to their ideal versions gives the error and resource bound in [Section V](#sec-complexity). Assign a separate fraction of $\varepsilon$ to the maximum-load cap and adjust constants. Repeated seed tests and the fixed output on a budget failure complete the finite-bit version.

### D.3. Continuous-time ancestor sampler

For each polymer $K$ use an independent Poisson process of proposals with birth rate $a(K)$ on the real line and independent exponential-one lifetimes. A proposal cylinder is described by its support $K$, birth $b$, and death $d$. The ancestors of a proposal are the earlier cylinders in conflict with it and alive at its birth, the earlier blockers of those cylinders, and so on. Start by revealing cylinders alive at time zero. An ancestor procedure finds all their potential blockers before processing any acceptance decisions, as in the perfect loss-network sampler of Ferrari, Fernández, and Garcia [35].

A query $(v,t)$ reveals the cylinders covering $v$ and alive at $t$. For fixed $K\ni v$ their mean count is $a(K)$, and their ages and remaining lifetimes are independent exponential-one random variables. To realize the query, draw a Poisson-one number of proposals, sample each support by $g_v$, and filter by membership and $a(K)/g_v(K)$. For each retained proposal use independent exponential age and residual lifetime. Then discard any cylinder in an already revealed region. Store query times at each vertex in an ordered set. A duplicate region is detected exactly by finding a stored time in $[b,d)$ at any vertex of $K$. Enter the current query time after processing its batch. Conditional on the previous queries and outcomes, the unrevealed part of the Poisson process is its independent restriction to the complement of all queried regions. An adaptive query is determined by revealed data. Simulating the entire query region and discarding its already exposed part gives precisely the independent Poisson restriction on the new part. Induction over queries establishes the common-process law.

Initialize with $(v,0)$ for all $v$. Every new cylinder with support $K$ and birth $b$ triggers queries $(v,b)$ over the closed neighborhood $N[K]$. Previously recorded cylinders are already on the list. Ignore the cylinder itself when considering its earlier blockers, and compare strictly earlier births. These queries reveal exactly the potential blockers, since a conflicting support meets $N[K]$.

The sampling steps are as follows.

~~~text
Build the history graph, the possible marks, and the activity envelope.
Repeat with fresh randomness:
    Reveal the cylinders alive at zero and their candidate ancestors.
    Generate independent acceptance randomness for each requested cylinder.
    Scan cylinders from earliest birth to latest.
    Keep a cylinder when it has no live accepted conflict and its coin succeeds.
    Read the finest-level syndrome and seed at zero.
    Return the syndrome if the seed is zero or passes its legality test.
~~~

The coin in this algorithm has probability $w'(K)/a(K)$. By preparing the coins ahead of the chronological pass, one can parallelize all reference trials on the discovered cylinders. A serial implementation can skip trials for proposals already rejected by a conflict. All operations in this loop precede the physical thermal write.

### D.4. Termination and resource bounds for the ancestor sampler

Set $\alpha=(\Delta+1)\sup_v\sum_{K\ni v}|K|a(K)<1/2$ using Eq. (D2) and the connected-set count. The initial queries reveal expected total support size $O(M)$. Given a parent $K$, ignoring the already revealed region can only raise the conditional expected support size of newly found children, which is bounded by
$$
\sum_{v\in N[K]}\sum_{K'\ni v}|K'|a(K')\le\alpha |K|.
\tag{D5}
$$
Hence the total support weight is $O(M)$ in expectation and the exploration terminates almost surely. At each discovered birth all possible earlier blockers have been revealed, so the forward decisions agree with the infinite-time construction. Accepted births have rate $w'(K)$ when compatible and each live cylinder dies at rate one. This gives detailed balance with the product weights. Translation invariance of the infinite-time construction makes the zero-time output stationary, which proves exact sampling. The number of local probe calls per retained envelope cylinder has conditional expectation $O(|K|)$, giving $O(M)$ total local calls per attempt.

To account for all graph work, scan the queries in breadth-first order, assigning each new cylinder the parent that first found it. Conditional on the current generation, if one omits the overlap filter, each query gives an independent compound Poisson support weight whose first two cumulants are $\sum_{K\ni v}|K|a(K)$ and $\sum_{K\ni v}|K|^2a(K)$. The second cumulant is bounded uniformly. If $Z_j$ is the total weight in generation $j$, the bounds are
$$
\mathbb E Z_{j+1}\le\alpha\mathbb E Z_j,\qquad
\mathbb E Z_{j+1}^2\le\alpha^2\mathbb E Z_j^2+C_{\rm a}\mathbb E Z_j.
\tag{D6}
$$
The root generation has second moment $O(M^2)$. The recursion gives $\|Z_j\|_2=O(M\alpha^j+\sqrt{M}\,\alpha^{j/2})$ with constants independent of $M$. The raw percolation proposals also cost work when rejected. The Poisson-one count and the subcritical exploration have uniform second moments, so conditioning on each generation and summing its second-moment work bound gives $\mathbb E H_{\rm scan}=O(M)$ and $\mathbb E H_{\rm scan}^2=O(M^2)$ for the total scan work. Balanced trees support interval queries and ordered insertions of times, and chronological sorting and the live-cylinder checks take $O(H_{\rm scan}\log(2+H_{\rm scan})+M)$ operations. At each site store its most recent accepted cylinder and treat it as empty after the recorded death. Neighbor queries suffice to find a conflict. The logarithm bound $\log(2+H_{\rm scan})\le\log(2+M)+H_{\rm scan}/M$ gives the expected $O(M\log(2M))$ graph and comparison count.

For per-factor probe load, weight each discovered cylinder by $|K|e^{-\theta b}$, with $0<\theta<1-\alpha$. Conditional on a local query time, a cylinder's age has the exponential-one law before filtering. The expected discounted child weight is bounded by the parent weight times $\alpha/(1-\theta)<1$. The analogous root weight summed over all root queries has mean $O(M)$. It follows that
$$
\Pr\bigl(\min b<-L\bigr)\le C_{\rm a} M e^{-\theta L}.
\tag{D7}
$$
For $L=O(\log(2M/\delta))$, the probability of a birth before $-L$ is at most $\delta/2$. In the deterministic window $[-L,0]$, the number of envelope cylinders touching a given factor's mark vertices is dominated by a Poisson variable of mean $O(L)$ by the anchored counts. Each cylinder can be equipped with independent factory randomness, and the number of probes it requires at any factor has a uniform exponential moment. Compound Poisson bounds and a union bound over factors give maximum load $O(\log(2M/\delta))$ with probability at least $1-\delta$. This proof applies with matched probe observations and the independent instruments used for simultaneous queries. It counts calls owed to individual factors even when physically collected in complete-layer trials.

The seed acceptance test leaves at least probability $1-O(M^{-q_{\rm seed}})$ per attempt. By independence across attempts, the expected sums of total work are the per-attempt means divided by the acceptance probability. For the maximum parallel workload let $X$ be the maximum for one attempt. The tail bound gives $\mathbb E e^{\theta' X}\le C M^{a_0\theta'}$ for sufficiently small $\theta'>0$ and a constant $a_0$. By Cauchy–Schwarz, $\mathbb E[e^{\theta'X}{\bf1}_{\rm illegal}]\le C' M^{a_0\theta'-q_{\rm seed}/2}<1/2$ for sufficiently large $M$ and small fixed $\theta'$. Summing a geometric series over retries gives a polynomial bound in $M$ for the moment-generating function of the sum of the attempt loads. The overall maximum load retains the $O(\log(2M/\delta))$ tail.

### D.5. Exact time comparisons

The operation count treats a time comparison as one operation. It has a fair-bit implementation using lazy uniformly random reals. When querying time $t$, record the new birth and death by pointers to $t$ and independent uniform streams $U,V$, with $b=t+\log U$ and $d=t-\log V$. Identical pointers can be compared directly. For distinct random times refine rational enclosures until disjoint. Conditional densities at creation are bounded by one, so apart from reused pointers, equality has probability zero. A union bound in generation order with the second moment of the scan work gives probability $O(M^2 x)$ of two distinct times coming within distance $x$. In detail, before generating the $j$th fresh time there are at most $j$ earlier times, with conditional collision probability at most $2jx$. Summation over generated times uses the second moment of their number. The largest absolute time and individual exponential increments are bounded by $O(\log(2M/\delta))$ except with probability $\delta$, using Eq. (D7), exponential increments and the expected number of time draws. Poisson, percolation, and thinning decisions use known probabilities and fair-bit threshold comparisons. The fixed-budget version of Theorems 1 and 2 uses the discrete chain and thus has no continuous-time comparison cost.

<a id="appendix-e"></a>
## Appendix E. Whole-register lifetime for coherent local Davies couplings

We use the Gorini–Kossakowski–Sudarshan–Lindblad generator form [63, 64] with Davies frequency components [18]. A jump may be a coherent linear combination of local Pauli components at the same site and Bohr frequency. We use $[H,J]=\omega J$ with $\omega>0$ for absorption. Assume the physical Gibbs state is stationary, jump rates are absorbed into the jumps, and $\sum_J\|J\|^2=O_\beta(N)$. The Lamb shift is a Hermitian combination of products of coupling components at the same site and frequency, with the sum of absolute coefficients times products of operator norms also $O_\beta(N)$. These hypotheses include the independent single-qubit Pauli Davies model. The argument also allows uniformly bounded support when the same stationarity, support, frequency, and total norm bounds hold. Chesi, Loss, Bravyi, and Terhal use the equilibrium weight of unstable blocks to bound storage errors for one logical qubit and discuss coherent coupling operators [40]. We use this equilibrium quantity to bound the diamond error on the entire register after the noisy thermal write.

### E.1. Decoded coordinates

Use the unitary identification $R(s)V|\psi\rangle\mapsto|\psi\rangle_L\otimes|s\rangle_S$. In these coordinates the physical Hamiltonian is $I_L\otimes H_S$ and its Gibbs state is $I_L/d\otimes\pi$, with $d=2^k$, $H_S|s\rangle=|s||s\rangle$, and $\pi=\sum_s\pi_\beta(s)|s\rangle\langle s|$. The final recovery simply traces out $S$. Let $B_{\rm bad}$ project onto the syndrome blocks that admit a nontrivial logical action for a Hermitian Pauli on any allowed coupling support. Set $\zeta=\operatorname{Tr}(\pi B_{\rm bad})$. Decompose each allowed Pauli into at most a fixed number of pure single-qubit Paulis. A nontrivial logical action requires a bad pure step at some intermediate syndrome, which is translated by a syndrome of bounded weight from its initial source. As in [Section VI](#sec-lifetime), the BDL and Yuan equilibrium bounds and a union bound give $\zeta\le\operatorname{poly}(N)e^{-aD_N}$.

For any Pauli term $P$ with $a=S(P)$, the frequency component is
$$
P_\omega=P\sum_{s:\,|s+a|-|s|=\omega}\Pi_s,
\tag{E1}
$$
where $\Pi_s$ is the physical syndrome projector. This follows by resolving the energy projections into syndrome blocks. The logical action on a good input block is scalar, and the same holds for the adjoint since $P_\omega^\dagger=P_{-\omega}$ for a Hermitian Pauli. Thus for a coherent jump $J$ and its logical scalar part
$$
K=I_L\otimes \tfrac1d\operatorname{Tr}_L J,\qquad D_J=J-K,
\tag{E2}
$$
we have $D_J=D_J B_{\rm bad}=B_{\rm bad}D_J$, with the identity on $L$ implicit. The normalized partial trace is contractive in operator norm, giving $\|K\|\le\|J\|$ and $\|D_J\|\le2\|J\|$. The scalar part retains the frequency $\omega$. In the syndrome factor it obeys $K\pi=e^{\beta\omega}\pi K$, with identities on other factors implicit. Bounded check and coupling supports make $|\omega|=O(1)$.

### E.2. Uniform generator bound

Take an arbitrary joint density matrix $\rho_{LR}$ on the logical register and a reference, and set $X=\rho_{LR}\otimes\pi$. All bath operators act as identity on the reference. Write $B=B_{\rm bad}$ tensored with the identities. The relation $[X,B]=0$ gives $\|BX\|_1=\|XB\|_1=\zeta$. For all relevant coupling components $a,b$,

$$
\begin{split}
\|D_a X\|_1 &\le \|D_a\|\zeta,\qquad
\|X D_a^\dagger\|_1 \le \|D_a\|\zeta,\\
\|D_a^\dagger K_b X\|_1
 &=e^{\beta\omega_b}\|D_a^\dagger X K_b\|_1\\
 &\le e^{\beta\omega_b}\|D_a\|\|K_b\|\zeta .
\end{split}
\tag{E3}
$$

For the last inequality, use $K_bX=e^{\beta\omega_b}XK_b$ and $D_a^\dagger=D_a^\dagger B$. The frequency relation gives the Gibbs weight $\zeta$ for a bad block reached by $K_b$.

Replacing a jump $J$ by $K$ changes the jump term by $D_J XJ^\dagger+KXD_J^\dagger$. The difference of the anticommutator operators is $J^\dagger D_J+D_J^\dagger K$, and the difference of a Lamb-shift product is $J_a^\dagger D_b+D_a^\dagger K_b$. Apply Eq. (E3) after multiplying these products by $X$ on the right. Taking adjoints supplies the corresponding estimates for multiplication on the left of the full Hermitian anticommutator or Lamb-shift operator. The scalar replacements preserve Hermiticity of the Lamb shift. The bare Hamiltonian acts only on the syndrome factor. Writing $\mathcal L$ for the full generator and $\mathcal L_0=\mathrm{id}_L\otimes\mathcal G_0$ for the scalar replacement, the norm assumptions give

$$
\|[(\mathcal L-\mathcal L_0)\otimes\mathrm{id}_R](X)\|_1
\le C_\beta N\zeta.
\tag{E4}
$$

The physical Gibbs state is stationary under $\mathcal L$. Its partial trace over the logical factor gives

$$
\|\mathcal G_0(\pi)\|_1
=\big\|\operatorname{Tr}_L[(\mathcal L_0-\mathcal L)(I_L/d\otimes\pi)]\big\|_1
\le C_\beta N\zeta.
\tag{E5}
$$

Hence $\|(\mathcal L\otimes\mathrm{id}_R)(X)\|_1\le 2C_\beta N\zeta$ uniformly in $\rho_{LR}$. Duhamel's formula and trace-norm contraction yield

$$
\big\|(e^{t\mathcal L}\otimes\mathrm{id}_R)(X)-X\big\|_1
\le 2C_\beta Nt\zeta .
\tag{E6}
$$

Tracing out the syndrome and maximizing over reference-assisted inputs gives the diamond-norm bound for the ideally written and recovered channel. The actual noisy write adds at most twice the bad-write probability in diamond norm. A fixed sampling budget adds at most $2\varepsilon$. Combining these errors gives Eq. (2) for the coherent bath.

<a id="references"></a>
## References

1. B. J. Brown, D. Loss, J. K. Pachos, C. N. Self, and J. R. Wootton, “Quantum memories at finite temperature,” Rev. Mod. Phys. **88**, 045005 (2016). [DOI](https://doi.org/10.1103/RevModPhys.88.045005).
2. E. Dennis, A. Kitaev, A. Landahl, and J. Preskill, “Topological quantum memory,” J. Math. Phys. **43**, 4452–4505 (2002). [DOI](https://doi.org/10.1063/1.1499754).
3. R. Alicki, M. Horodecki, P. Horodecki, and R. Horodecki, “On thermal stability of topological qubit in Kitaev's 4D model,” Open Syst. Inf. Dyn. **17**, 1–20 (2010). [DOI](https://doi.org/10.1142/S1230161210000023).
4. S. Bravyi and B. Terhal, “A no-go theorem for a two-dimensional self-correcting quantum memory based on stabilizer codes,” New J. Phys. **11**, 043029 (2009). [DOI](https://doi.org/10.1088/1367-2630/11/4/043029).
5. S. Balasubramanian, M. Davydova, and T.-C. Lin, “A passive self-correcting quantum memory in three dimensions,” [arXiv:2605.10943v1](https://arxiv.org/abs/2605.10943v1) (2026).
6. A. C. Yuan, “Almost optimal self-correcting quantum memories in $D\ge 3$ dimensions,” [arXiv:2612.02133v1](https://arxiv.org/abs/2612.02133v1) (2026).
7. T. Bergamaschi, R. Gheissari, and Y. Liu, “Rapid mixing for Gibbs states within a logical sector: A dynamical view of self-correcting quantum memories,” Proc. ACM–SIAM Symp. Discrete Algorithms (SODA), 3407–3422 (2026). [DOI](https://doi.org/10.1137/1.9781611978971.123).
8. D. Hangleiter, N. Ju, and U. Vazirani, “Code Swendsen–Wang dynamics,” [arXiv:2510.08446v4](https://arxiv.org/abs/2510.08446v4) (2026).
9. R. Ma, V. Khemani, and S. Sang, “Circuit-based characterization of finite-temperature quantum phases and self-correcting quantum memory,” PRX Quantum **7**, 033052 (2026). [DOI](https://doi.org/10.1103/sh48-wmy4).
10. K. Temme, S. Bravyi, and J. M. Gambetta, “Error mitigation for short-depth quantum circuits,” Phys. Rev. Lett. **119**, 180509 (2017). [DOI](https://doi.org/10.1103/PhysRevLett.119.180509).
11. S. Endo, S. C. Benjamin, and Y. Li, “Practical quantum error mitigation for near-future applications,” Phys. Rev. X **8**, 031027 (2018). [DOI](https://doi.org/10.1103/PhysRevX.8.031027).
12. E. van den Berg, Z. K. Minev, A. Kandala, and K. Temme, “Probabilistic error cancellation with sparse Pauli–Lindblad models on noisy quantum processors,” Nat. Phys. **19**, 1116–1121 (2023). [DOI](https://doi.org/10.1038/s41567-023-02042-2).
13. H. Xie, N. Yoshioka, K. Tsubouchi, and Y. Li, “Noise-agnostic unbiased quantum error mitigation for logical qubits,” Phys. Rev. Lett. **136**, 010603 (2026). [DOI](https://doi.org/10.1103/2n23-4qg8).
14. A. R. Calderbank and P. W. Shor, “Good quantum error-correcting codes exist,” Phys. Rev. A **54**, 1098–1105 (1996). [DOI](https://doi.org/10.1103/PhysRevA.54.1098).
15. A. M. Steane, “Error correcting codes in quantum theory,” Phys. Rev. Lett. **77**, 793–797 (1996). [DOI](https://doi.org/10.1103/PhysRevLett.77.793).
16. N. Metropolis, A. W. Rosenbluth, M. N. Rosenbluth, A. H. Teller, and E. Teller, “Equation of state calculations by fast computing machines,” J. Chem. Phys. **21**, 1087–1092 (1953). [DOI](https://doi.org/10.1063/1.1699114).
17. R. J. Glauber, “Time-dependent statistics of the Ising model,” J. Math. Phys. **4**, 294–307 (1963). [DOI](https://doi.org/10.1063/1.1703954).
18. E. B. Davies, “Markovian master equations,” Commun. Math. Phys. **39**, 91–110 (1974). [DOI](https://doi.org/10.1007/BF01608389).
19. B. Schumacher, “Sending entanglement through noisy quantum channels,” Phys. Rev. A **54**, 2614–2628 (1996). [DOI](https://doi.org/10.1103/PhysRevA.54.2614).
20. J. Watrous, “The Theory of Quantum Information,” Cambridge University Press (2018). [DOI](https://doi.org/10.1017/9781316848142).
21. R. Kotecký and D. Preiss, “Cluster expansion for abstract polymer models,” Commun. Math. Phys. **103**, 491–498 (1986). [DOI](https://doi.org/10.1007/BF01211762).
22. T. Helmuth, W. Perkins, and G. Regts, “Algorithmic Pirogov–Sinai theory,” Probab. Theory Relat. Fields **176**, 851–895 (2020). [DOI](https://doi.org/10.1007/s00440-019-00928-y).
23. Z. Chen, A. Galanis, L. A. Goldberg, W. Perkins, J. Stewart, and E. Vigoda, “Fast algorithms at low temperatures via Markov chains,” Random Struct. Algorithms **58**, 294–321 (2021). [DOI](https://doi.org/10.1002/rsa.20968).
24. A. Blanca, S. Cannon, and W. Perkins, “Fast and perfect sampling of subgraphs and polymer systems,” ACM Trans. Algorithms **20**, 5 (2024). [DOI](https://doi.org/10.1145/3632294).
25. D. J. Williamson and N. Baspin, “Layer codes,” Nat. Commun. **15**, 9528 (2024). [DOI](https://doi.org/10.1038/s41467-024-53881-3).
26. A. C. Yuan, “Optimal codes in $D\ge 3$ dimensions,” [arXiv:2612.02151v1](https://arxiv.org/abs/2612.02151v1) (2026).
27. S. T. Flammia and J. J. Wallman, “Efficient estimation of Pauli channels,” ACM Trans. Quantum Comput. **1**, 3 (2020). [DOI](https://doi.org/10.1145/3408039).
28. R. Harper, S. T. Flammia, and J. J. Wallman, “Efficient learning of quantum noise,” Nat. Phys. **16**, 1184–1188 (2020). [DOI](https://doi.org/10.1038/s41567-020-0992-8).
29. S. T. Flammia and R. O'Donnell, “Pauli error estimation via population recovery,” Quantum **5**, 549 (2021). [DOI](https://doi.org/10.22331/q-2021-09-23-549).
30. M. S. Keane and G. L. O'Brien, “A Bernoulli factory,” ACM Trans. Model. Comput. Simul. **4**, 213–219 (1994). [DOI](https://doi.org/10.1145/175007.175019).
31. K. Łatuszyński, I. Kosmidis, O. Papaspiliopoulos, and G. O. Roberts, “Simulating events of unknown probabilities via reverse time martingales,” Random Struct. Algorithms **38**, 441–452 (2011). [DOI](https://doi.org/10.1002/rsa.20333).
32. G. Morina, K. Łatuszyński, P. Nayar, and A. Wendland, “From the Bernoulli factory to a dice enterprise via perfect sampling of Markov chains,” Ann. Appl. Probab. **32**, 327–359 (2022). [DOI](https://doi.org/10.1214/21-AAP1679).
33. Ș. Nacu and Y. Peres, “Fast simulation of new coins from old,” Ann. Appl. Probab. **15**, 93–115 (2005). [DOI](https://doi.org/10.1214/105051604000000549).
34. M. Huber, “Nearly optimal Bernoulli factories for linear functions,” Comb. Probab. Comput. **25**, 577–591 (2016). [DOI](https://doi.org/10.1017/S0963548315000371).
35. P. A. Ferrari, R. Fernández, and N. L. Garcia, “Perfect simulation for interacting point processes, loss networks and Ising models,” Stochastic Process. Appl. **102**, 63–88 (2002). [DOI](https://doi.org/10.1016/S0304-4149%2802%2900180-1).
36. J. G. Propp and D. B. Wilson, “Exact sampling with coupled Markov chains and applications to statistical mechanics,” Random Struct. Algorithms **9**, 223–252 (1996). [DOI](https://doi.org/10.1002/%28SICI%291098-2418%28199608/09%299%3A1/2%3C223%3A%3AAID-RSA14%3E3.0.CO%3B2-O).
37. M. Huber, “Perfect sampling using bounding chains,” Ann. Appl. Probab. **14**, 734–753 (2004). [DOI](https://doi.org/10.1214/105051604000000080).
38. A. C. Yuan, “One-shot any code,” [arXiv:2610.02137](https://arxiv.org/abs/2610.02137) (2026).
39. K. Temme, “Thermalization time bounds for Pauli stabilizer Hamiltonians,” Commun. Math. Phys. **350**, 603–637 (2017). [DOI](https://doi.org/10.1007/s00220-016-2746-0).
40. S. Chesi, D. Loss, S. Bravyi, and B. M. Terhal, “Thermodynamic stability criteria for a quantum memory based on stabilizer and subsystem codes,” New J. Phys. **12**, 025013 (2010). [DOI](https://doi.org/10.1088/1367-2630/12/2/025013).
41. N. Drechsler, Y. Oreg, and D. Aharonov, “Autonomous quantum memories from classical stochastic processes,” [arXiv:2610.05589](https://arxiv.org/abs/2610.05589) (2026).
42. É. Kaufmann, O. Cappé, and A. Garivier, “On the complexity of best-arm identification in multi-armed bandit models,” J. Mach. Learn. Res. **17**, 1–42 (2016). [Publication record](https://www.jmlr.org/papers/v17/kaufman16a.html).
43. S. Chen, Y. Liu, M. Otten, A. Seif, B. Fefferman, and L. Jiang, “The learnability of Pauli noise,” Nat. Commun. **14**, 52 (2023). [DOI](https://doi.org/10.1038/s41467-022-35759-4).
44. Z. Xu, G. Liu, and S. Chen, “SPAM-robust learnability of quantum dynamics,” [arXiv:2611.05561v1](https://arxiv.org/abs/2611.05561v1) (2026).
45. T. Proctor, M. Revelle, E. Nielsen, K. Rudinger, D. Lobser, P. Maunz, R. Blume-Kohout, and K. Young, “Detecting and tracking drift in quantum information processors,” Nat. Commun. **11**, 5396 (2020). [DOI](https://doi.org/10.1038/s41467-020-19074-4).
46. M. J. Kastoryano and F. G. S. L. Brandão, “Quantum Gibbs samplers: The commuting case,” Commun. Math. Phys. **344**, 915–957 (2016). [DOI](https://doi.org/10.1007/s00220-016-2641-8).
47. C.-F. Chen, M. J. Kastoryano, and A. Gilyén, “An efficient and exact noncommutative quantum Gibbs sampler,” [arXiv:2311.09207v2](https://arxiv.org/abs/2311.09207v2) (2025).
48. C.-F. Chen, M. J. Kastoryano, F. G. S. L. Brandão, and A. Gilyén, “Efficient quantum thermal simulation,” Nature **646**, 561–566 (2025). [DOI](https://doi.org/10.1038/s41586-025-09583-x).
49. C. Yin and V. Khemani, “Fast mixing and thermal phases from strong decay of correlations,” [arXiv:2611.17433v2](https://arxiv.org/abs/2611.17433v2) (2026).
50. J. Haah, “Local stabilizer codes in three dimensions without string logical operators,” Phys. Rev. A **83**, 042330 (2011). [DOI](https://doi.org/10.1103/PhysRevA.83.042330).
51. S. Bravyi and J. Haah, “Quantum self-correction in the 3D cubic code model,” Phys. Rev. Lett. **111**, 200501 (2013). [DOI](https://doi.org/10.1103/PhysRevLett.111.200501).
52. S. Stengele, L. Caha, Á. Capel, and S. Warzel, “Haah's 3D cubic code thermalizes rapidly,” [arXiv:2609.39959](https://arxiv.org/abs/2609.39959) (2026).
53. K. P. Michnicki, “3D topological quantum memory with a power-law energy barrier,” Phys. Rev. Lett. **113**, 130501 (2014). [DOI](https://doi.org/10.1103/PhysRevLett.113.130501).
54. S. Gu, L. Caha, S. H. Choe, Z. He, A. Kubica, and E. Tang, “Layer codes as partially self-correcting quantum memories,” Phys. Rev. Lett. **136**, 210601 (2026). [DOI](https://doi.org/10.1103/x4z2-f4gg).
55. D. J. Williamson, “Partial self-correction in layer codes,” Phys. Rev. Lett. **137**, 090601 (2026). [DOI](https://doi.org/10.1103/mb89-8436).
56. N. Baspin, “The free energy barrier: An Eyring–Polanyi bound for stabilizer Hamiltonians, with applications to quantum error correction,” [arXiv:2509.17356](https://arxiv.org/abs/2509.17356) (2025).
57. B. Roberts, J. M. Koh, Y. Tan, and N. Y. Yao, “Cored product codes for quantum self-correction in three dimensions,” [arXiv:2510.05479v2](https://arxiv.org/abs/2510.05479v2) (2026).
58. P. Hayden, “Robust passive quantum memory in three dimensions, Part I: Thermal and zero-temperature perturbative stability,” [arXiv:2611.21749v1](https://arxiv.org/abs/2611.21749v1) (2026).
59. J. Liu, D. Ma, and J. Fang, “Robust quantum memory in thermal equilibrium,” [arXiv:2611.36879v1](https://arxiv.org/abs/2611.36879v1) (2026).
60. Y. Hong, J. Guo, and A. Lucas, “Quantum memory at nonzero temperature in a thermodynamically trivial system,” Nat. Commun. **16**, 316 (2025). [DOI](https://doi.org/10.1038/s41467-024-55570-7).
61. C. Yin, Y. Li, B. Placke, and V. Khemani, “Local redundancies are necessary for long-lived memories in finite spatial dimensions,” [arXiv:2611.29689](https://arxiv.org/abs/2611.29689) (2026).
62. S. M. Schmon, A. Doucet, and G. Deligiannidis, “Bernoulli race particle filters,” Proc. Mach. Learn. Res. **89**, 2350–2358 (2019). [Publication record](https://proceedings.mlr.press/v89/schmon19a.html).
63. V. Gorini, A. Kossakowski, and E. C. G. Sudarshan, “Completely positive dynamical semigroups of $N$-level systems,” J. Math. Phys. **17**, 821–825 (1976). [DOI](https://doi.org/10.1063/1.522979).
64. G. Lindblad, “On the generators of quantum dynamical semigroups,” Commun. Math. Phys. **48**, 119–130 (1976). [DOI](https://doi.org/10.1007/BF01608499).
