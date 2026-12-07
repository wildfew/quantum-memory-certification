# Limits of quantum memory certification from local error statistics

Qiwei Zhang

## Abstract

Correlations among physical errors can limit the reliability of a quantum memory. Yet a memory can erase its logical input while reproducing the joint statistics of the full stabilizer syndrome and every pair of errors in a reliable memory. Here, we determine how the worst block entanglement infidelity after optimal recovery depends on the number of sites probed jointly with the syndrome. For quantum low-density parity-check codes of linear distance at a sufficiently low fixed depolarizing rate, the largest compatible infidelity scales as $\Theta(n^{-\lfloor k/2\rfloor})$ for any fixed number $k$ of probes on $n$ qubits. Two probes suffice for a vanishing bound, whereas exponential suppression requires a number proportional to $n$. On a rotated surface code, the same calibration permits complete logical depolarization, with infidelity $3/4$, even for a growing number of probes. We construct correlated errors that conceal a logical operator by randomizing stabilizers along its support. For finite-range Gibbs noise on the patch, exact agreement on single sites and interaction sets restores exponential suppression in the distance at low noise with fixed probe order. These results establish a geometry-dependent separation between quantum code families under the same joint calibration.

<a id="sec-intro"></a>

## I. Introduction

A stabilizer measurement can reveal where an error string ends while leaving its route across a quantum memory uncertain. Two strings with the same endpoints can differ by a logical operator [[1](#ref-1), [2](#ref-2)]. If they do, a decoder that corrects one will fail on the other. The syndrome and a few physical error measurements may distinguish the routes. In a separate calibration experiment, Bell pairs reveal the Pauli letters on selected qubits without a logical readout. Suppose the calibration reproduces the syndrome distribution of an independent noise model and, within each syndrome sector, the joint error probabilities at every pair of qubits. Even exact agreement leaves open how often the decoder chooses the wrong logical class.

Consider a code operating well below its decoding threshold. In a memory experiment that prepares and measures a known logical state, one can count errors in the chosen logical basis [[3](#ref-3), [4](#ref-4)]. As the code grows, the number of runs needed to see even one failure can become prohibitive. Physical errors and changes in the check record remain frequent in this regime. Statistical-mechanical models relate these faults to logical errors for specified independent or correlated noise [[2](#ref-2), [5](#ref-5)]. Theoretical treatments of long-range correlations can instead bound microscopic interaction strengths [[6](#ref-6)] or impose concentration conditions on a hidden random field [[7](#ref-7)]. Experiments on superconducting processors have resolved both correlated relaxation events and bursts of errors across many qubits [[8](#ref-8), [9](#ref-9)]. The question for calibration is how tightly the observed statistics constrain such collective events.

Syndrome-based noise learning establishes when physical Pauli noise can be identified within a specified model [[10](#ref-10), [11](#ref-11)]. In their 2023 *Phys. Rev. Lett.* paper, Wagner *et al.* showed that syndrome statistics uniquely determine the logical Pauli channel when the noise is composed of independent local Pauli channels satisfying their correctability conditions [[12](#ref-12)]. Circuit-level extensions characterize which aspects of physical and logical noise are identifiable from spacetime syndromes [[13](#ref-13), [14](#ref-14)]. Measured detector correlations can guide decoder weights and estimates of logical performance [[15](#ref-15), [16](#ref-16)]. Logical accreditation uses additional verification circuits to certify the output of a fault-tolerant computation [[17](#ref-17)].

Here we allow arbitrary correlations among physical Pauli errors, requiring the joint law of the full syndrome and the errors on each set of up to $k$ qubits to match that of an independent reference. For linear-distance quantum LDPC codes on $n$ qubits, we prove that the worst compatible block entanglement infidelity after optimal recovery scales as $\Theta(n^{-\lfloor k/2\rfloor})$ at fixed $k$ and a sufficiently low fixed depolarizing reference rate. The same joint calibration permits complete logical depolarization on sufficiently large rotated surface codes of odd distance, with worst compatible infidelity exactly $3/4$ even for slowly growing $k$. The complete depolarization result extends to cubical toric codes. In a constructed hypergraph-product family, complete depolarization of a two-qubit logical subsystem gives a lower bound of $15/16$ on the worst compatible block infidelity. We also give conditions for exponential certification at fixed probe order under finite-range Gibbs noise, sharp finite-sample bounds, and the minimum Shannon entropy of a Pauli key needed to reproduce the recovered fidelity of the diagonal noise law in the coherent circuit model.

For a code of linear distance, minimum-weight recovery can fail only if a macroscopic fraction of the qubits are faulty (Fig. [1](#fig-overview)). Measuring pairs fixes the variance of that fraction and bounds the failure probability by a constant times $1/n$ at low noise. The difficult direction is to attain this order while preserving the joint law of the errors and the entire syndrome. We extract random stabilizer factors from the independent noise. A rare fluctuation then makes all these factors available at once, so that a random logical Pauli can be hidden from every allowed query. For fixed probe order, each additional pair reduces the largest possible probability of this event by a factor of order $n$. On a surface code, a narrow band of stabilizers suffices for each logical string. We let this band wander across the patch. It carries a logical string on every run, although every permitted observation still has its reference distribution. Bands in complementary directions hide both logical Paulis. Table [1](#tab-results) compares the two geometries with intermediate families.

Section [II](#sec-model) defines the calibration experiment and the recovery criterion. Sections [III](#sec-order) and [IV](#sec-products) relate the worst compatible error to the size and number of logical supports. Section [V](#sec-main) shows how topological codes can lose all logical information and when local interactions rule out that loss. We then turn from exact distributions to measurements. Section [VI](#sec-design) derives finite-sample confidence bounds and shows how to measure the relevant moments in the presence of coherent noise. Section [VII](#sec-circuit) compares three readout protocols in simulations of the Gross and Two-Gross memories. Section [VIII](#sec-discussion) returns to the open questions of probe order and access to a device.

<a id="fig-overview"></a>

![Joint observations and their implications for two classes of quantum memories.](figures/overview.png)

**Figure 1. The same calibration protocol gives different logical guarantees.** (a) Each run supplies the full syndrome $S$ and the Pauli letters at a chosen set $K$ of at most $k$ sites. Orange rings indicate two probes. Within each code family, every such joint law agrees with the independent reference. (b) For a linear-distance code a failed minimum-weight correction requires at least $d/2$ faults. The shaded tail is bounded by the measured variance at $k=2$. (c) On a rotated patch the dark blue path supports a logical string. The surrounding band of randomized checks allows the string to move off the probes. At sufficiently low fixed depolarizing rate, the worst compatible infidelity decays as $1/n$ in (b) and equals $3/4$ for all sufficiently large odd distances in (c). The drawings are schematic.

<a id="sec-model"></a>

## II. Calibration and logical recovery

### A. Joint observations

An $[[n,\ell,d]]$ stabilizer code stores $\ell\ge1$ logical qubits in $n$ physical qubits and has distance $d$. During one storage interval the memory undergoes a random Pauli word $E$ with law $P$. We omit Pauli phases. Let $S(E)$ denote the full vector of stabilizer check outcomes, expressed as syndrome bits. Removing a fixed Pauli representative for each syndrome leaves one of $4^\ell$ logical Pauli classes, denoted by $\lambda(E)$. Changing representatives permutes the classes within each syndrome [[18](#ref-18)].

We compare $P$ with a full-support product law $Q=q^{\otimes n}$. Unless specified otherwise, $q=(1-p,p/3,p/3,p/3)$ in the order $I,X,Y,Z$. For a general $q$ we use $p=1-q(I)$. For each set of sites $K$, write $E|_K$ for the Pauli letters on those sites, including identities. The set $\mathcal J_k(Q)$ of compatible laws consists of all $P$ satisfying

<a id="eq-joint"></a>

$$
\mathcal L_P(S(E),E|_K)=\mathcal L_Q(S(E),E|_K)
\quad\text{for every }K\subseteq[n]\text{ with }|K|\le k.
\tag{1}
$$

In a Pauli calibration experiment, Bell measurements reveal the selected error letters and the commuting parities $G^{\mathsf T}\otimes G$ give the syndrome for checks $G$. Our lower bounds on the worst compatible infidelity hold even with this joint access. Single-qubit product preparations and measurements give unbiased estimates of the weight moments without an entangled source (Sec. [VI E](#sec-probes)). When the reference error rate exceeds half the relative distance, our bound also uses a syndrome statistic (Sec. [VI A](#sec-score)).

The sites may be arbitrarily far apart. Order $k$ counts the sites read on one execution. Once the private randomness of an adaptive protocol is fixed, each transcript specifies a syndrome and the letters at the sites queried along that branch. Equation [(1)](#eq-joint) therefore covers adaptive choices, including choices based on earlier independent runs.

### B. Worst compatible infidelity

Let $e_*(P)$ be the minimum block entanglement infidelity over trace-preserving quantum recoveries on the damaged memory, with the logical input maximally entangled with a reference [[19](#ref-19)]. The worst compatible infidelity $J_k$ is given by

<a id="eq-bayes"></a>

$$
e_*(P)=1-\sum_s\max_\lambda P(S=s,\lambda),\qquad
J_k=\max_{P\in\mathcal J_k(Q)} e_*(P).
\tag{2}
$$

Syndrome subspaces are orthogonal. Within one subspace, Pauli orthogonality applied to the Kraus traces of a recovery shows that its entanglement fidelities following the $4^\ell$ logical Paulis sum to one. Correcting a most probable class thus attains the optimum [[20](#ref-20), [21](#ref-21)]. The decoder in Eq. [(2)](#eq-bayes) may know $P$. The upper bounds below use one fixed recovery for all compatible laws. A completely mixed output always achieves fidelity $4^{-\ell}$, so $1-4^{-\ell}$ is the largest possible infidelity.

We call a code family low-density parity-check (LDPC) if it admits stabilizer generators of bounded weight $w$ with at most $g$ generators incident on any qubit, uniformly in $n$. Table [2](#tab-notation) collects the notation. In Sec. [VI C](#sec-quantum) we pass from data qubits to individual occurrences of wires in a circuit. Logarithms are natural except for entropies in bits and explicitly indicated bases.

<a id="tab-results"></a>

**Table 1. Worst compatible block entanglement infidelity at fixed probe order.** Here $r=\lfloor k/2\rfloor$ and the reference depolarizing rate is fixed, positive and sufficiently small. The entries refer to asymptotically large codes. For the two hypergraph-product families the indicated inequalities are lower bounds.

| Code family | Distance | $J_k$ |
|---|---:|---|
| Linear-distance LDPC | $\Theta(n)$ | $\Theta(n^{-r})$ |
| $B$ disjoint linear-distance LDPC blocks of length $L$ | $\Theta(L)$ | $\Theta(\min\{1,B L^{-r}\})$ |
| Balanced hypergraph product of good classical LDPC codes with linear or infinite transpose distances | $\Theta(\sqrt n)$ | $\Omega(\min\{1,n^{(1-r)/2}\})$ |
| Constructed product with edge-expanding Tanner graphs | $\Theta(\sqrt n)$ | $\ge15/16$ |
| Rotated surface code, odd $d$ | $\sqrt n$ | $3/4$ |
| Cubical $(D,u)$ toric code | $\Theta(n^{\min(u,D-u)/D})$ | $1-4^{-\binom Du}$ |

<a id="tab-notation"></a>

**Table 2. Quantities used in the certification bounds.** The first four rows describe one storage interval. The last two distinguish finite sampling from circuit calibration.

| Symbols | Meaning |
|---|---|
| $n,\ell,d$ | Physical length, number of logical qubits and minimum distance |
| $P,Q,p$ | Unknown Pauli law, independent reference and reference fault probability |
| $S,\lambda,W,c(S)$ | Syndrome, logical class, Pauli weight and minimum weight at that syndrome |
| $k,r,J_k,W_k$ | Probe order, $\lfloor k/2\rfloor$, worst risk with joint observations and worst risk with physical marginals alone |
| $N,M,\alpha$ | Independent executions, size of the allowed query menu and noncoverage probability |
| $b,H,L,\mathcal K,P_\chi$ | Number of wire occurrences, record and logical maps, their common kernel and the diagonal law of Pauli histories |

<a id="sec-order"></a>

## III. Probe order for codes of linear distance

Consider first a memory with distance $d\ge\delta n$ at a fixed relative distance $\delta>0$. A minimum-weight decoder can fail only when the error weight $W$ reaches $d/2$. For $p<\delta/2$, pair calibration fixes the variance of $W/n$ at $p(1-p)/n$, and Chebyshev's inequality gives

$$
J_2\le\frac{p(1-p)}{n(\delta/2-p)^2}.
$$

This elementary estimate already gives the correct power of $n$. It discards the syndrome and uses a single second moment. Could the full syndrome, together with the separate distribution of every pair, improve that power? Even a third site leaves the exponent unchanged.

<a id="thm-order"></a>

**Theorem 1 (Certification order).** Let $d\ge\delta n$ in an LDPC family. There is an $\epsilon>0$ such that for every fixed $0<p<\delta/2+\epsilon$ and uniformly over $1\le k<d$,

<a id="eq-order"></a>

$$
e^{-Ck}(k/n)^{\lfloor k/2\rfloor}
\ \le\ J_k\ \le\
\min\{1,e^{Ck}(k/n)^{\lfloor k/2\rfloor}\}.
\tag{3}
$$

The constant $C$ depends only on the reference and the bounds $\delta,w,g$. For fixed $k$ the risk has order $n^{-\lfloor k/2\rfloor}$. More generally, if $2\le k=o(n)$, then $\log J_k=-\lfloor k/2\rfloor\log(n/k)+O(k)$. Certifying $\exp[-\Omega(n)]$ infidelity therefore is possible if and only if $k=\Omega(n)$. Examples include asymptotically good quantum LDPC codes and quantum Tanner codes [[22](#ref-22), [23](#ref-23), [24](#ref-24)].

The lower bound requires only bounded check weight and incidence, a fixed full-support reference and $k<d$. It holds even if the recovery receives a classical transcript of up to $k$ error letters queried adaptively on the damaged block. The upper bound uses the weight of a syndrome representative. The converse uses the freedom to change that representative by a stabilizer.

<a id="sec-leader"></a>

### A. The weight saved by degeneracy

Fix a minimum-weight correction and write $c(s)$ for its weight at syndrome $s$. On failure the residual is a nontrivial logical Pauli, so $W+c(S)\ge d$. Keeping the syndrome-dependent cost in this inequality allows us to go beyond $p=\delta/2$. Define

$$
\mu_n=\mathbb E_Q c(S)/n,\qquad
\gamma_n=d/n-p-\mu_n.
$$

For $r=\lfloor k/2\rfloor\ge1$ and $\gamma_n>0$, a useful finite-length bound is

<a id="eq-leader"></a>

$$
J_k\le
\frac{\mathbb E_Q[(W/n-p+c(S)/n-\mu_n)^{2r}]}{\gamma_n^{2r}}
\le 2\,r!\left(\frac{2}{n\gamma_n^2}\right)^r.
\tag{4}
$$

As in moment bounds for limited independence [[25](#ref-25)], expand the numerator into products of at most $2r$ distinct fault indicators times functions of the syndrome. Equation [(1)](#eq-joint) fixes every such expectation. Changing one reference letter shifts $W$ and $c(S)$ by at most one each, since multiplying a minimum representative by that letter gives a candidate for the new syndrome. Integrating the bounded-differences tail $2\exp(-nt^2/2)$ for the centered sum gives the second inequality. The same numerical bound follows from separate agreement of the syndrome and physical marginals by applying $|x+y|^{2r}\le2^{2r-1}(|x|^{2r}+|y|^{2r})$ to the two centered terms.

To bound $\mu_n$, choose a maximal collection of disjoint generator supports. For $d>1$ every qubit belongs to a check, since an untouched qubit would support a logical Pauli. Each selected check excludes at most $w(g-1)$ others. The collection therefore contains at least $\rho n$ checks with $\rho=1/[w(1+w(g-1))]$. On a selected support of size $t$, let $N_G$ count letters that match the generator and $N_I$ count identities. Multiplying by the check reduces the weight by $N_G-N_I$. Applying each favorable multiplication independently gives

<a id="eq-fold"></a>

$$
\begin{aligned}
\mu_n &\le p-\frac{1}{n}\sum_{G\ {\rm selected}} h_{|G|}(p)
\le p-\rho\min_{1\le t\le w} h_t(p),\\
h_t(p)&=\mathbb E[(N_G-N_I)_+],\qquad
(N_G,N_I,t-N_G-N_I)\sim
\operatorname{Mult}(t;p/3,1-p,2p/3).
\end{aligned}\tag{5}
$$

The event that all $t$ letters match gives $h_t(p)\ge t(p/3)^t$. Thus $\gamma_n\ge\delta-2p$ below $\delta/2$, while for $p\ge\delta/2$ we have $\gamma_n\ge\delta-2p+\rho(\delta/6)^w$. In particular, Theorem 1 holds with $\epsilon=\rho(\delta/6)^w/2$. The packing in Eq. [(5)](#eq-fold) can give a larger interval for a particular code. If $d/n$ only converges to $\delta$, apply the estimate at a slightly smaller relative distance and use continuity to retain a strict extension beyond $\delta/2$.

Inserting $r!\le r^r$ in Eq. [(4)](#eq-leader) proves the upper bound in Eq. [(3)](#eq-order) for $r\ge1$. For $r=0$ use $J_1\le1$. When $k$ is linear in $n$, choose an even moment $2r'\le k$ with $r'/n$ a sufficiently small positive constant. This gives exponential suppression. The independent reference itself has exponentially small failure throughout the positive-gap regime by the same bounded-differences inequality.

### B. Hiding a logical Pauli from every query

A logical Pauli preserves the syndrome, yet a probe can detect the letters that it changes. We need a source of randomness that masks those changes without disturbing the reference distribution. In additive Pauli notation, Appendix [A](#sec-mechanism) factors an independent reference error as

$$
E_0=B+\sum_j A_j C_j G_j.
$$

Here $G_j$ are the generators, the activation bits $A_j$ are independent Bernoulli variables of rate $a>0$, the $C_j$ are independent fair bits, and the background $B$ is independent of both families. The syndrome is $S(B)$. A queried site sees only the activations of the generators incident on it. We can therefore correlate the activations as long as their joint law on each union of $k$ incident lists stays unchanged.

On the event that every generator is active, the sum is uniform on the stabilizer group. For any $|K|<d$, the cleaning lemma [[26](#ref-26)] gives a stabilizer that agrees with a chosen logical Pauli on $K$. Adding a uniform logical Pauli on this event leaves the observed letters and syndrome unchanged in distribution, yet completely depolarizes the logical input. The cleaning stabilizer may depend on $K$. The noise law is chosen once, before the experimenter selects the sites.

How often can this event occur? Enforcing independence on arbitrary sets of $gk$ generators would count each probe up to $g$ times. Classical extremal moment bounds treat coordinate queries [[27](#ref-27), [28](#ref-28), [29](#ref-29)]. The constraints here are a biased form of hypergraph-wise independence [[30](#ref-30)]. The distinction between a site and the list of checks meeting it determines the exponent.

<a id="lem-scopes"></a>

**Lemma 1 (Simultaneous activation).** Let $m\ge1$ binary variables be covered by lists of size at most $g$, each variable appearing in at most $w$ lists. Fix $0<a<1$. For $1\le k\le m$ there is a law matching independent Bernoulli$(a)$ bits on every union of at most $k$ lists, with

<a id="eq-6"></a>

$$
\Pr(\text{all }m\text{ bits are one})
\ \ge\ e^{-Ck}(k/m)^{\lfloor k/2\rfloor}.
\tag{6}
$$

For $k>m$ the product law gives $a^m$. The constants depend only on $a,g,w$.

Appendix [B](#sec-polymer) proves the lemma by bounding nonnegative polynomials in the dual moment problem. In the graph joining generators that share a site, the support of a permitted monomial has at most $k$ connected components. Counting components yields the even-order bound. For odd $k$, a family of positive measures indexed by a parameter of either sign bounds the highest coefficient by those of lower order. This removes the extra half power that a direct second-moment estimate would lose.

With $m\le gn$, the simultaneous activation event contributes at least $1-4^{-\ell}$ times its probability to the infidelity of every recovery. If $k>m$, the product probability $a^m\ge a^k$ suffices. This proves the lower bound in Eq. [(3)](#eq-order). Since $k\log(n/k)=o(n)$ for sublinear $k$, it also proves the necessity of linear order for exponential reliability.

<a id="sec-products"></a>

## IV. Logical supports in product codes

Two memories of comparable length and distance can have different certification orders. For example, take $L$ blocks of length $L$, each with linear distance. Alternatively, retain just one short block and put the remaining qubits in a single linear-distance block. In both cases $d=\Theta(\sqrt n)$, but the first memory offers $L$ opportunities for a hidden logical error and the second only one at the short length scale.

### A. Disjoint blocks

**Corollary 1 (Direct sums).** Consider a tensor product of stabilizer codes with disjoint qubit sets of sizes $n_i$, uniformly bounded LDPC parameters and $d_i\ge\delta n_i$. Assume every code encodes at least one qubit and $\min_i n_i\to\infty$. Fix an order $k$, put $r=\lfloor k/2\rfloor$ and take a common sufficiently small fixed $p>0$. Even allowing arbitrary correlations between blocks,

<a id="eq-7"></a>

$$
J_k=\Theta\!\left(\min\left\{1,\sum_i n_i^{-r}\right\}\right).
\tag{7}
$$

Indeed every block inherits its own calibration promise. Separate minimum-weight corrections and a union bound give the upper bound. For the lower bound take independent compatible alternatives from Theorem 1. They obey the joint promise even for queries crossing several blocks. In Eq. [(2)](#eq-bayes), maximizing the product of the class masses factorizes, so the optimal success is at most $\prod_i(1-c n_i^{-r})\le \exp(-c\sum_i n_i^{-r})$. This proves Eq. [(7)](#eq-7).

For $B$ equal blocks of length $L\asymp n^\alpha$ with $BL=n$ and $0<\alpha\le1$, Eq. [(7)](#eq-7) gives vanishing risk precisely when $\alpha(1+r)>1$ (Fig. [2](#fig-orders)). The least sufficient order is $2\lfloor1/\alpha\rfloor$. Below the boundary the independent construction drives the risk to one. At equality it stays bounded away from zero. For the two memories above, Eq. [(7)](#eq-7) gives $J_2=\Theta(1)$ and $\Theta(n^{-1/2})$, respectively, along sequences admitting these block sizes. Equal-block examples require only one unbounded family of constituent lengths, taking $B=\lfloor L^{1/\alpha-1}\rfloor$.

<a id="fig-orders"></a>

![Exact moment certificates and the order required by direct sums.](figures/orders.png)

**Figure 2. Probe order and block structure.** (a) The upper bounds $\mathbb E_Q(W/n-p)^{2r}/(\delta/2-p)^{2r}$ use exact binomial moments for $p=0.01$, $\delta=0.2$ and $r=\lfloor k/2\rfloor$. Triangles (solid), circles (dashed) and squares (dotted) denote $n=100$, $1{,}000$ and $10{,}000$. Odd orders reuse the preceding even moment. (b) For disjoint blocks of length $\asymp n^\alpha$, dark dots mark $\alpha=1/(1+r)$. The worst risk tends to one in the gray region and to zero in the blue region. On the boundary it remains bounded away from zero.

### B. Hypergraph products

Let $H_i$ be binary $m_i\times n_i$ matrices with bounded row and column weights. In the hypergraph product [[31](#ref-31)] the two sets of qubits are $n_1\times n_2$ and $m_1\times m_2$ arrays, with total length $n=n_1n_2+m_1m_2$. A $Z$ word $(X,Y)$ has syndrome $H_1X+YH_2$ and the $Z$ stabilizers are $(ZH_2,H_1Z)$. The $X$ sector uses the transpose maps. Write $r_i=\dim\ker H_i$.

<a id="thm-hgp"></a>

**Theorem 2 (Product codes).** Assume $r_1,r_2>0$, $m_1=O(n_1)$ and $d>k$. At every fixed order $k$ and every fixed full-support $q$, there is a constant $c>0$, depending only on $q,k$, the degree bounds and the bound on $m_1/n_1$, such that

<a id="eq-8"></a>

$$
J_k\ \ge\ 1-\exp\!\left[-c\,r_2\,n_1^{-\lfloor k/2\rfloor}\right].
\tag{8}
$$

Thus for balanced positive-rate factors, $n_i=\Theta(\sqrt n)$ and $r_i=\Theta(n_i)$, neither pairs nor triples certify vanishing block error. Separately, there exist positive-rate square hypergraph products with $d=\Theta(\sqrt n)$ and connected, bounded-degree, edge-expanding Tanner graphs for both classical factors, for which $J_k\ge15/16$ for every fixed $k$ and all sufficiently large lengths.

To prove Eq. [(8)](#eq-8), choose a positive fraction of a coordinate basis of $\mathbb F_2^{n_2}/\operatorname{row}H_2$. With $r=\lfloor k/2\rfloor$, each selected coordinate $j$ supports a column of independent logical $Z$ operators $(u e_j^{\mathsf T},0)$, $u\in\ker H_1$. Separated columns require disjoint sets of only $O(n_1)$ generators to hide their restrictions. Lemma 1 can activate each such set independently with probability $\Omega(n_1^{-r})$. A single activated column randomizes $r_1$ logical bits. On rectangular products with $n_2\asymp n_1^\nu$ and positive seed rates the bound tends to one for $r<\nu$.

The second statement shows how a sparse change of parity-check basis can leave a toric sector inside a product whose two Tanner graphs expand. The induced two-layer Clifford maps each site to at most four sites. We factor the independent reference in the new basis, then transfer the activation pattern and cleaning witnesses from the original toric sector. The construction in Sec. V makes the conditional logical law invariant under all 16 Pauli translations on the two-qubit toric subsystem. Appendix [C](#sec-hgpproof) proves both statements.

The construction leaves open the case of products with two-sided lossless expansion [[32](#ref-32), [33](#ref-33)]. Does any fixed $k\ge4$ suffice at low rates? The constructed family has short strings with only two defects before the change of basis, so it lacks the small-set confinement used in those codes. A simple row-density test also faces an obstacle. For $H_1=H_2=H$ of size $m\times l$ with nonzero kernel, $(I_l,I_m)$ has syndrome zero and just one entry per row and column. It is logical because $I_l=ZH$ would annihilate $\ker H$. At most one of this error and the identity can be corrected from their common syndrome.

<a id="sec-main"></a>

## V. Complete logical depolarization in topological memories

The linear-distance construction randomizes all checks on a rare event. On a rotated surface code [[34](#ref-34)], a band of active checks around a single crossing suffices to hide one logical string. Two crossings in complementary directions can hide both logical Paulis. The obstruction is geometric. A fixed band would change the statistics of nearby probes. We construct a random band that crosses the patch on every run while its indicators retain exactly the prescribed local statistics.

<a id="thm-loss"></a>

**Theorem 3 (Rotated surface code).** For every full-support $q$ there exists $c_q>0$ such that for all sufficiently large odd $d$, on the $n=d^2$ rotated patch,

<a id="eq-sat"></a>

$$
1\le k\le c_q\left(\frac{\log d}{\log\log d}\right)^{1/\log_2 36}
\quad\Longrightarrow\quad J_k=\frac34.
\tag{9}
$$

<a id="sec-topology"></a>

On the cubical torus $(\mathbb Z/L\mathbb Z)^D$ put qubits on $u$-cells for $1\le u<D$. The $Z$ checks are boundaries of $(u+1)$-cells and the $X$ checks are coboundaries of $(u-1)$-cells over $\mathbb F_2$ [[2](#ref-2)]. Logical $Z$ classes are represented by primal $u$-cycles modulo boundaries, and logical $X$ classes by dual $(D-u)$-cycles modulo dual boundaries. Set $m=\binom Du$, $r_*=\max(u,D-u)$ and $A_r=\log_2[2^r(r+2)(1+2r)]$.

<a id="thm-toric"></a>

**Theorem 4 (Cubical tori).** For fixed integers $D\ge2$, $1\le u<D$ and a full-support law $q$, there exists a constant $c_{D,u,q}>0$ such that all sufficiently large tori obey

<a id="eq-toric-order"></a>

$$
1\le k\le c_{D,u,q}
\left(\frac{\log L}{\log\log L}\right)^{1/(1+A_{r_*})}
\quad\Longrightarrow\quad J_k=1-4^{-m}.
\tag{10}
$$

In each theorem one law makes the logical class uniform conditional on the syndrome and on any adaptive transcript of at most $k$ letters. The output then carries no information about the logical input. The three-dimensional edge code and the four-dimensional plaquette code attain $63/64$ and $4095/4096$, respectively. In the latter both logical operators are supported on membranes.

The constructions behind Eqs. [(9)](#eq-sat) and [(10)](#eq-toric-order) differ in the geometry of the active set. A string requires a path of active checks. A membrane requires a separating surface. In one extra dimension, mark a slab so that every path between its normal faces meets a mark, even though any sufficiently small set of marks is independent. The boundary of the region reachable from below through unmarked cells, with its flat base removed, gives a logical cycle adjacent to the marks (Fig. [3](#fig-geometry)). A product of random paths would generally correlate sites in the same fiber. Instead we cancel low-order moments within bounded neighborhoods (Appendix [D](#sec-walls)). Appendix [E](#sec-surfaceproof) thickens the marked set into an active band, proves local cleaning and treats decreasing rates, binary noise and the terminal layer of a repeated measurement circuit.

<a id="fig-geometry"></a>

![A crossing path, a separating surface and a stabilizer deformation.](figures/geometry.png)

**Figure 3. Logical operators supported near active checks.** (a) A crossing path (dark blue) and its neighborhood (light blue) determine a band of active checks. (b) A separating surface plays the same role for a membrane. (c) Multiplication by the outlined plaquette stabilizer moves the logical support (blue dots) off the probed site (orange ring). Fair stabilizer coefficients make the two restrictions equally likely. Each query may require a different deformation of the same logical representative.

<a id="sec-connected"></a>

### A. A logarithmic sufficient order

Theorems 3 and 4 allow $k$ to grow slowly with the linear size. A complementary upper bound follows by cutting a failed logical operator into connected pieces small enough for the calibration to determine their statistics. Let $\Delta_0\ge2$ bound the degree of the graph joining sites in a common check. For $k\le d$ with $s_{\min}=\lfloor k/(\Delta_0+1)\rfloor\ge1$ and $0<p<1/2$, minimum-weight correction gives

<a id="eq-connected"></a>

$$
J_k\le \frac{nk}{d}\sum_{s=s_{\min}}^{k}\Delta_0^{2(s-1)}
[2\sqrt{p(1-p)}]^s.
\tag{11}
$$

A failed residual contains a connected logical component with at least $d$ sites. At least half of them are faulty. Cutting a spanning tree into pieces of sizes $s_{\min}$ through $k$ lets us bound the failure indicator by a sum of likelihood factors on the pieces. Appendix [J.1](#sec-tree) gives the counting argument for Eq. [(11)](#eq-connected).

If $d$ grows polynomially in $n$ and $2\Delta_0^2\sqrt{p(1-p)}<1$, then $k=C\log n$ suffices for vanishing error. Independent noise permits $k=d$ and hence exponential suppression in $d$. Thus the rotated patch, cubical tori and the constructed product family all have positive independent-noise decoding thresholds but zero fixed-order thresholds for certifying vanishing block risk. For the patch, counting paths improves the sufficient interval to $p<(3/4)(1-\sqrt{8/9})$ with ideal readout. Appendix [G.1](#sec-upper) also treats noisy measurement rounds.

<a id="sec-finite"></a>

### B. Finite patches and the order of limits

At fixed distance the syndrome can improve the guarantee by several orders of magnitude. Write $W_k$ for the worst infidelity when only physical marginals through order $k$ are fixed and the decoder still sees the syndrome. At $d=13$ and $p=10^{-4}$, explicit witnesses give $W_2\ge1.43\times10^{-7}$ and $J_2\le1.854\times10^{-13}$. The ratio is at least $7.73\times10^5$ before rounding. The syndrome selects rows on which a failed correction must leave a residual edge. A product of two such row counts is a measured second moment. Appendix [G.2](#sec-windows) gives the calculation for $d=5$ through $13$. If instead $p>0$ stays fixed as $d$ grows, Theorem 3 eventually forces both risks to $3/4$.

<a id="sec-gibbs"></a>

### C. Finite-range noise and calibration precision

The preceding construction correlates checks across the patch. How much spatial information about the noise rules it out? Consider a positive Gibbs law for the physical Pauli field during one interval,

$$
P(e)=Z^{-1}\exp\!\left[\sum_{A\in\mathcal A} V_A(e_A)\right].
$$

Write $s_{\max}$ for the largest interaction size $|A|$ and $\Delta$ for the maximum degree of the noise graph, which joins any two sites sharing an interaction. Its neighborhood $N_i$ determines the conditional distribution of $E_i$ given the rest of the field. A finite interaction range on a fixed-dimensional lattice bounds $s_{\max}$ and $\Delta$ independently of $n$. The noise graph and the code's check graph may differ. A positive Markov field on a specified graph admits this representation with clique interactions [[35](#ref-35)].

<a id="prop-gibbs"></a>

**Proposition 1 (Local Gibbs certificate).** Let $P$ be a positive Gibbs law of the form above and let $Q=q^{\otimes n}$ have full support. Set $p=1-q(I)$ and $q_*=\min_{\tau\in\{I,X,Y,Z\}}q(\tau)$. Suppose $\|P_U-Q_U\|_{\rm TV}\le\varepsilon$ for every interaction set $U\in\mathcal A$ and every singleton $U=\{i\}$. If $\varepsilon=0$, then $P=Q$. If every letter has conditional probability at least $\kappa\in(0,q_*]$ given all other sites, then

<a id="eq-12"></a>

$$
\sup_{i,x}\Pr_P(E_i\ne I\mid E_{N_i}=x)
\le p+C_{s_{\max},\Delta,\kappa}\varepsilon,
\qquad
C_{s_{\max},\Delta,\kappa}=
\frac{2}{\kappa^{\Delta+1}}\sum_{s=0}^{s_{\max}-1}2^s\binom{\Delta}{s}.
\tag{12}
$$

To prove Proposition [1](#prop-gibbs), we replace one site by an independent reference letter (Appendix [J.2](#sec-localproof)). Only interactions through that site contribute to the change in relative entropy. The coefficient in Eq. [(12)](#eq-12) is therefore independent of volume, although it grows when neighborhood configurations become rare. Pair interactions require only pair and single-site marginals. A specified graph of bounded degree then needs $O(n)$ settings, with no syndrome measurements. Learning the graph or its potentials from samples is a separate inference problem [[36](#ref-36)].

A bound on interaction strength can reduce the required order to one. Let $J=\max_i\sum_{A\ni i,\,|A|\ge2}\operatorname{osc}V_A$, where the oscillation is the maximum minus the minimum. If one-site fault probabilities are at most $p+\varepsilon$, changing the neighborhood multiplies the conditional fault odds by at most $e^{2J}$. Some neighborhood has conditional fault probability no larger than the marginal. Hence a uniform upper bound on the conditional fault probability is

<a id="eq-13"></a>

$$
u_{1}=\frac{e^{2J}(p+\varepsilon)}{1-p-\varepsilon+e^{2J}(p+\varepsilon)}
\quad (p+\varepsilon<1).
\tag{13}
$$

Let $u\le1/2$ be any of the caps above and set $\Delta_0=\max\{2,g(w-1)\}$ and $\eta=2\Delta_0^2\sqrt{u(1-u)}$. When $\eta<1$, a fixed minimum-weight correction has block entanglement infidelity at most

<a id="eq-14"></a>

$$
\frac{n}{\Delta_0^2}\frac{\eta^d}{1-\eta}.
\tag{14}
$$

This follows by coupling successive fault indicators to independent Bernoulli variables of rate $u$ and counting connected logical components [[37](#ref-37)]. Appendix [J.3](#sec-caps) derives the bound and gives alternatives based on full neighborhood marginals or decay of conditional probabilities. For $d/\log n\to\infty$ the bound decays exponentially in $d$ at sufficiently small fixed noise and tolerance.

For example, suppose a rotated patch has ideal syndrome extraction, $d=127$ and a known interaction bound $J\le1$. Take $10^5$ independent samples per site and accept if no site records more than 160 faults. On acceptance the path count gives a block upper bound of $5.31\times10^{-14}$ at over 98% confidence. At the independent reference $p=0.001$, the probability of rejection is below $0.004$ (Appendix [J.4](#sec-localexample)). This inference uses the external bound on $J$. The one-site data alone cannot establish it.

<a id="sec-design"></a>

## VI. Finite-sample certification under Pauli and coherent noise

How many runs are needed to resolve the risk allowed by the population bounds? The answer depends on which sites can be read together. Even with unlimited data, an apparatus restricted to a sparse list of pairs can miss correlations that a uniformly sampled pair would reveal. We first quantify the cost of this restriction for Pauli errors, then ask how the same moments can be measured when different error histories interfere.

Consider $N$ independent executions with common unknown law $P$. The auditor sees the syndrome on each execution and can choose query sites using that syndrome, earlier executions and the letters already read on the current execution. An upper bound $U\in[0,1]$ is honest at confidence $1-\alpha$ if $\Pr_P[U\ge e_*(P)]\ge1-\alpha$ for every $P$. Its performance at the reference $Q$ is the least $u$ with $\Pr_Q[U\le u]\ge1-\alpha$. We minimize this endpoint over the permitted designs and honest bounds.

<a id="thm-budget"></a>

**Theorem 5 (Coverage and precision).** In the regime of Theorem 1, fix $k$ and $0<\alpha\le1/4$. When every set of at most $k$ sites is available, the optimal performance is

$$
\Theta\!\left(\min\left\{1,n^{-\lfloor k/2\rfloor}
+\sqrt{\frac{\log(1/\alpha)}{N}}\right\}\right).
$$

For $k=2$, suppose at most $M\le\binom n2$ distinct pairs are available. Minimizing over fixed pair graphs, the worst population risk among compatible laws is $\Theta(n/(n+M))$. The optimal confidence endpoint has the same expression as above with $n^{-1}$ replaced by $n/(n+M)$. For $k=3$, if $M$ counts nonsingleton sets of up to three sites and their subsets can also be queried, the population term is $\max\{n^{-1},n/(n+M)\}$. The design is fixed before sampling and its budget counts every nonsingleton set permitted across its possible executions. Singleton queries are free.

<a id="sec-score"></a>

### A. An audit with one scalar per shot

For $p<\delta/2$, put $\Delta=\delta/2-p$. Partition the sites into blocks of size $s=\lfloor2M/n\rfloor+1$, with a possibly smaller last block. The cliques within blocks use at most $n(s-1)/2\le M$ pairs. Draw $i$ uniformly from the $n$ sites, then draw $j$ uniformly from the block of $i$, including $i$. For $X_i=\mathbf1_{\{E_i\ne I\}}$, record $Z=(X_i-p)(X_j-p)$. Averaging first over the sampled sites gives

$$
\mathbb E[Z\mid E]
=\sum_B\frac{|B|}{n}(\bar X_B-p)^2
\ge(W/n-p)^2,
\qquad
\mathbb E_Q Z=\frac{p(1-p)}{n}\lceil n/s\rceil,
$$

where $\bar X_B$ is the fault fraction in block $B$. The inequality follows from Jensen's inequality. In the reference expectation only the draws with $i=j$ contribute. A minimum-weight correction can fail only if $W/n\ge\delta/2$, so its failure probability is at most $\mathbb E_P Z/\Delta^2$. The score has range length at most one. A one-sided Hoeffding bound with sample mean $\overline Z$ gives

<a id="eq-pairaudit"></a>

$$
U=\operatorname{clip}_{[0,1]}
\left(\frac{\overline Z+\sqrt{\log(1/\alpha)/(2N)}}{\Delta^2}\right).
\tag{15}
$$

With unrestricted queries of order $k\ge2$, set $r=\lfloor k/2\rfloor$ and use the product $Z_r$ of the centered indicators at $2r$ independently and uniformly sampled sites, with replacement. A repeated index uses the same measured bit. Then $\mathbb E[Z_r\mid E]=(W/n-p)^{2r}$. At $Q$ its mean is the $2r$th central moment of a binomial proportion, bounded by $2\,r!/(2n)^r$ from the two-sided Hoeffding tail. For a distance promise $n=1000$, $d\ge200$ and $p=0.01$, the exact moments give population certificates of $1.223\times10^{-3}$, $4.624\times10^{-6}$ and $3.178\times10^{-8}$ at orders two, four and six, rounded up.

For the larger noise interval of Sec. III, take $\mu^+$ to be the bound in Eq. [(5)](#eq-fold) or the exact $\mu_n$, and put $\gamma=d/n-p-\mu^+>0$. Use the score

$$
Y=\mathbf1_{\{c(S)/n>\mu^++\gamma/2\}}+(2/\gamma)^{2r}Z_r.
$$

For the pair budget, take $r=1$ and replace $Z_r$ by the partition score. If the syndrome alarm is absent, failure implies $W+c(S)\ge d$, hence $W/n-p\ge\gamma/2$. Thus $\mathbb E_P Y$ bounds failure for every $P$. At $Q$, bounded differences gives an alarm probability at most $\exp(-n\gamma^2/2)$. The remaining contribution is $O(n^{-r})$ for unrestricted queries and $O(n/(n+M))$ for the partition score. A one-sided Hoeffding radius with range length $1+2(2/\gamma)^{2r}$ gives coverage after clipping. The opposite tail at $Q$ gives the stated performance. At order one, use $U=1$. For a decoder guaranteed to correct below $\tau n$, the weight-only score applies with $\Delta=\tau-p>0$ [[24](#ref-24)].

Appendix [F](#sec-converse) gives the matching lower bounds. A sparse query menu leaves a rare stabilizer activation hidden on every allowed transcript. Sampling error follows from a different construction, in which the reference is mixed with an erasure whose likelihood ratio is bounded at fixed order.

<a id="sec-sequential"></a>

### B. Sequential screening for rare failures

Resolving a risk of order $1/N$ requires the chance of a false alarm on an individual execution to be of the same order. A screening test can attain that precision by continuing to query only executions with an elevated fault fraction. Sequential tests for rare populations use a related strategy [[38](#ref-38)].

**Theorem 6 (Cost of resolving a rare failure).** In the regime of Theorem 1, fix $0<\alpha\le1/4$. As $N\to\infty$ with $\log N=o(n)$, optimal confidence performance at $Q$ with unrestricted probes is $\Theta(1/N)$. The costs in Table [3](#tab-screen) are necessary and sufficient for performance $O(1/N)$.

<a id="tab-screen"></a>

**Table 3. Probes required for an $O(1/N)$ confidence endpoint.** The per-execution cap holds on every run. The two total costs are expectations under the independent reference $Q$ at fixed confidence.

| Resource | Cost |
|---|---:|
| Hard cap on sites per execution | $\Theta(\log N)$ |
| Expected total sites at $Q$, with each count set before its first letter | $\Theta(N\log N)$ |
| Expected total sites at $Q$, with stopping based on the letters | $\Theta(N)$ |

Executions are processed in sequence. In the second row, the count can depend on the current syndrome, earlier executions and private randomness. Query locations within that count can depend on the letters. In the last row, the logarithmic cap and a deterministic $O(N)$ total budget can hold simultaneously, with an inconclusive outcome on exhaustion. Constants may depend on the noise, code bounds, confidence and constant in the performance target.

Read sites in random order, doubling the number examined at each stage. Stop if the fault fraction falls below a cutoff between its reference mean and the fraction required for failure. At $Q$ the probability of reaching a long prefix decays exponentially, so the average cost per run stays bounded. A failed word, by contrast, triggers an alarm with probability bounded away from zero. Appendix [F.3](#sec-screenproof) proves the matching bounds and gives a 1,000-qubit example with fewer than 20 probes per run on average at $Q$.

<a id="sec-quantum"></a>

### C. Coherent noise at circuit ports

The preceding bounds treat errors as samples from a probability law. For coherent noise, a Bell calibration probes maximally mixed inputs while the memory stores an encoded state in one stabilizer sector. Physical Pauli conjugations relate the two experiments [[39](#ref-39), [40](#ref-40), [41](#ref-41)], even when the environment retains information between gates [[42](#ref-42), [43](#ref-43)]. Only histories with the same measured record and logical action can interfere in the recovered entanglement fidelity.

We now label a complete Pauli history by $a$ and count wire occurrences across noise ports. Consider a nonadaptive Clifford memory with an encoded input, fresh stabilizer ancillas and a perfect terminal syndrome measurement. The record includes all measured ancilla bits. In the ideal circuit those bits are deterministic and the logical action is the identity in a known frame. Choose a coherent syndrome frame and assume the ideal circuit acts on history $a$ by

$$
|\psi\rangle\longmapsto
\omega_a\,|Ha\rangle\otimes P(La)|\psi\rangle\otimes|\xi_{Ha,La}\rangle.
$$

Here $Ha$ gives the record offset, $La$ gives the logical action and $\omega_a$ is a phase. The auxiliary state is independent of the logical input and depends only on the record and action. This condition on discarded ideal circuit registers permits deferred measurements on isolated ancillas and covers repeated stabilizer extraction with deterministic ideal outcomes. It is separate from the assumptions on the noise environment.

At port $j$, $b_j$ system qubits interact with a private environment that can persist between ports. It starts independent of the input and key and resets between independent experiments. Retaining discarded noise registers in the environment, write the isometry in a Hermitian Pauli basis as $U_j=\sum_xP_x\otimes A_{j,x}$. These interactions are fixed independently of the key. For $T$ ports, put $b=\sum_j b_j$ and let $V=\mathbb F_2^{2b}$ be the history space with direct-sum symplectic form $[\,\cdot,\cdot\,]$. For a purified environment input $|e\rangle$, define

$$
|v_a\rangle=A_{T,a_T}\cdots A_{1,a_1}|e\rangle,
\qquad P_\chi(a)=\langle v_a|v_a\rangle.
$$

Taking the normalized system trace of $U_j^\dagger U_j=I$ gives $\sum_xA_{j,x}^\dagger A_{j,x}=I$, so $P_\chi$ is normalized. Preparing an independent Bell pair at each port wire and retaining each reference and output yields this joint Bell diagonal. This joint Choi representation [[44](#ref-44)] is the circuit version of a quantum comb or process tensor [[45](#ref-45), [46](#ref-46)]. A full Pauli twirl removes interference between all different histories [[47](#ref-47)].

Clifford propagation makes $H$ and $L$ linear once a linear section for the terminal syndrome is fixed. A change of section adds a function of $Ha$ to $La$. The histories with equal records and logical actions lie in the cosets of the invariant subspace

<a id="eq-kernel"></a>

$$
\mathcal K=\ker\begin{pmatrix}H\\L\end{pmatrix}.
\tag{16}
$$

A key $R\in V$ acts by conjugating each port by its physical Pauli, multiplying the amplitude of history $a$ by $(-1)^{[R,a]}$. The model requires trusted conjugations or a compilation implementing the same port maps.

<a id="thm-twirl"></a>

### D. Random bits needed for recovered fidelity

**Theorem 7 (Minimum entropy for recovered fidelity).** Suppose $\ell\ge1$ and some Pauli supported in the final port has nonzero image under $(H,L)$. The average recovered entanglement fidelity equals that of the diagonal law $P_\chi$ for every allowed causal noise process and every fixed record-dependent Pauli correction if and only if $[R,\cdot]$ restricted to $\mathcal K$ is uniform on $\mathcal K^*$. The minimum Shannon entropy is

<a id="eq-entropy"></a>

$$
H_{\rm exact}=\dim \mathcal K
=2b-\operatorname{rank}\begin{pmatrix}H\\L\end{pmatrix}
\quad\text{bits}.
\tag{17}
$$

A uniform key on a suitable linear Pauli subgroup attains this entropy. Sufficiency holds for any final port.

To see why the kernel appears, expand the fidelity as a sum of squared amplitudes, one for each record and the logical class corrected there. Two distinct histories contributing to the same square differ by a nonzero $h\in \mathcal K$. Averaging their interference sign $(-1)^{[R,h]}$ over a uniform restriction cancels the cross term. Conversely, a coherent environment can make the measured fidelity depend on any one of these signs. Appendix [H.1](#sec-keyexact) constructs such a process and proves necessity.

For a single $n$-qubit port, $\mathcal K$ is the stabilizer space and the cost is $n-\ell$ bits. For $T$ full data-noise layers separated by perfect syndrome readouts, the syndrome increments have rank $T(n-\ell)$, and the final logical bits add $2\ell$ independent rows. Equation [(17)](#eq-entropy) then gives $T(n+\ell)-2\ell$ bits. With no stabilizers and two successive one-qubit ports, two key bits remove interference between histories yielding the same net Pauli.

For implementation, row-reduce the matrix in Eq. [(16)](#eq-kernel) and use independent fair bits on the symplectic partners of the free coordinates. Each side of a port needs at most one tensor product of single-qubit Paulis. Adjacent frames can be propagated through trusted Clifford gates. Compiling them into native gates is valid when the implementation realizes the assumed port maps. For a two-qubit code stabilized by $ZZ$ with a perfect syndrome readout after each of two noisy layers, Eq. [(17)](#eq-entropy) gives a minimum of four key bits. The 16 constructed keys reproduce the average over all 256 keys and the independently calculated diagonal fidelity to within $10^{-12}$ in nine tests with a persistent environment qubit.

A sublinear key entropy can leave nearly maximal logical loss even when the entire Bell diagonal agrees with the reference (Proposition [4](#thm-lowentropy)). For experiments of bounded computational size, Appendix [H.3](#sec-keycomp) gives a condition under which a pseudorandom key suffices.

<a id="sec-probes"></a>

### E. Measuring weight moments with product probes

Pauli noise can be estimated from randomized measurements or circuit eigenvalues [[48](#ref-48), [49](#ref-49)]. Here the target is a moment of the joint history law. In calibration, supply fresh product inputs to every noise port and isolate its outputs from later system inputs, preserving the joint noise interactions and initial environment. On each queried wire, sample an axis $A\in\{X,Y,Z\}$ and sign $s=\pm1$ uniformly, prepare $\rho_{A,s}=(I+sA)/2$, and measure the output on the same axis [[50](#ref-50)]. Average omitted inputs to the maximally mixed state and discard their outputs. On the normalized Choi pair, the effect for a sign mismatch is

$$
\frac{2}{6}\sum_{A=X,Y,Z}\sum_{s=\pm1}
\rho_{A,s}^{\mathsf T}\otimes\rho_{A,-s}
=\frac23\bigl(I-|\Phi_2\rangle\langle\Phi_2|\bigr).
$$

By Pauli orthogonality, both match and mismatch effects are Bell diagonal. Effects tensor across the queried wires, so the joint statistics are those of a history drawn from $P_\chi$, with each queried nonidentity factor independently detected with probability $2/3$.

For a static channel, write $B_i$ for the mismatch bit at site $i$. The partition score of Sec. [VI A](#sec-score) has the unbiased product-probe estimator

$$
Z_{\rm prod}=
\begin{cases}
(3B_i/2-p)(3B_j/2-p),&i\ne j,\\
p^2+\tfrac32(1-2p)B_i,&i=j.
\end{cases}
$$

The second line uses $X_i^2=X_i$ before estimating $X_i$ with $3B_i/2$. For $p<\delta/2$ the score's range length is at most $(3/2)(3/2-p)$. Multiplying the Hoeffding radius in Eq. [(15)](#eq-pairaudit) by this factor bounds the key-averaged infidelity of the fixed minimum-weight recovery. With multiplicity $m_i$ in a higher-order score, replace $(X_i-p)^{m_i}$ by $(-p)^{m_i}+[(1-p)^{m_i}-(-p)^{m_i}]\,3B_i/2$ and multiply over distinct sites. The statistic is unbiased and bounded for fixed order. Pauli channels retain the coverage and sample lower bounds because these readouts can be simulated given the queried letters. For the larger noise interval, the alarm in Sec. [VI A](#sec-score) still requires the syndrome.

Imperfect control affects the two experiments differently. Let $\Delta_{\rm cal}$ and $\Delta_{\rm store}$ bound the sums of half-diamond errors in calibration and storage, averaged over probe settings and keys, respectively. For a score with range $[m,M]$ whose mean enters the bound with coefficient $c\ge0$, the correction is at most $c(M-m)\Delta_{\rm cal}+\Delta_{\rm store}$ before clipping. The errors must include the persistent environment, since a frame gate can leave the wire unchanged while recording a key bit in the environment (Appendix [H.4](#sec-control)).

<a id="sec-circuit"></a>

## VII. Readout and decoding in CSS memories

A single faulty gate can produce several data errors by the end of a syndrome extraction circuit. Which measurements best predict whether the decoder will fail? We compare a pair moment of local fault weights, a tail of the terminal data weight, and a failure bit evaluated by replaying a decoder on the measured history. The first two certify a minimum-weight terminal recovery using the data distance. The last evaluates a specified decoder directly. A binary readout can represent a parity of several wires, so we count readouts separately from wires touched.

### A. One sector per execution

In a Calderbank–Shor–Steane (CSS) circuit the binary $X$ and $Z$ components of Pauli faults propagate separately [[51](#ref-51), [52](#ref-52)]. Include noise after ideal preparation and before ideal measurement. In sector $\sigma$, write $a^\sigma$ for the $b$ projected bits, one per port-wire occurrence, and $s_\sigma$ for the opposite-type check outcomes including the perfect terminal syndrome. Let $v_\sigma$ be the terminal data word, $S_\sigma$ the same-sector stabilizer space and $D_\sigma(s_\sigma)$ a fixed correction with the terminal syndrome. The sector decoder uses its own record and has failure bit

$$
B_\sigma=\mathbf1\{v_\sigma+D_\sigma(s_\sigma)\notin S_\sigma\}.
$$

**Theorem 8 (Sector measurements and block risk).** Under the port assumptions of Sec. [VI C](#sec-quantum), one product basis across all ports samples the complete $a^\sigma$ marginal of $P_\chi$. With $f_\sigma=\Pr(B_\sigma=1)$, the sharp interval for block entanglement infidelity of classical Pauli histories or key-averaged storage as in Theorem 7 is

<a id="eq-18"></a>

$$
\max(f_X,f_Z)\ \le\ 1-\overline F_e\ \le\ \min(1,f_X+f_Z).
\tag{18}
$$

The minimum number of binary outputs for exact per-execution reconstruction of the sector record and terminal class, with trusted linear parity collection, is the rank $r_\sigma$ of $M_\sigma a^\sigma=(s_\sigma,v_\sigma\bmod S_\sigma)$. If the two sector records together specify the complete record up to redundant bits and invertible coordinate changes, then $r_X+r_Z+H_{\rm exact}=2b$ under the hypotheses of Theorem 7.

For the $X$ sector, prepare random signed $Z$ eigenstates and measure the outputs along $Z$. Each sign mismatch reads one $X$ component of the Bell label. Interchanging the axes gives the other sector. In the diagonal model block failure is the union of two events, whose overlap is free when only the two marginals are known. Appendix [I.1](#sec-sectorproof) proves sharpness and gives the parity construction.

Choose a fair sector on each execution and return its failure bit, with mean $(f_X+f_Z)/2$. For $x$ failures in $N$ executions the one-sided Clopper–Pearson endpoint $u(x,N;\alpha)$ solves $\Pr[\operatorname{Bin}(N,u)\le x]=\alpha$ for $x<N$, and equals one otherwise [[53](#ref-53)]. The block endpoint is $\min\{1,2u\}$. Zero failures in $10^5$ executions give $5.992\times10^{-5}$ at 95% confidence, rounded up. Imperfect interventions add at most $2\Delta_{\rm cal}+\Delta_{\rm store}$ before clipping.

Trusted logical preparation and readout also permit direct fidelity estimation by sampling Pauli observables [[54](#ref-54)]. For the recovered channel, a complementary-fidelity test gives the same $2u$ bound [[55](#ref-55)]. Choose the logical computational or Hadamard basis with equal probability, prepare a uniform basis string and score disagreement with the returned string. The two agreement projectors on the normalized logical Choi state commute and have the maximally entangled line as their common range. Thus the sum of the two disagreement probabilities bounds the infidelity. This test requires trusted logical preparation and readout or their inclusion in the tested channel. It uses logical observations outside the model of Eq. [(1)](#eq-joint), whereas projected port histories permit replay of prespecified decoders.

### B. Weight tails and pair measurements

For a sector of data distance at least $d_0$, set $t=\lceil d_0/2\rceil$. Choose a representative $w_i$ for the terminal data contribution of port $i$ modulo $S_\sigma$. For a minimum-weight terminal correction, define $W=\operatorname{wt}(\bigoplus_i w_i)$ and $H_w=\sum_i h_i$, where $h_i=\operatorname{wt}(w_i)$. Then

<a id="eq-19"></a>

$$
B_\sigma\ \le\ \mathbf1\{W\ge t\}\ \le\ \mathbf1\{H_w\ge t\}.
\tag{19}
$$

The XOR representative has the actual terminal syndrome, and the correction weighs at most $W$. On a failure their sum is a nontrivial logical word of weight at least $d_0$, so $2W\ge d_0$. Either tail can serve as the observed event in the fair-sector experiment. For planning at an independent-port reference, the coefficient of $z^j$ in $\prod_i\mathbb E_Q z^{h_i}$ gives $\Pr_Q(H_w=j)$. Truncation below $t$ suffices to compute the tail.

If $H_w\ge t$ implies $\sum_{i<j}h_i h_j\ge K_t$, two randomly chosen local parity readouts can estimate this pair sum. Appendix [I.2](#sec-pairproof) derives the estimator. The pooled block bound is $a_\Sigma$ times the double-mismatch probability, with $a_\Sigma=\sum_\sigma A_\sigma/K_{t,\sigma}$ and $A_\sigma$ the total sampling weight. For two Gross cycles $a_\Sigma=1{,}114{,}528$. This factor sets the sensitivity to both statistical uncertainty and calibration error.

### C. Gross and Two-Gross memories

Small bivariate bicycle codes have been demonstrated on a 32-qubit processor [[56](#ref-56)]. For the larger codes studied here we simulate the seven-CNOT-layer schedule of Bravyi *et al.* [[57](#ref-57), [58](#ref-58)] for the $[[144,12,12]]$ Gross and $[[288,12,18]]$ Two-Gross codes. An ideal code block undergoes $T$ noisy cycles and two ideal closing cycles. The reference has independent depolarization of probability $p$ on each CNOT output pair and idle data qubit, and independent preparation and measurement flips of probability $p$. Appendix I specifies the schedule and circuit enumeration. Figure [4](#fig-replay) compares the reference planning bounds in Table [4](#tab-planning) with the seeded decoder simulations in Table [5](#tab-replay). Both calculations assume trusted port interventions and termination.

<a id="tab-planning"></a>

**Table 4. Pair and weight certificates for the same minimum-weight terminal recovery.** At $p=10^{-3}$, the pair protocol uses $2\times10^9$ executions and the weight protocol $10^5$. Each planning bound inserts the reference 95th count percentile into a one-sided 95% upper endpoint. The exact additive tail in Eq. [(19)](#eq-19) gives a conservative planning value for the XOR test. At the reference, each protocol obtains an endpoint at least this informative with probability at least 95%. The parity and count columns refer to the weight protocol. Bounds are rounded up.

| Code | $T$ | Pair bound | Parities per shot | Weight count | Weight bound |
|---|---:|---:|---:|---:|---:|
| Gross | 1 | $9.844\times10^{-2}$ | 1,440 | 386 | $8.397\times10^{-3}$ |
| Gross | 2 | $3.94\times10^{-1}$ | 2,880 | 2,826 | $5.828\times10^{-2}$ |
| Two-Gross | 1 | $1.314\times10^{-1}$ | 2,880 | 178 | $4.031\times10^{-3}$ |
| Two-Gross | 2 | $5.26\times10^{-1}$ | 5,760 | 2,946 | $6.071\times10^{-2}$ |

For two cycles, the pair protocol uses $4\times10^9$ binary readouts in total. The weight protocol uses $2.88\times10^8$ for Gross and $5.76\times10^8$ for Two-Gross, with more outputs per execution. Both protocols intervene at every port. The weight protocol collects $10nT$ local parities, including $nT/2$ two-wire parities. Reading every wire separately uses $16nT$ bits and supplies the histories for decoder replay. At $p=10^{-4}$, the two-cycle weight planning bounds, rounded up, are $3.15\times10^{-4}$ and $9.488\times10^{-5}$, respectively. Equation [(19)](#eq-19) uses the data distances 12 and 18. For comparison, Cheng, Guo, and Pan obtained circuit distances 10 and 16 for the standard single-cycle Gross and Two-Gross memory instructions, respectively [[59](#ref-59)].

We next evaluate two decoders by their sector failure bits. Both search a dictionary of elementary detector patterns, with 96 queue removals and a linear fallback. The terminal decoder uses the final syndrome, and the full-record decoder also uses earlier check reports. We evaluate both on the same sampled histories. Each decoder receives only its prescribed observations and the evaluator uses the terminal data word to score failure.

<a id="tab-replay"></a>

**Table 5. Decoder replay on paired histories at $p=10^{-3}$.** Misses count selected-sector failures. The last two columns give individual 95% upper bounds on block infidelity, rounded up. A bound of 1 is inconclusive.

| Code | $T$ | Shots | Terminal misses | Full-record misses | Terminal bound | Full-record bound |
|---|---:|---:|---:|---:|---:|---:|
| Gross | 1 | 100,000 | 1 | 0 | $9.488\times10^{-5}$ | $5.992\times10^{-5}$ |
| Gross | 2 | 100,000 | 51 | 3 | $1.288\times10^{-3}$ | $1.551\times10^{-4}$ |
| Two-Gross | 1 | 100,000 | 2 | 0 | $1.260\times10^{-4}$ | $5.992\times10^{-5}$ |
| Two-Gross | 2 | 100,000 | 80 | 7 | $1.927\times10^{-3}$ | $2.630\times10^{-4}$ |
| Gross | 12 | 2,000 | 1,037 | 6 | 1 | $1.183\times10^{-2}$ |
| Two-Gross | 18 | 2,000 | 1,988 | 41 | 1 | $5.304\times10^{-2}$ |

Using $\alpha=0.05/12$ gives simultaneous 95% coverage of the twelve limits and increases the full-record two-cycle bounds to $2.244\times10^{-4}$ and $3.485\times10^{-4}$. Table 4 compares observations for a fixed minimum-weight recovery. Table 5 compares two algorithms using different records.

<a id="fig-replay"></a>

![Planning limits for the terminal weight test and paired simulated decoding results.](figures/bicycle.png)

**Figure 4. Readout and decoder performance in two simulated memories.** (a) The purple squares and blue circles give 95% upper limits for the same terminal recovery at the reference planning counts, using $2\times10^9$ pair measurements and $10^5$ weight measurements, respectively (Table 4). (b) The markers compare terminal (purple) and full-record (blue) decoders on the same simulated histories at $p=10^{-3}$ (Table 5). G and TG denote Gross and Two-Gross. The number below each label counts noisy cycles. Shading marks the runs with $2{,}000$ shots, compared with $100{,}000$ elsewhere. The dashed line at one indicates an inconclusive bound. Vertical lines join protocols on the same code and schedule.

In the long schedules the reference mean $X$-sector XOR weight is about 9.84 for Gross and 28.48 for Two-Gross, above the respective thresholds 6 and 9. In this regime the two search decoders have very different measured failure rates, and the full-record decoder retains a nontrivial block bound.

For two cycles, unrestricted port interactions require 8,700 and 17,412 random bits by Eq. [(17)](#eq-entropy), compared with 9,216 and 18,432 for full twirling. Trusted cross-port parity accumulation reconstructs the record and terminal class with 294 or 222 binary outputs for Gross and 582 or 438 for Two-Gross, for the $X$ and $Z$ sectors respectively. The supplied Gross circuits use 48,098 and 37,400 controlled additions. Errors in those operations enter the calibration budget. Pauli reference simulations can evaluate $P_\chi$ directly.

<a id="sec-discussion"></a>

## VIII. Discussion and outlook

On a surface code the syndrome fixes the interior endpoints of an error chain. The uncertainty that matters for recovery is how the error closes across the code. For a linear-distance memory, failure of minimum-weight correction necessarily leaves a signature in the total weight, and every two additional probes fix another even moment of that weight. A surface code admits a different possibility. A logical crossing can occur with certainty while all the tested restrictions of the Pauli field, even those conditioned on the full syndrome, have the independent distribution.

The distinction has consequences for experimental design. Repeating the same pair measurement reduces its sampling uncertainty but leaves the fourth moment undetermined. Conversely, when the target risk is of order $1/N$, reading more sites only on suspicious runs saves a logarithmic factor in the total number of probes. The circuit examples show why access to a different observable may matter still more. In the two-cycle Gross simulation, the same $100{,}000$ projected histories gave 51 misses with the terminal record and three with the full record. Retaining the earlier checks changed which errors the decoder could resolve.

The interpretation of such a test depends on what the apparatus exposes. The port experiment supplies fresh inputs at every interaction and isolates the outputs. An intact memory with trusted logical preparation and readout admits a direct complementary-basis test. Between these two cases lie devices that expose only a subset of the ports and no logical observables. The calibration guarantees for those devices depend on whether the missing correlations can be bounded independently, for example by deriving a bound on conditional fault probabilities after the bath has been traced out.

Two questions concern the geometry itself. On the rotated patch, can the guaranteed crossing in Theorem 3 be maintained up to order $\log d$, or can one certify vanishing risk with fewer probes than the path count requires? For hypergraph products, does the small-set confinement of lossless expanders make some fixed order $k\ge4$ sufficient? Resolving the second question would distinguish confinement of low-weight errors from expansion of a particular check graph.

## Data and code availability

The accompanying archive contains the rational finite-patch witnesses, exact moment and path calculations, sequential sampling procedure, Pauli key compiler, circuit definitions, parity circuits, simulation seeds and decoder outputs. It also includes the figure sources and commands for reproducing the tables. The numerical results are calculations and seeded simulations. No experimental records were used.

## Declaration of AI use

OpenAI Codex assisted with restructuring and editing the manuscript, checking mathematical arguments and references, preparing figures and running numerical verification. The author takes full responsibility for the accuracy, originality and integrity of the manuscript, including its derivations, numerical results, citations and conclusions.

<a id="sec-mechanism"></a>

## Appendix A. Stabilizer factorization and local cleaning

Use additive notation for physical Paulis modulo phase. Form the graph $G$ on the $m$ generators, joining generators that share a site. Its maximum degree is at most $D_G=w(g-1)$, and $m\le gn$. Color $G$ with at most $c=1+D_G$ colors. On one site, let $q$ be the full-support reference law, $U$ the uniform Pauli law, and $R=(1-\gamma)\delta_I+\gamma U$. Choose a constant $\gamma\in(0,1)$ so that $u=1-(1-\gamma)^c<4\min_x q(x)$. Then $q$ is the convolution of $c$ copies of $R$ and the probability law $(q-uU)/(1-u)$.

In a fixed color layer the generator supports are disjoint. On the support of check $j$, with check word $s_j$, put $R_j=R^{\otimes|\operatorname{supp}s_j|}$. Take a common constant $0<a\le (\gamma/4)^w$ and set

$$
B_j(x)=\frac{(1-a/2)R_j(x)-(a/2)R_j(x+s_j)}{1-a}.
$$

Since $R_j(x)\ge(\gamma/4)^w$ and $R_j(x+s_j)\le1$, $B_j$ is nonnegative and sums to one. Its convolution with $(1-a/2)\delta_0+(a/2)\delta_{s_j}$ is $R_j$. Combining the background factors, untouched sites and the residual layer gives

<a id="eq-split"></a>

$$
E_0=B+\sum_{j=1}^m A_j C_j s_j\ \sim Q, \tag{A1}
$$

where $A_j$ are i.i.d. Bernoulli$(a)$, $C_j$ are independent fair bits, and $B$ is independent of both families. The full syndrome is $S(B)$.

The same construction works for any subfamily of generators. Each retained support is factored in its own color layer, and the unused sites keep their original layer factors. Keeping the flags independent of the background and fair coins, suppose the activation law matches the product law on every list union $L(K)$ of checks meeting a queried $K$. Then the joint distribution of $(S(B),E_0|_K)$ is unchanged.

**Local cleaning.** Join physical sites sharing a generator. Suppose all checks meeting the closed radius-$(k-1)$ neighborhood of a logical representative $L$ are active. If $\mathcal A$ is the span of active generators, then for $|K|\le k<d$,

<a id="eq-clean"></a>

$$
L|_K\in\mathcal A|_K. \tag{A2}
$$

Otherwise symplectic duality on $K$ gives a Pauli $b$ supported there that commutes with all active generators and anticommutes with $L$. A connected component of its support that anticommutes with $L$ meets $L$ and lies in this neighborhood. It has weight below $d$ and cannot be a stabilizer. Some check therefore detects it, and that check cannot touch another component. The check is active, a contradiction.

Conditional on the activations, the random choices of logical representatives and $B$, the fair stabilizer sum is uniform on $\mathcal A$. Each logical translation on $K$ can be absorbed into this sum via Eq. [(A2)](#eq-clean). Consequently, adding independent fair coefficients of any such logical representatives leaves the observed law invariant, including on each leaf of an adaptive transcript. If the representatives form a basis of the logical Pauli space the translated class is uniform within every transcript. The conditional joint state of the logical output and its reference is the maximally mixed logical state tensored with the original reference marginal.

<a id="sec-polymer"></a>

## Appendix B. Proof of the simultaneous activation lemma

Join two of the $m$ variables if they occur in a common list, giving a graph $G$ of degree at most $D_G=w(g-1)$. Denote the lists by $L_i$ and their union over a set $K$ of list indices by $L(K)$. Put $r=\lfloor k/2\rfloor$. In this appendix the ambient count is the number $m$ of activation variables.

Let $\pi$ be the product Bernoulli$(a)$ law on $\{0,1\}^m$ and write $z=\mathbf 1$. Set

$$
\chi_j(x)=\frac{x_j-a}{\sqrt{a(1-a)}},\qquad \chi_T(x)=\prod_{j\in T}\chi_j(x).
$$

The $\chi_T$ form an orthonormal basis under $\pi$. Let $\mathcal F$ contain exactly the sets $T\subseteq L(K)$ for some $|K|\le k$, including $T=\varnothing$. For each $T\in\mathcal F$, its size is at most $h=gk$, and the number $c(T)$ of connected components of $G[T]$ is at most $k$. Indeed, $T$ is the union of at most $k$ cliques $T\cap L_i$, and each nonempty clique lies in one component.

We show that a probability law $\nu$ exists with

<a id="eq-b1"></a>

$$
\mathbb E_\nu\chi_T=\mathbb E_\pi\chi_T\quad(T\in\mathcal F),\qquad
\nu(z)\ge e^{-Ck}(k/m)^r. \tag{B1}
$$

It suffices to bound $f(z)$ by $e^{Ck}(m/k)^r\mathbb E_\pi f$ for each pointwise nonnegative $f=\sum_{T\in\mathcal F}\widehat f_T\chi_T$. To see sufficiency, let $u(x)=(\chi_T(x))_{T\in\mathcal F}$, with first coordinate one, and $\eta=e^{-Ck}(k/m)^r$. The cone generated by the finitely many $u(x)$ is closed, since the first coordinate bounds the sum of nonnegative combination weights. If $\mathbb E_\pi u-\eta u(z)$ were outside that cone, a separating linear functional would give a nonnegative $f$ in the indicated span with $\mathbb E_\pi f-\eta f(z)<0$. Indeed, let $y=\mathbb E_\pi u-\eta u(z)$ and let $v_0$ be its Euclidean projection onto the cone. For $y$ outside the cone, the projection inequality gives $\langle v_0-y,v\rangle\ge0$ for all $v$ in the cone and $\langle v_0-y,y\rangle=-\|y-v_0\|^2<0$. Thus a nonnegative measure with moment vector $\mathbb E_\pi u-\eta u(z)$ exists, and adding $\eta\delta_z$ yields Eq. [(B1)](#eq-b1). Exact matching of these Fourier moments is equivalent to the product law on each $L(K)$.

### B.1. Coefficient bounds

There is a constant $\rho=\rho(a)\in(0,1)$ such that for a single normalized Bernoulli variable $X$,

$$
\|u+\rho v X\|_4\le (u^2+v^2)^{1/2}\qquad(u,v\in\mathbb R).
$$

Expand the fourth power, using $\mathbb E X=0$, $\mathbb E X^2=1$, and bound the cubic term by $2\rho^3 |\mathbb E X^3|(u^2v^2+v^4)$. The coefficients of $u^2v^2$ and $v^4$ are at most $2$ and $1$ respectively for sufficiently small $\rho$. Let $T_\rho$ act diagonally by $\chi_T\mapsto\rho^{|T|}\chi_T$. If $f=f_0+\chi_m f_1$, the one-variable bound and the triangle inequality in $L_2$ give

$$
\|T_\rho f\|_4^2\le\|T_\rho f_0\|_4^2+\|T_\rho f_1\|_4^2.
$$

Induction over coordinates gives $\|T_\rho f\|_4\le\|f\|_2$. For degree at most $h$, scale the coefficients by $\rho^{-|T|}$ and use $\|f\|_2\le\|f\|_1^{1/3}\|f\|_4^{2/3}$ to obtain

<a id="eq-b2"></a>

$$
\|f\|_4\le\rho^{-h}\|f\|_2,\qquad
\|f\|_2\le \rho^{-2h}\|f\|_1. \tag{B2}
$$

Group the coefficients by $b_j=\sum_{T\in\mathcal F:\ c(T)=j}\widehat f_T\chi_T(z)$. Let $N_j$ be the number of summands. Cauchy–Schwarz and Eq. [(B2)](#eq-b2) give

<a id="eq-b3"></a>

$$
|b_j|\le e^{C_1k}\sqrt{N_j}\,\mathbb E_\pi f, \quad N_0=1. \tag{B3}
$$

For $1\le j\le k$, the number of possible supports is at most $e^{C_2k}\binom mj$. To count them, choose the $j$ component roots by a fixed rule, such as the minimum of each component. In root order, their positive sizes have sum at most $h$, so there are $\binom{h}{j}$ choices. A connected set of size $s$ with a given root is specified by a depth-first walk of its ordered spanning tree, of length $2(s-1)$. There are at most $D_*^{2(s-1)}$ such walks for $D_*=\max(1,D_G)$. Bounding the count by $2^hD_*^{2h}\binom mj$ proves the claim. For nonempty counts, $\binom mj\le(em/j)^j$, and $j\log(k/j)\le k/e$. Consequently, with $v=\sqrt{m/k}\ge1$,

<a id="eq-b4"></a>

$$
|b_j|\le e^{C_3k}v^j\,\mathbb E_\pi f \quad(0\le j\le k). \tag{B4}
$$

Since $f(z)=\sum_{j=0}^k b_j$, this proves the needed bound for even $k$. For odd $k$ we next improve the bound on $b_k$.

### B.2. A positive perturbation for both signs

Fix $x\in\{0,1\}^m$. For every connected nonempty $T\subseteq V(G)$ of size at most $h$, give $T$ weight $t\,\chi_T(z)\chi_T(x)$. For $\Lambda\subseteq V(G)$, define $Z_\Lambda(x,t)$ by summing products of the weights over collections of such sets in $\Lambda$ that are disjoint and have no edges between them. The empty collection contributes one. A support occurs once, through its connected components. At $\Lambda=V(G)$ this gives

<a id="eq-b5"></a>

$$
Z_{V(G)}(x,t)=
\sum_{\substack{T\subseteq V(G)\\\text{every component of }G[T]\text{ has size }\le h}}
t^{c(T)}\,\chi_T(z)\chi_T(x). \tag{B5}
$$

There is a radius $\tau\in(0,1]$ with $\tau^{-1}\le e^{C_4 k}$ such that $Z_\Lambda(x,t)>0$ for all $\Lambda,x$ and both signs $|t|\le\tau$. To prove it, write $W=\max(1,(1-a)/a)$. For $v_0\in\Lambda$, let $\Gamma[T]$ denote $T$ and its neighbors in $G$. Splitting the sum according to which connected set contains $v_0$ yields

$$
Z_\Lambda=Z_{\Lambda\setminus\{v_0\}}+
\sum_{\substack{T\subseteq\Lambda,\;v_0\in T\\G[T]\text{ connected},\;|T|\le h}}
t\,\chi_T(z)\chi_T(x)\; Z_{\Lambda\setminus\Gamma[T]}.
$$

Induct on $|\Lambda|$ that $Z_\Lambda$ is positive and each ratio $Z_\Lambda/Z_{\Lambda\setminus\{v_0\}}$ lies in $[1/2,3/2]$. The empty partition function equals one. By deleting the remaining vertices in $\Gamma[T]\cap\Lambda$ one by one from $\Lambda\setminus\{v_0\}$, the induction hypothesis bounds
$Z_{\Lambda\setminus\Gamma[T]}/Z_{\Lambda\setminus\{v_0\}}\le 2^{(1+D_G)h}$. Also $|\chi_T(z)\chi_T(x)|\le W^h$. Divide the recursion by $Z_{\Lambda\setminus\{v_0\}}$ and use the rooted-walk count above. The magnitude of the correction to one is at most $1/2$ whenever

$$
|t|\le \tau=\left(2 W^h\,2^{(1+D_G)h}\sum_{s=1}^{h}D_*^{2(s-1)}\right)^{-1}.
$$

This completes the induction and gives the stated bound on $\tau^{-1}$.

Under $\pi$ the expression in Eq. [(B5)](#eq-b5) has mean one and hence defines a probability density for $|t|\le\tau$. By orthonormality,

$$
P_f(t):=\mathbb E_\pi[f(x)Z_{V(G)}(x,t)]=\sum_{j=0}^k b_jt^j.
$$

The polynomial $P_f$ is nonnegative on $[-\tau,\tau]$. If $k$ is odd, choose the endpoint for which the leading term is $-|b_k|\tau^k$. If $v\tau\ge1$, Eq. [(B4)](#eq-b4) implies

$$
|b_k|\le \sum_{j=0}^{k-1}|b_j|\tau^{j-k}
\le k e^{C_3k}\tau^{-1}v^{k-1}\,\mathbb E_\pi f.
$$

If $v\tau<1$, the bound in Eq. [(B4)](#eq-b4) gives $|b_k|\le e^{C_3k}\tau^{-1}v^{k-1}\mathbb E_\pi f$. Thus in both cases $\sum_{j=0}^k b_j\le e^{C_5k}v^{k-1}\mathbb E_\pi f$. The argument includes $k=1$. Since $k-1=2r$ for odd $k$, this finishes the proof of Eq. [(B1)](#eq-b1). $\square$

<a id="sec-hgpproof"></a>

## Appendix C. Logical columns and expanding Tanner graphs

### C.1. Column logical operators

Write $\partial_1(X,Y)=H_1X+YH_2$ and $\partial_2(Z)=(ZH_2,H_1Z)$. Both products in $\partial_1\partial_2$ are equal and cancel over $\mathbb F_2$. Use $V_i=\mathbb F_2^{n_i}$ for the variable spaces.

**Proof.** Let $e_j$ run through standard coordinate vectors in $V_2$. Their classes span $V_2/\operatorname{row}(H_2)$, so select $r_2$ of the classes to form a basis. Let $\Gamma_2$ be the Tanner graph of $H_2$ with variable and check vertices. Retain a set $J$ of at least $c_0 r_2$ of these coordinates whose pairwise Tanner distances exceed $4k+4$. A greedy selection works since each constant-radius ball has bounded cardinality. Vertices in distinct graph components count as infinitely far apart.

For every $j\in J$, consider the $Z$ logical subgroup

$$
\mathcal L_j=\{(u e_j^{\mathsf T},0)\bmod\operatorname{im}\partial_2:u\in\ker H_1\}.
$$

It has rank $r_1=\dim\ker H_1$ and the subgroups for distinct $j$ form a direct sum in the logical Pauli space. Indeed, each row of the first block of a stabilizer $\partial_2(Z)$ lies in $\operatorname{row}(H_2)$. If $\sum_j u_j e_j^{\mathsf T}$ has this property, projecting each row to the quotient and using the independence of the $[e_j]$ gives all $u_j=0$. Membership in the zero-syndrome space follows from $H_1u_j=0$.

Join two qubits if some elementary $X$ or $Z$ generator contains both. A single edge of this graph sends their second coordinates to vertices at Tanner distance at most two in $\Gamma_2$. For every $j\in J$, let $\mathcal A_j$ be the set of elementary generators meeting any qubit whose second coordinate is within distance $2(k-1)$ of $j$. Take both generator types. This is a family of $O(n_1+m_1)=O(n_1)$ generators, and its physical footprint has all second coordinates within distance $2k$ of $j$. The generator sets are therefore disjoint. Apply Lemma 1 independently on each set $\mathcal A_j$, making remaining flags independent Bernoulli$(a)$. Let $O_j$ be the event that every flag in $\mathcal A_j$ is on. It has probability $\alpha_j\ge c_1 n_1^{-\lfloor k/2\rfloor}$, and the events are independent. If $|\mathcal A_j|<k$, product flags already give probability at least $a^k$, including the empty family.

The factorization of the reference in Appendix A gives $E_0=B+\sum_g A_g C_g g$ under i.i.d. flags, with fair independent $C_g$, independent background $B$, and syndrome $S(B)$. It applies to these generators by bounded supports and incidence. Replacing the flags by the preceding joint law preserves the joint reference marginal of $S(B)$ and each queried physical set, since the flags on its touching list still have the required product law. Independently for each $j$ such that $O_j$ occurs, add a uniformly random element of $\mathcal L_j$, using the displayed column representatives.

To verify exact full-syndrome matching after the additions, fix a queried set $K$ with $|K|\le k$. Every displayed column representative $L$ in the subgroup indexed by $j$ satisfies $L|_K\in\operatorname{span}(\mathcal A_j)|_K$. If this failed, some Pauli $b$ on $K$ would commute with all generators in $\mathcal A_j$ and anticommute with $L$. A connected component of $\operatorname{supp} b$ that anticommutes with $L$ contains a site with second coordinate $j$. Each of its sites is within Tanner distance $2(k-1)$ of $j$. Every generator touching this component belongs to $\mathcal A_j$ and meets no other component. Hence the restriction of $b$ to this component commutes with every generator. Its weight below distance forces it to be a stabilizer, contradicting its anticommutation with $L$. On an open event the independent fair coins make the active stabilizer sum uniform on its span. Adding $L|_K$ preserves its conditional distribution, and the syndrome does not change. This proves the full promise and the same invisibility for adaptive transcripts.

Even if the recovery is given the flags, the background and an allowed adaptive query transcript, the residual logical class remains uniform on a coset of the direct sum of the open subgroups. The stabilizer coins absorb the subgroup shifts within every transcript leaf. Thus

$$
e_*(P)\ge 1-\mathbb E\,2^{-r_1\sum_j\mathbf1_{O_j}}
=1-\prod_{j\in J}\bigl[1-(1-2^{-r_1})\alpha_j\bigr]
\ge 1-\exp\bigl(-c\,r_2 n_1^{-\lfloor k/2\rfloor}\bigr).
$$

### C.2. A product with expanding Tanner graphs

**Core and augmentation.** There exist bounded-degree binary parity-check matrices $A_0$ of classical codes with positive rate and linear distance. For instance, take the constant-length local constraints of asymptotically good Sipser–Spielman codes and delete redundant rows to give full row rank. With $\ell_0$ columns and $m_0$ rows, $m_0=\Theta(\ell_0)$ by the Singleton bound and positive rate. For convenience pad with at most $m_0$ identity coordinates and rows to put $m_0$ at a size that admits a bounded-degree binary bipartite expanding adjacency $P$ with both parts of size $m_0$. One can take $m_0=D2^j$ of fixed $D\ge3$ from the bipartite Ramanujan 2-lift construction starting at $K_{D,D}$. The identity padding retains full rank, a positive rate, and linear minimum distance. See [[60](#ref-60), [61](#ref-61)].

Let

$$
A=\begin{pmatrix}A_0&P\\0&I_{m_0}\end{pmatrix}.
$$

Its kernel consists of $(u,0)$ for $u\in\ker A_0$, and it has full row rank and bounded degrees. Its Tanner graph contains the graph of $P$ between the top checks and appended variables. Attach each original variable to an incident top check and each appended check to its corresponding appended variable. Every original variable has an incident check since the distance exceeds one, and row weights bound the number of attachments per top check. This partitions the vertices into uniformly bounded connected groups indexed by core vertices, each with its index as a distinguished vertex and with all core edges retained between distinguished vertices.

Adding such groups preserves a positive edge expansion constant. To see this, let the core maximum degree be $D_0$ and let its edge boundary obey $|\partial X|\ge h\min(|X|,|X^c|)$. Let $b$ be the bound on group size. For a vertex set $S$ of at most half the enlarged graph, let $s,t,f$ count the full, partial and empty groups. Each partial group gives at least one crossing edge, hence $|\partial S|\ge t$. Core edges between full and empty groups contribute at least $h\min(s,t+f)-D_0t$. Since $s\ge |S|/b-t$ and $t+f\ge|S|/b$, we also get $|\partial S|\ge h|S|/b-(h+D_0)t$. The two bounds imply $|\partial S|\ge h|S|/[b(1+h+D_0)]$.

Let $L$ be the number of rows of $A$, and $R$ the $L\times L$ matrix of cyclic repetition, whose row $i$ has ones at $i,i+1\pmod L$. Put

$$
H_0=\begin{pmatrix}A&0\\0&R\end{pmatrix},\qquad
T=\begin{pmatrix}I_L&I_L\\0&I_L\end{pmatrix},\qquad
H=T H_0=\begin{pmatrix}A&R\\0&R\end{pmatrix}.
$$

Its Tanner graph retains the edges of $A$. Relative to that core, append the repetition variable $i$ and repetition check $i$ to the group of core check $i$. Each group is connected through edges of $R$ and has size at most three. The preceding argument proves edge expansion and connectivity. Both check and variable degrees are uniformly bounded. This construction uses ordinary edge expansion of these Tanner graphs.

**Product equivalence.** More generally replacing $H_i$ by $H_i'=T_iH_i$ for invertible row maps induces the map on $Z$ Pauli labels given by

$$
\Phi_Z(X,Y)=(X,T_1YT_2^{-1}).
$$

The corresponding syndrome transforms as

$$
H'_1X+(T_1YT_2^{-1})H'_2=T_1(H_1X+YH_2).
$$

On stabilizers, $\Phi_Z(\partial_2 Z)=\partial'_2(ZT_2^{-1})$. Taking $\Phi_X=\Phi_Z^{-\mathsf T}$ for the opposite Pauli labels preserves the physical pairing and maps the $X$ stabilizer spaces as well. In the present square product $T^{-1}=T$. Left multiplication by $T$ and right multiplication by $T$ each consist of a layer of independent binary additions on paired coordinates in $Y$. The computational-basis Clifford implementing the two layers of binary additions on $X$ labels and its companion action on $Z$ labels therefore has depth at most two in disjoint CNOT layers. Conjugation in either direction maps any single-qubit Pauli into at most four qubits.

The product of $H_0$ with itself is the direct sum of the four products of $A$ and $R$. The $A$ sector has a linear-distance classical kernel and a trivial transpose kernel. The $R$ sector has primal and transpose repetition kernels, both of distance $L$. The $A$-by-$A$ product gives $\Theta(L^2)$ encoded qubits and the $R$-by-$R$ product gives the two-logical-qubit square toric code with distance $L$. The product distance bound and the toric upper bound place the overall old distance at $\Theta(L)$. The new code, Clifford equivalent with maximum weight inflation four in both directions, has $n=\Theta(L^2)$, encodes $\Theta(n)$ qubits and has distance $\Theta(L)$.

**Transfer of exact calibration.** Use the images of the old elementary stabilizers as the generating set for the new code. Their weights and incidence remain bounded. They record the complete syndrome, since any other stabilizer generator list measures deterministic functions of this syndrome and vice versa. Factor the *new physical i.i.d. Pauli law* as in Appendix A using these image stabilizers. Let $a>0$ be the resulting activation rate. In the old repetition-by-repetition sector, apply Appendix E to the old toric generators at rate $a$ for query order $4k$, generating an activation field and cleaned logical representatives for its four independent toric Pauli generators. Use independent Bernoulli$(a)$ flags for the rest. For any new query set $K$, the backwards light cone contains at most $4|K|$ old qubits. An old generator can affect $K$ after conjugation only if its support touches that cone. The product-flag condition on the old toric query lists therefore gives the correct joint flag marginal on all image generators touching $K$. This preserves the exact joint law of syndrome and local letters before the logical shift.

For each old logical representative the toric cleaning lemma supplies a linear combination of active old generators matching its restriction on the backwards cone. Their images then match its image on $K$. Thus the image stabilizer coins absorb any added uniform toric logical Pauli on $K$. It also leaves the syndrome invariant. The noise law is in $\mathcal J_k(q^{\otimes n})$ and its conditional logical law is invariant under the 16-element Pauli group of the encoded toric subsystem. This bounds every conditional logical class probability by $1/16$ and proves the claim. The argument uses the i.i.d. factorization directly in the new physical basis. Conjugation of i.i.d. Pauli noise by these CNOT layers would generally produce a correlated reference.

The product dimension is $r_1r_2+\dim\ker H_1^{\mathsf T}\dim\ker H_2^{\mathsf T}$, and its distance is bounded below by the smallest nonzero-sector seed distance, including transpose seeds [[31](#ref-31)]. In the constructed direct sum a toric string segment of length $j<L/2$ has reduced weight $j$ and two defects. A lift to the universal cover gives the lower bound $j$ on any chain joining these endpoints. In the new code the reduced weight is at least $j/4$ by inverse propagation, while the syndrome still has bounded weight by the sparse row map. Thus ordinary Tanner edge expansion here coexists with failure of a linear lower bound on syndrome weight in terms of small reduced weight. $\square$

<a id="sec-walls"></a>

## Appendix D. Separating surfaces with limited independence

A path crossing and a surface separating opposite faces are different events in dimension three. We give a construction for the latter in every fixed dimension. Its key geometric step is to prevent a path from spanning even one coarse interval in any direction. The proof then compensates the low-order moments only within bounded neighborhoods, regardless of the area to be separated. We use the order-raising idea of Benjamini, Gurel-Gurevich and Peled [[27](#ref-27), [62](#ref-62)]. The separating geometry and the quantitative width will be needed simultaneously.

<a id="lem-wall"></a>

**Lemma 2 (Separating slab).**

Fix $r\ge1$. Put $B_r=(r+2)2^{r-1}$ and $A_r=\log_2[2B_r(1+2r)]$. For $0<b\le1/2$ and $h\ge1$ there is an integer $W$ with

<a id="eq-wallwidth"></a>

$$
\log W\le C_r h^{A_r}\log(2h/b). \tag{D1}
$$

On a vertex grid of normal thickness $W$ and $r$ tangential sides, there are $h$-wise independent Bernoulli$(b)$ open marks such that every path with steps of Chebyshev length one (including diagonals) between the two normal faces hits an open vertex. Tangential sides may have arbitrary positive lengths with free boundaries, or periodic boundaries of length at least $4W$ each.

### D.1. Moment budget

On a finite grid, write $\pi_b$ for the Bernoulli product law and

<a id="eq-budget"></a>

$$
m_S(\nu;b)=\mathbb{E}_\nu\!\left[\prod_{i\in S}\frac{X_i-b}{b}\right],
\qquad H_\nu(z;b)=\sum_S |m_S(\nu;b)|z^{|S|}. \tag{D2}
$$

The empty term is one. Vanishing of the moments for $1\le|S|\le t$ is equivalent to $t$-wise independence with parameter $b$. The budget multiplies for independent sets of coordinates and is convex under mixtures. The density of $\nu$ relative to $\pi_b$ is

<a id="eq-density"></a>

$$
\frac{d\nu}{d\pi_b}(x)=
\sum_S m_S(\nu;b)\prod_{i\in S}\frac{x_i-b}{1-b}. \tag{D3}
$$

Indeed the centered product functions are orthogonal, with squared norms $[b(1-b)]^{|S|}$ before rescaling. Each displayed basis function on the right has absolute value at most one.

### D.2. Initial conditions

In this proof $C_r$ denotes a constant depending only on $r$ and may increase from line to line. At order $t=t_j=2^{j+1}-1$ construct thickness $W_j(b)$ and scale $z_j(b)\in(0,1)$, with budget at most two at this scale on free slabs of tangential lengths at most $4W_j(b)$. Initially choose a uniformly random entire tangential plane among $W_0=\lceil1/b\rceil$ planes to be open, then open the remaining sites independently to reach marginal $b$. With $V=W_0(4W_0)^r$ take $z_0=b/(2V)$, since the budget is at most $(1+z_0/b)^V$.

### D.3. Gluing independent tiles

Set $B=B_r$, $a=b/(2B)$, $w=W_j(a)$, $z=z_j(a)$, $v=z^B$, and $T=2t+1$. First construct a separating law $G$ of thickness $w$. Split each tangential side into intervals of lengths in $[w,2w]$, using at least two intervals. Short free sides can be padded to $2w$ and trimmed at the end. Use a single interval of length $w$ in the normal direction. For each coordinate $i$ and each of its intervals take all boxes formed by that interval and a consecutive pair of intervals in every other coordinate, using the single normal interval when applicable. Include pairs across a periodic seam. In each box place an independent order-$t$ separator normal to $i$ at rate $a$, using the first $w$ layers along $i$ and filling any excess independently. Its other sides are at most $4w$. These tiles use free boundaries. For cyclic intervals use their consecutive order, with the seam unwrapped within a tile.

A vertex belongs to at most $2^r+r2^{r-1}=B$ tiles. Supply independent Bernoulli$(a)$ variables at missing incidences to give each vertex exactly $B$ inputs. Take their OR and independently open each remaining vertex with probability $\rho$ given by $(1-\rho)(1-a)^B=1-b$. This gives the required one-site law and preserves independence through order $t$.

Call a vertex closed if its mark is zero. Suppose a path of closed vertices crosses the slab. Among all its subpaths traversing one full interval in any coordinate within that interval, choose a shortest one. A normal crossing supplies at least one such subpath. In each other coordinate it meets at most two consecutive intervals. Indeed, reaching a third would give a strictly shorter traversal of the middle one. This argument also holds upon lifting a periodic coordinate along the subpath. The subpath is contained in one of the designated boxes and crosses its separator, which is impossible. This proves the geometric assertion in all dimensions. For a periodic side the construction at the new thickness $mw$ below uses lengths at least $4mw$, so no chosen pair covers a whole cycle.

### D.4. Local compensation

Call a product of tangential intervals a cell, including the whole normal thickness. Over any $s$ cells the budget of $G$ at $v$ is at most $2^{Bs}$. For inputs $X_1,\ldots,X_B$ the conditional mean of the centered output divided by $b$ is

$$
\frac{1-\rho}{b}\left[(1-a)^B-\prod_{j=1}^B(1-X_j)\right].
$$

Expand in $(X_j-a)/a$. The constant vanishes. Each nonconstant coefficient has magnitude at most one, each chosen input support determines its projected output support, and $v^u\le z^j$ for $u\le j\le Bu$. At most $Bs$ tiles meet the cells. Independent fillers have unit budget. These facts give the bound by multiplication.

For a nonzero moment of degree at most $T$ and positive degree, every used tile in a contributing term contains at least $t+1$ distinct selected vertices. Any two such tiles share a selected vertex, since $2(t+1)>T$. Each queried vertex lies in at least one contributing tile because the constant coefficient vanishes. Each tile has tangential cell diameter at most one in the maximum metric on interval indices, using cyclic distances on periodic sides. Thus each such support lies within a radius-two window about any one of its cells. Assign it to one such center by a fixed rule. Color centers in at most $D=9^r$ colors so that same-color windows are disjoint, by greedily avoiding centers at distance at most four. A window contains at most $5^r$ cells. Put

$$
C_0=2^{B5^r},\qquad m=1+\lceil D C_0 v^{-T}\rceil.
$$

Construct a law $H$ by choosing one of the $D$ colors uniformly, allowing unused colors. Independently on each selected window take the density in Eq. [(D3)](#eq-density) with constant one and coefficients $-D m_S(G;b)/(m-1)$ on its assigned supports of degrees $1$ through $T$, zero otherwise. Fill the rest independently. The absolute coefficient sum on each window is at most $D C_0 v^{-T}/(m-1)\le1$. The density is nonnegative and normalized. Every correction starts at degree $t+1$. Two windows cannot contribute jointly through degree $T$, so averaging the color gives $m_S(H;b)=-m_S(G;b)/(m-1)$ for all $1\le |S|\le T$.

Stack $m$ slabs independently conditional on a uniformly chosen index, using $G$ there and $H$ elsewhere. One slab separates. In a query of size at most $T$ only one slab can receive more than $t$ queries. Its mixture cancels the moments, and all others have the same product marginal conditional on the index. This gives order $T$ at thickness $W_{j+1}=mw$. Trimming free tangential padding cannot introduce a closed crossing.

### D.5. Quantitative induction

For the next free-slab budget let $N$ denote the number of tangential cells, at most $C_r m^r$ when the side lengths are at most $4mw$. Join distinct cells at maximum distance one. Components of occupied cells in a support under $G$ depend on disjoint tile families. There are at most $(3^r)^{2(s-1)}$ connected sets of $s$ cells containing a given root, by traversing a spanning tree twice. At $u=vx$, the sum of absolute weighted moments for supports occupying exactly one such set is bounded by $2^{Bs}x^{\max(s,t+1)}$. The sum over $s\ge1$ and sets at a root is at most $(C_r x)^{t+1}$ for sufficiently small $x$, by a finite and a convergent geometric sum. Multiplying over possible components while dropping disjointness gives

$$
H_G(u;b)\le \exp\{N(C_r x)^{t+1}\}.
$$

Each selected window of $H$ has budget at most $1+D C_0 x^{t+1}/(m-1)$. There are at most $N$ windows per slab. The factor $1/(m-1)$ in the excess budget cancels the $m-1$ compensating slabs. Multiplication followed by averaging the color and slab index bounds the budget of the stack by $\exp\{N(C'_r x)^{t+1}\}$. Thus $x=c_r m^{-r/(t+1)}$ for a sufficiently small fixed $c_r>0$ gives budget at most two. Set $z_{j+1}(b)=vx$.

For $L_j(b)=\log(1/z_j(b))$ we have $\log m\le BT L_j(a)+C_r$ and

$$
L_{j+1}(b)=B L_j(a)+\frac{r\log m}{t+1}-\log c_r\le B(1+2r)L_j(b/(2B))+C_r.
$$

Iteration and summation of the log-thickness increments give $\log W_j(b)\le C_r[2B(1+2r)]^j\log(2(2B)^j/b)$. Choosing the first $j$ with $t_j\ge h$ proves Eq. [(D1)](#eq-wallwidth). $\square$

### D.6. The planar crossing

For $r=1$ a separator against closed eight-neighbor paths supplies an open four-neighbor crossing along the length. Indeed, suppose no open crossing exists. Pad the left side by an open column and the right side by a closed column. Mark the unit squares corresponding to vertices reachable from the left through open edge neighbors. Draw the edges separating the marked and unmarked squares. The degree at every interior corner is even. Along each of the top and bottom edges there are an odd number of endpoints, because the marking changes from present to absent across the row. There are no endpoints on the left or right. Some connected component of the separating edges therefore joins top to bottom. Reading off the unmarked square on every successive separating edge gives closed squares touching by edges or corners. They lie in the original rectangle, since no marked square reaches its right side. This contradicts separation. Extra rows beyond $W$ may be filled independently. The width exponent is $A_1=\log_2 18$.

<a id="sec-surfaceproof"></a>

## Appendix E. From separators to logical randomization

For the rotated patch each site meets at most four generators of weight at most four. In Eq. [(A1)](#eq-split) we may therefore take $a=(\gamma/4)^4$. It is enough to preserve $4k$-wise independence of the activations. A band activating all checks that touch a site within Chebyshev distance $k-1$ of a path supplies Eq. [(A2)](#eq-clean), since a step in the check graph changes either coordinate by at most one. After constructing both paths add independent fair logical translations along them as in Appendix A.

<a id="sec-band"></a>

### E.1. Building the active band

The planar consequence of Lemma [2](#lem-wall) in Appendix [D](#sec-walls) supplies $h$-wise independent site flags of arbitrarily small rate $b$ with a guaranteed crossing of a strip of width $\exp[O(h^{\log_2 18}\log(2h/b))]$. The underlying limited-independence percolation problem was studied by Benjamini, Gurel-Gurevich and Peled [[27](#ref-27), [62](#ref-62)]. The quantitative width and its use with syndrome-preserving stabilizer factors are crucial here.

Partition each axis into $\lfloor d/(k+2)\rfloor$ intervals, distributing the remainder so each length lies between $k+2$ and $2(k+2)$. Anchor each generator at one of its sites. For each of two directions give every generator nine auxiliary bits, one for each displacement $\delta\in\{-1,0,1\}^2$. Assign its bit to the coarse cell containing its anchor minus $\delta$ in cell coordinates. Bits assigned outside the patch are sampled independently. Each cell now controls bits for all generators anchored in it or its eight neighbors. The maximum number $M$ of bits per cell is $O(k^2)$.

Set $h=36k$. Choose the largest dyadic $\beta=2^{-s}\le a/36$ and a binary field of size $F$, the smallest power of two at least $\max(M,2^s)$. In each cell give the bits distinct evaluation points. A uniform seed of $h$ field elements specifies a polynomial of degree below $h$. Mark a bit one when its value projects to zero under a fixed surjective binary-linear map onto $s$ bits. Interpolation gives independent Bernoulli$(\beta)$ marks on every set of at most $h$ points. The all-zero seed marks everything.

In the first direction use a horizontal crossing field of rate $F^{-h}$ and independence order $h$ on the coarse grid, excluding the top and bottom rows from its strip. In the second use an independent vertical field excluding the left and right columns. Outside each strip fill with independent flags of the same rate. For each open cell use the zero seed and for each closed cell an independent uniform nonzero seed. After averaging over the flags, the seeds in any set of at most $h$ cells are independent and uniform. Thus in each direction any $h$ individual marks have the required product law. Activate each generator if any of its eighteen bits is marked. Independently activate remaining generators with the probability that raises the marginal from $1-(1-\beta)^{18}\le a$ to $a$. Any $4k$ generators use at most $36k$ marks in each independent direction, so their activations have exactly the required joint law.

The physical sites in the horizontal crossing of coarse cells contain a nearest-neighbor left-to-right path. In the $Z$-error graph a qubit joins its incident $X$ checks, with missing checks represented by the left and right terminals. Within the strip, neighboring sites share a check or a terminal. Their edges contain a simple terminal-to-terminal path. The associated $Z$ word commutes with the checks and crosses the left boundary $X$ logical exactly once. This gives $L_Z$, and the transposed construction gives $L_X$. A check touching a site within distance $k-1$ of a path has its anchor within $k$ of that path, hence in one of the activated neighboring cells. This is the needed band.

Since $F=O_q(k^2)$, the required log-width is $O_q(k^{1+\log_2 18}\log(2k))$. The cell size and two boundary rows fit for Eq. [(9)](#eq-sat) on reducing $c_q$. This finishes the proof of Theorem [3](#thm-loss). $\square$

<a id="sec-extensions"></a>

### E.2. Decreasing rates, other alphabets and repeated measurements

The failure can persist even when the per-site rate decreases with distance. Write $q_*=\min_x q(x)$. Choosing $\gamma=q_*/c$ gives $u\le q_*$ in the factorization. We may then take $a=(\gamma/4)^4$ and the largest dyadic $\beta\le a/36$. The field size satisfies $F\le C\max\{k^2,q_*^{-4}\}$ with an absolute constant. Substituting in Lemma [2](#lem-wall) with $r=1$ and allowing for the cell widths shows that a sufficient condition for complete loss is

<a id="eq-decline"></a>

$$
\log d\ \ge\ C k^{\log_2 36}\log(2k/q_*). \tag{E1}
$$

Consequently, for every fixed $k$ there is a $\delta_k>0$ for which even $p=d^{-\delta_k}$ allows maximum risk for all sufficiently large odd $d$. Conversely, failure requires at least $d/2$ faults. The mean number is $d^2p$, hence $J_1\le2dp\to0$ when $p=o(1/d)$.

The obstruction applies to a fixed i.i.d. binary reference supported on $\{I,X\}$ with both probabilities positive on every site. Use only $X$ checks in the factorization with the uniform law on this two-element subgroup, and only the vertical path. To prove Eq. [(A2)](#eq-clean) it suffices to test $Z$ words against those checks. A $Z$ word automatically commutes with all $Z$ checks. Each syndrome then has two possible logical classes, related by the fair logical $X$ shift, so the maximum optimal error is exactly $1/2$. The statement for $Z$ faults follows by exchanging the axes. The availability of the whole patch matters because it permits many equivalent logical representatives.

<a id="cor-history"></a>

**Corollary 2 (Terminal noise in a Pauli history).**

Let an input-independent classical Pauli history specify the accumulated Pauli on the encoded state immediately before an independent terminal layer with law $Q$. The recovery has only the final data and a classical record determined by the history, the final syndrome and independent readout randomness. It receives no terminal logical readout or other quantum register. For a patch and probe order satisfying Theorem [3](#thm-loss), replacing the independent terminal layer by an independent draw from its attaining law preserves the joint distribution of the record with any $k$ queried fault letters, yet gives risk $3/4$ for every recovery of one encoded qubit.

Condition on the entire earlier history, including any earlier readout corruption. It supplies a fixed Pauli offset on the encoded state and a known syndrome offset. Equation [(1)](#eq-joint) preserves the resulting terminal observations. The uniform conditional logical class remains uniform under the offset. The claim follows by averaging. The record can include a perfect final syndrome. A measurement of the protected logical observable would violate the stated record assumption. The earlier history may be arbitrarily correlated.

<a id="sec-toricproof"></a>

### E.3. Logical cycles on the primal and dual tori

**Proof.** The primal coordinate $u$-tori, indexed by the sets $I\subseteq[D]$ of size $u$, form a homology basis. Their conjugate dual coordinate $(D-u)$-tori have directions $I^c$. The intersection pairings of these bases are $\delta_{I,J}$, since complementary coordinate tori intersect in one point and the other pairs can be translated to miss one another. In particular the code encodes $m$ qubits. Its distance is $L^{\min(u,D-u)}$. For example, if a primal cycle has nonzero pairing with the dual basis class in directions $I^c$, it must intersect each of that dual torus's $L^u$ translations along the axes in $I$. Those translates have disjoint qubit supports. The dual argument gives the other distance, and the flat coordinate tori attain the two bounds.

#### A cutset supplies a logical cycle

Consider one coordinate basis class of dimension $r$, either primal or dual. Adjoin one axis outside its set of directions and fix the remaining axes to obtain an $(r+1)$-dimensional coordinate subtorus. We call the added axis normal and the first $r$ axes tangential. A *fine cube* in this subtorus is a top-dimensional lattice cell, indexed by its lower corner in lattice coordinates. Let $B=k+3$. Partition each axis of the subtorus into $M=\lfloor L/B\rfloor$ consecutive intervals of fine indices with lengths in $[B,2B]$, using the same convention in the dual lattice. A coarse box is the product of $r+1$ such intervals. Use a consecutive band of $W$ coarse boxes along the normal axis, where $M\ge4W$, and use every box along each periodic tangential axis. Place the flags of Lemma [2](#lem-wall) on this coarse cylinder. A fine cube in the band has the flag of its box. As neighboring fine cubes map either to the same coarse box or to neighboring boxes, a closed fine-cube path from the first to the last fine layer in the band would give a closed coarse path between its normal end faces. No such path exists.

Include an extra full fine layer immediately below the band. Let $R$ be the $(r+1)$-chain comprising that layer and all closed fine cubes in the band reachable from it through shared facets of closed fine cubes. The last layer in the band contains no reachable cubes. The band has room for the additional lower layer with space left over in the normal period, so $\partial R$ includes a flat coordinate $r$-torus $T$ below that layer. Every other facet of $\partial R$ has an open fine cube on at least one side. Indeed two adjacent closed fine cubes in the band have the same reachability label. A closed cube in the first layer is always reachable from the extra layer. Removing the flat torus from the boundary gives the cycle

$$
M_T=\partial R+T.
$$

It represents the class of $T$, and each of its facets borders an open fine cube. This argument applies to the primal and the dual coordinates, including their periodic seams. We use one independent flag field for each of the $2m$ coordinate basis classes.

#### Activating a neighborhood of every representative

Measure location by the cell center in the ambient torus, with the periodic Chebyshev metric. Centers of primal qubits and their dual cells coincide. Centers of a generator's check cell and of any qubit in its support differ by at most $1/2$ in each coordinate. Centers of a facet of an $(r+1)$-cell and of the cell itself also differ by at most $1/2$. For each box in each of the $2m$ bands, give one auxiliary bit to each generator whose center is within distance $k+1$ of a fine cube center of that box. Each box gives at most $C_D B^D$ bits. For any generator and a fixed band, there are at most $3^{r+1}$ contributing boxes. In each projected coordinate the relevant interval has length $2(k+1)<2B$, so it meets at most three coarse intervals, even across a periodic seam. Let $J=2m\,3^D$ bound the total number of auxiliary bits per generator. If every bit from open boxes is one, then every generator whose center is within distance $k$ of a cell of $M_T$ has a marked bit.

The bounded check weight and incidence degree permit the factorization in Eq. [(A1)](#eq-split) of $Q$, as in Appendix [A](#sec-mechanism). Write $a>0$ for its activation rate, and let $g$ bound the number of checks meeting a qubit. Set $h=Jgk$ and choose the largest dyadic $\beta=2^{-s}\le a/(2J)$. Choose $F$ to be the least power of two at least $\max(C_D B^D,2^s)$. For each box use distinct evaluation points in $\mathbb F_{F}$ for its bits and a degree-below-$h$ polynomial whose coefficient seed is in $\mathbb F_{F}^h$. Use flag rate $b=F^{-h}$ in each band's cutset. For an open box give the zero seed, and for each closed box independently take a uniform nonzero seed. Averaging over the flags makes the seeds independent and uniform in any set of at most $h$ boxes. Mark a bit if the polynomial's value at its point has zero image under a fixed surjective binary-linear map $\mathbb F_{F}\to\mathbb F_2^s$. Interpolation gives the product Bernoulli$(\beta)$ law on any selection of up to $h$ bits, including when several points come from one box. Open boxes mark all their bits.

For a generator with $j\le J$ bits, activate it if any bit is marked, and supplement with an independent coin to raise its rate from $1-(1-\beta)^j$ to $a$. For any selection of at most $gk$ generators the bits used number at most $h$, so the activations have the product Bernoulli$(a)$ law on this selection. Use these activations in Eq. [(A1)](#eq-split), with background and fair stabilizer coins independent of the band construction. Thus $E_0$ has the reference joint law of syndrome and letters at every $K$ of size at most $k$. From $h=O_D(k)$ and $F=O_{D,q}(B^D)$ we have $\log W=O_{D,q}(k^{1+A_{r_*}}\log(2k))$ for every band. Taking $c_{D,u,q}$ small enough ensures that $M\ge4W$ for them all.

#### Cleaning and logical randomization

For any Pauli representative $L_T$ on $M_T$ and $|K|\le k$, the local cleaning relation in Eq. [(A2)](#eq-clean) holds. If it failed, a Pauli on $K$ would commute with the active checks and anticommute with $L_T$. Take a connected component of its support that anticommutes with $L_T$, joining qubits that share a check. It meets $L_T$ and contains at most $k$ qubits. Adjacent centers are within Chebyshev distance one, so every qubit of this component lies within distance $k-1$ of a cell of $M_T$. Since the component weighs less than the code distance, it must anticommute with some check. That check meets no other component and its center lies within distance $k$ of $M_T$, so it is active. This contradicts the presumed commutation.

Now add all $2m$ logical basis representatives to $E_0$ with independent fair coefficients. Conditional on the bands, activations and background, the stabilizer word is uniform on the active span. The cleaning relation absorbs each logical shift on $K$ into a translation of that span, while the syndrome is fixed. Consequently for each fixed reading of $K$ the logical coefficients remain uniform and translate the logical class over all $4^m$ values. The same holds at each positive-probability leaf of an adaptive query transcript. Uniform logical Pauli averaging leaves the logical output maximally mixed and decouples it from the input reference. A recovery can always attain entanglement fidelity at least $4^{-m}$ by outputting the maximally mixed state, so the maximum stated risk is attained.

$\square$

For a varying reference law the same proof works when $q_*=\min_x q(x)>0$ and

$$
\log L\ge C_{D,u} k^{1+A_{r_*}}\log(2k/q_*).
$$

In fact the factorization can take an activation rate equal to a fixed positive power of $q_*/C_D$, which makes $\log F=O_{D,u}(\log(2k/q_*))$. In particular, for every fixed $k$ the construction applies at depolarizing rates $L^{-\delta}$ for sufficiently small constant $\delta>0$. The result concerns single-time Pauli laws with unconstrained higher-order correlations. Independent homological percolation and thermal self-correction concern different noise assumptions [[2](#ref-2), [63](#ref-63)].

<a id="sec-converse"></a>

## Appendix F. Query design and sequential sampling

### F.1. A fixed menu of queries

Let $d\ge\delta n$ and fix $k<d$. A menu contains all singleton queries and at most $M$ nonsingleton sets of size at most $k$. Let $D_0=\max\{1,\lceil2C_k kM/d\rceil\}$, where $C_k$ bounds the size of a closed radius-$k$ neighborhood in the graph joining sites that share a check. If $H$ consists of the sites appearing in more than $D_0$ nonsingleton queries, then $|H|\le kM/D_0$. Its closed radius-$k$ neighborhood has size at most $d/2$. Clean a basis of logical representatives off this neighborhood and use the factorization in Eq. [(A1)](#eq-split) with only generators disjoint from $H$. The background includes all remaining noise.

Each retained generator lies in at most $w(1+D_0)$ query lists, counting the lists for its singleton sites. A list contains at most $gk$ generators. Choose the activation probability in Eq. [(A1)](#eq-split) as $a=1/q_0$ for a fixed power of two $q_0$. Let $b$ be the least integer with $q_0^b>w(1+D_0)q_0^{gk-1}$. Assign vectors in $\mathbb F_{q_0}^b$ to the retained generators. At each step, previously assigned vectors in any incident list rule out at most $q_0^{gk-1}$ values in their span. Greedy assignment outside these spans makes every list linearly independent. Activate a generator when its vector has zero dot product with one shared uniform seed $V\in\mathbb F_{q_0}^b$. The activations on every list have the product law. All generators activate when $V=0$, an event of probability $q_0^{-b}=\Omega((1+D_0)^{-1})$.

On the zero-seed event, the restriction of every cleaned logical representative to a queried set lies in the span of the restricted retained checks. Indeed, a symplectic witness to the contrary would be a Pauli supported on the query that commutes with the retained checks and anticommutes with a cleaned logical. One connected component of the witness anticommutes with that logical and meets its support. It has fewer than $d$ sites and therefore some generator detects it. This generator cannot intersect a second component. If it met $H$, its contact with the component would put $H$ within graph distance $k$ of the cleaned logical, contradicting the cleaning. The generator is therefore retained, contradicting the witness. Adding a uniform logical Pauli on the zero-seed event leaves every joint query observation unchanged by Eq. [(A2)](#eq-clean). Its contribution to the risk is at least $(1-4^{-\ell})q_0^{-b}=\Omega(n/(n+M))$. With Theorem 1 the population lower bound has order

$$
\max\left\{n^{-\lfloor k/2\rfloor},\frac{n}{n+M}\right\}.
$$

For an upper bound at higher order, fix $1\le j\le\lfloor k/2\rfloor$, partition the sites into balanced blocks of size comparable to $s$, and allow all sets of at most $2j$ sites within a block. If the largest block has size $s$, the budget is at most $C_jn(s-1)^{2j-1}$: each site lies in at most $\sum_{\ell=1}^{2j-1}\binom{s-1}{\ell}$ nonsingleton sets. Sample a block $B$ with probability $|B|/n$, then draw $2j$ sites uniformly with replacement from $B$. The conditional mean of the centered product is

$$
\sum_B\frac{|B|}{n}(\bar X_B-p)^{2j}\ge(\bar X-p)^{2j},
$$

where $\bar X=W/n$. The binomial moment bound in Sec. [VI A](#sec-score) gives reference expectation $O_{p,j}(s^{-j})$. For $p<\delta/2$, divide by $(\delta/2-p)^{2j}$ to bound minimum-weight failure. Choose $s$ of order $\min\{n,(1+M/n)^{1/(2j-1)}\}$ with a constant small enough to respect the budget, and optimize over $j$. The population upper bound is

$$
O_{p,\delta,k}\!\left(
\min_{1\le j\le\lfloor k/2\rfloor}
\max\left\{n^{-j},\left(\frac{n}{n+M}\right)^{j/(2j-1)}\right\}
\right).
$$

For $k=2,3$, the partition score in Sec. [VI A](#sec-score) gives the matching upper bound throughout the regime of Theorem 1. If queries of triples also permit their subsets, a menu of $M$ nonsingleton sets generates at most $4M$ such sets after taking the closure. Thus the lower bound is unchanged in order. The dependence on $M$ at $k\ge4$ remains open.

<a id="sec-rare"></a>

### F.2. Distinguishing a rare erasure

The alternatives of Theorem 1 and Appendix F.1 reproduce the reference joint observations. Each adaptive transcript leaf, with private coins fixed, is a cylinder involving only its queried letters and the syndrome. Matching every allowed cylinder therefore matches the full transcript law at any sample size. An endpoint below the corresponding alternative risk cannot occur with probability $1-\alpha$ at $Q$, since honesty on that alternative bounds this probability by $\alpha$.

For the sampling term, let $P_{\rm all}$ fix all activations in Eq. [(A1)](#eq-split) to one and add a uniform logical shift on every execution. Its syndrome agrees with $Q$. For any one-execution leaf with query set $K$, Eq. [(A2)](#eq-clean) absorbs the shift, and the probability of that leaf is the reference probability conditional on all generators meeting that fixed $K$ being active. All other activations are irrelevant to its cylinder, since they leave the syndrome and queried letters unchanged. This conditioning event has probability at least $a^{gk}$ for $|K|\le k<d$. Hence the likelihood ratio $f=d\mathsf T_{\rm all}/d\mathsf T_Q$ is at most $a^{-gk}$, uniformly after any fixed past and, because the marginal agrees, conditional on the current syndrome.

For $P_\eta=(1-\eta)Q+\eta P_{\rm all}$ with $0<\eta\le1/2$, every recovery has risk at least $\eta(1-4^{-\ell})$. The one-execution likelihood ratio of the mixture is $1+\eta(f-1)$. Since $\mathbb E_Q f=1$, $\mathbb E_Q[(f-1)^2]\le a^{-gk}$, and $-\log(1+y)\le-y+2y^2$ for $y\ge-1/2$, the one-execution divergence from $Q$ is at most $2\eta^2a^{-gk}$. The argument also holds in each conditional law after a fixed past. The chain rule gives

$$
D_{\rm KL}(\mathsf T_Q\Vert\mathsf T_{P_\eta})\le2N\eta^2a^{-gk}.
$$

An endpoint $u_0<\eta(1-4^{-\ell})$ with performance probability at least $1-\alpha$ defines a test by the event $U\le u_0$. Both errors are at most $\alpha$. By the log-sum inequality the divergence is at least $(1-2\alpha)\log[(1-\alpha)/\alpha]\ge\tfrac14\log(1/\alpha)$. Taking $\eta=c\min\{1,\sqrt{\log(1/\alpha)/N}\}$ for a sufficiently small $c=c(a,g,k)>0$ contradicts the divergence bound. This proves the sampling lower bound of Theorem 5.

<a id="sec-screenproof"></a>

### F.3. Proof of Theorem 6

**Upper bound.** For $p<\delta/2$, a failure has $W/n\ge p+\beta$, with $\beta=\delta/2-p$. In the extended interval, first apply the syndrome alarm from Sec. [VI A](#sec-score) and set $\beta=\gamma/2$. Every failure that reaches the screening step then has $W/n\ge p+\beta$. In the regime of the theorem $\beta$ is bounded away from zero, and the syndrome alarm at $Q$ has probability $\exp[-\Omega(n)]$.

Sample sites in a uniform random permutation. At each prefix $m_j=2^jm_0$, dismiss the execution if the observed fault fraction is below $p+\beta/2$. Raise an alarm if the execution survives the final prefix $m_J$. For any failed word that reaches screening, the probability that its full prefix at stage $j$ falls below the cutoff is at most $\exp(-m_j\beta^2/2)$ by the sampling-without-replacement tail bound [[64](#ref-64), [65](#ref-65)]. Choose $m_0$ so that the sum of these probabilities is at most $1/2$. Under any $P$ the alarm probability $\theta$ is at least half the failure probability. Under $Q$, survival through prefix $j$ entails an i.i.d. upper-tail event with the same bound. Take $m_J$ to be the first prefix for which this bound is at most $\alpha/(4N)$. Then $m_J=O(\log N)<n$ for large $n$, and the expected count at $Q$ is at most

$$
m_0+\sum_{j\ge0}m_{j+1}\exp(-m_j\beta^2/2)=O(1).
$$

On zero alarms report $\min\{1,2(1-\alpha^{1/N})\}$, and report one otherwise. If the zero-alarm endpoint lies below the risk, zero alarms occur with probability less than $\alpha$. At $Q$ any alarm occurs with probability at most $\alpha/2$ for large $n$. By Markov's inequality a budget of a sufficiently large constant times $N$ is exhausted with probability at most $\alpha/2$ at $Q$. Reporting one on exhaustion preserves coverage. Reading the whole final prefix and applying the same decision rule afterwards gives the upper bound with a preassigned count.

**Lower bound.** Use $P_\eta=(1-\eta)Q+\eta P_{\rm all}$ from Appendix [F.2](#sec-rare), with risk at least $3\eta/4$ and the same syndrome law as $Q$. A test of $Q$ against $P_\eta$ with both errors at most $\alpha$ requires relative entropy at least $h_\alpha=(1-2\alpha)\log[(1-\alpha)/\alpha]$ from $Q$ to $P_\eta$. Conditional on the past and the current syndrome, the mixture assigns probability at least $1-\eta$ times the reference probability to every transcript event. The one-execution divergence is therefore at most $-\log(1-\eta)\le2\eta$ for $\eta\le1/2$. Taking $\eta$ to be a sufficiently small constant times $1/N$ rules out an endpoint below $3\eta/4$.

If the endpoint is at most $C/N$, choose $\eta=2(C+1)/N$. The event $U\le C/N$ defines a test with the stated errors. The decision to start querying precedes the first letter. By the chain rule only queried executions contribute, so at $Q$ the expected number queried is at least $h_\alpha/(2\eta)=\Omega(N)$.

For counts fixed before the first letter, set $m=\lfloor\log N/(2g\log(1/a))\rfloor$, with $a$ from Eq. [(A1)](#eq-split). For a count at most $m<d$, the conditional divergence given the past, coins and syndrome is at most $2\eta^2 a^{-gm}$ by Appendix F.2. The likelihood ratio is unchanged by conditioning on the syndrome because its marginal agrees. If $R$ executions are assigned more than $m$ letters, then

$$
h_\alpha\le 2N\eta^2 a^{-gm}+2\eta\,\mathbb E_Q R.
$$

The first term is $O(N^{-1/2})$, so $\mathbb E_Q R=\Omega(N)$. With a hard cap of $m$, the same likelihood bound applies to every leaf, including early stops, and the first term alone tends to zero. This proves the two logarithmic costs. $\square$

**Finite example.** With $n=1000$, $d\ge200$ and $p=0.01$, screen prefixes of $16,32,64,128,256$ sites with respective continuation thresholds of $1,2,4,7,14$ faults. By monotonicity in the marked sites, survival at weight 100 lower-bounds detection for every failed word. Propagating the surviving counts with hypergeometric increments at weight 100 and binomial increments at $Q$ gives a detection probability of at least $0.72421$ on a failed word. At $N=10^5$, the mean count is $19.543$ probes per execution at $Q$, and the probability of any alarm is below $0.012$. The zero-alarm 95% upper bound is below $4.137\times10^{-5}$. The reduction in probes uses sequential access to physical letters.

<a id="sec-upper"></a>

## Appendix G. Quantitative certificates for the rotated patch

### G.1. Short segments in space and time

Consider $T\ge1$ layers of data errors on the rotated patch. After each layer measure all stabilizers, with possible readout flips in rounds $1,\ldots,T-1$ and perfect readout in round $T$. The initial syndrome is known. The reference has independent data depolarization of probability $p$ and readout flips of probability $r$. Put $x=2p/3$, with $0<x<1/2$ and $0<r<1/2$ when $T>1$. A compatible law agrees with the reference on all sets of up to $k$ locations, including mixed data and readout sets. Corollary [2](#cor-history) allows more general Pauli histories for the converse.

The two weights $u$ and $v$ below are the mean likelihood factors on spatial and temporal edges. The row vector $a_1$ counts their weighted initial orientations, and $M$ bounds the weighted continuations of a path.

<a id="eq-transfer"></a>

$$
\begin{aligned}
u&=2\sqrt{x(1-x)},\qquad v=2\sqrt{r(1-r)},\\
M&=\begin{pmatrix}3u&2v\\4u&v\end{pmatrix},\qquad
a_1=\bigl(4d^2Tu,\ 2(d^2-1)(T-1)v\bigr).
\end{aligned}\tag{G1}
$$

For $T=1$ use $M=(3u)$ and $a_1=(4d^2u)$. Write $\mathbf1$ for the column of ones in the corresponding dimension.

<a id="thm-segments"></a>

**Proposition 2 (Segment bound).** For $1\le k\le d$, let $s_0=\max\{\lceil k/2\rceil,\lfloor dk/(d+k)\rfloor\}$. A fixed weighted minimum-chain recovery has failure probability at most

<a id="eq-segmentbound"></a>

$$
\frac{k}{d}\,a_1\left(\sum_{s=s_0}^k M^{s-1}\right)\mathbf1.
\tag{G2}
$$

For optimal recovery the bound can be capped at $3/4$. For $T$ polynomial in $d$, order $k=\lceil C\log d\rceil$ for sufficiently large $C$ gives vanishing error if $3u<1$ at $T=1$, or if $3u+v+5uv<1$ in spacetime. In either regime, $k=\Omega(d)$ gives exponential suppression.

The sufficient ideal-extraction interval is $p<(3/4)(1-\sqrt{8/9})\simeq0.04289$. At $d=127$, $p=10^{-3}$ and $k=32$, Eq. [(G2)](#eq-segmentbound) gives $3.598\times10^{-17}$ for ideal extraction and $9.854\times10^{-9}$ for $T=127$ and $r=10^{-3}$, both rounded up. The calculation requires only the geometric sum of a matrix of dimension at most two.

<a id="sec-pathproof"></a>

#### Proof of the segment bound

Decode the two CSS components separately. Differencing successive syndrome reports gives the boundary of the current data error plus the current and preceding readout flips. Thus each data fault in the component is a spatial edge between its checks or to a boundary, and a readout flip is a temporal edge between successive copies of its check. The first and last missing flip layers are zero. Merge the copies in time of each of the two relevant spatial terminals. Projecting all spatial edges modulo two onto the patch gives the net data correction.

Weight edge $i$ by $w_i=\log[(1-b_i)/b_i]$, where $b_i=x$ on spatial edges and $b_i=r$ on temporal edges. The decoder chooses a minimum-weight chain with the observed interior boundary. On a logical failure its symmetric difference with the true chain has odd degree at the two terminals and even degree elsewhere. Terminal parity follows by testing the projected chain against a complementary boundary logical. The difference therefore contains a simple path $P$ between the terminals. Its projection is syndrome free and crosses the complementary logical oddly, so its length $\ell$ is at least $d$. On $P$, the true bits $F_i$ and the correction bits are complementary. Toggling $P$ preserves the syndrome, so minimality gives

$$
\sum_{i\in P}w_i(1-2F_i)\le0.
$$

Partition $P$ into $m=\lceil\ell/k\rceil$ consecutive segments with lengths differing by at most one. The largest has length at most $k$. The shortest has length at least $\lfloor dk/(d+k)\rfloor$, since $\ell/m\ge\ell k/(\ell+k)$. It is also at least $\lceil k/2\rceil$: for $m\ge2$, use $\ell\ge(m-1)k+1$, and for $m=1$, $\ell=k$. For each segment $H$ put

$$
Z_H=\exp\!\left[-\frac12\sum_{i\in H}w_i(1-2F_i)\right].
$$

The product of these factors on the partition is at least one. By the arithmetic-geometric mean inequality the sum is at least $m\ge d/k$. Thus on a failure the sum over all oriented simple segments of the indicated lengths, with no internal terminal, is at least $d/k$. Each segment uses at most $k$ locations, and its reference marginal gives $\mathbb E Z_H=\prod_{i\in H}2\sqrt{b_i(1-b_i)}$.

The two graphs together contain $4d^2T$ oriented spatial edges and $2(d^2-1)(T-1)$ oriented temporal edges. After a spatial edge there are at most three spatial and two temporal continuations without reversal. After a temporal edge there are at most four spatial and one temporal. Termination at a boundary can only decrease the count. Equation [(G1)](#eq-transfer) therefore bounds the sum of expected products on simple segments by the corresponding weighted walk count. Markov's inequality gives Eq. [(G2)](#eq-segmentbound). The rate conditions are exactly $\rho(M)<1$, from the scalar or two-by-two characteristic polynomial. For fixed rates satisfying these conditions the sum is bounded by a constant times an exponential in $-s_0$, times the prefactor from $a_1$. $\square$

#### Calibration with finite precision

On a failure at least one segment in the partition has $Z_H\ge1$. Define $A(u,v)$ to be the expression in Eq. [(G2)](#eq-segmentbound) without $k/d$. Suppose each event $Z_H\ge1$ has probability at most its reference probability plus $\varepsilon$. A union bound, followed by Markov's inequality on each reference event and the unit-weight walk count, gives

<a id="eq-robust"></a>

$$
e_*\le A(u,v)+\varepsilon A(1,1).
\tag{G3}
$$

Total variation at most $\varepsilon$ on the segment marginals implies the event condition. With $k=C\log d$ and polynomial $T$, $A(1,1)$ is polynomial in $d$, so inverse-polynomial precision with a sufficiently large exponent suffices. Given independent full fault samples, all segment events can be estimated to additive accuracy $\eta$ with confidence $1-\xi$ in at most $\lceil\log(2A(1,1)/\xi)/(2\eta^2)\rceil$ executions by Hoeffding's inequality and a union bound. These events depend on physical fault bits along the segments. Syndrome reports give their boundaries.

<a id="sec-windows"></a>

### G.2. Finite-size separation

On the odd rotated patch, let $I=e_*(Q)$ for i.i.d. depolarization of probability $p$. Let $J_k$ be the maximum risk under the joint constraint in Eq. [(1)](#eq-joint), and $W_k$ the maximum when only physical marginals through order $k$ are fixed. The decoder sees the syndrome in both cases. Thus $I\le J_k\le W_k$. For $b_d=(d+1)/2$ and fixed $d$, Appendix [G.3](#sec-packing) proves $I=\Theta_d(p^{b_d})$ and $W_k=\Theta_d(p^k)$ as $p\downarrow0$ for $1\le k\le b_d$.

The joint promise controls statistics whose query sites depend on the syndrome. A logical residual has odd parity on every transverse row. Products of residual counts on selected rows therefore bound the failure indicator. Choosing rows from windows with few proposed correction edges forces the product to vanish on many low-weight reference errors.

<a id="thm-windows"></a>

**Proposition 3 (Syndrome-dependent row bound).** On the odd rotated patch of distance $d\ge5$, put $m=\lfloor d/3\rfloor$, $b_d=(d+1)/2$ and $x=2p/3$. For $1\le j\le\min(k,m)$, let

$$
t_j=\min\left\{b_d,\left\lceil\frac{4jm}{m+j}\right\rceil\right\}.
$$

Then

<a id="eq-jointwindow"></a>

$$
J_k\le2\sum_{u=t_j}^{d^2}
\min\{d,2u/j\}^{j}\binom{d^2}{u}x^u(1-x)^{d^2-u}.
\tag{G4}
$$

For $d=5$ and $k\ge2$, the bound also holds with $j=2$ and $t_j=3$. In particular, $J_2=\Theta_d(p^{b_d})$ at $d=5,7,9$, and $J_1=\Theta_d(p^4)$ at odd $d\ge13$.

<a id="tab-joint"></a>

**Table 6. Separation of the calibration promises at $p=10^{-4}$.** The lower bound uses physical pair marginals. The upper bound uses each pair jointly with the full syndrome. Ratios are computed before outward rounding. The last column gives the power in the joint upper bound.

| $d$ | $W_2$ lower | $J_2$ upper | $W_2/J_2$ lower | $t_2$ |
| :--- | ---: | ---: | ---: | ---: |
| 5 | $2.22\times10^{-8}$ | $1.226\times10^{-8}$ | $1.81$ | 3 |
| 7 | $1.58\times10^{-7}$ | $1.337\times10^{-10}$ | $1.18\times10^3$ | 4 |
| 9 | $1.50\times10^{-7}$ | $1.681\times10^{-12}$ | $8.92\times10^4$ | 5 |
| 11 | $1.40\times10^{-7}$ | $1.302\times10^{-11}$ | $1.07\times10^4$ | 5 |
| 13 | $1.43\times10^{-7}$ | $1.854\times10^{-13}$ | $7.73\times10^5$ | 6 |

Figure [5](#fig-joint) illustrates the row selection and the resulting bounds. At $d=5$, the lower bound in Table [6](#tab-joint) uses all straight $X$ columns and $Z$ rows in the uniform path construction of Appendix [G.3](#sec-packing). Any two such paths share at most one site, so the construction uses each two-letter budget at most once and gives $4d(p/3)^2$. At larger distances the lower bounds use verified overlapping packings. At $d=13$ the ratio exceeds $7\times10^5$. These are finite-distance comparisons at a common rate. The fixed-$p$ large-distance limit is governed by Theorem [3](#thm-loss).

<a id="fig-joint"></a>

![How the syndrome tightens a finite-size certificate.](figures/joint.png)

**Figure 5. Effect of the syndrome on finite-patch guarantees.** (a) Orange dots denote corrections. Of three disjoint windows, the two with the fewest corrections supply the dark middle rows used in the product witness. (b) Orange upward triangles give lower bounds on the worst risk $W_2$ from pair marginals alone. Blue downward triangles give upper bounds on $J_2$ with joint syndrome calibration at $p=10^{-4}$. Each line connects two deterministic bounds at the same distance. At $d=13$ the separation exceeds five orders of magnitude.

<a id="sec-windowproof"></a>

#### Proof of the syndrome-dependent row bound

Consider the $X$ component. For $Z$, exchange rows and columns. Let $C$ be a fixed minimum-cardinality correction for the component syndrome, $A$ the actual fault set and $F=A\mathbin{\triangle}C$. Each row of $F$ has the same parity, since opposite-type logical rows differ by stabilizers. This parity is odd precisely on component failure. Write $f_i$ for the number of residual edges in row $i$.

Make $m$ disjoint windows of three consecutive rows and ignore leftover rows. Choose the $j$ windows with the fewest edges of $C$, with deterministic ties. Let $I_s$ consist of their middle rows at syndrome $s$. On failure, $Z_s=\prod_{i\in I_s}f_i\ge1$. For fixed $s$, expanding the product gives a sum over terms on $j$ distinct sites. Each term also depends on $C$, which is fixed by $s$. The joint promise gives equality of the $P$ and $Q$ expectations after averaging over $s$.

Under $Q$, set $u=|A|$, so $|C|\le u$. For $u<b_d$ the residual is logically trivial and each row has even parity. A window with a nonempty middle row must then contain at least four residual edges. The middle row contains at least two. Its syndrome-graph edges form a forest, with consecutive edges sharing checks at alternating bounding levels. A nonempty subset has an odd endpoint, which, by syndrome cancellation, requires a residual edge in a neighboring row. That row contains at least two edges by even parity. The selected windows together contain at most $j|C|/m$ correction edges. Thus if $Z_s>0$ and $u<b_d$, then $4j\le u+ju/m$. Moreover $\sum_i f_i\le2u$ and $f_i\le d$, so the arithmetic-geometric mean inequality gives $Z_s\le\min\{d,2u/j\}^j$. Averaging over the binomial weight $u$ and summing the two components proves Eq. [(G4)](#eq-jointwindow).

For $d=5$ take middle rows 1 and 3 with zero-based indices. If both are nonempty in a trivial residual, they contribute at least four edges, and the odd-endpoint argument forces at least two more in rows 0, 2 or 4. Hence $2u\ge6$. At $d=5,7,9$ the pair bound has exponent $b_d$, which is sharp by $J_2\ge I$ and Appendix [G.3](#sec-packing).

For $k=1$ and $d\ge13$, $t_1=4$. To attain this power, take an interior straight logical $X$ column $L$. At each site $i\in L$ use the incident $X$ checks $A_i,B_i$ whose intersection is exactly $i$. On pure $X$ words identify supports with binary vectors and define the signed measure

$$
\nu=\delta_L+\left(\frac d2-1\right)\delta_0
-\frac12\sum_{i\in L}(\delta_{A_i}+\delta_{B_i}-\delta_{A_i+B_i}).
$$

Every term has zero syndrome. The total mass vanishes, and so does each singleton marginal, since the indicator vectors of $A_i$ and $B_i$ minus that of $A_i+B_i$ sum to twice the unit vector at $i$. Therefore $Q+\eta\nu$ is compatible for $k=1$ whenever it is nonnegative. Take $\eta=(p/3)^4(1-p)^{d^2-4}/d$ for $0<p<3/4$. Negative terms occur only on individual check words of weight at most four, and their total negative coefficient has magnitude at most $d$. The identity and $L$ each carry mass at least $\eta$ at zero syndrome in distinct logical classes. Equation [(2)](#eq-bayes) then gives risk at least $\eta$. $\square$

<a id="sec-packing"></a>

### G.3. Completing the marginal-only witnesses

#### Uniform path allocations

Put $q_1=p/3$ and $b_d=(d+1)/2$. A pattern of $k$ specified nonidentity letters has reference mass $q_1^k$. Allocate mass $(2q_1)^k$ uniformly to words with $Y$ or $Z$ at every site of a shortest logical $X$ path and identity elsewhere. Each compatible $k$-letter pattern on the path uses exactly $q_1^k$. Translation by the logical interchanges $Y,Z$ on the path, forming equal-mass pairs of equal syndrome and different logical classes. The submeasure forces risk at least $(2q_1)^k/2$. The completion below gives a law for $p\le1/n$. Completing independently on the $d$ disjoint columns gives a law for $p\le1/d$ with

<a id="eq-column"></a>

$$
\frac{1-[1-(2p/3)^k]^d}{2}\le W_k\le
\min\left\{\frac34,\frac{\binom{d^2}{k}}{\binom{b_d}{k}}p^k\right\},
\qquad 1\le k\le b_d,\quad p\le1/d.
\tag{G5}
$$

To see the lower bound, reveal whether each column was drawn from its special submeasure, the two-word orbit when it was, and the exact errors in all other columns. If at least one was selected, the total logical shift has a fair bit. For the upper bound, minimum-weight recovery succeeds below $b_d$ faults and $\mathbb E\binom{W}{k}=\binom{d^2}{k}p^k$ by calibration, where $W$ is the total fault weight. Thus $W_k=\Theta_d(p^k)$ at fixed $d,k$ in the stated order range. For $I$, split a minimum logical into two Pauli words of weights $b_d-1,b_d$. They share the syndrome and differ logically, giving a lower bound of order $p^{b_d}$ by Eq. [(2)](#eq-bayes). The i.i.d. weight tail gives the matching upper bound.

#### Geometry

Index rows and columns from zero. Put an $X$ check on each unit square whose top-left coordinates sum to an even number and a $Z$ check on the other squares. Add horizontal two-site $X$ checks beginning at odd columns on the top edge and even columns on the bottom. Add vertical two-site $Z$ checks beginning at even rows on the left and odd rows on the right. An $X$ column and a $Z$ row are complementary logical representatives. The $X$-fault graph has edges from levels $j$ to $j+1$ at row $j$. The $Z$-fault graph uses column indices in the same way. The terminals are at levels $0,d$.

#### Completing a packing

Give words of weight at least $k$ coefficients in units of $q_1^k$, imposing that the sum on every specified $k$-letter pattern is at most one. Complete each such cylinder by putting its deficit on the exact word of weight $k$. Descend through pattern sizes $j=k-1,\ldots,0$, assigning each deficit to the exact word. Strict extensions at step $j$ have total mass at most $3(n-j)q_1^{j+1}$ by the union bound on its completed one-letter extensions. The deficit is therefore at least $q_1^j[1-(n-j)p]$, nonnegative for $p\le1/n$. The empty pattern normalizes the law, and inclusion–exclusion gives the marginals for patterns that specify identities. For one column replace $n$ by $d$. A witness at $p_0<3/4$ extends to $p_0\le p\le3/4$ by appending independent depolarization of rate $(p-p_0)/(1-4p_0/3)$. This preserves the required marginals at rate $p$, and composing the new noise with any recovery gives a recovery for the original channel. Thus the optimal risk cannot decrease.

The finite packings also include concrete word pairs that differ by a shortest logical on their path. Each word has weight at least $k$ and coefficient one. For an $X$ path, the pairs at a site are $(I,X),(X,I),(Y,Z),(Z,Y)$. The checker verifies the paths and all cylinder budgets, including overlaps of concrete pairs and compressed uniform allocations. A uniform allocation uses a cylinder precisely when all its sites lie on the path and each specified letter is in that allocation's two-letter alphabet. In units of $q_1^k$, a uniform path contributes $2^{k-1}$ to the risk bound and a concrete pair contributes one. These contributions add even at coincident syndromes, since each submeasure bounds the risk of every fixed recovery. At $d=11$, the certified coefficients are $126$ at $k=2$, $771$ at $k=3$, and $5{,}288$ at $k=4$.

<a id="sec-keyproof"></a>

## Appendix H. Exact and approximate Pauli randomization

<a id="sec-keyexact"></a>

### H.1. Proof of Theorem 7

**Proof.** For a correction that succeeds on logical class $f(s)$ at record $s$, orthogonality of the records and the normalized traces of the logical Paulis give

$$
F_e(R)=\sum_s\left\|
\sum_{a:\,Ha=s,\,La=f(s)}
(-1)^{[R,a]}\omega_a |v_a\rangle
\right\|^2.
$$

The auxiliary state in each norm is common to the contributing histories and has unit norm. Every cross term has a nonzero difference in $\mathcal K$. Averaging a uniform restriction to $\mathcal K^*$ sets its coefficient to zero, leaving the diagonal fidelity.

For necessity, fix $0\ne h\in \mathcal K$. Use an environment qubit to control histories $0$ and $h$ with equal amplitudes. In the last port, after the controlled fault for that port, compensate the known phase difference and apply a Hadamard to the control. Apply a Pauli $B$ supported on the same port if the control is one, with history $u$ such that $(Hu,Lu)\ne(0,0)$. This is one causal interaction in the final port. The two initial histories have identical ideal outputs up to phase. The control-one operation changes the ideal output by the propagated $B$ on either path. Key conjugation contributes the same extra sign $(-1)^{[R,u]}$ to both amplitudes for that control outcome, so their relative sign remains $(-1)^{[R,h]}$.

Choose a correction that succeeds on the identity class and fails on $u$. If $u$ changes the record, use a different class at that record, possible because $\ell\ge1$. If the record agrees, $u$ already has a distinct logical class. The two histories feeding the control-zero outcome then interfere with success probability $\mathbf1_{\{[R,h]=0\}}$. The four histories $0,h,u,h+u$ are distinct, each with diagonal weight $1/4$, so the diagonal fidelity is $1/2$. Equality of average fidelities requires $\mathbb E(-1)^{[R,h]}=0$. Fourier inversion for all nonzero $h\in \mathcal K$ proves uniformity. Nondegeneracy of the symplectic form makes restriction onto $\mathcal K^*$ surjective, and a linear right inverse maps $\dim \mathcal K$ fair bits to a sufficient key. Entropy cannot increase under restriction, proving minimality. $\square$

### H.2. A low-entropy obstruction for general channels

Let $\sigma(R)$ be a static Pauli key's commutation vector against an independent stabilizer basis. A paired Choi marginal keeps the reference and output halves at the specified sites and traces out both halves elsewhere.

<a id="thm-lowentropy"></a>

**Proposition 4 (Calibrated channels with sublinear key entropy).** On the rotated surface code with $n=d^2$, fix $0<p<3/4$ and consider any sequence of Pauli keys with $H(\sigma(R))=o(n)$. There is a constant $c_p>0$ and a sequence of unital trace-preserving completely positive channels whose paired Choi marginals through $\lfloor c_p n\rfloor$ sites and entire Bell diagonal agree exactly with i.i.d. depolarization. Their normalized Choi trace distance from that reference is at most $e^{-\Omega_p(n)}$. For every key the channel on encoded inputs has exactly the reference terminal syndrome law after conjugation. Every recovery, even given the key, has average entanglement infidelity at least

<a id="eq-keylower"></a>

$$
\frac34\left(1-O_p\!\left(\frac{H(\sigma(R))}{n}\right)
-e^{-\Omega_p(n)}\right).
\tag{H1}
$$

**Proof.** The channel measures randomly activated stabilizers on disjoint supports. Encoded inputs reveal the corresponding key syndrome bits, whereas on the Choi input these outcomes are fair. A linear hash of the outcomes identifies a small set that covers most encoded key syndromes. The conditional noise on a logical row and column then depolarizes the logical input. On Choi inputs a compensating law restores the calibration data. The map may use global classical control and is fixed before the realized key.

Let $J$ be the union of a logical row and column, with $|J|\le2d$. Away from $J$, choose $N_G=\Omega(n)$ pairwise disjoint weight-four check supports by coloring the bounded-degree overlap graph and excluding the $O(d)$ checks that meet $J$. Set $p_0=p/3$ and $\lambda=2p_0^4$. Each selected block has at least $\lambda/2$ in its reference law on each of the identity and stabilizer $G_i$. Independently on each block, with probability $\lambda$, measure $G_i$ and retain the outcome. Otherwise apply the residual normalized Pauli law. Discarding the outcome of the activated measurement applies $(\rho+G_i\rho G_i)/2$.

Except with probability $e^{-\lambda N_G/8}$, the number $m$ of activations is at least $m_0=\lfloor\lambda N_G/2\rfloor$. On such a pattern let $t=\lfloor m/4\rfloor$ and choose $A\in\mathbb F_2^{t\times m}$ with all nonzero row combinations of weight greater than $\lfloor m/8\rfloor$. For independent fair entries, a union bound over nonzero combinations is bounded by $2^{t+m(h_2(1/8)-1)}<1$, where $h_2$ is the binary entropy. Thus deleting any $\lfloor m/8\rfloor$ columns leaves full row rank.

Fix $\kappa>0$ small enough that $\lfloor m_0/4\rfloor\ge2\kappa n$ for large $n$. Let $\mathcal T$ be the key syndromes of probability at least $2^{-\kappa n}$. Then $|\mathcal T|\le2^{\kappa n}$ and the complement has probability at most $H(\sigma(R))/(\kappa n)$ by Markov's inequality on the self-information in bits. For each activation pattern hash the predicted active check bits of each syndrome in $\mathcal T$. A uniform $t$-bit string lands in the image set with probability $\gamma\le2^{-\kappa n}$.

For measured outcome vector $r$, use the law $T_J$ on $J$ when $Ar$ is in this image. Here $T_J$ adds a uniform logical Pauli supported on $J$ to an independent reference error there. Outside the image use the law

$$
(Q_J-\gamma T_J)/(1-\gamma).
$$

It is nonnegative for sufficiently large $n$, because the minimum atom of $Q_J$ is at least $p_0^{|J|}\ge\gamma$. For fewer than $m_0$ activations use $Q_J$. Apply reference noise to all remaining sites and discard the internal records. Conditioned on the activation pattern, the complete orthogonal measurement projectors and the subsequent Pauli operations on disjoint sites give a trace-preserving unital map.

On the Choi input the activated outcomes are independent fair bits. Their hash remains uniform given any $\lfloor m_0/8\rfloor$ of them, by the column-deletion rank property. A paired marginal of that size meets at most that many active blocks. Tracing out the untouched blocks therefore averages the conditional law on $J$ to $Q_J$ even at fixed touched outcomes, giving exact equality of the paired marginals for small enough $c_p$. On an active block the normalized conditional Choi vector is $(|I\rangle+(-1)^{r_i}|G_i\rangle)/\sqrt2$. Its Bell diagonal is independent of $r_i$, so the entire diagonal also agrees after averaging the conditional law on $J$. Compared with the instrument that uses $Q_J$ on every branch, the mean conditional trace distance is at most $2\gamma$ by the compensation formula. Convexity then proves the full Choi bound.

On an encoded input conjugated by $R$, each active check returns the predicted commutation bit without disturbing the state. Both conditional laws on $J$ have the reference syndrome distribution because logical shifts leave syndromes unchanged. The full syndrome agrees after undoing $R$. For syndromes in $\mathcal T$ with at least $m_0$ activations, the extra uniform logical Pauli completely depolarizes the input, including after conditioning on the key and all other errors. The probability of that branch is at least $1-H(\sigma(R))/(\kappa n)-e^{-\lambda N_G/8}$. Multiplying by the irreducible infidelity $3/4$ proves Eq. [(H1)](#eq-keylower). $\square$

<a id="sec-keycomp"></a>

### H.3. Randomness under a computational assumption

**Conditional computational corollary.** Suppose a classical generator fools quantum circuits of the size of the whole experiment with advantage $\eta$. The size includes the encoder, frame synthesis, simulated initialized environment, decoder and logical Bell projection. Replacing the uniform key bits counted in Eq. [(17)](#eq-entropy) by generator output changes the average fidelity by at most $\eta$, since that experiment is itself a distinguisher. For example, assume a one-bit stretch from seed length $s$ secure against circuits of size $2^{s^\beta}$ with advantage $2^{-s^\beta}$, where $0<\beta<1/2$. Iterating the stretch, retaining an $s$-bit state and releasing one bit each time gives advantage at most $m2^{-s^\beta}$ for $m$ output bits by a hybrid argument. Each hybrid must fit the size bound, including simulation of the remaining steps. For efficient steps, polynomial $m$ and $s=\lceil(\log_2 n)^{2/\beta}\rceil$, the additive error is negligible for polynomial-size experiments.

<a id="sec-control"></a>

### H.4. Imperfect frames and calibration

Let $\mathcal N_j^{(r)}$ be the exact conjugation of the key-independent interaction $\mathcal N_j$ for key $r$. If the implemented storage maps obey $\tfrac12\|\widetilde{\mathcal N}_j^{(r)}-\mathcal N_j^{(r)}\|_\diamond\le\xi_j(r)$ on the joint port and persistent environment, replacing the maps one at a time gives

$$
\left|\overline F_e^{\rm imp}-F_e(P_\chi)\right|
\le\Delta_{\rm store}:=\mathbb E_r\sum_j\xi_j(r).
$$

Here $F_e(P_\chi)$ uses the fixed recovery, and the reference key satisfies Theorem 7. Contractivity bounds the output half trace norm by the sum of the half-diamond distances, and the Bell projection is an effect. Errors confined to the two frame gates on the circuit wires can be bounded by adding their half-diamond distances at each port [[39](#ref-39)].

Likewise, if calibration has summed half-diamond error at most $\Delta_{\rm cal}$ relative to the ideal intervention on the same $\mathcal N_j$, on average over probe settings, its output law differs from the reference calibration law in total variation by at most $\Delta_{\rm cal}$. For a score $S\in[m,M]$ satisfying $1-F_e(P_\chi)\le c\,\mathbb E S$, $c\ge0$, an upper confidence endpoint $U$ for the implemented mean gives the storage bound

$$
\min\{1,c[U+(M-m)\Delta_{\rm cal}]+\Delta_{\rm store}\}.
$$

An initial-state change contributes its half trace norm to the corresponding budget. The joint-map requirement matters because a frame operation can record a key bit in the environment while leaving the reduced wire channel unchanged. Subsequent port interactions can then depend on that bit.

<a id="sec-bb"></a>

## Appendix I. Circuit enumeration and reference calculation

<a id="sec-sectorproof"></a>

### I.1. Proof of Theorem 8

**Proof.** To read the $X$ sector, prepare independent fair signed eigenstates of $A=Z$ at the port inputs and measure the outputs in the same basis. Exchange $X$ and $Z$ for the other sector. The effect for mismatch bit $y$ on the normalized Choi pair is

$$
\sum_{s=\pm1}\rho_{A,s}^{\mathsf T}\otimes\rho_{A,(-1)^y s}
=\tfrac12[I+(-1)^y A^{\mathsf T}\otimes A].
$$

The effect selects the Bell labels with sector component $y$. The product effect in the joint calibration selects the full binary history, with fresh port inputs and isolated outputs as in Sec. [VI E](#sec-probes).

Block failure is the union of the two sector failures in $P_\chi$. To attain each endpoint of Eq. [(18)](#eq-18), couple the two failure indicators with the extremal overlap, then draw the sector histories from their conditional marginal laws. A classical environment can implement any such law by sampling and retaining a full Pauli history. The separate-record assumption ensures that both failure bits are determined by their own histories.

Choose $r_\sigma$ independent rows of $M_\sigma$, collect their commuting output parities and subtract the known input parities. Clean accumulators can collect these parities as port outputs arrive. Conversely every one of the $2^{r_\sigma}$ labels occurs on a deterministic history, so exact reconstruction needs at least $r_\sigma$ binary outputs. The kernel of $M_X\oplus M_Z$ is $\mathcal K$, since the terminal syndrome is in the record and the terminal class at fixed syndrome is the logical Pauli. Rank–nullity gives the key identity. $\square$

<a id="sec-pairproof"></a>

### I.2. The pair protocol

In a fixed CSS sector of data distance at least $d_0$, write $a_i\in\mathbb F_2^{b_i}$, $b_i\le2$, for the projected error at port $i$. Its propagated terminal word $v_i(a_i)$ is linear in the projected bits. Include preparation and measurement noise at ports directly after ideal preparation and before ideal measurement. Let $h_i(a_i)$ be the weight of a chosen representative of $v_i(a_i)$ modulo same-sector stabilizers, with $h_i(0)=0$ and $0\le h_i\le b_*$ for an integer bound $b_*$.

Set $t=\lceil d_0/2\rceil>b_*$, write $t=q_0b_*+s$ with $0\le s<b_*$, and suppose the weights have a nonnegative parity expansion

$$
h_i(a)=\sum_{u\ne0}c_{iu}\mathbf1_{\{u\cdot a=1\}},
\qquad c_{iu}\ge0,\qquad C_i=\sum_{u\ne0}c_{iu}.
$$

Put $A=\sum_{i<j}C_iC_j$ and $K_t=b_*^2\binom{q_0}{2}+q_0b_*s$. Sample an unordered pair of distinct ports with probability $C_iC_j/A$ and one mask at each with probability $c_{iu}/C_i$. With $\theta$ the probability of two mismatches, a minimum-weight terminal correction has sector failure at most

<a id="eq-hook"></a>

$$
\frac{A\theta}{K_t}
=\frac{\mathbb E_{P_\chi}\sum_{i<j}h_i(a_i)h_j(a_j)}{K_t}.
\tag{I1}
$$

If $A=0$, at most one port has nonzero weight, so failure is impossible by $b_*<t$. The sector bounds add to an upper bound on block infidelity for Pauli histories or for the key-averaged storage of Theorem 7.

**Proof.** By Eq. [(19)](#eq-19), failure requires $\sum_i h_i(a_i)\ge t$. Reduce the weights, if necessary, to total $t$. This can only decrease the pair sum. At fixed total, minimizing the pair sum is equivalent to maximizing the sum of squares. Merging any two partly filled entries to fill one to capacity or empty the other increases the sum of squares. A maximum has $q_0$ entries equal to $b_*$, at most one equal to $s$, and all others zero. The resulting pair sum is $K_t$.

To read an $X$-sector mask, prepare fair signed $Z$ eigenstates and compare the selected output parity with the input parity. Exchange $X$ and $Z$ for the other sector. A two-wire mask of weight two can use a trusted CNOT in the measurement basis and one output readout. Averaging over signs gives the effect $(I-P_u^{\mathsf T}\otimes P_u)/2$ on the normalized port Choi state, with $P_u$ the product of the measurement axes selected by $u$. Its Bell eigenvalue is $\mathbf1_{\{u\cdot a=1\}}$. The effects at distinct ports tensor in the calibration experiment. Averaging the masks and port pair gives the expectation in Eq. [(I1)](#eq-hook). $\square$

If a trusted Clifford $U$ immediately precedes the noise, one can prepare the input parity before $U$. Choose $s=\pm1$ fairly and prepare signed eigenstates of the nonidentity factors of $U^\dagger P_uU$, choosing the signs uniformly subject to joint eigenvalue $s$, including any overall Pauli sign. Average the unused inputs to the maximally mixed state. The state after $U$, conditional on $s$, is $(I+sP_u)/2^{b_i}$. The same effect results with independent gate-input access and isolated outputs.

For one wire, use $c_{i1}=h_i(1)$. For two wires, let $(x,y,z)=(h_i(10),h_i(01),h_i(11))$. The coefficients for masks $10,01,11$ are $(x+z-y,y+z-x,x+y-z)/2$. Minimum coset weights obey the triangle inequalities by linearity, and the same expansion applies to any representative weights satisfying these inequalities.

The pooled protocol sets $a_\sigma=A_\sigma/K_{t,\sigma}$ and $a_\Sigma=a_X+a_Z$, and draws sector $\sigma$ with probability $a_\sigma/a_\Sigma$. If $a_\Sigma=0$ the bound is zero. Otherwise the double-mismatch bit has mean $\theta_{\rm pool}=\sum_\sigma a_\sigma\theta_\sigma/a_\Sigma$, so $a_\Sigma\theta_{\rm pool}$ bounds block risk by the union bound. One Bernoulli confidence interval suffices.

### I.3. Schedule and pair weights

Use commuting cyclic shifts $x,y$ on $\mathbb Z_l\times\mathbb Z_m$ with $H_X=[A\ B]$ and $H_Z=[B^{\mathsf T}\ A^{\mathsf T}]$. For Gross, $(l,m)=(12,6)$, $A=x^3+y+y^2$ and $B=y^3+x+x^2$. For Two-Gross, $(l,m)=(12,12)$, $A=x^3+y^2+y^7$ and the same $B$. Use plus shifts for row neighbors and inverse shifts for transposes. Each translated check has its own ancilla, and its terms are indexed $0,\ldots,5$ in the displayed block and monomial order. Table [7](#tab-timing) gives the seven CNOT layers.

<a id="tab-timing"></a>

**Table 7. Extraction schedule for both bicycle codes.** The entries index the six neighbors in monomial order. The ancilla roles fix the CNOT direction.

| Check ancilla | Layer 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|
| $X$, control | prepare | 1 | 4 | 3 | 5 | 0 | 2 |
| $Z$, target | 3 | 5 | 0 | 1 | 2 | 4 | measure |

The eighth layer measures $X$ ancillas, prepares the next $Z$ ancillas and idles the data. Idle data carry one-qubit noise. Start with zero syndrome and append two clean cycles. An $X$ fault on an $X$ ancilla spreads to a suffix of its six data neighbors. Data $X$ can propagate to a $Z$ ancilla, whose role as a CNOT target prevents further spread to data. A joint fault on the original CNOT can also toggle the data endpoint in the same check. Taking a check complement then gives a representative of weight at most three. Exchanging controls and targets gives the $Z$-sector statement. For circuit enumeration, propagate $X$ from CNOT control to target and $Z$ from target to control and clear the ancilla at reset. The implementation propagates output masks backwards and checks selected injections by forward propagation. Detector bits difference consecutive reports of each check with zero initial value.

For each elementary outcome use the lightest of its propagated data word and the words obtained by adding one same-sector check. Under two-qubit depolarization, each nonzero binary projection has probability $4p/15$. A one-qubit data idle contributes a component with probability $2p/3$. A preparation or measurement flip in the affected component has probability $p$. A port with no terminal data action has $C_i=0$ and is absent from pair sampling.

Writing $\mathbb E_Qh_i=p\nu_i$, define $B=\sum_{i<j}\nu_i\nu_j$. The reference double-mismatch probability is $p^2B/A$ by independence. The enumeration computes both pair sums from $\sum_{i<j}u_iu_j=[(\sum_i u_i)^2-\sum_i u_i^2]/2$. Table [8](#tab-pairweights) gives the coefficients, which agree between sectors for this schedule.

<a id="tab-pairweights"></a>

**Table 8. Inputs to the pair certificate.** The two sectors have equal coefficients. The reference double-mismatch probability is $p^2 B/A$ and the population bound per sector is $p^2B/K_t$.

| Data qubits | $T$ | Ports with $C_i>0$ per sector | $A$ | $B$ | $K_t$ |
|---|---:|---:|---:|---:|---:|
| 144 | 1 | 1,152 | 1,253,160 | $9,740,224/25$ | 9 |
| 144 | 2 | 2,304 | 5,015,376 | $38,981,504/25$ | 9 |
| 144 | 12 | 13,824 | 180,635,616 | $1,403,952,384/25$ | 9 |
| 288 | 1 | 2,304 | 5,015,376 | $38,981,504/25$ | 27 |
| 288 | 2 | 4,608 | 20,066,976 | $155,967,232/25$ | 27 |
| 288 | 18 | 41,472 | 1,625,819,040 | $12,636,313,344/25$ | 27 |

All enumerated mask coefficients are nonnegative. The weight maximum three gives $K_t=9$ for Gross and $27$ for Two-Gross. At $p=10^{-3}$ the double-mismatch probability is about $3.11\times10^{-7}$ in each short schedule and the pooled reference 95th count percentile is 663 in $2\times10^9$ executions. For two Gross cycles the uncapped population bound is $2(38{,}981{,}504/25)10^{-6}/9=0.346502\ldots$. The long schedules already reach the trivial cap in the population calculation. With zero observed double mismatches the block endpoint is $\min\{1,a_\Sigma(1-\alpha^{1/N})\}$, which explains why $N$ must be large compared with $a_\Sigma$.

#### Randomness cost on the same circuits

Allow both Pauli axes on each port-wire occurrence. Per noisy cycle, $6n$ CNOTs contribute $12n$ occurrences, data idles contribute $2n$, and preparation and measurement each contribute $n$. Thus $b=16nT$. The last noisy $Z$-ancilla preparation port can flip a subsequent report, satisfying the final-port hypothesis of Theorem 7.

Undifference the reports to count their independent offsets. Measurement flips independently set the $nT$ noisy reports without changing the data. At the start of the first clean cycle, $n/2$ just-prepared $Z$ ancillas can each supply an independent first closing offset via an $X$ fault. A $Z$ fault there acts trivially on the prepared state. The remaining closing information is the terminal syndrome, of rank $n-\ell$, read without the preparation offsets in the second clean cycle. The final data idles can supply arbitrary terminal Paulis, adding $2\ell$ logical directions independently of the syndrome. Therefore

$$
\operatorname{rank}H=nT+3n/2-\ell,\qquad
\dim \mathcal K=32nT-(nT+3n/2+\ell).
$$

Elimination of the enumerated record and data maps after reduction modulo same-sector stabilizers gives joint ranks 516 and 1,020 for two cycles with $\ell=12$. For Gross at 12 cycles and Two-Gross at 18 cycles the ranks are 1,956 and 5,628, giving 53,340 and 160,260 key bits, respectively.

### I.4. Tail certificates and decoder replay

For the weight audit, reduce each port's terminal map modulo same-sector stabilizers over $\mathbb F_2$. A rank-zero map needs no readout, a rank-one map needs one nonzero parity, and a rank-two map needs both output bits. For outcomes of the same class, choose a common representative of least weight among their terminal words and words obtained by adding at most one check, with ties broken by binary integer order. Checking every reconstructed class gives $10nT$ readouts in either sector. For a rank-$j$ two-wire port each nonzero projection in the rank-$j$ output has probability $2^{4-j}p/15$. The truncated polynomial for $H_w$ uses integer numerators and a common denominator for each port. For the XOR weight, writing $u_{ir}=\Pr_Q[(w_i)_r=1]$, independence across ports gives

$$
\mathbb E_Q W=\frac12\sum_{r=1}^n\left[1-\prod_i(1-2u_{ir})\right].
$$

A quartic comparison uses $g_{a,b}(s)=(s-a)(s-a-1)(s-b)(s-b-1)$ for integers $0\le a<a+1<b<b+1<t$. It is nonnegative on the integers and increasing above its last root, so $g_{a,b}(H_w)/g_{a,b}(t)$ bounds the additive tail event. Minimize its reference expectation by extracting the first four binomial moments from $\mathbb E_Q(1+z)^{H_w}$. For two cycles at $p=10^{-3}$, the optimal roots are $(0,1,2,3)$ for Gross and $(0,1,4,5)$ for Two-Gross. Table [9](#tab-quartic) gives the block bounds, rounded up.

<a id="tab-quartic"></a>

**Table 9. Population bounds from successive weight statistics.** Entries bound the same terminal recovery for two noisy cycles at $p=10^{-3}$, with exact reference moments and outward rounding.

| Code | Pair sum | Quartic | Additive tail |
|---|---:|---:|---:|
| Gross | 0.347 | 0.161493 | 0.054823 |
| Two-Gross | 0.463 | 0.179972 | 0.057179 |

The quartic comparison uses exact moments. Parallel parity readout can estimate the tail indicator directly. As a check on cancellations, $10^6$ independently seeded XOR weights per sector give two-cycle counts at or above threshold of 25,233 and 25,290 for Gross, and 26,367 and 25,833 for Two-Gross. Table 4 uses the deterministic additive calculation.

**Decoder definition.** Form one dictionary entry $(c,w)$ per nonzero projected elementary outcome, with detector pattern $c$ and terminal word $w$. For the terminal decoder fold the detector layers by XOR in the dictionary and the incoming record. Discard zero patterns and keep the first word for each pattern in operation order, then binary mask order. A best-first queue stores a remaining pattern $x$, an accumulated data correction and a count $g$ of selected columns. Initialize with the observed pattern, zero correction and $g=0$. To compute $r(x)$, repeatedly select the lowest remaining set bit of a copy of $x$ and remove it and all bits co-occurring with it in any dictionary column. The number of selections lower-bounds the number of columns needed to cover those defects.

Order the queue by $(5[g+r(x)]+\operatorname{wt}(x),\operatorname{wt}(x),g)$ and then insertion order. Skip a popped state if a smaller $g$ has been seen at the same pattern. For an empty pattern, return the accumulated correction. For a dictionary match, add its stored word and return. Otherwise branch over columns containing the lowest set bit, in dictionary order. XOR the column pattern and word into the state, increment $g$, and enqueue only strict improvements to the best count at that pattern. After 96 pops or queue exhaustion, solve the original terminal syndrome by eliminating data columns in increasing order with highest-bit pivots. Each completed path and the fallback have the required terminal syndrome by linearity.

The simulator draws independent faults by geometric gaps in port groups. In the fair selected sector, the nonzero projected probabilities are $12p/15$ for CNOTs, $2p/3$ for data idles and $p$ for a relevant preparation or measurement. The three nonzero CNOT projections are equiprobable. The evaluator scores the XOR of the correction and simulated terminal word for membership in the stabilizer span. Of the paired two-cycle Gross shots, 50 fail only with the terminal decoder, two only with the full-record decoder and one with both. For Two-Gross those counts are 79, six and one. Separate pilot draws informed the heuristic. Reported simulations use fixed sample sizes and seeds $812031+50n+T$. For a decoder selected on calibration data, coverage requires independent validation or simultaneous bounds over the candidates.

For exact parity reconstruction, the $X$-sector history sees $nT/2$ noisy $Z$ reports, $n/2$ closing offsets, $n/2-6$ independent terminal checks and 12 logical bits. The $Z$-sector history has no extra closing offsets, so the ranks are $(T+2)n/2+6$ and $(T+1)n/2+6$, respectively. The circuit construction uses a column basis of the joint record and terminal class map. Each wire controls one addition for each set bit of its basis coordinates. Checking all columns establishes exact reconstruction by linearity.

<a id="sec-gibbs-proof"></a>

## Appendix J. Connected errors and local noise

<a id="sec-tree"></a>

### J.1. Connected pieces of a failed correction

Let $C$ be a minimum-weight correction and $E$ the true error. Each connected component of the support of $E+C$ commutes separately with every check, since a check cannot touch two distinct components. On failure some component $H_0$ is logical and has at least $d$ sites. Toggling $C$ by the residual on $H_0$ gives another correction, equal to $E$ there. Minimality gives $\operatorname{wt}(C|_{H_0})\le\operatorname{wt}(E|_{H_0})$. The two supports cover $H_0$, so at least half its sites are faulty.

Root a spanning tree of $H_0$. Repeatedly remove a deepest rooted subtree of size at least $s_{\min}=\lfloor k/(\Delta_0+1)\rfloor$. Each removed subtree has size at most $1+\Delta_0(s_{\min}-1)$ because every child subtree has fewer than $s_{\min}$ vertices. Merge any final remainder of size below $s_{\min}$ with an adjacent piece. The resulting connected sets $H$ have sizes in $[s_{\min},k]$. For $X_i=\mathbf1_{\{E_i\ne I\}}$ and $\lambda=\tfrac12\log[(1-p)/p]$, assign each piece the score

$$
Z_H=\exp\!\left(\lambda\sum_{i\in H}(2X_i-1)\right).
$$

On failure their product is at least one, so their sum is at least the number of pieces, which is at least $d/k$. For each fixed piece of size $s$ the calibrated marginal gives $\mathbb E_P Z_H=[2\sqrt{p(1-p)}]^s$. Traversing a rooted spanning tree twice bounds the number of connected $s$-sets by $n\Delta_0^{2(s-1)}$. Summing over all connected sets of sizes $s_{\min}$ through $k$ proves the bound in Sec. V A.

<a id="sec-localproof"></a>

### J.2. Proof of Proposition 1

For exact agreement, write $F=\log(P/Q)$. It is a sum of local interaction terms, one-site terms and a constant. Agreement on their support makes $(\mathbb E_P-\mathbb E_Q)F=D(P\Vert Q)+D(Q\Vert P)$ vanish. This is the Gibbs sufficient-statistic argument [[66](#ref-66)].

We use $\|P-Q\|_{\rm TV}=\tfrac12\sum_x|P(x)-Q(x)|$. For approximate agreement, replace site $i$ by an independent $q$ letter and denote the resulting law by $P^{(i)}=q\otimes P_{-i}$. Set $\delta_i=\max_x\|P(E_i\in\cdot\mid E_{N_i}=x)-q\|_{\mathrm{TV}}$. Denote by $D_i$ the sum of the two relative entropies between $P$ and $P^{(i)}$. By the chain rule $D_i$ is the expected symmetrized relative entropy between the conditional law of $E_i$ and $q$. Each neighborhood configuration has probability at least $\kappa^{|N_i|}$ by sequential conditioning, so Pinsker's inequality in both directions gives $D_i\ge4\kappa^\Delta\delta_i^2$.

For the upper bound, expand $F(e)=\sum_A\phi_A(e_A)$ by inclusion–exclusion around the all-identity word. If $e_B^0$ agrees with $e$ on $B$ and is identity elsewhere, then $\phi_A(e_A)=\sum_{B\subseteq A}(-1)^{|A|-|B|}F(e_B^0)$. Only subsets of interaction sets and singletons can contribute. For $i\in A$, pair terms with and without $i$. Each difference is a conditional log-odds ratio for $e_i$ against $I$, minus the corresponding log-odds ratio for $q$. Since both conditional and reference probabilities are at least $\kappa$, its magnitude is at most $2\delta_i/\kappa$. Hence $\|\phi_A\|_\infty\le2^{|A|}\delta_i/\kappa$.

The laws $P$ and $P^{(i)}$ have the same marginal off $i$, and $\log(P^{(i)}/Q)$ depends only on those letters. Consequently

$$
D_i=(\mathbb E_P-\mathbb E_{P^{(i)}})F
=\sum_{A\ni i}(\mathbb E_P-\mathbb E_{P^{(i)}})\phi_A.
$$

Each contributing marginal is within $\varepsilon$ of $Q_A$ under $P$ and $P^{(i)}$, by projection and tensoring with $q$. Its expectation difference is therefore bounded by $4\varepsilon\|\phi_A\|_\infty$. There are at most $\binom{\Delta}{s}$ scopes through $i$ with $s$ other sites. Summing gives $D_i\le4\varepsilon\delta_i\kappa^{-1}\sum_{s=0}^{s_{\max}-1}2^{s+1}\binom{\Delta}{s}$. Combining with the lower bound and canceling $\delta_i$ when positive gives $\delta_i\le C_{s_{\max},\Delta,\kappa}\varepsilon$. Taking the fault event proves Eq. [(12)](#eq-12).

<a id="sec-caps"></a>

### J.3. Conditional probabilities and stochastic domination

There is a trade-off between probe order and the required prior information. Testing each closed neighborhood $\{i\}\cup N_i$, of size at most $\Delta+1$, to total variation $\varepsilon$ yields the conditional cap $p+\varepsilon/q_*^\Delta$ without a uniform lower bound on conditional letter probabilities. Indeed, for a configuration $x$ with reference mass $m=Q(E_{N_i}=x)$, the two atoms of the fault indicator at $x$ have masses bounded above by $pm+\varepsilon$ for a fault and below by $(1-p)m-\varepsilon$ for no fault. Their ratio to the sum gives the cap $p+\varepsilon/m$ whenever this is below one. More generally, suppose changing the exterior of a radius-$R$ neighborhood while holding its letters fixed changes the conditional fault probability by at most $\zeta(R)$. Averaging over the exterior gives the cap $p+\varepsilon/q_*^{\Delta_R}+\zeta(R)$, where $\Delta_R$ is the largest tested neighborhood size excluding its center. Uniform decay of $\zeta(R)$ also permits a fixed-radius audit.

Under the interaction-strength bound $J$ of Sec. V C, changing the neighborhood multiplies the unnormalized weight of each letter by a factor between $e^{-J}$ and $e^J$. Comparing normalized probabilities gives a lower bound of $e^{-2J}$ times the one-site marginal for every conditional letter probability. Thus $\kappa=e^{-2J}(q_*-\varepsilon)$ is admissible for $\varepsilon<q_*$. The same comparison of fault odds gives Eq. [(13)](#eq-13).

In fact, averaging the conditional bound over unseen letters still bounds the fault probability given any previously exposed fault indicators. Coupling their sequential draws to independent Bernoulli$(u)$ variables gives stochastic domination. Thus a fixed $s$-set is at least half faulty with probability at most $[2\sqrt{u(1-u)}]^s$. The connected-component argument in Appendix J.1 supplies a connected set of size $s\ge d$ at least half faulty whenever minimum-weight correction fails. There are at most $n\Delta_0^{2(s-1)}$ such sets. Summing over $s\ge d$ gives Eq. [(14)](#eq-14), using the connected-cluster threshold method of Kovalev and Pryadko [[37](#ref-37)].

The Gibbs hypothesis concerns the unconditional Pauli law in one storage interval. Eliminating unobserved bath variables or conditioning on the syndrome can generate additional effective interactions. Even vanishing pair covariances leave higher-order constraints undetermined. For example, take disjoint local $m$-site blocks, $m\ge3$, and multiply the reference density on each block by $1+t\prod_{i\in A}f(E_i)$, where $f(a)=\mathbf1_{a\ne I}-p$ and $0<|t|<1$. This gives a positive finite-range Gibbs law with every marginal of order below $m$ identical to $Q$. Integrating out any letter removes the perturbation, whereas $\mathbb E_P\prod_{i\in A}f(E_i)=t[p(1-p)]^m$. The exact identification claim uses interaction-size marginals for this reason.

<a id="sec-localexample"></a>

### J.4. A one-site test on the rotated patch

Consider the rotated patch with ideal syndrome extraction and the external physical promise $J\le1$. Suppose each one-site fault marginal is at most $m$. Equation [(13)](#eq-13) with $p+\varepsilon=m$ bounds the conditional fault probability by $u=e^2m/(1-m+e^2m)$. In either CSS sector a failed minimum-length correction contains a path of length $s\ge d$ with at least half its edges faulty, as proved in Appendix [G.1](#sec-upper). Stochastic domination applies to the physical faults on that path. Counting at most $4d^2\,3^{s-1}$ oriented paths over both sectors gives risk at most $4d^2 z^d/[3(1-z)]$ when $u<1/2$ and $z=6\sqrt{u(1-u)}<1$.

At $d=127$, take $10^5$ independent samples per site and accept if every site has at most 160 faults. Set $m=0.002$. If even one marginal exceeds $m$, acceptance requires that particular site to pass. Its lower-tail probability is bounded by $\exp[-10^5 D_{\rm Ber}(0.0016\Vert m)]<0.01351$, with $D_{\rm Ber}$ the binary relative entropy. At the i.i.d. reference $p=0.001$, a union bound gives rejection probability at most $d^2\exp[-10^5 D_{\rm Ber}(0.0016\Vert p)]<0.004$. On acceptance report $5.31\times10^{-14}$ from the path bound, otherwise one. This is an honest bound at better than 98% confidence under the stated interaction bound. The $1.6129\times10^9$ site measurements can be collected in parallel.

<a id="references"></a>

## References

<a id="ref-1"></a>

[1] A. Yu. Kitaev, Fault-tolerant quantum computation by anyons, *Ann. Phys. (N.Y.)* **303**, 2–30 (2003). [doi:10.1016/S0003-4916(02)00018-0](https://doi.org/10.1016/S0003-4916%2802%2900018-0).

<a id="ref-2"></a>

[2] E. Dennis, A. Kitaev, A. Landahl, and J. Preskill, Topological quantum memory, *J. Math. Phys.* **43**, 4452–4505 (2002). [doi:10.1063/1.1499754](https://doi.org/10.1063/1.1499754).

<a id="ref-3"></a>

[3] S. Krinner *et al.*, Realizing repeated quantum error correction in a distance-three surface code, *Nature* **605**, 669–674 (2022). [doi:10.1038/s41586-022-04566-8](https://doi.org/10.1038/s41586-022-04566-8).

<a id="ref-4"></a>

[4] Google Quantum AI and Collaborators, Quantum error correction below the surface code threshold, *Nature* **638**, 920–926 (2025). [doi:10.1038/s41586-024-08449-y](https://doi.org/10.1038/s41586-024-08449-y).

<a id="ref-5"></a>

[5] C. T. Chubb and S. T. Flammia, Statistical mechanical models for quantum codes with correlated noise, *Ann. Inst. Henri Poincaré D* **8**, 269–321 (2021). [doi:10.4171/aihpd/105](https://doi.org/10.4171/aihpd/105).

<a id="ref-6"></a>

[6] D. Aharonov, A. Kitaev, and J. Preskill, Fault-tolerant quantum computation with long-range correlated noise, *Phys. Rev. Lett.* **96**, 050504 (2006). [doi:10.1103/PhysRevLett.96.050504](https://doi.org/10.1103/PhysRevLett.96.050504).

<a id="ref-7"></a>

[7] S. Bagewadi and A. Chatterjee, Effect of correlated errors on quantum memory, *Phys. Rev. A* **112**, 022422 (2025). [doi:10.1103/hg2r-py13](https://doi.org/10.1103/hg2r-py13).

<a id="ref-8"></a>

[8] C. D. Wilen *et al.*, Correlated charge noise and relaxation errors in superconducting qubits, *Nature* **594**, 369–373 (2021). [doi:10.1038/s41586-021-03557-5](https://doi.org/10.1038/s41586-021-03557-5).

<a id="ref-9"></a>

[9] M. McEwen *et al.*, Resolving catastrophic error bursts from cosmic rays in large arrays of superconducting qubits, *Nat. Phys.* **18**, 107–111 (2022). [doi:10.1038/s41567-021-01432-8](https://doi.org/10.1038/s41567-021-01432-8).

<a id="ref-10"></a>

[10] T. Wagner, H. Kampermann, D. Bruß, and M. Kliesch, Optimal noise estimation from syndrome statistics of quantum codes, *Phys. Rev. Research* **3**, 013292 (2021). [doi:10.1103/PhysRevResearch.3.013292](https://doi.org/10.1103/PhysRevResearch.3.013292).

<a id="ref-11"></a>

[11] T. Wagner, H. Kampermann, D. Bruß, and M. Kliesch, Pauli channels can be estimated from syndrome measurements in quantum error correction, *Quantum* **6**, 809 (2022). [doi:10.22331/q-2022-09-19-809](https://doi.org/10.22331/q-2022-09-19-809).

<a id="ref-12"></a>

[12] T. Wagner, H. Kampermann, D. Bruß, and M. Kliesch, Learning logical Pauli noise in quantum error correction, *Phys. Rev. Lett.* **130**, 200601 (2023). [doi:10.1103/PhysRevLett.130.200601](https://doi.org/10.1103/PhysRevLett.130.200601).

<a id="ref-13"></a>

[13] H. Zheng, C.-T. Chu, S. Chen, A. G. Manes, S.-u. Lee, S. Zhou, and L. Jiang, Efficient learning of logical noise from syndrome data, [arXiv:2601.22286](https://arxiv.org/abs/2601.22286) (2026).

<a id="ref-14"></a>

[14] X. Xiao, D. Hangleiter, D. Bluvstein, M. D. Lukin, and M. J. Gullans, In situ benchmarking of fault-tolerant quantum circuits: Clifford circuits, *PRX Quantum* **7**, 033055 (2026). [doi:10.1103/ghn4-8y96](https://doi.org/10.1103/ghn4-8y96).

<a id="ref-15"></a>

[15] A. Remm, N. Lacroix, L. Bödeker, E. Genois, C. Hellings, F. Swiadek, G. J. Norris, C. Eichler, A. Blais, M. Müller, S. Krinner, and A. Wallraff, Experimentally informed decoding of stabilizer codes based on syndrome correlations, *Phys. Rev. Research* **8**, 013044 (2026). [doi:10.1103/z1ng-wg3k](https://doi.org/10.1103/z1ng-wg3k).

<a id="ref-16"></a>

[16] E. Takou, C. Benito, A. Vezvaee, D. A. Lidar, and K. R. Brown, Logical error estimation from syndrome data of surface-code experiments, [arXiv:2606.11496](https://arxiv.org/abs/2606.11496) (2026).

<a id="ref-17"></a>

[17] J. Mills, A. Sireesh, D. Leichtle, J. Roffe, and E. Kashefi, Logical accreditation: A framework for efficient certification of fault-tolerant computations, *PRX Quantum* **7**, 033053 (2026). [doi:10.1103/7pj4-gcbq](https://doi.org/10.1103/7pj4-gcbq).

<a id="ref-18"></a>

[18] D. Gottesman, *Stabilizer Codes and Quantum Error Correction*, Ph.D. thesis, California Institute of Technology (1997). [doi:10.7907/rzr7-dt72](https://doi.org/10.7907/rzr7-dt72).

<a id="ref-19"></a>

[19] E. Knill and R. Laflamme, Theory of quantum error-correcting codes, *Phys. Rev. A* **55**, 900–911 (1997). [doi:10.1103/PhysRevA.55.900](https://doi.org/10.1103/PhysRevA.55.900).

<a id="ref-20"></a>

[20] A. S. Fletcher, P. W. Shor, and M. Z. Win, Structured near-optimal channel-adapted quantum error correction, *Phys. Rev. A* **77**, 012320 (2008). [doi:10.1103/PhysRevA.77.012320](https://doi.org/10.1103/PhysRevA.77.012320).

<a id="ref-21"></a>

[21] S. Bravyi, M. Suchara, and A. Vargo, Efficient algorithms for maximum likelihood decoding in the surface code, *Phys. Rev. A* **90**, 032326 (2014). [doi:10.1103/PhysRevA.90.032326](https://doi.org/10.1103/PhysRevA.90.032326).

<a id="ref-22"></a>

[22] P. Panteleev and G. Kalachev, Asymptotically good quantum and locally testable classical LDPC codes, in *Proc. 54th Annu. ACM SIGACT Symp. Theory Comput. (STOC)* (2022), pp. 375–388. [doi:10.1145/3519935.3520017](https://doi.org/10.1145/3519935.3520017).

<a id="ref-23"></a>

[23] A. Leverrier and G. Zémor, Quantum Tanner codes, in *Proc. 63rd IEEE Annu. Symp. Found. Comput. Sci. (FOCS)* (2022), pp. 872–883. [doi:10.1109/FOCS54457.2022.00117](https://doi.org/10.1109/FOCS54457.2022.00117).

<a id="ref-24"></a>

[24] A. Leverrier and G. Zémor, Decoding quantum Tanner codes, *IEEE Trans. Inf. Theory* **69**, 5100–5115 (2023). [doi:10.1109/TIT.2023.3267945](https://doi.org/10.1109/TIT.2023.3267945).

<a id="ref-25"></a>

[25] J. P. Schmidt, A. Siegel, and A. Srinivasan, Chernoff–Hoeffding bounds for applications with limited independence, *SIAM J. Discrete Math.* **8**, 223–250 (1995). [doi:10.1137/S089548019223872X](https://doi.org/10.1137/S089548019223872X).

<a id="ref-26"></a>

[26] S. Bravyi and B. M. Terhal, A no-go theorem for a two-dimensional self-correcting quantum memory based on stabilizer codes, *New J. Phys.* **11**, 043029 (2009). [doi:10.1088/1367-2630/11/4/043029](https://doi.org/10.1088/1367-2630/11/4/043029).

<a id="ref-27"></a>

[27] I. Benjamini, O. Gurel-Gurevich, and R. Peled, On $k$-wise independent distributions and Boolean functions, [arXiv:1201.3261](https://arxiv.org/abs/1201.3261), Sec. 4.6 (2012).

<a id="ref-28"></a>

[28] R. Peled, A. Yadin, and A. Yehudayoff, The maximal probability that $k$-wise independent bits are all 1, *Random Struct. Algorithms* **38**, 502–525 (2011). [doi:10.1002/rsa.20329](https://doi.org/10.1002/rsa.20329).

<a id="ref-29"></a>

[29] D. Berend, P. A. Ernst, A. Kontorovich, and R. Kumar, Exact expressions for the maximal probability that all $k$-wise independent bits are 1, *J. Theor. Probab.* **39**, 58 (2026). [doi:10.1007/s10959-026-01487-4](https://doi.org/10.1007/s10959-026-01487-4).

<a id="ref-30"></a>

[30] I. Haviv and M. Langberg, $H$-wise independence, *Chic. J. Theor. Comput. Sci.* **2019**, 3 (2019). [doi:10.4086/CJTCS.2019.003](https://doi.org/10.4086/CJTCS.2019.003).

<a id="ref-31"></a>

[31] J.-P. Tillich and G. Zémor, Quantum LDPC codes with positive rate and minimum distance proportional to the square root of the blocklength, *IEEE Trans. Inf. Theory* **60**, 1193–1202 (2014). [doi:10.1109/TIT.2013.2292061](https://doi.org/10.1109/TIT.2013.2292061).

<a id="ref-32"></a>

[32] A. Leverrier, J.-P. Tillich, and G. Zémor, Quantum expander codes, in *Proc. 56th IEEE Annu. Symp. Found. Comput. Sci. (FOCS)* (2015), pp. 810–824. [doi:10.1109/FOCS.2015.55](https://doi.org/10.1109/FOCS.2015.55).

<a id="ref-33"></a>

[33] O. Fawzi, A. Grospellier, and A. Leverrier, Constant overhead quantum fault-tolerance with quantum expander codes, in *Proc. 59th IEEE Annu. Symp. Found. Comput. Sci. (FOCS)* (2018), pp. 743–754. [doi:10.1109/FOCS.2018.00076](https://doi.org/10.1109/FOCS.2018.00076).

<a id="ref-34"></a>

[34] D. Horsman, A. G. Fowler, S. Devitt, and R. Van Meter, Surface code quantum computing by lattice surgery, *New J. Phys.* **14**, 123011 (2012). [doi:10.1088/1367-2630/14/12/123011](https://doi.org/10.1088/1367-2630/14/12/123011).

<a id="ref-35"></a>

[35] G. R. Grimmett, A theorem about random fields, *Bull. Lond. Math. Soc.* **5**, 81–84 (1973). [doi:10.1112/blms/5.1.81](https://doi.org/10.1112/blms/5.1.81).

<a id="ref-36"></a>

[36] A. R. Klivans and R. Meka, Learning graphical models using multiplicative weights, in *Proc. 58th IEEE Annu. Symp. Found. Comput. Sci. (FOCS)* (2017), pp. 343–354. [doi:10.1109/FOCS.2017.39](https://doi.org/10.1109/FOCS.2017.39).

<a id="ref-37"></a>

[37] A. A. Kovalev and L. P. Pryadko, Fault tolerance of quantum low-density parity check codes with sublinear distance scaling, *Phys. Rev. A* **87**, 020304(R) (2013). [doi:10.1103/PhysRevA.87.020304](https://doi.org/10.1103/PhysRevA.87.020304).

<a id="ref-38"></a>

[38] M. L. Malloy, G. Tang, and R. D. Nowak, The sample complexity of search over multiple populations, *IEEE Trans. Inf. Theory* **59**, 5039–5050 (2013). [doi:10.1109/TIT.2013.2258071](https://doi.org/10.1109/TIT.2013.2258071).

<a id="ref-39"></a>

[39] J. J. Wallman and J. Emerson, Noise tailoring for scalable quantum computation via randomized compiling, *Phys. Rev. A* **94**, 052325 (2016). [doi:10.1103/PhysRevA.94.052325](https://doi.org/10.1103/PhysRevA.94.052325).

<a id="ref-40"></a>

[40] Z. Cai and S. C. Benjamin, Constructing smaller Pauli twirling sets for arbitrary error channels, *Sci. Rep.* **9**, 11281 (2019). [doi:10.1038/s41598-019-46722-7](https://doi.org/10.1038/s41598-019-46722-7).

<a id="ref-41"></a>

[41] Z. Cai, X. Xu, and S. C. Benjamin, Mitigating coherent noise using Pauli conjugation, *npj Quantum Inf.* **6**, 17 (2020). [doi:10.1038/s41534-019-0233-0](https://doi.org/10.1038/s41534-019-0233-0).

<a id="ref-42"></a>

[42] S. J. Beale and J. J. Wallman, Randomized compiling in fault-tolerant quantum computation, [arXiv:2306.13752](https://arxiv.org/abs/2306.13752) (2023).

<a id="ref-43"></a>

[43] A. Winick, J. J. Wallman, D. Dahlen, I. Hincks, E. Ospadov, and J. Emerson, Concepts and conditions for error suppression through randomized compiling, [arXiv:2212.07500](https://arxiv.org/abs/2212.07500) (2022).

<a id="ref-44"></a>

[44] M.-D. Choi, Completely positive linear maps on complex matrices, *Linear Algebra Appl.* **10**, 285–290 (1975). [doi:10.1016/0024-3795(75)90075-0](https://doi.org/10.1016/0024-3795%2875%2990075-0).

<a id="ref-45"></a>

[45] G. Chiribella, G. M. D’Ariano, and P. Perinotti, Theoretical framework for quantum networks, *Phys. Rev. A* **80**, 022339 (2009). [doi:10.1103/PhysRevA.80.022339](https://doi.org/10.1103/PhysRevA.80.022339).

<a id="ref-46"></a>

[46] F. A. Pollock, C. Rodríguez-Rosario, T. Frauenheim, M. Paternostro, and K. Modi, Non-Markovian quantum processes: Complete framework and efficient characterization, *Phys. Rev. A* **97**, 012127 (2018). [doi:10.1103/PhysRevA.97.012127](https://doi.org/10.1103/PhysRevA.97.012127).

<a id="ref-47"></a>

[47] J. F. Kam, A. Southwell, S. Gicev, M. Usman, and K. Modi, Spatiotemporal Pauli processes: Quantum combs for modeling correlated noise in quantum error correction, [arXiv:2603.05474](https://arxiv.org/abs/2603.05474) (2026).

<a id="ref-48"></a>

[48] R. Harper, S. T. Flammia, and J. J. Wallman, Efficient learning of quantum noise, *Nat. Phys.* **16**, 1184–1188 (2020). [doi:10.1038/s41567-020-0992-8](https://doi.org/10.1038/s41567-020-0992-8).

<a id="ref-49"></a>

[49] S. T. Flammia, Averaged circuit eigenvalue sampling, in *Proc. 17th Conf. Theory Quantum Comput. Commun. Cryptogr. (TQC)*, LIPIcs **232**, 4:1–4:10 (2022). [doi:10.4230/LIPIcs.TQC.2022.4](https://doi.org/10.4230/LIPIcs.TQC.2022.4).

<a id="ref-50"></a>

[50] S. T. Flammia and R. O'Donnell, Pauli error estimation via population recovery, *Quantum* **5**, 549 (2021). [doi:10.22331/q-2021-09-23-549](https://doi.org/10.22331/q-2021-09-23-549).

<a id="ref-51"></a>

[51] A. R. Calderbank and P. W. Shor, Good quantum error-correcting codes exist, *Phys. Rev. A* **54**, 1098–1105 (1996). [doi:10.1103/PhysRevA.54.1098](https://doi.org/10.1103/PhysRevA.54.1098).

<a id="ref-52"></a>

[52] A. M. Steane, Error correcting codes in quantum theory, *Phys. Rev. Lett.* **77**, 793–797 (1996). [doi:10.1103/PhysRevLett.77.793](https://doi.org/10.1103/PhysRevLett.77.793).

<a id="ref-53"></a>

[53] C. J. Clopper and E. S. Pearson, The use of confidence or fiducial limits illustrated in the case of the binomial, *Biometrika* **26**, 404–413 (1934). [doi:10.1093/biomet/26.4.404](https://doi.org/10.1093/biomet/26.4.404).

<a id="ref-54"></a>

[54] S. T. Flammia and Y.-K. Liu, Direct fidelity estimation from few Pauli measurements, *Phys. Rev. Lett.* **106**, 230501 (2011). [doi:10.1103/PhysRevLett.106.230501](https://doi.org/10.1103/PhysRevLett.106.230501).

<a id="ref-55"></a>

[55] H. F. Hofmann, Complementary classical fidelities as an efficient criterion for the evaluation of experimentally realized quantum operations, *Phys. Rev. Lett.* **94**, 160504 (2005). [doi:10.1103/PhysRevLett.94.160504](https://doi.org/10.1103/PhysRevLett.94.160504).

<a id="ref-56"></a>

[56] K. Wang *et al.*, Demonstration of low-overhead quantum error correction codes, *Nat. Phys.* **22**, 308–314 (2026). [doi:10.1038/s41567-025-03157-4](https://doi.org/10.1038/s41567-025-03157-4).

<a id="ref-57"></a>

[57] S. Bravyi, A. W. Cross, J. M. Gambetta, D. Maslov, P. Rall, and T. J. Yoder, High-threshold and low-overhead fault-tolerant quantum memory, *Nature* **627**, 778–782 (2024). [doi:10.1038/s41586-024-07107-7](https://doi.org/10.1038/s41586-024-07107-7).

<a id="ref-58"></a>

[58] S. Bravyi, *BivariateBicycleCodes*, decoder_setup.py, source code at commit fa77e3333d3ec44c79d8f914dd24c040d1da471b. [Original source](https://github.com/sbravyi/BivariateBicycleCodes/blob/fa77e3333d3ec44c79d8f914dd24c040d1da471b/decoder_setup.py).

<a id="ref-59"></a>

[59] B. Cheng, N. Guo, and F. Pan, Certifying quantum code and circuit distances at scale, [arXiv:2611.08247](https://arxiv.org/abs/2611.08247), v1, Supplementary Sec. 9.2 (2026).

<a id="ref-60"></a>

[60] M. Sipser and D. A. Spielman, Expander codes, *IEEE Trans. Inf. Theory* **42**, 1710–1722 (1996). [doi:10.1109/18.556667](https://doi.org/10.1109/18.556667).

<a id="ref-61"></a>

[61] A. W. Marcus, D. A. Spielman, and N. Srivastava, Interlacing families I: Bipartite Ramanujan graphs of all degrees, *Ann. Math.* **182**, 307–325 (2015). [doi:10.4007/annals.2015.182.1.7](https://doi.org/10.4007/annals.2015.182.1.7).

<a id="ref-62"></a>

[62] R. Peled, $k$-wise independent percolation, author’s account of joint work with I. Benjamini and O. Gurel-Gurevich. [Original source](https://www.tau.ac.il/~peledron/k_wise_percolation.html).

<a id="ref-63"></a>

[63] P. Duncan, M. Kahle, and B. Schweinhart, Homological percolation on a torus: Plaquettes and permutohedra, *Ann. Inst. Henri Poincaré Probab. Statist.* **61**, 2235–2261 (2025). [doi:10.1214/24-AIHP1476](https://doi.org/10.1214/24-AIHP1476).

<a id="ref-64"></a>

[64] W. Hoeffding, Probability inequalities for sums of bounded random variables, *J. Am. Stat. Assoc.* **58**, 13–30 (1963). [doi:10.1080/01621459.1963.10500830](https://doi.org/10.1080/01621459.1963.10500830).

<a id="ref-65"></a>

[65] R. J. Serfling, Probability inequalities for the sum in sampling without replacement, *Ann. Statist.* **2**, 39–48 (1974). [doi:10.1214/aos/1176342611](https://doi.org/10.1214/aos/1176342611).

<a id="ref-66"></a>

[66] A. Anshu, S. Arunachalam, T. Kuwahara, and M. Soleimanifar, Sample-efficient learning of interacting quantum systems, *Nat. Phys.* **17**, 931–935 (2021). [doi:10.1038/s41567-021-01232-0](https://doi.org/10.1038/s41567-021-01232-0).
