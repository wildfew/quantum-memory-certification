# Quantum memory certification with one and two local probes

Qiwei Zhang, Weijian Liu

**Subject Areas**  Quantum Information, Quantum Physics, Statistical Physics

## Abstract

A surface-code syndrome locates the ends of an error string. Yet two strings with the same ends can act differently on the stored qubit. Here we ask how much of this ambiguity survives when calibration also resolves the physical Pauli error at one or two sites per run. We allow arbitrary spatial correlations consistent with the joint distribution of the full syndrome and the selected errors under independent depolarizing noise of rate $p$. On a rotated patch of large odd distance $d$, the largest entanglement infidelity after optimal recovery scales uniformly at low noise as $\Theta(\min\{1,dp^4\})$ for one site and $\Theta(\min\{1,dp^8\})$ for two. Along a failed crossing, two nearby probes can reveal faults whose disjoint neighborhoods each require four errors under the reference law. Correlated crossings that reproduce every pair distribution attain the same scaling. At $p=d^{-1/6}$, one-site observations permit complete erasure, whereas nearby pairs certify an error of order $d^{-1/3}$. With $N$ independent calibration runs, the optimal upper confidence limit at the reference law incurs an additional term of order $d/N$ at fixed confidence, up to saturation. A second probe thus doubles the noise exponent, but resolving a hidden string of fixed probability still requires order $d$ runs.

<a id="sec-intro"></a>

## I. Introduction

A string of Pauli errors can cross a surface-code patch without violating a single stabilizer. Multiplying a correctable error by this string changes its logical action and leaves the syndrome intact [[1](#ref-1), [2](#ref-2)]. One can see the difference in a memory experiment by preparing a known logical state and checking it after recovery [[3](#ref-3), [4](#ref-4)]. Well below threshold, however, it may take many repetitions to observe even one logical failure. Physical faults remain frequent. How much can we learn by measuring a few of them directly?

A prediction of logical performance usually starts with a physical noise law. Statistical mechanics relates decoding to the competition between logical classes under that law [[2](#ref-2), [5](#ref-5)]. Bounds on microscopic interactions or on fluctuations in a latent field can control correlations without specifying the entire distribution [[6](#ref-6), [7](#ref-7)]. In a superconducting array, a single energy deposition can affect many qubits [[8](#ref-8), [9](#ref-9)]. The extent to which measured statistics themselves constrain collective faults is therefore a separate question.

One route is to infer a channel from syndromes. Identifiability depends on which Pauli mechanisms can occur together and on the symmetries of their syndrome signatures [[10](#ref-10), [11](#ref-11), [12](#ref-12), [13](#ref-13), [14](#ref-14)]. With coherence across time, even nearly correctable processes can have identical syndrome statistics and require different recoveries [[15](#ref-15)]. Another route uses detector correlations to set decoder weights, estimate logical error rates or extend a detector error model [[16](#ref-16), [17](#ref-17), [18](#ref-18), [19](#ref-19)]. Fitting the syndrome distribution and minimizing decoding error can favor different models [[18](#ref-18)]. Additional randomized verification circuits can also bound the output error of an encoded computation [[20](#ref-20)].

We study a calibration experiment in which the complete syndrome and the Pauli letters on a few chosen sites are read in the same run. The distinction between a joint measurement and two separate surveys matters. Given a syndrome, one can ask whether a fault occurred far from every violated check. A list of sitewise error frequencies alone cannot answer that question.

*If every such joint distribution agrees with independent noise, how much logical information could a correlated Pauli channel still erase?*

Here we answer this question for one and two sites on the rotated surface code. We give the recovery the true channel law and the syndrome of the stored block. The largest remaining block entanglement infidelity, $J_j$ for $j$ probes, measures the ambiguity allowed by calibration even with this knowledge. At low fault rate $p$, a bulk fault far from violated checks needs at least three companions under the independent reference. A second probe can test for a second group nearby, far enough away that the two groups cannot share a fault. Under independent noise the probability cost changes from order $p^4$ to order $p^8$. Counting where these groups can occur along a failed crossing leaves one power of the distance $d$ in both bounds (Fig. [1](#fig-overview)).

The converse requires a noise law that hides a crossing from every pair, including two sites on the same plaquette. We construct one by randomizing the stabilizers along a crossing and correcting the residual pair correlations. For $p=x d^{-\beta}$ with fixed $x>0$ and $1/8<\beta<1/4$, one-site calibration allows complete erasure for all sufficiently large odd $d$, while nearby pairs guarantee vanishing error. We also determine how many independent runs resolve this difference. At fixed confidence, a randomly placed logical string costs order $d/N$ in an upper limit based on $N$ runs, even if the locations of the probes are chosen adaptively.

An [earlier preprint](https://github.com/wildfew/quantum-memory-certification/tree/v1.0.0) and its [v1.0.1 revision](https://github.com/wildfew/quantum-memory-certification/tree/v1.0.1) established the probe-order law for linear-distance quantum low-density parity-check (LDPC) codes, complete loss at fixed noise on patches and tori, and several fixed-distance powers of $p$. The uniform bounds in Theorem [1](#thm-dilute) and the finite-sample law in Corollary [1](#cor-patch) allow distance, noise and sample size to vary together. Theorem [2](#thm-loss) raises the patch exponent on $\log d/\log\log d$ from $1/\log_2(36)$ to $1/\log_2 6$ in the sufficient condition for complete erasure. We also examine what remains measurable without physical probes using six Willow records [[4](#ref-4), [21](#ref-21)]. These records contain detector bits and logical labels, which answer different questions (Table [1](#tab-results)).

<a id="fig-overview"></a>

![A joint probe, a weight tail, a logical crossing, the two noise scales and the cost of sampling.](figures/overview.png)

**Figure 1. What a second probe resolves.** (a) Each calibration run returns the full syndrome and the letters at the circled sites. (b) In a linear-distance LDPC code, minimum-weight recovery can fail only in the shaded weight tail. Pair measurements fix the variance of the fault fraction $W/n$ and give order $1/n$ risk at fixed low noise. The density is schematic. (c) On a rotated patch, stabilizer deformations within a band (light blue) can conceal a logical string (dark blue) from every pair at fixed positive noise and large distance. (d) For $p=x d^{-\beta}$ with small fixed $x>0$, orange marks complete erasure and blue marks vanishing infidelity as $d$ grows. Open circles denote order-one risk at the crossover powers. (e) At $p=d^{-1/6}$, the sample size $N$ sets a second crossover for pairs. The blue curve gives the order of the optimal confidence limit at the reference law on a logarithmic vertical scale. As $N=d^\nu$ increases it passes from order one through $d/N$ to $d^{-1/3}$ (Corollary [1](#cor-patch)).

<a id="tab-results"></a>

**Table 1. Observations and logical guarantees.** The first two rows use the full syndrome jointly with the indicated physical letters. All spatial correlations compatible with the measurements are allowed. In the LDPC row $r=\lfloor k/2\rfloor$ and $0<p<\delta/2+\epsilon$ is fixed. The final two rows concern one logical basis.

| Setting | Information or assumption | Consequence |
|---|---|---|
| Rotated patch, Sec. [III](#sec-main) | One or two sites, low $p$, large odd $d$ | $J_j=\Theta(\min\{1,dp^{4j}\})$. At fixed confidence the finite-sample term is of order $d/N$ before saturation. |
| LDPC, Sec. [IV](#sec-order) | $d\ge\delta n$, bounded check weight and incidence | $J_k=\Theta(n^{-r})$ for fixed $k$. For growing $k<d$, Eq. [(9)](#eq-order) retains $(k/n)^r$ and both exponential factors. |
| Syndrome learning [[12](#ref-12), [13](#ref-13)] | Structured Pauli mechanisms with support and identifiability conditions | Syndrome statistics determine the logical channel within the identifiable model. |
| Detector inference, Sec. [V](#sec-st) | Fault dictionary, low conditional rates and a bound on interactions | Endpoint parities tighten local caps. All 114 Willow cycle bounds reach $1/2$. |
| Labeled validation, Sec. [V D](#sec-v-d) | Fixed predictions and independent shots | One-sided limits on mean decoder error for the evaluated preparations. |

Section [II](#sec-model) defines the calibration experiment and the recovery problem. Section [III](#sec-main) derives the patch bounds, extends the construction to growing probe orders and higher-dimensional tori, and gives finite-distance and finite-sample tests. Section [IV](#sec-order) explains how linear distance changes the answer, then treats disjoint blocks, hypergraph products, other code geometries and sequential sampling. Section [V](#sec-st) derives conditional bounds for interacting faults and compares them with labeled Willow data. Section [VI](#sec-discussion) discusses experimental tests and open questions. Appendices [A](#sec-app-a)–[I](#sec-app-i) give proofs and evaluation protocols, indexed in Table [A1](#tab-index).

<a id="sec-model"></a>

## II. Calibration framework and operational risk

<a id="sec-ii-a"></a>

### A. Joint syndrome-and-probe observations

Consider an $[[n,\ell,d]]$ stabilizer code with $n$ physical qubits, $\ell\ge1$ logical qubits and distance $d$. In one storage interval an input-independent random Pauli word $E$ acts on the data. Its law $P$ may correlate all sites. We ignore global phases. The syndrome $S(E)$ records which stabilizer generators anticommute with $E$. Choose a Pauli representative for each syndrome. After removing it, the error acts as one of $4^\ell$ logical Paulis, labeled by $\lambda(E)$. A different representative permutes the labels within that syndrome [[22](#ref-22)].

As our calibration benchmark, we take a full-support product law $Q=q^{\otimes n}$ representing independent local noise. Unless stated otherwise, $q=(1-p,p/3,p/3,p/3)$ denotes single-qubit depolarizing noise in the order $(I,X,Y,Z)$. For general full-support $q$, we write $p=1-q(I)$ for the physical fault rate and $q_*=\min_{\tau\in\{I,X,Y,Z\}}q(\tau)$ for the least letter probability. Let $[n]=\{1,\ldots,n\}$, and for any subset $K\subseteq[n]$ let $E|_K$ denote the vector of Pauli letters on sites in $K$ (including identities). An unknown correlated error law $P$ belongs to the order-$k$ compatible set $\mathcal J_k(Q)$ if

<a id="eq-joint"></a>

$$
\mathcal L_P\!\left(S(E),E|_K\right)=\mathcal L_Q\!\left(S(E),E|_K\right)
\qquad\text{for every }K\subseteq[n]\text{ with }|K|\le k,
\tag{1}
$$

where $\mathcal L_P(\cdot)$ denotes the probability distribution under $P$.

This equality concerns population distributions. For each syndrome it fixes the conditional law of the queried letters. Measuring the syndrome and the letters on separate runs need not fix that conditional law. Adaptive selection adds no information at this order. With the auditor's random choices fixed, each leaf of a decision tree specifies a syndrome and the letters on at most $k$ sites.

For a physical realization, prepare $n$ Bell pairs and expose one half of each to the same error process as the memory. With the reference halves listed first, measuring $G^{\mathsf T}\otimes G$ for each generator $G$ gives its syndrome bit. These observables are diagonal in the product Bell basis, so they commute with the Bell readouts that resolve $E|_K$. We assume trusted, ideal calibration readout and the same input-independent Pauli law on calibration and encoded runs. Pauli-frame randomization can help realize this description under suitable circuit conditions [[23](#ref-23), [24](#ref-24)]. During storage the recovery has access only to the syndrome. Section [V](#sec-st) treats the different observation available in a running syndrome-extraction circuit.

<a id="sec-ii-b"></a>

### B. Worst-case entanglement infidelity and notation

Entangle the logical block maximally with a noiseless reference. Let $e_*(P)$ be the least entanglement infidelity over completely positive trace-preserving recoveries of the damaged block [[25](#ref-25)]. For each law the recovery can choose the most probable logical class at every syndrome [[26](#ref-26), [27](#ref-27)]. The two risks we use are

<a id="eq-bayes"></a>

$$
e_*(P)=1-\sum_s\max_\lambda P(S=s,\lambda),
\qquad
J_k=\max_{P\in\mathcal J_k(Q)} e_*(P).
\tag{2}
$$

Here $P(S=s,\lambda)$ is a joint mass. To see optimality, first resolve the orthogonal syndrome sectors. Within a sector the $4^\ell$ corrected logical Paulis give an orthonormal Bell basis. For any recovery on that sector the entanglement fidelities for these inputs sum to one, by completeness of the basis and trace preservation. Their weighted average cannot exceed the largest class probability, attained by inverting that class. Equation [(2)](#eq-bayes) thus optimizes the recovery separately for every $P$. A uniform logical class conditional on each syndrome erases the block and gives $1-4^{-\ell}$. For a single qubit the ceiling is $3/4$. Guessing one classical logical bit instead incurs error $1/2$.

In an LDPC family each generator acts on at most $w$ sites and each site belongs to at most $g$ generators, with $w,g$ independent of $n$. Logarithms are natural unless the base is shown or entropy is in bits. Table [2](#tab-notation) collects the notation. Appendix [A](#sec-app-a) gives the stabilizer decomposition used in the converse bounds.

<a id="tab-notation"></a>

**Table 2. Notation used throughout the article.**

| Symbols | Meaning |
|---|---|
| $n,\ell,d$ | Physical block length, number of logical qubits, and minimum code distance |
| $w,g,\Delta_0$ | Generator weight bound, incidence bound per site and degree bound for sites joined by a check |
| $E,P,Q,p,q_*$ | Physical Pauli word, unknown correlated law, product reference $q^{\otimes n}$, fault rate $1-q(I)$, and min letter mass |
| $S,\lambda$ | Full stabilizer syndrome and logical Pauli class relative to a fixed syndrome representative |
| $k,\mathcal J_k(Q)$ | Number of probed sites per execution and set of laws matching Eq. [(1)](#eq-joint) |
| $e_*(P),J_k,J_k^{\rm marg}$ | Optimal infidelity for $P$, its maximum under joint calibration and its maximum with only physical marginals fixed |
| $N,\alpha,R_j$ | Number of independent runs, noncoverage probability and optimal upper confidence limit at the reference, measured by its $(1-\alpha)$-quantile |
| $W,c(S)$ | Total physical error weight and minimum correction weight at syndrome $S$ |
| $\mathcal{Z},V_A,\Delta_{\rm int},\Lambda_{\rm int}$ | Gibbs partition function, potential on $A$, noise-graph degree bound and bound on the summed interaction oscillations at a site |
| $F,\mathbf{D},H,L_{\rm log}$ | Spacetime mechanism vector, detector outcome vector $\mathbf{D}=HF$, detector map, and logical flip map |
| $\Lambda_{\rm st},\Gamma,\Delta_{\rm c},d_{\rm circ}$ | Spacetime interaction bound, conditional odds-ratio factor $e^{2\Lambda_{\rm st}}$, mechanism-graph degree, and circuit distance |
| $\xi,T_C,U_{\rm cyc}$ | Prior rate scale factor on Willow, exact cycle half-weight tail probability, and exponential cycle-sum upper bound |

<a id="sec-main"></a>

## III. Logical crossings and local probes

<a id="sec-iii-a"></a>

### A. One- and two-probe scaling on the rotated patch

Place one physical qubit at each site of a $d\times d$ square grid with odd distance $d$. The rotated surface code has alternating $X$ and $Z$ plaquette checks of weight four in the interior and weight-two boundary checks along the appropriate edges [[28](#ref-28)]. A vertical $X$ string and a horizontal $Z$ string form the two logical Pauli generators. In either error sector ($X$ or $Z$), we define the sector graph by joining two qubits whenever they share a detecting check. Edges that meet only at a boundary terminal are not adjacent, and inter-probe distances refer to this graph.

An error occupying an entire logical string leaves the syndrome unchanged. Physical marginals at fixed distance allow such a fault at order $p^k$ for $k\le(d+1)/2$. Joint calibration with the syndrome gives an additional test. A fault far from violated checks needs at least four nearby faults under the reference law. Two probes in separated neighborhoods can test for two such groups. The resulting bounds use ideal readout and exact agreement of the joint calibration distributions in Eq. [(1)](#eq-joint). Recovery in the memory experiment sees only the syndrome.

<a id="thm-dilute"></a>

**Theorem 1 (One- and two-site calibration on the rotated patch).** There exist absolute constants $p_0,c,C>0$ such that, for all sufficiently large odd distances $d$ and all depolarizing rates $0<p\le p_0$, the worst-case compatible infidelities satisfy

<a id="eq-patchrates"></a>

$$
J_1=\Theta\!\left(\min\{1,dp^4\}\right),\qquad
J_2=\Theta\!\left(\min\{1,dp^8\}\right).
\tag{3}
$$

The implicit constants are uniform in $d$ and $p$. For $j\in\{1,2\}$, the construction attains complete logical erasure, $J_j=3/4$, whenever $dp^{4j}$ exceeds a sufficient absolute constant. Furthermore, for every $1\le k\le cd$,

<a id="eq-patch-menu"></a>

$$
J_k\le d\,(Cp^4)^k.
\tag{4}
$$

One fixed syndrome decoder achieves Eq. [(4)](#eq-patch-menu) uniformly over all compatible laws, and calibrating at most $d^2 C^k$ probe sets of diameter $O(k)$ in the sector graphs suffices. Conversely, for $j\in\{1,2\}$ the lower bounds in Eq. [(3)](#eq-patchrates) hold even when all subsets of up to $j$ sites are calibrated jointly with the syndrome.

The scaling in Eq. [(3)](#eq-patchrates) extends to every odd $d\ge45$ after adjusting its absolute constants. Appendix [B.11](#sec-app-b-11) gives a separate finite calculation at $d=3$, with exact values of $J_2$ at three specified noise rates.

**Upper bound.** The decoder charges an edge in the bulk only if it is clean, meaning that no site within three steps in its sector graph touches a violated detecting check. Under $Q$, a clean faulty edge must belong to a connected group of at least four faults. A smaller group could neither reach a boundary terminal nor close an interior loop. On failure the residual contains a terminal-to-terminal path. Excluding a rare event determined by the syndrome, a positive fraction of that path is clean. Toggling the path in the correction leaves the syndrome unchanged, so the minimum-cost decoder forces at least half of its clean edges to be actual faults. Appendix [B.8](#sec-app-b-8) finds order $d/k$ short path segments on each such failure, each with $k$ clean faults in disjoint radius-three balls. The sum over all candidate segments and probe positions has expectation at most $d^2(C_1p^4)^k$, because each term depends only on the syndrome and the selected letters and thus has its reference expectation. Dividing by the number of witnesses on a failure yields Eq. [(4)](#eq-patch-menu) after absorbing the factor of $k$ into the constant to the power $k$. Appendix [B.5](#sec-app-b-5) gives the underlying four-fault argument.

**Matching lower bounds.** For one probe, local signed reweighting of stabilizer shifts hides a logical string along a randomly selected interior row or column with probability of order $\min\{1,dp^4\}$ (Appendix [B.5](#sec-app-b-5)). For two probes, use disjoint plaquette checks as tiles and activate them with pairwise independent flags of rate $a\propto p^4$. Appendix [B.9](#sec-app-b-9) constructs a top-to-bottom crossing of active tiles with probability of order $\min\{1,da^2\}$. A fair coin inserts a logical string along such a crossing. The fair stabilizer coin on each active tile hides the shift from a single site or a pair on different tiles. A pair within one tile can register a parity change because the two stabilizer flips cancel. The change requires the tile and at least one neighbor to be active, an event of probability $O(a^2)$. Appendix [B.10](#sec-app-b-10) cancels this discrepancy using a signed correction with negative Pauli atoms of weight at most eight. The positive atoms can have weight ten. Only the negative atoms enter the positivity estimate. All shifts have zero syndrome, so the cancellation also holds when a probe character is multiplied by any syndrome character. The independent constructions in the two Pauli sectors therefore match the full joint distribution, including pair queries that test both axes.

**Separation window.** For fixed $x>0$ and $p=x d^{-\beta}$, at $\beta=1/4$ the one-probe risk stays bounded away from zero while $J_2=\Theta_x(d^{-1})$. For $1/8<\beta<1/4$, single-site calibration permits $J_1=3/4$ for all sufficiently large $d$, while the nearby pair menu certifies $J_2=\Theta_x(d^{1-8\beta})\to0$. In particular, at $p=d^{-1/6}$ the pair risk is of order $d^{-1/3}$ (Fig. [1](#fig-overview)(d)). The risk $J_k$ is nondecreasing in $p$ up to $3/4$. An independent depolarizing layer convolves a compatible law and its reference in the same way on every observed syndrome and letter tuple. Composing that extra layer with any recovery also defines a valid recovery for the less noisy channel.

<a id="sec-iii-b"></a>

### B. Hidden logical operators at fixed noise

For any fixed depolarizing rate $0<p\le3/4$, Theorem [1](#thm-dilute) and monotonicity imply $J_1=J_2=3/4$ at sufficiently large distance. A band of active checks can also hide a logical operator from a growing number of jointly calibrated probes. The construction below applies to any fixed full-support one-site law and extends from planar strings to higher-dimensional logical cycles.

To formulate the general topological case, consider a $D$-dimensional cubical torus $(\mathbb Z/L\mathbb Z)^D$ with physical qubits on $u$-cells ($1\le u<D$). The $Z$ checks are boundaries of $(u+1)$-cells and the $X$ checks are coboundaries of $(u-1)$-cells over $\mathbb F_2$ [[2](#ref-2)]. Primal $u$-cycles represent logical $Z$ operators modulo boundaries, while dual $(D-u)$-cycles represent logical $X$ operators modulo dual boundaries. This code encodes $\ell=\binom Du$ logical qubits. Write $r_*=\max(u,D-u)$ and $A_r=\log_2[2(1+2r)]$.

<a id="thm-loss"></a>

**Theorem 2 (Complete logical loss at fixed noise).**

**(a) Rotated surface code.** For every full-support one-site law $q$, there exists $c_q>0$ such that, for all sufficiently large odd $d$, the $n=d^2$ rotated patch satisfies

<a id="eq-sat"></a>

$$
1\le k\le c_q\left(\frac{\log d}{\log\log d}\right)^{1/\log_2 6}
\quad\Longrightarrow\quad J_k=\frac34.
\tag{5}
$$

<a id="thm-toric"></a>

**(b) Cubical tori.** Fix integers $D\ge2$ and $1\le u<D$, and a full-support one-site law $q$. There exists a constant $c_{D,u,q}>0$ such that every cubical torus of sufficiently large side length $L$ satisfies

<a id="eq-toric-order"></a>

$$
1\le k\le c_{D,u,q}
\left(\frac{\log L}{\log\log L}\right)^{1/A_{r_*}}
\quad\Longrightarrow\quad J_k=1-4^{-\ell}.
\tag{6}
$$

In both parts, for every probe order in the stated range, the maximum is attained by a compatible law under which the logical Pauli class is uniform conditional on the syndrome and on any adaptive transcript of at most $k$ letters. Even handing the calibration transcript to the decoder leaves the output decoupled from the stored state.

In particular, the three-dimensional edge code ($\ell=3$) attains $63/64$ infidelity, and the four-dimensional plaquette code ($\ell=6$), whose logical sectors both have membrane representatives, attains $4095/4096$.

**Separating surfaces with limited independence.** In a slab of thickness $W$, Appendix [C](#sec-app-c) builds a random field of flags with exact limited-order product marginals and an open separator in every realization. Each induction step raises the order from $t$ to $2t+1$. The remaining moment discrepancies at that order lie in bounded windows and can be canceled using disjoint windows of one color at a time. Keeping the joint laws of shared slots in the budget controls the next step's slab thickness. On the plane the separator supplies a transverse open crossing. On the torus it supplies a boundary chain homologous to a coordinate logical cycle. Appendix [D](#sec-app-d) activates checks around each logical basis representative. Local cleaning then lets the construction absorb any query's restriction of a logical shift into fair stabilizer flips (Fig. [2](#fig-geometry)).

<a id="fig-geometry"></a>

![A crossing path, a separating surface and a stabilizer deformation.](figures/geometry.png)

**Figure 2. Logical operators hidden inside active stabilizer bands.** (a) A planar crossing path (dark blue) and its neighborhood (light blue) define a band of active plaquette checks on a surface-code patch. (b) In higher dimensions, a separating surface plays the analogous role for a logical membrane. (c) Multiplying the logical support (blue dots) by an outlined active plaquette stabilizer moves the support off the probed site (orange ring). Fair stabilizer coins render the two restrictions indistinguishable, with each query selecting a deformation that avoids it.

<a id="sec-connected"></a>

### C. Logarithmic probe sufficiency

At fixed full-support noise, a probe order in the erasure range of Theorem [2](#thm-loss) cannot certify vanishing error. A complementary upper bound follows by partitioning a failed logical residual into connected pieces. For any stabilizer code with check-adjacency degree bound $\Delta_0\ge2$, let $1\le k\le d$ with $s_{\min}=\lfloor k/(\Delta_0+1)\rfloor\ge1$. For a reference law of total one-site fault rate $0<p<1/2$, minimum-weight decoding achieves

<a id="eq-connected"></a>

$$
J_k\le \frac{nk}{d}\sum_{s=s_{\min}}^{k}\Delta_0^{2(s-1)}
\bigl[2\sqrt{p(1-p)}\bigr]^s.
\tag{7}
$$

A failed minimum-weight correction leaves a connected logical component of at least $d$ sites, at least half of which are actual faults. Partitioning a spanning tree into connected pieces of sizes between $s_{\min}$ and $k$ puts each piece within the calibrated order. The likelihood scores of those pieces have product at least one on failure, so their sum is at least $d/k$. The reference expectations of these scores and a connected-set count give Eq. [(7)](#eq-connected) (Appendix [B.2](#sec-app-b-2)).

When $2\Delta_0^2\sqrt{p(1-p)}<1$ and $d$ grows polynomially in $n$, Eq. [(7)](#eq-connected) gives vanishing block infidelity with $k=\lceil C\log n\rceil$ for sufficiently large $C$. Under the same conditions, independent noise permits $k=d$ in this bound and gives exponential suppression in $d$. On the rotated patch, counting oriented paths gives the sufficient depolarizing interval $p<(3/4)(1-\sqrt{8/9})\simeq0.0429$ for ideal syndrome readout. Appendix [B.1](#sec-app-b-1) gives a corresponding spacetime bound for repeated noisy readout. At fixed depolarizing noise in the ideal-readout interval, Theorem [2(a)](#thm-loss) allows complete erasure up to order $c_q(\log d/\log\log d)^{1/\log_2 6}$, whereas $O(\log d)$ suffices for vanishing error. The minimum sufficient order between these scales remains open. The connected-piece bound gives the same logarithmic sufficiency for fixed-dimensional cubical tori when their degree bound and the noise rate satisfy the condition above.

<a id="sec-finite"></a>

### D. Finite patches and the order of limits

At fixed odd $d$, the low-noise powers of $p$ can depend on distance. In particular, $J_2=\Theta_d(p^{(d+1)/2})$ at $d=5,7,9$ (Appendix [B.3](#sec-app-b-3)). At $d=3$, Appendix [B.11](#sec-app-b-11) evaluates $J_2$ exactly at $p=3/20,3/10,3/7$. Equation [(3)](#eq-patchrates) instead gives bounds uniform in $d$ and $p$ for sufficiently large odd $d$. Its complete-erasure condition gives a sufficient scale from the construction. For example, at $p=0.003$ the explicit guarantee in Appendix [B.10](#sec-app-b-10) requires a distance above $10^{51}$.

Finite-parameter certificates quantify what the syndrome adds. Let $J_k^{\rm marg}$ be the worst-case infidelity when calibration fixes only the physical marginals through order $k$. The decoder uses the syndrome in both problems, so $e_*(Q)\le J_k\le J_k^{\rm marg}$. At $d=13$ and $p=10^{-4}$, selecting two rows using the syndrome certifies $J_2\le1.854\times10^{-13}$, while a law matching physical pair marginals gives $J_2^{\rm marg}\ge1.43\times10^{-7}$ (Appendix [B.3](#sec-app-b-3)). At $d=61$ and $p=0.003$, the row-moment bound hits the $3/4$ ceiling. A count using disjoint residual cycles and terminal paths gives $4.34\times10^{-28}<J_2<6.36\times10^{-5}$ when combined with the explicit two-column lower bound (Appendices [B.6](#sec-app-b-6) and [B.10](#sec-app-b-10)). Figure [3](#fig-finite) compares the finite bounds with guarantees that use a local Gibbs interaction cap $\Lambda_{\rm int}$ (Sec. [V A](#sec-gibbs)).

<a id="fig-finite"></a>

![Finite-distance upper and lower bounds on the rotated patch.](figures/finite.png)

**Figure 3. Finite-patch certificates for one storage interval with ideal syndrome readout.** (a) Base-ten logarithm of the row-moment upper bound on $J_2$, using the syndrome to select two rows of low correction weight. The white contour marks the $3/4$ cap. (b) The tighter of the row bound and a bound counting cycles and paths across separated rows. (c) Finite bounds at $p=0.003$. The solid blue curve is the smaller of the two upper bounds on $J_2$. The purple dashed curve lower-bounds the reference risk $e_*(Q)$ using pairs of error words that differ by a logical string. The red curve lower-bounds $J_2$ using a correlated law compatible with joint pair calibration. At $d=61$ these certificates give $4.34\times10^{-28}<J_2<6.36\times10^{-5}$. (d) At the same block size $n=d^2$, the orange dashed curve is the LDPC variance bound for relative distance $\delta\ge0.1$. The green dash-dotted and purple dotted curves are rotated-patch single-site bounds with Gibbs interaction caps $\Lambda_{\rm int}\le0.25$ and $0.75$, respectively (Sec. [V A](#sec-gibbs)).

<a id="sec-patch-audit"></a>

### E. Finite-sample cost of probing a crossing

Suppose we have $N$ independent runs of the same unknown Pauli law $P$. On each run we see the syndrome and may read at most $j$ letters. We seek an upper confidence limit $U$ on $e_*(P)$ with coverage at least $1-\alpha$ for **every** $P$. At the reference $Q$, how small can we make this limit? Write $R_j(N,\alpha;Q)$ for the infimum, over such procedures, of the $(1-\alpha)$-quantile of $U$ under $Q$. Queries may depend on the syndrome, previous runs and letters already read. The observations include no logical label.

<a id="cor-patch"></a>

**Corollary 1 (Finite-sample certification on the rotated patch).** For sufficiently large odd $d$, sufficiently small $p>0$, $j=1,2$, $N\ge1$ and $0<\alpha\le1/4$, uniformly in these parameters,

$$
R_j(N,\alpha;Q)=\Theta\!\left(\min\!\left\{1,\;dp^{4j}+\frac{d\log(1/\alpha)}{N}\right\}\right).
$$

The first term measures the ambiguity that survives unlimited data. The second comes from the chance of missing a logical string. A logical string on a uniformly chosen column crosses every horizontal row but hits a specified site with probability only $1/d$. Conversely, unless the syndrome itself signals an unusually dense region of faults, a failed correction leaves at least a constant times $d$ local witnesses among $O(d^2)$ possible locations. Sampling one witness per run suffices, even with a fixed menu of nearby pairs (Appendix [B.12](#sec-app-b-12)).

At $p=d^{-1/6}$ and fixed confidence, a single probe permits complete erasure even with unlimited data. For pairs the optimal confidence limit at $Q$ vanishes precisely when $N/d\to\infty$. Reaching the population scale $d^{-1/3}$ takes order $d^{4/3}$ runs. With fewer runs the statistical term can mask the gain from a second probe.

<a id="sec-order"></a>

## IV. When logical failure requires an extensive fluctuation

<a id="sec-iv-a"></a>

### A. Optimal certification order in linear-distance LDPC codes

At fixed noise the length of a logical string on a square patch is only $\sqrt n$. A fluctuation of that size can be hidden among the faults of a much larger block. Now take a quantum LDPC family with $d\ge\delta n$ for fixed $\delta>0$, as in asymptotically good quantum Tanner codes [[29](#ref-29), [30](#ref-30), [31](#ref-31)].

If minimum-weight recovery fails, both the actual error and its correction have weight at most the fault count $W$, yet their product has weight at least $d$. Failure therefore requires $W/n\ge\delta/2$. For $p<\delta/2$ this lies a constant distance above the mean. Pair measurements fix $\operatorname{Var}(W/n)=p(1-p)/n$, so Chebyshev's inequality gives

<a id="eq-cheby"></a>

$$
J_2\le\frac{p(1-p)}{n(\delta/2-p)^2}.
\tag{8}
$$

The variance bound in Eq. [(8)](#eq-cheby) uses no syndrome information. Could the syndrome exclude the heavy words responsible for this tail? To answer that question we must place competing logical classes at the *same* syndrome while preserving all queried distributions. Lemma [1](#lem-scopes) does so by correlating stabilizer activations. In the other direction, stabilizer degeneracy extends the upper bound past $p=\delta/2$.

<a id="thm-order"></a>

**Theorem 3 (Certification order for linear-distance LDPC codes).** Let $d\ge\delta n$ in a quantum LDPC family with fixed $\delta>0$, generator weight bound $w$ and site incidence bound $g$. For a depolarizing product reference there exists $\epsilon>0$ such that, for each fixed $0<p<\delta/2+\epsilon$ and uniformly over $1\le k<d$,

<a id="eq-order"></a>

$$
e^{-Ck}\left(\frac{k}{n}\right)^{\lfloor k/2\rfloor}
\ \le\ J_k\ \le\
\min\!\left\{1,\;e^{Ck}\left(\frac{k}{n}\right)^{\lfloor k/2\rfloor}\right\},
\tag{9}
$$

where the constant $C$ depends only on $p,\delta,w,g$.

At fixed $k$, putting $r=\lfloor k/2\rfloor$ gives $J_k=\Theta(n^{-r})$. Only even increments in probe order improve the power of $n$. For $2\le k=o(n)$, Eq. [(9)](#eq-order) gives $\log J_k=-r\log(n/k)+O(k)$. The $k^r$ factor matters already at $k\asymp\sqrt n$. Exponential suppression in $n$ requires a linear probe order. A sufficiently small linear even moment proves sufficiency (Appendix [A.1](#sec-packing-leader)).

**Weight saved by stabilizers.** Write $c(s)$ for the weight of a lightest correction. Failure implies $W+c(S)\ge d$. Put $\mu_n=\mathbb E_Q c(S)/n$ and $\gamma_n=d/n-p-\mu_n$. For $r=\lfloor k/2\rfloor$, each term in the $2r$th power of the centered sum below involves at most $2r$ sites and a function of the syndrome. Its expectation therefore transfers to $Q$, where bounded differences controls the tail. For $r\ge1$ and $\gamma_n>0$ this moment argument [[32](#ref-32)] gives

<a id="eq-leader"></a>

$$
J_k\le
\frac{\mathbb E_Q\!\left[(W/n-p+c(S)/n-\mu_n)^{2r}\right]}{\gamma_n^{2r}}
\le 2\,r!\left(\frac{2}{n\gamma_n^2}\right)^r.
\tag{10}
$$

Whenever a stabilizer generator matches more error letters than identities on its support, multiplying by that generator strictly lowers the weight without altering the syndrome. Greedily packing a positive density $\rho=1/[w(1+w(g-1))]$ of disjoint generator supports creates a strictly positive weight saving throughout $0<p<\delta/2+\epsilon$ with $\epsilon=\rho(\delta/6)^w/2$, proving the upper bound in Eq. [(9)](#eq-order) and exponential suppression for $Q$ across the extended interval (Appendix [A.1](#sec-packing-leader)).

<a id="sec-iv-b"></a>

### B. Matched lower bound via simultaneous activation

To match Eq. [(10)](#eq-leader), we decompose the product reference law $Q$ into a syndrome-carrying background plus randomly activated stabilizer flips. In additive Pauli notation (modulo phases), Appendix [A](#sec-app-a) constructs an exact factorization

<a id="eq-decomp-main"></a>

$$
E_0=B+\sum_{j=1}^m A_j C_j G_j,
\tag{11}
$$

where $G_j$ are stabilizer generators, $A_j$ are Bernoulli$(a)$ flags with $a>0$, and $C_j$ are fair bits. All flags, coins and the background $B$ are independent. The syndrome is $S(B)$ for every realization. Site $i$ sees only the generators on its incidence list. We can therefore correlate the flags without changing Eq. [(1)](#eq-joint), provided their product law is preserved on each union of at most $k$ lists.

When all flags are one, the sum is uniform on the stabilizer group. For $|K|<d$, the cleaning lemma [[33](#ref-33)] gives a stabilizer agreeing with any chosen logical Pauli on $K$. A uniform logical shift on this branch then erases the block while preserving the observation. Requiring independence on arbitrary sets of $gk$ generators would make the branch too rare. The relevant constraint counts lists, even when they overlap. This connects limited independence in percolation [[34](#ref-34)], extremal all-one probabilities [[35](#ref-35), [36](#ref-36)] and independence on prescribed hyperedges [[37](#ref-37)].

<a id="lem-scopes"></a>

**Lemma 1 (Simultaneous activation).** Let $m\ge1$ binary variables be covered by lists of size at most $g$, with each variable appearing in at most $w$ lists, and fix $0<a<1$. For every $1\le k\le m$, there exists a joint distribution matching independent Bernoulli$(a)$ bits on every union of at most $k$ lists such that

<a id="eq-activation"></a>

$$
\Pr(\text{all }m\text{ bits are one})
\ \ge\ e^{-Ck}\left(\frac{k}{m}\right)^{\lfloor k/2\rfloor}.
\tag{12}
$$

For $k>m$, the product law itself gives $a^m$. The constant $C$ depends only on $a,g,w$.

In the dual moment problem, counting connected components of permitted monomials yields the exponent $\lfloor k/2\rfloor$, while a positive polymer perturbation supporting both signs of a real parameter avoids losing half a power at odd $k$ (Appendix [E](#sec-app-e)). Applying Lemma [1](#lem-scopes) to the $m\le gn$ generators proves the lower bound in Eq. [(9)](#eq-order), even for a decoder given up to $k$ adaptively queried letters on the damaged block.

<a id="sec-iv-c"></a>

### C. Direct sums of disjoint blocks

Code distance alone does not determine how many independent logical supports can fail. A direct sum of disjoint linear-distance blocks makes the trade-off between block count and probe order explicit.

<a id="corollary-2"></a>

**Corollary 2 (Direct sums).** Consider a tensor product of stabilizer codes on disjoint qubit sets of sizes $n_i$, with uniformly bounded LDPC parameters, relative distances $d_i\ge\delta n_i$, $\ell_i\ge1$, and $\min_i n_i\to\infty$. Fix a probe order $k$, set $r=\lfloor k/2\rfloor$, and take a sufficiently small fixed depolarizing rate $p>0$. Even allowing arbitrary inter-block correlations,

<a id="eq-blocks"></a>

$$
J_k=\Theta\!\left(\min\left\{1,\;\sum_i n_i^{-r}\right\}\right).
\tag{13}
$$

Separate minimum-weight decoders and a union bound give the upper bound, while independent block laws attaining Theorem [3](#thm-order) preserve Eq. [(1)](#eq-joint) across blocks and factor the optimal success probability in Eq. [(2)](#eq-bayes) to at most $\prod_i(1-c n_i^{-r})\le\exp(-c\sum_i n_i^{-r})$. For $B$ identical blocks of length $n_0\asymp n^\alpha$ ($B n_0=n$, $0<\alpha\le1$), block risk vanishes precisely when $\alpha(1+r)>1$, requiring minimum probe order $2\lfloor 1/\alpha\rfloor$ (Fig. [4](#fig-orders)).

<a id="fig-orders"></a>

![Exact moment certificates and the order required by direct sums.](figures/orders.png)

**Figure 4. Probe order and block structure in linear-distance memories.** (a) Exact binomial $2r$-th moment upper bounds ($r=\lfloor k/2\rfloor$) on logical failure for a single block of $n=100$ (solid triangles), 1,000 (dashed circles), or 10,000 sites (dotted squares) at $p=0.01$ and relative distance $\delta\ge0.2$. Odd probe orders reuse the preceding even moment. (b) Phase diagram for $B$ disjoint blocks of length $n_0\propto n^\alpha$ at low fixed noise. Worst-case block infidelity tends to one in gray, vanishes in blue, and remains bounded away from zero at the crossover dots $\alpha=1/(1+r)$. Pairs suffice for $\alpha>1/2$. At $\alpha=1/2$ the minimum order jumps to four.

<a id="sec-iv-d"></a>

### D. Hypergraph product codes

A hypergraph product can have distance of order $\sqrt n$ and still encode a positive fraction of its qubits. Given sparse binary parity-check matrices $H_i$ of sizes $m_i\times n_i$ with bounded row and column weights, their product has $n=n_1n_2+m_1m_2$ qubits [[38](#ref-38)]. The two qubit arrays carry $Z$-sector error matrices $(E_1,E_2)$ with syndrome $H_1 E_1+E_2 H_2$ and stabilizer shifts $(M H_2,H_1 M)$. The transpose maps govern the $X$ sector. Write $r_i=\dim\ker H_i$.

<a id="thm-hgp"></a>

**Proposition 1 (Hypergraph product codes).** Assume $r_1,r_2>0$, $m_1=O(n_1)$, and $d>k$. For every fixed probe order $k$ and every fixed full-support $q$, there exists a constant $c>0$—depending only on $q,k$, the degree bounds, and the bound on $m_1/n_1$—such that

<a id="eq-columns"></a>

$$
J_k\ \ge\ 1-\exp\!\left(-c\,r_2\,n_1^{-\lfloor k/2\rfloor}\right).
\tag{14}
$$

In balanced positive-rate hypergraph products ($n_i,r_i=\Theta(\sqrt{n})$), Eq. [(14)](#eq-columns) gives $J_k=\Omega(\min\{1,n^{(1-\lfloor k/2\rfloor)/2}\})$. Pairs and triples therefore allow nonvanishing block risk. For orders four and five the bound is $\Omega(n^{-1/2})$. There also exist positive-rate hypergraph self-products with $d=\Theta(\sqrt{n})$ and connected, bounded-degree, edge-expanding Tanner graphs for both classical factors that nevertheless suffer $J_k\ge15/16$ for every fixed $k$ and all sufficiently large $n$.

For Eq. [(14)](#eq-columns), choose $\Omega(r_2)$ well-separated basis coordinates $j$ of $\mathbb F_2^{n_2}/\operatorname{row}H_2$. The logical subgroups $(u e_j^{\mathsf T},0)$, $u\in\ker H_1$, have disjoint neighborhoods. Lemma [1](#lem-scopes) activates them independently with probability $\Omega(n_1^{-\lfloor k/2\rfloor})$ each. For the edge-expanding example a two-layer CNOT change of check basis embeds a toric subsystem and transfers the cleaning witnesses for all 16 Pauli translations (Appendix [F](#sec-app-f)). Two-sided lossless expansion imposes a stronger condition [[39](#ref-39), [40](#ref-40)]. In the regime of Appendix [F.3](#sec-overlap) it forces small reduced errors to have syndrome weight at least one third of their reduced weight. The column bound still excludes pairs and triples for balanced positive-rate products. Whether four probes suffice in that regime remains open.

<a id="sec-structure"></a>

### E. A general CSS bulk criterion for decreasing noise

The local-cleanliness argument of Theorem [1](#thm-dilute) extends beyond the rotated patch to any Calderbank–Shor–Steane (CSS) code [[41](#ref-41), [42](#ref-42)] in which logical operators traverse a bulk region whose undetected faults require at least $s$ nearby errors. Designate a bulk region in each sector graph (joining sites sharing a detecting check), and assume in both sectors that every nontrivial logical support contains a connected set of $B_{\rm bulk}$ bulk sites while every nonempty zero-syndrome word meeting the bulk (including stabilizers) has weight at least $s$. Let $V_j$ bound the size of a radius-$j$ ball in both sector graphs. At fixed $k,s$ and bounded degree, for sufficiently small $p$ and large $B_{\rm bulk}$,

<a id="eq-css-bulk"></a>

$$
J_k\le C_k\left(\frac{n p^s}{B_{\rm bulk}}\right)^k
      + n\,(C p^\zeta)^{B_{\rm bulk}},
\qquad \zeta=\frac{1}{2V_s},
\tag{15}
$$

where $C,\zeta$ depend only on $s$ and the degree bound, and $C_k$ depends also on $k$. The first term counts separated clean bulk faults whose disjoint radius-$(s-1)$ balls each require $s$ reference faults, while the second bounds the rare syndrome event that half of a $B_{\rm bulk}$-site bulk set lies within $s$ steps of a fault (Appendix [B.5](#sec-app-b-5)). Choosing the full code graph as bulk ($B_{\rm bulk}=d$) applies immediately to any bounded-degree CSS family. The rotated patch sharpens the $n$-dependence in Eq. [(4)](#eq-patch-menu) because all $k$ probes can be confined to a single short path segment.

<a id="sec-design"></a>

### F. Finite-sample audits and sequential screening

We now use the confidence criterion of Sec. [III E](#sec-patch-audit) on a linear-distance block. Each of $N$ independent executions draws a fresh error word from the same $P$. Queries can depend on the syndrome, past runs and earlier letters within the run. Coverage means $\Pr_P(U\ge e_*(P))\ge1-\alpha$ for every $P$. We minimize the $(1-\alpha)$-quantile at $Q$ over both the estimator and the allowed query design.

<a id="thm-budget"></a>

**Proposition 2 (Coverage, precision, and probe-menu budgets).** In the linear-distance regime of Theorem [3](#thm-order), for fixed probe order $k$ and confidence level $0<\alpha\le1/4$, the optimal precision at $Q$ with all sets of at most $k$ sites available scales as

<a id="eq-sampling-endpoint"></a>

$$
\Theta\!\left(\min\left\{1,\;n^{-\lfloor k/2\rfloor}
+\sqrt{\frac{\log(1/\alpha)}{N}}\right\}\right).
\tag{16}
$$

For the best fixed menu of at most $M$ pairs ($k=2$, with singletons free), the population term $n^{-1}$ is replaced by $n/(n+M)$, matching the population risk. For the best menu of $M$ sets of size two or three (with subsets permitted), the population term becomes $\max\{n^{-1},n/(n+M)\}$.

**An audit using one scalar per shot.** For $p<\delta/2$, partition the $n$ sites into balanced blocks of size $\lfloor 2M/n\rfloor+1$ (allowing a smaller final block), using at most $M$ distinct within-block pairs. On each execution, draw a site $i$ uniformly and a second site $j$ uniformly within $i$'s block (allowing $j=i$), and record the single scalar $\Phi=(X_i-p)(X_j-p)$, where $X_i=\mathbf1_{\{E_i\ne I\}}$. Averaging over $(i,j)$ at fixed error word $E$ yields a weighted mean of squared block deviations, which by convexity upper-bounds $(W/n-p)^2$. Since minimum-weight failure requires $W/n\ge\delta/2$, setting $\Delta_{\rm gap}=\delta/2-p$ and letting $\overline\Phi$ be the $N$-shot sample mean, a one-sided Hoeffding bound [[43](#ref-43)] certifies

<a id="eq-pairaudit"></a>

$$
U=\operatorname{clip}_{[0,1]}
\!\left(\frac{\overline\Phi+\sqrt{\log(1/\alpha)/(2N)}}{\Delta_{\rm gap}^2}\right).
\tag{17}
$$

Higher-order moment scores, a syndrome-alarm extension covering $p<\delta/2+\epsilon$, and matching information-theoretic lower bounds from transcript ambiguity and rare logical erasures are derived in Appendix [G](#sec-app-g).

<a id="prop-screen"></a>

**Proposition 3 (Sequential screening).** Assume the conditions of Theorem [3](#thm-order). At fixed $0<\alpha\le1/4$ as $N\to\infty$ with $\log N=o(n)$, unrestricted adaptive probes attain the optimal precision $\Theta(1/N)$. Fixing each shot's probe count before reading its first letter costs $\Theta(N\log N)$ expected total probes under $Q$. Stopping early based on observed letters, via a doubling test that dismisses shots with low observed fault fractions, reduces the expected total cost to $\Theta(N)$ while maintaining a hard cap of $O(\log N)$ probes per execution (Appendix [G.3](#sec-screenproof)). Table [G1](#tab-screen) summarizes the costs. For a related search problem see Ref. [44](#ref-44).

<a id="sec-st"></a>

## V. What detector records can certify

In a running memory circuit we observe changes in check outcomes. Two elementary faults can cancel at a detector, and an entire logical string can escape detection. To infer a bound from these records we need information about the noise. We start with a single interval, where the role of an interaction bound is easiest to see, then apply the same argument to faults distributed over the circuit.

<a id="sec-gibbs"></a>

### A. Single-interval certification under a local Gibbs prior

Suppose the single-interval physical Pauli error field follows a positive Gibbs (Markov random field) distribution

<a id="eq-gibbs-def"></a>

$$
P(e)=\mathcal{Z}^{-1}\exp\!\left[\sum_{A\in\mathcal A} V_A(e_A)\right],
\tag{18}
$$

where $V_A$ is the interaction potential on subset $A\in\mathcal A$ and $\mathcal{Z}$ is the partition function. Let $s_{\max}=\max_{A\in\mathcal A}|A|$ be the largest interaction size and $\Delta_{\rm int}$ the maximum degree of the *noise graph* joining pairs of sites sharing an interaction term (which can differ from the code's check graph). The neighborhood $N_i$ of site $i$ screens $E_i$ conditionally from the rest of the lattice. Any positive finite-range Markov field on a fixed-dimensional lattice admits Eq. [(18)](#eq-gibbs-def) with $n$-independent $s_{\max}$ and $\Delta_{\rm int}$ [[45](#ref-45)].

<a id="prop-gibbs"></a>

**Proposition 4 (Local Gibbs certificate).** Let $P$ be a positive Gibbs law of the form Eq. [(18)](#eq-gibbs-def) and let $Q=q^{\otimes n}$ have full support with fault rate $p=1-q(I)$ and minimum letter mass $q_*$. Suppose $\|P_U-Q_U\|_{\rm TV}\le\varepsilon$ for every interaction set $U\in\mathcal A$ and every singleton $U=\{i\}$. If $\varepsilon=0$, then $P=Q$. More generally, if every letter has conditional probability at least $\kappa\in(0,q_*]$ given all other sites, then

<a id="eq-gibbs"></a>

$$
\sup_{i,x}\Pr_P(E_i\ne I\mid E_{N_i}=x)
\le p+C_{s_{\max},\Delta_{\rm int},\kappa}\,\varepsilon,
\qquad
C_{s_{\max},\Delta_{\rm int},\kappa}=
\frac{2}{\kappa^{\Delta_{\rm int}+1}}\sum_{s=0}^{s_{\max}-1}2^s\binom{\Delta_{\rm int}}{s}.
\tag{19}
$$

Replacing a single site by an independent draw from $q$ changes only potentials that contain that site. This keeps the coefficient in Eq. [(19)](#eq-gibbs) independent of $n$ (Appendix [H.1](#sec-localproof)). On a known bounded-degree graph with pair interactions, $O(n)$ singleton and pair settings suffice. Learning an unknown graph is a separate sampling problem. For example, the categorical model of Ref. [46](#ref-46) requires independent full configurations, bounded model width and a lower bound on the strength of each nonzero centered pair potential.

An external bound on interaction strength reduces the required calibration order to *one*. Define the dimensionless interaction oscillation bound $\Lambda_{\rm int}=\max_i\sum_{A\ni i,\,|A|\ge2}\operatorname{osc}V_A$, where $\operatorname{osc}V_A=\max V_A-\min V_A$. Changing a site's neighborhood can shift its conditional fault odds by at most a factor $e^{2\Lambda_{\rm int}}$. Hence if every one-site fault marginal is at most $p+\varepsilon<1$, comparing with a neighborhood whose conditional rate does not exceed the marginal yields the uniform conditional cap

<a id="eq-odds"></a>

$$
u_{1}=\frac{e^{2\Lambda_{\rm int}}(p+\varepsilon)}{1-p-\varepsilon+e^{2\Lambda_{\rm int}}(p+\varepsilon)}.
\tag{20}
$$

Given any uniform full-conditional cap $u\le1/2$, set $\Delta_0=\max\{2,g(w-1)\}$ and $\eta=2\Delta_0^2\sqrt{u(1-u)}$. Whenever $\eta<1$, coupling sequential fault indicators to independent Bernoulli$(u)$ variables and summing over connected logical components [[47](#ref-47)] certifies that fixed minimum-weight recovery has block entanglement infidelity at most

<a id="eq-cluster"></a>

$$
e_*(P)\le\frac{n}{\Delta_0^2}\frac{\eta^d}{1-\eta}.
\tag{21}
$$

For $d/\log n\to\infty$, Eq. [(21)](#eq-cluster) restores exponential suppression in $d$ at fixed low noise and tolerance (Appendix [H.2](#sec-caps)). As a concrete illustration, on a $d=127$ rotated patch with an external bound $\Lambda_{\rm int}\le1$, a one-site test using $10^5$ parallel shots per site certifies block infidelity below $5.31\times10^{-14}$ upon acceptance at $>98\%$ confidence (Appendix [H.3](#sec-localexample), Fig. [3](#fig-finite)(d)).

<a id="sec-v-b"></a>

### B. Conditional guarantees from spacetime detectors

In a binary detector error model, $F\in\mathbb F_2^{N_{\rm mech}}$ records which fault mechanisms occur, $\mathbf D=HF$ lists detector outcomes and $L_{\rm log}F$ gives the logical flips [[13](#ref-13), [17](#ref-17)]. If $Hv=0$ and $L_{\rm log}v=1$ for a chosen bit, a fair shift by $v$ randomizes that bit without changing any detector outcome (Appendix [I.2](#sec-app-i-2)). We restrict the conditional odds of the mechanisms and work on the low-fault branch defined below.

<a id="prop-st"></a>

**Proposition 5 (Spacetime detector certificate and consistency test).** Assume every mechanism flips at least one detector. Let $F$ follow a positive Gibbs law whose total nonsingleton potential oscillation at each mechanism is bounded by $\Lambda_{\rm st}$ (the spacetime counterpart of $\Lambda_{\rm int}$), and assume every mechanism's full-conditional fault probability is at most $1/2$. Conditioning on other mechanisms then shifts any mechanism's firing odds by at most $\Gamma=e^{2\Lambda_{\rm st}}$. Given upper limits $m_j^{\rm det}$ on the detector firing probabilities $\Pr(D_j=1)$, set

<a id="eq-stcap"></a>

$$
m_{\rm det}=\max_i\min_{j:H_{ji}=1}m_j^{\rm det},\qquad
u=\min\!\left\{\tfrac12,\;\frac{\Gamma m_{\rm det}}{1-m_{\rm det}+\Gamma m_{\rm det}}\right\},\qquad
z_{\rm c}=2\Delta_{\rm c}^2\sqrt{u(1-u)},
\tag{22}
$$

where $\Delta_{\rm c}\ge2$ bounds the degree of the graph joining mechanisms sharing a detector. Whenever $z_{\rm c}<1$, minimum-mechanism-weight recovery has failure probability at most

<a id="eq-circuitbound"></a>

$$
\frac{N_{\rm mech}}{\Delta_{\rm c}^2}\frac{z_{\rm c}^{\,d_{\rm circ}}}{1-z_{\rm c}},
\qquad d_{\rm circ}=\min\bigl\{|f|:Hf=0,\ L_{\rm log}f\ne0\bigr\}.
\tag{23}
$$

Moreover, even when $z_{\rm c}\ge1$, every detector must satisfy the model-consistency ceiling $\Pr(D_j=1)\le\Gamma/(1+\Gamma)$ (Appendix [I.1](#sec-stproof)).

For a phenomenological space-and-time surface-code edge model (Appendix [B.1](#sec-app-b-1)) with $\Lambda_{\rm st}\le0.1$ ($\Gamma=e^{0.2}\simeq1.22$) in both sectors and detector rates $\le0.006$, direct path counting certifies a block risk below $7.50\times10^{-7}$ at distance $d=201$ over $201$ rounds (Appendix [I.1](#sec-stproof)).

<a id="sec-v-c"></a>

### C. Short detector parities and logical cycles

The raw adjacency degree $\Delta_{\rm c}$ in Eq. [(23)](#eq-circuitbound) can exceed 250 on Willow. Many of these mechanisms share endpoints after projection. Taking the XOR of neighboring detectors cancels all their common mechanisms. A lower bound on the XOR probability can then reduce the upper bound on the total contribution from their shared edge.

<a id="thm-parities"></a>

**Theorem 4 (Conditional edge bounds and logical cycles).** Under the law assumptions of Proposition [5](#prop-st), let $l_i,h_i$ be the minimum and maximum full-conditional fault probabilities of mechanism $i$, and define the attenuation weight $x_i=-\log(1-l_i-h_i)$ (with $-\log 0=\infty$). For any binary detector mask $y$, set $A_y=\operatorname{supp}(y^{\mathsf T}H)$ and $X_y=\sum_{i\in A_y}x_i$. Then

<a id="eq-paritystrip"></a>

$$
\frac{1-e^{-X_y}}{1+\Gamma}
\ \le\ \Pr(y^{\mathsf T}\mathbf{D}=1)
\ \le\ \frac{\Gamma(1-e^{-X_y})}{1+\Gamma}.
\tag{24}
$$

Equation [(24)](#eq-paritystrip) also holds for the parity of any mechanism subset conditional on any event measurable outside that subset, with $X_y$ replaced by the sum of $x_i$ over that subset. For two projected endpoints with masks $b,c$, the shared attenuation is $(X_b+X_c-X_{b+c})/2$ whenever finite, so simultaneous confidence intervals on the three parities $(b,c,b+c)$ can tighten the shared edge cap.

Now fix a single binary logical observable (one row $L_{\rm log}$) and choose a binary detector projection $\Pi$ such that each column of $\Pi H$ has at most two nonzero endpoints. Group mechanisms sharing the same signature $(\Pi H_i,(L_{\rm log})_i)$, drop the all-zero signature, and connect single-endpoint edges to a common boundary vertex. For each projected edge group $e$, let $Y_e$ be the XOR of its mechanisms and let $u_e>0$ cap $\Pr(Y_e=1\mid(Y_{e'})_{e'\ne e})$. Put $\bar u_e=\min(u_e,1/2)$, $w_e=\log[(1-\bar u_e)/\bar u_e]$, and $z_e=2\sqrt{\bar u_e(1-\bar u_e)}$. A minimum-weight chain decoder for $\Pi\mathbf{D}$ has single-basis failure probability bounded by

<a id="eq-cycleweight"></a>

$$
P_{\rm fail}\le \sum_{C:\,L_{\rm log}(C)=1}T_C
\le U_{\rm cyc}=\sum_{C:\,L_{\rm log}(C)=1}\prod_{e\in C}z_e,
\tag{25}
$$

where $C$ ranges over simple logical cycles (including loops and two-edge cycles), $L_{\rm log}(C)$ is the XOR of edge logical labels along $C$, and $T_C$ is the exact half-weight tail probability for independent Bernoulli$(u_e)$ variables on the positive-weight edges of $C$.

In the non-interacting limit $\Lambda_{\rm st}=0$ ($\Gamma=1$), the lower and upper bounds in Eq. [(24)](#eq-paritystrip) collapse to $\Pr(y^{\mathsf T}\mathbf{D}=1)=(1-e^{-X_y})/2$, recovering exact independent parity multiplication $\prod_{i\in A_y}(1-2p_i)$. For dependent faults ($\Gamma>1$), sequential stochastic domination justifies comparing each cycle against independent Bernoulli$(u_e)$ edges (Appendix [I.4](#sec-contrast)). Since blind guessing achieves single-basis error at most $1/2$, Eq. [(25)](#eq-cycleweight) certifies nontrivial memory protection whenever its right-hand side falls below $1/2$.

<a id="sec-v-d"></a>

### D. Hardware diagnostics on six Willow records

The six Willow records cover $X$ and $Z$ memories at distances 3, 5 and 7, with 50,000 repetitions of 30 rounds per file [[4](#ref-4), [21](#ref-21)]. Each comes with an SI1000 fault dictionary [[48](#ref-48)] and predictions from the 51-member Harmony ensemble [[49](#ref-49)]. Projection preserves the dictionary distances 3, 5 and 7. The maximum detector incidence falls from 56, 80 and 80 original mechanisms to 8, 12 and 12 grouped edges, respectively. Appendix [I.2](#sec-app-i-2) also gives the adjacency degrees. Table [3](#tab-willow-summary) separates model calculations, detector bounds and errors scored against logical labels.

<a id="tab-willow-summary"></a>

**Table 3. Single-basis bounds and decoder errors per 30-round experiment.** The SI1000 column bounds optimal error under the nominal independent model. The next two columns use detector parities with endpoint XORs at $\Lambda_{\rm st}=0.1$ and show the shortest-path half-weight sum (dimensionless) and the clipped cycle bound on optimal error. The nominal greedy column counts misses in 6,000 simulated shots. Each of the last three columns gives misses in the same 25,000 labeled device shots and, in parentheses, a one-sided upper confidence limit for the rule's mean error probability. Device limits have at least 95% simultaneous coverage for the 108 comparisons in Appendix [I.5](#sec-app-i-5) under shot independence.

| $d$ | Basis | SI1000 bound | Detector shortest sum | Detector cycle bound | Nominal greedy misses | Willow greedy | Willow matching | Willow Harmony |
|---:|:---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | X | 18.299% | 4.39127 | 50% | 276 | 8,263 (34.23%) | 7,962 (33.01%) | 6,849 (28.52%) |
| 3 | Z | 17.477% | 3.86694 | 50% | 241 | 6,708 (27.94%) | 6,356 (26.52%) | 5,388 (22.59%) |
| 5 | X | 50% | 12.82370 | 50% | 301 | 7,888 (32.72%) | 4,568 (19.25%) | 2,751 (11.80%) |
| 5 | Z | 50% | 12.69108 | 50% | 302 | 8,158 (33.81%) | 4,029 (17.05%) | 2,499 (10.76%) |
| 7 | X | 50% | 42.46094 | 50% | 254 | 8,807 (36.42%) | 2,959 (12.66%) | 1,475 (6.51%) |
| 7 | Z | 50% | 53.27315 | 50% | 250 | 8,987 (37.15%) | 2,989 (12.78%) | 1,454 (6.42%) |

**Independent SI1000 prior.** At nominal rates the short-path calculation and certified walk remainder give $0.18299$ and $0.17477$ at $d=3$. At $d=5,7$ the remainder alone exceeds $1/2$ at the chosen cutoffs. Halving every archived mechanism probability brings both $d=7$ all-walk bounds below $0.030$. These calculations describe the supplied independent noise model. Table [I1](#tab-half) gives the cutoffs, raw sums and remainders.

**Detector-derived caps.** Each final 25,000-shot pool mixes five preparations equally. Independent shots with unequal means suffice for simultaneous intervals on the average parity probabilities. To turn those intervals into physical caps, the supplied dictionary, low-fault branch and interaction bound must hold for the mixture itself. At $\Lambda_{\rm st}=0.1$, adding endpoint XORs tightens 95% caps on 10,508 of 10,546 interior grouped edges. For example, detectors 1362 and 1410 in distance-seven $Z$ fire 3,337 and 3,335 times, with 5,218 XORs. Their shared-edge cap falls from $0.17673$ to $0.08497$. The pooled and block analyses correct separately for 13,026 and 87,930 parity tests.

What prevents a useful logical bound? In all 24 pooled and 90 block calculations, the shortest paths alone bring the clipped bound to $1/2$. Even after counting each outcome only once, the union of the 183 shortest-path events at distance three has probability $0.971759$ in $X$ and $0.958116$ in $Z$ under the independent comparison law at the pooled XOR caps. Failure requires a half-weight event on some logical cycle, but a half-weight event need not cause failure. The union can be much more frequent than a decoding error (Appendix [I.6](#sec-half)).

**Decoder validation.** The same projected greedy rule misses 4.02%–5.03% of nominal draws and 26.83%–35.95% of device shots. On the last 25,000 distance-seven $Z$ shots, projected matching misses 2,989 (11.956%) and archived Harmony misses 1,454 (5.816%). Their simultaneous upper limits are 12.78% and 6.42%. For $X$ the limits are 12.66% and 6.51%. Since projected matching uses only the retained bits, its limit also bounds the best error achievable with those bits on the evaluated mixture. The largest separate Harmony upper limit across the five $Z$ preparations is 7.96%, which covers any reweighting of those five unchanged block means.

**Which detectors can be discarded?** Ordinary matching gave identical decisions with full and projected input on all 150,000 evaluated shots (Table [4](#tab-projection-time)). Its graph has no edge between the retained and discarded detectors, and all edges carrying the logical observable lie in the retained part. On an Apple M4 the projection saved 44.44%–50.72% of offline batch time, including bit selection and repacking.

Correlated matching can use information across that partition. For a local 51-member Harmony-style ensemble at distance seven, removing the same 696 auxiliary bits increased the error fraction from 5.984% to 11.856% in $X$ and from 5.808% to 11.940% in $Z$. The extra errors outnumbered the corrected decisions by 1,468 and 1,533, respectively. Appendix [I.7](#sec-app-i-7) examines smaller deletions and the role of basis selection.

<a id="tab-projection-time"></a>

**Table 4. Full and projected ordinary matching on the six Willow records.** Each row uses the final 25,000 shots of one 30-round experiment. Times are medians of 16 passes per path, in two fresh processes. The projected time includes selecting and repacking the detector bits. The last column counts shots for which the two logical predictions differ. Percentages use unrounded batch medians. Appendix [I.5](#sec-app-i-5) gives the protocol.

| $d$ | Basis | Detector bits, full → kept | Full batch (ms) | Projected batch (ms) | Time saved | Different outputs / 25,000 |
|---:|:---:|---:|---:|---:|---:|---:|
| 3 | X | 240 → 124 | 72.1 | 38.3 | 46.87% | 0 |
| 3 | Z | 240 → 124 | 72.3 | 40.2 | 44.44% | 0 |
| 5 | X | 720 → 372 | 323.7 | 162.0 | 49.97% | 0 |
| 5 | Z | 720 → 372 | 326.1 | 176.7 | 45.81% | 0 |
| 7 | X | 1,440 → 744 | 806.7 | 397.6 | 50.72% | 0 |
| 7 | Z | 1,440 → 744 | 815.5 | 426.0 | 47.77% | 0 |

**Preparation dependence.** Detector 56 fires in 4,123 of the 5,000 shots (82.46%) of the second preparation in the distance-seven $Z$ file. Under shot independence the simultaneous 95% lower limit of 79.52% requires $\Lambda_{\rm st}\ge0.678$ for a common low-fault description of that block. At 30 rounds, the four blocks in which initialization bits 28 and 35 agree are precisely those with firing above 50% (Fig. [5](#fig-device)). The rule also separates all ten preparations at each of 10, 13, 50 and 70 rounds. The block indices identify preparation settings. The archive supplies no acquisition timestamps (Appendix [I.3](#sec-willowstats)).

<a id="fig-device"></a>

![Nominal walk bounds, matched decoder comparisons, and detector 56 firing by recorded preparation.](figures/willow_paths.png)

**Figure 5. Bounds and labeled outcomes for 30 rounds on Willow.** (a) Nonbacktracking walk bound on optimal single-basis error as independent SI1000 rates are scaled by $\xi$. Blue, orange and green denote distances 3, 5 and 7. Solid and dashed curves show $X$ and $Z$, respectively. The horizontal dotted line marks $1/2$. (b) Points give observed error fractions. Greedy is scored on 6,000 nominal draws and on the same 25,000 device shots as projected matching and archived Harmony. Upper whiskers mark simultaneous one-sided 95% limits, across six configurations for nominal shots and across the separate 108-comparison family for labeled device shots. (c) Detector 56 firing in the ten 5,000-shot preparations of the 30-round distance-seven $Z$ record. Circles denote equal initialization bits 28 and 35, diamonds unequal bits. The horizontal line marks 50% firing. Block numbers are archive indices. The [block-level counts and sweep settings](code/device/results/willow_d56_blocks.csv) include all five durations.

<a id="sec-discussion"></a>

## VI. Discussion and outlook

Two features of a surface code enter the probe bounds in different ways. The smallest undetected loop in the bulk has four edges. It sets the cost of a fault far from a violated check. A logical crossing, on the other hand, must travel a distance $d$. It offers many places to look for such faults. A second probe tests whether two disjoint neighborhoods carry the required faults along the same short stretch of path. That is why the noise exponent doubles while the factor of $d$ stays put.

A calibration budget has two independent components. Probe order limits which correlations can remain hidden even in an infinite data set. Run count limits the chance of seeing the string at all. At $p=d^{-1/6}$ the distinction is sharp. Increasing the number of one-site runs never excludes complete loss on a sufficiently large patch. With pairs, the sampling term falls to the population scale at $N$ of order $d^{4/3}$ for fixed confidence. In a linear-distance memory, pairs drawn uniformly across the block instead estimate the variance of the total fault weight.

The Willow records illustrate why a detector pair cannot be substituted for a pair of physical letters. Precise detector parities can constrain many local rates and still leave the logical cycle bound at $1/2$. Logical labels directly test a decoder, and the value of an auxiliary detector depends on how that decoder uses correlations. A hardware test of the patch law would require calibration and storage under the same Pauli channel. One could interleave Bell-pair calibrations with encoded runs, inject known random logical columns and measure the detection probability as the distance grows. A separate calibration of readout errors would be needed to compare the result with the ideal bounds.

At fixed low noise the probe order needed to beat a fixed target $0<\varepsilon<3/4$ on a growing patch is bounded below by order $(\log d/\log\log d)^{1/\log_2 6}$ and above by order $\log d$. Can a thinner random band hide the same number of probes? A second question concerns finite distances. The large gap between the two bounds at $d=61$ makes the constants in the crossing construction as important as the exponent for quantitative predictions. One route is to optimize the local signed correction jointly over adjacent tiles, using the small-patch dual certificates to identify which pair constraints are active.

## Acknowledgments

The authors thank Google Quantum AI for making the Willow records, circuit descriptions and decoder predictions public.

## AI use disclosure

OpenAI Codex and OpenAI language models, including GPT-6.2 Sol, assisted with mathematical constructions and proof review, the finite-sample analysis, implementation and testing, analysis of public data, figure scripts, literature checks and editing. The authors take full responsibility for the arguments, code, numerical results, references and conclusions of this article.

## Data and code availability

The accompanying package contains the manuscript, figure scripts, exact rational certificates for the distance-three programs, and code for the finite-distance and finite-sample bounds. Table [A1](#tab-index) maps statements to proofs and checks. Public Willow inputs [[21](#ref-21)] are redistributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) with source manifests and member hashes. Nominal simulations, local ensemble predictions and archived timing measurements are identified separately. The package README gives commands for offline verification and numerical replay.

<a id="sec-app-a"></a>
<a id="sec-mechanism"></a>

## Appendix A. Stabilizer factorization, local cleaning, and packing

<a id="tab-index"></a>

**Table A1. Locations of results, proofs and computational checks.** The scripts test finite instances and reproduce reported numbers. The general bounds are proved analytically.

| Statement | Location | Proof or calculation | Associated scripts |
|---|---|---|---|
| Theorem [1](#thm-dilute) (One- and two-site calibration) | Sec. [III A](#sec-iii-a) | Appendix [A](#sec-app-a), [B.5](#sec-app-b-5), [B.8](#sec-app-b-8)–[B.11](#sec-app-b-11) | `code/theory/check_single_probe.py`, `code/theory/check_interpolation.py`, `code/theory/check_pair_scales.py`, `code/pairs/pair_stabilizers.py`, `code/pairs/exact_distance_three.py` |
| Theorem [2](#thm-loss) (Complete logical loss at fixed noise) | Sec. [III B](#sec-iii-b) | Appendix [C](#sec-app-c), [D](#sec-app-d) | `code/theory/check_walls.py`, `code/theory/check_rotated_screening.py`, `code/theory/check_toric.py`, `code/theory/check_cross.py` |
| Corollary [1](#cor-patch) (Finite-sample patch bound) | Sec. [III E](#sec-patch-audit) | Appendix [B.12](#sec-app-b-12) | `code/local_patch.py`, `code/patch_audit.py`, `code/checks/test_patch_audit.py` |
| Theorem [3](#thm-order) (Certification order) | Sec. [IV A](#sec-iv-a) | Appendix [A](#sec-app-a), [E](#sec-app-e), [G](#sec-app-g) | `code/theory/check_pinned.py`, `code/checks/test_order.py`, `code/order_audit.py` |
| Lemma [1](#lem-scopes) (Simultaneous activation) | Sec. [IV B](#sec-iv-b) | Appendix [E](#sec-app-e) | `code/theory/check_pinned.py` |
| Corollary [2](#corollary-2) (Direct sums) | Sec. [IV C](#sec-iv-c) | Sec. [IV C](#sec-iv-c), Appendix [E](#sec-app-e) | `code/order_audit.py`, `code/figures/figures.py` |
| Proposition [1](#thm-hgp) (Hypergraph product codes) | Sec. [IV D](#sec-iv-d) | Appendix [F](#sec-app-f) | `code/theory/check_hgp_conjugation.py` |
| Proposition [2](#thm-budget) (Coverage and precision) | Sec. [IV F](#sec-design) | Appendix [G.1](#sec-app-g-1)–[G.2](#sec-rare) | `code/pair_audit.py`, `code/checks/test_pair_audit.py`, `code/order_audit.py` |
| Proposition [3](#prop-screen) (Sequential screening) | Sec. [IV F](#sec-design) | Appendix [G.3](#sec-screenproof) | `code/adaptive.py`, `code/checks/test_adaptive.py` |
| Proposition [4](#prop-gibbs) (Local Gibbs certificate) | Sec. [V A](#sec-gibbs) | Appendix [H](#sec-app-h) | `code/checks/test_gibbs.py`, `code/gibbs_example.py`, `code/finite_bounds.py` |
| Proposition [5](#prop-st) (Spacetime detector certificate) | Sec. [V B](#sec-v-b) | Appendix [I.1](#sec-stproof) | `code/theory/check_spacetime.py`, `code/device/verify_willow.py`, `code/device/analyze_willow.py` |
| Theorem [4](#thm-parities) (Conditional edge bounds and cycles) | Sec. [V C](#sec-v-c) | Appendix [I.4](#sec-contrast)–[I.6](#sec-half) | `code/theory/check_pair_scales.py`, `code/checks/test_half_weight.py`, `code/device/run_scheme1.py`, `code/device/run_willow_weighted_records.py`, `code/device/run_willow.py`, `code/device/contrast.py` |
| Proposition [B1](#thm-segments) (Segment bound) | Appendix [B.1](#sec-app-b-1) | Appendix [B.1](#sec-app-b-1) | `code/path_certificate.py` |
| Proposition [B2](#thm-windows) (Syndrome-dependent row bound) | Appendix [B.3](#sec-app-b-3) | Appendix [B.3](#sec-app-b-3) | `code/certificates/joint.py`, `code/certificates/finite_surface.py`, `code/theory/check_finite.py` |
| Lemma [C1](#lem-wall) (Separating slab) | Appendix [C](#sec-app-c) | Appendix [C](#sec-app-c) | `code/theory/check_walls.py` |
| Corollary [D1](#cor-history) (Terminal noise) | Appendix [D.2](#sec-extensions) | Appendix [D.2](#sec-extensions) | Reduction to Theorem [2(a)](#thm-loss) |
| Willow decoder comparisons | Sec. [V D](#sec-v-d) | Appendices [I.5](#sec-app-i-5)–[I.7](#sec-app-i-7) | `code/device/run_willow_validation.py`, `supplement/harmony/partial/verify.py` |

Use additive notation for physical Paulis modulo phase. Join two generators if their supports intersect. The resulting graph $G$ on the $m$ nonidentity generators has maximum degree at most $D_G=w(g-1)$, and $m\le gn$. Color $G$ with at most $c=1+D_G$ colors. On one site, let $q$ be the full-support reference law, $U$ the uniform Pauli law, and $R=(1-\gamma)\delta_I+\gamma U$. The convolution of $c$ copies of $R$ is $(1-u)\delta_I+uU$, where $u=1-(1-\gamma)^c$. Choose $\gamma\in(0,1)$ small enough that $u<4\min_x q(x)$. Since convolution with $U$ gives $U$, convolving these layers with the probability law $(q-uU)/(1-u)$ gives $q$.

In each color layer the generator supports are disjoint. On the support of check $j$, with check word $s_j$, put $R_j=R^{\otimes|\operatorname{supp}s_j|}$. To invert convolution by a random check translation, fix a common constant $0<a\le(\gamma/4)^w$ and define

$$
B_j(x)=\frac{(1-a/2)R_j(x)-(a/2)R_j(x+s_j)}{1-a}.
$$

Since $R_j(x)\ge(\gamma/4)^w$ and $R_j(x+s_j)\le1$, $B_j$ is nonnegative and sums to one. Direct convolution with $(1-a/2)\delta_0+(a/2)\delta_{s_j}$ recovers $R_j$. Combine the $B_j$ factors, the untouched sites of each color layer, and the residual one-site factors into a background word $B$. The resulting decomposition is

<a id="eq-split"></a>

$$
E_0=B+\sum_{j=1}^m A_j C_j s_j\ \sim Q, \tag{A1}
$$

where $A_j$ are i.i.d. Bernoulli$(a)$, $C_j$ are independent fair bits, and $B$ is independent of both families. The full syndrome is $S(B)$.

The factorization also applies to any subfamily of the generators. Factor the chosen supports in their assigned layers and keep the original one-site factors elsewhere. For a query set $K$, let $L(K)$ be the union of its lists of incident checks. The restriction $E_0|_K$ uses only $B|_K$ and the flags and coins in $L(K)$. Thus replacing the flag law by one with the same product marginal on every allowed $L(K)$ preserves the joint law of syndrome and queried letters, provided the flags remain independent of the background and the fair coins.

**Local cleaning.** Join physical sites sharing a generator. Suppose all checks meeting the closed radius-$(k-1)$ neighborhood of the support of a logical representative $L$ are active. If $\mathcal A$ is the span of active generators, then for $|K|\le k<d$,

<a id="eq-clean"></a>

$$
L|_K\in\mathcal A|_K. \tag{A2}
$$

Otherwise symplectic duality on $K$ gives a Pauli supported on $K$ that commutes with every active check and anticommutes with $L$. At least one connected component of its support anticommutes with $L$ on its own. That component meets $\operatorname{supp}L$ and has at most $k$ sites, hence lies within the stated neighborhood. It cannot be a stabilizer because it anticommutes with $L$. Since its weight is below $d$, some check detects it. That check is active and cannot touch any other component, contradicting commutation with the full Pauli on $K$.

Conditional on the flags, $B$, and any representatives chosen independently of the fair stabilizer coins given the flags, the fair stabilizer sum is uniform on $\mathcal A$, even if its generators are dependent. For fixed $K$, Eq. [(A2)](#eq-clean) lets each logical shift be absorbed into a translation of this uniform sum on $K$. The syndrome is unchanged. Thus the likelihood of each observed $(S,E|_K)$ is independent of the logical coefficients. At a fixed leaf of an adaptive protocol, the chosen sites and their values are fixed, so the same likelihood argument applies. With independent fair coefficients, the logical class is uniform on a coset of the span of the chosen logical classes after these observations and conditioning. If the classes form a basis, the conditional logical channel is completely depolarizing and its output is decoupled from the reference.

<a id="sec-packing-leader"></a>

### A.1. Stabilizer packing and the correction-weight gap

Use $W$, $c(S)$, $\mu_n$ and $\gamma_n$ from Sec. [IV A](#sec-iv-a). On failure the centered sum of the error and correction weights per site is at least $\gamma_n$. Expanding its $2r$th power gives products of at most $2r$ distinct fault indicators times functions of the syndrome. With $2r\le k$, joint calibration therefore gives the first bound in Eq. [(10)](#eq-leader). Under $Q$, changing one physical letter changes $W$ by at most one and $c(S)$ by at most one. Multiplying the old correction by the letter change gives a candidate for the new syndrome, and the reverse change gives the opposite inequality. The two-sided bounded-differences tail for the centered sum per site is at most $2\exp(-nt^2/2)$ at deviation $t$. Integration gives the last inequality in Eq. [(10)](#eq-leader). If the physical and syndrome marginals agree only separately, apply the tail bound $2\exp(-2nt^2)$ to each centered summand under $Q$. Their individual $2r$th moments still transfer, and convexity gives the same final bound.

For $d>1$, every site belongs to a generator support, since a Pauli on an unchecked site would be a weight-one logical. There are at least $n/w$ nonidentity generators and each chosen generator excludes at most $w(g-1)$ others. Greedy selection gives at least $\rho n$ generators with disjoint supports, with $\rho=1/[w(1+w(g-1))]$. On a selected support of size $t$, let $N_G$ count the matches to the generator and $N_I$ the identities. Multiplying the reference word by the generator saves $N_G-N_I$ in weight. Matches become identities, identities become nonidentity letters, and the other nonidentity letters stay nonidentity. Make all favorable disjoint multiplications to obtain a representative at the same syndrome. The minimum weight at that syndrome is no greater than the weight of this representative, so

<a id="eq-fold"></a>

$$
\begin{aligned}
\mu_n &\le p-\frac{1}{n}\sum_{G\ {\rm selected}} h_{|G|}(p)
\le p-\rho\min_{1\le t\le w} h_t(p),\\
h_t(p)&=\mathbb E[(N_G-N_I)_+],\qquad
(N_G,N_I,t-N_G-N_I)\sim
\operatorname{Mult}(t;p/3,1-p,2p/3).
\end{aligned}\tag{A3}
$$

The event that every letter matches yields $h_t(p)\ge t(p/3)^t$. For $p<\delta/2$ we have $\gamma_n\ge\delta-2p$. For $p\ge\delta/2$ we have $\gamma_n\ge\delta-2p+\rho(\delta/6)^w$, which is positive for $p<\delta/2+\rho(\delta/6)^w/2$. If $d/n$ only tends to $\delta$, each fixed $p$ in this strict interval is still covered by a slightly smaller relative-distance promise, by continuity in $\delta$.

Using $r!\le r^r$ in Eq. [(10)](#eq-leader) gives the upper bound in Eq. [(9)](#eq-order). For $k=1$ use $J_1\le1$. When $k=\Omega(n)$, use an even moment $2r'\le k$ with $r'/n$ sufficiently small and bounded away from zero to obtain exponential suppression. The independent reference supplies moments of all orders, so its infidelity is exponentially small throughout the positive-gap interval.

<a id="sec-app-b"></a>
<a id="sec-upper"></a>

## Appendix B. Quantitative certificates and crossings for the rotated patch

Appendix [B.5](#sec-app-b-5) proves the one-probe lower bound and explains the four-fault cost of a clean bulk fault. Appendix [B.8](#sec-app-b-8) uses that cost to derive the uniform upper bound with nearby probes. Appendix [B.9](#sec-app-b-9) builds the active-tile crossings, and Appendix [B.10](#sec-app-b-10) restores joint pair calibration while retaining their logical effect. These steps prove Theorem [1](#thm-dilute). Appendix [B.12](#sec-app-b-12) turns the same witnesses into a sampling test. Appendix [B.11](#sec-app-b-11) verifies three exact distance-three values by rational linear programming. Appendix [B.2](#sec-app-b-2) proves the connected-pieces bound in Eq. [(7)](#eq-connected).

<a id="sec-app-b-1"></a>

### B.1. Short segments in space and time

Consider $T\ge1$ layers of data errors on the rotated patch. The initial syndrome is known. After each layer all stabilizers are measured, with possible readout flips in rounds $1,\ldots,T-1$ and perfect readout in round $T$. The reference has independent data depolarization of probability $p$ and independent readout flips of probability $r$. Put $x=2p/3$, with $0<x<1/2$ and, when $T>1$, $0<r<1/2$. A compatible law agrees with the reference on all sets of up to $k$ locations, including sets that mix data and readout locations. Corollary [D1](#cor-history) allows more general Pauli histories for the converse.

The weights $u,v$ are the expected likelihood factors on spatial and temporal edges. The row vector $a_1$ counts weighted initial orientations, and the matrix $M$ bounds the weighted continuations of a path.

<a id="eq-transfer"></a>

$$
\begin{aligned}
u&=2\sqrt{x(1-x)},\qquad v=2\sqrt{r(1-r)},\\
M&=\begin{pmatrix}3u&2v\\4u&v\end{pmatrix},\qquad
a_1=\bigl(4d^2Tu,\ 2(d^2-1)(T-1)v\bigr).
\end{aligned}\tag{B1}
$$

For $T=1$ use $M=(3u)$ and $a_1=(4d^2u)$. Write $\mathbf1$ for the column of ones in the corresponding dimension.

<a id="thm-segments"></a>

**Proposition B1 (Segment bound).** For $1\le k\le d$, let $s_0=\max\{\lceil k/2\rceil,\lfloor dk/(d+k)\rfloor\}$. A fixed weighted minimum-chain recovery has failure probability at most

<a id="eq-segmentbound"></a>

$$
\frac{k}{d}\,a_1\left(\sum_{s=s_0}^k M^{s-1}\right)\mathbf1.
\tag{B2}
$$

For optimal recovery the bound can be capped at $3/4$. For fixed rates and $T$ at most polynomial in $d$, order $k=\lceil C\log d\rceil$ with sufficiently large $C$ gives vanishing error if $3u<1$ at $T=1$, or if $3u+v+5uv<1$ in spacetime. In either regime, $k=\Omega(d)$ gives exponential suppression.

For ideal extraction the sufficient interval is $p<(3/4)(1-\sqrt{8/9})\simeq0.04289$. At $d=127$, $p=10^{-3}$ and $k=32$, Eq. [(B2)](#eq-segmentbound) gives $3.598\times10^{-17}$ for ideal extraction and $9.854\times10^{-9}$ for $T=127$ and $r=10^{-3}$, both rounded up.

<a id="sec-pathproof"></a>

#### Proof of Proposition B1 (segment bound)

Decode the two CSS components separately. The difference between consecutive syndrome reports equals the boundary of the intervening data error plus the current and preceding readout flips. Thus each data fault in the component gives a spatial edge between its checks or from a check to a spatial terminal, and a readout flip gives a temporal edge between successive copies of its check. The initial and final readout flips are zero. Identify all time copies of each spatial terminal. Projecting a chain onto the patch sums its spatial edges modulo two and drops its temporal edges.

Give edge $i$ weight $w_i=\log[(1-b_i)/b_i]$, where $b_i=x$ on spatial edges and $b_i=r$ on temporal edges. The decoder chooses a minimum-weight chain with the observed interior boundary. Its symmetric difference with the true chain has even degree at every interior vertex. On a logical failure in this component, the projected difference has odd parity against a complementary boundary logical. Equivalently the two terminals have odd degree, so the difference contains a simple path $P$ between them. The projection of $P$ is syndrome free and has odd overlap with that logical, so $P$ has length $\ell\ge d$. On $P$ the true bits $F_i$ and the correction bits are complementary. Toggling $P$ preserves the interior boundary, so minimality gives

$$
\sum_{i\in P}w_i(1-2F_i)\le0.
$$

Partition $P$ into $m=\lceil\ell/k\rceil$ consecutive segments with lengths differing by at most one. The longest has length at most $k$, and the shortest has length at least $\lfloor dk/(d+k)\rfloor$, since $\ell/m\ge\ell k/(\ell+k)\ge dk/(d+k)$. The shortest also has length at least $\lceil k/2\rceil$. For $m\ge2$, use $\ell\ge(m-1)k+1$, and for $m=1$, use $\ell=k$. For a segment $H$ define

$$
Z_H=\exp\!\left[-\frac12\sum_{i\in H}w_i(1-2F_i)\right].
$$

The product of $Z_H$ over the partition is at least one, so their sum is at least $m\ge d/k$ by the arithmetic–geometric mean inequality. On failure, the sum over all oriented simple segments of the indicated lengths with no internal terminal is therefore at least $d/k$. Each segment uses distinct locations and at most $k$ of them. Its calibrated marginal gives $\mathbb E Z_H=\prod_{i\in H}2\sqrt{b_i(1-b_i)}$.

The two graphs together contain $4d^2T$ oriented spatial edges and $2(d^2-1)(T-1)$ oriented temporal edges. At an interior vertex there are at most three spatial and two temporal continuations after a spatial edge, and at most four spatial and one temporal after a temporal edge, excluding immediate reversal. A segment stops on reaching a terminal. Equation [(B1)](#eq-transfer) therefore bounds the sum of expected products by the weighted walk count. Markov's inequality gives Eq. [(B2)](#eq-segmentbound). The two rate conditions are equivalent to $\rho(M)<1$. The scalar case is immediate, and in the two-dimensional case the eigenvalues have opposite signs and $\det(I-M)=1-3u-v-5uv$. For fixed rates satisfying the appropriate condition, the matrix sum decays exponentially in $s_0$, while the prefactor grows polynomially in $d$ and $T$. $\square$

#### Calibration with finite precision

On a failure at least one segment of the partition has $Z_H\ge1$. Define $A(u,v)$ by dropping the factor $k/d$ from Eq. [(B2)](#eq-segmentbound), with the scalar convention at $T=1$. Suppose each event $Z_H\ge1$ has probability at most its reference probability plus $\varepsilon$. A union bound, Markov's inequality on each reference event and the unit-weight walk count give

<a id="eq-robust"></a>

$$
e_*\le A(u,v)+\varepsilon A(1,1).
\tag{B3}
$$

Total variation at most $\varepsilon$ on each segment marginal implies this event bound. For $k=\lceil C\log d\rceil$ and polynomial $T$, $A(1,1)$ is polynomial in $d$, so inverse-polynomial precision with a sufficiently large exponent suffices. From independent full fault samples, all of these event probabilities can be estimated to additive accuracy $\eta$ with confidence $1-\xi$ using $\lceil\log(2A(1,1)/\xi)/(2\eta^2)\rceil$ executions, by Hoeffding's inequality and a union bound. The events depend on the physical fault bits. Syndrome reports supply the chain boundaries.

<a id="sec-app-b-2"></a>
<a id="sec-tree"></a>

### B.2. Connected pieces of a failed correction

Join qubits that share a check and let $\Delta_0\ge2$ bound the degree of this graph. Let $C$ be a minimum-weight correction and $E$ the true error. Each connected component of $\operatorname{supp}(E+C)$ commutes separately with every check, since a check cannot meet two distinct components. If $C$ fails, at least one component $H_0$ supports a nontrivial logical Pauli and hence $|H_0|\ge d$. Adding $(E+C)|_{H_0}$ to $C$ gives a candidate correction that agrees with $E$ on $H_0$ and with $C$ elsewhere. Minimality gives $\operatorname{wt}(C|_{H_0})\le\operatorname{wt}(E|_{H_0})$. The supports of these restrictions cover $H_0$, so at least half its sites are faulty.

For $k\le d$ with $s_{\min}=\lfloor k/(\Delta_0+1)\rfloor\ge1$, root a spanning tree of $H_0$. Repeatedly remove the subtree below a deepest vertex whose subtree has at least $s_{\min}$ sites. Each such subtree has size at most $1+\Delta_0(s_{\min}-1)$, because every child subtree has fewer than $s_{\min}$ vertices. Any nonempty final remainder has fewer than $s_{\min}$ vertices. Merge it into an adjacent removed piece. The merged size is at most $1+(\Delta_0+1)(s_{\min}-1)\le k$. Each connected piece has a measured marginal. To use the half-fault guarantee for the whole component, we take a product of scores over the pieces. For $X_i=\mathbf1_{\{E_i\ne I\}}$ and $\lambda=\tfrac12\log[(1-p)/p]$, assign to a piece $H$ the score

$$
Z_H=\exp\!\left(\lambda\sum_{i\in H}(2X_i-1)\right).
$$

On failure the product of the piece scores is at least one, so their sum is at least the number of pieces by the arithmetic–geometric mean inequality. There are at least $d/k$ pieces. For each fixed connected $s$-set $H$ with $s\le k$, calibration gives $\mathbb E_P Z_H=[2\sqrt{p(1-p)}]^s$. There are at most $n\Delta_0^{2(s-1)}$ such sets, since each is the vertex set of a walk that traverses its spanning tree twice. Markov's inequality for the sum of all scores with $s_{\min}\le s\le k$ proves Eq. [(7)](#eq-connected).

<a id="sec-app-b-3"></a>
<a id="sec-windows"></a>

### B.3. Finite-size separation

On the odd rotated patch let $I=e_*(Q)$ for i.i.d. depolarization at rate $p$. Let $J_k$ be the maximum risk under the joint promise in Eq. [(1)](#eq-joint), and $J_k^{\rm marg}$ the maximum when only the physical marginals through order $k$ are fixed. The decoder sees the syndrome in both cases, so $I\le J_k\le J_k^{\rm marg}$. For $b_d=(d+1)/2$ and fixed $d$, Appendix [B.4](#sec-app-b-4) proves $I=\Theta_d(p^{b_d})$ and $J_k^{\rm marg}=\Theta_d(p^k)$ as $p\downarrow0$ for $1\le k\le b_d$.

The joint promise controls statistics whose query sites depend on the syndrome. A nontrivial logical residual has odd parity on every transverse row. A product of residual counts on selected rows therefore bounds the failure indicator. Selecting windows with few correction edges makes this product vanish on more low-weight reference errors.

<a id="thm-windows"></a>

**Proposition B2 (Syndrome-dependent row bound).** On the odd rotated patch of distance $d\ge5$, put $m=\lfloor d/3\rfloor$, $b_d=(d+1)/2$ and $x=2p/3$. For $1\le j\le\min(k,m)$, let

$$
t_j=\min\left\{b_d,\left\lceil\frac{4jm}{m+j}\right\rceil\right\}.
$$

Then

<a id="eq-jointwindow"></a>

$$
J_k\le2\sum_{u=t_j}^{d^2}
\min\{d,2u/j\}^{j}\binom{d^2}{u}x^u(1-x)^{d^2-u}.
\tag{B4}
$$

For $d=5$ and $k\ge2$, the bound also holds with $j=2$ and $t_j=3$. In particular, $J_2=\Theta_d(p^{b_d})$ at $d=5,7,9$, and $J_1=\Theta_d(p^4)$ at odd $d\ge13$.

<a id="tab-joint"></a>

**Table B1. Finite-patch bounds at $p=10^{-4}$.** The lower bound assumes calibration of the physical pair marginals. The upper bound assumes calibration of each pair jointly with the full syndrome. Ratios use the underlying certificates before outward rounding. The last column is the lowest power of $p$ in Eq. [(B4)](#eq-jointwindow) at the given fixed distance.

| $d$ | $J_2^{\rm marg}$ lower | $J_2$ upper | $J_2^{\rm marg}/J_2$ lower | $t_2$ |
| :--- | ---: | ---: | ---: | ---: |
| 5 | $2.22\times10^{-8}$ | $1.226\times10^{-8}$ | $1.81$ | 3 |
| 7 | $1.58\times10^{-7}$ | $1.337\times10^{-10}$ | $1.18\times10^3$ | 4 |
| 9 | $1.50\times10^{-7}$ | $1.681\times10^{-12}$ | $8.92\times10^4$ | 5 |
| 11 | $1.40\times10^{-7}$ | $1.302\times10^{-11}$ | $1.07\times10^4$ | 5 |
| 13 | $1.43\times10^{-7}$ | $1.854\times10^{-13}$ | $7.73\times10^5$ | 6 |

Figure [B1](#fig-joint) illustrates the row selection and the resulting bounds. At $d=5$ the lower bound in Table [B1](#tab-joint) uses all straight $X$ columns and $Z$ rows in the uniform path construction of Appendix [B.4](#sec-app-b-4). Any two of these paths share at most one site, so each two-letter budget is charged at most once. The total risk contribution is $4d(p/3)^2$. At larger distances the lower bounds use verified overlapping packings. At $d=13$ these certificates give $J_2\le1.854\times10^{-13}$ and $J_2^{\rm marg}\ge1.43\times10^{-7}$.

<a id="fig-joint"></a>

![How the syndrome tightens a finite-size certificate.](figures/joint.png)

**Figure B1. Effect of the syndrome on finite-patch guarantees.** (a) Orange dots denote correction edges. Of three disjoint windows, the two with the fewest correction edges supply the dark middle rows used in the product witness. (b) Orange upward triangles give lower bounds on $J_2^{\rm marg}$ from physical pair marginals. Blue downward triangles give upper bounds on $J_2$ with joint syndrome calibration at $p=10^{-4}$. Each line joins two deterministic bounds at the same distance. At $d=13$ the separation exceeds five orders of magnitude.

<a id="sec-windowproof"></a>

#### Proof of Proposition B2 (syndrome-dependent row bound)

Consider the $X$ component. For $Z$ exchange rows and columns. Let $C$ be a fixed minimum-cardinality correction for the component syndrome, $A$ the actual fault set, and $F=A\mathbin{\triangle}C$. Write $f_i$ for the number of residual edges in row $i$. Every row of $F$ has the same parity, since opposite-type logical rows differ by stabilizers. This parity is odd precisely on component failure.

Make $m$ disjoint windows of three consecutive rows and ignore any leftover rows. Choose the $j$ windows with the fewest edges of $C$, breaking ties deterministically. Let $I_s$ be their middle rows at syndrome $s$. On failure, $Z_s=\prod_{i\in I_s} f_i\ge1$. At fixed $s$, expanding the product gives a sum of terms on $j$ distinct sites, with the correction and the sites fixed by $s$. The joint promise in Eq. [(1)](#eq-joint) fixes the expectation of each term multiplied by the indicator of $s$, so $Z_S$ has the same expectation under $P$ and $Q$.

Under $Q$, set $u=|A|$, so $|C|\le u$. If $u<b_d$, then $|F|\le2u<d$, and all row counts are even. A window with a nonempty middle row contains at least four residual edges. To see this, the middle row has at least two edges, and the detecting-graph edges of any interior row form a forest. Consecutive sites in that row share a check at alternating levels, and no check joins nonconsecutive sites of the row. The selected nonempty subset of this forest has an odd-degree endpoint, so syndrome cancellation requires a residual edge in a neighboring row. Its row count is even and therefore at least two. The selected windows contain at most $j|C|/m$ correction edges in total. Thus $Z_S>0$ with $u<b_d$ requires $4j\le u+j u/m$. In all cases $\sum_i f_i\le2u$ and $f_i\le d$, so the arithmetic–geometric mean inequality gives $Z_S\le\min\{d,2u/j\}^j$. Averaging over the binomial reference weight and summing both sector bounds gives Eq. [(B4)](#eq-jointwindow).

At $d=5$ take rows 1 and 3 in zero-based indices. If both are nonempty in a logically trivial residual, they contribute at least four edges, and the odd-endpoint argument forces at least two more in rows 0, 2 or 4. Hence $2u\ge6$. At $d=5,7,9$ the resulting pair bound has exponent $b_d$, which is sharp by $J_2\ge I$ and Appendix [B.4](#sec-app-b-4).

For $k=1$ and $d\ge13$, $t_1=4$. To attain this power at fixed $d$, take an interior straight logical $X$ column $L$. At each $i\in L$, let $A_i,B_i$ be the incident $X$ checks whose supports intersect only at $i$. On pure $X$ words identify supports with binary vectors and define

$$
\nu=\delta_L+\left(\frac d2-1\right)\delta_0
-\frac12\sum_{i\in L}(\delta_{A_i}+\delta_{B_i}-\delta_{A_i+B_i}).
$$

Every term has zero syndrome. The total mass vanishes, and so does each singleton marginal. The indicators of $A_i$ and $B_i$ minus the indicator of $A_i+B_i$ sum to twice the indicator of $i$. Thus $Q+\eta\nu$ is compatible for $k=1$ whenever it is nonnegative. Take $\eta=(p/3)^4(1-p)^{d^2-4}/d$ for $0<p<3/4$. Each negative atom is on a check of weight at most four, with reference mass at least $d\eta$, and the sum of the negative coefficients in magnitude is at most $d$. The identity and $L$ then each have mass at least $\eta$ at zero syndrome in distinct logical classes. Equation [(2)](#eq-bayes) gives risk at least $\eta$. $\square$

<a id="sec-app-b-4"></a>
<a id="sec-packing"></a>

### B.4. Completing the marginal-only witnesses

#### Uniform path allocations

Put $q_1=p/3$ and $b_d=(d+1)/2$. A pattern of $k$ specified nonidentity letters has reference mass $q_1^k$. Allocate mass $(2q_1)^k$ uniformly to words with $Y$ or $Z$ at every site of a shortest logical $X$ path and identity elsewhere. Each compatible $k$-letter pattern on the path uses exactly $q_1^k$. Multiplication by the logical interchanges $Y$ and $Z$ on the path, pairing equal masses at the same syndrome in different logical classes. The submeasure forces risk at least $(2q_1)^k/2$. The completion below yields a law for $p\le1/n$. Applying the completion independently on the $d$ disjoint columns instead gives a law for $p\le1/d$, and

<a id="eq-column"></a>

$$
\frac{1-[1-(2p/3)^k]^d}{2}\le J_k^{\rm marg}\le
\min\left\{\frac34,\frac{\binom{d^2}{k}}{\binom{b_d}{k}}p^k\right\},
\qquad 1\le k\le b_d,\quad p\le1/d.
\tag{B5}
$$

For the lower bound, reveal for each column whether it was drawn from the special submeasure, its two-word orbit if so, and its exact error otherwise. If at least one special column was selected, the total logical shift has a fair bit even after this extra information is revealed. For the upper bound, minimum-weight recovery succeeds below $b_d$ faults, and $\mathbb E\binom{W}{k}=\binom{d^2}{k}p^k$ by calibration, where $W$ is the total fault weight. Thus $J_k^{\rm marg}=\Theta_d(p^k)$ at fixed $d,k$ in the stated order range. For $I$, split a minimum logical into Pauli words of weights $b_d-1$ and $b_d$. They have the same syndrome and different logical classes, giving a lower bound of order $p^{b_d}$ by Eq. [(2)](#eq-bayes). The i.i.d. weight tail gives the matching upper bound.

#### Geometry

Index rows and columns from zero. Put an $X$ check on each unit square whose top-left coordinates sum to an even number and a $Z$ check on each other square. Add horizontal two-site $X$ checks beginning at odd columns on the top edge and even columns on the bottom. Add vertical two-site $Z$ checks beginning at even rows on the left and odd rows on the right. An $X$ column and a $Z$ row are complementary logical representatives. The quarter turn $(r,c)\mapsto(c,d-1-r)$ exchanges the two types. An interior square anchor $(r,c)$ maps to $(c,d-2-r)$, reversing its parity, and the two sets of half checks map onto one another.

In the $X$-fault graph, the interior vertices are $Z$ checks. A site in row $j$ labels a single edge from level $j$ to level $j+1$, with a missing detector replaced by the corresponding top or bottom terminal at level $0$ or $d$. The $Z$-fault graph uses columns in the same way. Away from the terminals the graph is simple, bipartite and of degree at most four. Two checks of the same type share at most one site, and every edge changes level by one. A syndrome-free component failure gives odd degree at both terminals, as can be seen by taking the overlap with a complementary boundary logical. It thus contains a simple terminal-to-terminal path. When distances between qubits are used below, two sites are adjacent if their edges share an interior detector. The terminals do not contribute to these distances.

#### Completing a packing

Give words of weight at least $k$ coefficients in units of $q_1^k$, requiring that their sum on every specified $k$-letter pattern be at most one. Complete each such cylinder by putting its deficit on the exact word of weight $k$. Descend through pattern sizes $j=k-1,\ldots,0$, assigning each deficit to the exact word. At step $j$ every strict extension uses at least one of the $3(n-j)$ further nonidentity letters. Each one-letter extension has already been assigned mass $q_1^{j+1}$. The deficit is therefore at least $q_1^j[1-(n-j)p]$, which is nonnegative for $p\le1/n$. The empty pattern normalizes the law, and inclusion–exclusion gives the marginals for patterns specifying identities. For one column replace $n$ by $d$. A witness at $p_0<3/4$ extends to $p_0\le p\le3/4$ by independent depolarization of rate $(p-p_0)/(1-4p_0/3)$. This preserves the required marginals at rate $p$. Composing this extra noise with any recovery gives a recovery for the original channel, so the optimal risk cannot decrease.

The finite packings also use concrete word pairs that differ by a shortest logical on their path. Each word has weight at least $k$ and coefficient one. For an $X$ path the ordered letters at a site are $(I,X),(X,I),(Y,Z)$ or $(Z,Y)$. The checker verifies the paths and the cylinder budgets, including overlaps between concrete pairs and uniform allocations. A uniform allocation uses a cylinder precisely when all its sites lie on the path and each specified letter belongs to the allocation's two-letter alphabet. In units of $q_1^k$, a uniform path contributes $2^{k-1}$ to the risk bound and a concrete pair contributes one. These contributions add even at coincident syndromes because each submeasure bounds the risk for every fixed recovery. At $d=11$ the certified coefficients are $126$ at $k=2$, $771$ at $k=3$ and $5{,}288$ at $k=4$.

<a id="sec-app-b-5"></a>
<a id="sec-dilute"></a>

### B.5. The one-site threshold at decreasing noise

We prove the one-probe assertion of Theorem [1](#thm-dilute) and the bulk bound in Eq. [(15)](#eq-css-bulk). In the lower bound a signed local measure makes a hidden logical shift possible at a rate proportional to $p^4$ per column. For the upper bound, the syndrome identifies sites where reference faults must occur in groups of at least four.

#### A local signed measure

For a target site $i$ in any column except the two outermost ones, the two incident $X$ checks $A,B$ meet only at $i$. This holds on the top and bottom edges as well, where one of the checks is a half check. For $Z$ the same statement holds away from the two outermost rows. On the union of the two check supports put

$$
\mu_i=\tfrac12(\delta_0+\delta_A+\delta_B-\delta_{A+B}).
$$

This signed measure has unit mass and is supported on stabilizers. Its projection onto site $i$ is the point mass at the target letter ($X$ or $Z$), and its projection onto any other site is the point mass at identity. At $i$ both checks act but their sum does not. At any other site at most one check acts, so the two terms carrying the nonidentity letter cancel.

Give each target, in each orientation, a private product factor $R_i$ on the two check supports. Its one-site law is $(1-\gamma)\delta_I+\gamma U$, where $U$ is uniform on the four Pauli letters. A site in the support of $R_i$ is within one lattice step of its target in maximum norm. There are therefore at most $D_0=18$ factors per site over both orientations. Take $\gamma=p/D_0$. Pad with independent one-site factors up to $D_0$ per site and add a residual product factor to obtain $Q$ as in Appendix [A](#sec-mechanism). The accumulated uniform fraction is $1-(1-\gamma)^{D_0}\le p<4p/3$.

Set

$$
\eta_0=\tfrac12(\gamma/4)^4,\qquad
\lambda=\min\{1/2,(d-2)\eta_0\},\qquad
\eta=\lambda/(d-2).
$$

With probability $\lambda$ choose a uniform interior column for a logical $X$ shift, and otherwise choose no column. Independently do the same with an interior row for $Z$. In each orientation the chosen line selects all its targets. Conditional on these choices, sample all factors independently. Use $R_i$ on selected targets. On the other targets use

$$
R_i'=\frac{R_i-\eta\,\mu_i*R_i}{1-\eta}.
$$

This factor has mass one. Since $R_i(x+A)$ and $R_i(x+B)$ are each at most $(4/\gamma)^4 R_i(x)$ pointwise, the positive part subtracted in the numerator is at most $\frac{\eta}{2}[1+2(4/\gamma)^4]R_i(x)\le R_i(x)$ for $\eta\le\eta_0$ and $0<\gamma\le1$. Sum all factors, including padding and the residual product factor, and then perform the chosen logical shifts.

To verify Eq. [(1)](#eq-joint), fix a probe site. For each factor record its syndrome before the final shifts and its letter at the probe. Add its target letter to the probe coordinate if the factor was selected and the probe is its target. The recorded syndromes still sum to the final syndrome because the complete shifts are logicals. The recorded letters sum to the final letter at the probe. At any nontarget probe the projection of $\mu_i$ onto the syndrome and letter is the identity point mass, so the joint record from that factor has the reference law conditional on either choice. At the target itself the selected record has the projection of $\mu_i*R_i$. The letter is translated and the syndrome coordinate is unchanged. The target is selected with probability $\eta$, and mixing its selected record with that of $R_i'$ restores the reference projection of $R_i$. Only one factor per orientation can be a target factor at the probe. The choices of row and column are independent, and the records of all other factors have fixed laws conditional on the choices. Summing proves joint calibration.

In the Pauli quotient by stabilizers, $R_i'$ and $R_i$ have the same pushforward, since $\mu_i$ is supported on stabilizers and has mass one. Thus the pretranslation quotient law is that of $Q$ conditional on every choice. The final syndrome and logical class have the reference law convolved in the class coordinate with independent Bernoulli$(\lambda)$ shifts of the two logical generators. On each syndrome the largest class probability is at most $(1-\lambda)^2$, the largest atom of the shift distribution. For recovery given the syndrome, Eq. [(2)](#eq-bayes) gives $J_1\ge1-(1-\lambda)^2$, with exact saturation at $\lambda=1/2$. Since $\eta_0=\kappa_1 p^4$ with $\kappa_1=1/[2(4D_0)^4]$, this gives an absolute multiple of $\min\{1,dp^4\}$ for $d\ge5$. Also $dp^4\ge1/\kappa_1$ implies saturation because $d-2\ge d/2$.

#### Charging a failure to faults far from violated checks

Consider one CSS sector under the hypotheses of Sec. [IV E](#sec-structure). Let $A$ be the actual binary fault set. Choose a common degree bound $\Delta_0\ge2$ for the two sector graphs. The ball bounds $V_0=1$ and $V_j=1+\Delta_0\sum_{h=0}^{j-1}(\Delta_0-1)^h$ for $j\ge1$ work in both graphs. Give a bulk site cost one if no site in its radius-$(s-1)$ ball is incident to a violated detecting check. Call these sites clean. Give all other sites cost zero and use a minimum-cost correction $C$ for the sector syndrome, breaking ties deterministically.

Under $Q$, a clean faulty site belongs to a connected set of $s$ distinct actual faults in its radius-$(s-1)$ ball. If its fault component has size below $s$, it lies in that ball and meets no violated check. A check that touches that component cannot touch a different fault component, so the component would itself be a nonempty zero-syndrome word of size below $s$ meeting the bulk, contrary to the hypothesis. If the component has size at least $s$, grow a connected set of $s$ faults from the site. The resulting necessary event has probability at most $\binom{V_{s-1}}s p^s$. For sites at mutual distances greater than $2(s-1)$ their corresponding balls are disjoint, and these necessary events are independent under $Q$. The count of ordered $k$-tuples of separated clean faulty sites has the same expectation under $P$ and $Q$. Cleanliness depends only on the syndrome, and the $k$ fault bits use $k$ letters. Its expectation is at most $(n\binom{V_{s-1}}s p^s)^k$.

Discard the syndrome event that some connected set of $B_{\rm bulk}$ bulk sites contains at least $B_{\rm bulk}/2$ zero-cost sites. Off this event a failed residual $A\triangle C$ has cost at least $B_{\rm bulk}/2$, by the bulk support hypothesis. Since $C$ costs at most as much as $A$, at least $B_{\rm bulk}/4$ actual faults are clean. If $B_{\rm bulk}\ge8 k V_{2(s-1)}$, then in a greedy selection of an ordered separated tuple each previous choice excludes at most $V_{2(s-1)}$ sites. At least $B_{\rm bulk}/8$ choices remain at every step, so the tuple count is at least $(B_{\rm bulk}/8)^k$. Markov's inequality gives the sector contribution to the first term of Eq. [(15)](#eq-css-bulk).

The discarded event has the same probability under $P$ and $Q$ because it depends only on the syndrome. Every zero-cost bulk site is within $s$ graph steps of a fault. A site within $s-1$ is incident to a violated check, which must touch a fault. The union of the radius-$s$ balls on a witnessing set has at most $V_s B_{\rm bulk}$ sites. At least $B_{\rm bulk}/(2V_s)$ of these sites must be faulty because a single fault accounts for at most $V_s$ of the zero-cost sites. Count the connected sets by rooted walks of length $2(B_{\rm bulk}-1)$ traversing their spanning trees. Under $Q$, fault bits in a given sector are independent across sites with fault probability at most $p$, so summing over possible fault subsets bounds the discarded probability by

$$
n\Delta_0^{2(B_{\rm bulk}-1)}2^{V_s B_{\rm bulk}}p^{B_{\rm bulk}/(2V_s)}.
$$

Thus $\zeta=1/(2V_s)$ depends only on the common graph degree bound and $s$. A logical failure implies failure in at least one sector, so the bounds add without requiring independence between sectors. The factor of two can be absorbed into $C_k$ and into the base constant of the second term in Eq. [(15)](#eq-css-bulk).

For the rotated patch, use the site graph of Appendix [B.4](#sec-app-b-4), which has degree at most six. Take as bulk the edges between levels $\lfloor d/4\rfloor$ and $\lceil3d/4\rceil$. A simple terminal path has a connected subpath crossing this bulk, hence a connected bulk subset of size $B_{\rm bulk}=\lfloor d/2\rfloor$. For all sufficiently large $d$, a component of fewer than four edges touching this bulk cannot reach a terminal. If it were syndrome free it would be a nonempty even subgraph of a simple bipartite graph, which requires at least four edges. Thus $s=4$. For fixed $k$, choose $p_0$ so that $Cp_0^{\zeta/2}\le1/2$, using $C$ from Eq. [(15)](#eq-css-bulk), and take $d$ large enough that $\zeta B_{\rm bulk}/2\ge4k$. The discarded term $n(Cp^\zeta)^{B_{\rm bulk}}$ is at most $n2^{-B_{\rm bulk}}p^{4k}=O_k((dp^4)^k)$ for every $0<p\le p_0$, since $n=d^2$ and $B_{\rm bulk}=\lfloor d/2\rfloor$. In particular, $J_1=O(dp^4)$ uniformly, and $J_1\le3/4$ gives the cap. $\square$

<a id="sec-app-b-6"></a>
<a id="sec-loop"></a>

### B.6. A two-row estimate with explicit constants

For finite patches, we can count the pieces of a reference residual instead of counting arbitrary connected sets. Use the minimum-cardinality correction of Appendix [B.3](#sec-app-b-3). The residual decomposes into edge-disjoint simple interior cycles and paths with terminal endpoints, allowing a return to the same terminal. Pair incident edges at each interior vertex and split off cycles at repeated interior vertices. Each piece can be toggled in the correction without changing the syndrome, so minimum cardinality requires at least half its edges to be actual faults. Under $Q$ this event on a specified piece of length $s$ has probability at most $z^s$, with $z=2\sqrt{x(1-x)}$ and $x=2p/3$ by the likelihood-factor bound of Appendix [B.1](#sec-app-b-1). On disjoint pieces these necessary events are independent.

Choose rows $i$ and $d-1-i$ for $0\le i<(d-1)/2$. Their residual count product bounds sector failure and has the same expectation under $P$ and $Q$. For $q_0=3z<1$ and $b=d-2i$, define

<a id="eq-rows"></a>

$$
\begin{aligned}
A_i&=12x^2+\frac19\sum_{\substack{s\ge6\\s\ {\rm even}}}q_0^s+
\frac13\sum_{s\ge2(i+1)}s q_0^s,\\
B_i&=\frac19\sum_{\substack{s\ge2b\\s\ {\rm even}}}s q_0^s+
\frac13\sum_{s\ge d}s^2 q_0^s,\\
J_2&\le \min_i\,2\big[(d A_i)^2+d B_i\big].
\end{aligned}\tag{B6}
$$

To check the constants, fix an edge and an orientation for it. The interior detector graph embeds in a square lattice in diagonal coordinates, including the side half checks. The edge belongs to at most two interior squares, each requiring at least two faults and hence having probability at most $6x^2$. Longer interior cycles have even length and at most $3^{s-2}$ choices. Grow without immediate reversal from the fixed edge, leaving the closing step fixed. Terminal paths through the edge have at most $s\,3^{s-1}$ choices, by fixing its position and growing in both directions with no internal terminal. A terminal path through either selected row has length at least $2(i+1)$, whether it joins the two terminals or returns to the nearer one. Thus the sum of necessary-event bounds for disjoint pieces containing two specified edges, one from each row, is at most $A_i^2$. Summing over the $d^2$ edge pairs gives $(dA_i)^2$.

For a common piece, an interior cycle visiting both rows spans at least $b$ levels and returns, so it has length at least $2b$. A common terminal path has length at least $d$. If it returns to one terminal it must reach at least $d-i$ levels away before returning. Fix the edge in the first row and allow at most $s$ choices of the second edge on the piece. This gives $B_i$ per first-row edge. The two sectors give the factor two in Eq. [(B6)](#eq-rows).

<a id="sec-app-b-7"></a>
<a id="sec-interpolate"></a>

### B.7. An explicit correlated alternative at finite distance

Let $1\le k<d/2$, $0<p<3/4$, and fix a straight logical $X$ column $L$. Write $G$ for the binary matrix with $X$ generators as rows. A binary parity probe $v$ of weight at most $k$ sees a stabilizer combination with coefficient vector $y$ through the character $(-1)^{y\cdot Gv}$. Prescribe $f(Gv)=(-1)^{v\cdot L}$. If $Gv=Gv'$, then the pure $Z$ word $v+v'$ commutes with every check and has weight at most $2k<d$. It is therefore a stabilizer and commutes with $L$, making the prescription consistent.

Let $\mathcal D$ contain all subsets of the unions of generator lists of at most $k$ sites. Identify binary indices with their supports and extend $f$ by one at unspecified indices in $\mathcal D$. On this downward-closed family write $f(U)=\sum_{T\subseteq U}c_T$ by inclusion–exclusion, with $|c_T|\le2^{|T|}$. The function $\mathbf1_{\{T\subseteq U\}}$ is the Fourier transform of $\mathop{*}_{j\in T}(\delta_0-\delta_{e_j})/2$ on coefficient vectors. Sum these signed measures with weights $c_T$ and push forward by $y\mapsto G^{\mathsf T}y$ to obtain a signed stabilizer measure $\sigma$. Its mass is $f(\varnothing)=1$ and its projection on every allowed query agrees with $\delta_L$ by Fourier inversion. Each site touches at most two $X$ checks, so a union of lists of $j$ sites contributes at most $3^{2j}$ to the sum, giving

$$
\|\sigma\|_1\le\sum_{T\in\mathcal D}2^{|T|}
\le D_k=\sum_{j=0}^k\binom{d^2}{j}9^j.
$$

Every physical word in the sum has weight at most $6k$. To see this, assign its selected generators to the at most $k$ sites whose lists cover them. At a site with two assigned checks, the checks cancel on that site, leaving weight at most six. Set $\theta=[p/(3(1-p))]^{6k}/D_k$ and define

$$
P=Q+\theta\, Q*(\delta_L-\sigma).
$$

This law has unit mass and is nonnegative. Indeed, translating $Q$ by a word of weight at most $6k$ increases its density by at most $[3(1-p)/p]^{6k}$ pointwise. Since every shift is syndrome free, equality of the projected signed measures implies joint calibration after convolution with $Q$. Modulo stabilizers the effect is an independent Bernoulli$(\theta)$ logical translation. Because $\theta\le1/2$, Eq. [(2)](#eq-bayes) gives $J_k\ge\theta$.

For a separate lower bound on $I$, pair every word having exactly $b_d$ letters $X$ and $d-b_d$ identities along $L$ with its translate by $L$, holding the off-path letters fixed. These pairs are disjoint. The smaller reference masses sum to $\binom d{b_d}(p/3)^{b_d}(1-p)^{d-b_d}$. Each pair has one syndrome and two distinct logical classes, so every recovery loses at least that much mass in total.

<a id="sec-app-b-8"></a>
<a id="sec-sharp"></a>

### B.8. The cost of a local segment

To prove Eq. [(4)](#eq-patch-menu), we retain the positions of the clean faults along a failed path. There are absolute constants $C,c,p_0>0$ such that

$$
J_k\le d(Cp^4)^k,\qquad 1\le k\le cd,\quad 0<p\le p_0,
$$

for all sufficiently large odd $d$. A menu of at most $d^2C^k$ query sets of diameter at most $Ck$ in the site graph suffices when the syndrome is available on every execution.

Use the clean-site cost from Appendix [B.5](#sec-app-b-5) with $s=4$, now discarding only the first and last four rows in the $X$ sector (columns in the $Z$ sector). A component of fewer than four edges meeting the bulk cannot reach a terminal. Because the interior detector graph is simple and bipartite, such a component with zero syndrome would contain a cycle of length at least four. Thus a clean bulk fault under $Q$ still requires four actual faults in its radius-three ball.

On failure, the residual of the minimum-cost correction contains a simple terminal path $P$ of length $t\ge d$. For $d\ge16$, this path has at least $t/32$ bulk edges. If $t\le16d$, it visits at least $d-8\ge d/2$ bulk rows. If $t>16d$, at most $8d<t/2$ of its edges can be outside the bulk. Call a zero-cost bulk edge dirty, and discard syndromes admitting any simple terminal path with at least $t/64$ dirty bulk edges, where $t$ is the length of the path. Each dirty edge has a fault within distance four. A given witnessing path therefore requires at least $t/(64V_4)$ faults among at most $V_4t$ sites. Counting paths starting at either terminal with at most $2d$ first edges and at most three choices at each interior step, the probability of the discarded event in either law is at most

$$
2d\sum_{t\ge d} \big[3\cdot 2^{V_4}p^{1/(64V_4)}\big]^t.
$$

The equality of the event probabilities follows from joint calibration with the empty query. Put $\beta=1/(64V_4)$ and choose $0<p_0<3/4$ with $3\cdot2^{V_4}p_0^{\beta/2}\le1/2$. Take $c\le\beta/8$. For $t\ge d$, $k\le cd$ and every $0<p\le p_0$, each summand is at most $2^{-t}p^{4k}$. The discarded probability is thus at most $4d\,2^{-d}p^{4k}$.

On the remaining syndromes $P$ has cost at least $t/64$. Toggling it in the correction is feasible. The true and correction bits are complementary on $P$, and minimality requires at least half of its clean edges to be true faults. There are therefore at least $t/128$ clean bulk faults on $P$ itself. Cut the path into consecutive segments of length at most $L=512V_6 k$, decreasing $c$ if necessary to ensure $L\le d$. There are at most $2t/L$ segments. Those with fewer than $k V_6$ clean actual faults account for at most $t/256$ such faults. At least $t/(256L)$ segments remain, each admitting $k$ clean actual faults at mutual site-graph distances greater than six. At each greedy step at most $V_6$ sites are excluded by a previous choice.

Count all simple oriented segments of length at most $L$ with no internal terminal, and all separated $k$-subsets on each segment whose sites are clean bulk faults. The count is at least $d/(256L)$ on the failure event under consideration. There are at most $2d^2\sum_{j=1}^L3^{j-1}2^j$ candidate terms per sector, each testing only the syndrome and the $k$ letters of its subset. Under $Q$, disjoint radius-three balls bound the expectation of each term by $[\binom{V_3}4p^4]^k$. Transfer the expectation to $P$ and apply Markov's inequality at $d/(256L)$. Because $L$ is a fixed multiple of $k$, the segment count and the factor $256L$ can be absorbed into $C^k$. Adding the discarded probability and the second sector proves the stated bound. The union of the candidate subsets is the required menu. It has at most $d^2C^k$ sets and diameter at most $L$ per set, since consecutive segment edges share an interior detector. At order two the menu has $O(d^2)$ nearby pairs. The scale $d$ in Eq. [(4)](#eq-patch-menu) comes from dividing the $O(d^2)$ spatial placements by the order-$d/k$ witnesses on a failed path. $\square$

<a id="sec-app-b-9"></a>
<a id="sec-paircross"></a>

### B.9. Pairwise independent crossings

Let $0<a\le1/2$. In a rectangle with $W\ge1$ columns and $1\le H\le2W$ rows there is a law of pairwise independent Bernoulli$(a)$ vertex flags for which a marked nearest-neighbor path joins the first and last rows with probability at least $392^{-1}\min\{1,Wa^2\}$. The crossing occurs almost surely if $W\ge4\lceil6/a\rceil^2$. The construction for $W\ge2\lceil6/a\rceil$ works for any positive height.

For $H\ge2$ this order is sharp. A crossing uses a vertical edge across the first row boundary, and the endpoints of each such edge are both marked with probability $a^2$. The union bound gives $\min\{1,Wa^2\}$. The bound is uniform as $a$ tends to zero. For fixed-density crossings under limited independence, see section 4.6 of Ref. [34](#ref-34).

Set $w=\lceil6/a\rceil$ and $b=2/w$. Suppose first that $W\ge2w$. Divide the columns into $m=\lfloor W/(2w)\rfloor$ complete slabs of width $2w$, and fill the leftover columns independently at rate $a$. In each slab index the rows and columns from zero and put $r=\max\{0,\lceil(H-2w)/w\rceil\}$. For $0\le t\le r$, a vertical tile covers rows $tw,\ldots,(t+2)w-1$ in the $w$ columns of parity $t\bmod 2$. The columns are its lanes. For $1\le t\le r$, a horizontal tile covers the overlap rows $tw,\ldots,(t+1)w-1$ across all $2w$ columns. The rows are its lanes. Each tile has $w$ lanes of length $2w$. Sample the last vertical tile at full length and then discard flags beyond the rectangle. Every horizontal tile is inside the rectangle. The horizontal tiles are disjoint and consecutive vertical tiles use disjoint column parities, so a vertex has at most one tile flag of each orientation.

We use two tile laws. Under $G$, draw $K\in\{1,2,4\}$ with probabilities $\frac23(1-2/w),\frac2w,\frac13(1-2/w)$, respectively. Mark a uniform $K$-subset of lanes in full. A flag has mean $b$, and flags on different lanes have product expectation $b^2$, since $\mathbb E K=2$ and $\mathbb E[K(K-1)]=4(1-1/w)$. Distinct flags on one lane have covariance $b(1-b)$.

Under the compensating law $F$, sample lanes independently. On a lane choose a uniform four-subset with probability $u=(2w-1)\rho/(1-\rho)$, and use independent Bernoulli$(b)$ flags with probability $1-u$, where $0\le\rho\le1/(2w)$. Then $u\in[0,1]$. A uniform four-subset of $2w$ sites has flag mean $b$ and covariance $-b(1-b)/(2w-1)$ at distinct sites. The covariance on one lane under $F$ is therefore $-\rho b(1-b)/(1-\rho)$. Flags on different lanes have product expectation $b^2$ under both laws.

Choose at most one exceptional slab, with probability $\rho=\min\{1/(2w),1/m\}$ for each slab. Conditional on the chosen index, or on choosing none, sample all tiles independently, using $G$ in the exceptional slab and $F$ elsewhere. At each vertex take the OR of its tile flags and an independent extra coin whose rate raises the conditional mean to $a$. This is possible because the conditional mean before the extra coin is at most $2b\le2a/3$. The adjustment depends only on the number of incident tiles and is the same in either slab state.

Two distinct vertices can share at most one lane, since a shared vertical lane fixes their column and a shared horizontal lane fixes their row. Conditional on the exceptional index, their tile flags factor across tiles. In a common tile on different lanes the two flags are independent under either tile law. If the vertices share a lane, the other tile flags and extra coins still factor and have the same laws in both slab states. Averaging the shared-lane pair gives covariance $\rho b(1-b)+(1-\rho)[-\rho b(1-b)/(1-\rho)]=0$ at common mean $b$. Thus all flags entering one vertex's OR are jointly independent of the flags entering the other vertex's OR after averaging. For sites in different slabs, conditional independence and the common conditional mean $a$ give the same conclusion for the outputs. The vertex flags are pairwise independent at rate $a$.

Every $G$ tile supplies a marked full lane. Choose one marked column from each vertical tile in an exceptional slab and one marked row from each horizontal tile. The chosen row meets both chosen columns of the adjacent vertical tiles in their overlap. The first and last chosen columns meet the first and last rows, including when the last tile is truncated. Their union contains a crossing. Its probability is at least $m\rho=\min\{1,m/(2w)\}$, which is one for $W\ge4w^2$. Since $m\ge W/(4w)$ and $w\le7/a$, the same expression is at least $392^{-1}\min\{1,Wa^2\}$.

If $W<2w$, pad the height to $4w$, possible since $H\le2W$. Sample columns independently. With probability $1/(4w)$ set the entire column equal to a common Bernoulli$(b)$ bit, and otherwise mark a uniform eight-subset. The mean in both branches is $b$, and the covariances at distinct sites are $b(1-b)$ and $-b(1-b)/(4w-1)$, respectively. The mixture is pairwise independent. Keep the first $H$ rows and OR with independent coins of rate $(a-b)/(1-b)$ to reach the marginal $a$. Each column crosses on its common-bit branch when that bit is one, an event of probability $b/(4w)=1/(2w^2)$. At least one column then crosses with probability at least $1-(1-1/(2w^2))^W\ge W/(4w^2)\ge Wa^2/196$, using $W/(2w^2)\le1$. This proves the claimed bound for all $W,H$.

<a id="sec-app-b-10"></a>
<a id="sec-pairlower"></a>

### B.10. Hiding a logical translation from two probes

We first construct a hidden $X$ shift. Use the check coordinates of Appendix [B.4](#sec-app-b-4). Take as tiles the $X$ checks with both anchor coordinates even and $4\le c\le d-6$, including the bottom half checks anchored at row $d-1$. The tile supports are disjoint. They form a rectangle with $W=(d-9)/2$ columns and $H=(d+1)/2$ rows, so $W\ge d/4$ and $H\le2W$ for odd $d\ge19$.

To embed a crossing, note that horizontally or vertically adjacent tiles have nearest-neighbor data sites across their interface. This holds at the last vertical interface because the bottom half check covers the same two columns as the check immediately above it. Each tile's support is connected and the union of a top-to-bottom tile crossing therefore contains a nearest-neighbor data path between rows $0$ and $d-1$. Every step of that data path joins sites whose edges in the $X$-fault graph share a detector or a terminal. Indeed, a horizontal step off the top and bottom rows borders one $Z$ square, and a step in either boundary row shares the terminal. A vertical step stays away from the side boundaries and borders one $Z$ square. Thus the data-path edges form a connected subgraph incident to both terminals. Take a simple terminal-to-terminal path in it, as in Appendix [D.1](#sec-band). Its edge set gives a syndrome-free logical $X$ word $L_X$ entirely supported on active tiles. Its overlap with the top boundary $Z$ row is odd. Choose the tile crossing and the representative deterministically from the flags. The $Z$ construction is obtained by a quarter turn and exchange of the Pauli axes.

Figure [B2](#fig-tile) relates the tile geometry to the local correction.

<a id="fig-tile"></a>

![Overlapping strips, two probes sharing a check, and the Fourier response of their correction.](figures/crossing.png)

**Figure B2. Active-tile crossings and the same-tile parity correction.** (a) Each dot represents a disjoint physical check. Marked columns in successive strips occupy alternating parities (blue), with marked horizontal lanes joining them in the overlaps (orange). (b) The fair stabilizer coin of tile $T$ cancels in the parity of the two circled sites. The remaining incident checks are $A$ and $B$. (c) The signed measure $F_u$ has unit Fourier response at $u=\{A,B\}$. At a measured four-check index containing $u$, each of the two extra neighbors contributes $-1/2$, so the response vanishes. The negative atoms of $F_u$ have Pauli weight at most eight, and positive atoms can have weight ten.

#### The only discrepancy

Use the disjoint-support factorization of Appendix [A](#sec-mechanism) on this family of checks, with common activation probability $a$. Replace the independent flags by those of Appendix [B.9](#sec-app-b-9), leaving the active check coins independent and fair. Two sites meet at most two tiles, so this replacement alone preserves the queried letter marginals of the tile factor. Its syndrome is always zero. When a crossing exists, independently add $L_X$ with probability one half.

Write $G$ for the matrix of all $X$ checks. For a binary parity probe $v$ supported on at most two sites set $U=\operatorname{supp}(Gv)$. This index determines the character on the stabilizer coins. It also determines the logical sign $(-1)^{v\cdot L_X}$ for each flag realization. If two probes have the same index, their difference is a pure $Z$ word of weight at most four commuting with every check. For $d>4$ it is a stabilizer and commutes with every representative of logical $X$. In particular aliases of an index have identical responses before and after the shift.

On a crossing, a negative logical sign requires at least one probed site in $L_X$. The tile containing that site is active. Unless a second probed site lies in the same tile, the tile's fair coin makes the character average zero in both laws. When both sites are in the tile, its fair coin cancels from the parity. Each site touches the tile and one outside $X$ check. The two outside checks are distinct, because two checks of the same type meet at most once. Neither belongs to the disjoint tile family. Thus the only possible changed indices are pairs $u=\{A,B\}$ of such outside checks. The tile factor's character at $u$ is initially one, and after the shift it equals $1-\eta_u$, where $\eta_u$ is the probability of a crossing with negative logical sign at this index. All probes with index $u$ share the sign. Choose one same-tile representative whose tile must lie on the chosen crossing if the sign is negative. Since the crossing visits at least two tiles, the tile must have an active neighbor. Pairwise independence and at most four neighbors give

$$
0\le\eta_u\le4a^2.
$$

#### A signed stabilizer measure for one character

For a set of checks $T$ write $D_T=\mathop{*}_{j\in T}(\delta_0-\delta_{G_j})/2$, where $G_j$ is the physical check word. Its character at $U$ is $\mathbf1_{\{T\subseteq U\}}$. Join two $X$ checks when they meet at a site, and let $N(u)$ be the union of the neighbors of $A$ and $B$, excluding $A,B$. Define the zero-mass measure

$$
F_u=D_u-\frac12\sum_{j\in N(u)}D_{u\cup\{j\}}.
$$

We show that $\widehat F_u(U)=\mathbf1_{\{U=u\}}$ among the measured indices. The graph of $X$ checks is bipartite by row parity of their anchors, including the half-check rows $-1$ and $d-1$. Two incident $X$ checks meet across one row of anchor separation. The checks $A,B$ are neighbors of a common tile, so they have the same color and cannot be the incidence list of one site. Neither is the unique check at any degree-one site. Those sites lie on the extreme columns, whereas the side margin ensures that $A$ and $B$ miss both columns.

Every measured index is the symmetric difference of at most two lists of size one or two. A three-element index must be the disjoint union of a one-element and a two-element list. It cannot contain $u$, since neither $A$ nor $B$ can be the singleton and the two cannot form an incident pair. A four-element index containing $u$ must consist of two disjoint two-element lists, pairing $A$ and $B$ with distinct neighbors. Exactly two members of $N(u)$ occur in that index, and their contributions cancel the first term. For indices of size at most two the claimed value follows directly.

Each check has at most four neighbors, hence $\|F_u\|_1\le1+|N(u)|/2\le5$. The coefficient of the full three-check word in $D_{u\cup\{j\}}$ is $-1/8$, so its coefficient in $-D_{u\cup\{j\}}/2$ is positive. Such terms can produce weight-ten atoms. For example, choose opposite diagonal neighbors $A,B$ of an interior tile $T$, then take the next check $C$ beyond $A$ on that diagonal, all of weight four. Only $A$ and $C$ overlap among $A,B,C$. Their product has weight $12-2=10$ and enters through $-D_{u\cup\{C\}}/2$. Any physical word whose net coefficient is negative must receive a negative contribution from a term using at most two checks. Its weight is therefore at most eight, including when distinct terms yield the same physical word.

#### Positivity and the full syndrome

For each distinct candidate index $u$, allocate a private product factor $R_u$ on the sites touched by $u\cup N(u)$, with one-site law $R=(1-\gamma)\delta_I+\gamma U_4$, where $U_4$ is uniform on the four Pauli letters. Replace it by

$$
R'_u=R_u*\left(\delta_0+\frac{\eta_u}{1-\eta_u}F_u\right).
$$

Its mass is one. For $0<\gamma\le1$, translating $R_u$ by a word of weight at most eight increases its pointwise density by at most $(4/\gamma)^8$. Only negative atoms of $F_u$ can reduce $R_u$, so $5\,[4a^2/(1-4a^2)]\,(4/\gamma)^8\le1$ suffices for positivity. In particular, take $a=(\gamma/4)^4/10$. The left-hand side is then $(1/5)/(1-4a^2)<1$, and the same $a$ meets the constraint for check weight at most four in Appendix [A](#sec-mechanism).

The number of factors touching any site is bounded independently of $d$. For one orientation, a site touches at most two checks, and any private factor containing it comes from a tile within two check-graph steps of one of those checks. There are at most $2(1+4+4^2)$ such tiles, and each supplies at most six candidate indices. Including one disjoint tile layer per orientation, we can take $D_*=512$ to bound the total incidence over the two orientations. Set $\gamma=p/D_*$. In the reference factorization use $R_u$ for the private factors and split the tile layers as in Appendix [A](#sec-mechanism). Pad to $D_*$ factors per site and add the residual product law. The accumulated uniform fraction $1-(1-\gamma)^{D_*}$ is at most $p<4p/3$, so the residual exists. Keep the padding and tile backgrounds unchanged when replacing the private factors and tile laws.

At a changed index $u$, the translated tile coefficient is the original Fourier coefficient times $1-\eta_u$, and the coefficient of $R'_u$ is that of $R_u$ times $1/(1-\eta_u)$. Every private correction leaves the other measured indices unchanged. For a joint character $\chi(S)\psi(E_K)$, adding any of these stabilizer words or logical shifts leaves $\chi(S)$ fixed. The multipliers are therefore the same for every syndrome character $\chi$. A general character $\psi$ on up to two Pauli letters restricts to a binary parity on a subset of the queried sites for a pure $X$ shift and likewise for a pure $Z$ shift. This includes probes along different Pauli axes at the two sites. Within each sector the private factor cancels the multiplier from the logical shift. The two sectors are modified independently. Fourier inversion then gives Eq. [(1)](#eq-joint) for each syndrome and full letter tuple.

In the quotient by stabilizers, each private factor retains its reference law because $F_u$ is supported on stabilizers and has mass zero. The backgrounds are independent of the crossing events, and tile coin flips act trivially in the quotient. The syndrome and logical class therefore have the reference law convolved in the logical coordinate with independent shifts of the two logical generators. Their probabilities $\lambda_X,\lambda_Z$ equal half the respective crossing probabilities, so the largest conditional class probability is at most $(1-\lambda_X)(1-\lambda_Z)$. Since $a=\kappa_2p^4$ with $\kappa_2=1/[10(4D_*)^4]$ and $W\ge d/4$, Appendix [B.9](#sec-app-b-9) gives $J_2\ge c'\min\{1,dp^8\}$ for an absolute $c'>0$. The sufficient condition $da^2\ge784$ ensures $W\ge4\lceil6/a\rceil^2$, since $\lceil6/a\rceil\le7/a$. Both crossing probabilities are then one and $J_2=3/4$. With these explicit constants the condition is $dp^8\ge784/\kappa_2^2\simeq2.43\times10^{31}$, so at $p=0.003$ it guarantees erasure at distances above approximately $3.70\times10^{51}$. This scale comes from the sufficient condition of this construction. The lower bounds here and in Appendix [B.5](#sec-app-b-5), together with the upper bound in Appendix [B.8](#sec-app-b-8), prove Theorem [1](#thm-dilute). $\square$

#### Explicit finite-distance bound

A two-column construction gives a direct finite-distance check on the exponent. For odd $d\ge11$, use only columns 4 and 5 with their $m=(d+1)/2$ disjoint tiles $T_i$. Let $H$ be the law of a deterministic logical shift down column 4 plus independent fair toggles of these tiles. On every pair the toggles alone agree with the signed measure

$$
\sigma_0=\delta_0+\sum_i B_i+\sum_{i<j}B_i*B_j,\qquad
B_i=(\delta_{T_i}-\delta_0)/2.
$$

Indeed, higher terms of the convolution expansion vanish on every character of at most two sites because the tiles are disjoint. The deterministic logical changes only the same-tile characters identified above, now from $1$ to $-1$. Thus subtracting $2F_u$ once per distinct affected index gives a signed stabilizer measure $\sigma$ matching $H$ on every measured character. There are at most $6m$ such indices. Hence $\|\sigma\|_1\le B=1+61m+\binom m2$. Any positive atom of $\sigma$ has weight at most eight. This holds on every term of $\sigma_0$ and on each positive atom of $-2F_u$.

For $0<p<3/4$, define the law

$$
Q+\theta Q*(H-\sigma),\qquad
\theta=\frac{[p/(3(1-p))]^8}{B}.
$$

It has mass one and is nonnegative by the pointwise ratio bound of Appendix [B.7](#sec-app-b-7), applied to the positive atoms of $\sigma$. All shifts have zero syndrome, so the law has the required joint marginals. On the logical quotient it is a mixture of the reference and its translation by a fixed nontrivial logical, with weights $1-\theta$ and $\theta\le1/2$. Thus $J_2\ge\theta$. At $d=61$ and $p=0.003$ this gives $J_2>4.34\times10^{-28}$. At any fixed odd $d\ge11$ this is a lower bound of order $p^8$ as $p\downarrow0$. Appendix [B.11](#sec-app-b-11) identifies the distances for which it matches the row-bound exponent, and the rectangle construction gives the uniform factor of $d$.

<a id="sec-app-b-11"></a>
<a id="sec-exactpairs"></a>

### B.11. Exact small-patch optimization

For each syndrome $s$, translate by a representative to label its $4^{\ell}|\mathcal S|$ Pauli words, with $\mathcal S$ the stabilizer group. Let $A_s$ be the matrix of constant, single-letter and pair-letter indicator functions on the original physical letters of those words. For single and pair indicators use only nonidentity letters. Indicators with identities follow by subtraction. Let $B_s$ sum words within each logical class, and put $b_s=A_sQ_s$, where $Q_s$ contains the unnormalized reference masses. The least possible optimal success contribution at this syndrome and its dual are

$$
\begin{aligned}
t_s^*&=\min\{t:A_s z=b_s,\ B_s z\le t\mathbf1,\ z,t\ge0\}\\
&=\max\{b_s^\top y:A_s^\top y\le B_s^\top v,\ v\ge0,\ \mathbf1^\top v\le1\}.
\end{aligned}
$$

The forms agree by finite linear programming duality, with $y$ unrestricted. The entries of $z$ are candidate joint masses at syndrome $s$, and $t$ bounds its largest class mass. The constant row fixes the mass of each syndrome, so the constraints separate and Eq. [(2)](#eq-bayes) gives $J_2=1-\sum_s t_s^*$. For $d=3$ there are 256 syndromes, 1,024 words per syndrome, and 352 indicator rows before removing dependencies. With the dependence on $p$ displayed, the exact results are

$$
\left(J_2(3/20),J_2(3/10),J_2(3/7)\right)=\left(\frac{595669913}{3000000000},\;
\frac{11997779}{23437500},\;
\frac{141592121}{201768035}\right).
$$

At each of these three rates, rational primal and dual witnesses certify the answer for every syndrome. The verifier reconstructs the indicator rows from the physical code and checks feasibility and equality of objectives by integer arithmetic. Separately, enumeration at $d=11,13,17,21,25$ checks 882 local character corrections against all single and pair moments.

For fixed odd $d\ge45$ one has $m=\lfloor d/3\rfloor\ge15$ and $t_2=8$ in Appendix [B.3](#sec-app-b-3). Thus Eq. [(B4)](#eq-jointwindow) gives $J_2\le C_d p^8$ and the two-column construction gives $J_2\ge c_dp^8$. For the finitely many such distances below the cutoff of Appendix [B.8](#sec-app-b-8), these size-dependent constants can be absorbed into absolute constants in the bounds with $\min\{1,dp^8\}$. The corresponding one-probe claim at these distances follows from Appendix [B.5](#sec-app-b-5) and the $t_1=4$ bound in Appendix [B.3](#sec-app-b-3). This extends Eq. [(3)](#eq-patchrates) to odd $d\ge45$. At $d=5,7,9$, the separate fixed-distance pair exponent is $b_d$, as shown in Appendix [B.3](#sec-app-b-3).

<a id="sec-app-b-12"></a>

### B.12. Proof of Corollary 1

**A hidden column.** If $P$ satisfies Eq. [(1)](#eq-joint) at order $j$, it reproduces the whole adaptive transcript under $Q$, by conditioning successively on the past. Coverage on a maximizing law in Eq. [(2)](#eq-bayes) gives $R_j\ge J_j$. To see the additional cost of sampling, draw a word from $Q$ and, independently with probability $\eta\le1/2$, multiply it by $X$ on a uniformly chosen column. Call the resulting law $P_\eta$. All columns represent the same nontrivial logical Pauli and have zero syndrome. At each syndrome the new class distribution is the old one convolved with a two-point distribution of largest mass $1-\eta$. Hence $e_*(P_\eta)\ge\eta$.

Couple the two experiments by fixing the $N$ reference words and the auditor's coins. The reference queries touch at most $j$ columns in each run. If every added column misses those queries, all answers and all subsequent choices agree, even for adaptive queries. The conditional probability of this event is at least $(1-\eta j/d)^N$. Consequently, for every $u<\eta$,

$$
\Pr_{P_\eta}(U\le u)\ge (1-\eta j/d)^N\Pr_Q(U\le u).
$$

Take $\eta=\min\{1/2,d\log(1/\alpha)/(4jN)\}$. Since $\log(1-x)\ge-2x$ for $0\le x\le1/2$, the prefactor is at least $\sqrt{\alpha}$. If $\Pr_Q(U\le u)\ge1-\alpha$, the left side exceeds $\alpha$, contradicting coverage. Combining $R_j\ge\eta$ with Theorem [1](#thm-dilute) gives the lower bound.

**A local test.** Use the bulk and the minimum-cost sector corrections of Appendix [B.8](#sec-app-b-8). We describe a binary alarm with probability $\theta_P$ satisfying

$$
e_*(P)\le A_j\theta_P\quad\text{for every }P,\qquad
\theta_Q=O(p^{4j}),\qquad A_j=O(d).
$$

First test the syndrome in both sectors. Raise the alarm if some simple segment of $h=\lceil\log d\rceil$ edges with no internal terminal contains at least $h/128$ dirty bulk edges. Any simple terminal path of length $t\ge d$ can be covered by at most $\lceil t/h\rceil\le2t/h$ such segments, using the last $h$ edges as the final segment if a remainder is left. In the absence of an alarm it has fewer than $t/64$ dirty bulk edges. The number of candidate segments is $O(d^2 3^h)$ per sector, polynomial in $d$. As in Appendix [B.8](#sec-app-b-8), each dirty edge requires a fault within four steps. A radius-$r$ ball contains at most $V_r=(2r+1)^2$ sites since a step changes either grid coordinate by at most one. A triggering segment needs at least $h/(128V_4)$ distinct faults among at most $hV_4$ sites. Under $Q$ the syndrome alarm therefore has probability at most

$$
C d^2\left(3\cdot 2^{V_4}p^{1/(128V_4)}\right)^h=O(p^{4j}).
$$

Indeed, choose $p_0$ with $3\cdot2^{V_4}p_0^{1/(256V_4)}\le e^{-3}$ and take $d$ large enough that $h/(256V_4)\ge4j$. This choice establishes uniformity, although the resulting constants are very large.

If the syndrome test is negative, choose one sector and one site uniformly and independently. For $j=1$, report an alarm if the site is a clean bulk fault in that sector. For $j=2$, choose the second site by adding a uniform offset from $\{-L,\ldots,L\}^2$, where $L=512V_6$. If the offset has maximum norm at most six or takes the second site outside the patch, report no alarm. Otherwise report an alarm if both are clean bulk faults. The accepted bulk sites are at most $2L$ graph steps apart by taking horizontal and vertical steps within the bulk. The query coins are independent of the word. Under $Q$, each selected clean fault requires four faults within radius three, and the two balls are disjoint by the offset test. The probability of a probe alarm is at most $[\binom{V_3}{4}p^4]^j$.

To check detection, fix any word on which the correction fails without a syndrome alarm. In a failing sector some residual terminal path contains at least $t/128$ clean actual faults by Appendix [B.8](#sec-app-b-8). For $t\ge d\ge L$, cut this path into at most $2t/L$ pieces of length at most $L$. Together, the pieces containing at most $V_6$ such faults account for at most $2tV_6/L=t/256$ of them. In each more populated piece, every clean fault has a partner at maximum-norm distance greater than six, since a square of radius six contains at most $V_6$ sites. The offset has maximum norm at most $L$ because both sites lie on the same piece. Thus at least $d/256$ first sites work, each with at least one suitable offset among $V_L$ choices. For a single probe at least $d/128$ sites work. We may take $A_1=256d$ and $A_2=512dV_L$, including the sector choice. The test detects any failed word with probability at least $1/A_j$. Averaging proves the claim because the optimal risk is no larger than the failure probability of this fixed recovery.

**From alarms to a confidence limit.** Repeat the same randomized test independently and let $H_N$ count its alarms. For $\lambda_\alpha=\log(1/\alpha)$ report

$$
U=\min\!\left\{\frac34,\;\frac{2A_j}{N}\big(H_N\log 2+\lambda_\alpha\big)\right\}.
$$

Since $\mathbb E_P 2^{-H_N}=(1-\theta_P/2)^N\le e^{-N\theta_P/2}$, Markov's inequality gives coverage. Conversely, $\mathbb E_Q 2^{H_N}=(1+\theta_Q)^N\le e^{N\theta_Q}$ implies $H_N\log 2\le N\theta_Q+\lambda_\alpha$ with probability at least $1-\alpha$ under $Q$. This proves the upper bound. $\square$

**A finite-distance alternative.** The large constants in this proof need not be used to analyze a small patch. Choose a sector uniformly and $j$ distinct transverse rows by a fixed syndrome rule, for example the rule of Appendix [B.3](#sec-app-b-3) where applicable. Sample one site uniformly and independently in each row. Raise the alarm if all sampled bits differ from the corresponding bits of a fixed sector correction. Every failed sector has odd residual parity on every transverse row. Thus the same confidence limit is valid with $A_j=2d^j$ at any odd $d\ge3$. For pairs the sampling factor is quadratic in $d$. As a design example, if $10^6$ independent runs at $d=13$ gave zero alarms with two probes, the formula above would give a 95% upper limit of $2.026\times10^{-3}$, rounded up. The test must be chosen before collecting data for this guarantee.

<a id="sec-app-c"></a>
<a id="sec-walls"></a>

## Appendix C. Separating surfaces with limited independence

A slab can separate opposite normal faces while its flags agree with a product law on all small sets of slots. We construct such slabs by gluing independent separators in overlapping tiles and canceling the next range of centered moments. The gluing step retains the joint letters used across tile boundaries in its moment bound. The order-raising step adapts the construction of Benjamini, Gurel-Gurevich and Peled (section 4.6 of Ref. [34](#ref-34)).

<a id="lem-wall"></a>

**Lemma C1 (Separating slab).**

Fix $r\ge1$. Put $B_r=(r+2)2^{r-1}$ and $A_r=\log_2[2(1+2r)]$. For $0<b\le1/2$ and integers $M,h\ge1$ there is an integer $W$ with

<a id="eq-wallwidth"></a>

$$
\log W\le C_r h^{A_r}\log(2hM/b). \tag{C1}
$$

On a vertex grid with $W$ layers in the normal direction and $r$ tangential coordinates, give each vertex $M$ distinct binary slots. There is a law of all slots with $h$-wise independent Bernoulli$(b)$ entries such that, calling a vertex open exactly when all its slots are one, every path between the two normal faces with Chebyshev steps of length one (including diagonals) hits an open vertex almost surely. Each tangential side may have free boundaries and any positive integer length, or periodic boundaries and length at least $4W$.

### C.1. Moment budget

Index the coordinates by individual slots. On a finite grid, write $\pi_b$ for the Bernoulli product law and

<a id="eq-budget"></a>

$$
m_S(\nu;b)=\mathbb{E}_\nu\!\left[\prod_{i\in S}\frac{X_i-b}{b}\right],
\qquad H_\nu(z;b)=\sum_S |m_S(\nu;b)|z^{|S|}. \tag{C2}
$$

The empty term is one. Vanishing of the moments for $1\le|S|\le t$ is equivalent to $t$-wise independence with parameter $b$. The budget multiplies for independent sets of coordinates and is convex under mixtures. The density of $\nu$ relative to $\pi_b$ is

<a id="eq-density"></a>

$$
\frac{d\nu}{d\pi_b}(x)=
\sum_S m_S(\nu;b)\prod_{i\in S}\frac{x_i-b}{1-b}. \tag{C3}
$$

Indeed the centered product functions are orthogonal, with squared norms $[b(1-b)]^{|S|}$ before rescaling. Each displayed basis function on the right has absolute value at most one.

### C.2. Keeping a marginal in the moment bound

In overlapping tiles a moment factor will be charged to a single input tile. Other tiles may still contribute bounded tests of their inputs at that slot. The following norm retains the joint distribution of those inputs without charging their number to the degree of the moment.

For a set $P$ of slots, define

$$
H_{\nu,P}(z;b)=\sum_{S\cap P=\varnothing} z^{|S|}
\sum_y\left|\mathbb E_\nu\left[\mathbf1_{\{X_P=y\}}
        \prod_{i\in S}(X_i-b)/b\right]\right|.
$$

The inner sum is over assignments on $P$. The term for empty $S$ equals one even if $P$ is large. This quantity multiplies on independent factors, is convex in the law and decreases on discarding unretained coordinates. With $P=\varnothing$ it is Eq. [(C2)](#eq-budget). The norm inside the sum bounds integration against any test of the retained letters of absolute value at most one.

Fix the requested final order $h$, let $t_j=2^{j+1}-1$, and stop at the first level $j_*$ with $t_{j_*}\ge h$. Write $B=B_r$. At level $j$ the slab of thickness $W_j$ has two properties for all tangential lengths allowed in Lemma [C1](#lem-wall). Every normal crossing meets an open vertex, and every set of up to $t_j$ slots has its full product joint law, including sets across cell boundaries and periodic seams. For free slabs whose tangential lengths are at most $4W_j$, we also maintain the following bound for every retained slot set $P$, regardless of its size.

<a id="eq-pinned"></a>

$$
H_{\nu,P}(z_j;b)\le 2\exp(\epsilon_j|P|),\qquad 0\le\epsilon_j\le1.
\tag{C4}
$$

We write $W_j(b)$ and $z_j(b)$ when the rate matters. Constants denoted $C_r,c_r$ depend only on $r$ and can change between bounds. Start with $W_0=\lceil1/b\rceil$. Choose a uniform normal layer and set every slot on it to one. Elsewhere set each slot to one independently with probability $(b-1/W_0)/(1-1/W_0)$. This gives a separator with the correct one-slot marginals for any tangential lengths. For the budget take $V=M W_0(4W_0)^r$, $z_0=b/(2V)$ and $\epsilon_0=0$. The moment of any $S$ has retained norm at most $b^{-|S|}$, so $H_{\nu,P}(z_0;b)\le(1+z_0/b)^V<2$.

### C.3. Gluing independent tiles

Set $t=t_j$, $a=b/(2B)$, $w=W_j(a)$, $z=z_j(a)$ and $T=2t+1$. First construct an order-$t$ separating law $G$ of thickness $w$. Split each tangential side into at least two intervals of lengths in $[w,2w]$, padding short free sides to $2w$ and trimming at the end. The normal direction has a single interval of length $w$. For each coordinate $i$ and each of its intervals, take every box formed by that interval and a consecutive pair of intervals in each other tangential coordinate. Use the single normal interval when it is not coordinate $i$. In the first $w$ layers of each box along $i$, put an independent order-$t$ separator normal to $i$ at rate $a$, using free boundaries and filling excess layers independently. The other sides are at most $4w$. For periodic coordinates include pairs crossing the seam and unwrap each such pair within its tile.

A vertex belongs to at most $2^r+r2^{r-1}=B$ tiles. Supply independent Bernoulli$(a)$ variables at missing incidences to give each slot exactly $B$ inputs. Take their OR and independently open each remaining zero slot with probability $\rho$ given by $(1-\rho)(1-a)^B=1-b$. This gives the required one-slot law and preserves independence through order $t$.

Use independent filler and final coins for distinct slots. For at most $t$ output slots, each input tile is queried at most $t$ times. Its input letters at those slots are jointly product, so independence of the tiles gives the product law also after the slotwise OR and supplemental coins. A vertex open in any input tile is open in the glued law. If a closed path crosses the slab, it contains a subpath spanning an entire interval in one coordinate and staying inside that interval in that coordinate. Choose a shortest such subpath, allowing all coordinates. In each other coordinate it visits at most two consecutive intervals. Visiting three would yield a shorter traversal through the middle one. On a periodic side, lift the sequence of visited fine indices along the path to the integer line. The same argument bounds the number of consecutive lifted intervals, and their projections can include the seam. The subpath thus lies in one of the chosen boxes and traverses that tile's first $w$ layers. This contradicts the tile's separator. At the new thickness $mw$, each periodic side has length at least $4mw$, so a two-interval tile unwraps as a free box within a proper arc of the side.

### C.4. Combining the moments of overlapping tiles

Call a product of tangential intervals a cell, including the full normal thickness and all its slots. On any $s$ cells, the restriction of the glued law $G$ satisfies

<a id="eq-gluebudget"></a>

$$
H_{G,P}(v;b)\le 2^{Bs}\exp(B\epsilon_j |P|),\qquad
v=c_r z.
\tag{C5}
$$

Here $z=z_j(a)$ and $P$ lies in these cells. At most $Bs$ genuine tiles meet them. Fix a common order of the tiles and treat independent fillers as extra tiles of unit budget. At an output slot write $X_i$ for its inputs in this order and $Y$ for its output. Averaging the independent final coin gives the telescoping identity

$$
\mathbb E[(Y-b)/b\mid X]=
\frac{(1-\rho)a}{b}
\sum_{i=1}^B (1-a)^{B-i}\frac{X_i-a}{a}
\prod_{l<i}(1-X_l).
$$

For each slot of the moment support $S$, choose one term of the identity. It assigns the centered factor to one tile, with coefficient of magnitude at most one, and introduces bounded tests on earlier inputs to the same output slot. Let $S_i$ be the slots assigned to tile $i$. Let $P_i$ retain its input letters used by the output set $P$, as well as the earlier input letters needed when a slot is assigned to a later tile. The sets $S_i$ and $P_i$ are disjoint. The retained norm on the output is the supremum over bounded tests of its joint letters on $P$. Averaging that test over the supplemental coins and multiplying by the earlier-input factors still gives a joint test bounded by one. The independent tiles give a product of signed measures on the retained assignments, whose total variation bounds this integral even for a test that couples several tiles. In total $\sum_i|P_i|\le B(|P|+|S|)$.

Sum over assignments by choosing the $S_i$ from the last tile to the first. With the later sets fixed, $P_i$ is fixed when summing over $S_i$. Divide tile $i$'s weighted summand at scale $z$ by $\exp(\epsilon_j|P_i|)$. Its sum over $S_i$ is at most two by Eq. [(C4)](#eq-pinned), or one for an independent filler. Only the tiles that could supply a centered factor on the selected cells need the factor two. A tile supplying retained letters alone has an empty centered moment and its assignment probabilities sum to one. The divided factors together are at most $\exp[B\epsilon_j(|P|+|S|)]$. Taking $v=e^{-B}z$ absorbs the part depending on $|S|$, since $\epsilon_j\le1$. At most $Bs$ genuine tiles meet the selected cells, giving Eq. [(C5)](#eq-gluebudget).

To locate nonzero moments through order $T$, instead expand each centered output as a multilinear polynomial in all its centered inputs. The constant term is zero because the output of a single slot has mean $b$ under independent inputs. In a term surviving expectation, every used tile must supply inputs on at least $t+1$ distinct selected slots. This excludes independent fillers and implies that any two used tiles supply centered inputs at some common output slot, since $2(t+1)>T$. Every selected slot uses at least one tile. Each tile has diameter at most one in the maximum metric on tangential cell indices, using cyclic distances on periodic sides. All used cells therefore lie within distance two of any one of the support cells. Assign each support to one such center by a fixed rule. Two radius-two windows can intersect only when their centers are within distance four. Consequently the graph of overlapping windows has maximum degree at most $9^r-1$, including with cyclic distances. Greedy coloring with $D=9^r$ colors gives disjoint windows of each color. Each window contains at most $5^r$ cells. Put

$$
C_0=2^{B5^r},\qquad m=1+\lceil D C_0 v^{-T}\rceil.
$$

For the compensating law $H$, choose uniformly among the $D$ colors, allowing unused colors. Conditional on the color, use independent laws on its disjoint windows. On each window take the density in Eq. [(C3)](#eq-density) with constant term one, coefficient $-D m_S(G;b)/(m-1)$ for each support $S$ assigned to its center with degree from $1$ through $T$, and coefficient zero on all other nonempty supports. Fill all remaining slots independently. By Eq. [(C5)](#eq-gluebudget) with $P=\varnothing$, the budget per window is at most $C_0$. The sum of the absolute coefficients in its density is at most $D C_0 v^{-T}/(m-1)\le1$, which gives nonnegativity and normalization. Within any window the first $t$ orders agree with the product. A moment nonzero in two windows would need degree at least $2(t+1)>T$. Hence through degree $T$ only the chosen window assigned to the support can contribute. Averaging the colors gives $m_S(H;b)=-m_S(G;b)/(m-1)$ for every nonempty $S$ with $|S|\le T$.

Stack $m$ slabs and choose a uniform index for the slab with separating law $G$. Given the index, draw the other slabs independently from $H$. Any closed crossing of the stack would cross the separating slab, so the separator persists. In a query of size at most $T$, at most one slab receives more than $t$ queried slots. All other restrictions have the full product law conditional on each index. The marginal on the possibly larger restriction is a mixture of $G$ with weight $1/m$ and $H$ with weight $(m-1)/m$. Its first $T$ centered moments vanish by the cancellation. The full query law across the slabs is therefore product through order $T$. This gives $W_{j+1}=mw$. Trimming padded free sides preserves the separator and the queried marginals.

### C.5. Propagating the bound

On a free slab of tangential lengths at most $4mw$, let $N$ be the number of tangential cells after padding. Then $N\le C_r m^r$. At the smaller scale $u=vx$ with $0<x<c_r$, we claim

<a id="eq-propagate"></a>

$$
H_{G,P}(u;b)\le
\exp\{(B\epsilon_j+C_r x)|P|+N(C_r x)^{t+1}\}.
\tag{C6}
$$

Join cells at maximum index distance one. Call a cell near if it contains a retained slot or is adjacent to a cell that does. There are at most $3^r|P|$ near cells. Partition the cells occupied by $S$ into connected components. A component missing the near set uses tiles independent of all other components and of the retained slots. Its expectation factors off and vanishes unless it has degree at least $t+1$. For a specified such component of $s$ cells, the sum over supports occupying exactly those cells costs at most $2^{Bs}x^{\max(s,t+1)}$ by Eq. [(C5)](#eq-gluebudget) at scale $v$, since changing to $u=vx$ supplies $x^{|S|}$ and $|S|\ge s$. For the union of the remaining components, of total size $s'$, the bound is $2^{Bs'}x^{s'}\exp(B\epsilon_j |P|)$. The charge argument only incurs a factor two for tiles meeting those $s'$ cells. Other tiles that contribute to the retained output have an empty moment and hence norm one.

There are at most $(3^r)^{2(s-1)}$ connected sets of $s$ cells through a given cell, by walking a spanning tree twice. At one root, the total far weight is at most $(C_r x)^{t+1}$ by splitting the sum over $s$ at $t+1$ and summing the geometric tail for sufficiently small $x$. At one near root the total weight is at most $C_r x$. Choose a root for each component, in the near set if the component meets it. Dropping incompatibilities between rooted components bounds the support sum by a product of one plus the total weight at each root. There are at most $3^r|P|$ near roots and $N$ possible far roots. With $1+y\le e^y$, this gives Eq. [(C6)](#eq-propagate), including a single factor $\exp(B\epsilon_j |P|)$ for all near components.

For $H$ condition first on its color. An unretained window has budget at most $1+D C_0 x^{t+1}/(m-1)$. On any window with retained slots the budget is at most $1+x$ at $u$, after reducing $v$ if necessary. To see this, expand its density using Eq. [(C3)](#eq-density). For a nonempty unretained moment support $S$, the only surviving density terms have support $U$ with $U\setminus P=S$. At each slot in $S$ the paired basis functions have product expectation one. The remaining basis functions on $P$ have magnitude at most one. Each coefficient therefore enters the nonempty sum at most once with weight at most $u\le x$, and their absolute sum is at most one. The empty term is exactly one. Independent fillers have unit budget.

As in the stack construction, first condition on the separating index and all slab colors. Across compensating slabs there are at most $(m-1)N$ windows without retained slots, each with excess budget at most $D C_0 x^{t+1}/(m-1)$. A retained slot lies in at most one window within its slab, so the compensating windows meeting $P$ cost at most $\exp(x|P|)$ altogether. The separating slab contributes Eq. [(C6)](#eq-propagate). Multiply the bounds over the independent factors and then average over the index and colors using convexity. The result is Eq. [(C6)](#eq-propagate) with enlarged constants, uniformly in the retained set. Choose

$$
x=c_r (2B)^{-j_*}m^{-r/(t+1)},\qquad
z_{j+1}(b)=vx,\qquad
\epsilon_{j+1}=B\epsilon_j+C_r c_r(2B)^{-j_*}.
$$

The volume term $N(C_rx)^{t+1}$ is at most $C'_r m^r(C_rx)^{t+1}$. The factor $m^{-r/(t+1)}$ in $x$ cancels the growth in $m^r$. Choosing $c_r$ sufficiently small makes the volume term at most $\log 2$. The retained-set coefficient obeys $\epsilon_j\le C_r c_r(2B)^{-j_*}\sum_{i=0}^{j-1}B^i\le1$ for $j\le j_*$, starting from $\epsilon_0=0$. This completes the induction of Eq. [(C4)](#eq-pinned). For $L_j(b)=\log(1/z_j(b))$, the definition of $m$ and $T/(t+1)<2$ give

$$
\begin{aligned}
\log m&\le T[L_j(a)+B]+C_r,\\
L_{j+1}(b)&\le (1+2r)L_j(b/(2B))+C_r(1+j_*).
\end{aligned}
$$

The smallest required rate is $b/(2B)^{j_*}$, where $L_0=O_r(\log(2hM/b))$. The second recursion bounds the logarithmic inverse scale after $j$ steps by $O_r((1+2r)^j\log(2hM/b))$. The first recursion then bounds each log-thickness increment by this scale times $O(2^j)$. Summing gives $\log W_{j_*}\le C_r[2(1+2r)]^{j_*}\log(2hM/b)$, proving Eq. [(C1)](#eq-wallwidth). Only the propagated budget requires short free sides. The construction at each new level uses short input tiles and works on the full tangential lengths in Lemma [C1](#lem-wall). $\square$

<a id="sec-planar"></a>

### C.6. The planar crossing

For $r=1$, a separator against closed eight-neighbor paths supplies an open four-neighbor crossing in the tangential direction. Orient the normal faces at top and bottom, and suppose there is no open left-to-right crossing. Pad the rectangle with an open column at left and a closed column at right. Mark all open squares reachable from the left padding by edge adjacency. Draw the edges separating marked from unmarked squares. At each interior corner the marking changes an even number of times around the corner. Along each of the top and bottom boundaries it changes an odd number of times from the left padding to the right padding. The interface therefore has even degree at every interior vertex and an odd number of endpoints on each normal face, with no endpoints on the sides. Pair its edges at even-degree vertices to decompose it into paths and cycles. At least one path joins top to bottom, since paths joining two endpoints on the same face use an even number of its endpoints. The unmarked squares along this path are closed because each shares an edge with a marked square. They lie in the original rectangle because no marked square reaches its rightmost column. Consecutive such squares share an edge or a corner, giving a prohibited closed crossing. Extra rows outside the separating thickness $W$ can be filled independently without changing its slot marginals or the open crossing. Here $A_1=\log_2 6$.

<a id="sec-app-d"></a>
<a id="sec-surfaceproof"></a>

## Appendix D. From separators to logical randomization

On the rotated patch each site meets at most four generators of weight at most four. In Eq. [(A1)](#eq-split) we may take $a=(\gamma/4)^4$, and $4k$-wise independence of the flags suffices for the incidence lists of all $k$-site queries. A qubit step in the check graph changes either lattice coordinate by at most one, so a band activating all checks that touch the Chebyshev radius-$(k-1)$ neighborhood of a path gives Eq. [(A2)](#eq-clean). We construct such a band for each logical Pauli generator.

<a id="sec-band"></a>

### D.1. Building the active band (proof of Theorem 2(a))

Use the planar consequence of Lemma [C1](#lem-wall) on a grid of coarse cells with multiple slots per cell. The independence order counts slots. For connectivity, a cell can be used only if all of its slots are one.

Partition each axis into $\lfloor d/(k+2)\rfloor$ intervals of lengths in $[k+2,2(k+2)]$. Anchor each check at one of its qubits. In each of the two directions, allocate nine private bits to every check. If its anchor lies in cell $c$, put one bit in each cell $c-\delta$ for $\delta\in\{-1,0,1\}^2$. Sample bits assigned outside the patch independently. Each cell then holds bits for the checks anchored in it and in its eight neighboring cells. The maximum number $M$ of bits per cell is $O(k^2)$.

Set $h=36k$ and $b=a/36$. Pad to $M$ slots per cell. Use Appendix [C.6](#sec-planar) to obtain a horizontal crossing in the coarse grid away from its top and bottom rows and, independently, a vertical crossing away from its left and right columns. Fill unused rows or columns with independent bits at the same rate. Activate each check if any of its eighteen bits is one. Use an independent supplemental coin to raise its marginal from $1-(1-b)^{18}$ to $a$. Any $4k$ checks use at most $36k$ distinct slots from each direction. Their flags therefore have exactly the product law. Every cell on an open crossing activates all checks with a bit there.

The union of cells in the horizontal crossing contains a nearest-neighbor path of physical sites from left to right. In the $Z$-error graph a qubit is an edge between incident $X$ checks, with missing checks on the two rough boundaries represented by terminals. Inside the strip, neighboring physical sites share an $X$ check or a terminal. Thus the edges from the physical-site path contain a simple path between the terminals. Its $Z$ word commutes with the checks and intersects the complementary boundary logical oddly, by the terminal parity at the left end. Call the resulting logical representative $L_Z$. A quarter turn with the Pauli axes exchanged gives $L_X$. A check touching a site within Chebyshev distance $k-1$ of either representative has its anchor within distance $k$ of that representative, hence in a crossing cell or one of its eight neighbors. It therefore has a bit equal to one.

Since $M=O(k^2)$ and $h=36k$, Lemma [C1](#lem-wall) bounds the logarithm of the band thickness by $O_q(k^{\log_2 6}\log(2k))$. At the orders in Eq. [(5)](#eq-sat), reducing $c_q$ makes the band fit within $\lfloor d/(k+2)\rfloor-2$ coarse rows or columns for all sufficiently large $d$. These orders also satisfy $k<d$. The product law on the incidence list of any fixed query gives the reference joint distribution of the syndrome and letters under Eq. [(A1)](#eq-split). Conditional on the flags and background, use local cleaning to absorb the restrictions of $L_X,L_Z$ on that query into the uniform active stabilizer sum. Their independent fair coefficients leave the observed law unchanged and fill all four logical classes with equal probability at each transcript, as in Appendix [A](#sec-mechanism). This proves Theorem [2(a)](#thm-loss). $\square$

<a id="sec-extensions"></a>

### D.2. Decreasing rates, other alphabets and repeated measurements

The failure can persist even when the per-site rate decreases with distance. Write $q_*=\min_x q(x)$. Choosing $\gamma=q_*/c$ gives $u\le q_*$ in the factorization. We may then take $a=(\gamma/4)^4$ and $b=a/36$, so $\log(2hM/b)=O(\log(2k/q_*))$.

Substituting these values in Lemma [C1](#lem-wall) with $r=1$ and allowing for the cell widths shows that a sufficient condition for complete loss is

<a id="eq-decline"></a>

$$
\log d\ \ge\ C k^{\log_2 6}\log(2k/q_*). \tag{D1}
$$

Consequently, for every fixed $k$ there is a $\delta_k>0$ for which even $p=d^{-\delta_k}$ allows maximum risk for all sufficiently large odd $d$. Theorem [1](#thm-dilute) locates both the one- and two-probe scales for depolarization.

The same fixed-order obstruction holds for an i.i.d. reference supported on $\{I,X\}$ with both probabilities positive. Singleton agreement forces every compatible law to have this binary support. Use the uniform law on this two-element subgroup, only $X$ checks in the factorization, and only the vertical band. For cleaning in the binary subgroup it suffices to test $Z$ words against the active $X$ checks, since those words commute with all $Z$ checks. Each compatible syndrome has at most two logical classes for binary $X$ faults. The fair logical $X$ translation gives both classes equal mass, attaining the maximum infidelity $1/2$. The statement for $Z$ faults follows by exchanging axes and Pauli types.

<a id="cor-history"></a>

**Corollary D1 (Terminal noise in a Pauli history).**

Let an input-independent classical Pauli history specify the accumulated Pauli on the encoded state immediately before an independent terminal layer with law $Q$. The recovery receives the final data and a classical record determined by the earlier history, the final syndrome, and independent readout randomness. For a patch and probe order satisfying Theorem [2(a)](#thm-loss), replacing the terminal layer by an independent draw from its attaining law preserves the joint distribution of the record with any at most $k$ queried fault letters, including earlier letters. The entanglement infidelity is then $3/4$ for every recovery of the encoded qubit.

Condition on the full, arbitrarily correlated earlier history and the readout randomness. This fixes the earlier letters and the accumulated offset added to the terminal-layer syndrome. Equation [(1)](#eq-joint) preserves the terminal observations, and the fixed logical offset permutes a uniform logical class. Averaging proves the claim with the terminal layer entering the record through the final syndrome alone.

<a id="sec-toricproof"></a>

### D.3. Logical cycles on the primal and dual tori

**Proof of Theorem [2(b)](#thm-toric).** The primal coordinate $u$-tori, indexed by the sets $I\subseteq[D]$ of size $u$, form a homology basis. Their conjugate dual coordinate $(D-u)$-tori have directions $I^c$. The intersection pairings of these bases are $\delta_{I,J}$, since complementary coordinate tori intersect in one point and the other pairs can be translated to miss one another. In particular the code encodes $\ell=\binom Du$ qubits. Its distance is $L^{\min(u,D-u)}$. For example, if a primal cycle has nonzero pairing with the dual basis class in directions $I^c$, it must intersect each of that dual torus's $L^u$ translations along the axes in $I$. Those translates have disjoint qubit supports. The dual argument gives the other distance, and the flat coordinate tori attain the two bounds.

#### A cutset supplies a logical cycle

Consider one coordinate basis class of dimension $r$, either primal or dual. Adjoin an axis outside its direction set and fix the remaining coordinates to obtain an $(r+1)$-dimensional coordinate subtorus. The added axis is normal and the first $r$ axes are tangential. A fine cube is a top-dimensional lattice cell of this subtorus, indexed by its lower corner. Let $B=k+3$ and split each axis into $M=\lfloor L/B\rfloor$ intervals of fine indices, each of length in $[B,2B]$, in the primal or dual coordinates as appropriate. A coarse box is a product of $r+1$ intervals. Place the field of Lemma [C1](#lem-wall) in a consecutive band of $W$ normal boxes, with $M\ge4W$, using all $M$ boxes along each periodic tangential axis. Write $M_{\rm slot}$ for the number of slots per box. A fine cube has the open or closed flag of its box. A pair of facet-adjacent fine cubes maps to the same or neighboring boxes, including across each tangential seam. A closed fine-cube crossing would therefore give a closed coarse crossing, which the separator forbids.

Include an extra full fine layer immediately below the band. Let $R$ be the $(r+1)$-chain comprising that layer and all closed fine cubes in the band reachable from it by facet adjacency through closed fine cubes. The last layer in the band contains no reachable cube. Since the band leaves space in the normal period, $\partial R$ contains the flat coordinate $r$-torus $T$ below the extra layer. Every other boundary facet borders an open band cube. In the band, two adjacent closed cubes have the same reachability label. At the bottom of the band, every closed first-layer cube is reachable from the extra layer. Removing $T$ from the boundary gives the cycle

$$
M_T=\partial R+T.
$$

Because $\partial^2R=0$ and $T$ is a cycle, $M_T$ is a cycle representing the class of $T$. Every facet of $M_T$ borders an open fine cube. Reachability and the chain boundary both use the same periodic tangential adjacency, so a seam produces no extra boundary facet. The unused space in the normal period keeps the flat base disjoint from the last band layer. We use independent flag fields for each of the $\ell$ primal and $\ell$ dual coordinate basis classes.

#### Activating a neighborhood of every representative

Use cell centers and the periodic Chebyshev metric on the ambient torus. A primal qubit and its dual cell share a center. Each generator's check cell has center within $1/2$ of any qubit in its support, and a fine cube has center within $1/2$ of any facet. For each box in each of the $2\ell$ bands, assign one auxiliary bit to every generator centered within distance $k+1$ of some fine cube center in that box. Each box uses at most $C_D B^D$ bits because the assigned centers lie in a box of side lengths $O(B)$ in the ambient $D$ dimensions. For a given generator and band there are at most $3^{r+1}$ such boxes. In each subtorus coordinate an interval of length $2(k+1)<2B$ can meet fine cube centers from at most three coarse intervals, including across a periodic seam. Thus $J=2\ell\,3^D$ bounds the number of bits per generator. Each cell of $M_T$ borders a fine cube in an open box, so each generator centered within distance $k$ of that cell has a bit equal to one.

The bounded check weight and incidence degree permit the factorization in Eq. [(A1)](#eq-split) of $Q$, as in Appendix [A](#sec-mechanism). Write $a>0$ for its activation rate, and let $g$ bound the number of checks meeting a qubit. Set $h=Jgk$ and $b=a/(2J)$. Use $M_{\rm slot}=\lceil C_D B^D\rceil$ slots per box in Lemma [C1](#lem-wall), assigning one distinct slot to each required bit and ignoring the remaining slots after testing openness. The auxiliary bits have exactly the product law through order $h$. Open boxes supply every assigned bit.

For a generator with $j\le J$ bits, activate it if any bit is marked, and supplement with an independent coin to raise its rate from $1-(1-b)^j$ to $a$. For any selection of at most $gk$ generators the bits used number at most $h$, so the activations have the product Bernoulli$(a)$ law on this selection. Use these activations in Eq. [(A1)](#eq-split), with background and fair stabilizer coins independent of the band construction. Thus $E_0$ has the reference joint law of syndrome and letters at every $K$ of size at most $k$. From $h=O_D(k)$ and $M_{\rm slot}=O_D(B^D)$ we have $\log W=O_{D,q}(k^{A_{r_*}}\log(2k))$ for every band. Taking $c_{D,u,q}$ small enough ensures that $M\ge4W$ for them all.

#### Cleaning and logical randomization

Let $L_T$ be the pure sector Pauli on $M_T$, a $Z$ word for the primal construction and an $X$ word for the dual. Sites joined by a check have centers at distance at most one. Every check meeting the radius-$(k-1)$ qubit neighborhood of $L_T$ therefore has center within distance $k$ of $M_T$ and is active. Equation [(A2)](#eq-clean) applies because the allowed orders in Eq. [(6)](#eq-toric-order) are below the distance for all sufficiently large $L$.

Add the $2\ell$ logical basis representatives to $E_0$ with independent fair coefficients. Their classes form a basis because each primal class pairs with its conjugate dual class and with no other dual basis class. For every fixed allowed query, local cleaning absorbs the restrictions of all these shifts into a translation of the uniform active stabilizer sum, while the syndrome stays fixed. For an adaptive query, the likelihood of each transcript is the likelihood of its specified letters at its chosen sites, conditional on the protocol's randomness. Appendix [A](#sec-mechanism) then gives a uniform distribution over all $4^\ell$ logical classes conditional on the syndrome and transcript. Equation [(2)](#eq-bayes) gives the claimed maximum infidelity.

$\square$

For a varying reference law the same proof works when $q_*=\min_x q(x)>0$ and

$$
\log L\ge C_{D,u} k^{A_{r_*}}\log(2k/q_*).
$$

In fact the factorization can take an activation rate equal to a fixed positive power of $q_*/C_D$, which makes $\log(2hM_{\rm slot}/b)=O_{D,u}(\log(2k/q_*))$. In particular, for every fixed $k$ the construction applies at depolarizing rates $L^{-\delta}$ for sufficiently small constant $\delta>0$. These single-interval laws allow arbitrary higher-order correlations. Related settings include independent homological percolation [[2](#ref-2), [50](#ref-50)] and thermal self-correction [[33](#ref-33)].

<a id="sec-app-e"></a>
<a id="sec-polymer"></a>

## Appendix E. Proof of Lemma 1 (simultaneous activation)

Join two of the $m$ variables if they occur in a common list, giving a graph $G$ of degree at most $D_G=w(g-1)$. Denote the lists by $L_i$ and their union over a set $K$ of list indices by $L(K)$. Put $r=\lfloor k/2\rfloor$.

Let $\pi$ be the product Bernoulli$(a)$ law on $\{0,1\}^m$ and write $z=\mathbf 1$. Set

$$
\chi_j(x)=\frac{x_j-a}{\sqrt{a(1-a)}},\qquad \chi_T(x)=\prod_{j\in T}\chi_j(x).
$$

The $\chi_T$ form an orthonormal basis under $\pi$. Let $\mathcal F$ contain exactly the sets $T\subseteq L(K)$ for some $|K|\le k$, including $T=\varnothing$. For each $T\in\mathcal F$, its size is at most $h=gk$, and the number $c(T)$ of connected components of $G[T]$ is at most $k$. Indeed, $T$ is the union of at most $k$ cliques $T\cap L_i$, and each nonempty clique lies in one component.

The goal is a law $\nu$ with

<a id="eq-e-1"></a>

$$
\mathbb E_\nu\chi_T=\mathbb E_\pi\chi_T\quad(T\in\mathcal F),\qquad
\nu(z)\ge e^{-Ck}(k/m)^r. \tag{E1}
$$

Matching these Fourier moments is equivalent to matching the product marginal on each $L(K)$. In the dual formulation it suffices to bound $f(z)\le e^{Ck}(m/k)^r\mathbb E_\pi f$ for each pointwise nonnegative $f=\sum_{T\in\mathcal F}\widehat f_T\chi_T$. To see why, let $u(x)=(\chi_T(x))_{T\in\mathcal F}$, with first coordinate one, and $\eta=e^{-Ck}(k/m)^r$. The cone generated by the vectors $u(x)$ is closed. The first coordinate bounds the sum of the nonnegative combination weights. If $\mathbb E_\pi u-\eta u(z)$ lay outside the cone, separation would give a nonnegative $f$ in the indicated span with $\mathbb E_\pi f-\eta f(z)<0$. The desired bound rules this out, giving a nonnegative measure with moment vector $\mathbb E_\pi u-\eta u(z)$. Adding $\eta\delta_z$ yields Eq. [(E1)](#eq-e-1), with unit mass by the first coordinate.

### E.1. Coefficient bounds

There is a constant $\rho=\rho(a)\in(0,1)$ such that for a single centered, variance-one Bernoulli variable $X$,

$$
\|u+\rho v X\|_4\le (u^2+v^2)^{1/2}\qquad(u,v\in\mathbb R).
$$

Expand the fourth power, using $\mathbb E X=0$, $\mathbb E X^2=1$, and bound the mixed term $4\rho^3uv^3\mathbb E X^3$ above by $2\rho^3|\mathbb E X^3|(u^2v^2+v^4)$. For sufficiently small $\rho$, the resulting coefficients of $u^2v^2$ and $v^4$ are at most $2$ and $1$. Let $T_\rho$ act diagonally by $\chi_T\mapsto\rho^{|T|}\chi_T$. For $f=f_0+\chi_m f_1$, apply the one-variable bound in coordinate $m$, then the triangle inequality in $L^2$ on the other coordinates, to obtain

$$
\|T_\rho f\|_4^2\le\|T_\rho f_0\|_4^2+\|T_\rho f_1\|_4^2.
$$

Induction over coordinates gives $\|T_\rho f\|_4\le\|f\|_2$. For degree at most $h$, scale the coefficients by $\rho^{-|T|}$ and use $\|f\|_2\le\|f\|_1^{1/3}\|f\|_4^{2/3}$ to obtain

<a id="eq-e-2"></a>

$$
\|f\|_4\le\rho^{-h}\|f\|_2,\qquad
\|f\|_2\le \rho^{-2h}\|f\|_1. \tag{E2}
$$

Let $b_j=\sum_{T\in\mathcal F:\,c(T)=j}\widehat f_T\chi_T(z)$ and let $N_j$ count its summands. Since $|T|\le h$, the factors $|\chi_T(z)|$ are at most exponential in $k$. Cauchy–Schwarz, Parseval's identity and Eq. [(E2)](#eq-e-2) give

<a id="eq-e-3"></a>

$$
|b_j|\le e^{C_1k}\sqrt{N_j}\,\mathbb E_\pi f, \quad N_0=1. \tag{E3}
$$

For $1\le j\le k$, the number of possible supports is at most $e^{C_2k}\binom mj$. To count them, choose the $j$ component roots by a fixed rule, such as the minimum of each component. In root order, their positive sizes have sum at most $h$, so there are $\binom{h}{j}$ choices. A connected set of size $s$ with a given root is specified by a depth-first walk of its ordered spanning tree, of length $2(s-1)$. There are at most $D_*^{2(s-1)}$ such walks for $D_*=\max(1,D_G)$. Bounding the count by $2^hD_*^{2h}\binom mj$ proves the claim. For nonempty counts, $\binom mj\le(em/j)^j$, and $j\log(k/j)\le k/e$. Consequently, with $v=\sqrt{m/k}\ge1$,

<a id="eq-e-4"></a>

$$
|b_j|\le e^{C_3k}v^j\,\mathbb E_\pi f \quad(0\le j\le k). \tag{E4}
$$

Since $f(z)=\sum_{j=0}^k b_j$, this proves the dual bound for even $k$. For odd $k$, only the term $b_k$ has an extra factor $v$ relative to the target.

### E.2. A positive perturbation for both signs

We construct a positive density for both signs of a real parameter $t$, so that the sign of the highest odd power can be chosen freely. Fix $x\in\{0,1\}^m$ and give each connected nonempty $T\subseteq V(G)$ of size at most $h$ weight $t\,\chi_T(z)\chi_T(x)$. For $\Lambda\subseteq V(G)$, define $Z_\Lambda(x,t)$ by summing products of these weights over collections of sets in $\Lambda$ that are pairwise disjoint and have no edges between them. The empty collection contributes one. Each union of sets occurs once, via its connected components. At $\Lambda=V(G)$ this gives

<a id="eq-e-5"></a>

$$
Z_{V(G)}(x,t)=
\sum_{\substack{T\subseteq V(G)\\\text{every component of }G[T]\text{ has size }\le h}}
t^{c(T)}\,\chi_T(z)\chi_T(x). \tag{E5}
$$

Write $W=\max(1,(1-a)/a)$. We prove $Z_\Lambda(x,t)>0$ uniformly in $\Lambda,x$ for $|t|\le\tau$, with $\tau^{-1}\le e^{C_4 k}$. For $v_0\in\Lambda$, let $\Gamma[T]$ denote $T$ and its neighbors in $G$. Splitting the sum according to whether a selected set contains $v_0$, and which set it is if so, yields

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

Under $\pi$ the expression in Eq. [(E5)](#eq-e-5) has mean one and hence defines a probability density for $|t|\le\tau$. By orthonormality,

$$
P_f(t):=\mathbb E_\pi[f(x)Z_{V(G)}(x,t)]=\sum_{j=0}^k b_jt^j.
$$

The polynomial $P_f$ is nonnegative on $[-\tau,\tau]$. If $k$ is odd, choose the endpoint for which the leading term is $-|b_k|\tau^k$. If $v\tau\ge1$, Eq. [(E4)](#eq-e-4) implies

$$
|b_k|\le \sum_{j=0}^{k-1}|b_j|\tau^{j-k}
\le k e^{C_3k}\tau^{-1}v^{k-1}\,\mathbb E_\pi f.
$$

If $v\tau<1$, the bound in Eq. [(E4)](#eq-e-4) gives $|b_k|\le e^{C_3k}\tau^{-1}v^{k-1}\mathbb E_\pi f$. Thus in both cases $\sum_{j=0}^k b_j\le e^{C_5k}v^{k-1}\mathbb E_\pi f$. The argument includes $k=1$. Since $k-1=2r$ for odd $k$, this finishes the proof of Eq. [(E1)](#eq-e-1). $\square$

<a id="sec-app-f"></a>
<a id="sec-hgpproof"></a>

## Appendix F. Logical columns and expanding Tanner graphs

### F.1. Column logical operators

Write $\partial_1(X,Y)=H_1X+YH_2$ and $\partial_2(Z)=(ZH_2,H_1Z)$, with $Z$ an $n_1\times m_2$ binary matrix. The two terms in $\partial_1\partial_2$ cancel over $\mathbb F_2$. Use $V_i=\mathbb F_2^{n_i}$ for the variable spaces.

**Proof.** Select $r_2$ standard coordinate vectors in $V_2$ whose classes form a basis of $V_2/\operatorname{row}(H_2)$. Let $\Gamma_2$ be the Tanner graph of $H_2$, with variable and check vertices. Greedily retain a subset $J$ with pairwise Tanner distances greater than $4k+4$. Each choice excludes only a bounded number of basis coordinates, so $|J|\ge c_0r_2$. Vertices in distinct components count as infinitely far apart.

For every $j\in J$, consider the $Z$ logical subgroup

$$
\mathcal L_j=\{(u e_j^{\mathsf T},0)\bmod\operatorname{im}\partial_2:u\in\ker H_1\}.
$$

It has rank $r_1=\dim\ker H_1$ and the subgroups for distinct $j$ form a direct sum in the logical Pauli space. Indeed, each row of the first block of a stabilizer $\partial_2(Z)$ lies in $\operatorname{row}(H_2)$. If $\sum_j u_j e_j^{\mathsf T}$ has this property, projecting each row to the quotient and using the independence of the $[e_j]$ gives all $u_j=0$. Membership in the zero-syndrome space follows from $H_1u_j=0$.

Join two qubits if they share an elementary $X$ or $Z$ generator. In this graph a single step changes the second coordinate by Tanner distance at most two. The second coordinates in one generator are a vertex of $\Gamma_2$ and its neighbors, or a subset of that neighborhood. For $j\in J$, let $\mathcal A_j$ comprise both types of elementary generator meeting any qubit with second coordinate within Tanner distance $2(k-1)$ of $j$. There are $O(n_1+m_1)=O(n_1)$ such generators. Their supports have second coordinates within distance $2k$ of $j$, so these families are disjoint. Apply Lemma [1](#lem-scopes) independently to the flags of each family, using the qubit incidence lists restricted to that family, and use independent Bernoulli$(a)$ flags elsewhere. The events $O_j$ that the flags of $\mathcal A_j$ are all on are independent and have probabilities $\alpha_j\ge c_1 n_1^{-\lfloor k/2\rfloor}$. If $|\mathcal A_j|<k$, independent flags already give probability at least $a^k$.

The factorization of the reference in Appendix [A](#sec-mechanism) gives $E_0=B+\sum_g A_g C_g g$ under i.i.d. flags, with fair independent $C_g$, independent background $B$, and syndrome $S(B)$. It applies to these generators by bounded supports and incidence. Replacing the flags by the preceding joint law preserves the joint reference marginal of $S(B)$ and each queried physical set, since the flags on its touching list still have the required product law. Independently for each $j$ such that $O_j$ occurs, add a uniformly random element of $\mathcal L_j$, using the displayed column representatives.

On $O_j$, the family $\mathcal A_j$ contains every generator meeting the radius-$(k-1)$ qubit neighborhood of any of the displayed column representatives. Each representative starts at second coordinate $j$, and a qubit step changes that coordinate by at most two Tanner steps. Equation [(A2)](#eq-clean) therefore applies. Conditional on the flags and $B$, the stabilizer sum is uniform on the active span. Every added logical word has its restriction to $K$ in that span's restriction to $K$, so the additions preserve the calibrated letters and the syndrome, including on each leaf of an adaptive transcript.

Even if the recovery is given the flags, the background and an allowed adaptive query transcript, the residual logical class remains uniform on a coset of the direct sum of the open subgroups. The stabilizer coins absorb the subgroup shifts within every transcript leaf. Thus

$$
e_*(P)\ge 1-\mathbb E\,2^{-r_1\sum_j\mathbf1_{O_j}}
=1-\prod_{j\in J}\bigl[1-(1-2^{-r_1})\alpha_j\bigr]
\ge 1-\exp\bigl(-c\,r_2 n_1^{-\lfloor k/2\rfloor}\bigr).
$$

### F.2. A product with expanding Tanner graphs

**Core and augmentation.** Start with a bounded-degree binary parity-check matrix $A_0$ for a positive-rate classical code of linear distance. The constant-length local constraints of asymptotically good Sipser–Spielman codes give one example. Delete redundant rows to obtain full row rank. Its row and column counts are comparable by the Singleton bound. Pad with an identity block, at most doubling the row count, so that the new number of rows is $m_0=D2^j$ for some fixed $D\ge3$. Padding preserves full row rank, positive rate, and linear distance. At this size the bipartite Ramanujan 2-lift construction starting from $K_{D,D}$ supplies a binary adjacency $P$ with $m_0$ vertices on each side, bounded degree, and a uniform positive edge expansion constant [[51](#ref-51), [52](#ref-52)].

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

Its Tanner graph retains the edges of $A$. Relative to that core, append the repetition variable $i$ and repetition check $i$ to the group of core check $i$. Each group is connected through edges of $R$ and has size at most three. The preceding argument gives ordinary edge expansion and connectivity, and both check and variable degrees are uniformly bounded.

**Product equivalence.** More generally replacing $H_i$ by $H_i'=T_iH_i$ for invertible row maps induces the map on $Z$ Pauli labels given by

$$
\Phi_Z(X,Y)=(X,T_1YT_2^{-1}).
$$

The syndrome transforms as

$$
H'_1X+(T_1YT_2^{-1})H'_2=T_1(H_1X+YH_2).
$$

For the $Z$ stabilizers, $\Phi_Z(\partial_2 Z)=\partial'_2(ZT_2^{-1})$. For the $X$ stabilizers, $\partial_1'\Phi_Z=T_1\partial_1$ implies $\Phi_Z^{-\mathsf T}\operatorname{im}\partial_1^{\mathsf T}=\operatorname{im}(\partial_1')^{\mathsf T}$. The complementary map $\Phi_X=\Phi_Z^{-\mathsf T}$ also preserves the symplectic pairing with the $Z$ labels. In the self-product $T_1=T_2=T$ with $T^{-1}=T$. Left and right multiplication by $T$ each act on $Y$ by disjoint binary additions between paired coordinates. These operations, with their complementary action on $X$ labels, are two layers of disjoint CNOT gates. In either direction a single-qubit Pauli can spread to at most four qubits.

The product of $H_0$ with itself is the direct sum of the four products of $A$ and $R$. The $A$ sector has a linear-distance classical kernel and a trivial transpose kernel. The $R$ sector has primal and transpose repetition kernels, both of distance $L$. The $A$-by-$A$ product gives $\Theta(L^2)$ encoded qubits and the $R$-by-$R$ product gives the two-logical-qubit square toric code with distance $L$. The product distance bound and the toric upper bound place the overall old distance at $\Theta(L)$. The new code, Clifford equivalent with maximum weight inflation four in both directions, has $n=\Theta(L^2)$, encodes $\Theta(n)$ qubits and has distance $\Theta(L)$.

**Transfer of exact calibration.** Use the images of the old elementary stabilizers as the generating set for the new code. Their weights and incidence remain bounded. They record the complete syndrome, since any other stabilizer generator list measures deterministic functions of this syndrome and vice versa. Factor the *new physical i.i.d. Pauli law* as in Appendix [A](#sec-mechanism) using these image stabilizers, since the CNOT layers generally correlate i.i.d. Pauli noise. Let $a>0$ be the resulting activation rate. In the old repetition-by-repetition sector, apply Appendix [D](#sec-app-d) to the old toric generators at rate $a$ for query order $4k$, generating an activation field and cleaned logical representatives for its four independent toric Pauli generators. Use independent Bernoulli$(a)$ flags for the rest. For any new query set $K$, the backwards light cone contains at most $4|K|$ old qubits. An old generator can affect $K$ after conjugation only if its support touches that cone. The product-flag condition on the old toric query lists therefore gives the correct joint flag marginal on all image generators touching $K$. This preserves the exact joint law of syndrome and local letters before the logical shift.

For each old logical representative the toric cleaning lemma supplies a linear combination of active old generators matching its restriction on the backwards cone. Their images then match its image on $K$. Thus the image stabilizer coins absorb any added uniform toric logical Pauli on $K$. It also leaves the syndrome invariant. The noise law is in $\mathcal J_k(q^{\otimes n})$ and its conditional logical law is invariant under the 16-element Pauli group of the encoded toric subsystem. This bounds every conditional logical class probability by $1/16$ and proves the claim.

The product dimension used above is $r_1r_2+\dim\ker H_1^{\mathsf T}\dim\ker H_2^{\mathsf T}$. The distance bound takes the minimum of the seed and transpose distances, assigning distance $\infty$ to a trivial kernel [[38](#ref-38)]. To see why ordinary edge expansion does not give small-set confinement here, take a straight toric string segment of length $j<L/2$ in the old code. Its reduced weight is $j$ because any chain with its two defects contains a path joining them, and the shortest path has length $j$. In the new code its image has reduced weight between $j/4$ and $4j$, since stabilizers map bijectively and weights change by at most a factor four in either direction. Its syndrome still has bounded weight by the sparse row map. Taking $j\to\infty$ with $j=o(L)$ violates any uniform positive linear confinement constant even below a fixed fraction of the product distance. $\square$

<a id="sec-overlap"></a>

### F.3. An overlap criterion for a constant lower bound

Let $\mathcal F_k$ be the collection of generator sets contained in unions of at most $k$ qubit incidence lists, including $\varnothing$, and let $g$ bound the number of generators on any qubit. Call a region $R$ of generators admissible if it supports the cleaning condition in Eq. [(A2)](#eq-clean) for a nontrivial logical Pauli and every query of at most $k$ sites. The logical Pauli may depend on $R$.

**Overlap bound.** Fix the activation rate $a\in(0,1)$ of Appendix [A](#sec-mechanism). For any distribution $\mu$ supported on admissible regions, put

$$
D_{\mu,k}=\sum_{F\in\mathcal F_k}
\left(\frac{1-a}{a}\right)^{|F|}\Pr_{R\sim\mu}(F\subseteq R)^2.
$$

Then $J_k\ge c(a,gk)D_{\mu,k}^{-1/2}$. In particular, a uniform bound on $\mathbb E|R\cap R'|^{gk}$ for independent draws $R,R'\sim\mu$ suffices for $J_k=\Omega(1)$.

**Proof.** Let $\pi$ be the independent activation law and let $\nu$ force every generator in a random $R\sim\mu$ active, drawing the remaining flags from $\pi$. Write the orthonormal Bernoulli basis as

$$
\chi_F(A)=\prod_{i\in F}\frac{A_i-a}{\sqrt{a(1-a)}}.
$$

The $\nu$-expectation of $\chi_F$ is $((1-a)/a)^{|F|/2}\Pr(F\subseteq R)$. Thus the squared $L^2(\pi)$ norm of the projection of $d\nu/d\pi$ onto $V=\operatorname{span}\{\chi_F:F\in\mathcal F_k\}$ is $D_{\mu,k}$. It is at most the expectation of $\sum_{j=0}^{gk}((1-a)/a)^j\binom{|R\cap R'|}{j}$, since $|F|\le gk$.

Let $\mathcal E$ be the event that the active flags contain a region from the support of $\mu$. Under the activation calibration, the maximum probability of $\mathcal E$ equals $\inf_{f\in V,\ f\ge\mathbf 1_{\mathcal E}}\mathbb E_\pi f$ by finite linear programming duality. For each such $f$,

$$
1\le\mathbb E_\nu f\le \sqrt{D_{\mu,k}}\,\|f\|_{L^2(\pi)}
\le C(a,gk)\sqrt{D_{\mu,k}}\,\mathbb E_\pi f.
$$

The last step is Eq. [(E2)](#eq-e-2) with degree $gk$.

On $\mathcal E$, choose a deterministic eligible region and apply its nontrivial logical Pauli with probability one half. Active stabilizer coins mask the translation for every query by Eq. [(A2)](#eq-clean), and the translation preserves the syndrome. Conditional on any such activation pattern, the paired logical probabilities are equal, so even a recovery given the pattern fails with probability at least one half on the event. This proves the bound.

For comparison, if $\mu$ is supported on at most $T$ predetermined regions of size at least $s$, then $D_{\mu,k}\ge T^{-1}((1-a)/a)^k\binom{s}{k}$. Every $k$-set of nonidentity generators belongs to $\mathcal F_k$ by choosing one incident qubit per generator, and the two sampled regions coincide with probability at least $1/T$. Thus $O(L)$ prescribed regions of size $\Theta(L)$, such as column regions or diagonal translates, cannot keep $D_{\mu,k}$ bounded at fixed $k\ge2$.

#### The fourth moment limits deformations of columns

There is a stronger obstruction for the standard product, even allowing arbitrarily many choices of codeword. Suppose the seed distance is at least $\delta n_1$ and the degrees are bounded. Fix $K<\infty$. Use the activation method of Appendix [A](#sec-mechanism) with the product flag law on every union of four incidence lists. Consider representatives of the form

$$
(u e_j^{\mathsf T}+ZH_2,\ H_1Z),\qquad 0\ne u\in\ker H_1,\quad e_j\notin\operatorname{row}H_2,\qquad |Z|\le K n_1.
$$

What is the probability that the active checks can clean one such representative on every singleton? For sufficiently small fixed $a>0$, depending on $K,\delta$ and the degree bounds, it is $O_K(n_2/n_1^2)$. At balanced lengths this is $O_K(n^{-1/2})$. The activation mechanism underlying Eq. [(14)](#eq-columns) achieves this order for $k=4$ and positive seed rate.

At least $\delta n_1/2$ nonzero coordinates $i$ of $u$ have $|Z_{i,*}|\le b=\lceil2K/\delta\rceil$, since $|Z|\le Kn_1$. In a row of this kind, form the subgraph of $\Gamma_2$ consisting of the selected check vertices from $Z_{i,*}$, their incident variables, and $j$. The checks in the component of $j$ cannot sum to $e_j$, since $[e_j]$ is nonzero in the row-space quotient. The other components have disjoint variable supports. Thus that row has a surviving site in the component of $j$, at Tanner distance at most $2b$ from $j$. Matching its $Z$ letter on a singleton requires an active elementary $Z$ generator incident on it. Such a generator has the same first coordinate and a check vertex within distance $2b+1$ of $j$ as its second coordinate. Different rows require distinct generators.

The resulting strip has at most $C_b n_1$ generators. Any four flags have product law by choosing one site from each generator. Hence its active count has the fourth central moment of a binomial, $O_b(n_1^2)$. For $a C_b\le\delta/4$, Markov's inequality gives probability $O_b(n_1^{-2})$ of the required count, and summing over $j$ proves the assertion. This bounds activation constructions of the stated form. The supremum defining $J_4$ also includes other compatible laws.

<a id="sec-app-g"></a>
<a id="sec-converse"></a>

## Appendix G. Query design and sequential sampling

**Pair-score mean.** Put $s=\lfloor2M/n\rfloor+1$ in Sec. [IV F](#sec-design). The union of the within-block cliques uses at most $n(s-1)/2\le M$ distinct pairs, for $0\le M\le\binom n2$. Conditional on the fault word $E$, the score has mean

$$
\mathbb E[\Phi\mid E]=\sum_B\frac{|B|}{n}(\bar X_B-p)^2\ge (W/n-p)^2.
$$

Here $\bar X_B$ is the fault fraction in block $B$. Only the repeated-site draws contribute at the independent reference, so $\mathbb E_Q \Phi=p(1-p)\lceil n/s\rceil/n$. Since the score has range length at most one and failure of the minimum-weight correction implies $W/n\ge\delta/2$, applying the one-sided Hoeffding bound to its mean gives Eq. [(17)](#eq-pairaudit). The opposite tail at $Q$ bounds the performance of this endpoint. The matching lower bounds in Proposition [2](#thm-budget) come from transcript ambiguity (Appendix [G.1](#sec-app-g-1)) and finite-sample discrimination (Appendix [G.2](#sec-rare)).

**Higher orders and the syndrome alarm.**

With unrestricted queries of order $k\ge2$, set $r=\lfloor k/2\rfloor$ and use the product $Z_r$ of the centered indicators at $2r$ independently and uniformly sampled sites, with replacement. A repeated index uses the same measured bit. Then $\mathbb E[Z_r\mid E]=(W/n-p)^{2r}$. At $Q$ its mean is the $2r$th central moment of a binomial proportion, bounded by $2\,r!/(2n)^r$ from the two-sided Hoeffding tail. For a distance promise $n=1000$, $d\ge200$ and $p=0.01$, the exact moments give population certificates of $1.223\times10^{-3}$, $4.624\times10^{-6}$ and $3.178\times10^{-8}$ at orders two, four and six, rounded up.

For the larger noise interval of Sec. [IV](#sec-order), take $\mu^+$ to be the bound in Eq. [(A3)](#eq-fold) or the exact $\mu_n$, and put $\gamma=d/n-p-\mu^+>0$. Use the score

$$
Y=\mathbf1_{\{c(S)/n>\mu^++\gamma/2\}}+(2/\gamma)^{2r}Z_r.
$$

For the pair budget, take $r=1$ and replace $Z_r$ by the partition score. If the syndrome alarm is absent, failure implies $W+c(S)\ge d$, hence $W/n-p\ge\gamma/2$. Thus $\mathbb E_P Y$ bounds failure for every $P$. At $Q$, bounded differences gives an alarm probability at most $\exp(-n\gamma^2/2)$. The remaining contribution is $O(n^{-r})$ for unrestricted queries and $O(n/(n+M))$ for the partition score. A one-sided Hoeffding radius with range length $1+2(2/\gamma)^{2r}$ gives coverage after clipping. The opposite tail at $Q$ gives the stated performance. At order one, use $U=1$. For a decoder guaranteed to correct below $\tau n$, the weight-only score applies with $\Delta_{\rm gap}=\tau-p>0$ [[31](#ref-31)].

<a id="sec-app-g-1"></a>

### G.1. A fixed menu of queries

Let $d\ge\delta n$ and fix $k<d$. A menu contains all singleton queries and at most $M$ nonsingleton sets of size at most $k$. Let $D_0=\max\{1,\lceil2C_k kM/d\rceil\}$, where $C_k$ bounds the size of a closed radius-$k$ neighborhood in the graph joining sites that share a check. If $H$ consists of the sites appearing in more than $D_0$ nonsingleton queries, then $|H|\le kM/D_0$. Its closed radius-$k$ neighborhood has size at most $d/2$. Clean a basis of logical representatives off this neighborhood and use the factorization in Eq. [(A1)](#eq-split) with only generators disjoint from $H$. The background includes all remaining noise.

Each retained generator lies in at most $w(1+D_0)$ query lists, counting the lists for its singleton sites. A list contains at most $gk$ generators. Choose the activation probability in Eq. [(A1)](#eq-split) as $a=1/q_0$ for a fixed power of two $q_0$. Let $b$ be the least integer with $q_0^b>w(1+D_0)q_0^{gk-1}$. Assign vectors in $\mathbb F_{q_0}^b$ to the retained generators. At each step, previously assigned vectors in any incident list rule out at most $q_0^{gk-1}$ values in their span. Greedy assignment outside these spans makes every list linearly independent. Activate a generator when its vector has zero dot product with one shared uniform seed $V\in\mathbb F_{q_0}^b$. The activations on every list have the product law. All generators activate when $V=0$, an event of probability $q_0^{-b}=\Omega((1+D_0)^{-1})$.

On the zero-seed event, the restriction of every cleaned logical representative to a queried set lies in the span of the restricted retained checks. Indeed, a symplectic witness to the contrary would be a Pauli supported on the query that commutes with the retained checks and anticommutes with a cleaned logical. One connected component of the witness anticommutes with that logical and meets its support. It has fewer than $d$ sites and therefore some generator detects it. This generator cannot intersect a second component. If it met $H$, its contact with the component would put $H$ within graph distance $k$ of the cleaned logical, contradicting the cleaning. The generator is therefore retained, contradicting the witness. Adding a uniform logical Pauli on the zero-seed event leaves every joint query observation unchanged by Eq. [(A2)](#eq-clean). Its contribution to the risk is at least $(1-4^{-\ell})q_0^{-b}=\Omega(n/(n+M))$. With Theorem [3](#thm-order) the population lower bound has order

$$
\max\left\{n^{-\lfloor k/2\rfloor},\frac{n}{n+M}\right\}.
$$

For an upper bound at higher order, fix $1\le j\le\lfloor k/2\rfloor$, partition the sites into balanced blocks of size comparable to $s$, and allow all sets of at most $2j$ sites within a block. If the largest block has size $s$, the budget is at most $C_jn(s-1)^{2j-1}$ because each site lies in at most $\sum_{\ell=1}^{2j-1}\binom{s-1}{\ell}$ nonsingleton sets. Sample a block $B$ with probability $|B|/n$, then draw $2j$ sites uniformly with replacement from $B$. The conditional mean of the centered product is

$$
\sum_B\frac{|B|}{n}(\bar X_B-p)^{2j}\ge(\bar X-p)^{2j},
$$

where $\bar X=W/n$. The binomial moment bound above gives reference expectation $O_{p,j}(s^{-j})$. For $p<\delta/2$, divide by $(\delta/2-p)^{2j}$ to bound minimum-weight failure. Choose $s$ of order $\min\{n,(1+M/n)^{1/(2j-1)}\}$ with a constant small enough to respect the budget, and optimize over $j$. The population upper bound is

$$
O_{p,\delta,k}\!\left(
\min_{1\le j\le\lfloor k/2\rfloor}
\max\left\{n^{-j},\left(\frac{n}{n+M}\right)^{j/(2j-1)}\right\}
\right).
$$

For $k=2,3$, the partition score in Sec. [IV F](#sec-design) gives the matching upper bound throughout the regime of Theorem [3](#thm-order). If queries of triples also permit their subsets, a menu of $M$ nonsingleton sets generates at most $4M$ such sets after taking the closure. Thus the lower bound is unchanged in order. The dependence on $M$ at $k\ge4$ remains open.

<a id="sec-rare"></a>

### G.2. Distinguishing a rare erasure

The alternatives of Theorem [3](#thm-order) and Appendix [G.1](#sec-app-g-1) reproduce the reference joint observations. Each adaptive transcript leaf, with private coins fixed, is a cylinder involving only its queried letters and the syndrome. Matching every allowed cylinder therefore matches the full transcript law at any sample size. An endpoint below the corresponding alternative risk cannot occur with probability $1-\alpha$ at $Q$, since honesty on that alternative bounds this probability by $\alpha$.

For the sampling term, let $P_{\rm all}$ fix all activations in Eq. [(A1)](#eq-split) to one and add a uniform logical shift on every execution. Its syndrome agrees with $Q$. For any one-execution leaf with query set $K$, Eq. [(A2)](#eq-clean) absorbs the shift, and the probability of that leaf is the reference probability conditional on all generators meeting that fixed $K$ being active. All other activations are irrelevant to its cylinder, since they leave the syndrome and queried letters unchanged. This conditioning event has probability at least $a^{gk}$ for $|K|\le k<d$. Hence the likelihood ratio $f=d\mathsf T_{\rm all}/d\mathsf T_Q$ is at most $a^{-gk}$, uniformly after any fixed past and, because the marginal agrees, conditional on the current syndrome.

For $P_\eta=(1-\eta)Q+\eta P_{\rm all}$ with $0<\eta\le1/2$, every recovery has risk at least $\eta(1-4^{-\ell})$. The one-execution likelihood ratio of the mixture is $1+\eta(f-1)$. Since $\mathbb E_Q f=1$, $\mathbb E_Q[(f-1)^2]\le a^{-gk}$, and $-\log(1+y)\le-y+2y^2$ for $y\ge-1/2$, the one-execution divergence from $Q$ is at most $2\eta^2a^{-gk}$. The argument also holds in each conditional law after a fixed past. The chain rule gives

$$
D_{\rm KL}(\mathsf T_Q\Vert\mathsf T_{P_\eta})\le2N\eta^2a^{-gk}.
$$

An endpoint $u_0<\eta(1-4^{-\ell})$ with performance probability at least $1-\alpha$ defines a test by the event $U\le u_0$. Both errors are at most $\alpha$. By the log-sum inequality the divergence is at least $(1-2\alpha)\log[(1-\alpha)/\alpha]\ge\tfrac14\log(1/\alpha)$. Taking $\eta=c\min\{1,\sqrt{\log(1/\alpha)/N}\}$ for a sufficiently small $c=c(a,g,k)>0$ contradicts the divergence bound. This proves the sampling lower bound of Proposition [2](#thm-budget).

<a id="sec-screenproof"></a>

### G.3. Proof of Proposition 3

<a id="tab-screen"></a>

**Table G1. Probes required for an $O(1/N)$ confidence endpoint.** The per-execution cap holds on every run. The two total costs are expectations under the independent reference $Q$ at fixed confidence.

| Resource | Cost |
|---|---:|
| Hard cap on sites per execution | $\Theta(\log N)$ |
| Expected total sites at $Q$, with each count set before its first letter | $\Theta(N\log N)$ |
| Expected total sites at $Q$, with stopping based on the letters | $\Theta(N)$ |

Executions are processed in sequence. In the second row, the count can depend on the current syndrome, earlier executions and private randomness. Query locations within that count can depend on the letters. In the last row, the logarithmic cap and a deterministic $O(N)$ total budget can hold simultaneously, with an inconclusive outcome on exhaustion. Constants may depend on the noise, code bounds, confidence and constant in the performance target.

Read sites in random order, doubling the number examined at each stage. Stop if the fault fraction falls below a cutoff between its reference mean and the fraction required for failure. At $Q$ the probability of reaching a long prefix decays exponentially, so the average cost per run stays bounded. A failed word, by contrast, triggers an alarm with probability bounded away from zero. The proof below gives a 1,000-qubit example with fewer than 20 probes per run on average at $Q$.

**Upper bound.** For $p<\delta/2$, a failure has $W/n\ge p+\beta$, with $\beta=\delta/2-p$. In the extended interval, first apply the syndrome alarm defined above and set $\beta=\gamma/2$. Every failure that reaches the screening step then has $W/n\ge p+\beta$. In the regime of Proposition [3](#prop-screen), $\beta$ is bounded away from zero, and the syndrome alarm at $Q$ has probability $\exp[-\Omega(n)]$.

Sample sites in a uniform random permutation. At each prefix $m_j=2^jm_0$, dismiss the execution if the observed fault fraction is below $p+\beta/2$. Raise an alarm if the execution survives the final prefix $m_J$. For any failed word that reaches screening, the probability that its full prefix at stage $j$ falls below the cutoff is at most $\exp(-m_j\beta^2/2)$ by the sampling-without-replacement tail bound [[43](#ref-43), [53](#ref-53)]. Choose $m_0$ so that the sum of these probabilities is at most $1/2$. Under any $P$ the alarm probability $\theta$ is at least half the failure probability. Under $Q$, survival through prefix $j$ entails an i.i.d. upper-tail event with the same bound. Take $m_J$ to be the first prefix for which this bound is at most $\alpha/(4N)$. Then $m_J=O(\log N)<n$ for large $n$, and the expected count at $Q$ is at most

$$
m_0+\sum_{j\ge0}m_{j+1}\exp(-m_j\beta^2/2)=O(1).
$$

On zero alarms report $\min\{1,2(1-\alpha^{1/N})\}$, and report one otherwise. If the zero-alarm endpoint lies below the risk, zero alarms occur with probability less than $\alpha$. At $Q$ any alarm occurs with probability at most $\alpha/2$ for large $n$. By Markov's inequality a budget of a sufficiently large constant times $N$ is exhausted with probability at most $\alpha/2$ at $Q$. Reporting one on exhaustion preserves coverage. Reading the whole final prefix and applying the same decision rule afterwards gives the upper bound with a preassigned count.

**Lower bound.** Use $P_\eta=(1-\eta)Q+\eta P_{\rm all}$ from Appendix [G.2](#sec-rare), with risk at least $3\eta/4$ and the same syndrome law as $Q$. A test of $Q$ against $P_\eta$ with both errors at most $\alpha$ requires relative entropy at least $h_\alpha=(1-2\alpha)\log[(1-\alpha)/\alpha]$ from $Q$ to $P_\eta$. Conditional on the past and the current syndrome, the mixture assigns probability at least $1-\eta$ times the reference probability to every transcript event. The one-execution divergence is therefore at most $-\log(1-\eta)\le2\eta$ for $\eta\le1/2$. Taking $\eta$ to be a sufficiently small constant times $1/N$ rules out an endpoint below $3\eta/4$.

If the endpoint is at most $C/N$, choose $\eta=2(C+1)/N$. The event $U\le C/N$ defines a test with the stated errors. The decision to start querying precedes the first letter. By the chain rule only queried executions contribute, so at $Q$ the expected number queried is at least $h_\alpha/(2\eta)=\Omega(N)$.

For counts fixed before the first letter, set $m=\lfloor\log N/(2g\log(1/a))\rfloor$, with $a$ from Eq. [(A1)](#eq-split). For a count at most $m<d$, the conditional divergence given the past, coins and syndrome is at most $2\eta^2 a^{-gm}$ by Appendix [G.2](#sec-rare). If $N_{>m}$ executions are assigned more than $m$ letters, then

$$
h_\alpha\le 2N\eta^2 a^{-gm}+2\eta\,\mathbb E_Q N_{>m}.
$$

The first term is $O(N^{-1/2})$, so $\mathbb E_Q N_{>m}=\Omega(N)$. With a hard cap of $m$, the same likelihood bound applies to every leaf, including early stops, and the first term alone tends to zero. This proves the two logarithmic costs. $\square$

**Finite example.** With $n=1000$, $d\ge200$ and $p=0.01$, screen prefixes of $16,32,64,128,256$ sites with respective continuation thresholds of $1,2,4,7,14$ faults. By monotonicity in the marked sites, survival at weight 100 lower-bounds detection for every failed word. Propagating the surviving counts with hypergeometric increments at weight 100 and binomial increments at $Q$ gives a detection probability of at least $0.72421$ on a failed word. At $N=10^5$, the mean count is $19.543$ probes per execution at $Q$, and the probability of any alarm is below $0.012$. The zero-alarm 95% upper bound is below $4.137\times10^{-5}$.

<a id="sec-app-h"></a>
<a id="sec-gibbs-proof"></a>

## Appendix H. Local Gibbs noise certificates and stochastic domination

<a id="sec-localproof"></a>

### H.1. Proof of Proposition 4

For exact agreement, $F=\log(P/Q)$ is a sum of interaction terms, one-site terms and a constant. Agreement of the corresponding marginals makes $(\mathbb E_P-\mathbb E_Q)F=D(P\Vert Q)+D(Q\Vert P)$ zero, so $P=Q$ [[54](#ref-54)].

For approximate agreement, replace the letter at $i$ by an independent draw from $q$, giving $P^{(i)}=q\otimes P_{-i}$. Set $\delta_i=\max_x\|P(E_i\in\cdot\mid E_{N_i}=x)-q\|_{\mathrm{TV}}$, with total variation equal to half the $\ell^1$ distance. Write $D_i=D(P\Vert P^{(i)})+D(P^{(i)}\Vert P)$. By the chain rule and the Gibbs neighborhood property, $D_i$ is the symmetrized relative entropy of $P(E_i\in\cdot\mid E_{N_i}=x)$ and $q$, averaged over $P_{N_i}$. The lower bound $\kappa$ on full-conditionals holds under any partial conditioning by averaging. Thus each neighborhood configuration has probability at least $\kappa^{|N_i|}$. Applying Pinsker's inequality twice at a maximizer of $\delta_i$ gives $D_i\ge4\kappa^{\Delta_{\rm int}}\delta_i^2$.

For the upper bound, expand $F(e)=\sum_A\phi_A(e_A)$ by inclusion–exclusion around the all-identity word. If $e_B^0$ agrees with $e$ on $B$ and is identity elsewhere, then $\phi_A(e_A)=\sum_{B\subseteq A}(-1)^{|A|-|B|}F(e_B^0)$. Only subsets of interaction sets and singletons can contribute, since each local term has a vanishing difference along any coordinate outside its support. For $i\in A$, pair the terms with and without $i$. Each difference is the full-conditional log ratio of $e_i$ to $I$ under $P$ minus the same log ratio under $q$. Each of the two letter probabilities differs from its reference value by at most $\delta_i$, and all four probabilities are at least $\kappa$. The log ratio difference is therefore at most $2\delta_i/\kappa$ in absolute value. There are $2^{|A|-1}$ pairs, giving $\|\phi_A\|_\infty\le2^{|A|}\delta_i/\kappa$.

The laws $P$ and $P^{(i)}$ have the same marginal off $i$, and $\log(P^{(i)}/Q)$ depends only on those letters. Consequently

$$
D_i=(\mathbb E_P-\mathbb E_{P^{(i)}})F
=\sum_{A\ni i}(\mathbb E_P-\mathbb E_{P^{(i)}})\phi_A.
$$

Each contributing $P_A$ is within $\varepsilon$ of $Q_A$ by projection, and so is $P^{(i)}_A=q\otimes P_{A\setminus\{i\}}$. The expectation difference is therefore at most $4\varepsilon\|\phi_A\|_\infty$. Each contributing $A$ with $s$ sites besides $i$ is among the $\binom{\Delta_{\rm int}}{s}$ such subsets of $\{i\}\cup N_i$. Hence $D_i\le4\varepsilon\delta_i\kappa^{-1}\sum_{s=0}^{s_{\max}-1}2^{s+1}\binom{\Delta_{\rm int}}{s}$. Divide by the lower bound's coefficient and cancel $\delta_i$ when positive to obtain $\delta_i\le C_{s_{\max},\Delta_{\rm int},\kappa}\varepsilon$. Applying the total variation bound to the fault event proves Eq. [(19)](#eq-gibbs).

<a id="sec-caps"></a>

### H.2. Conditional probabilities and stochastic domination

Testing each closed neighborhood $\{i\}\cup N_i$ to total variation $\varepsilon$ gives the cap $p+\varepsilon/q_*^{\Delta_{\rm int}}$ without a lower bound on conditional letter probabilities. For a neighborhood configuration $x$ with reference mass $m=Q(E_{N_i}=x)$, take $c=p+\varepsilon/m$ when $c<1$. The function $\mathbf1_{\{E_{N_i}=x\}}(\mathbf1_{\{E_i\ne I\}}-c)$ has range length one and reference expectation $-\varepsilon$. Its expectation under $P$ is at most zero, which proves the cap at $x$. Since $m\ge q_*^{\Delta_{\rm int}}$, the displayed uniform cap follows. More generally, suppose changing the exterior of a radius-$R$ neighborhood while holding the neighborhood letters (excluding the center) fixed changes the full-conditional fault probability by at most $\zeta(R)$. By averaging over the exterior, the neighborhood test gives the full-conditional cap $p+\varepsilon/q_*^{\Delta_R}+\zeta(R)$, where $\Delta_R$ bounds the number of tested neighbors of a center.

Under the interaction bound $\Lambda_{\rm int}$ of Sec. [V A](#sec-gibbs), changing the neighborhood multiplies the unnormalized weight of each letter by a factor in $[e^{-\Lambda_{\rm int}},e^{\Lambda_{\rm int}}]$. Normalizing and averaging over the neighborhood bounds each conditional letter probability below by $e^{-2\Lambda_{\rm int}}$ times its one-site marginal. Thus $\kappa=e^{-2\Lambda_{\rm int}}(q_*-\varepsilon)$ is admissible when $\varepsilon<q_*$. The conditional fault odds are the sum of the nonidentity weights divided by the identity weight, so the odds at two neighborhoods differ by at most a factor $e^{2\Lambda_{\rm int}}$. Comparing to a neighborhood with fault probability no larger than the marginal proves Eq. [(20)](#eq-odds).

A uniform full-conditional cap $u$ also bounds the fault probability given any previously exposed fault indicators, by averaging over all unseen letters. To couple sequential draws, compare each draw's conditional probability and the constant $u$ to the same fresh uniform random number. The actual fault indicators are then dominated coordinatewise by independent Bernoulli$(u)$ indicators. For $u\le1/2$, a fixed $s$-set is at least half faulty with probability at most $[2\sqrt{u(1-u)}]^s$ by the binomial Chernoff bound. Appendix [B.2](#sec-app-b-2) supplies a connected set of size $s\ge d$ with at least half its sites faulty on every minimum-weight failure. Summing over at most $n\Delta_0^{2(s-1)}$ connected sets at each size gives Eq. [(21)](#eq-cluster), as in the connected-cluster threshold method of Kovalev and Pryadko [[47](#ref-47)].

The Gibbs hypothesis concerns the unconditional Pauli law in one storage interval. Eliminating unobserved bath variables or conditioning on the syndrome can generate additional effective interactions. Exact identification uses interaction-size marginals because pair marginals can leave higher-order interactions undetermined. For example, take disjoint local $m$-site blocks, $m\ge3$, and multiply the reference density on each block by $1+t\prod_{i\in A}f(E_i)$, where $f(a)=\mathbf1_{a\ne I}-p$ and $0<|t|<1$. This gives a positive finite-range Gibbs law with every marginal of order below $m$ identical to $Q$. Integrating out any letter removes the perturbation, whereas $\mathbb E_P\prod_{i\in A}f(E_i)=t[p(1-p)]^m$.

<a id="sec-localexample"></a>

### H.3. A one-site test on the rotated patch

Consider the rotated patch with ideal readout and an external bound $\Lambda_{\rm int}\le1$. If all one-site fault marginals are at most $m$, Eq. [(20)](#eq-odds) gives the full-conditional cap $u=e^2m/(1-m+e^2m)$. In either CSS sector the residual of a failed minimum-length correction contains a path of length $s\ge d$ with at least half its edges faulty (Appendix [B.1](#sec-app-b-1)). Each sector fault is a physical Pauli fault, so the domination bound applies to the increasing physical-fault count event on the path. Counting at most $4d^2\,3^{s-1}$ oriented paths over both sectors gives risk at most $4d^2z^d/[3(1-z)]$ when $u<1/2$ and $z=6\sqrt{u(1-u)}<1$.

At $d=127$, take $10^5$ independent samples per site and accept if every site has at most 160 faults. Set $m=0.002$ and let $D_{\rm Ber}$ denote binary relative entropy. If any marginal exceeds $m$, acceptance requires that particular site to pass, with probability at most $\exp[-10^5 D_{\rm Ber}(0.0016\Vert m)]<0.01351$. Thus reporting $5.31\times10^{-14}$ on acceptance and one otherwise gives a valid upper confidence bound with coverage above 98% under $\Lambda_{\rm int}\le1$. At the independent reference $p=0.001$, the probability of rejection is at most $d^2\exp[-10^5D_{\rm Ber}(0.0016\Vert p)]<0.004$. The bounds use independence across samples at each site, so the $1.6129\times10^9$ site measurements may share executions via parallel readout.

<a id="sec-app-i"></a>
<a id="sec-deviceproof"></a>

## Appendix I. Spacetime inference and experimental checks

<a id="sec-stproof"></a>

### I.1. Proof of Proposition 5

Write the law of the $N_{\rm mech}$ binary mechanisms as the exponential of a sum of potentials. The sum of the oscillations of nonsingleton potentials incident on any bit is at most $\Lambda_{\rm st}$, including terms joining different times as well as locations. For bit $i$, subtracting the potentials at bit values zero and one bounds the change in its log odds across the other bits' configurations by $2\Lambda_{\rm st}$. Thus its minimum and maximum full-conditional fault probabilities $l_i,h_i$ obey $[h_i/(1-h_i)]/[l_i/(1-l_i)]\le\Gamma=e^{2\Lambda_{\rm st}}$. Every partial conditional probability belongs to $[l_i,h_i]$ by averaging.

For a detector containing bit $i$, condition on all other bits. The conditional probability that $\mathbf D_j=1$ is either the conditional probability of one at $i$ or its complement. Both are at least $l_i$ on the low-fault branch. Thus $l_i\le\min_{j:H_{ji}=1}m_j$, proving $h_i\le u$ by the odds inequality. Using a common maximum of the detector bounds in place of $m$ is conservative. Sequential generation with independent uniforms couples the fault set below independent Bernoulli$(u)$ bits. On failure a nontrivial connected component of the residual has at least $d_{\rm circ}$ bits, at least half faulty. Indeed each component separately has zero detector sum, one must have nonzero logical sum, and toggling it preserves feasibility. The argument of Appendix [B.2](#sec-app-b-2) now bounds the probability by the sum over sizes $s\ge d_{\rm circ}$ of $N_{\rm mech}\Delta_{\rm c}^{2(s-1)}[2\sqrt{u(1-u)}]^s$. This proves Eq. [(23)](#eq-circuitbound), with exponential suppression in circuit distance for a uniform gap $z_{\rm c}<1$ and $\log N_{\rm mech}=o(d_{\rm circ})$. A diagonal history model can use the same bound when its pushforward is a classical mechanism law satisfying the hypotheses.

For the consistency test in Proposition [5](#prop-st), reveal the mechanism bits of one detector in any order. If its current odd probability is $q$, the next odd probability is at most $q(1-l_i)+(1-q)h_i$. The affine map is increasing since $l_i+h_i\le1$. Its fixed point $h_i/(h_i+l_i)$ is at most $\Gamma/(1+\Gamma)$, since the odds bound implies $h_i/l_i\le\Gamma$. Start at zero and iterate. The marginal bound survives mixtures of laws sharing these constants. Inference of a uniform conditional cap from a pooled detector mean requires the pooled law itself to satisfy the hypotheses.

For the illustrative repeated-measurement model, use the binary edge law of each sector separately with the stated conditional and oscillation bounds. Every edge has at least one detector endpoint. With the temporal closing convention of Appendix [B.1](#sec-app-b-1), a failed minimum-length chain contains a terminal path of length at least $d$. There are at most $6d^2T$ starting orientations over both sectors and at most five continuations per step. For $v=10\sqrt{u(1-u)}<1$ the bound is $6d^2T v^d/[5(1-v)]$. At $m=0.006$, $\Lambda_{\rm st}=0.1$ we have $v<0.852357378$, giving the quoted result for $d=T=201$. This calculation needs neither independence between the two sectors nor a physical readout at each edge.

<a id="sec-app-i-2"></a>

### I.2. Detector-only ambiguity and circuit distance

For unrestricted Pauli mechanism laws and a single logical bit, let $v$ satisfy $Hv=0$ and $L_{\rm log}v=1$. Adding an independent fair multiple of $v$ to any history leaves its detectors unchanged shot by shot and makes the logical bit fair conditional on the detector string. Choosing one history per detector string and removing its logical bit using $v$ gives zero optimal error. Mixtures realize every optimal error between zero and $1/2$ at fixed detector law. The stacked maps in all six archives have full row rank, so every recorded detector string paired with its logical label lies in the image. Theorem [2](#thm-loss) enforces the stronger joint condition that includes physical probes.

Using Stim v1.15.0 [[55](#ref-55)], we flatten each supplied detector error model and take one binary column per error instruction, combining all its components by parity, including those separated by a caret. We use the allowed flips, without fitting independent probabilities. There are 3,245 and 3,243 columns for $d=3$, 11,879 and 11,877 for $d=5$, and 25,897 and 25,895 for $d=7$, in $X,Z$ order. No column has zero detector support. Counting two mechanisms as adjacent when they share a detector, the maximum numbers of distinct neighboring mechanisms are 158, 258 and 268. After projection and grouping, the same counts are 14, 22 and 22. Counting mechanisms incident on a single detector instead gives maxima of 56, 80 and 80 before projection and 8, 12 and 12 afterward. Both bases give the same maxima.

A witness from original columns with at most two detector endpoints gives the distance upper bound. For the lower bound choose the row projection $\Pi$ that retains all terminal detectors and the earlier detectors whose first coordinate is odd for $X$ and even for $Z$. The code checks that every column of $\Pi H$ then has at most two endpoints. Add a common boundary vertex for missing endpoints, including a loop for a zero-endpoint mechanism. An undetected set gives an even subgraph, since the boundary parity is forced by the others. If its logical label is odd, at least one closed trail in a decomposition has odd label. Breadth-first search in the graph doubled by accumulated label finds the shortest such walk by connecting opposite copies of a vertex. A walk may repeat edges, which cancel in pairs modulo two. Removing detector constraints can only decrease distance. The projected lower bounds and full witnesses coincide. These are distances for the supplied binary dictionaries, with the stated observable and boundaries.

<a id="sec-willowstats"></a>

### I.3. Sampling and scope of the comparison

We use one patch placement per distance in both bases ($\mathrm{q6\_7}$ at distances three and seven and $\mathrm{q6\_5}$ at distance five), each with a 30-round record [[21](#ref-21)]. The archive identifies the SI1000 noise circuit and the `harmony_decoder_with_si1000_prior` ensemble of 51 correlated matching decoders. We read the detector parities from `detection_events.b8` and score Harmony by unpacking and XORing `obs_flips_actual.b8` and `obs_flips_predicted.b8` shot by shot in little-endian bit order. Google's protocol uses five random initialization strings and their five bitwise complements [[4](#ref-4), [21](#ref-21)]. In each of the six 30-round files, the sweep-bit records contain ten distinct settings, constant within consecutive blocks of 5,000 shots. Every final 25,000-shot evaluation pool therefore contains five settings. For the D56 comparison, we additionally match each little-endian sweep row to its detector row in the four other distance-seven $Z$ durations. File offsets alone give no acquisition timestamps.

The block test evaluates the common conditional odds-ratio cap required of the low-fault dictionary by the observed detector frequencies. For edge inference, the conditional model and parity constraints act on the law of a uniformly drawn shot from each block or pool, and the resulting cycle sum upper-bounds optimal single-basis decoding error under that law. Applying this argument to a pool requires the pooled law itself to satisfy the model, since mixtures of admissible preparations need not preserve a bound on full-conditional odds. In the prior sweep, $\xi$ rescales the archived SI1000 mechanism probabilities directly.

For independent Bernoulli trials with possibly different probabilities, concavity of the log bounds the moment-generating function of the count by the binomial one at their mean. Inverting $N D_{\rm Ber}(\hat p\Vert q)=\log(1/\alpha)$ on the appropriate side gives one-sided limits for the average probability. Each simultaneous 95% bound covers its stated family by a union bound, allowing correlation among statistics from the same shot. The full-record detector upper limits use $0.05/4800$ each. The pointwise logical bands use 0.025 per tail. For the retrospective diagnostic, split each full file into ten consecutive groups of 5,000 and allocate $0.05/48000$ to each lower limit. The sensitivity analysis applies the same bound to the reported group using $0.05/[4800N(N+1)/2]$ with $N=50{,}000$, covering all contiguous intervals for all 4,800 detectors and allowing arbitrary data-dependent endpoints within the six files.

The largest group count is 4,123 of 5,000 (82.46%) for detector 56 in the distance-seven $Z$ file. Detector 56, at coordinates $(5,11,1)$, also appears alone in a mechanism. Its ten group frequencies range from 17.10% to 82.46%, with 22,452 firings (44.904%) over the full file. The next-largest whole-file frequency in that record is 13.584%. The 30-round block counts in archive order are 4,036, 4,123, 3,906, 3,946, 1,214, 1,207, 1,165, 1,107, 855 and 893. In a retrospective screen we compared equality and inequality for every pair among four local sweep bits (28, 29, 35 and 36), giving 12 candidate rules. Only equality of bits 28 and 35 identifies every block above 2,500 firings. Keeping the rule and threshold fixed gives 10/10 matching blocks at each of 10, 13 and 50 rounds and in a subsequent 70-round check. Each score counts preparation blocks. The public files support an association across durations, without establishing causality or independence among these settings.

If each shot law in the group satisfies the low-fault branch with a common interaction bound, a lower firing limit $q_-$ requires a conditional odds-ratio cap of at least $q_-/(1-q_-)$. The simultaneous lower probability limit across 48,000 tests $0.7952063$ implies $\Lambda_{\rm st}\ge\frac12\log[0.7952063/(1-0.7952063)]$. Protecting all contiguous intervals gives a probability lower limit of 0.77859 and $\Lambda_{\rm st}\ge0.628$ after downward rounding. The corresponding lower limits on the common odds-ratio cap are about 3.88 and 3.52, respectively.

<a id="sec-contrast"></a>

### I.4. Proof of Theorem 4 and evaluation of the cycle bound

**Attenuation of a parity.** Condition on any positive-probability event measurable outside the set of interest, then reveal its bits sequentially. The conditional probability of the next bit, even given the exposed prefix, is in $[l_i,h_i]$ by the tower property. If the current odd probability is $q$, the next one lies between $l_i+(1-l_i-h_i)q$ and $h_i+(1-l_i-h_i)q$. Both slopes are nonnegative. The odds bound implies $h_i\le\Gamma l_i$, so the lower intercept is at least $(l_i+h_i)/(1+\Gamma)$ and the upper at most $\Gamma(l_i+h_i)/(1+\Gamma)$. Iterating from zero gives Eq. [(24)](#eq-paritystrip). For a group $g\subseteq A_y$, the attenuation product over $g$ is at least the product over $A_y$. Applying the conditional upper bound to $g$ and the unconditional lower bound to $A_y$ gives $\Pr(Y_g=1\mid (Y_{g'})_{g'\ne g})\le\Gamma\Pr(y^{\mathsf T}\mathbf D=1)$ on every conditioning event of positive probability. At $\Gamma=1$ both parity inequalities coincide, recovering independent parity multiplication.

For simultaneous limits $m_y^-\le\Pr(y^{\mathsf T}\mathbf D=1)\le m_y^+$, use

$$
L_y=-\log\!\left[1-(1+1/\Gamma)m_y^-\right],\qquad
U_y=-\log\!\left[1-(1+\Gamma)m_y^+\right].
$$

Set the upper limit to infinity at or above the singularity. A lower limit above $\Gamma/(1+\Gamma)$ excludes the model, and equality gives $L_y=\infty$. For an internal edge define $T_{bc}=\min\{U_b,U_c,(U_b+U_c-L_{b+c})/2\}$, omitting indeterminate contrasts. This expression is a dual bound obtained by adding two upper constraints and subtracting one lower constraint. Negative values signal incompatibility. A valid cap is $\Gamma(1-e^{-T_{bc}})/(1+\Gamma)$. This method also permits linear optimization over a larger set of finite constraints, with all unmeasured $x_i$ nonnegative. A common confidence event suffices for choosing the best contrast after inspection. If a full conditional law has $h_i=l_i=1/2$, all sums including it are infinite and the direct subset inequality remains available.

**Logical cycles.** At a projected decoding failure the true and chosen chains differ by an even subgraph since the boundary parity is forced. Its simple-cycle decomposition contains an odd logical cycle $C$. Toggling $C$ cannot reduce the correction weight. Along $C$ the actual bits are the complements of the correction bits, so $\sum_{g\in C}w_g(Y_g-1/2)\ge0$.

**Domination on a fixed cycle.** Discard the zero-weight edges from this event. In any fixed ordering of $C_+$ let $q_g$ be the conditional probability of $Y_g=1$ given the previously exposed bits. Averaging the full conditional over unrevealed bits gives $q_g\le u_g$ on every prefix of positive probability. Set $q_g=0$ on null prefixes. Take independent $V_g\sim\operatorname{Unif}[0,1]$ and construct the actual cycle marginal recursively by $Y_g=\mathbf 1\{V_g\le q_g\}$. On the same space put $Z_g=\mathbf 1\{V_g\le u_g\}$. Then $Y_g\le Z_g$ almost surely, and the half-weight event is increasing. Its probability is at most $T_C$. The independent law attains this value for the fixed event if the only constraints on these bits are their conditional caps. The circuit dictionary and the measured parities can impose further restrictions.

The exponential Markov bound for the comparison variables gives

$$
T_C\le\prod_{g\in C_+}\big[(1-u_g)e^{-w_g/2}+u_g e^{w_g/2}\big]
=\prod_{g\in C}z_g.
$$

Taking a union bound proves Eq. [(25)](#eq-cycleweight). Clipping assigns zero decoding weight to edges with caps of at least one half. A logical cycle made entirely of such edges contributes one by itself. We check for it by propagating vertex parities on the zero-weight subgraph.

**Exact evaluation.** For $S\subseteq C_+$ write $m(S)=\prod_{g\in S}u_g\prod_{g\in C_+\setminus S}(1-u_g)$. The log ratio $\log[m(C_+\setminus S)/m(S)]$ equals $2\sum_{g\in S}w_g-\sum_{g\in C_+}w_g$. Hence

$$
T_C=\sum_{S\subseteq C_+}m(S)\,\mathbf 1\{m(S)\le m(C_+\setminus S)\}.
$$

For rational caps, integer products decide every comparison, including ties. For a nonempty positive-weight set the smaller mass of each complementary pair contributes, with both masses contributing at equality. For equal caps of 0.05, lengths three, five and seven give binomial tails of $0.00725$, $0.001158125$ and $0.000193578125$. The respective exponential bounds are about 11.4, 13.6 and 15.4 times as large.

**Absorbing boundaries.** For the six dictionaries the interior labels are zero. More generally solve $(L_{\rm log})_{bc}=\phi_b+\phi_c$ modulo two on interior edges. Changing labels by this coboundary, with $\phi=0$ on the common boundary, preserves cycle labels. When a solution exists, every odd simple cycle other than a loop must enter and leave the boundary through different transformed labels. Split it into two absorbing terminals indexed by those labels and orient from zero to one. Every eligible cycle is counted once as a simple path. If an interior odd cycle prevents this reduction, Eq. [(25)](#eq-cycleweight) still applies, but the boundary-only implementation must be replaced.

Let $B_{ef}=z_f$ if the oriented interior edge $f$ can follow $e$ without traversing the same edge in reverse, and zero otherwise. Write $s_e$ for $z_e$ times the sum of entry factors at its tail, $t_e$ for the sum of exit factors at its head, and $D_0$ for the sum over odd loops and paths with no interior edge. The nonbacktracking envelope is

$$
U_{\rm walk}=D_0+\sum_{j\ge0}s^{\mathsf T}B^j t.
$$

The boundary is never an internal vertex. All simple paths appear, and repeated-vertex walks only enlarge the sum. After $N$ terms, if $v>0$ and $Bv\le qv$ with $q<1$, the remainder is at most $(s^{\mathsf T}v)\max_e[(B^Nt)_e/v_e]/(1-q)$ by positivity. The inequality also certifies spectral radius below one. Conversely a positive vector with minimum componentwise ratio above one on a reachable strongly connected component that can reach an exit certifies divergence when its edges have positive factors.

For a given positive $v$ the smallest usable $q$ is $\max_e (Bv)_e/v_e$. We generate candidates by starting from the ones vector and repeatedly updating $v\leftarrow\mathbf1+Bv$. The final inequality verifies each candidate directly.

For a separate diagnostic in the scale sweep, the code enumerates shortest simple paths by depth-first search with a distance-to-exit cutoff. Decimal evaluation of edge factors and an outward allowance on sparse nonnegative products bracket the prefixes and tail. The sparse kernels have at most 64 terms per row, with relative padding $2^{-44}$ and an absolute underflow allowance $10^{-290}$ per update. The positive-vector inequalities are checked on the resulting enclosures. The release retains the iteration counts, finite prefixes and tail bounds.

**Splitting the sum by length.** For an absorbing-boundary representation and integer $L_0\ge2$, define

$$
\begin{aligned}
S_{L_0}&=\sum_{\substack{C:\,L(C)=1\\ |C|\le L_0}}T_C,
& R_{L_0}&=\sum_{j\ge L_0-2}s^{\mathsf T}B^jt,\\
P_{\rm fail}&\le U_{L_0}=S_{L_0}+R_{L_0}
& &\le U_{\rm walk}.
\end{aligned}
$$

A walk in the term with power $j$ has two boundary edges and $j+1$ interior edges. Thus $R_{L_0}$ starts at length $L_0+1$. The short sum handles all odd loops and two-edge cycles. Each longer simple path occurs in the tail with its Chernoff factor. The second inequality follows by bounding each short term by its Chernoff product and restoring the omitted nonsimple short walks. The same argument at a single length shows that $U_{L_0}$ is nonincreasing with the cutoff. Both contributions are nonnegative, so a certified lower endpoint at or above the guessing ceiling for either contribution makes the hybrid bound inconclusive.

<a id="sec-app-i-5"></a>

### I.5. Comparison protocols

**Mechanism dictionary.** With the binary mechanisms and projection of Appendix [I.2](#sec-app-i-2), the retained detector counts at distances three, five and seven are 124, 372 and 744, the nontrivial group counts are 487, 1,701 and 3,643, and the maximum projected detector incidences are 8, 12 and 12 in both bases. The maxima of distinct neighboring grouped mechanisms are 14, 22 and 22. At most 14, 16 and 16 mechanisms, respectively, merge into a signature. No zero-endpoint logical group occurs. At distance seven, 3,435 zero-signature mechanisms per basis are omitted from the chain but retained in the original parity analysis.

**Two controls using the prior.** At scale $\xi\in[0,1]$ replace each archived probability $p_i$ by $\xi p_i$. Under independence the group rate is $[1-\prod_{i\in g}(1-2\xi p_i)]/2$. The walk envelope is nondecreasing in this scale, and bisection brackets each crossing with an upper estimate including the tail and a lower estimate from a finite prefix. In Fig. [5](#fig-device)(a), the distance-seven all-walk endpoints are below 0.030 at $\xi=1/2$. The two crossings of 0.1 are bracketed between 0.620 and 0.622.

The second control adds an external anchor to the conditional-odds assumption by imposing full-conditional caps $h_i\le h_i^*=\min\{1/2,\Gamma p_i/(1-p_i+\Gamma p_i)\}$ at the SI1000 probabilities. Sequential exposure bounds the group rate conditional on previous groups by $1-\prod_{i\in g}(1-h_i^*)$. At $\Lambda_{\rm st}=0.1$ the resulting walk calculation is inconclusive in every configuration, with spectral radius above 1.07 in both distance-seven graphs.

For the matched comparison in Table [3](#tab-willow-summary), sample the original SI1000 detector error model at $\xi=1$ with Stim v1.15.0. Draw 6,000 shots per configuration using seeds 729001 through 729006 in distance order, $X$ then $Z$. Save the actual detector and logical bits to make the comparison replayable across sampler builds. For each configuration, form one greedy decoder from the nominal projected group rates. It greedily pairs detectors in descending order of positive savings over separate boundary routing, breaks ties by a fixed ordering and sends remaining vertices to their nearest boundaries. The parity of the arrivals at boundary one, adjusted by the vertex gauge, gives the prediction. Use identical retained detector indices, weights and tie breaking on simulated and experimental shots. The nominal whiskers use one-sided exact binomial upper limits at noncoverage $0.05/6$ each, rounded outwards. The greedy and Harmony predictions in this paired comparison use identical shots and logical labels. At distance-seven $Z$, greedy alone misses 8,209, Harmony alone misses 676, and both miss 778. The [decoder results](code/device/results/willow_comparison.json) contain all four paired counts for every configuration. The packaged grouped-edge sampler provides a separate independent-prior calculation.

**Validation with logical labels.** In each configuration the projected minimum-weight matching decoder uses the greedy decoder's retained detectors and nominal projected group rates $q_e$. Its edge weights are $\log[(1-q_e)/q_e]$, with the dictionary's observable bit attached to each edge. We run ordinary matching with PyMatching 2.3.1. The two projected rules predict from detectors alone. We score those predictions and the archived Harmony predictions against the experimental logical flip on rows 25,001–50,000. For each fixed rule we bound the mean of independent error indicators with possibly different probabilities, conditional on the five preparations used. For an observed fraction $r$ in $n$ shots we invert the lower-tail bound $\exp[-nD_{\rm KL}(r\Vert u)]$ for $u\ge r$. We allocate $0.05/108$ per upper limit across three rules, six configurations and six summaries (the equal-weight pool and each of its five blocks). The resulting one-sided limits have at least 95% simultaneous coverage for this family. We round limits upwards. Other confidence families in this analysis have separate coverage. Nominal edge weights define the prediction rule. Validation on labeled shots requires no SI1000 assumption about device errors. The independent replay reconstructs the projected graph using Stim and checks matching and Harmony counts for all 30 blocks. The repository gives all [counts and limits](code/device/results/willow_label_bounds.json) and the [independent replay results](code/device/results/willow_validation_crosscheck.json).

**Timing the detector projection.** We construct both ordinary PyMatching 2.3.1 graphs using the supplied SI1000 dictionary. The full graph uses its graphlike decomposition with correlations disabled. The projected graph uses the nominal grouped weights described above. The retained graph has the same edges and logical marks as the corresponding part of the full graph, and the largest absolute difference in corresponding log-odds weights across all six files is below $4\times10^{-15}$. We compare the output bit on each archived shot, store the prediction-stream hashes, and score both streams against the same labels. Each decoder starts from the same packed records in memory. On the projected path we time unpacking, selecting columns, repacking and batch decoding. Archive reads, graph construction and scoring take place outside both timers. In each of two fresh sequential processes, both paths receive 1,000 warm-up shots per file. We then alternate which path runs first over eight paired passes. The second process reverses both the file order and the initial decoder order. Each reported saving is one minus the ratio of the projected and full median batch times across all 16 passes. The measured times describe this machine, software version and batch size. The [per-pass timings, graph checks and prediction hashes](code/device/results/willow_projection_benchmark.json) include the decoding-only measurements.

**Full-record reference.** On all 50,000 shots per file, the archived Harmony predictions miss 13,666 and 10,665 labels at $d=3$, 5,487 and 5,080 at $d=5$, and 3,054 and 2,720 at $d=7$, in $X,Z$ order. Appendix [I.7](#sec-app-i-7) compares the same projection with a local correlated decoder.

**Records with detector-only inference.** Use the last 25,000 shots per file as a retrospective evaluation subset. Each of its five blocks of 5,000 shots uses all original detector singles, projected interior endpoint pairs and same-position successive-round pairs. Across the 30 blocks this gives 87,930 block-parity tests. Allocate $0.05/(2\cdot87930)$ per tail in the Bernoulli procedure of Appendix [I.3](#sec-willowstats). At each tested interaction bound $\Lambda_{\rm st}\in\{0,0.1,0.7\}$, the cap for a group is the smallest $\Gamma m_y^+$ over parities containing the whole group.

Both parity calculations use deterministic outward Bernoulli KL endpoints on a grid of $10^{-12}$ before constructing the edge caps. The separate pooled comparison combines the 25,000 shots within each file. Its confidence family consists of 2,480 projected singles and 10,546 projected internal endpoint pairs, with $0.05/(2\cdot13026)$ per tail. Compare $T_{bc}$ with and without its third term using the same confidence allocation, leaving the single-endpoint edges at their single-detector caps. At $\Lambda_{\rm st}=0.1$ the median caps within each graph change from 0.0821 to 0.0501 and 0.0842 to 0.0459 at distance three, from 0.0917 to 0.0465 and 0.0999 to 0.0505 at distance five, and from 0.1012 to 0.0485 and 0.1070 to 0.0514 at distance seven, in $X,Z$ order. Values are rounded for comparison.

<a id="sec-half"></a>

### I.6. How much is lost on short cycles?

**Independent SI1000 prior.** Use the six original 30-round dictionaries at $\xi=1$. We choose the largest $L_0\le d+4$ for which the cumulative number of unweighted nonbacktracking boundary walks is at most 40 million per graph. This computational budget fixes $L_0$ from the graph alone. A reverse breadth-first search gives the distance to the exit. A depth-first search prunes a branch only if reaching the exit would exceed the length budget or the next vertex has already been visited. Paths with identical multisets of rational group rates have identical $T_C$, so we evaluate one representative and retain the full multiplicity. We use the same simple paths for the Chernoff comparison.

<a id="tab-half"></a>

**Table I1. Short cycles and the strict remainder under the supplied prior.** $N$ counts simple paths through length $L_0$. The walk column includes all lengths. The next two columns compare the exponential bound and the exact half-weight probability on the same $N$ paths. The last column adds the exact short sum and the strict walk remainder before clipping. Each numerical upper endpoint is rounded up separately, so displayed components can sum to slightly more than the displayed total.

| $d$ | Basis | $L_0$ | $N$ | Walk | Short Chernoff | $S_{L_0}$ | $R_{L_0}$ | $U_{L_0}$ |
|---:|:---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | X | 7 | 100,799 | 1.49178 | 1.36298 | 0.08865 | 0.09435 | 0.18299 |
| 3 | Z | 7 | 100,799 | 1.46971 | 1.34674 | 0.08542 | 0.08936 | 0.17477 |
| 5 | X | 9 | 27,888,108 | 2.04120 | 0.90464 | 0.04697 | 1.09474 | 1.14170 |
| 5 | Z | 9 | 27,888,108 | 2.02683 | 0.90126 | 0.04674 | 1.08389 | 1.13062 |
| 7 | X | 9 | 23,941,386 | 8.39163 | 0.21601 | 0.00963 | 8.17562 | 8.18525 |
| 7 | Z | 9 | 23,941,386 | 8.02214 | 0.21510 | 0.00960 | 7.80705 | 7.81664 |

At distance three the short Chernoff sum is about 15.4 times the exact short sum in $X$ and 15.8 times in $Z$. The unchanged remainder limits the improvement in the total. At distance seven, length eleven alone contains over $2.6\times10^9$ nonbacktracking walks per graph. Even at $L_0=11$, $R_{L_0}$ exceeds 7.88 in $X$ and 7.52 in $Z$. The first cutoff at which the *remainder alone* falls below one half is 4 in both distance-three graphs, 15 in both distance-five graphs, and 121 and 115 in the distance-seven $X$ and $Z$ graphs. To bring the hybrid sum below one half, the short sum must also fit within the margin left by the remainder.

**Numerical verification.** Split each cycle's positive-weight edges into two sets. If an assignment and its complement have integer mass numerators $m,n$ on the first set and $x,y$ on the second, the test is $mx\le ny$. Sorting the second set by $x/(x+y)$ permits a cumulative mass lookup at $n/(m+n)$. Coarse integer keys accelerate the search, with exact cross-products settling all collisions. For the nominal sums we round each multiplicity-weighted probability outwards on a $10^{-30}$ grid. We bound square roots by integer comparisons.

For the infinite tail use $h=\sum_{j\ge0}B^jt$. A floating-point linear solve proposes two vectors. Fixed-point arithmetic on a $10^{-20}$ grid verifies

$$
0\le h_-\le t+Bh_-,\qquad h_+>0,\qquad t+Bh_+<h_+.
$$

The strict upper inequality gives $\max_e(Bh_+)_e/(h_+)_e<1$. The nonnegative inverse of $I-B$ therefore gives $h_-\le h\le h_+$. Propagating both endpoints outwards bounds $R_{L_0}=s^{\mathsf T}B^{L_0-2}h$ directly. At each reported crossing we check an upper endpoint below one half and a lower endpoint at least one half at the preceding length.

**Detector-derived caps.** For the confidence families of Appendix [I.5](#sec-app-i-5), enumerate all shortest paths by following edges that decrease the distance to the exit. We sum complementary assignment masses directly and round each exact rational path probability outwards on a $10^{-20}$ grid. Table [I2](#tab-recordtails) holds the shortest path set fixed and uses the pooled caps with the XOR contrast. At $\Lambda_{\rm st}=0$ the smallest exact sum occurs in distance-three $Z$. Its lower endpoint exceeds 2.19, already more than four times the guessing ceiling.

<a id="tab-recordtails"></a>

**Table I2. Shortest simple paths with detector-derived caps.** Each row uses the last 25,000 shots in one 30-round file. $N_d$ counts paths of length $d$. For each interaction cap we give both sums on these paths, rounded up. The sums can exceed one because distinct path events can overlap. Figure [5](#fig-device) reports the observed failure frequencies separately.

| $d$ | Basis | $N_d$ | Chernoff, $\Lambda_{\rm st}=0$ | Exact, $\Lambda_{\rm st}=0$ | Chernoff, $\Lambda_{\rm st}=0.1$ | Exact, $\Lambda_{\rm st}=0.1$ |
|---:|:---:|---:|---:|---:|---:|---:|
| 3 | X | 183 | 20.29851 | 2.51015 | 32.53948 | 4.39127 |
| 3 | Z | 183 | 18.37339 | 2.19005 | 29.74298 | 3.86694 |
| 5 | X | 3,820 | 39.61053 | 3.77767 | 121.04374 | 12.82370 |
| 5 | Z | 3,820 | 40.35553 | 3.61750 | 125.41089 | 12.69108 |
| 7 | X | 78,874 | 86.16998 | 6.54226 | 495.42311 | 42.46094 |
| 7 | Z | 78,874 | 99.22306 | 7.95564 | 586.69172 | 53.27315 |

With these caps, the shortest-path half-weight sum exceeds 2.19 in all 24 pooled settings, including those without the XOR term, and 4.29 in all 30 blocks at each of the three interaction caps. Four block settings at $\Lambda_{\rm st}=0.7$ also contain a zero-weight logical cycle. Longer paths contribute nonnegative terms, so enumeration stops at length $d$. In all 114 calculations, the shortest paths alone bring the clipped cycle bound on optimal single-bit risk to the guessing ceiling of $1/2$.

**Exact event union at distance three.** For the pooled $\Lambda_{\rm st}=0.1$ XOR caps, assign independent Bernoulli variables at the clipped group caps and evaluate the union of the 183 length-three half-weight events. Each path has its own middle edge. Conditional on all boundary-edge bits, summing over that middle bit gives a two-variable factor for avoiding the event, with half-weight ties counted in the event. Multiplying the factors and eliminating the shared boundary bits gives the exact rational probability of avoiding every event. Subtracting from one gives union probabilities in $[0.97175891,0.97175893]$ for $X$ and $[0.95811634,0.95811636]$ for $Z$. These intervals enclose a comparison-model probability, with no lower bound on the experimental logical failure rate implied.

**An additional detector-only parity rule.** For a detector mask $y$ the prediction $y^{\mathsf T}\mathbf{D}$ differs from the logical bit exactly when the mechanisms in $\operatorname{supp}(L_{\rm log}+y^{\mathsf T}H)$ have odd parity. A weighted graph cut selects a mask and covers those mechanisms with detector supports and shared-edge groups. Each cover term supplies a lower bound on its attenuation factor from the 13,026 simultaneous pooled parity intervals. Multiplying the factors gives a lower bound $B$ on the attenuation factor of the residual support, since the attenuation weights are nonnegative. The subset form of Eq. [(24)](#eq-paritystrip) then gives error at most $\Gamma(1-B)/(1+\Gamma)$. We verify the cover against the original mechanism columns. Under the pooled model at $\Lambda_{\rm st}=0.1$, the best bound obtained by choosing between this rule and guessing is 50% in every configuration. Under the stronger assumption of independent mechanisms ($\Lambda_{\rm st}=0$), the smallest of the six upper limits is 49.99380965% (distance-three $Z$). These values test this particular construction. The [masks and numerical witnesses](code/device/results/willow_detector_cut.json) specify each check.

<a id="sec-app-i-7"></a>

### I.7. Detector selection with correlated matching

We repeated the projection at distance seven using a local implementation of the ensemble method of Ref. [49](#ref-49). For each of 51 matched seeds we perturbed the weights, ran two-pass matching and ranked candidate corrections under the original prior. We restricted each mechanism to the retained coordinates, kept correlations between visible components and combined independent mechanisms with the same signature by odd parity. Removing a column hides its value whether or not the detector fired. We used the logical labels only to score predictions.

On shots 25,001–50,000 the local full-input decoder made 1,496 and 1,452 errors in $X$ and $Z$, compared with 1,475 and 1,454 for the archived ensemble. With 744 of 1,440 detectors retained, our implementation made 2,964 and 2,985 errors. In $X$ it introduced 2,007 errors and corrected 539. In $Z$ the corresponding counts were 2,037 and 504. The ordinary matching graph of Table [4](#tab-projection-time) separates the two groups. A correlated mechanism can touch both, so its auxiliary detectors can distinguish corrections with different logical actions.

We also screened 12 masks per basis on the same last halves. At each deletion budget of 70, 139 or 209 auxiliary bits we used the weakest couplings first, the latest rounds first and two seeded random orders. Only the 70 weakest couplings met the empirical 6.5% error cutoff in both bases. That mask gave 6.756% in $X$ on the other file half. We added the cross-check on the first 25,000 shots and the option of separate masks by basis after screening began. No common deletion passed on both halves in both bases.

Keeping all inputs in $X$ and removing the 70 latest auxiliary bits in $Z$ gave the fastest qualifying basis-specific choice. The $Z$ error fractions were 6.348% on the screening half and 5.312% on the other half. In a separate timing batch of 5,000 shots per basis, $Z$ processing fell from 33.142 to 31.373 seconds on one Apple M4 thread. With the unchanged $X$ batch this gives 66.230 versus 64.461 seconds, a 2.67% reduction. Timing includes selection, matching, scoring candidates and pooling. The 6.5% cutoff is descriptive. No tested policy placed both simultaneous screening upper limits below it. The [decoder supplement](supplement/harmony/SUPPLEMENT.md) records mask definitions, paired scores, software versions and timing protocols.

<a id="references"></a>

## References

<a id="ref-1"></a>

[1] A. Yu. Kitaev, Fault-tolerant quantum computation by anyons, *Ann. Phys. (N.Y.)* **303**, 2 (2003). [doi:10.1016/S0003-4916(02)00018-0](https://doi.org/10.1016/S0003-4916%2802%2900018-0).

<a id="ref-2"></a>

[2] E. Dennis, A. Kitaev, A. Landahl, and J. Preskill, Topological quantum memory, *J. Math. Phys.* **43**, 4452 (2002). [doi:10.1063/1.1499754](https://doi.org/10.1063/1.1499754).

<a id="ref-3"></a>

[3] S. Krinner, N. Lacroix, A. Remm, A. Di Paolo, E. Genois, C. Leroux, C. Hellings, S. Lazar, F. Swiadek, J. Herrmann, G. J. Norris, C. K. Andersen, M. Müller, A. Blais, C. Eichler, and A. Wallraff, Realizing repeated quantum error correction in a distance-three surface code, *Nature* **605**, 669 (2022). [doi:10.1038/s41586-022-04566-8](https://doi.org/10.1038/s41586-022-04566-8).

<a id="ref-4"></a>

[4] Google Quantum AI and Collaborators, Quantum error correction below the surface code threshold, *Nature* **638**, 920 (2025). [doi:10.1038/s41586-024-08449-y](https://doi.org/10.1038/s41586-024-08449-y).

<a id="ref-5"></a>

[5] C. T. Chubb and S. T. Flammia, Statistical mechanical models for quantum codes with correlated noise, *Ann. Inst. Henri Poincaré D* **8**, 269 (2021). [doi:10.4171/aihpd/105](https://doi.org/10.4171/aihpd/105).

<a id="ref-6"></a>

[6] D. Aharonov, A. Kitaev, and J. Preskill, Fault-tolerant quantum computation with long-range correlated noise, *Phys. Rev. Lett.* **96**, 050504 (2006). [doi:10.1103/PhysRevLett.96.050504](https://doi.org/10.1103/PhysRevLett.96.050504).

<a id="ref-7"></a>

[7] S. Bagewadi and A. Chatterjee, Effect of correlated errors on quantum memory, *Phys. Rev. A* **112**, 022422 (2025). [doi:10.1103/hg2r-py13](https://doi.org/10.1103/hg2r-py13).

<a id="ref-8"></a>

[8] C. D. Wilen, S. Abdullah, N. A. Kurinsky, C. Stanford, L. Cardani, G. D’Imperio, C. Tomei, L. Faoro, L. B. Ioffe, C. H. Liu, A. Opremcak, B. G. Christensen, J. L. DuBois, and R. McDermott, Correlated charge noise and relaxation errors in superconducting qubits, *Nature* **594**, 369 (2021). [doi:10.1038/s41586-021-03557-5](https://doi.org/10.1038/s41586-021-03557-5).

<a id="ref-9"></a>

[9] M. McEwen, L. Faoro, K. Arya, A. Dunsworth, T. Huang, S. Kim, B. Burkett, A. Fowler, F. Arute, J. C. Bardin *et al.*, Resolving catastrophic error bursts from cosmic rays in large arrays of superconducting qubits, *Nat. Phys.* **18**, 107 (2022). [doi:10.1038/s41567-021-01432-8](https://doi.org/10.1038/s41567-021-01432-8).

<a id="ref-10"></a>

[10] T. Wagner, H. Kampermann, D. Bruß, and M. Kliesch, Optimal noise estimation from syndrome statistics of quantum codes, *Phys. Rev. Research* **3**, 013292 (2021). [doi:10.1103/PhysRevResearch.3.013292](https://doi.org/10.1103/PhysRevResearch.3.013292).

<a id="ref-11"></a>

[11] T. Wagner, H. Kampermann, D. Bruß, and M. Kliesch, Pauli channels can be estimated from syndrome measurements in quantum error correction, *Quantum* **6**, 809 (2022). [doi:10.22331/q-2022-09-19-809](https://doi.org/10.22331/q-2022-09-19-809).

<a id="ref-12"></a>

[12] T. Wagner, H. Kampermann, D. Bruß, and M. Kliesch, Learning logical Pauli noise in quantum error correction, *Phys. Rev. Lett.* **130**, 200601 (2023). [doi:10.1103/PhysRevLett.130.200601](https://doi.org/10.1103/PhysRevLett.130.200601).

<a id="ref-13"></a>

[13] H. Zheng, C.-T. Chu, S. Chen, A. G. Manes, S.-u. Lee, S. Zhou, and L. Jiang, Efficient learning of logical noise from syndrome data, preprint [arXiv:2601.22286](https://arxiv.org/abs/2601.22286) (2026).

<a id="ref-14"></a>

[14] X. Xiao, D. Hangleiter, D. Bluvstein, M. D. Lukin, and M. J. Gullans, *In situ* benchmarking of fault-tolerant quantum circuits: Clifford circuits, *PRX Quantum* **7**, 033055 (2026). [doi:10.1103/ghn4-8y96](https://doi.org/10.1103/ghn4-8y96).

<a id="ref-15"></a>

[15] D. Morales-Hashemi, G. Smith, and N. Cao, What must a quantum-memory decoder know about temporally correlated noise?, preprint [arXiv:2610.03545](https://arxiv.org/abs/2610.03545) (2026).

<a id="ref-16"></a>

[16] A. Remm, N. Lacroix, L. Bödeker, E. Genois, C. Hellings, F. Swiadek, G. J. Norris, C. Eichler, A. Blais, M. Müller, S. Krinner, and A. Wallraff, Experimentally informed decoding of stabilizer codes based on syndrome correlations, *Phys. Rev. Research* **8**, 013044 (2026). [doi:10.1103/z1ng-wg3k](https://doi.org/10.1103/z1ng-wg3k).

<a id="ref-17"></a>

[17] E. Takou, C. Benito, A. Vezvaee, D. A. Lidar, and K. R. Brown, Logical error estimation from syndrome data of surface-code experiments, preprint [arXiv:2606.11496](https://arxiv.org/abs/2606.11496) (2026).

<a id="ref-18"></a>

[18] K. E. Arms, M. J. McHugh, J. E. Nyhan, W. F. Reus, and J. L. Ulrich, Estimating detector error models on Google’s Willow, preprint [arXiv:2512.10814v2](https://arxiv.org/abs/2512.10814v2) (2026).

<a id="ref-19"></a>

[19] Z. Schwartzman-Nowik, M. P. Stafford, B. M. Varbanov, and J. Camps, Discovering correlated error mechanisms: data-driven augmentation of detector error models improving decoding, preprint [arXiv:2611.06605](https://arxiv.org/abs/2611.06605) (2026).

<a id="ref-20"></a>

[20] J. Mills, A. Sireesh, D. Leichtle, J. Roffe, and E. Kashefi, Logical accreditation: A framework for efficient certification of fault-tolerant computations, *PRX Quantum* **7**, 033053 (2026). [doi:10.1103/7pj4-gcbq](https://doi.org/10.1103/7pj4-gcbq).

<a id="ref-21"></a>

[21] Google Quantum AI, *Data for “Quantum error correction below the surface code threshold”*, data set, version 1.0.0 (Zenodo, 2024). [doi:10.5281/zenodo.13273331](https://doi.org/10.5281/zenodo.13273331).

<a id="ref-22"></a>

[22] D. E. Gottesman, *Stabilizer Codes and Quantum Error Correction*, Ph.D. thesis, California Institute of Technology (1997). [doi:10.7907/rzr7-dt72](https://doi.org/10.7907/rzr7-dt72).

<a id="ref-23"></a>

[23] J. J. Wallman and J. Emerson, Noise tailoring for scalable quantum computation via randomized compiling, *Phys. Rev. A* **94**, 052325 (2016). [doi:10.1103/PhysRevA.94.052325](https://doi.org/10.1103/PhysRevA.94.052325).

<a id="ref-24"></a>

[24] A. Winick, J. J. Wallman, D. Dahlen, I. Hincks, E. Ospadov, and J. Emerson, Concepts and conditions for error suppression through randomized compiling, preprint [arXiv:2212.07500](https://arxiv.org/abs/2212.07500) (2022).

<a id="ref-25"></a>

[25] E. Knill and R. Laflamme, Theory of quantum error-correcting codes, *Phys. Rev. A* **55**, 900 (1997). [doi:10.1103/PhysRevA.55.900](https://doi.org/10.1103/PhysRevA.55.900).

<a id="ref-26"></a>

[26] A. S. Fletcher, P. W. Shor, and M. Z. Win, Structured near-optimal channel-adapted quantum error correction, *Phys. Rev. A* **77**, 012320 (2008). [doi:10.1103/PhysRevA.77.012320](https://doi.org/10.1103/PhysRevA.77.012320).

<a id="ref-27"></a>

[27] S. Bravyi, M. Suchara, and A. Vargo, Efficient algorithms for maximum likelihood decoding in the surface code, *Phys. Rev. A* **90**, 032326 (2014). [doi:10.1103/PhysRevA.90.032326](https://doi.org/10.1103/PhysRevA.90.032326).

<a id="ref-28"></a>

[28] D. Horsman, A. G. Fowler, S. Devitt, and R. Van Meter, Surface code quantum computing by lattice surgery, *New J. Phys.* **14**, 123011 (2012). [doi:10.1088/1367-2630/14/12/123011](https://doi.org/10.1088/1367-2630/14/12/123011).

<a id="ref-29"></a>

[29] P. Panteleev and G. Kalachev, Asymptotically good quantum and locally testable classical LDPC codes, in *Proceedings of the 54th Annual ACM SIGACT Symposium on Theory of Computing (STOC)* (ACM, New York, 2022), pp. 375–388. [doi:10.1145/3519935.3520017](https://doi.org/10.1145/3519935.3520017).

<a id="ref-30"></a>

[30] A. Leverrier and G. Zémor, Quantum Tanner codes, in *Proceedings of the 63rd IEEE Annual Symposium on Foundations of Computer Science (FOCS)* (IEEE, 2022), pp. 872–883. [doi:10.1109/FOCS54457.2022.00117](https://doi.org/10.1109/FOCS54457.2022.00117).

<a id="ref-31"></a>

[31] A. Leverrier and G. Zémor, Decoding quantum Tanner codes, *IEEE Trans. Inf. Theory* **69**, 5100 (2023). [doi:10.1109/TIT.2023.3267945](https://doi.org/10.1109/TIT.2023.3267945).

<a id="ref-32"></a>

[32] J. P. Schmidt, A. Siegel, and A. Srinivasan, Chernoff–Hoeffding bounds for applications with limited independence, *SIAM J. Discrete Math.* **8**, 223 (1995). [doi:10.1137/S089548019223872X](https://doi.org/10.1137/S089548019223872X).

<a id="ref-33"></a>

[33] S. Bravyi and B. M. Terhal, A no-go theorem for a two-dimensional self-correcting quantum memory based on stabilizer codes, *New J. Phys.* **11**, 043029 (2009). [doi:10.1088/1367-2630/11/4/043029](https://doi.org/10.1088/1367-2630/11/4/043029).

<a id="ref-34"></a>

[34] I. Benjamini, O. Gurel-Gurevich, and R. Peled, On $k$-wise independent distributions and Boolean functions, preprint [arXiv:1201.3261](https://arxiv.org/abs/1201.3261) (2012).

<a id="ref-35"></a>

[35] R. Peled, A. Yadin, and A. Yehudayoff, The maximal probability that $k$-wise independent bits are all 1, *Random Struct. Algorithms* **38**, 502 (2011). [doi:10.1002/rsa.20329](https://doi.org/10.1002/rsa.20329).

<a id="ref-36"></a>

[36] D. Berend, P. A. Ernst, A. Kontorovich, and R. Kumar, Exact expressions for the maximal probability that all $k$-wise independent bits are 1, *J. Theor. Probab.* **39**, 58 (2026). [doi:10.1007/s10959-026-01487-4](https://doi.org/10.1007/s10959-026-01487-4).

<a id="ref-37"></a>

[37] I. Haviv and M. Langberg, $H$-wise independence, *Chic. J. Theor. Comput. Sci.* **2019**, 3 (2019). [doi:10.4086/CJTCS.2019.003](https://doi.org/10.4086/CJTCS.2019.003).

<a id="ref-38"></a>

[38] J.-P. Tillich and G. Zémor, Quantum LDPC codes with positive rate and minimum distance proportional to the square root of the blocklength, *IEEE Trans. Inf. Theory* **60**, 1193 (2014). [doi:10.1109/TIT.2013.2292061](https://doi.org/10.1109/TIT.2013.2292061).

<a id="ref-39"></a>

[39] A. Leverrier, J.-P. Tillich, and G. Zémor, Quantum expander codes, in *Proceedings of the 56th IEEE Annual Symposium on Foundations of Computer Science (FOCS)* (IEEE, 2015), pp. 810–824. [doi:10.1109/FOCS.2015.55](https://doi.org/10.1109/FOCS.2015.55).

<a id="ref-40"></a>

[40] O. Fawzi, A. Grospellier, and A. Leverrier, Constant overhead quantum fault-tolerance with quantum expander codes, in *Proceedings of the 59th IEEE Annual Symposium on Foundations of Computer Science (FOCS)* (IEEE, 2018), pp. 743–754. [doi:10.1109/FOCS.2018.00076](https://doi.org/10.1109/FOCS.2018.00076).

<a id="ref-41"></a>

[41] A. R. Calderbank and P. W. Shor, Good quantum error-correcting codes exist, *Phys. Rev. A* **54**, 1098 (1996). [doi:10.1103/PhysRevA.54.1098](https://doi.org/10.1103/PhysRevA.54.1098).

<a id="ref-42"></a>

[42] A. M. Steane, Error correcting codes in quantum theory, *Phys. Rev. Lett.* **77**, 793 (1996). [doi:10.1103/PhysRevLett.77.793](https://doi.org/10.1103/PhysRevLett.77.793).

<a id="ref-43"></a>

[43] W. Hoeffding, Probability inequalities for sums of bounded random variables, *J. Am. Stat. Assoc.* **58**, 13 (1963). [doi:10.1080/01621459.1963.10500830](https://doi.org/10.1080/01621459.1963.10500830).

<a id="ref-44"></a>

[44] M. L. Malloy, G. Tang, and R. D. Nowak, The sample complexity of search over multiple populations, *IEEE Trans. Inf. Theory* **59**, 5039 (2013). [doi:10.1109/TIT.2013.2258071](https://doi.org/10.1109/TIT.2013.2258071).

<a id="ref-45"></a>

[45] G. R. Grimmett, A theorem about random fields, *Bull. Lond. Math. Soc.* **5**, 81 (1973). [doi:10.1112/blms/5.1.81](https://doi.org/10.1112/blms/5.1.81).

<a id="ref-46"></a>

[46] A. Klivans and R. Meka, Learning graphical models using multiplicative weights, in *Proceedings of the 58th IEEE Annual Symposium on Foundations of Computer Science (FOCS)* (IEEE, 2017), pp. 343–354. [doi:10.1109/FOCS.2017.39](https://doi.org/10.1109/FOCS.2017.39).

<a id="ref-47"></a>

[47] A. A. Kovalev and L. P. Pryadko, Fault tolerance of quantum low-density parity check codes with sublinear distance scaling, *Phys. Rev. A* **87**, 020304(R) (2013). [doi:10.1103/PhysRevA.87.020304](https://doi.org/10.1103/PhysRevA.87.020304).

<a id="ref-48"></a>

[48] C. Gidney, M. Newman, A. Fowler, and M. Broughton, A fault-tolerant honeycomb memory, *Quantum* **5**, 605 (2021). [doi:10.22331/q-2021-12-20-605](https://doi.org/10.22331/q-2021-12-20-605).

<a id="ref-49"></a>

[49] N. Shutty, M. Newman, and B. Villalonga, Efficient near-optimal decoding of the surface code through ensembling, preprint [arXiv:2401.12434v3](https://arxiv.org/abs/2401.12434v3) (2024).

<a id="ref-50"></a>

[50] P. Duncan, M. Kahle, and B. Schweinhart, Homological percolation on a torus: Plaquettes and permutohedra, *Ann. Inst. Henri Poincaré Probab. Statist.* **61**, 2235 (2025). [doi:10.1214/24-AIHP1476](https://doi.org/10.1214/24-AIHP1476).

<a id="ref-51"></a>

[51] M. Sipser and D. A. Spielman, Expander codes, *IEEE Trans. Inf. Theory* **42**, 1710 (1996). [doi:10.1109/18.556667](https://doi.org/10.1109/18.556667).

<a id="ref-52"></a>

[52] A. W. Marcus, D. A. Spielman, and N. Srivastava, Interlacing families I: Bipartite Ramanujan graphs of all degrees, *Ann. Math.* **182**, 307 (2015). [doi:10.4007/annals.2015.182.1.7](https://doi.org/10.4007/annals.2015.182.1.7).

<a id="ref-53"></a>

[53] R. J. Serfling, Probability inequalities for the sum in sampling without replacement, *Ann. Statist.* **2**, 39 (1974). [doi:10.1214/aos/1176342611](https://doi.org/10.1214/aos/1176342611).

<a id="ref-54"></a>

[54] M. J. Wainwright and M. I. Jordan, Graphical models, exponential families, and variational inference, *Found. Trends Mach. Learn.* **1**, 1 (2008). [doi:10.1561/2200000001](https://doi.org/10.1561/2200000001).

<a id="ref-55"></a>

[55] C. Gidney, Stim: A fast stabilizer circuit simulator, *Quantum* **5**, 497 (2021). [doi:10.22331/q-2021-07-06-497](https://doi.org/10.22331/q-2021-07-06-497).
