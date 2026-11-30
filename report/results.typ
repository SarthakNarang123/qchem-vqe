#import "../../_templates/report.typ": *
#import "numbers.typ": *

= Experiments and results <sec:results>

#note[*Everything in this chapter is simulated.* Noiseless results use exact statevector
expectation values. "Shots" means multinomial sampling from the exact simulated
distribution, and "depolarizing" means density-matrix simulation with the channel of
@eq:depol. Reference energies (HF, FCI, CASCI) come from PySCF and from our own
sector-restricted diagonalization, which agree to $10^(-13)$ Ha everywhere.]

== Systems and setup

#result-table(columns: 6, align: (left, right, right, right, right, left),
  header: ([System], [Electrons, orbitals], [Qubits (JW)], [Pauli terms], [UCCSD params], [Notes]),
  [H#sub[2]], [(2e, 2o)], [4], [15], [3], [full space; 2 qubits after tapering],
  [LiH-6q], [(2e, 3o)], [6], [118], [8], [Li 1s frozen; σ orbitals only (MOs 1, 2, 5)],
  [LiH-10q], [(2e, 5o)], [10], [276], [24], [Li 1s frozen; adds the Li $2p_x$, $2p_y$ (π) pair],
  [H#sub[4] (linear)], [(4e, 4o)], [8], [185], [26], [full space; strongly correlated when stretched],
)

Errors are reported against the *exact energy in the same active space* ("exact") unless
stated otherwise, because that is the best any algorithm in that space can do. The
active-space error relative to full FCI is reported separately.

== Potential energy curves <sec:pes>

We scanned H#sub[2] from 0.30 to #h2-rmax Å and both LiH models from 0.9 to 4.0 Å. At each
geometry we ran UCCSD-VQE (L-BFGS-B with parameter-shift gradients, $bold(theta)_0 = 0$) and
HEA-VQE (best of several random starts: 4 for H#sub[2] with $L = 2$, 2 for LiH-6q with $L = 3$).

#figure(image("../results/figures/pes_H2.png", width: 100%),
  caption: [H#sub[2]/STO-3G (simulated). Left: energies. Right: error relative to the exact
  energy on a log scale. UCCSD sits at the numerical floor (about $10^(-12)$ mHa) everywhere.
  HF errs by #h2-hf-err-eq mHa at equilibrium and by #h2-hf-err-max mHa at #h2-rmax Å.]) <fig:pes-h2>

#figure(pes-table, caption: [Potential-energy-curve summary (simulated, noiseless). "Exact" means the
exact energy in the active space. HF error is $E_"HF" - E_"FCI"$ over the scanned range.]) <tab:pes>

*Hartree-Fock and dissociation.* HF is qualitatively right near equilibrium but its error grows
steadily with bond length: for H#sub[2] from #h2-hf-err-eq mHa at the minimum to #h2-hf-err-max mHa
at #h2-rmax Å. This is the restricted-HF ionic-contamination failure described in
@sec:theory. The FCI curve flattens toward the dissociation limit. Over the scanned range, the
energy rise from the minimum is #h2-de mHa for H#sub[2] and #lih-de mHa for LiH (FCI). VQE
follows FCI through dissociation. Its error does not grow with $R$, because UCCSD contains the
double excitation $sigma_g^2 -> sigma_u^2$ that fixes the HF failure.

*UCCSD is exact for every two-electron problem.* The largest UCCSD error over all three curves
is #uccsd-max-err-all Ha. As derived in @sec:theory, this is a statement about two-electron
problems, not about UCCSD in general. @sec:h4 tests a case where it is not exact.

*The active space matters more than the algorithm.* LiH-6q drops the two π orbitals. Its exact
energy is up to #lih6-cas-max mHa above full FCI, more than chemical accuracy, so even a perfect
VQE in that space would fail chemical accuracy at some geometries. Keeping the π pair (LiH-10q)
reduces the gap to at most #lih10-cas-max mHa (@fig:pes-lih).

#figure(image("../results/figures/pes_LiH-10q.png", width: 100%),
  caption: [LiH/STO-3G with frozen Li 1s, (2e, 5o) active space, 10 qubits (simulated). The
  dash-dotted line is the exact active-space energy. The remaining gap to the solid FCI line
  is the frozen-core error.]) <fig:pes-lih>

#figure(eq-table, caption: [Equilibrium bond lengths in Å from a cubic fit to the 5 grid points
around the minimum (grid spacing 0.05 Å for H#sub[2], 0.1 Å for LiH; simulated). The HEA value for
LiH-6q is unreliable because HEA misses chemical accuracy at most points near the minimum.]) <tab:eq>

*Equilibrium geometry.* VQE reproduces the FCI bond lengths: #h2-req Å for H#sub[2] and
#lih-req Å for LiH (10q). HF underestimates both (#h2-req-hf and #lih-req-hf Å), the usual
outcome when correlation is missing. The 6-qubit LiH space shifts the minimum to
#lih6-req-uccsd Å, again an active-space effect. All values are for STO-3G and should not be
compared with experiment.

== Optimizer comparison <sec:optim>

We ran each optimizer from 5 random initial points per (system, ansatz). Initial parameters
were $cal(N)(0, 0.1^2)$ for UCCSD and $cal(N)(0, 1)$ for HEA. The geometries are near
equilibrium (H#sub[2] 0.735 Å, LiH 1.6 Å). Evaluation counts include 2 per parameterized gate
for every L-BFGS-B gradient and the 20 SPSA calibration evaluations.

#figure(opt-table, caption: [Optimizer comparison (simulated, noiseless; 5 starts each). Errors
vs the exact active-space energy. COBYLA stopped at its budget of 2000 evaluations for the HEA
runs.]) <tab:opt>

#figure(image("../results/figures/optimizer_convergence.png", width: 100%),
  caption: [Convergence traces: exact energy error at each iterate vs cumulative energy
  evaluations (simulated). Each line is one random start.]) <fig:opt>

Three patterns stand out (@tab:opt, @fig:opt):

- *Evaluations vs iterations.* On UCCSD, L-BFGS-B needs the fewest *iterations* but more
  *evaluations* than COBYLA. Each parameter-shift gradient costs 2 × (number of Pauli
  rotations): 24 evaluations for H#sub[2], where one double excitation alone has 8 rotations.
  On hardware the evaluation count is what costs money, so a derivative-free method can win on
  small ansätze.
- *SPSA plateaus.* SPSA's step size decays slowly, and with exact energies its stochastic
  gradient is still noisy. It stalls at around $10^(-3)$ mHa on H#sub[2], harmless for
  chemistry but far from the other two. Its advantage appears only under shot noise
  (@sec:spsa-shots).
- *HEA is hard for every optimizer.* With 48 parameters on LiH-6q, no optimizer reliably
  reaches chemical accuracy. L-BFGS-B does best but used about 50 000 evaluations per run.

== Mapping ablation <sec:mapping>

We compared Jordan-Wigner, parity, Bravyi-Kitaev and tapered parity on all four molecules. In
the noiseless limit all four give the same VQE energy (largest error #map-vqe-max Ha), as
they must, since the spectra are identical. What changes is the *cost*.

#figure(map-table, caption: [Hamiltonian and UCCSD-circuit cost by mapping (simulated
compilation). Weight is the number of non-identity Paulis in a string. CNOTs use the naive
ladder compilation of @eq:compile, before and after the peephole pass.]) <tab:map>

#figure(image("../results/figures/mapping_cnots.png", width: 92%),
  caption: [UCCSD CNOT count by mapping (log scale). Faded hatched bars are naive; solid bars
  are after peephole cancellation.]) <fig:map-cnots>

*Pauli weight.* JW strings carry the full $Z$-chain, so their *Hamiltonian* weight is not
always the largest. For these small systems parity and BK have equal or slightly higher mean
weight. Their advantage shows up in the *circuit*: the mean weight of the UCCSD rotations is
lower for parity and BK on every molecule except LiH-6q, where BK is the heaviest. BK's
$O(log N)$ advantage is asymptotic and is not visible at 6-10 qubits. Tapering removes 2 qubits
and lowers every weight.

*Noise sensitivity.* At small $p_2$ the depolarizing error is close to linear in the number
of noisy gates. Every 10#super[−4] of CNOT error costs roughly #err-per-cnot-lo–#err-per-cnot-hi
µHa per CNOT in these circuits. So the mapping with the fewest CNOTs wins (@fig:map-noise).
Tapered parity is best everywhere: on H#sub[2] it needs #taper-h2-cnot CNOTs instead of
#jw-h2-cnot and has #taper-h2-gain× less error at $p_2 = 10^(-3)$. On LiH-6q it is
#taper-lih-gain% better than JW. BK is the *worst* mapping on LiH-6q (#bk-lih-worse% more error
than JW), in line with its CNOT count.

#figure(image("../results/figures/mapping_noise.png", width: 100%),
  caption: [Energy error under depolarizing noise at the noiseless-optimal UCCSD parameters,
  by mapping (simulated, peephole-compiled). The legend gives each circuit's CNOT count.]) <fig:map-noise>

#figure(map-noise-table, caption: [Noise sensitivity by mapping (simulated). Errors in mHa.
Shot std at 1000 shots per QWC group, 200 repetitions, with bootstrap 95% CI. Total shots =
1000 × groups.]) <tab:map-noise>

*Shot noise.* The right comparison is the spread per *total* shot, $sigma sqrt(T)$ (lower is
cheaper). The mapping changes both the number of QWC groups and the term covariances. On
H#sub[2], parity and BK need only 2 groups against JW's 5, and they need #h2-shot-ratio× fewer
total shots than JW for the same precision. On LiH-6q the order reverses. JW has the lowest
$sigma sqrt(T)$, and BK, with 38 groups, needs #lih-shot-ratio-bk× more shots than JW. No
mapping wins on every metric. The choice depends on whether shots or gates are the scarcer
resource.

== Shot noise and SPSA under sampling <sec:spsa-shots>

#figure(image("../results/figures/shot_noise.png", width: 62%),
  caption: [Standard deviation of the grouped energy estimator at the optimal UCCSD
  parameters vs total shots (200 repetitions per point; simulated). Dotted lines show
  $1 slash sqrt(N)$.]) <fig:shots>

The estimator is unbiased, and its spread follows $S^(-1 slash 2)$ over four decades
(@fig:shots). Reaching a standard deviation below chemical accuracy takes about
#shots-chem-h2 shots per energy evaluation for H#sub[2] and #shots-chem-lih for LiH-6q
(@tab:shots-full in the appendix). Multiply that by the hundreds of evaluations an optimizer
needs, and measurement becomes the dominant cost of VQE, even with no gate noise at all.

#figure(spsa-table, caption: [SPSA-VQE on H#sub[2]/UCCSD optimizing the *sampled* energy
(300 iterations, 20 seeds; simulated). Error is the exact energy at the final parameters.
IQR = interquartile range.]) <tab:spsa>

SPSA is designed for noisy objectives. At 1000 shots per group (5000 per evaluation) every
seed ends within chemical accuracy. At 100 shots only #spsa-100-frac% do (@tab:spsa).

== Depolarizing noise and zero-noise extrapolation <sec:zne-shots>

#figure(image("../results/figures/depolarizing_sweep.png", width: 100%),
  caption: [Energy error vs CNOT error rate (phase 1, naive compilation; simulated). Blue:
  noiseless-optimal parameters evaluated under noise. Green: re-optimized on the noisy energy
  (COBYLA). Orange: Richardson ZNE with exact expectation values.]) <fig:depol>

*Noise dominates.* With naive compilation, H#sub[2]-UCCSD (56 CNOTs) is already
#h2-err-1e4 mHa off at $p_2 = 10^(-4)$, an error rate below that of most current hardware
(@fig:depol). The 3-CNOT HEA is about 10× more robust, because its error is roughly
proportional to the gate count.

*Re-optimizing does not help.* The noisy optimum lies at almost the same parameters as the
noiseless one. Its exact energy differs by at most #reopt-max-shift mHa for $p_2 <= 3 times 10^(-3)$.
Depolarizing noise mostly *contracts* the state toward $I slash 2^N$ (@eq:depol), which scales
$E - "Tr"(hat(H)) slash 2^N$ but does not move the minimum.

*ZNE with exact expectations* removes most of the bias. For H#sub[2]-UCCSD at $p_2 = 10^(-3)$
the error falls from #h2-err-1e3 mHa to #h2-rich-1e3 mHa. For the 280-CNOT LiH
circuit it leaves #lih-rich-1e3 mHa, because $E(lambda)$ is no longer close to a quadratic at
$lambda = 5$.

#figure(image("../results/figures/zne_shots.png", width: 72%),
  caption: [ZNE under shot noise: H#sub[2]/UCCSD at $p_2 = #zne-p2$ (peephole-compiled),
  200 repetitions per point (simulated). Points are means; error bars are ±1 standard
  deviation of a single mitigated estimate.]) <fig:zne-shots>

#figure(zne-shots-table, caption: [ZNE under shot noise (simulated; mHa). The first three
columns give mean error ± standard error of the mean over 200 repetitions. The next three give
the spread of a single estimate. Shots are per QWC group *per noise scale*.]) <tab:zne-shots>

*ZNE under shot noise* (@fig:zne-shots, @tab:zne-shots). This is the realistic setting. The
unmitigated estimate has a stable bias of #zne-unmit-bias mHa. Linear extrapolation reduces it
to #zne-lin-bias mHa, and Richardson to #zne-rich-bias mHa, statistically consistent with 0 at
the largest shot count. The spread grows by #zne-lin-amp× (linear) and #zne-rich-amp×
(Richardson) on average, above the equal-variance predictions of 1.58× and 2.28× from
@eq:zne-var. The excess is most likely due to the folded circuits' more mixed states: their
Pauli expectations are closer to 0, so their single-shot variance $1 - chevron.l P chevron.r^2$ is larger. So ZNE needs about $#zne-rich-amp^2 approx 7$ times more shots to reach the
same statistical error, and it only pays off when the bias it removes exceeds the noise it adds.

== Ansatz ablations <sec:h4>

=== UCCSD on a four-electron problem: linear H#sub[4]

#figure(image("../results/figures/h4_pes.png", width: 100%),
  caption: [Linear H#sub[4]/STO-3G, (4e, 4o), 8 qubits (simulated). UCCSD with two excitation
  orderings. Each point is the best of a zero start and one random start.]) <fig:h4>

#figure(h4-table, caption: [H#sub[4] errors vs FCI in mHa (simulated). "Start spread" is the
difference between the two starts for the doubles-first ordering. A large value signals local
minima.]) <tab:h4>

H#sub[4] has four electrons, so UCCSD is no longer exact. Near equilibrium it is excellent
(#h4-eq-err mHa at the minimum). From a spacing of #h4-first-fail Å onward, at least one
geometry exceeds chemical accuracy, and the worst best-of-orderings error is #h4-worst mHa.
Overall #h4-ok geometries are within 1.6 mHa. The two orderings agree to within $10^(-2)$ mHa
at short spacing and differ by up to #h4-order-gap mHa when stretched. The Trotterized
ansatz depends on the ordering exactly where correlation is strong.

=== Hardware-efficient ansatz: depth

#figure(image("../results/figures/hea_depth.png", width: 100%),
  caption: [HEA error vs number of layers, 5 random starts each (L-BFGS-B, at most 300
  iterations; simulated). Bars mark the median.]) <fig:depth>

#figure(depth-table, caption: [HEA depth ablation (simulated; 5 random starts, L-BFGS-B, at most 300 iterations).]) <tab:depth>

H#sub[2] needs only one layer. On LiH-6q, depth separates two failure modes (@tab:depth). At
$L = 1$ all five starts end at the same error of about 19 mHa. That is an *expressibility*
limit: the ansatz contains no better state. At $L = 2$-$3$ the starts spread out and some
come close, so the circuit is expressive enough but the optimizer often stops in a local
minimum. At $L = 4$ (60 parameters), 4 of 5 starts reach chemical accuracy. More layers add
redundant directions that let the optimizer escape poor minima. This is the usual
over-parameterization effect, paid for in CNOTs ($L(N - 1)$) and therefore in noise.

=== Warm-starting the HEA along the curve <sec:warm>

#figure(image("../results/figures/hea_warm_start.png", width: 66%),
  caption: [LiH-6q HEA ($L = 3$): warm-started scan vs the phase-1 independent cold starts
  (simulated).]) <fig:warm>

The phase-1 scan used independent random starts at every geometry. It reached chemical
accuracy at #hea-lih-ok points, with median error #cold-median mHa and a jagged curve whose
worst point is #cold-worst mHa (@fig:warm). Starting each geometry from its neighbour's optimum
(walking outward from 1.6 Å) gives #warm-ok, with median #warm-median mHa. The error curve is
now *smooth*, so the scan stays in one basin. That basin is good near equilibrium but degrades
when stretched, peaking at #warm-worst mHa at #warm-worst-r Å before recovering toward the
dissociation limit. Warm-starting therefore removes the random jumps between minima but cannot
escape a basin that is suboptimal at other geometries. It is a cheap improvement, not a fix.
