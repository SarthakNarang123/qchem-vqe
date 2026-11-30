#import "../../_templates/report.typ": *

= Background and theory <sec:theory>

This chapter derives every formula the code implements, in the order the data flows:
molecule #sym.arrow fermionic Hamiltonian #sym.arrow qubit Hamiltonian #sym.arrow
parameterized state #sym.arrow energy and gradient #sym.arrow noisy estimate. Atomic units
are used throughout (energies in Hartree, $1 "Ha" approx 627.5 "kcal/mol"$). Chemical accuracy
means an error below $1.6 "mHa" approx 1 "kcal/mol"$.

== The electronic structure problem

In the Born-Oppenheimer approximation the nuclei are fixed and we look for the lowest
eigenvalue of the electronic Hamiltonian
$ hat(H)_"el" = - sum_i 1/2 nabla_i^2 - sum_(i, A) Z_A / (|bold(r)_i - bold(R)_A|) + sum_(i < j) 1 / (|bold(r)_i - bold(r)_j|) + sum_(A < B) (Z_A Z_B) / (|bold(R)_A - bold(R)_B|), $
where $i, j$ label electrons and $A, B$ nuclei. Scanning the lowest eigenvalue over nuclear
geometries gives the *potential energy surface* (PES). For a diatomic this is a curve
$E(R)$, whose minimum is the equilibrium bond length and whose large-$R$ tail describes
dissociation.

=== Basis sets and second quantization

We expand the orbitals in a finite basis. STO-3G @ref-sto3g uses one contracted Gaussian per
occupied atomic orbital: 2 functions for H#sub[2], 6 for LiH and 4 for linear H#sub[4]. Given
$M$ orthonormal spatial orbitals $phi_p$, each with spin $sigma in {alpha, beta}$, we get
$N = 2M$ spin-orbitals (fermionic *modes*). Second quantization writes the Hamiltonian in terms
of creation and annihilation operators $a_p^dagger, a_p$ on these modes, which obey the
canonical anticommutation relations (CAR)
$ {a_p, a_q^dagger} = delta_(p q), quad {a_p, a_q} = {a_p^dagger, a_q^dagger} = 0. $ <eq:car>
The Hamiltonian becomes @ref-szabo @ref-helgaker
$ hat(H) = E_0 + sum_(p q, sigma) h_(p q) a_(p sigma)^dagger a_(q sigma) + 1/2 sum_(p q r s) sum_(sigma tau) (p q | r s) a_(p sigma)^dagger a_(r tau)^dagger a_(s tau) a_(q sigma), $ <eq:h2nd>
with the one- and two-electron integrals (real orbitals, "chemists' notation")
$ h_(p q) = integral phi_p (bold(r)) (-1/2 nabla^2 - sum_A Z_A / (|bold(r) - bold(R)_A|)) phi_q (bold(r)) dif bold(r), quad
  (p q | r s) = integral.double (phi_p (bold(r)_1) phi_q (bold(r)_1) phi_r (bold(r)_2) phi_s (bold(r)_2)) / (|bold(r)_1 - bold(r)_2|) dif bold(r)_1 dif bold(r)_2 . $
The operator ordering in @eq:h2nd follows from the Coulomb term: electron 1 is moved
$q -> p$ and electron 2 is moved $s -> r$, and both annihilators sit to the right. The constant
$E_0$ is the nuclear repulsion plus any frozen-core energy (below). The code builds
@eq:h2nd term by term in `fermion.molecular_hamiltonian`, skipping terms with a repeated
creation or annihilation index, which vanish by the CAR.

*Spin-orbital ordering.* We use *block* ordering: modes $0..M-1$ are the $alpha$ orbitals and
modes $M..2M-1$ are the $beta$ orbitals. Interleaved ordering is the other common choice.
Block ordering is what makes the parity two-qubit reduction (@sec:taper) one line of code.

=== Hartree-Fock

Hartree-Fock (HF) approximates the ground state by a single Slater determinant
$|Phi_"HF"chevron.r = product_(i in "occ") a_i^dagger |"vac"chevron.r$. Minimizing the energy over
orbitals gives the Roothaan equations $bold(F) bold(C) = bold(S) bold(C) bold(epsilon)$, solved
self-consistently because the Fock matrix $bold(F)$ depends on the occupied orbitals through
the density. For a closed-shell molecule with doubly occupied spatial orbitals $i, j$,
$ E_"HF" = E_"nuc" + 2 sum_i h_(i i) + sum_(i j) [2 (i i | j j) - (i j | j i)]. $ <eq:ehf>
The *correlation energy* is $E_"corr" = E_"FCI" - E_"HF"$. HF uses *restricted* orbitals,
with $alpha$ and $beta$ electrons sharing one spatial orbital. As a bond stretches, this forces
ionic configurations like H#super[+]H#super[−] into the wavefunction, so $E_"HF"$ rises far
above the true curve. That is the classic dissociation failure we reproduce in @sec:pes. We
take the HF orbitals from PySCF @ref-pyscf and use them as the basis for everything else. At
$bold(theta) = 0$ our UCCSD circuit prepares exactly $|Phi_"HF"chevron.r$, and the tests check
that its energy equals @eq:ehf.

=== Full configuration interaction and active spaces

Full configuration interaction (FCI) diagonalizes @eq:h2nd exactly in the space of all
determinants with the right electron numbers. It is the exact answer within the basis set and
our reference. Its cost grows combinatorially, which is the motivation for quantum algorithms.

To cut qubit counts we freeze core orbitals and restrict to an *active space*. Let $c, d$ run
over frozen, doubly occupied core orbitals. Summing their contribution over both spins gives
a constant and an effective one-electron operator for the active orbitals $p, q$:
$ E_"core" = E_"nuc" + sum_c 2 h_(c c) + sum_(c d) [2 (c c | d d) - (c d | d c)], quad
  h_(p q)^"eff" = h_(p q) + sum_c [2 (p q | c c) - (p c | c q)]. $ <eq:frozen>
The first term in each bracket is the Coulomb interaction with the core density. The second
is exchange, which only acts between same-spin electrons, hence its factor of 1 rather than 2.
Diagonalizing exactly in the active space is called CASCI. We use PySCF's CASCI only as an
independent check of our own active-space Hamiltonian. The gap $E_"CASCI" - E_"FCI" >= 0$ is
the *active-space error*, which no quantum algorithm working in that space can remove.

== From fermions to qubits <sec:mappings>

A qubit register has a $2^N$-dimensional state space, the same dimension as the Fock space of
$N$ modes, but qubit operators on different sites *commute* while fermionic ones
*anticommute*. A mapping must encode both the occupation numbers and the fermionic sign.

=== Majorana operators and Jordan-Wigner

Define the Hermitian Majorana operators $c_j = a_j + a_j^dagger$ and
$d_j = i (a_j^dagger - a_j)$. Then $a_j^dagger = (c_j - i d_j)/2$ and
$a_j = (c_j + i d_j)/2$, and the CAR @eq:car become ${c_j, c_k} = {d_j, d_k} = 2 delta_(j k)$,
${c_j, d_k} = 0$. Jordan-Wigner (JW) @ref-jw stores the occupation $n_j$ of mode $j$ directly
on qubit $j$ ($|0 chevron.r$ = empty) and carries the sign $(-1)^(sum_(k < j) n_k)$ with a string
of $Z$'s:
$ c_j = Z_0 Z_1 dots.c Z_(j-1) X_j, quad d_j = Z_0 Z_1 dots.c Z_(j-1) Y_j, quad
  a_j^dagger = 1/2 Z_(< j) (X_j - i Y_j). $ <eq:jw>
$X_j - i Y_j = 2 |1 chevron.r chevron.l 0|$ raises the occupation, and the $Z$-string supplies the
fermionic sign. Two Majoranas on different modes anticommute because exactly one of them has
an $X$ or $Y$ where the other has a $Z$. The price is locality: a hop between modes $0$ and
$N-1$ becomes a weight-$N$ Pauli string.

=== The symplectic representation

The code stores an $N$-qubit Pauli string as two bit-vectors $(bold(x), bold(z)) in bb(F)_2^N$.
On each qubit, $(0,0), (1,0), (0,1), (1,1)$ mean $I, X, Z, Y$. Since $Y = i X Z$, the
Hermitian *label* operator (the one written as e.g. "XYZI") is
$ P(bold(x), bold(z)) = i^(|bold(x) and bold(z)|) X^(bold(x)) Z^(bold(z)), $
where $|dot|$ counts set bits and $X^(bold(x)) = product_k X_k^(x_k)$. Moving $Z^(bold(z)_1)$
past $X^(bold(x)_2)$ costs a sign on every shared qubit, which gives the product rule
$ X^(bold(x)_1) Z^(bold(z)_1) X^(bold(x)_2) Z^(bold(z)_2) = (-1)^(|bold(z)_1 and bold(x)_2|) X^(bold(x)_1 xor bold(x)_2) Z^(bold(z)_1 xor bold(z)_2). $ <eq:prod>
Two strings commute iff the symplectic product
$|bold(x)_1 and bold(z)_2| + |bold(z)_1 and bold(x)_2|$ is even. Acting on a computational
basis state is just as simple:
$ P(bold(x), bold(z)) |bold(b) chevron.r = i^(|bold(x) and bold(z)|) (-1)^(|bold(z) and bold(b)|) |bold(b) xor bold(x) chevron.r . $ <eq:act>
So a Pauli string permutes the amplitudes of a state vector and multiplies them by signs. The
simulator never builds a $2^N times 2^N$ matrix for a single gate.

=== All binary encodings at once

Parity and Bravyi-Kitaev (BK) @ref-bk @ref-seeley are usually derived separately, through
"update", "parity" and "remainder" sets. Here they come out of one observation. Store the
occupation vector $bold(n)$ on the qubits as $bold(q) = A bold(n) mod 2$ for an invertible binary
matrix $A$. The relabeling $V |bold(n) chevron.r = |A bold(n) chevron.r$ is a permutation (hence
unitary), and it conjugates Pauli operators as
$ V X^(bold(a)) V^dagger = X^(A bold(a)), quad V Z^(bold(b)) V^dagger = Z^(A^(-T) bold(b)) quad (mod 2). $ <eq:binenc>
*Proof.* $X^(bold(a))$ shifts $bold(n)$ to $bold(n) xor bold(a)$, so in the encoded basis it
shifts $bold(q)$ by $A bold(a)$. $Z^(bold(b))$ measures
$(-1)^(bold(b) dot bold(n)) = (-1)^(bold(b) dot A^(-1) bold(q)) = (-1)^((A^(-T) bold(b)) dot bold(q))$.
Conjugation by a unitary preserves products, so phases are unchanged. $square$

So every encoding is "write the Majoranas in JW form @eq:jw, then apply the linear map
@eq:binenc to the $(bold(x), bold(z))$ bits":

- *Jordan-Wigner*: $A = I$. Qubit $j$ holds $n_j$.
- *Parity*: $A_(j k) = 1$ for $k <= j$. Qubit $j$ holds $n_0 xor dots.c xor n_j$. Now the
  *sign* is local (one qubit holds it) but an occupation *change* flips every higher qubit.
- *Bravyi-Kitaev*: $A$ is the Fenwick-tree matrix. Qubit $j$ holds the parity of modes
  $j - "lowbit"(j+1) + 1, dots, j$, where $"lowbit"(v) = v and (-v)$ is the lowest set bit.
  Both the sign and the update then touch $O(log N)$ qubits @ref-havlicek.

$A^(-1)$ is computed by Gauss-Jordan elimination over $bb(F)_2$ (`encodings.gf2_inverse`). The
HF state in any encoding is the basis state $|A bold(n)_"HF" chevron.r$. The tests check that
our JW and BK Hamiltonians match OpenFermion @ref-openfermion term for term, and that the
mapped ladder operators satisfy @eq:car exactly for all three encodings.

=== Qubit tapering with the parity encoding <sec:taper>

The molecular Hamiltonian conserves $N_alpha$ and $N_beta$ separately. With block ordering
and the parity encoding, qubit $M-1$ stores $N_alpha mod 2$ and qubit $2M-1$ stores
$(N_alpha + N_beta) mod 2$. A number-conserving term flips an even number of $alpha$ modes,
so the $X$ part of its encoded string, $A bold(a)$, has a 0 on qubit $M-1$ (the row of $A$
there sums the $alpha$ flips). The same argument holds for qubit $2M-1$. So every term acts on
these two qubits with $I$ or $Z$ only, and we may replace those $Z$'s by their eigenvalues
$(-1)^(N_alpha)$ and $(-1)^(N_alpha + N_beta)$ and drop the qubits @ref-bravyi-taper. H#sub[2]
goes from 4 to 2 qubits with an identical ground energy. The UCCSD generators are number
conserving too, so the same substitution tapers the *circuit* (`ansatz.taper_circuit`). An
eigenvalue of $-1$ simply flips the sign of the rotation angle.

=== Particle-number sectors

The qubit Hamiltonian acts on the entire Fock space, and its global ground state need not be
the neutral molecule. The number operator $n_j = (1 - Z_j)/2$ in JW form becomes a $Z$-only
string in *any* binary encoding (by @eq:binenc with $bold(a) = 0$), so it is diagonal in the
computational basis. Our exact diagonalization therefore keeps only the basis indices with
$N_alpha = n_alpha$ and $N_beta = n_beta$ before calling `eigh`/`eigsh`.

== The variational quantum eigensolver

For any normalized state in the right sector, the Rayleigh-Ritz *variational principle* gives
$ E(bold(theta)) = chevron.l psi(bold(theta)) | hat(H) | psi(bold(theta)) chevron.r >= E_0, $ <eq:var>
with equality iff $|psi(bold(theta)) chevron.r$ is a ground state. *Proof.* Expand
$|psi chevron.r = sum_k c_k |E_k chevron.r$ in eigenstates. Then
$E = sum_k |c_k|^2 E_k >= E_0 sum_k |c_k|^2 = E_0$. $square$

The VQE @ref-peruzzo @ref-mcclean prepares $|psi(bold(theta)) chevron.r = U(bold(theta)) |bold(b)_0 chevron.r$
on a quantum computer, estimates $E(bold(theta))$ by measuring the Pauli terms of
$hat(H) = sum_k c_k P_k$, and lets a classical optimizer minimize over $bold(theta)$. Our
simulator computes $E$ exactly (infinite shots) unless a noise model is switched on. Two
things decide how well it works: whether the ansatz family *contains* a state close to the
ground state (expressibility), and whether the optimizer can *find* it (trainability).

=== Hardware-efficient ansatz

The hardware-efficient ansatz (HEA) @ref-kandala alternates layers of single-qubit rotations
$R_Y (theta) R_Z (theta')$ on every qubit with a linear ladder of CNOTs, and ends with a final
rotation layer: $2N(L+1)$ parameters for $L$ layers. It is cheap to run (only $L(N-1)$ CNOTs),
but it knows nothing about chemistry. It does not conserve particle number or spin, and it has
many local minima. Because the CNOT ladder permutes basis states, $bold(theta) = 0$ is *not*
the HF state, a detail our first test got wrong (@sec:bugs).

=== Unitary coupled cluster

Coupled cluster writes $|psi chevron.r = e^(hat(T)) |Phi_"HF" chevron.r$ with an excitation
operator $hat(T) = sum_(i a) t_i^a a_a^dagger a_i + sum_(i < j, a < b) t_(i j)^(a b) a_a^dagger a_b^dagger a_j a_i$
($i, j$ occupied, $a, b$ virtual). $e^(hat(T))$ is not unitary, so on a quantum computer we use
the anti-Hermitian generator $hat(T) - hat(T)^dagger$ (unitary CC, UCC) @ref-romero. Truncating
$hat(T)$ to singles and doubles gives UCCSD. We keep only spin-conserving excitations:
$alpha -> alpha$ and $beta -> beta$ singles, and $alpha alpha$, $beta beta$ and $alpha beta$
doubles.

The exponential of a sum is implemented as a product, the first-order Trotter ("disentangled")
form
$ |psi(bold(theta)) chevron.r = product_k exp(theta_k (hat(tau)_k - hat(tau)_k^dagger)) |Phi_"HF" chevron.r, $ <eq:uccsd>
which is a different (but still well-defined) ansatz whose energy depends on the order of
the factors @ref-grimsley. Within one factor nothing is approximated. Mapped to qubits, a
single excitation becomes 2 Pauli strings and a double becomes 8, and the strings within one
factor commute pairwise. So with $hat(tau) - hat(tau)^dagger = i sum_j r_j P_j$ ($r_j$ real,
since the generator is anti-Hermitian),
$ exp(theta (hat(tau) - hat(tau)^dagger)) = product_j exp(i theta r_j P_j) = product_j R_(P_j) (-2 r_j theta), quad
  R_P (phi) = e^(-i phi P / 2) = cos(phi/2) I - i sin(phi/2) P. $ <eq:rot>
The code asserts the commutation and the anti-Hermiticity at construction, and a test checks
each factor against `scipy.linalg.expm` of the full generator matrix.

*When is UCCSD exact?* With 2 electrons, every determinant in the sector is reachable from HF
by at most a double excitation, so UCCSD can represent the exact ground state. This applies to
H#sub[2] and to both LiH active spaces used here. That is why phase 2 adds linear H#sub[4]
(4 electrons in 4 orbitals), where triple and quadruple excitations matter and UCCSD is
a genuine approximation.

== Gradients: the parameter-shift rule <sec:pshift>

Each parameterized gate here is a Pauli rotation $R_P(phi)$ with $P^2 = I$. Fix every other
gate, and write the circuit as $W_2 R_P (phi) W_1$. Then
$ E(phi) = chevron.l psi_1 | R_P (phi)^dagger B R_P (phi) | psi_1 chevron.r, quad
  |psi_1 chevron.r = W_1 |bold(b)_0 chevron.r, quad B = W_2^dagger hat(H) W_2 . $
Substituting $R_P (phi) = cos(phi/2) I - i sin(phi/2) P$ makes $E$ a quadratic form in
$(cos(phi/2), sin(phi/2))$. The double-angle identities turn it into a constant plus a single
frequency:
$ E(phi) = a + b cos phi + c sin phi . $
Hence $E(phi + pi/2) - E(phi - pi/2) = -2 b sin phi + 2 c cos phi = 2 E'(phi)$, i.e.
$ (partial E) / (partial phi) = 1/2 [E(phi + pi / 2) - E(phi - pi / 2)], $ <eq:pshift>
*exactly*, not as a finite-difference approximation @ref-mitarai @ref-schuld. Unlike a finite
difference, it uses a macroscopic shift, so it is not swamped by shot noise. When one parameter
$theta_k$ drives several gates $g$ with $phi_g = c_g theta_k$ (the 8 rotations of a UCCSD double,
for example), the chain rule gives
$ (partial E) / (partial theta_k) = sum_(g : "param"(g) = k) c_g dot 1/2 [E(phi_g + pi / 2) - E(phi_g - pi / 2)], $ <eq:pshift-multi>
shifting one gate at a time. A full gradient therefore costs $2 times$ (number of
parameterized gates) energy evaluations, and our optimizer statistics count it that way. In
the simulator the prefix states $W_1 |bold(b)_0 chevron.r$ are cached, so each shifted
evaluation only re-simulates the suffix. That saves wall time but not evaluations.

== Classical optimizers

- *COBYLA* @ref-cobyla is derivative-free. It builds linear interpolation models of the
  objective on a simplex and shrinks a trust region (`rhobeg` = 0.3 here). Each iteration
  costs one evaluation.
- *L-BFGS-B* @ref-lbfgsb is a quasi-Newton method. It builds a low-rank inverse-Hessian
  approximation from past gradients (here from @eq:pshift-multi) and does a line search. It
  takes few iterations, but each gradient is expensive.
- *SPSA* @ref-spall92 @ref-spall98 perturbs all parameters at once along a random
  $bold(Delta) in {plus.minus 1}^d$:
  $ hat(bold(g))_k = (f(bold(theta)_k + c_k bold(Delta)) - f(bold(theta)_k - c_k bold(Delta))) / (2 c_k) bold(Delta), quad
    bold(theta)_(k+1) = bold(theta)_k - a_k hat(bold(g))_k, $
  with $a_k = a / (k + 1 + A)^(0.602)$ and $c_k = c / (k+1)^(0.101)$ (Spall's recommended
  exponents). This takes 2 evaluations per iteration regardless of $d$, and it is robust to
  noise in $f$. We calibrate $a$ so that the first step has size about 0.1, from 10 random
  perturbations, and set $c = 0.1$ and $A = 0.1 times "maxiter"$.

== Measurement and shot noise <sec:shots-theory>

A quantum computer gives samples, not expectation values. To estimate $chevron.l P_k chevron.r$ we
rotate each qubit into the eigenbasis of $P_k$ ($H$ for $X$, $H S^dagger$ for $Y$) and measure
in the computational basis. The outcome of the term is $(-1)^("parity of the measured bits in its support")$.
Strings that are *qubit-wise commuting* (QWC: on every qubit they agree or one is $I$) can share
one measurement basis. We group terms greedily, largest $|c_k|$ first @ref-verteletskyi.

With $S$ shots per group, the estimator $hat(E) = c_0 + sum_k c_k overline(P_k)$ is unbiased, and
$ "Var"[hat(E)] = sum_("groups" G) 1/S sum_(k, l in G) c_k c_l "Cov"(P_k, P_l) . $ <eq:shotvar>
So the standard deviation falls as $S^(-1/2)$. The prefactor depends on the Hamiltonian's
coefficients *and* on the correlations within each group. Hitting chemical accuracy with
standard deviation $sigma$ needs $S approx "Var"_1 / sigma^2$ shots per group, where $"Var"_1$
is the single-shot variance. For a small molecule that is often $10^5$-$10^6$ shots *per energy
evaluation*, which is the main practical cost of the VQE.

== Gate noise: density matrices and the depolarizing channel <sec:noise-theory>

A noisy device prepares a mixed state $rho$, and the measured energy is
$E = "Tr"(hat(H) rho)$. A unitary acts as $rho -> U rho U^dagger$. The code stores $rho$ as a
$2N$-qubit vector $|rho chevron.r.double$, with row index bits $N..2N-1$ and column bits
$0..N-1$. Then $U rho U^dagger$ is "apply $U$ to the row qubits and $U^*$ to the column
qubits", which reuses the statevector kernels. The single-qubit depolarizing channel
@ref-nielsen is
$ cal(D)_p (rho) = (1 - p) rho + p / 3 (X rho X + Y rho Y + Z rho Z) = (1 - (4 p)/3) rho + (4 p)/3 I/2 , $ <eq:depol>
the second form following from $sum_(P in {I,X,Y,Z}) P rho P = 2 "Tr"(rho) I$. Its two-qubit
analogue averages over the 15 non-identity two-qubit Paulis with total probability $p$. We apply
$cal(D)_(p_1)$ after every single-qubit gate and $cal(D)^((2))_(p_2)$ after every CNOT, with
$p_1 = p_2 / 10$. The ratio of 10 reflects that two-qubit gates are typically about an order of
magnitude worse on current hardware.

*Compilation.* To count CNOTs honestly, each rotation $R_P(phi)$ is compiled into native gates.
Let $B$ rotate every $X$ or $Y$ in $P$ to $Z$, so that $B P B^dagger = Z_(s_1) dots.c Z_(s_w)$
on the support $s_1 < dots.c < s_w$. A CNOT ladder $C$ computes the parity of the support onto
qubit $s_w$, so $C Z_(s_1) dots.c Z_(s_w) C^dagger = Z_(s_w)$. Then
$ R_P (phi) = B^dagger C^dagger R_Z^((s_w)) (phi) C B, $ <eq:compile>
which costs $2(w - 1)$ CNOTs for a weight-$w$ string. Phase 2 adds a *peephole* pass that
merges adjacent single-qubit gates and cancels adjacent identical CNOT pairs. The basis-change
gates of consecutive rotations often cancel this way. Both compilations are checked against the
ideal statevector in the tests.

== Zero-noise extrapolation <sec:zne-theory>

If the noisy expectation is a smooth function $E(lambda)$ of a noise-strength multiplier
$lambda$, with $lambda = 1$ the native level, we can measure at $lambda > 1$ and extrapolate to
$lambda = 0$ @ref-temme @ref-li-benjamin. *Global unitary folding* @ref-giurgica implements
$lambda = 2k + 1$ without touching the hardware: $U -> U (U^dagger U)^k$ is the same unitary,
but it has $lambda$ times as many noisy gates. A degree-$(m-1)$ polynomial through $m$ points
gives a linear combination $E(0) approx sum_i gamma_i E(lambda_i)$. For $lambda = 1, 3$ (linear)
and $lambda = 1, 3, 5$ (Richardson, quadratic) the Lagrange weights at 0 are
$ gamma^"lin" = (3/2, -1/2), quad gamma^"Rich" = (15/8, -5/4, 3/8). $ <eq:zne-weights>
The weights sum to 1 (which removes the bias up to the fitted order) but have
$|gamma| > 1$. If each $E(lambda_i)$ is estimated with independent shot noise of standard
deviation $sigma$, the mitigated estimate has
$ sigma_"lin" = sqrt(9/4 + 1/4) sigma approx 1.58 sigma, quad
  sigma_"Rich" = sqrt(225/64 + 100/64 + 9/64) sigma approx 2.28 sigma, $ <eq:zne-var>
or a bit more, since the noisier circuits at large $lambda$ also have larger single-shot
variance. ZNE thus trades bias for variance. @sec:zne-shots measures this trade-off.
