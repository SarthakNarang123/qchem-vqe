// One-pager for qchem-vqe. Compile from the repo root (after report/make_numbers.py):
//   ..\_tools\.venv\Scripts\python report\compile.py onepager
// Every number below comes from results/ through report/numbers.typ. All results are simulated.
#import "../../_templates/onepager.typ": *
#import "../report/numbers.typ": *

#show: onepager.with(
  name: "qchem-vqe",
  subtitle: "Variational Quantum Eigensolver for Small Molecules, from Scratch",
  role: "Solo project",
  focus: ("Quantum algorithms", "Electronic structure", "Fermion-to-qubit mappings", "Noise & error mitigation", "Optimization"),
  tools: ("Python", "NumPy", "SciPy", "PySCF", "OpenFermion (tests only)", "pytest", "Matplotlib", "Typst"),
  repo: "https://github.com/SarthakNarang123/qchem-vqe",
)

#columns(2, gutter: 14pt)[
  #op-section("Concept")[
    A variational quantum eigensolver (VQE) estimates a molecule's ground-state energy with a
    short parameterized quantum circuit and a classical optimizer. I wrote every quantum-side
    piece myself in NumPy. PySCF supplies only the integrals. The project then used it to
    measure what actually limits VQE on H#sub[2], LiH and H#sub[4]: the ansatz, the optimizer,
    the fermion-to-qubit mapping, finite shots and gate noise. *All results are classical
    simulations*; no quantum hardware was used.
  ]

  #op-section("Technical approach")[
    The second-quantized Hamiltonian is mapped to Pauli strings stored as $(bold(x), bold(z))$
    bit masks. Jordan-Wigner, parity and Bravyi-Kitaev are unified as one binary linear encoding,
    $X^(bold(a)) Z^(bold(b)) -> X^(A bold(a)) Z^(A^(-T) bold(b))$, plus parity tapering (−2 qubits).
    Every gate is a Pauli rotation, so one exact parameter-shift rule gives gradients for both
    UCCSD and a hardware-efficient ansatz (HEA). The optimizers are COBYLA, L-BFGS-B and a
    hand-written SPSA. For noise I built QWC-grouped shot sampling, compilation to CNOT + 1q
    gates with a peephole pass, a density-matrix simulator with depolarizing channels, and
    zero-noise extrapolation by unitary folding. #n-tests tests cross-check the mappings against
    OpenFermion and the energies against PySCF FCI.
  ]

  #figure(
    {
      set text(7.2pt)
      let b(t, f: op-shade) = rect(fill: f, stroke: 0.5pt + op-accent, radius: 2pt, inset: 3.5pt, width: 100%, align(center, t))
      grid(columns: (1fr, 8pt, 1fr, 8pt, 1fr), row-gutter: 4pt, align: horizon,
        b[*PySCF* \ RHF, integrals, FCI], [→], b[*Fermionic $hat(H)$* \ frozen core, active space], [→], b[*Qubit $hat(H)$* \ JW · parity · BK · taper],
        [], [], [], [], [↓],
        b(f: rgb("#dde6f5"))[*Optimizer* \ COBYLA · L-BFGS-B · SPSA], [←], b[*Energy + gradient* \ exact · shots · noisy $rho$], [←], b[*Ansatz circuit* \ UCCSD · HEA],
      )
    },
    caption: [Pipeline. Everything right of PySCF is implemented from scratch; the loop on the bottom row is the VQE.],
  )

  #figure(image("../results/figures/pes_LiH-10q.png", width: 100%),
    caption: [LiH/STO-3G, 10 qubits (simulated): UCCSD-VQE follows the exact curve through dissociation; Hartree-Fock does not.])

  #colbreak()

  #op-section("Measured (simulated)")[
    #measured(columns: (1fr, auto), align: (left, right),
      header: ("Result", "Value"),
      [UCCSD max error vs exact, H#sub[2] + LiH curves], [#uccsd-max-err-all Ha],
      [UCCSD, H#sub[4] (4e): geometries within 1.6 mHa], [#h4-ok (worst #h4-worst mHa)],
      [HEA within 1.6 mHa: H#sub[2] / LiH (cold) / LiH (warm)], [#hea-h2-ok / #hea-lih-ok / #warm-ok],
      [Equilibrium R, FCI = VQE vs HF: H#sub[2]], [#h2-req vs #h2-req-hf Å],
      [Equilibrium R, FCI = VQE vs HF: LiH], [#lih-req vs #lih-req-hf Å],
      [Active-space error, LiH 6q / 10q], [#lih6-cas-max / #lih10-cas-max mHa],
      [Shots for σ < 1.6 mHa: H#sub[2] / LiH-6q], [#shots-chem-h2 / #shots-chem-lih],
      [Error @ CNOT err. $10^(-3)$, H#sub[2]: JW → tapered], [#taper-h2-gain× lower],
      [ZNE (Richardson) bias at $10^5$ shots/group], [#zne-unmit-bias → #zne-rich-bias mHa],
      [ZNE shot-noise amplification (Rich. / linear)], [#zne-rich-amp× / #zne-lin-amp×],
    )
  ]

  #figure(image("../results/figures/mapping_bars.png", width: 92%),
    caption: [Ablation: mapping choice under depolarizing noise ($p_2 = 10^(-3)$, $p_1 = p_2 slash 10$). Error tracks the CNOT count; tapered parity wins and BK is worst on LiH.])

  #figure(image("../results/figures/zne_shots.png", width: 70%),
    caption: [ZNE under shot noise (H#sub[2], 200 reps): bias removed, spread amplified.])

  #op-section("Findings")[
    UCCSD is exact for the two-electron problems, as theory predicts. On stretched H#sub[4] it
    misses chemical accuracy, and the order of its Trotter factors matters. The HEA is shallow
    but gets stuck in local minima. Gate noise dominates every other error: the error grows
    almost linearly with the number of CNOTs, so cutting CNOTs (tapering) beats re-optimizing.
    ZNE trades bias for about 7× more shots.
  ]
]

#v(-2pt)
#demonstrates[deriving quantum-chemistry and quantum-computing methods down to working code,
validating them against independent libraries, and measuring honestly (with error bars and
simulated-only labels) where a near-term quantum algorithm breaks: ansatz, optimizer,
mapping, shots and noise.]
