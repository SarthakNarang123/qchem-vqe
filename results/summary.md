## Potential energy curves (noiseless simulation, STO-3G)

| system | qubits | Pauli terms | UCCSD params | max abs(UCCSD − exact) (Ha) | HEA points within 1.6 mHa | max (exact active − FCI) (mHa) | R_eq FCI (Å) | R_eq UCCSD (Å) | R_eq HF (Å) |
|---|---|---|---|---|---|---|---|---|---|
| H2 | 4 | 15 | 3 | 2.7e-15 | 24/25 | 0.00 | 0.735 | 0.735 | 0.712 |
| LiH-6q | 6 | 118 | 8 | 5.8e-10 | 7/21 | 2.61 | 1.546 | 1.552 | 1.510 |
| LiH-10q | 10 | 276 | 24 | 3.3e-10 | not run | 0.59 | 1.546 | 1.546 | 1.510 |

R_eq: cubic fit to the 5 grid points nearest the minimum (grid spacing 0.05 Å for H2, 0.1 Å for LiH).

## Optimizer comparison (noiseless, 5 random starts)

| system | ansatz | params | optimizer | runs within 1.6 mHa | median error (mHa) | median energy evaluations |
|---|---|---|---|---|---|---|
| H2 | UCCSD | 3 | cobyla | 5/5 | 4.4e-13 | 97 |
| H2 | UCCSD | 3 | lbfgsb | 5/5 | 2.2e-13 | 250 |
| H2 | UCCSD | 3 | spsa | 5/5 | 4.5e-04 | 2020 |
| H2 | HEA-L2 | 24 | cobyla | 4/5 | 1.5e-02 | 2000 |
| H2 | HEA-L2 | 24 | lbfgsb | 4/5 | 1.1e-10 | 2499 |
| H2 | HEA-L2 | 24 | spsa | 1/5 | 1.5e+01 | 2020 |
| LiH-6q | UCCSD | 8 | cobyla | 5/5 | 1.6e-10 | 486 |
| LiH-6q | UCCSD | 8 | lbfgsb | 5/5 | 5.2e-11 | 1377 |
| LiH-6q | UCCSD | 8 | spsa | 3/5 | 3.2e-03 | 2020 |
| LiH-6q | HEA-L3 | 48 | cobyla | 0/5 | 1.9e+01 | 2000 |
| LiH-6q | HEA-L3 | 48 | lbfgsb | 1/5 | 2.6e+00 | 50731 |
| LiH-6q | HEA-L3 | 48 | spsa | 0/5 | 2.0e+01 | 2020 |

Evaluations include 2 per parameterized gate per parameter-shift gradient (L-BFGS-B) and the SPSA calibration.

## Shot noise at optimal UCCSD parameters (200 repeats)

| system | QWC groups | shots per group | total shots | std (mHa) |
|---|---|---|---|---|
| H2/UCCSD | 5 | 100 | 500 | 18.30 |
| H2/UCCSD | 5 | 1000 | 5000 | 6.42 |
| H2/UCCSD | 5 | 10000 | 50000 | 2.09 |
| H2/UCCSD | 5 | 100000 | 500000 | 0.60 |
| LiH-6q/UCCSD | 27 | 100 | 2700 | 16.14 |
| LiH-6q/UCCSD | 27 | 1000 | 27000 | 4.76 |
| LiH-6q/UCCSD | 27 | 10000 | 270000 | 1.56 |
| LiH-6q/UCCSD | 27 | 100000 | 2700000 | 0.53 |

## SPSA VQE under shot noise (H2, UCCSD, 300 iterations, 5 seeds)

| shots per group | median exact error (mHa) | worst (mHa) | runs within 1.6 mHa |
|---|---|---|---|
| 100 | 2.86 | 13.56 | 1/5 |
| 1000 | 0.17 | 1.51 | 5/5 |
| 10000 | 0.03 | 0.06 | 5/5 |

## Depolarizing noise (p1 = p2/10, exact expectation values)

| circuit | CNOTs | p2 | error, no mitigation (mHa) | error, ZNE Richardson (mHa) |
|---|---|---|---|---|
| H2/UCCSD | 56 | 1e-04 | 4.59 | 2.8e-04 |
| H2/UCCSD | 56 | 1e-03 | 44.97 | 2.6e-01 |
| H2/UCCSD | 56 | 1e-02 | 366.69 | 9.8e+01 |
| H2/HEA-L1 | 3 | 1e-04 | 0.44 | 2.7e-07 |
| H2/HEA-L1 | 3 | 1e-03 | 4.35 | 2.6e-04 |
| H2/HEA-L1 | 3 | 1e-02 | 42.68 | 2.4e-01 |
| LiH-6q/UCCSD | 280 | 1e-04 | 10.99 | 9.3e-03 |
| LiH-6q/UCCSD | 280 | 1e-03 | 101.81 | 6.2e+00 |
| LiH-6q/UCCSD | 280 | 1e-02 | 559.41 | 3.8e+02 |
