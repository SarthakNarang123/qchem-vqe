#import "../../_templates/report.typ": result-table

#let n-tests = [33]
#let pes-table = { set text(9pt); result-table(columns: 9, align: (left, right, right, right, right, right, right, right, right,),
  header: ([System], [Qubits], [Terms], [UCCSD params], [Points], [max UCCSD error (Ha)], [HEA < 1.6 mHa], [active − FCI max (mHa)], [HF error (mHa)]),
  [H2], [4], [15], [3], [25], [$2.7 times 10^(−15)$], [24/25], [0.00], [8.0–277.6],
  [LiH-6q], [6], [118], [8], [20], [$5.8 times 10^(−10)$], [7/20], [2.61], [16.8–159.3],
  [LiH-10q], [10], [276], [24], [20], [$3.3 times 10^(−10)$], [—], [0.59], [16.8–159.3],
) }
#let eq-table = { set text(9pt); result-table(columns: 7, align: (left, right, right, right, right, right, right,),
  header: ([System], [FCI], [exact (active)], [UCCSD-VQE], [HEA-VQE], [HF], [HF − FCI at min (mHa)]),
  [H2], [0.735], [0.735], [0.735], [0.735], [0.712], [19.8],
  [LiH-6q], [1.546], [1.552], [1.552], [1.640], [1.510], [19.4],
  [LiH-10q], [1.546], [1.546], [1.546], [—], [1.510], [19.4],
) }
#let uccsd-max-err-all = [$5.8 times 10^(−10)$]
#let hea-h2-ok = [24/25]
#let hea-lih-ok = [7/20]
#let h2-hf-err-eq = [19.8]
#let h2-hf-err-max = [278]
#let h2-rmax = [3.0]
#let h2-req = [0.735]
#let h2-req-hf = [0.712]
#let lih-req = [1.546]
#let lih-req-hf = [1.510]
#let lih6-req-uccsd = [1.552]
#let lih6-cas-max = [2.61]
#let lih10-cas-max = [0.59]
#let h2-de = [204]
#let lih-de = [98]
#let lih-hf-err-max = [159]
#let opt-table = { set text(9pt); result-table(columns: 9, align: (left, left, right, right, right, right, right, right, right,),
  header: ([System], [Ansatz], [Params], [Optimizer], [< 1.6 mHa], [median err (mHa)], [worst (mHa)], [median evals], [median iters]),
  [H2], [UCCSD], [3], [COBYLA], [5/5], [$4.4 times 10^(−13)$], [$2.2 times 10^(−12)$], [97], [71],
  [H2], [UCCSD], [3], [L-BFGS-B], [5/5], [$2.2 times 10^(−13)$], [$2.0 times 10^(−12)$], [250], [8],
  [H2], [UCCSD], [3], [SPSA], [5/5], [$4.5 times 10^(−4)$], [$4.9 times 10^(−4)$], [2020], [1000],
  [H2], [HEA-L2], [24], [COBYLA], [4/5], [$1.5 times 10^(−2)$], [$2.3 times 10^(0)$], [2000], [1562],
  [H2], [HEA-L2], [24], [L-BFGS-B], [4/5], [$1.1 times 10^(−10)$], [$2.0 times 10^(1)$], [2499], [45],
  [H2], [HEA-L2], [24], [SPSA], [1/5], [$1.5 times 10^(1)$], [$2.0 times 10^(1)$], [2020], [1000],
  [LiH-6q], [UCCSD], [8], [COBYLA], [5/5], [$1.6 times 10^(−10)$], [$2.9 times 10^(−10)$], [486], [391],
  [LiH-6q], [UCCSD], [8], [L-BFGS-B], [5/5], [$5.2 times 10^(−11)$], [$2.3 times 10^(−9)$], [1377], [14],
  [LiH-6q], [UCCSD], [8], [SPSA], [3/5], [$3.2 times 10^(−3)$], [$4.5 times 10^(0)$], [2020], [1000],
  [LiH-6q], [HEA-L3], [48], [COBYLA], [0/5], [$1.9 times 10^(1)$], [$1.1 times 10^(2)$], [2000], [1380],
  [LiH-6q], [HEA-L3], [48], [L-BFGS-B], [1/5], [$2.6 times 10^(0)$], [$1.9 times 10^(1)$], [50731], [500],
  [LiH-6q], [HEA-L3], [48], [SPSA], [0/5], [$2.0 times 10^(1)$], [$3.5 times 10^(2)$], [2020], [1000],
) }
#let shot-table = { set text(9pt); result-table(columns: 6, align: (left, right, right, right, right, right,),
  header: ([Circuit], [QWC groups], [Shots/group], [Total shots], [std (mHa)], [mean err (mHa)]),
  [H2/UCCSD], [5], [10], [50], [53.62], [−3.26],
  [H2/UCCSD], [5], [30], [150], [35.34], [−3.12],
  [H2/UCCSD], [5], [100], [500], [18.30], [−2.65],
  [H2/UCCSD], [5], [300], [1500], [11.73], [+2.25],
  [H2/UCCSD], [5], [1000], [5000], [6.42], [−0.47],
  [H2/UCCSD], [5], [3000], [15000], [3.42], [−0.09],
  [H2/UCCSD], [5], [10000], [50000], [2.09], [−0.05],
  [H2/UCCSD], [5], [30000], [150000], [1.11], [−0.01],
  [H2/UCCSD], [5], [100000], [500000], [0.60], [−0.02],
  [LiH-6q/UCCSD], [27], [10], [270], [56.52], [+1.55],
  [LiH-6q/UCCSD], [27], [30], [810], [28.62], [−1.51],
  [LiH-6q/UCCSD], [27], [100], [2700], [16.14], [+0.26],
  [LiH-6q/UCCSD], [27], [300], [8100], [9.04], [−0.54],
  [LiH-6q/UCCSD], [27], [1000], [27000], [4.76], [−0.00],
  [LiH-6q/UCCSD], [27], [3000], [81000], [2.87], [−0.03],
  [LiH-6q/UCCSD], [27], [10000], [270000], [1.56], [+0.13],
  [LiH-6q/UCCSD], [27], [30000], [810000], [0.84], [−0.04],
  [LiH-6q/UCCSD], [27], [100000], [2700000], [0.53], [−0.02],
) }
#let shot-std-100 = [18]
#let shots-chem-h2 = [150 000]
#let shots-chem-lih = [270 000]
#let depol-table = { set text(9pt); result-table(columns: 7, align: (left, right, right, right, right, right, right,),
  header: ([Circuit], [CNOTs], [$p_2$], [no mitigation], [re-optimized], [ZNE linear], [ZNE Richardson]),
  [H2/UCCSD], [56], [1e−04], [4.59], [4.59], [0.033], [0.000],
  [H2/UCCSD], [56], [3e−04], [13.72], [13.72], [0.297], [0.008],
  [H2/UCCSD], [56], [1e−03], [44.97], [44.96], [3.148], [0.261],
  [H2/UCCSD], [56], [3e−03], [128.71], [128.70], [24.802], [5.580],
  [H2/UCCSD], [56], [1e−02], [366.69], [366.57], [179.507], [98.144],
  [H2/UCCSD], [56], [3e−02], [744.25], [743.94], [613.155], [527.200],
  [H2/HEA-L1], [3], [1e−04], [0.44], [0.44], [0.000], [0.000],
  [H2/HEA-L1], [3], [3e−04], [1.31], [1.31], [0.003], [0.000],
  [H2/HEA-L1], [3], [1e−03], [4.35], [4.35], [0.031], [0.000],
  [H2/HEA-L1], [3], [3e−03], [12.99], [12.98], [0.272], [0.007],
  [H2/HEA-L1], [3], [1e−02], [42.68], [42.66], [2.896], [0.237],
  [H2/HEA-L1], [3], [3e−02], [122.98], [122.86], [23.092], [5.147],
  [LiH-6q/UCCSD], [280], [1e−04], [10.99], [—], [0.283], [0.009],
  [LiH-6q/UCCSD], [280], [3e−04], [32.41], [—], [2.409], [0.236],
  [LiH-6q/UCCSD], [280], [1e−03], [101.81], [—], [22.192], [6.198],
  [LiH-6q/UCCSD], [280], [3e−03], [260.92], [—], [125.355], [71.452],
  [LiH-6q/UCCSD], [280], [1e−02], [559.41], [—], [446.411], [381.563],
  [LiH-6q/UCCSD], [280], [3e−02], [785.97], [—], [746.609], [718.744],
) }
#let lih-jw-cnot-naive = [280]
#let lih-rich-1e3 = [6.2]
#let h2-err-1e4 = [4.6]
#let h2-err-1e3 = [45]
#let lih-err-1e3 = [102]
#let h2-rich-1e3 = [0.26]
#let reopt-max-shift = [0.02]
#let map-table = { set text(9pt); result-table(columns: 9, align: (left, left, right, right, right, right, right, right, right,),
  header: ([Molecule], [Mapping], [Qubits], [Terms], [weight mean / max], [QWC groups], [rot. weight], [CNOT naive], [CNOT peephole]),
  [H2], [JW], [4], [15], [2.29 / 4], [5], [3.33], [56], [52],
  [H2], [parity], [4], [15], [2.43 / 4], [2], [2.58], [38], [36],
  [H2], [BK], [4], [15], [2.43 / 4], [2], [2.58], [38], [34],
  [H2], [tapered], [2], [5], [1.50 / 2], [2], [1.67], [16], [10],
  [LiH-6q], [JW], [6], [118], [3.28 / 6], [27], [4.50], [280], [256],
  [LiH-6q], [parity], [6], [118], [3.40 / 6], [25], [3.85], [228], [216],
  [LiH-6q], [BK], [6], [118], [3.71 / 6], [38], [4.80], [304], [300],
  [LiH-6q], [tapered], [4], [100], [2.83 / 4], [25], [3.15], [172], [152],
  [LiH-10q], [JW], [10], [276], [4.51 / 10], [57], [6.61], [1616], [1456],
  [LiH-10q], [parity], [10], [276], [4.84 / 10], [77], [6.03], [1448], [1328],
  [LiH-10q], [BK], [10], [276], [5.13 / 9], [95], [6.01], [1442], [1328],
  [LiH-10q], [tapered], [8], [276], [4.26 / 8], [77], [5.43], [1276], [1140],
  [H4], [JW], [8], [185], [3.96 / 8], [39], [5.50], [1440], [1312],
  [H4], [parity], [8], [185], [4.09 / 8], [36], [5.11], [1316], [1210],
  [H4], [BK], [8], [185], [4.11 / 7], [35], [5.11], [1316], [1206],
  [H4], [tapered], [6], [165], [3.60 / 6], [35], [4.50], [1120], [1020],
) }
#let map-noise-table = { set text(9pt); result-table(columns: 8, align: (left, left, right, right, right, right, right, right,),
  header: ([Molecule], [Mapping], [CNOTs], [err, $p_2 = 10^(-4)$], [err, $p_2 = 10^(-3)$], [total shots], [std [95% CI]], [$sigma sqrt(T)$]),
  [H2], [JW], [52], [4.15], [40.7], [5000], [6.41 [5.69, 7.20]], [453],
  [H2], [parity], [36], [3.56], [35.1], [2000], [7.65 [6.85, 8.35]], [342],
  [H2], [BK], [34], [3.37], [33.2], [2000], [7.65 [6.85, 8.35]], [342],
  [H2], [tapered], [10], [0.98], [9.7], [2000], [6.89 [6.23, 7.53]], [308],
  [LiH-6q], [JW], [256], [10.02], [93.5], [27000], [4.71 [4.32, 5.09]], [775],
  [LiH-6q], [parity], [216], [11.41], [107.1], [25000], [5.15 [4.64, 5.62]], [814],
  [LiH-6q], [BK], [300], [15.97], [145.8], [38000], [5.61 [5.02, 6.16]], [1093],
  [LiH-6q], [tapered], [152], [7.82], [75.1], [25000], [5.24 [4.74, 5.69]], [828],
) }
#let map-vqe-max = [$6.3 times 10^(−13)$]
#let h2-shot-ratio = [1.8]
#let lih-shot-ratio-bk = [2.0]
#let jw-h2-cnot = [52]
#let taper-h2-cnot = [10]
#let taper-h2-gain = [4.2]
#let taper-lih-gain = [20]
#let bk-lih-worse = [56]
#let lih-jw-cnot-opt = [256]
#let peep-cnot-saving-lih = [9]
#let peep-1q-saving-lih = [56]
#let err-per-cnot-lo = [39]
#let err-per-cnot-hi = [99]
#let zne-shots-table = { set text(9pt); result-table(columns: 8, align: (left, right, right, right, right, right, right, right,),
  header: ([Shots/group], [unmitigated], [linear], [Richardson], [std unmit.], [std lin.], [std Rich.], [RMSE Rich.]),
  [1000], [+41.13 ± 0.58], [+3.03 ± 0.95], [+0.38 ± 1.50], [8.16], [13.46], [21.18], [21.13],
  [10000], [+40.83 ± 0.18], [+2.86 ± 0.31], [+0.51 ± 0.52], [2.60], [4.43], [7.30], [7.30],
  [100000], [+40.73 ± 0.06], [+2.62 ± 0.11], [+0.17 ± 0.17], [0.91], [1.54], [2.40], [2.40],
) }
#let zne-lin-amp = [1.68]
#let zne-rich-amp = [2.68]
#let zne-p2 = [1e−03]
#let zne-unmit-bias = [40.7]
#let zne-lin-bias = [2.6]
#let zne-rich-bias = [0.17]
#let spsa-table = { set text(9pt); result-table(columns: 5, align: (left, right, right, right, right,),
  header: ([Shots/group], [median err (mHa)], [IQR (mHa)], [seeds within 1.6 mHa], [seeds]),
  [100], [3.42], [2.12–7.08], [3/20], [20],
  [1000], [0.42], [0.33–0.75], [20/20], [20],
  [10000], [0.04], [0.03–0.06], [20/20], [20],
) }
#let spsa-100-frac = [15]
#let h4-table = { set text(9pt); result-table(columns: 6, align: (left, right, right, right, right, right,),
  header: ([spacing (Å)], [HF − FCI], [UCCSD doubles-first], [UCCSD singles-first], [start spread (d-first)], [best]),
  [0.6], [30.6], [0.006], [0.006], [0.000], [0.006],
  [0.8], [46.2], [0.015], [0.014], [0.000], [0.014],
  [1.0], [67.8], [0.085], [0.080], [0.000], [0.080],
  [1.2], [98.7], [0.335], [0.317], [0.000], [0.317],
  [1.4], [141.3], [0.949], [0.908], [0.000], [0.908],
  [1.6], [195.4], [2.030], [1.970], [0.000], [1.970],
  [1.8], [257.6], [3.252], [3.338], [0.000], [3.252],
  [2.0], [322.2], [3.544], [4.561], [0.000], [3.544],
  [2.2], [383.6], [2.291], [3.065], [0.265], [2.291],
  [2.4], [438.2], [1.104], [1.779], [0.387], [1.104],
  [2.6], [484.6], [0.491], [1.028], [0.298], [0.491],
) }
#let h4-worst = [3.54]
#let h4-ok = [7/11]
#let h4-order-gap = [1.02]
#let h4-first-fail = [1.6]
#let h4-eq-err = [0.014]
#let depth-table = { set text(9pt); result-table(columns: 6, align: (left, right, right, right, right, right,),
  header: ([System], [Layers], [Params], [median err (mHa)], [best (mHa)], [starts within 1.6 mHa]),
  [H2], [1], [16], [$7.8 times 10^(−11)$], [$5.8 times 10^(−12)$], [3/5],
  [H2], [2], [24], [$1.4 times 10^(−10)$], [$2.2 times 10^(−11)$], [5/5],
  [H2], [3], [32], [$3.2 times 10^(−9)$], [$7.8 times 10^(−10)$], [5/5],
  [H2], [4], [40], [$3.1 times 10^(−9)$], [$7.0 times 10^(−10)$], [5/5],
  [LiH-6q], [1], [24], [$1.9 times 10^(1)$], [$1.9 times 10^(1)$], [0/5],
  [LiH-6q], [2], [36], [$4.5 times 10^(0)$], [$2.7 times 10^(0)$], [0/5],
  [LiH-6q], [3], [48], [$2.6 times 10^(0)$], [$1.3 times 10^(0)$], [2/5],
  [LiH-6q], [4], [60], [$2.2 times 10^(−1)$], [$7.1 times 10^(−2)$], [4/5],
) }
#let warm-ok = [9/20]
#let warm-median = [1.61]
#let cold-median = [3.64]
#let warm-worst = [9.2]
#let cold-worst = [27.6]
#let warm-worst-r = [2.8]
#let full-tables = [
#figure(shot-table, caption: [Shot-noise statistics at the optimal UCCSD parameters (200 repetitions per row; simulated).]) <tab:shots-full>
#figure(depol-table, caption: [Depolarizing-noise sweep (phase 1; naive compilation). Errors in mHa vs the exact active-space energy; ZNE columns show absolute error.]) <tab:depol-full>
]
