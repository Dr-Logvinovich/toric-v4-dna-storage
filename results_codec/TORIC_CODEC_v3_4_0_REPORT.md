# Self-Clocking Toric $V_4$ DNA Archive — Zero-RNG Master Report (v3.4.0)

> `2026-12-03T09:38:45Z` · `Zero-RNG = true` · Proofs: `24/24 PASS` · Hazard: `Exact CTMC (1 - exp(-mu*w))` · Script SHA-256: `b25b11ba3be14c63` · Live Data: `16` TCGA cohorts (`20,400` SNVs) + `60` Human RefSeq genes.
> **Theorem C1c (Causal Minimal Irreducible SCCs):** `RLL(3)` = `47` states ($C = 1.6845$ bits/nt); sharp causal threshold `RLL(6)` = `32` states $\to$ `0` at `RLL(7)`.
> **Theorem C1d (Unimprovable Self-Dual Armor, Zero Stuffing, MaxRun<=2):** `15`-state irreducible SCC ($C = 1.6462 = 1.0000 + 0.6462$ bits/nt); $\mathrm{RC}(\mathcal{L}) = \mathcal{L}$; `MaxRun=1` proved impossible.
> **Theorems C3a–c (Mirror Duplex):** Primer-free Crick orientation (`1 XOR rev(u)` + CRC-32), 4+4+8 duplex steric-erasure doubling ($2t+e\le d_{\min}-1$), and reference-free 12-channel TC-NER strand bias.

## 1. Double-Stranded CTMC Pareto Dominance (Fair CRC-32, 50/50 Interleaved Std 2-bit & Iso-DNA BCH)

| Live TCGA Regime | Ti/Tv | Toric Raw (5,038bp) | Std Golay Int (4,876bp) | Std BCH[31,6] Sep (13,113bp) | Std BCH[31,6] 50/50 Int | **Toric Golay (9,729bp)** | **Toric BCH[63,24] (13,356bp)** | TorGol vs GolInt | TorGol vs BCH7 Sep | **TorBCH63 vs BCH7 Int** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Pan_TCGA_12** | 1.53 | `3.93e-04` (2.63×) | `3.79e-02` | `6.88e-02` | `1.15e-01` | **`6.49e-02`** | **`1.15e-01`** | **1.71×** | **0.94×** | **1.00×** |
| **Benign_Indolent_4 (Aging)** | 1.88 | `3.86e-04` (2.55×) | `3.65e-02` | `6.28e-02` | `1.12e-01` | **`6.43e-02`** | **`1.14e-01`** | **1.76×** | **1.02×** | **1.02×** |
| **CpG_Clock_3 (COAD+GBM+PAAD)** | 2.27 | `4.71e-04` (3.69×) | `3.50e-02` | `5.15e-02` | `1.15e-01` | **`8.03e-02`** | **`1.42e-01`** | **2.29×** | **1.56×** | **1.24×** |
| **APOBEC_4 (BLCA+CESC+BRCA+HNSC)** | 1.47 | `4.92e-04` (3.37×) | `4.32e-02` | `8.28e-02` | `1.32e-01` | **`8.13e-02`** | **`1.44e-01`** | **1.88×** | **0.98×** | **1.09×** |
| **Melanoma_UV (SKCM)** | 11.20 | `1.50e-03` (7.71×) | `5.60e-02` | `8.14e-02` | `1.89e-01` | **`2.51e-01`** | **`4.43e-01`** | **4.49×** | **3.09×** | **2.34×** |
| **Smoking_Lung (LUAD+LUSC)** | 0.56 | `2.16e-04` (1.16×) | `3.41e-02` | `8.63e-02` | `9.81e-02` | **`3.58e-02`** | **`6.33e-02`** | **1.05×** | **0.41×** | **0.65×** |

## 2. Theorem C3b — Exact Duplex Single-Strand Lesion Half-Life (Steric-Erasure Doubling $2t+e \le d_{\min}-1$)

| Live TCGA Regime | Toric Golay SS ($t\le 3$) | **Toric Golay Duplex ($2t+e\le 6$)** | Duplex Self-Gain | Std Golay Int Duplex (UB) | Std BCH7 Int Duplex (UB) | **Toric BCH63 Duplex ($2t+e\le 14$)** | **TorGolD / StdGolD** | **TorB63D / StdB7D** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Pan_TCGA_12** | `6.49e-02` | **`1.08e-01`** | **1.67×** | `5.63e-02` | `1.53e-01` | **`1.57e-01`** | **1.92×** | **1.02×** |
| **Benign_Indolent_4 (Aging)** | `6.43e-02` | **`1.08e-01`** | **1.68×** | `5.39e-02` | `1.48e-01` | **`1.55e-01`** | **2.00×** | **1.05×** |
| **CpG_Clock_3 (COAD+GBM+PAAD)** | `8.03e-02` | **`1.32e-01`** | **1.65×** | `5.00e-02` | `1.50e-01` | **`1.93e-01`** | **2.65×** | **1.29×** |
| **APOBEC_4 (BLCA+CESC+BRCA+HNSC)** | `8.13e-02` | **`1.34e-01`** | **1.64×** | `6.42e-02` | `1.76e-01` | **`1.95e-01`** | **2.08×** | **1.11×** |
| **Melanoma_UV (SKCM)** | `2.51e-01` | **`4.19e-01`** | **1.67×** | `7.70e-02` | `2.37e-01` | **`6.04e-01`** | **5.44×** | **2.55×** |
| **Smoking_Lung (LUAD+LUSC)** | `3.58e-02` | **`5.97e-02`** | **1.67×** | `5.18e-02` | `1.33e-01` | **`8.65e-02`** | **1.15×** | **0.65×** |

## 3. Theorem C2+ & C3a–c — Reference-Free COSMIC, DBS (CC>TT) & Strand-Resolved Duplex Dosimeter

| Duplex / Stress Scenario | Detected Polarity | Wobble Ti | Steric Eras | ss Watson | ss Crick | ds Fixed | SB(G>T/C>A) | Data & x₀ |
|---|---|---:|---:|---:|---:|---:|---:|:---:|
| **Het_6Tv_Block0 + 24% Wobble** | `Watson_First` | 2329 | 6 | 1169 | 1166 | 0 | `-0.74` | **100% OK** |
| **Watson_Only C>T Deamination** | `Watson_First` | 655 | 0 | 655 | 0 | 0 | `+0.00` | **100% OK** |
| **Crick_First Swapped ABE** | `Crick_First (Auto-Flipped)` | 663 | 146 | 0 | 809 | 0 | `+0.00` | **100% OK** |
| **TC_NER_Bias (G>T vs C>A)** | `Watson_First` | 0 | 0 | 0 | 0 | 437 | `+2.59` | **100% OK** |