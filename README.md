# Self-Clocking Klein $V_4$ Toric DNA Storage (`v3.4.0`)

[![CI Clean-Room Verification](https://github.com/Dr-Logvinovich/toric-v4-dna-storage/actions/workflows/verify.yml/badge.svg)](https://github.com/Dr-Logvinovich/toric-v4-dna-storage/actions/workflows/verify.yml)
[![Interactive 3D Studio](https://img.shields.io/badge/Interactive%203D%20Studio-Launch%20Live%20(v2.1.3)-00c896?style=flat&logo=googlechrome&logoColor=white)](https://htmlpreview.github.io/?https://github.com/Dr-Logvinovich/toric-v4-dna-storage/blob/main/TORIC_V4_DNA_STORAGE_NATURE_v2_1_3.html)
[![Version](https://img.shields.io/badge/version-3.4.0%20Mirror%20Duplex-005a32.svg)](toric_dna_codec_benchmark.py)
[![Zero-RNG](https://img.shields.io/badge/Zero--RNG-100%25%20Deterministic-1b9e77.svg)](results_codec/toric_codec_verification_receipt.json)
[![Algebraic Proofs](https://img.shields.io/badge/formal%20proofs-24%2F24%20PASS-2b8cbe.svg)](results_codec/TORIC_CODEC_FULL_RUN_LOG.txt)
[![Live Clinical Data](https://img.shields.io/badge/TCGA%20SNVs-20%2C400%20(16%20cohorts)-d95f02.svg)](results_codec/TORIC_CODEC_v3_4_0_REPORT.md)
[![RefSeq Genes](https://img.shields.io/badge/Human%20RefSeq-60%20CDS%20genes-7570b3.svg)](results_codec/TORIC_CODEC_v3_4_0_REPORT.md)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Transition-Immune Archival Encoding, Duplex Steric-Parity Erasure Doubling ($2t + e \le d_{\min} - 1$), and Reference-Free Somatic Mutagenesis Dosimetry in Living Cells**

**Authors:**
- **Victor Logvinovich** — Master of Physical and Mathematical Sciences, Researcher in Pedagogical Sciences (Mathematics), Kobrin, Belarus · ORCID: [0009-0007-2040-6955](https://orcid.org/0009-0007-2040-6955) · `lomakez@icloud.com`
- **Jean-Claude Perez** — PhD in Mathematics and Computer Science, Retired IBM AI European Research Centre, Montpellier; Luc Montagnier Foundation · ORCID: [0000-0001-6446-2042](https://orcid.org/0000-0001-6446-2042) · `jeanclaudeperez2@gmail.com`

**Preprint / Manuscript:** [`toric_codec.pdf`](toric_codec.pdf) · **LaTeX Source:** [`toric_codec.tex`](toric_codec.tex) · **Interactive Browser Studio:** [`TORIC_V4_DNA_STORAGE_NATURE_v2_1_3.html`](https://htmlpreview.github.io/?https://github.com/Dr-Logvinovich/toric-v4-dna-storage/blob/main/TORIC_V4_DNA_STORAGE_NATURE_v2_1_3.html)

---

## Interactive 3D Studio — Try It Live in Your Browser (Zero Install, 100% Zero-RNG)

> **[▶ LAUNCH INTERACTIVE 3D STUDIO IN BROWSER (`v2.1.3`)](https://htmlpreview.github.io/?https://github.com/Dr-Logvinovich/toric-v4-dna-storage/blob/main/TORIC_V4_DNA_STORAGE_NATURE_v2_1_3.html)** · or download [`TORIC_V4_DNA_STORAGE_NATURE_v2_1_3.html`](TORIC_V4_DNA_STORAGE_NATURE_v2_1_3.html) (single self-contained HTML file) and double-click locally with zero internet or backend dependencies.

[![TORIC V4 DNA Storage 3D Studio v2.1.3 — Live Molecular Writer & B-DNA Mirror Helix](scren_dna_storage.png)](https://htmlpreview.github.io/?https://github.com/Dr-Logvinovich/toric-v4-dna-storage/blob/main/TORIC_V4_DNA_STORAGE_NATURE_v2_1_3.html)

[`TORIC_V4_DNA_STORAGE_NATURE_v2_1_3.html`](TORIC_V4_DNA_STORAGE_NATURE_v2_1_3.html) is a standalone, client-side **Zero-RNG verification and visualization studio** built in pure HTML5 Canvas + JavaScript with synchronous FIPS 180-4 SHA-256, IEEE CRC-32, Perfect Golay `[23,12,7]` joint error/erasure decoding, the 15-state Theorem C1d Viterbi compiler, and a Web Audio synthesizer. On every load, it executes an **11/11 live mathematical & codec self-test suite** directly inside your browser (click the green `SELF-TEST 11/11 PASS` badge in the top bar to inspect every proof).

### What You Can Test Inside the 7 Interactive Labs

| Tab | Lab Module | Live Interactive Capabilities |
| :---: | :--- | :--- |
| **1** | **Writer & Mirror** | Type any UTF-8 text and watch the **5-stage molecular pipeline** (`UTF-8+CRC-32 -> Golay[23,12,7] -> SHA-256 OTP -> Viterbi` $\chi_{\mathrm{SW}}$ `Armor -> Mirror RC`) synthesize a live B-DNA double helix. Age the helix up to 60% `C->T` / `G:T` wobble (0 bit errors), inject steric transversion bulges ($12.5\,\text{\AA}$ `R:R` / $8.9\,\text{\AA}$ `Y:Y`), inspect the live 15-state Viterbi gate trace, and **flip the helix $180^\circ$** to verify exact $\mathrm{RC}(\mathcal{L}_{\mathrm{armor}}^{(2)}) = \mathcal{L}_{\mathrm{armor}}^{(2)}$ armor on both strands. |
| **2** | **vs Nat.Comms'26** | Exact **1-to-1 reproduction** of the 56-character *Let It Be* benchmark from Kang et al. (*Nat. Commun.*, 2026, Fig. 2A–C: `117 bp` 4-ary & `77 bp x 4 = 308 bp` 10-ary DNA CODEC vs. `229 bp` single-clone `Toric_V4_Raw`, $-25.6\%$ DNA). Slide a **single transition** across all 77 sites of `DNA CODEC P1` (`77/77 = 100%` fatal) versus Toric $V_4$ (`0/229 = 0%` fatal even under a `49.9%` transition storm). |
| **3** | **3D Torus Arena** | Interactive 3D Klein $V_4$ Codon Torus (drag to rotate, scroll to zoom, hover any nucleotide for block/channel telemetry) running a live **3-codec battle** (Toric $V_4$ + Golay vs. 4-clone `DNA CODEC 10-ary` vs. 50/50 interleaved `Std 2-Bit + Golay`) with an **Audio Duel** that synthesizes the decoded Beatles melody via Web Audio API so you can *hear* data survival vs. corruption. |
| **4** | **Bio-Armor (C1d)** | Interactive X-ray bar charts comparing `CpG O/E`, `APOBEC3/kb`, `Hom4/kb`, and 192-channel CpG-Clock hazard across **60 natural human RefSeq genes**, `DNA CODEC`, `Std 2-Bit`, and Toric $V_4$ (`0.000` exact zero), plus an interactive proof of why `MaxRun = 1` is mathematically impossible (`0000` forces `TCT`; `1111` forces `AGA`). |
| **5** | **16 TCGA & Pareto** | Explore exact 192-channel CTMC survival curves, Fréchet-LB half-life gain bars, and the CpG-Clock Rate–Lifetime Pareto frontier across all **6 human somatic regimes** (`20,400` live hg38 SNVs) on both Prose and Baroque Music payloads—including the honest `Smoking Lung` ($\mathrm{Ti}/\mathrm{Tv} = 0.56$) boundary firewall. |
| **6** | **Duplex ($2t+e \le 6$)** | Live Block-0 double-helix erasure lab running the real JS **Theorem C3b joint error+erasure Golay decoder**: inject 6 transversions (`4 Watson + 2 Crick`) + 24% wobble pairs, swap strand order (`Crick First`) to test primer-free auto-flip (Theorem C3a), click any cell in the interactive $4 \times 4$ ($4+4+8$) duplex matrix, and watch single-strand fail while Mirror-Duplex rescues 100% at zero extra DNA. |
| **7** | **Black-Box (C2+)** | Reference-free 6/96-channel COSMIC spectrum and H-bond melting/re-zipping $\overline{\Delta\mathrm{SW}}$ gauge across Aging, UV (`86 CC>TT`), ROS, ABE Re-Zipping ($+0.978$), 50% Storm, TC-NER ($\mathrm{SB} = +2.59$), and your **live Tab 3 archive**, with one-click **FASTA ($x_0$ + `RC` + $x_t$)** and **SHA-256 Forensic JSON** export. |

- **Built-in Studio Tools:** One-click **`7-ACT NATURE DEMO`** automated showcase across all 7 tabs, **`REC`** live WebM canvas video recorder, **`PNG`** snapshot export, and instant **`EN / RU`** bilingual UI toggle (keyboard shortcuts `1–7`, `D`, `L`, `P`, `R`).

---

## Plain-English Summary

When digital data is stored inside the DNA of **living human cells** (e.g., CAR-T cell therapies, iPSC banks, or organoids), the cell's own biochemistry constantly mutates the archive. Crucially, real cellular mutations are **not random**: spontaneous aging (CpG deamination), sunlight (UV damage), and antiviral enzymes (APOBEC3) overwhelmingly cause **transitions**—swapping `C <-> T` or `G <-> A`, which change hydrogen-bond strength while preserving each base's chemical ring size (purine vs. pyrimidine).

Standard DNA storage codes store bits across *both* properties, leaving half of their data exposed to the most frequent mutations in human biology. **Toric $V_4$ DNA Storage** splits the 4-letter DNA alphabet into two mathematically orthogonal channels using the **Klein four-group ($V_4$)**:

1. **The Ring-Size Channel ($\chi_{\mathrm{RY}}$) holds your protected data.** Because transitions (`C <-> T`, `G <-> A`) never change ring size, **even a 50% transition storm causes zero data bit flips**.
2. **The Hydrogen-Bond Channel ($\chi_{\mathrm{SW}}$) acts simultaneously as biological armor and a molecular flight recorder.** Without adding any extra DNA length, a deterministic Viterbi compiler uses this free channel to erase every CpG aging hotspot (`CpG = 0`), every APOBEC3 enzyme target (`TCW/WGA = 0`), and every homopolymer longer than 2 bases ($\mathrm{MaxRun} \le 2$) on **both strands of the double helix at once**.
3. **Reading both strands (Duplex DNA) doubles error correction for free.** Wobble transition mismatches (`G:T`, `A:C`) leave the data untouched (0 errors, 0 erasures), while single-strand transversions (`R:R`, `Y:Y`) immediately reveal their exact position as **located erasures**, doubling Golay `[23,12,7]` from 3 to 6 transversions per block (and `BCH[63,24,15]` from 7 to 14) at **zero extra synthesized DNA**.
4. **Reference-Free Black-Box Recorder.** Because the compiler is 100% deterministic, decoding your file automatically reconstructs the exact original $t = 0$ DNA sequence $x_0$ without storing a reference copy—letting a single sequencing read recover both your file and the exact somatic mutation history (96-channel COSMIC spectrum, UV `CC>TT` doublets, Watson vs. Crick strand damage, and transcriptional TC-NER strand bias) with **0.00% error**.

---

## Direct Scientific Context: Advancing `DNA CODEC` (Kang et al., *Nat. Commun.*, 2026)

This work directly builds upon and benchmarks against the mammalian *in vivo* CRISPR/`AAVS1` storage framework **DNA CODEC** (Kang, Zhou, Mohammed, Makris & Bleris, *Nature Communications* **17**, 11838, 2026 · [`BlerisLab/DNACODEC`](https://github.com/BlerisLab/DNACODEC)) at both its exact **56-character Fig. 2** benchmark (reproduced 1-to-1 in Tab 2 of the Studio) and its **1,167-character** extended mammalian payload scale:

| Architectural Dimension | `DNA CODEC` (*Nat. Commun.*, 2026) | **Toric $V_4$ Archive (`v3.4.0`)** |
| :--- | :--- | :--- |
| **Cell Populations & Clonal Drift** | 4 parallel clonal populations (`P1, P2, M1, M2` / `S1–S4`) | **1 single clonal population** (zero inter-clone drift) |
| **Joint ECC + Obfuscation** | Explicitly cited as an open problem (masking vs. ECC coupling) | **Solved algebraically:** outer SHA-256 CTR coset OTP over linear ECC in $\chi_{\mathrm{RY}}$ (zero error propagation) |
| **Transition Immunity (`C<->T`, `G<->A`)** | Exposed across all 4 clones (`77/77` Fig. 2 P1 sites fail on 1 Ti) | **100% immune** inside $\chi_{\mathrm{RY}}$ (0 bit flips up to 50% Ti) |
| **Biological Hotspot Armor (Both Strands)** | Native `CpG O/E` $\approx 1.07$, `95–146` APOBEC3/kb | **Exact `CpG = 0`, `APOBEC3 = 0`, $\mathrm{MaxRun} \le 2$** on both Watson & Crick (Theorem C1d, unimprovable) |
| **Duplex Readout Amplification** | Not exploited | **$2\times$ erasure doubling** ($2t+e \le d_{\min}-1$) + primer-free Crick auto-flip at **0 extra DNA** |
| **Reference-Free Cellular Dosimetry** | Requires wild-type reference | **Embedded black-box recorder:** exact 96-ch COSMIC, `CC>TT`, Watson/Crick & TC-NER bias from $(x_t, K)$ alone |

---

## Visual Highlights (300 DPI Clean-Room Outputs)

### Figure 1 — Exact CTMC Pareto Dominance & Self-Certifying COSMIC Dosimeter
![Master Verification of Self-Clocking Klein V4 Toric DNA Archive v3.4.0](results_codec/fig_C1_toric_codec_v3_4_0_pareto_dosimeter.png)

### Figure 2 — Watson–Crick Mirror Duplex Steric-Erasure Doubling & Strand-Resolved TC-NER
![Theorems C3a-c Duplex Mirror Steric-Erasure Doubling and Strand-Resolved Dosimetry v3.4.0](results_codec/fig_C2_toric_codec_v3_4_0_duplex_mirror.png)

---

## Mathematical Architecture & Formal Theorems (`24/24 PASS`, Zero-RNG)

Equipping the nucleotide alphabet $\Sigma = \{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}$ with the **Klein four-group** $V_4 \cong \mathbb{Z}_2 \times \mathbb{Z}_2$ yields three exact orthogonal real characters:

$$\chi_{\mathrm{SW}}(b) = \begin{cases}+1 & b \in \{\mathrm{G},\mathrm{C}\}\\-1 & b \in \{\mathrm{A},\mathrm{T}\}\end{cases}, \qquad \chi_{\mathrm{RY}}(b) = \begin{cases}+1 & b \in \{\mathrm{A},\mathrm{G}\}\\-1 & b \in \{\mathrm{C},\mathrm{T}\}\end{cases}, \qquad \chi_{\mathrm{KM}}(b) = \chi_{\mathrm{SW}}(b)\,\chi_{\mathrm{RY}}(b) = \begin{cases}+1 & b \in \{\mathrm{G},\mathrm{T}\}\\-1 & b \in \{\mathrm{A},\mathrm{C}\}\end{cases}$$

Under Watson–Crick complementation ($\bar{b}$), the physical armor channel is mirror-invariant while the logical steric channel inverts sign:

$$\chi_{\mathrm{SW}}(\bar{b}) = +\chi_{\mathrm{SW}}(b), \qquad \chi_{\mathrm{RY}}(\bar{b}) = -\chi_{\mathrm{RY}}(b), \qquad \chi_{\mathrm{KM}}(\bar{b}) = -\chi_{\mathrm{KM}}(b)$$

### Proved Theorems Verified in Track `C0`

| Theorem | Result & Exact Machine-Verified Metrics |
| :--- | :--- |
| **Theorem C0** | **Exact $V_4$ Substitution Orthogonality:** Over all 12 single-nucleotide substitutions, $\mathbf{M}^\top \mathbf{M} = 8I_3$. Transitions (`C <-> T`, `G <-> A`) satisfy $\Delta\mathrm{RY} = 0$ identically. |
| **Theorem C1a** | **Universal CpG/Hom2 Lifting:** Every binary stream $\mathbf{u} \in \{0,1\}^L$ lifts to a sequence with $\mathrm{CpG} = 0$ and $\mathrm{MaxRun} = 1$. |
| **Theorem C1b** | **Causal `TC`-Frustration Obstruction:** Adding APOBEC3 avoidance (`TCA`, `TCT`, `AGA`, `TGA`) under zero-lookahead causal encoding collapses the 3-mer automaton to **0 / 64** recurrent states. |
| **Theorem C1c** | **Causal $\mathrm{RLL}(k)$ Minimal Irreducible SCCs & Sharp Threshold:** Causal $\mathrm{RLL}(3)$ yields a closed **47-state** SCC with $\lambda_{\max} = 3.214259$ and capacity $C = 1.6845 = 0.9468\ (\chi_{\mathrm{RY}}) + 0.7377\ (\chi_{\mathrm{SW}})$ bits/nt; solvability persists up to $\mathrm{RLL}(6)$ (**32 states**, $C_{\mathrm{RY}} = 0.9942$) and collapses sharply to **0 states** at $\mathrm{RLL}(7)$. |
| **Theorem C1d** | **Unimprovable Unstuffed Mirror-Self-Dual Armor $\mathcal{L}_{\mathrm{armor}}^{(2)}$:** With finite lookahead (Viterbi DP) and **zero bit-stuffing**, a **15-state** irreducible SCC ($\lambda_{\max} = 3.130180$, $C = 1.6462 = 1.0000 + 0.6462$ bits/nt) enforces $\mathrm{CpG} = 0$, $\mathrm{APOBEC3} = 0$, and $\mathrm{MaxRun} \le 2$ simultaneously on **both Watson and Crick strands** ($\mathrm{RC}(\mathcal{L}_{\mathrm{armor}}^{(2)}) = \mathcal{L}_{\mathrm{armor}}^{(2)}$). **Sharpness:** $\mathrm{MaxRun} = 1$ is proved impossible even with infinite lookahead (`0000` forces `CTCT`/`TCTC` containing `TCT`; `1111` forces `AGAG`/`GAGA` containing `AGA`). |
| **Theorem C2+** | **Self-Certifying 96-Channel COSMIC & DBS Dosimeter:** Embedded CRC-32 ($< 2^{-32}$ false-acceptance risk) certifies lossless plaintext + $x_0$ reconstruction without any reference sequence, recovering exact 6/96-channel COSMIC spectra, UV `CC>TT` doublets (`DBS1`), Poisson cytosine-deamination dose $\hat{\mu}_{\mathrm{deam}}$, and $\overline{\Delta\mathrm{SW}}$ with **0.00% error** up to **49.99%** transition corruption. |
| **Theorem C3a** | **Primer-Free Mirror Strand Auto-Orientation:** $\hat{\mathbf{u}}(\mathrm{RC}(x_t)) = \mathbf{1} \oplus \mathrm{rev}(\hat{\mathbf{u}}(x_t))$. Testing direct and mirror-inverted bitstreams against embedded CRC-32 identifies Watson vs. Crick strand polarity with zero orientation primers or flanking tags. |
| **Theorem C3b** | **Duplex Steric-Parity Erasure Doubling ($2t + e \le d_{\min} - 1$):** All 16 duplex pairs $(w,c) \in \Sigma^2$ partition orthogonally into **4 canonical + 4 wobble transitions (0 errors, 0 erasures) + 8 steric transversions (exact located erasures)**, doubling Perfect Golay `[23,12,7]` from $t=3$ to $e=6$ single-strand transversions per block and `BCH[63,24,15]` from $t=7$ to $e=14$ at zero extra DNA while resolving Watson vs. Crick vs. fixed double-stranded lesions without a reference genome. |
| **Theorem C3c** | **Reference-Free 12-Channel & 192-Context TC-NER Dosimetry:** Oriented Watson reconstruction measures exact directional transcriptional strand-repair asymmetry $\mathrm{SB}(\mathrm{G\!>\!T}/\mathrm{C\!>\!A})$ and $\mathrm{SB}(\mathrm{C\!>\!T}/\mathrm{G\!>\!A})$ directly from a single cassette readout. |

### Orthogonal $4 + 4 + 8$ Partition of All 16 DNA Duplex Base Pairs

| Duplex Pair Class | Count | $\frac{\chi_{\mathrm{RY}}(w)+\chi_{\mathrm{RY}}(c)}{2}$ | $\frac{\chi_{\mathrm{SW}}(w)-\chi_{\mathrm{SW}}(c)}{2}$ | `Toric_V4` Duplex Action | Standard 2-Bit Duplex Action |
| :--- | :---: | :---: | :---: | :--- | :--- |
| **Canonical** (`A:T`, `T:A`, `C:G`, `G:C`) | `4` | **`0`** | `0` | 0 errors, 0 erasures | 0 errors, 0 erasures |
| **Wobble Transitions** (`G:T`, `T:G`, `A:C`, `C:A`) | `4` | **`0`** | $\pm 1$ | **0 errors, 0 erasures** | Burns erasure in $\chi_{\mathrm{SW}}$ |
| **Steric Transversions** (`R:R` & `Y:Y` pairs) | `8` | **$\pm 1 \neq 0$** | $0$ or $\pm 1$ | **Exact located erasure** | Burns erasure in $\chi_{\mathrm{RY}}$ ($\pm \chi_{\mathrm{SW}}$) |

---

## Empirical Benchmark Results (16 Live TCGA Cohorts · 20,400 SNVs · 60 RefSeq Genes)

All survival curves and archive half-lives ($\mu_{50}$, background human exome substitution dose at $P_{\mathrm{surv}} = 0.5$) are computed analytically without Monte Carlo noise under exact continuous-time Markov chain (CTMC) per-site hazards $p_{c,i}(\mu) = 1 - \exp(-\mu\, w_c(\tau_i))$ using vectorized Poisson–Binomial DP (scalar agreement: $1.11 \times 10^{-16}$), exact trinomial duplex DP (brute-force agreement: `0.00`), fair embedded CRC-32 across all ECC codes, and strictly conservative Fréchet/FKG lower bounds against steel-manned **50/50 $\chi_{\mathrm{RY}}/\chi_{\mathrm{SW}}$-interleaved** Gray/Klein 2-bit baselines.

### 1. Double-Stranded CTMC Pareto Dominance (Track `C1–C3`, Payload: `Prose_1167ch`, 1,167 bytes)

*Synthesis budgets (fair CRC-32):* `Toric_Raw = 5,038 bp` (**21.8% less DNA** than 4-clone `DNA_CODEC = 6,440 bp`) · `Toric_Golay = 9,729 bp` · `Toric_BCH[63,24] = 13,356 bp` (**iso-DNA** with `Std2bit_BCH[31,6] = 13,113 bp`).

| Live TCGA Regime (`20,400` SNVs) | Ti/Tv | `Toric_Raw` (vs CODEC) | `StdGolay` 50/50 Int | `StdBCH7` Sep | `StdBCH7` 50/50 Int | **`Toric_Golay`** ($t=3$) | **`Toric_BCH63`** ($t=7$) | `TorGol` / `StdGolInt` (LB) | **`TorBCH63` / `StdBCH7Int` (LB)** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Pan-TCGA 12** ($n=18,000$) | 1.53 | `3.93e-04` ($2.63\times$) | `3.79e-02` | `6.88e-02` | `1.15e-01` | **`6.49e-02`** | **`1.15e-01`** | **$1.71\times$** | **$1.00\times$** *($1.0008\times$)* |
| **Benign/Indolent 4** ($n=2,400$) | 1.88 | `3.86e-04` ($2.55\times$) | `3.65e-02` | `6.28e-02` | `1.12e-01` | **`6.43e-02`** | **`1.14e-01`** | **$1.76\times$** | **$1.02\times$** |
| **CpG Clock 3** ($n=4,500$) | 2.27 | `4.71e-04` ($3.69\times$) | `3.50e-02` | `5.15e-02` | `1.15e-01` | **`8.03e-02`** | **`1.42e-01`** | **$2.29\times$** | **$1.24\times$** |
| **APOBEC-4** ($n=6,000$) | 1.47 | `4.92e-04` ($3.37\times$) | `4.32e-02` | `8.28e-02` | `1.32e-01` | **`8.13e-02`** | **`1.44e-01`** | **$1.88\times$** | **$1.09\times$** |
| **Melanoma UV (SKCM)** ($n=1,500$) | 11.20 | `1.50e-03` ($7.71\times$) | `5.60e-02` | `8.14e-02` | `1.89e-01` | **`2.51e-01`** | **`4.43e-01`** | **$4.49\times$** | **$2.34\times$** |
| **Smoking Lung** ($n=3,000$)* | 0.56 | `2.16e-04` ($1.16\times$) | `3.41e-02` | `8.63e-02` | `9.81e-02` | `3.58e-02` | `6.33e-02` | **$1.05\times$** | $0.65\times$ *(boundary)* |

*\*Transversion-dominated adversarial control (`LUAD+LUSC`, $\mathrm{Ti}/\mathrm{Tv} = 0.56$). Cross-modality invariance confirmed on a 1,167-byte symbolic Baroque musical canon (`Music_Score_1167ch`; `Toric_BCH63 = 12,348 bp` vs. `Std_BCH31_6 = 12,152 bp`): **$1.01\times$** Pan-TCGA, **$1.02\times$** Benign/Aging, **$1.26\times$** CpG Clock, **$1.10\times$** APOBEC-4, **$2.30\times$** UV Melanoma, and $0.64\times$ Smoking Lung.*

---

### 2. Duplex Steric-Erasure Doubling Across All 6/6 Regimes (Track `C6`, Theorem C3b)

#### Part A — Exact Analytical Single-Strand Heteroduplex Half-Life $\mu_{50}^{\mathrm{ss}}$

| Live TCGA Regime | `Toric_Golay` SS ($t \le 3$) | **`Toric_Golay` Duplex ($2t+e \le 6$)** | Zero-DNA Self-Gain | `StdGolay` Int Duplex (UB) | `StdBCH7` Int Duplex (UB) | **`Toric_BCH63` Duplex ($2t+e \le 14$)** | **`TorGolD` / `StdGolD` (LB)** | **`TorB63D` / `StdB7D` (LB)** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Pan-TCGA 12** | `6.49e-02` | **`1.08e-01`** | **$1.67\times$** | `5.63e-02` | `1.53e-01` | **`1.57e-01`** | **$1.92\times$** | **$1.02\times$** |
| **Benign/Indolent 4** | `6.43e-02` | **`1.08e-01`** | **$1.68\times$** | `5.39e-02` | `1.48e-01` | **`1.55e-01`** | **$2.00\times$** | **$1.05\times$** |
| **CpG Clock 3** | `8.03e-02` | **`1.32e-01`** | **$1.65\times$** | `5.00e-02` | `1.50e-01` | **`1.93e-01`** | **$2.65\times$** | **$1.29\times$** |
| **APOBEC-4** | `8.13e-02` | **`1.34e-01`** | **$1.64\times$** | `6.42e-02` | `1.76e-01` | **`1.95e-01`** | **$2.08\times$** | **$1.11\times$** |
| **Melanoma UV (SKCM)** | `2.51e-01` | **`4.19e-01`** | **$1.67\times$** | `7.70e-02` | `2.37e-01` | **`6.04e-01`** | **$5.44\times$** | **$2.55\times$** |
| **Smoking Lung** | `3.58e-02` | **`5.97e-02`** | **$1.67\times$** | `5.18e-02` | `1.33e-01` | `8.65e-02` | **$1.15\times$** | $0.65\times$ |

#### Part B — Live Reference-Free Heteroduplex & TC-NER Black-Box Verification (`Toric_V4_Golay23`, 9,729 bp)

| Duplex Stress Scenario | Auto-Detected Polarity | Wobble `Ti` | Steric Erasures | Resolved `ssWatson` | Resolved `ssCrick` | Resolved `dsFixed` | $\mathrm{SB}(\mathrm{G\!>\!T}/\mathrm{C\!>\!A})$ | Data + $x_0$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`Het_6Tv_Block0 + 24% Wobble`** | `Watson_First` *(SS-Golay failed)* | 2,329 | 6 | 1,169 | 1,166 | 0 | `-0.74` | **100% OK** |
| **`Watson_Only C>T Deamination`** | `Watson_First` | 655 | 0 | 655 | 0 | 0 | `+0.00` | **100% OK** |
| **`Crick_First Swapped ABE`** | `Crick_First (Auto-Flipped)` | 663 | 146 | 0 | 809 | 0 | `+0.00` | **100% OK** |
| **`TC_NER_Bias (G>T vs C>A)`** | `Watson_First` | 0 | 0 | 0 | 0 | 437 | **`+2.59`** *(81 vs 13)* | **100% OK** |

---

### 3. Nature vs. Engineering: 60 Real Human RefSeq Genes vs. Engineered Archives (Track `C4`)

| System / Genomic Class | Clones | GC% | CpG O/E | APOBEC3 / kb | Hom4 / kb | MaxRun | Pan All / RY | CpG3 All / RY | APOBEC4 RY |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Human TSG (20 RefSeq medians) | — | 44.9% | 0.324 | 93.4 | 22.85 | — | 0.918 / 0.387 | 0.875 / 0.307 | 0.408 |
| Human Oncogene (20 RefSeq medians) | — | 47.1% | 0.447 | 78.5 | 19.83 | — | 0.988 / 0.390 | 0.979 / 0.300 | 0.402 |
| Human Essential (20 RefSeq medians) | — | 52.1% | 0.414 | 78.7 | 14.24 | — | 1.052 / 0.405 | 1.057 / 0.301 | 0.408 |
| `DNA_CODEC_P1` (10-ary IUPAC) | 4 | 50.2% | 1.074 | 95.0 | 0.00 | 3 | 1.408 / 0.413 | 1.680 / 0.279 | 0.453 |
| `Std2bit_Whitened_Golay23` | 1 | 50.3% | 1.046 | 60.3 | 21.94 | 8 | 1.301 / 0.384 | 1.553 / 0.266 | 0.385 |
| **`Toric_V4_Raw`** (no ECC) | **1** | 52.4% | **0.000** | **0.0** | **0.00** | **2** | **0.766 / 0.350** | **0.711 / 0.292** | **0.279** |
| **`Toric_V4_Golay23`** ($t=3$) | **1** | 52.5% | **0.000** | **0.0** | **0.00** | **2** | **0.772 / 0.353** | **0.709 / 0.293** | **0.284** |
| **`Toric_V4_BCH63_24`** ($t=7$) | **1** | 52.6% | **0.000** | **0.0** | **0.00** | **2** | **0.772 / 0.353** | **0.709 / 0.293** | **0.284** |

---

### 4. Self-Certifying 96-Channel COSMIC & UV Doublet Dosimeter (Track `C5`, Theorem C2+)

| Biological Stress Scenario | Ti% (0.00% err) | Tv% (0.00% err) | Ti/Tv | Mean $\overline{\Delta\mathrm{SW}}$ | Top 6 / Top 96 COSMIC Context | `CC>TT` (`DBS1`) | $\hat{\mu}_{\mathrm{deam}}$ | CRC-32 & $x_0$ |
| :--- | :---: | :---: | :---: | :---: | :--- | :---: | :---: | :---: |
| **Aging Deamination** (`C:G>T:A`) | 5.38% | 0.31% | 17.4 | `-0.949` | `C>T` / `G[C>T]T` (132) | 0 | 0.108 | **100% OK** |
| **UV Photodamage** (Heavy `C>T`) | 16.37% | 0.50% | 32.5 | `-0.973` | `C>T` / `G[C>T]T` (353) | **86** | 0.374 | **100% OK** |
| **Oxidative ROS** (`G:C>T:A`) | 0.87% | 1.35% | 0.6 | `-1.000` | `C>A` / `G[C>A]T` (33) | 0 | 0.017 | **100% OK** |
| **ABE Re-Zipping** (`A:T>G:C`) | 14.49% | 0.31% | 47.0 | **`+0.978`** | `T>C` / `C[T>C]A` (306) | 0 | 0.000 | **100% OK** |
| **Transition Storm** (`50%` Ti) | 49.99% | 0.00% | $\infty$ | `-0.028` | `C>T` / `G[C>T]T` (564) | **113** | 0.672 | **100% OK** |

---

## Explicit Four-Point Anti-Overclaim Firewall

1. **Transversion-Dominated Boundary (`Smoking_Lung`, $\mathrm{Ti}/\mathrm{Tv} = 0.56$):** While `Toric_V4_Golay23` beats 50/50-interleaved `Std2bit_Golay23` at equal ECC in both double-stranded ($1.05\times$) and duplex ($1.15\times$) modes, higher-rate $t=7$ `BCH[31,6,15]` overtakes iso-DNA `Toric_V4_BCH63_24` ($0.65\times$) when transversions outnumber transitions. `Toric_V4` is optimal whenever mutagenesis is transition-enriched ($\mathrm{Ti}/\mathrm{Tv} \gtrsim 1.0$).
2. **Indels and Structural Rearrangements:** Golay and BCH codes correct point substitutions, not insertions or deletions. Although $\mathrm{MaxRun} \le 2$ physically suppresses polymerase-slippage indels, wet-lab deployments using indel-prone synthesis or long-read sequencing should pair `Toric_V4` with periodic synchronization watermarks or an outer erasure layer.
3. **Cryptographic Key Custody:** SHA-256 CTR coset whitening eliminates 4-clone clonal drift and ensures zero error propagation, substituting standard off-line 256-bit symmetric key custody for the off-line masking-cell populations used in `DNA CODEC`.
4. **Computational vs. Wet-Lab Scope:** All survival curves and half-lives are exact, Zero-RNG analytical evaluations over live empirical 192-channel NCI GDC TCGA mutation tensors. Direct *in vivo* CRISPR integration into human `AAVS1` loci, longitudinal passaging, and duplex sequencing under controlled UV, ROS, or base-editor stress remain essential next-stage experimental validations.

---

## Repository Structure

~~~text
toric-v4-dna-storage/
├── .github/workflows/verify.yml                    # Automated GitHub Actions CI verification (24/24 proofs + figures)
├── TORIC_V4_DNA_STORAGE_NATURE_v2_1_3.html         # Standalone Zero-RNG Interactive 3D Studio (7 labs, 11/11 browser proofs)
├── scren_dna_storage.png                           # Interactive 3D Studio showcase preview
├── toric_dna_codec_benchmark.py                    # Main v3.4.0 Mirror Duplex Zero-RNG engine (24/24 proofs, Tracks C0–C6)
├── hiv_torus_engine.py                             # Verified Klein V_4 & degree-6 finite-dose operator core
├── onco_torus_probe.py                             # Verified 60-gene RefSeq & 16-cohort NCI GDC TCGA client
├── toric_codec.pdf                                 # Full manuscript PDF (v3.4.0)
├── toric_codec.tex                                 # Publication LaTeX source (Overleaf-ready)
├── results_codec/
│   ├── TORIC_CODEC_FULL_RUN_LOG.txt                # Complete verbatim clean-room execution log (55.0 s)
│   ├── TORIC_CODEC_v3_4_0_REPORT.md                # Auto-generated Markdown benchmark report
│   ├── toric_codec_v3_4_0_results.json             # Full numerical ledger (2 modalities, 6 regimes, Duplex)
│   ├── toric_codec_verification_receipt.json       # Cryptographic SHA-256 provenance receipt
│   ├── fig_C1_toric_codec_v3_4_0_pareto_dosimeter.png # 300-DPI Figure 1
│   └── fig_C2_toric_codec_v3_4_0_duplex_mirror.png    # 300-DPI Figure 2
├── data_onco/cache/                                # Cached verified NCBI RefSeq & NCI GDC TCGA hg38 JSON/FASTA files
├── LICENSE                                         # MIT License
└── README.md                                       # This document
~~~

---

## Quick Start (One-Command Clean-Room Reproduction)

Requires **Python 3.9+**, `numpy`, and `matplotlib` (for 300-DPI figure generation):

~~~bash
git clone https://github.com/Dr-Logvinovich/toric-v4-dna-storage.git
cd toric-v4-dna-storage
pip install numpy matplotlib
python3 toric_dna_codec_benchmark.py
~~~

- **Interactive 3D Studio (no Python required):** open [`TORIC_V4_DNA_STORAGE_NATURE_v2_1_3.html`](TORIC_V4_DNA_STORAGE_NATURE_v2_1_3.html) directly in any modern browser or launch it online via [htmlpreview](https://htmlpreview.github.io/?https://github.com/Dr-Logvinovich/toric-v4-dna-storage/blob/main/TORIC_V4_DNA_STORAGE_NATURE_v2_1_3.html).
- **Cached Python run** (using included `data_onco/cache/`): completes all `24/24` formal proofs, 6 TCGA regimes, both modalities, duplex analysis, and both 300-DPI figures in **~55 seconds** (automatically verified in GitHub Actions CI on every commit).
- **From-scratch clean-room run:** delete `data_onco/cache/` and re-run `python3 toric_dna_codec_benchmark.py` to bootstrap all **60 human RefSeq CDS genes** (NCBI E-utilities) and **20,400 hg38-verified SNVs** across **16 live NCI GDC TCGA cohorts** (GDC + Ensembl REST API) automatically.
- **Custom UTF-8 payload test:**

~~~bash
python3 toric_dna_codec_benchmark.py --input-file your_file.txt
~~~

---

## Cryptographic Provenance Ledger (`v3.4.0`)

All artifacts from the clean-room run (`2026-12-03T09:37:50Z`–`09:38:45Z`, `Zero-RNG = true`, `24/24 PASS`) are sealed in [`results_codec/toric_codec_verification_receipt.json`](results_codec/toric_codec_verification_receipt.json):

| Artifact | Role / Scope | SHA-256 Prefix |
| :--- | :--- | :--- |
| `toric_dna_codec_benchmark.py` | Main `v3.4.0` Mirror Duplex engine (`24/24` proofs, Tracks `C0–C6`) | `b25b11ba3be14c63` |
| `hiv_torus_engine.py` | Verified Klein $V_4$ & degree-6 operator core | `d9123b945a47d095` |
| `onco_torus_probe.py` | Verified RefSeq 60-gene & NCI GDC TCGA client | `c3cc9268f8f5b5e1` |
| `TORIC_V4_DNA_STORAGE_NATURE_v2_1_3.html` | Standalone Zero-RNG Interactive 3D Studio (`11/11` live browser proofs) | `da28868231bead8c` |
| `results_codec/toric_codec_v3_4_0_results.json` | Complete numerical results (2 modalities, 6 regimes, Duplex) | `fff58cd3af01f6e9` |
| `results_codec/TORIC_CODEC_v3_4_0_REPORT.md` | Auto-generated audit report & firewall | `d6e73ed32155ede8` |
| `results_codec/fig_C1_toric_codec_v3_4_0_pareto_dosimeter.png` | Publication 300-DPI 4-panel figure (Figure 1) | `b0fe98927ca9619f` |
| `results_codec/fig_C2_toric_codec_v3_4_0_duplex_mirror.png` | Publication 300-DPI 2-panel Duplex figure (Figure 2) | `c3dd7a5a6ec1fc94` |

---

## Citation

~~~bibtex
@misc{logvinovich2026toricv4,
  author       = {Logvinovich, Victor and Perez, Jean-Claude},
  title        = {Self-Clocking Klein V4 Toric DNA Storage: Transition-Immune Archival Encoding, Duplex Steric-Parity Erasure Doubling, and Reference-Free Somatic Mutagenesis Dosimetry in Living Cells},
  year         = {2026},
  month        = dec,
  version      = {3.4.0},
  publisher    = {GitHub},
  howpublished = {\url{https://github.com/Dr-Logvinovich/toric-v4-dna-storage}}
}
~~~

## License

Released under the **MIT License** — see [`LICENSE`](LICENSE) for details.
