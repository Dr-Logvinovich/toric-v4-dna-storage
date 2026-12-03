# Self-Clocking Klein $V_4$ Toric DNA Storage (`v3.4.0`)

**Transition-Immune Archival Encoding, Duplex Steric-Parity Erasure Doubling ($2t + e \le d_{\min} - 1$), and Reference-Free Somatic Mutagenesis Dosimetry in Living Cells**

**Authors:** Victor Logvinovich & Jean-Claude Perez (December 2026)  
**Preprint / Manuscript:** `toric_codec.pdf` (LaTeX source: `toric_codec.tex`)

---

## Overview

Conventional *in vivo* DNA storage systems—including multi-clone composite-letter architectures (e.g., 10-ary IUPAC `DNA CODEC`, *Nat. Commun.*, 2026) and standard 2-bit codes—treat all single-nucleotide substitutions symmetrically. In dividing human cells, however, somatic mutagenesis is overwhelmingly dominated by purine/pyrimidine-preserving **transitions** ($\text{C}\leftrightarrow\text{T}$, $\text{G}\leftrightarrow\text{A}$) driven by spontaneous 5mC deamination at CpG sites, UV photolesions, and APOBEC3 cytidine deaminases.

Using the exact orthogonal decomposition of the DNA alphabet $\Sigma = \{\text{A, C, G, T}\}$ under the **Klein four-group** $V_4 = \{\chi_{\mathrm{SW}}, \chi_{\mathrm{RY}}, \chi_{\mathrm{KM}}\}$, this repository implements a deterministic, **Zero-RNG** (`free_parameters = 0`) single-clone cellular archive:

1. **Transition-Immune Steric Data Channel ($\chi_{\mathrm{RY}}$):** Logical bits are protected by **Perfect Binary Golay $[23, 12, 7]$** ($t = 3$) or primitive **BCH$[63, 24, 15]$** ($t = 7$) with SHA-256 CTR coset whitening and embedded CRC-32, incurring **zero bit flips** under arbitrary $\text{C}\leftrightarrow\text{T}$ and $\text{G}\leftrightarrow\text{A}$ transition storms.
2. **Unimprovable Mirror-Self-Dual Biological Armor ($\chi_{\mathrm{SW}}$):** A 15-state irreducible Viterbi compiler ($C = 1.6462\text{ bits/nt}$, zero bit-stuffing) enforces $\mathrm{CpG} = 0$, $\mathrm{APOBEC3\ (TCW/WGA)} = 0$, and $\mathrm{MaxRun} \le 2$ simultaneously on **both Watson and Crick strands** ($\mathrm{RC}(\mathcal{L}_{\mathrm{armor}}^{(2)}) = \mathcal{L}_{\mathrm{armor}}^{(2)}$).
3. **Duplex Steric-Parity Erasure Doubling ($2t + e \le d_{\min} - 1$):** In duplex sequencing reads, wobble transitions ($\text{G:T}, \text{A:C}$) cause **0 errors and 0 erasures**, while single-strand transversions ($\text{R:R}, \text{Y:Y}$) register as **located erasures**, doubling Golay $[23, 12, 7]$ from $t = 3$ to $e = 6$ transversions per block (and BCH$[63, 24, 15]$ from $t = 7$ to $e = 14$) at zero extra synthesized DNA.
4. **Reference-Free Molecular Black-Box Recorder:** Deterministic reconstruction of the initial $t = 0$ sequence $x_0$ without any stored wild-type reference certifies decoding via CRC-32 and extracts exact 96-channel COSMIC spectra, UV doublets ($\text{CC}>\text{TT}$), transcriptional strand-repair bias (TC-NER), and mean hydrogen-bond shift $\Delta\mathrm{SW}$.

---

## Repository Structure

| File / Directory | Description |
| :--- | :--- |
| `toric_dna_codec_benchmark.py` | Main **v3.4.0** Zero-RNG benchmark suite (`24/24` formal algebraic, mirror & duplex proofs; Tracks `C0–C6`). |
| `onco_torus_probe.py` | Companion **v1.2.4** Klein $V_4$ somatic mutagenesis & genetic-code chiral diode engine (`40/40` proofs; Tracks `O0–O15`). |
| `hiv_torus_engine.py` | Verified Klein $V_4$, degree-6 finite-dose polynomial, and exact statistical core. |
| `toric_codec.pdf` / `toric_codec.tex` | Full manuscript PDF and publication LaTeX source. |
| `results_codec/` | Clean-room outputs sealed by SHA-256 digests (`TORIC_CODEC_FULL_RUN_LOG.txt`, `TORIC_CODEC_v3_4_0_REPORT.md`, `toric_codec_v3_4_0_results.json`, `toric_codec_verification_receipt.json`, and 300-DPI Figures 1 & 2). |

---

## Quick Start (Clean-Room Reproduction)

Requires **Python 3.9+** and `numpy` (plus `matplotlib` for 300-DPI figure generation):

```bash
pip install numpy matplotlib
python3 toric_dna_codec_benchmark.py
```

On the first run, the engine automatically bootstraps and verifies **60 canonical human RefSeq coding genes** (NCBI E-utilities) and **20,400 hg38-verified somatic SNVs** across **16 live NCI GDC TCGA cohorts** (Ensembl REST API), runs all `24/24` formal proofs, and reproduces all tables and 300-DPI figures (~55 s on cached subsequent runs).

## License

Released under the **MIT License** (see `LICENSE`).
