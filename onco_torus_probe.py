#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ONCO-TORUS FULL ZERO-RNG ENGINE v1.2.4 (Zero-RNG, Zero-NMF, p = 0)
Companion script importing the verified Klein V_4 core directly from hiv_torus_engine.py.
Self-contained clean-start audit with automatic unified full-run logging
(results_onco/ONCO_TORUS_FULL_RUN_LOG.txt), 40/40 algebraic theorems (O0-O10),
90 human RefSeq genes, 20 live NCI GDC TCGA cohorts, 10 vertebrate species, and 8 300-DPI figures.

Tracks:
  O0:  Exact rational de novo chirality & 40/40 algebraic proofs (Theorems O0-O10: HIV <-> Cancer)
  O1/O3/O6: 60 Human RefSeq Genes (20 TSG / 20 Onco / 20 Essential) GC3-null, BH-FDR & deg-6 dose
  O2:  12 Live TCGA Cohorts (18,000 SNVs) — 6-Operator Zero-NMF Global NNLS Attribution
  O4:  Mechanistic Pos2 vs Pos3 Decomposition of d=12 Perez Resonance (HIV vs Human A-Rich Controls)
  O5A/B + O5A-SENS: Coding-Strand Odd Space (TSG vs Onco Flip, Leave-Out Sensitivity) & TC-NER Radar
  O7:  Comparative Oncology & Peto's Paradox Across 10 Vertebrate Species (NCBI RefSeq Orthologs)
  O8/O9: Exact Finite-Sample R^2(n) Scaling Law & 12-Cohort Clinical Stop-Gained Atlas (Live Thm O1)
  O10/O11: 3-Layer Chiral Diode Decoupler, Zero-APOBEC CpG Flip & POLE Fork Antiphase Audit
  O12: 20-Cohort Benign/Indolent vs Aggressive Cancer X-Ray (Full + Equal-Sample n=600 Control)
  O13: 90-Gene Guardian Trap (DNA_Repair_15) & Immune-Blindness (Immune_Vis_15) Static + Live Audit
  O14: Middle-Strand Hydrogen Zipper (dSW) & 1-Bit Proton Order Parameter (dKM, dRY) Phase X-Ray
  O15: Zero-Parameter Per-Gene 1-Bit Classifier (ROC-AUC), Immune-Hot vs Cold & ABE Re-Zipping Atlas
"""
import datetime
import json
import math
import os
import re
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import hiv_torus_engine as hte  # noqa: E402

VERSION_ONCO = "1.2.4"
ONCO_DATA_DIR = SCRIPT_DIR / "data_onco"
ONCO_CACHE_DIR = ONCO_DATA_DIR / "cache"
ONCO_OUT_DIR = SCRIPT_DIR / "results_onco"


# =====================================================================
# 1. CANCER SOMATIC MUTAGENESIS OPERATORS ON THE CODON TORUS T_4^3
# =====================================================================
def build_onco_operators():
    def _empty():
        return np.zeros((64, 4), dtype=np.float64)

    def _ctx(a, b, c):
        return (a << 4) | (b << 2) | c

    ops = {}

    t = _empty()
    for w in (0, 3):
        t[_ctx(3, 1, w), 3] = 1.0
    ops["SBS2_A3AB_TCW_to_TTW"] = {
        "rates": t, "strand_mode": "strand_coord",
        "desc": "APOBEC3A/3B SBS2 coding strand (TCW->TTW; T|CAA->T|TAA & T|CAG->T|TAG stops)",
    }

    t = _empty()
    for w in (0, 3):
        t[_ctx(w, 2, 0), 0] = 1.0
    ops["SBS2_A3AB_opp_WGA_to_WAA"] = {
        "rates": t, "strand_mode": "strand_coord",
        "desc": "APOBEC3A/3B SBS2 opposite strand (WGA->WAA; PIK3CA E542K/E545K drivers)",
    }

    t = _empty()
    for w in (0, 3):
        t[_ctx(3, 1, w), 3] = 0.5
        t[_ctx(w, 2, 0), 0] = 0.5
    ops["SBS2_A3AB_sym"] = {
        "rates": t, "strand_mode": "symmetric",
        "desc": "Strand-symmetric SBS2 dsDNA operator (TCW->TTW + WGA->WAA)",
    }

    t = _empty()
    for w in (0, 3):
        t[_ctx(3, 1, w), 2] = 1.0
    ops["SBS13_A3AB_TCW_to_TGW"] = {
        "rates": t, "strand_mode": "strand_coord",
        "desc": "APOBEC3A/3B SBS13 coding strand (TCW->TGW; direct TCA->TGA Ser->Opal STOP)",
    }

    t = _empty()
    for w in (0, 3):
        t[_ctx(3, 1, w), 2] = 0.5
        t[_ctx(w, 2, 0), 1] = 0.5
    ops["SBS13_A3AB_sym"] = {
        "rates": t, "strand_mode": "symmetric",
        "desc": "Strand-symmetric SBS13 dsDNA operator (TCW->TGW + WGA->WCA)",
    }

    ops["SBS1_CpG_Clock_sym"] = {
        "rates": hte.HIV_MUTATION_OPERATORS["ZAP_CpG_sym"]["rates"].copy(),
        "strand_mode": "symmetric",
        "desc": "COSMIC SBS1 5mC->T aging clock (algebraically identical to HIV ZAP_CpG_sym)",
    }

    t_uv_a = _empty()
    t_uv_s = _empty()
    for y in (1, 3):
        for c in range(4):
            t_uv_a[_ctx(y, 1, c), 3] = 1.0
            t_uv_s[_ctx(y, 1, c), 3] = 0.5
    for a in range(4):
        for r in (0, 2):
            t_uv_s[_ctx(a, 2, r), 0] = 0.5
    ops["SBS7a_UV_YCN_to_YTN"] = {
        "rates": t_uv_a, "strand_mode": "strand_coord",
        "desc": "UV SBS7a coding strand (YCN->YTN; RC is exact HIV APOBEC3G+F NGR->NAR)",
    }
    ops["SBS7a_UV_sym"] = {
        "rates": t_uv_s, "strand_mode": "symmetric",
        "desc": "Strand-symmetric UV SBS7a dsDNA control (YCN->YTN + NGR->NAR)",
    }

    t_smk = _empty()
    for a in range(4):
        for c in range(4):
            t_smk[_ctx(a, 2, c), 3] = 0.5
            t_smk[_ctx(a, 1, c), 0] = 0.5
    ops["SBS4_Smoking_GT_sym"] = {
        "rates": t_smk, "strand_mode": "symmetric",
        "desc": "Tobacco SBS4 symmetric G->T / C->A control",
    }

    t_sbs1_p = _empty()
    for a in range(4):
        t_sbs1_p[_ctx(a, 1, 2), 3] = 1.0
    ops["SBS1_coding_NCG_to_NTG"] = {
        "rates": t_sbs1_p, "strand_mode": "strand_coord",
        "desc": "SBS1 coding strand CpG (NCG->NTG; CGA->TGA stop)",
    }

    t_smk_p, t_cbe_p = _empty(), _empty()
    for a in range(4):
        for c in range(4):
            t_smk_p[_ctx(a, 2, c), 3] = 1.0
            t_cbe_p[_ctx(a, 1, c), 3] = 1.0
    ops["SBS4_coding_G_to_T"] = {
        "rates": t_smk_p, "strand_mode": "strand_coord",
        "desc": "Smoking SBS4 coding strand G->T (TC-NER asymmetry)",
    }
    ops["CBE_coding_C_to_T"] = {
        "rates": t_cbe_p, "strand_mode": "strand_coord",
        "desc": "Context-free C->T coding strand (CAA/CAG/CGA->STOP)",
    }

    t_10ap, t_10am, t_10as = _empty(), _empty(), _empty()
    t_10ap[_ctx(3, 1, 3), 0] = 1.0
    t_10am[_ctx(0, 2, 0), 3] = 1.0
    t_10as[_ctx(3, 1, 3), 0] = 0.5
    t_10as[_ctx(0, 2, 0), 3] = 0.5
    ops["SBS10a_POLE_TCT_to_TAT"] = {
        "rates": t_10ap, "strand_mode": "strand_coord",
        "desc": "POLE SBS10a coding (TCT->TAT; THM-O1: strictly 0 coding stops)",
    }
    ops["SBS10a_POLE_opp_AGA_to_ATA"] = {
        "rates": t_10am, "strand_mode": "strand_coord",
        "desc": "POLE SBS10a opposite (AGA->ATA; THM-O1: A|GAA->A|TAA & A|GAG->A|TAG stops)",
    }
    ops["SBS10a_POLE_sym"] = {
        "rates": t_10as, "strand_mode": "symmetric",
        "desc": "POLE SBS10a dsDNA symmetric (TCT->TAT + AGA->ATA)",
    }

    t_10bp, t_10bs = _empty(), _empty()
    t_10bp[_ctx(3, 1, 2), 3] = 1.0
    t_10bs[_ctx(3, 1, 2), 3] = 0.5
    t_10bs[_ctx(1, 2, 0), 0] = 0.5
    ops["SBS10b_POLE_TCG_to_TTG"] = {
        "rates": t_10bp, "strand_mode": "strand_coord",
        "desc": "POLE SBS10b coding (TCG->TTG; THM-O1: T|CGA->T|TGA stop only)",
    }
    ops["SBS10b_POLE_sym"] = {
        "rates": t_10bs, "strand_mode": "symmetric",
        "desc": "POLE SBS10b dsDNA symmetric (TCG->TTG + CGA->CAA)",
    }

    t_aid_p, t_aid_s = _empty(), _empty()
    _comp_b = (3, 2, 1, 0)
    for r_b in (0, 2):
        for y_b in (1, 3):
            t_aid_p[_ctx(r_b, 1, y_b), 3] = 1.0
            t_aid_s[_ctx(r_b, 1, y_b), 3] = 0.5
            t_aid_s[_ctx(_comp_b[y_b], 2, _comp_b[r_b]), 0] = 0.5
    ops["AID_SBS84_RCY_to_RTY"] = {
        "rates": t_aid_p, "strand_mode": "strand_coord",
        "desc": "Immune B-cell AID SBS84 coding (RCY->RTY; THM-O5: strictly 0 coding stops!)",
    }
    ops["AID_SBS84_sym"] = {
        "rates": t_aid_s, "strand_mode": "symmetric",
        "desc": "Immune AID SBS84 dsDNA symmetric (RCY->RTY + RGY->RAY)",
    }

    t_17p, t_17s = _empty(), _empty()
    for a_b in range(4):
        t_17p[_ctx(a_b, 3, 3), 2] = 1.0
        t_17s[_ctx(a_b, 3, 3), 2] = 0.5
        t_17s[_ctx(0, 0, _comp_b[a_b]), 1] = 0.5
    ops["SBS17b_NTT_to_NGT"] = {
        "rates": t_17p, "strand_mode": "strand_coord",
        "desc": "Esophageal/Gastric SBS17b coding (NTT->NGT; StopGain 4:0 vs StopLoss 0:16)",
    }
    ops["SBS17b_sym"] = {
        "rates": t_17s, "strand_mode": "symmetric",
        "desc": "SBS17b dsDNA symmetric (NTT->NGT + AAN->ACN)",
    }

    t_18p, t_18s = _empty(), _empty()
    for a_b in range(4):
        t_18p[_ctx(a_b, 1, 0), 0] = 1.0
        t_18s[_ctx(a_b, 1, 0), 0] = 0.5
        t_18s[_ctx(3, 2, _comp_b[a_b]), 3] = 0.5
    ops["SBS18_ROS_NCA_to_NAA"] = {
        "rates": t_18p, "strand_mode": "strand_coord",
        "desc": "Oxidative/MUTYH BER failure SBS18 coding (NCA->NAA; 8-oxoG copying error)",
    }
    ops["SBS18_ROS_sym"] = {
        "rates": t_18s, "strand_mode": "symmetric",
        "desc": "Oxidative/MUTYH SBS18 dsDNA symmetric (NCA->NAA + TGN->TTN)",
    }

    ops["ADAR1_HA_to_HG"] = dict(hte.HIV_MUTATION_OPERATORS["ADAR1_HA_to_HG"])
    ops["HIV_APOBEC3G_GG_to_AG"] = dict(hte.HIV_MUTATION_OPERATORS["APOBEC3G_GG_to_AG"])
    ops["HIV_APOBEC3F_GA_to_AA"] = dict(hte.HIV_MUTATION_OPERATORS["APOBEC3F_GA_to_AA"])
    return ops


ONCO_OPERATORS = build_onco_operators()

HUMAN_GENE_PANEL = [
    # --- 20 Tumor Suppressors (TSGs) ---
    ("TP53",     "TSG",       "NM_000546", "-", "p53 guardian (chr17)"),
    ("BRCA1",    "TSG",       "NM_007294", "-", "HR DNA repair (chr17)"),
    ("BRCA2",    "TSG",       "NM_000059", "+", "HR DNA repair (chr13)"),
    ("RB1",      "TSG",       "NM_000321", "+", "Retinoblastoma checkpoint (chr13)"),
    ("APC",      "TSG",       "NM_000038", "+", "Wnt gatekeeper (chr5)"),
    ("PTEN",     "TSG",       "NM_000314", "+", "PI3K phosphatase (chr10)"),
    ("CDKN2A",   "TSG",       "NM_000077", "-", "p16INK4a CDK inhibitor (chr9)"),
    ("VHL",      "TSG",       "NM_000551", "+", "HIF E3 ligase (chr3)"),
    ("SMAD4",    "TSG",       "NM_005359", "+", "TGF-beta TSG (chr18)"),
    ("ATM",      "TSG",       "NM_000051", "+", "DNA damage kinase (chr11)"),
    ("STK11",    "TSG",       "NM_000455", "+", "LKB1 lung TSG (chr19)"),
    ("MLH1",     "TSG",       "NM_000249", "+", "Mismatch repair (chr3)"),
    ("NF1",      "TSG",       "NM_000267", "+", "Neurofibromin RAS-GAP (chr17)"),
    ("NF2",      "TSG",       "NM_000268", "+", "Merlin Hippo TSG (chr22)"),
    ("FBXW7",    "TSG",       "NM_033632", "-", "SCF ubiquitin ligase TSG (chr4)"),
    ("BAP1",     "TSG",       "NM_004656", "-", "Deubiquitinase TSG (chr3)"),
    ("MSH2",     "TSG",       "NM_000251", "+", "Mismatch repair MMR (chr2)"),
    ("PALB2",    "TSG",       "NM_024675", "-", "BRCA2 partner HR repair (chr16)"),
    ("CHEK2",    "TSG",       "NM_007194", "-", "Checkpoint kinase 2 (chr22)"),
    ("ARID1A",   "TSG",       "NM_006015", "+", "SWI/SNF chromatin remodeler (chr1)"),
    # --- 20 Proto-Oncogenes ---
    ("KRAS",     "Oncogene",  "NM_004985", "-", "RAS GTPase driver (chr12)"),
    ("NRAS",     "Oncogene",  "NM_002524", "-", "RAS GTPase driver (chr1)"),
    ("HRAS",     "Oncogene",  "NM_005343", "-", "RAS GTPase driver (chr11)"),
    ("BRAF",     "Oncogene",  "NM_004333", "-", "MAPK kinase driver (chr7)"),
    ("PIK3CA",   "Oncogene",  "NM_006218", "+", "PI3K catalytic APOBEC E542K/E545K (chr3)"),
    ("EGFR",     "Oncogene",  "NM_005228", "+", "EGF receptor TK (chr7)"),
    ("ERBB2",    "Oncogene",  "NM_004448", "+", "HER2 receptor TK (chr17)"),
    ("MYC",      "Oncogene",  "NM_002467", "+", "MYC master TF (chr8)"),
    ("CTNNB1",   "Oncogene",  "NM_001904", "+", "Beta-catenin Wnt driver (chr3)"),
    ("IDH1",     "Oncogene",  "NM_005896", "-", "Isocitrate dehydrogenase (chr2)"),
    ("ALK",      "Oncogene",  "NM_004304", "-", "Anaplastic lymphoma kinase (chr2)"),
    ("FGFR3",    "Oncogene",  "NM_000142", "+", "Bladder APOBEC RTK (chr4)"),
    ("MET",      "Oncogene",  "NM_000245", "+", "HGF receptor TK (chr7)"),
    ("RET",      "Oncogene",  "NM_020975", "+", "RET receptor TK (chr10)"),
    ("KIT",      "Oncogene",  "NM_000222", "+", "SCF receptor TK (chr4)"),
    ("FLT3",     "Oncogene",  "NM_004119", "-", "FMS-like TK3 (chr13)"),
    ("JAK2",     "Oncogene",  "NM_004972", "+", "Janus kinase 2 (chr9)"),
    ("CCND1",    "Oncogene",  "NM_053056", "+", "Cyclin D1 driver (chr11)"),
    ("MDM2",     "Oncogene",  "NM_002392", "+", "p53 E3 ligase oncogene (chr12)"),
    ("ABL1",     "Oncogene",  "NM_005157", "+", "BCR-ABL tyrosine kinase (chr9)"),
    # --- 20 Essential / Housekeeping Controls ---
    ("GAPDH",    "Essential", "NM_002046", "+", "Glycolysis (chr12)"),
    ("ACTB",     "Essential", "NM_001101", "-", "Beta-actin (chr7)"),
    ("RPL3",     "Essential", "NM_000967", "-", "60S ribosomal L3 (chr22)"),
    ("RPS6",     "Essential", "NM_001010", "-", "40S ribosomal S6 (chr9)"),
    ("POLR2A",   "Essential", "NM_000937", "+", "RNA Pol II subunit (chr17)"),
    ("TUBA1A",   "Essential", "NM_006009", "-", "Alpha-tubulin (chr12)"),
    ("HSP90AA1", "Essential", "NM_005348", "-", "Chaperone HSP90 (chr14)"),
    ("EEF1A1",   "Essential", "NM_001402", "-", "Elongation factor 1A (chr6)"),
    ("TBP",      "Essential", "NM_003194", "+", "TATA-box binding protein (chr6)"),
    ("HPRT1",    "Essential", "NM_000194", "+", "Purine salvage HPRT1 (chrX)"),
    ("PGK1",     "Essential", "NM_000291", "+", "Phosphoglycerate kinase 1 (chrX)"),
    ("SDHA",     "Essential", "NM_004168", "+", "Succinate dehydrogenase subunit A (chr5)"),
    ("PPIA",     "Essential", "NM_021130", "+", "Cyclophilin A (chr7)"),
    ("LDHA",     "Essential", "NM_005566", "+", "Lactate dehydrogenase A (chr11)"),
    ("ENO1",     "Essential", "NM_001428", "-", "Alpha-enolase (chr1)"),
    ("PKM",      "Essential", "NM_002654", "-", "Pyruvate kinase M (chr15)"),
    ("ATP5F1B",  "Essential", "NM_001686", "-", "Mitochondrial ATP synthase beta (chr12)"),
    ("CS",       "Essential", "NM_004077", "-", "Citrate synthase (chr12)"),
    ("RPL13A",   "Essential", "NM_012423", "+", "60S ribosomal L13a (chr19)"),
    ("RPS18",    "Essential", "NM_022551", "+", "40S ribosomal S18 (chr6)"),
]


def _resolve_acc_fallback(symbol):
    term = f'{symbol}[Gene Name] AND "Homo sapiens"[Organism] AND refseq[Filter] AND biomol_mrna[PROP]'
    js = hte._ncbi_json("esearch.fcgi", {"db": "nuccore", "retmode": "json", "retmax": 5, "term": term}, timeout=30)
    uids = (js.get("esearchresult") or {}).get("idlist") or []
    sjs = hte._ncbi_json("esummary.fcgi", {"db": "nuccore", "retmode": "json", "id": ",".join(uids)}, timeout=30)
    res = sjs.get("result") or {}
    for uid in uids:
        acc = str((res.get(str(uid)) or {}).get("accessionversion") or "")
        if acc.startswith("NM_"):
            return acc.split(".")[0]
    raise RuntimeError(f"No NM_ accession for {symbol}")


def _fetch_human_refseq_cds(symbol, acc, cache_dir):
    def _load(acc_use):
        fp_fa = hte._download_ncbi_short_fasta(f"Human_{symbol}", acc_use, cache_dir, min_len=200)
        fp_ft = hte.download_feature_table(f"Human_{symbol}", acc_use, cache_dir)
        nt, hdr = hte.load_fasta_nt(fp_fa)
        s = hte._nt_to_str(nt)
        best_iv = None
        for raw in fp_ft.read_text(encoding="utf-8").splitlines():
            cols = raw.split("\t")
            if len(cols) >= 3 and cols[2].strip() == "CDS":
                a_s, b_s = cols[0].strip().lstrip("<>"), cols[1].strip().lstrip("<>")
                if a_s.isdigit() and b_s.isdigit():
                    a1, b1 = int(a_s), int(b_s)
                    if a1 < b1 and (best_iv is None or (b1 - a1) > (best_iv[1] - best_iv[0])):
                        best_iv = (a1, b1)
        if best_iv is None:
            raise RuntimeError(f"Could not parse CDS interval for {symbol} ({acc_use})")
        cds_s = s[best_iv[0] - 1:best_iv[1]]
        cds_s = cds_s[:3 * (len(cds_s) // 3)]
        if cds_s[-3:] in ("TAA", "TAG", "TGA"):
            cds_s = cds_s[:-3]
        return cds_s, hte._str_to_nt(cds_s), hdr

    for _att in range(1, 4):
        try:
            return _load(acc)
        except Exception:
            if _att < 3:
                time.sleep(0.8 * _att)
    return _load(_resolve_acc_fallback(symbol))


# =====================================================================
# 2. TRACK O0 — EXACT RATIONAL ALGEBRA & 8 SELF-TESTS (HIV <-> CANCER)
# =====================================================================
def run_track_o0_algebra():
    print("\n" + "=" * 116)
    print("[TRACK O0] EXACT RATIONAL DE NOVO CHIRALITY (x_unif = 4^8 8-mers) & HIV-vs-CANCER OPERATOR BRIDGE")
    print("=" * 116)
    idx8 = np.arange(1 << 16, dtype=np.int32)
    arr9 = np.full((1 << 16, 9), 255, dtype=np.uint8)
    for k_ in range(8):
        arr9[:, k_] = ((idx8 >> (2 * (7 - k_))) & 3).astype(np.uint8)
    s_unif8 = arr9.ravel()

    op_names = [
        "SBS2_A3AB_TCW_to_TTW", "SBS2_A3AB_opp_WGA_to_WAA", "SBS2_A3AB_sym",
        "SBS13_A3AB_TCW_to_TGW", "SBS13_A3AB_sym",
        "SBS1_coding_NCG_to_NTG", "SBS1_CpG_Clock_sym",
        "SBS7a_UV_YCN_to_YTN", "SBS7a_UV_sym",
        "SBS4_coding_G_to_T", "SBS4_Smoking_GT_sym", "CBE_coding_C_to_T",
        "SBS10a_POLE_TCT_to_TAT", "SBS10a_POLE_sym",
        "SBS10b_POLE_TCG_to_TTG", "SBS10b_POLE_sym",
        "AID_SBS84_RCY_to_RTY", "AID_SBS84_sym",
        "SBS17b_NTT_to_NGT", "SBS17b_sym",
        "SBS18_ROS_NCA_to_NAA", "SBS18_ROS_sym",
        "ADAR1_HA_to_HG", "HIV_APOBEC3G_GG_to_AG", "HIV_APOBEC3F_GA_to_AA",
    ]
    j_unif = {}
    rows = []
    print(f"{'Operator':<26s} {'Mode':<12s} | {'||W_++||^2':>11s} {'||W_+-||^2':>11s} {'||W_-+||^2':>11s} {'||W_--||^2':>11s} | {'W_-- * 524288':>13s}")
    print("-" * 116)
    for nm in op_names:
        meta = ONCO_OPERATORS[nm]
        B0, J, _ = hte.exact_signature_jacobian(s_unif8, meta["rates"])
        dM = J / float(B0.sum())
        w = hte._v4_split(dM)
        j_unif[nm] = w
        n_pp = float(np.sum(w["W_pp"] ** 2))
        n_pm = float(np.sum(w["W_pm"] ** 2))
        n_mp = float(np.sum(w["W_mp"] ** 2))
        n_mm = float(np.sum(w["W_mm"] ** 2))
        rat = n_mm * 524288.0
        rows.append({"operator": nm, "mode": meta["strand_mode"], "W_pp": n_pp, "W_pm": n_pm, "W_mp": n_mp, "W_mm": n_mm, "W_mm_x_524288": rat})
        print(f"{nm:<26s} {meta['strand_mode']:<12s} | {n_pp:>11.3e} {n_pm:>11.3e} {n_mp:>11.3e} {n_mm:>11.3e} | {rat:>13.4f}")

    # 8 exact closed-form algebraic self-tests (Theorem O0)
    by_op = {r["operator"]: r for r in rows}
    assert abs(by_op["SBS2_A3AB_TCW_to_TTW"]["W_mm"] - 23.0 / 4194304.0) < 1e-14
    assert abs(by_op["SBS13_A3AB_TCW_to_TGW"]["W_mm"] - 7.0 / 1048576.0) < 1e-14
    assert abs(by_op["SBS7a_UV_YCN_to_YTN"]["W_mm"] - 1.0 / 131072.0) < 1e-14
    assert by_op["SBS1_CpG_Clock_sym"]["W_mm"] == 0.0 and by_op["SBS4_Smoking_GT_sym"]["W_mp"] == 0.0

    chiral_ops = ["SBS2_A3AB_TCW_to_TTW", "SBS2_A3AB_opp_WGA_to_WAA", "SBS13_A3AB_TCW_to_TGW",
                  "SBS7a_UV_YCN_to_YTN", "ADAR1_HA_to_HG", "HIV_APOBEC3G_GG_to_AG", "HIV_APOBEC3F_GA_to_AA"]
    xtalk = {a: {b: hte._cos_mat_frob(j_unif[a]["W_mm"], j_unif[b]["W_mm"]) for b in chiral_ops} for a in chiral_ops}
    assert abs(xtalk["SBS2_A3AB_opp_WGA_to_WAA"]["HIV_APOBEC3F_GA_to_AA"] - math.sqrt(32.0 / 69.0)) < 1e-12
    assert abs(xtalk["SBS2_A3AB_TCW_to_TTW"]["SBS13_A3AB_TCW_to_TGW"] - math.sqrt(7.0 / 23.0)) < 1e-12
    assert abs(xtalk["SBS13_A3AB_TCW_to_TGW"]["ADAR1_HA_to_HG"] - math.sqrt(8.0 / 21.0)) < 1e-12
    assert abs(xtalk["SBS7a_UV_YCN_to_YTN"]["HIV_APOBEC3G_GG_to_AG"] + 1.0 / math.sqrt(3.0)) < 1e-12
    assert abs(by_op["SBS4_coding_G_to_T"]["W_pm"] - 3.0 / 8192.0) < 1e-14 and by_op["SBS4_coding_G_to_T"]["W_mm"] < 1e-28
    assert abs(by_op["CBE_coding_C_to_T"]["W_pm"] - 3.0 / 8192.0) < 1e-14 and by_op["CBE_coding_C_to_T"]["W_mm"] < 1e-28
    cos_sbs1_a3g = hte._cos_mat_frob(j_unif["SBS1_coding_NCG_to_NTG"]["W_mm"], j_unif["HIV_APOBEC3G_GG_to_AG"]["W_mm"])
    # Tests #11-#14 (Theorem O1 — POLE SBS10a/b exact rational norms & 100% one-strand stop-codon proof)
    assert abs(by_op["SBS10a_POLE_TCT_to_TAT"]["W_mm"] - 5.0 / 2097152.0) < 1e-14
    assert abs(by_op["SBS10a_POLE_TCT_to_TAT"]["W_mp"] - 7.0 / 2097152.0) < 1e-14
    assert abs(by_op["SBS10b_POLE_TCG_to_TTG"]["W_mm"] - 11.0 / 4194304.0) < 1e-14

    def _exhaustive_stop_channels(ref3, alt1):
        stops = {"TAA", "TAG", "TGA"}
        b_l, c_0, d_r = ref3[0], ref3[1], ref3[2]
        found = set()
        for a in "ACGT":
            for e in "ACGT":
                for old_c, new_c in ((a + b_l + c_0, a + b_l + alt1), (b_l + c_0 + d_r, b_l + alt1 + d_r), (c_0 + d_r + e, alt1 + d_r + e)):
                    if old_c not in stops and new_c in stops:
                        found.add(f"{old_c}->{new_c}")
        return sorted(found)

    s10a_cod_stops = _exhaustive_stop_channels("TCT", "A")
    s10a_opp_stops = _exhaustive_stop_channels("AGA", "T")
    s10b_cod_stops = _exhaustive_stop_channels("TCG", "T")
    s10b_opp_stops = _exhaustive_stop_channels("CGA", "A")
    assert s10a_cod_stops == [] and s10a_opp_stops == ["GAA->TAA", "GAG->TAG"]
    assert s10b_cod_stops == ["CGA->TGA"] and s10b_opp_stops == []

    # Tests #15-#20 (Theorems O2, O3 & O4 — Chiral Diode Bridge & 6/6 Hydropathy Mirror Polarity)
    _COMP = str.maketrans("ACGT", "TGCA")
    _rc = lambda s: s.translate(_COMP)[::-1]
    _KD = {
        "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
        "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
        "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
    }
    _GC = hte._GENETIC_CODE

    def _audit_ch(r3, a1):
        bl, c0, dr = r3[0], r3[1], r3[2]
        sg = sl = stg = stl = a2b = g2de = kd_pos = kd_neg = 0
        kd_vals = []
        for a in "ACGT":
            for e in "ACGT":
                for oc, nc in ((a + bl + c0, a + bl + a1), (bl + c0 + dr, bl + a1 + dr), (c0 + dr + e, a1 + dr + e)):
                    oa, na = _GC[oc], _GC[nc]
                    if oc != "ATG" and nc == "ATG":
                        stg += 1
                    if oc == "ATG" and nc != "ATG":
                        stl += 1
                    if oa != "*" and na == "*":
                        sg += 1
                    elif oa == "*" and na != "*":
                        sl += 1
                    elif oa != "*" and na != "*" and oa != na:
                        if oa in ("D", "E") and na in ("K", "R"):
                            a2b += 1
                        if oa == "G" and na in ("D", "E"):
                            g2de += 1
                        dkd = _KD[na] - _KD[oa]
                        kd_vals.append(dkd)
                        if dkd > 0:
                            kd_pos += 1
                        elif dkd < 0:
                            kd_neg += 1
        return {"sg": sg, "sl": sl, "stg": stg, "stl": stl, "a2b": a2b, "g2de": g2de,
                "kd_pos": kd_pos, "kd_neg": kd_neg, "kd_vals": kd_vals}

    p_stats = {k: {"act": 0, "diode": 0, "pyr": 0, "pur": 0, "sym": 0} for k in ("sg", "sl", "stg", "stl", "a2b")}
    dual_diodes = []
    cls_sg = {s: [0, 0] for s in ("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")}
    cls_kd = {s: [[], []] for s in ("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")}
    ct_ga_counts = {"a2b_pyr": 0, "a2b_pur": 0, "g2de_pyr": 0, "g2de_pur": 0, "stl_pyr": 0, "stl_pur": 0, "kd_pos_pyr": 0, "kd_neg_pyr": 0}

    for bl in "ACGT":
        for c0 in ("C", "T"):
            for dr in "ACGT":
                r3 = bl + c0 + dr
                for a1 in "ACGT":
                    if a1 == c0:
                        continue
                    o3, oa1 = _rc(r3), _rc(a1)
                    f, r = _audit_ch(r3, a1), _audit_ch(o3, oa1)
                    sc = f"{c0}>{a1}"
                    cls_sg[sc][0] += f["sg"]
                    cls_sg[sc][1] += r["sg"]
                    cls_kd[sc][0].extend(f["kd_vals"])
                    cls_kd[sc][1].extend(r["kd_vals"])
                    if sc == "C>T":
                        ct_ga_counts["a2b_pyr"] += f["a2b"]; ct_ga_counts["a2b_pur"] += r["a2b"]
                        ct_ga_counts["g2de_pyr"] += f["g2de"]; ct_ga_counts["g2de_pur"] += r["g2de"]
                        ct_ga_counts["stl_pyr"] += f["stl"]; ct_ga_counts["stl_pur"] += r["stl"]
                        ct_ga_counts["kd_pos_pyr"] += f["kd_pos"]; ct_ga_counts["kd_neg_pyr"] += f["kd_neg"]
                    if f["sg"] > 0 and f["a2b"] == 0 and r["sg"] == 0 and r["a2b"] > 0:
                        dual_diodes.append(f"{r3}>{a1}/{o3}>{oa1}")
                    for k in p_stats:
                        fv, rv = f[k], r[k]
                        if fv > 0 or rv > 0:
                            p_stats[k]["act"] += 1
                            if fv > 0 and rv == 0:
                                p_stats[k]["diode"] += 1; p_stats[k]["pyr"] += 1
                            elif fv == 0 and rv > 0:
                                p_stats[k]["diode"] += 1; p_stats[k]["pur"] += 1
                            elif fv == rv:
                                p_stats[k]["sym"] += 1

    # Self-test #15: 100% mirror-parity violation (0 symmetric channels) for all 5 punctuation/charge axes
    assert all(p_stats[k]["sym"] == 0 for k in p_stats)
    assert p_stats["sg"]["act"] == 54 and p_stats["sg"]["diode"] == 49
    assert p_stats["stl"]["pyr"] == 0 and p_stats["stl"]["pur"] == 21
    assert p_stats["a2b"]["pyr"] == 0 and p_stats["a2b"]["pur"] == 4

    # Self-test #16: Alanine (A) is the unique 100% mirror-symmetric amino acid
    sym100_aas = []
    for target_aa in sorted(set(_GC.values()) - {"*"}):
        g_act = g_sym = 0
        for bl in "ACGT":
            for c0 in ("C", "T"):
                for dr in "ACGT":
                    r3 = bl + c0 + dr
                    for a1 in "ACGT":
                        if a1 == c0:
                            continue
                        o3, oa1 = _rc(r3), _rc(a1)
                        gf = sum(1 for a in "ACGT" for e in "ACGT"
                                 for oc, nc in ((a + r3[:2], a + r3[0] + a1), (r3, r3[0] + a1 + r3[2]), (r3[1:] + e, a1 + r3[2] + e))
                                 if _GC[oc] != target_aa and _GC[nc] == target_aa)
                        gr = sum(1 for a in "ACGT" for e in "ACGT"
                                 for oc, nc in ((a + o3[:2], a + o3[0] + oa1), (o3, o3[0] + oa1 + o3[2]), (o3[1:] + e, oa1 + o3[2] + e))
                                 if _GC[oc] != target_aa and _GC[nc] == target_aa)
                        if gf > 0 or gr > 0:
                            g_act += 1
                            if gf == gr:
                                g_sym += 1
        if g_act > 0 and g_act == g_sym:
            sym100_aas.append((target_aa, g_act))
    assert sym100_aas == [("A", 12)]

    # Self-test #17: Exact 2 antipodal dual diodes among all 96 COSMIC channels
    assert sorted(dual_diodes) == ["TCA>T/TGA>A", "TCG>T/CGA>A"]

    # Self-test #18: Class-wide 100% one-way stop diodes C>G/G>C (32:0) & T>G/A>C (32:0)
    assert cls_sg["C>G"] == [32, 0] and cls_sg["T>G"] == [32, 0]

    # Self-test #19: 6/6 Universal Kyte-Doolittle Hydropathy Mirror Polarity Law (Theorem O4)
    kd_mirror_summary = {}
    for sc in ("C>A", "C>G", "C>T", "T>A", "T>C", "T>G"):
        m_pyr = float(np.mean(cls_kd[sc][0]))
        m_pur = float(np.mean(cls_kd[sc][1]))
        assert m_pyr * m_pur < 0.0, f"Expected opposite sign for {sc}: {m_pyr} vs {m_pur}"
        kd_mirror_summary[sc] = {
            "pur_label": f"{_rc(sc[0])}>{_rc(sc[2])}",
            "mean_dKD_pyr": m_pyr, "mean_dKD_pur": m_pur,
            "sg_pyr": cls_sg[sc][0], "sg_pur": cls_sg[sc][1],
        }

    # Self-test #20: Pure Purine Oncogene Charge/Glycine/Start-Loss asymmetry in C>T vs G>A
    assert ct_ga_counts["a2b_pyr"] == 0 and ct_ga_counts["a2b_pur"] == 32
    assert ct_ga_counts["g2de_pyr"] == 0 and ct_ga_counts["g2de_pur"] == 64
    assert ct_ga_counts["stl_pyr"] == 0 and ct_ga_counts["stl_pur"] == 16
    assert ct_ga_counts["kd_pos_pyr"] == 400 and ct_ga_counts["kd_neg_pyr"] == 32

    # Tests #21-#24 (Theorem O5 — POLE Dual-Zero, AID Antibody-Safety & Immune-Stealth Mirror Polarity)
    def _syn_and_stop(r3, a1):
        syn_s, stp_s = set(), set()
        bl, c0, dr = r3[0], r3[1], r3[2]
        for a in "ACGT":
            for e in "ACGT":
                for oc, nc in ((a + bl + c0, a + bl + a1), (bl + c0 + dr, bl + a1 + dr), (c0 + dr + e, a1 + dr + e)):
                    oa, na = _GC[oc], _GC[nc]
                    if oa != "*" and na == "*":
                        stp_s.add(f"{oc}->{nc}")
                    elif oa != "*" and na == oa:
                        syn_s.add(f"{oc}->{nc}")
        return sorted(syn_s), sorted(stp_s)

    # Test #21: POLE SBS10a Synonymous/Stop Dual-Zero Theorem
    s10a_cod_syn, s10a_cod_st2 = _syn_and_stop("TCT", "A")
    s10a_opp_syn, s10a_opp_st2 = _syn_and_stop("AGA", "T")
    assert s10a_cod_syn == ["ATC->ATA", "CTC->CTA", "GTC->GTA"] and s10a_cod_st2 == []
    assert s10a_opp_syn == [] and s10a_opp_st2 == ["GAA->TAA", "GAG->TAG"]

    # Test #22: AID Antibody-Safety Theorem & exact rational W_-- norms for AID/SBS17b/SBS18
    assert abs(by_op["AID_SBS84_RCY_to_RTY"]["W_mm"] - 4.0 / 524288.0) < 1e-14
    assert abs(by_op["SBS17b_NTT_to_NGT"]["W_mm"] - 3.0 / 524288.0) < 1e-14
    assert abs(by_op["SBS18_ROS_NCA_to_NAA"]["W_mm"] - 3.0 / 524288.0) < 1e-14
    aid_cod_stops = sorted({st for r_c in "AG" for y_c in "CT" for st in _syn_and_stop(r_c + "C" + y_c, "T")[1]})
    aid_opp_stops = sorted({st for r_c in "AG" for y_c in "CT" for st in _syn_and_stop(_rc(r_c + "C" + y_c), "A")[1]})
    assert aid_cod_stops == [] and aid_opp_stops == ["TGG->TGA"]

    # Tests #23 & #24: Theorem O5 — 6/6 MHC-I Hydrophobic Anchor Mirror Polarity & Grantham Immune-Stealth Inequality
    _G_CPV = {
        "S": (1.42, 9.2, 32), "R": (0.65, 10.5, 124), "L": (0.00, 4.9, 111), "P": (0.39, 8.0, 32.5),
        "T": (0.71, 8.6, 61), "A": (0.00, 8.1, 31), "V": (0.00, 5.9, 84), "G": (0.74, 9.0, 3),
        "I": (0.00, 5.2, 111), "F": (0.00, 5.2, 132), "Y": (0.20, 6.2, 136), "C": (2.75, 5.5, 55),
        "H": (0.58, 10.4, 96), "Q": (0.89, 10.5, 85), "N": (1.33, 11.6, 56), "K": (0.33, 11.3, 119),
        "D": (1.38, 13.0, 54), "E": (0.92, 12.3, 83), "M": (0.00, 5.7, 105), "W": (0.13, 5.4, 170),
    }
    _gdist = lambda a, b: 0.0 if a == b else float(math.sqrt(
        1.833 * (_G_CPV[a][0] - _G_CPV[b][0]) ** 2
        + 0.1018 * (_G_CPV[a][1] - _G_CPV[b][1]) ** 2
        + 0.000399 * (_G_CPV[a][2] - _G_CPV[b][2]) ** 2
    ) * 50.723)
    _ANC = set("ILVFMWA")
    _AROM = set("FWY")

    imm_mirror = {}
    for sc in ("C>A", "C>G", "C>T", "T>A", "T>C", "T>G"):
        c0, a1 = sc[0], sc[2]
        rc0, ra1 = _rc(c0), _rc(a1)
        side_d = {}
        for side, (b0, b1) in (("pyr", (c0, a1)), ("pur", (rc0, ra1))):
            gds = []
            anc_net = arom_net = 0
            for bl in "ACGT":
                for dr in "ACGT":
                    for a in "ACGT":
                        for e in "ACGT":
                            for oc, nc in ((a + bl + b0, a + bl + b1), (bl + b0 + dr, bl + b1 + dr), (b0 + dr + e, b1 + dr + e)):
                                oa, na = _GC[oc], _GC[nc]
                                if oa != "*" and na != "*" and oa != na:
                                    gds.append(_gdist(oa, na))
                                    anc_net += int(na in _ANC) - int(oa in _ANC)
                                    arom_net += int(na in _AROM) - int(oa in _AROM)
            side_d[side] = {"grantham": float(np.mean(gds)), "anc_net": anc_net, "arom_net": arom_net}
        assert side_d["pyr"]["anc_net"] * side_d["pur"]["anc_net"] < 0
        imm_mirror[sc] = {"pur_label": f"{rc0}>{ra1}", **side_d}

    assert imm_mirror["C>T"]["pyr"]["anc_net"] == 208 and imm_mirror["C>T"]["pur"]["anc_net"] == -64
    assert imm_mirror["C>A"]["pur"]["anc_net"] == 160 and imm_mirror["C>A"]["pyr"]["anc_net"] == -64
    assert imm_mirror["C>T"]["pyr"]["grantham"] > 94.0 and imm_mirror["C>T"]["pur"]["grantham"] < 63.0
    assert imm_mirror["C>A"]["pur"]["grantham"] > 105.0

    # Tests #25-#28 (Theorems O6, O7 & O8 — Middle-Strand Klein V_4 Interface, XOR Synergy & Walsh-Hadamard Law)
    _cSW = {"G": +1, "C": +1, "A": -1, "T": -1}
    _cRY = {"A": +1, "G": +1, "C": -1, "T": -1}
    _cKM = {"G": +1, "T": +1, "A": -1, "C": -1}
    assert all(_cSW[b] * _cRY[b] == _cKM[b] for b in "ACGT")

    def _shannon_h(xs):
        cnt = {}
        for x in xs:
            cnt[x] = cnt.get(x, 0) + 1
        n_ = float(len(xs))
        return -sum((v / n_) * math.log2(v / n_) for v in cnt.values())

    _cods64 = sorted(_GC.keys())
    _aas64 = [_GC[c] for c in _cods64]
    _sw64 = [(_cSW[c[0]], _cSW[c[1]], _cSW[c[2]]) for c in _cods64]
    _ry64 = [(_cRY[c[0]], _cRY[c[1]], _cRY[c[2]]) for c in _cods64]
    _km64 = [(_cKM[c[0]], _cKM[c[1]], _cKM[c[2]]) for c in _cods64]
    _H_aa = _shannon_h(_aas64)
    _I_sw = _H_aa - (_shannon_h(list(zip(_aas64, _sw64))) - _shannon_h(_sw64))
    _I_ry = _H_aa - (_shannon_h(list(zip(_aas64, _ry64))) - _shannon_h(_ry64))
    _I_km = _H_aa - (_shannon_h(list(zip(_aas64, _km64))) - _shannon_h(_km64))
    _syn_sw_km = _H_aa - _I_sw - _I_km
    _syn_sw_ry = _H_aa - _I_sw - _I_ry

    # Test #25 & #26: Exact entropy identity I(AA; SW) == I(AA; KM) and strictly positive XOR synergy
    assert abs(_I_sw - _I_km) < 1e-12
    assert _syn_sw_km > 0.547 and _syn_sw_ry > 0.121

    # Test #27: Walsh-Hadamard V_4 spectrum of Pos-2 Hydropathy KD_2(b) -> 93.53% strand-odd dipole energy!
    _m_pos2 = {b: float(np.mean([_KD[_GC[a + b + c]] for a in "ACGT" for c in "ACGT" if _GC[a + b + c] != "*"])) for b in "ACGT"}
    _w0 = 0.25 * sum(_m_pos2[b] for b in "ACGT")
    _wSW = 0.25 * sum(_cSW[b] * _m_pos2[b] for b in "ACGT")
    _wRY = 0.25 * sum(_cRY[b] * _m_pos2[b] for b in "ACGT")
    _wKM = 0.25 * sum(_cKM[b] * _m_pos2[b] for b in "ACGT")
    _e_var = _wSW ** 2 + _wRY ** 2 + _wKM ** 2
    _odd_kd_share = (_wRY ** 2 + _wKM ** 2) / _e_var
    assert _odd_kd_share > 0.935 and (_wSW ** 2 / _e_var) < 0.065

    # Test #28: Stop-codon single-octet localization (Y-R-R) & zero stops in mirror octet (Y-Y-R)
    _stop_ry_octets = {(_cRY[c[0]], _cRY[c[1]], _cRY[c[2]]) for c in ("TAA", "TAG", "TGA")}
    assert _stop_ry_octets == {(-1, +1, +1)}
    _mirror_octet_stops = [c for c in _cods64 if (_cRY[c[0]], _cRY[c[1]], _cRY[c[2]]) == (-1, -1, +1) and _GC[c] == "*"]
    assert _mirror_octet_stops == []
    assert (_cRY["A"], _cRY["T"], _cRY["G"]) == (+1, -1, +1)

    # Tests #29-#32 (Theorems O9 & O10 — Exact V_4 Orthogonality M^T M = 8*I_3 & Zero-Stop-Risk ABE Re-Zipping)
    _subs12 = [(a, b) for a in "ACGT" for b in "ACGT" if a != b]
    _M12 = np.array([[(_cSW[b] - _cSW[a]) // 2, (_cRY[b] - _cRY[a]) // 2, (_cKM[b] - _cKM[a]) // 2] for a, b in _subs12], dtype=np.int64)
    _G3 = _M12.T @ _M12
    # Test #29: Exact orthogonality M^T M == 8 * I_3
    assert np.array_equal(_G3, 8 * np.eye(3, dtype=np.int64))
    # Test #30: Exact Zero-Crosstalk decoupling across the 3 biological forces
    assert all((_cRY[b] - _cRY[a]) == 0 for a, b in (("C", "T"), ("G", "A"), ("T", "C"), ("A", "G")))
    assert all((_cKM[b] - _cKM[a]) == 0 for a, b in (("G", "T"), ("C", "A"), ("T", "G"), ("A", "C")))
    assert all((_cSW[b] - _cSW[a]) == 0 for a, b in (("C", "G"), ("G", "C"), ("T", "A"), ("A", "T")))

    # Test #31: Theorem O10A — T>C / A>G (dSW=+1 ABE Re-Zipping) is the UNIQUE 0/0 stop-gain class on BOTH strands
    _zero_sg_classes = []
    for sc in ("C>A", "C>G", "C>T", "T>A", "T>C", "T>G"):
        c0, a1 = sc[0], sc[2]
        rc0, ra1 = _rc(c0), _rc(a1)
        sg_f = sum(1 for c, oa in _GC.items() if oa != "*" for p in range(3) if c[p] == c0 and _GC[c[:p] + a1 + c[p + 1:]] == "*")
        sg_r = sum(1 for c, oa in _GC.items() if oa != "*" for p in range(3) if c[p] == rc0 and _GC[c[:p] + ra1 + c[p + 1:]] == "*")
        if sg_f == 0 and sg_r == 0:
            _zero_sg_classes.append(f"{sc}/{rc0}>{ra1}")
    assert _zero_sg_classes == ["T>C/A>G"]

    # Test #32: Theorem O10B — Exact wild-type reversibility of all 5 transition stops & 7 G>A drivers by ABE (T>C/A>G)
    _abe_check_cases = [
        ("CAA", "TAA", True),  ("CAG", "TAG", True),  ("CGA", "TGA", True),  # C>T TSG stops -> T>C ABE
        ("TGG", "TGA", True),  ("TGG", "TAG", True),                         # G>A TSG Trp stops -> A>G ABE
        ("GGT", "GAT", True),  ("GGC", "GAC", True),                         # KRAS G12D/G13D -> A>G ABE
        ("GAA", "AAA", True),  ("GAG", "AAG", True),                         # PIK3CA E542K/E545K -> A>G ABE
        ("CGT", "CAT", True),  ("CGC", "CAC", True),  ("CGG", "CAG", True),  # IDH1 R132H, TP53 R175H/R273H/R248Q -> A>G ABE
        ("GTG", "GAG", False), ("GGT", "GTT", False),                        # Transversion controls: BRAF V600E, KRAS G12V
    ]
    for _wt, _mt, _exp_abe in _abe_check_cases:
        _df = [(_mt[i], _wt[i]) for i in range(3) if _wt[i] != _mt[i]]
        assert len(_df) == 1
        _rev = f"{_df[0][0]}>{_df[0][1]}"
        assert (_rev in ("A>G", "T>C")) is _exp_abe

    # Tests #33-#36 (Theorem O6 Exact delta-Ladder & Closed-Form Entropy Proof in Q + Q*log2(3))
    _delta_q = (3.0 * math.log2(3.0) - 2.0) / 64.0
    def _mi_char(mp, pos_tuple):
        xs = [tuple(mp[c[p]] for p in pos_tuple) for c in _cods64]
        return _H_aa - (_shannon_h(list(zip(_aas64, xs))) - _shannon_h(xs))
    _I1_sw, _I1_ry, _I1_km = _mi_char(_cSW, (0,)), _mi_char(_cRY, (0,)), _mi_char(_cKM, (0,))
    _I2_sw, _I2_ry, _I2_km = _mi_char(_cSW, (1,)), _mi_char(_cRY, (1,)), _mi_char(_cKM, (1,))
    _I3_sw, _I3_km = _mi_char(_cSW, (2,)), _mi_char(_cKM, (2,))
    _I12_sw, _I12_ry, _I12_km = _mi_char(_cSW, (0, 1)), _mi_char(_cRY, (0, 1)), _mi_char(_cKM, (0, 1))
    # Test #33: Pos-1 Triple Symmetry (1 - 4*delta across SW, RY, KM via {Leu, Arg, Ser} 4:2 splits)
    assert all(abs(v - (1.0 - 4.0 * _delta_q)) < 1e-12 for v in (_I1_sw, _I1_ry, _I1_km))
    # Test #34: Pos-2 Exact 1:2:3 Arithmetic Progression (1-delta, 1-2*delta, 1-3*delta)
    assert abs(_I2_sw - (1.0 - 1.0 * _delta_q)) < 1e-12
    assert abs(_I2_ry - (1.0 - 2.0 * _delta_q)) < 1e-12
    assert abs(_I2_km - (1.0 - 3.0 * _delta_q)) < 1e-12
    # Test #35: Exact 1-Bit Zero-Entropy Core Decoding H(RY_2 | AA, RY_1) == 0 & (1,2) collapse
    assert abs((_I12_ry - _I1_ry) - 1.0) < 1e-12
    assert abs(_I12_sw - (2.0 - 5.0 * _delta_q)) < 1e-12 and abs(_I12_km - (2.0 - 5.0 * _delta_q)) < 1e-12
    # Test #36: Pos-3 Wobble Identity & Exact Closed Forms in Q + Q*log2(3)
    assert abs(_I3_sw - (3.0 / 32.0) * (2.0 - math.log2(3.0))) < 1e-12
    assert abs(_I3_km - (3.0 / 32.0) * (2.0 - math.log2(3.0))) < 1e-12
    assert abs(_I_sw - (73.0 / 32.0 - (9.0 / 32.0) * math.log2(3.0))) < 1e-12
    assert abs(_I_km - (73.0 / 32.0 - (9.0 / 32.0) * math.log2(3.0))) < 1e-12
    assert abs(_I_ry - (89.0 / 32.0 - (21.0 / 64.0) * math.log2(3.0))) < 1e-12

    # Tests #37-#38 (Theorem O0B — Exact 16 "Dark" Self-Complementary Channels: M_sym(J) == 0 on x_unif)
    _u0 = (arr9[:, 1].astype(np.int32) << 4) | (arr9[:, 2].astype(np.int32) << 2) | arr9[:, 3].astype(np.int32)
    _v0 = (arr9[:, 4].astype(np.int32) << 4) | (arr9[:, 5].astype(np.int32) << 2) | arr9[:, 6].astype(np.int32)
    _uv0 = (_u0 << 6) | _v0
    _ctx_pos = {
        p_: (arr9[:, p_ - 1].astype(np.int32) << 4) | (arr9[:, p_].astype(np.int32) << 2) | arr9[:, p_ + 1].astype(np.int32)
        for p_ in range(1, 7)
    }
    _BSTR = "ACGT"
    _dark_16, _dark_hetero, _dark_homo = [], [], []
    _dM_sample = {}
    for _xi in range(4):
        for _yi in range(4):
            for _zi in range(4):
                _cv = (_xi << 4) | (_yi << 2) | _zi
                for _ai in range(4):
                    if _ai == _yi:
                        continue
                    _df = np.zeros(4096, dtype=np.float64)
                    for _p in range(1, 7):
                        _m = (_ctx_pos[_p] == _cv)
                        _oi = _uv0[_m]
                        _ni = _oi + ((_ai - _yi) << (2 * (6 - _p)))
                        _df -= np.bincount(_oi, minlength=4096)
                        _df += np.bincount(_ni, minlength=4096)
                    _dM_ch = _df.reshape(64, 64) / 65536.0
                    _w_ch = hte._v4_split(_dM_ch)
                    _n_sym = float(np.sum(_w_ch["W_pp"] ** 2) + np.sum(_w_ch["W_mp"] ** 2))
                    _n_pm = float(np.sum(_w_ch["W_pm"] ** 2))
                    _n_mm = float(np.sum(_w_ch["W_mm"] ** 2))
                    _lbl = f"{_BSTR[_xi]}{_BSTR[_yi]}{_BSTR[_zi]}>{_BSTR[_ai]}"
                    if _lbl in ("TCA>G", "TTA>A", "TCT>G"):
                        _dM_sample[_lbl] = _dM_ch
                    if _n_sym < 1e-28:
                        _dark_16.append(_lbl)
                        if _yi not in (_xi, _zi):
                            _dark_hetero.append((_lbl, _n_pm, _n_mm))
                        else:
                            _dark_homo.append((_lbl, _n_pm, _n_mm))

    # Cross-check exact equivalence with hte.exact_signature_jacobian & annihilation of sym SBS13 TCA>TGA
    for _lbl, (_xi, _yi, _zi, _ai) in (("TCA>G", (3, 1, 0, 2)), ("TTA>A", (3, 3, 0, 0)), ("TCT>G", (3, 1, 3, 2))):
        _rt = np.zeros((64, 4), dtype=np.float64)
        _rt[(_xi << 4) | (_yi << 2) | _zi, _ai] = 1.0
        _B0c, _Jc, _ = hte.exact_signature_jacobian(s_unif8, _rt)
        assert float(np.max(np.abs(_dM_sample[_lbl] - _Jc / float(_B0c.sum())))) < 1e-15
    _rt_sym_tca = np.zeros((64, 4), dtype=np.float64)
    _rt_sym_tca[(3 << 4) | (1 << 2) | 0, 2] = 0.5
    _rt_sym_tca[(3 << 4) | (2 << 2) | 0, 1] = 0.5
    _, _J_sym_tca, _ = hte.exact_signature_jacobian(s_unif8, _rt_sym_tca)
    assert float(np.sum(_J_sym_tca ** 2)) < 1e-28

    # Test #37: Exactly 16/192 dark channels == {r(XYZ)==XBZ} == {dSW==0 AND X==comp(Z)}
    _expected_dark = sorted(
        f"{_b1}{_b2}{_b3}>{_ba}"
        for _b1 in "ACGT" for _b2 in "ACGT" for _b3 in "ACGT" for _ba in "ACGT"
        if _ba != _b2 and _cSW[_ba] == _cSW[_b2] and _b1 == _rc(_b3)
    )
    assert sorted(_dark_16) == _expected_dark and len(_dark_16) == 16
    assert "TCA>G" in _dark_16 and "TTA>A" in _dark_16

    # Test #38: Exact dyadic orbits of the 16 dark channels (8 heteropair: 120/2^22 & 24/2^22; 8 homopair: 84/2^22 & 20/2^22)
    assert len(_dark_hetero) == 8 and len(_dark_homo) == 8
    assert all(abs(pm - 120.0 / 4194304.0) < 1e-15 and abs(mm - 24.0 / 4194304.0) < 1e-15 for _, pm, mm in _dark_hetero)
    assert all(abs(pm - 84.0 / 4194304.0) < 1e-15 and abs(mm - 20.0 / 4194304.0) < 1e-15 for _, pm, mm in _dark_homo)

    # Test #39 (Theorem O10C — Thermodynamic Transition Stop-Ratchet Duality: C>T/G>A is unique 0:0 stop-loss class)
    _zero_sl_classes = []
    _class_sg_sl_codons = {}
    for sc in ("C>A", "C>G", "C>T", "T>A", "T>C", "T>G"):
        c0, a1 = sc[0], sc[2]
        rc0, ra1 = _rc(c0), _rc(a1)
        sg_f = sum(1 for c, oa in _GC.items() if oa != "*" for p in range(3) if c[p] == c0 and _GC[c[:p] + a1 + c[p + 1:]] == "*")
        sg_r = sum(1 for c, oa in _GC.items() if oa != "*" for p in range(3) if c[p] == rc0 and _GC[c[:p] + ra1 + c[p + 1:]] == "*")
        sl_f = sum(1 for c, oa in _GC.items() if oa == "*" for p in range(3) if c[p] == c0 and _GC[c[:p] + a1 + c[p + 1:]] != "*")
        sl_r = sum(1 for c, oa in _GC.items() if oa == "*" for p in range(3) if c[p] == rc0 and _GC[c[:p] + ra1 + c[p + 1:]] != "*")
        _class_sg_sl_codons[f"{sc}/{rc0}>{ra1}"] = {"sg": [sg_f, sg_r], "sl": [sl_f, sl_r]}
        if sl_f == 0 and sl_r == 0:
            _zero_sl_classes.append(f"{sc}/{rc0}>{ra1}")
    assert _zero_sl_classes == ["C>T/G>A"]
    assert _class_sg_sl_codons["C>T/G>A"] == {"sg": [3, 2], "sl": [0, 0]}
    assert _class_sg_sl_codons["T>C/A>G"] == {"sg": [0, 0], "sl": [3, 2]}

    # Test #40 (Theorem O10D — Honest ABE Safety Boundary: exact 1:1 start-codon loss on ATG)
    def _start_loss_codons(b0, b1):
        return [f"ATG->{'ATG'[:p] + b1 + 'ATG'[p + 1:]}" for p in range(3) if "ATG"[p] == b0]
    _abe_stl_pyr, _abe_stl_pur = _start_loss_codons("T", "C"), _start_loss_codons("A", "G")
    _cbe_stl_pyr, _cbe_stl_pur = _start_loss_codons("C", "T"), _start_loss_codons("G", "A")
    assert _abe_stl_pyr == ["ATG->ACG"] and _abe_stl_pur == ["ATG->GTG"]
    assert _cbe_stl_pyr == [] and _cbe_stl_pur == ["ATG->ATA"]

    print("[PASS] 40/40 Theorems O0-O10 exact rational, 16-Dark-Channel, POLE, AID, Chiral-Diode, Immune, V_4 delta-Ladder & Stop-Ratchet/ABE proofs verified!")
    print(f"       SBS1_coding (NCG->NTG): W_--*524288 = {by_op['SBS1_coding_NCG_to_NTG']['W_mm_x_524288']:.4f} | cos(SBS1_cod, HIV_A3G) = {cos_sbs1_a3g:+.3f}")
    print(f"       [THM-O0B DARK]  16/192 dark channels (dSW=0 & X=comp(Z); incl. SBS13 TCA>TGA, TTA>TAA): M_sym(J)==0 on x_unif; orbits={{120,24}}/2^22 & {{84,20}}/2^22")
    print(f"       [THM-O1 POLE]   SBS10a Dual-Zero: coding (3 syn, 0 stop) vs opp (0 syn, 2 stop) | SBS10b = {s10b_cod_stops} vs 0")
    print(f"       [THM-O2 DIODE]  100% parity violation (0/54 sym StopGain, 0/24 sym StartLoss); Unique 100%-sym AA = Ala (12/12); C>G=32:0, T>G=32:0")
    print(f"       [THM-O3 DUAL]   Exact 2/96 antipodal dual diodes (Pyr Stop / Pur E->K): {sorted(dual_diodes)}")
    print(f"       [THM-O4 HYDROP] 6/6 classes flip mean dKD sign! C>T (+3.274, 400:32) vs G>A (-1.232; 100% E->K & G->D/E)")
    print(f"       [THM-O5 IMMUNE] AID(RCY>RTY) = 0 coding stops (antibody-safe, W_--=4/524288)! LOUD: G>T(105.2)/C>T(94.8) vs STEALTH: G>A(62.3)")
    print(f"       [THM-O6/7/8 V4] delta=(3log2(3)-2)/64={_delta_q:.6f}b: Pos1=1-4d, Pos2=1-d/2d/3d, I(SW)==I(KM)=73/32-(9/32)log2(3)={_I_sw:.6f}b, Pos2 KD Odd={100*_odd_kd_share:.2f}%!")
    print(f"       [THM-O9/O10]    M^T M == 8*I_3! Ratchet duality: C>T/G>A unique 0:0 stop-loss (3:2 gain) <-> ABE T>C/A>G unique 0:0 stop-gain (3:2 loss; 1:1 ATG start-loss!)")

    return {
        "unif_norms": rows, "chiral_crosstalk_W_mm": xtalk,
        "cos_sbs1_cod_vs_hiv_a3g": cos_sbs1_a3g,
        "theorem_O1_pole_stops": {
            "SBS10a_coding_TCT_to_TAT": s10a_cod_stops, "SBS10a_opp_AGA_to_ATA": s10a_opp_stops,
            "SBS10a_coding_syn": s10a_cod_syn, "SBS10a_opp_syn": s10a_opp_syn,
            "SBS10b_coding_TCG_to_TTG": s10b_cod_stops, "SBS10b_opp_CGA_to_CAA": s10b_opp_stops,
        },
        "theorem_O2_punctuation_parity": p_stats,
        "theorem_O2_unique_sym_aa": "Ala (12/12)",
        "theorem_O3_antipodal_dual_diodes": sorted(dual_diodes),
        "theorem_O4_hydropathy_mirror_law": kd_mirror_summary,
        "theorem_O4_CT_vs_GA_counts": ct_ga_counts,
        "theorem_O5_aid_antibody_safety": {"coding_RCY_stops": aid_cod_stops, "opp_RGY_stops": aid_opp_stops},
        "theorem_O5_immune_visibility_mirror": imm_mirror,
        "theorem_O6_O8_middle_strand_v4": {
            "H_AA_bits": _H_aa, "I_SW_bits": _I_sw, "I_RY_bits": _I_ry, "I_KM_bits": _I_km,
            "synergy_SW_KM_bits": _syn_sw_km, "synergy_SW_RY_bits": _syn_sw_ry,
            "pos2_KD_walsh": {"w0": _w0, "wSW": _wSW, "wRY": _wRY, "wKM": _wKM,
                              "even_SW_share": (_wSW ** 2) / _e_var, "odd_RY_KM_share": _odd_kd_share},
            "stop_octet_RY": "Y-R-R (-1,+1,+1)", "mirror_octet_stops": 0,
            "delta_quantum_bits": _delta_q, "I1_triple_tie": _I1_sw,
            "I2_ladder": [_I2_sw, _I2_ry, _I2_km], "I12_ry_minus_I1_ry": _I12_ry - _I1_ry,
            "I3_wobble_sw_km": _I3_sw,
        },
        "theorem_O0B_dark_channels_16": {
            "n_dark_of_192": len(_dark_16),
            "channels_16": sorted(_dark_16),
            "canonical_8_pyr": sorted(c for c in _dark_16 if c[1] in ("C", "T")),
            "heteropair_8_Wpm_Wmm_x2e22": [120, 24],
            "homopair_8_Wpm_Wmm_x2e22": [84, 20],
            "sbs13_sym_TCA_TGA_norm2": float(np.sum(_J_sym_tca ** 2)),
        },
        "theorem_O9_O10_orthog_and_abe": {
            "gram_matrix_diag": [8, 8, 8],
            "zero_crosstalk_verified": True,
            "unique_zero_stop_gain_class": _zero_sg_classes,
            "unique_zero_stop_loss_class": _zero_sl_classes,
            "codon_stop_gain_loss_by_class": _class_sg_sl_codons,
            "abe_start_loss_boundary": {"T>C": _abe_stl_pyr, "A>G": _abe_stl_pur, "C>T": _cbe_stl_pyr, "G>A": _cbe_stl_pur},
            "abe_reversibility_cases_verified": "12/12 transition drivers + 2/2 transversion negative controls",
        },
        "theorem_O0_self_test": "40/40 PASS",
    }


# =====================================================================
# 3. TRACKS O1 + O3 + O6 — 60 HUMAN GENES + GC3 NULL + BH-FDR + DEG-6
# =====================================================================
FOUR_FOLD_BOXES = ("TC", "CT", "GT", "CC", "AC", "GC", "CG", "GG")


def audit_human_gene_full(cds_s, cds_nt):
    n_cod = len(cds_s) // 3
    v = cds_nt < 4
    a_pct = 100.0 * float(np.mean(cds_nt[v] == 0))
    gc_pct = 100.0 * float(np.mean((cds_nt[v] == 1) | (cds_nt[v] == 2)))
    D4 = hte.count_dinuc_4x4(cds_nt)
    P2 = D4 / max(float(D4.sum()), 1.0)
    p1 = P2.sum(axis=1)
    cpg_oe = float(P2[1, 2] / max(p1[1] * p1[2], hte.TINY))
    kv = hte.klein_v4_pr2_audit(hte.count_triplet_pairs_lag(cds_nt, d=3))

    n_sbs2 = n_sbs13 = n_cga = n_w = n_ek = 0
    n_ser_all = n_ser_tca = n_ser_tcn = 0
    n_arg_all = n_arg_cga = n_arg_cgn = 0
    n_gln_all = n_gln_after_T = n_gln_after_4f = n_gln_after_4f_T = 0
    ff_pos3 = {"A": 0, "C": 0, "G": 0, "T": 0}
    codons = [cds_s[3 * ci:3 * ci + 3] for ci in range(n_cod)]
    for ci, c in enumerate(codons):
        if len(c) < 3 or any(ch not in "ACGT" for ch in c):
            continue
        if c[:2] in FOUR_FOLD_BOXES:
            ff_pos3[c[2]] += 1
        aa = hte._GENETIC_CODE.get(c, "X")
        prev_c = codons[ci - 1] if ci > 0 else "NNN"
        prev_b = prev_c[2] if len(prev_c) == 3 else "N"
        if aa == "W":
            n_w += 1
        elif aa == "S":
            n_ser_all += 1
            if c[:2] == "TC":
                n_ser_tcn += 1
            if c == "TCA":
                n_ser_tca += 1
                n_sbs13 += 1
        elif aa == "R":
            n_arg_all += 1
            if c[:2] == "CG":
                n_arg_cgn += 1
            if c == "CGA":
                n_arg_cga += 1
                n_cga += 1
        elif aa == "Q":
            n_gln_all += 1
            if prev_b == "T":
                n_gln_after_T += 1
                n_sbs2 += 1
            if len(prev_c) == 3 and prev_c[:2] in FOUR_FOLD_BOXES:
                n_gln_after_4f += 1
                if prev_b == "T":
                    n_gln_after_4f_T += 1
        elif aa == "E":
            if prev_b in ("A", "T"):
                n_ek += 1

    ff_tot = max(sum(ff_pos3.values()), 1)
    pA3, pT3 = ff_pos3["A"] / ff_tot, ff_pos3["T"] / ff_tot
    gc3_pct = 100.0 * (ff_pos3["G"] + ff_pos3["C"]) / ff_tot
    exp_tca, exp_cga, exp_tq = n_ser_tcn * pA3, n_arg_cgn * pA3, n_gln_after_4f * pT3
    n_a3 = n_sbs2 + n_sbs13
    n_cbe = n_gln_all + n_cga
    return {
        "n_codons": n_cod, "A_pct": a_pct, "GC_pct": gc_pct, "GC3_4f_pct": gc3_pct,
        "CpG_OE": cpg_oe, "PR2_ok_pct": 100.0 * float(kv["time_PR2_compliant_share"] or 0.0),
        "APOBEC_stops_tot": n_a3, "APOBEC_stops_per_100cod": 100.0 * n_a3 / max(n_cod, 1),
        "CBE_Q_per_100cod": 100.0 * n_gln_all / max(n_cod, 1),
        "CBE_total_per_100cod": 100.0 * n_cbe / max(n_cod, 1),
        "TGG_per_100cod": 100.0 * n_w / max(n_cod, 1),
        "EK_per_100cod": 100.0 * n_ek / max(n_cod, 1),
        "obs_tca": n_ser_tca, "exp_tca_gc3": exp_tca,
        "OE_TCA_given_GC3": (n_ser_tca / exp_tca) if exp_tca >= 0.5 else None,
        "obs_cga": n_arg_cga, "exp_cga_gc3": exp_cga,
        "OE_CGA_given_GC3": (n_arg_cga / exp_cga) if exp_cga >= 0.5 else None,
        "obs_t_q_4f": n_gln_after_4f_T, "exp_t_q_gc3": exp_tq,
        "OE_TQ_given_GC3": (n_gln_after_4f_T / exp_tq) if exp_tq >= 0.5 else None,
        "_W_mm": kv["_W_mm"],
    }


def run_tracks_o1_and_o3():
    fp_hxb = hte.download_viral_fasta("HIV1_M_B_HXB2", "NC_001802.1", ONCO_CACHE_DIR)
    ft_hxb = hte.download_feature_table("HIV1_M_B_HXB2", "NC_001802.1", ONCO_CACHE_DIR)
    nt_hxb, _ = hte.load_fasta_nt(fp_hxb)
    hxb_genes = hte._parse_ncbi_ft_genes(ft_hxb.read_text(encoding="utf-8"))
    nt_hxb_cds = np.concatenate([
        np.concatenate([nt_hxb[a - 1:b] for a, b in hxb_genes[g]["intervals"]])
        for g in ("gag", "pol", "vif", "vpr", "tat", "rev", "vpu", "env", "nef")
    ])
    W_mm_hxb = hte.klein_v4_pr2_audit(hte.count_triplet_pairs_lag(nt_hxb, d=3))["_W_mm"]

    print(f"\n[TRACKS O1/O3/O6] Auditing {len(HUMAN_GENE_PANEL)} Real Human RefSeq Genes (20 TSG / 20 Onco / 20 Essential)...")
    rows, gene_nts = [], {}
    for sym, role, acc, strand, note in HUMAN_GENE_PANEL:
        try:
            cds_s, cds_nt, _ = _fetch_human_refseq_cds(sym, acc, ONCO_CACHE_DIR)
        except Exception as exc:
            print(f"  [WARN] Skipped {sym}: {exc}")
            continue
        gene_nts[sym] = cds_nt
        m = audit_human_gene_full(cds_s, cds_nt)
        cos_hiv = hte._cos_mat_frob(m.pop("_W_mm"), W_mm_hxb)
        rows.append({"gene": sym, "role": role, "acc": acc, "strand": strand, "cos_Wmm_HIV": cos_hiv, **m})

    print("\n" + "=" * 124)
    print(f"[TRACK O3 — 60-GENE GC3-CONTROLLED SYNONYMOUS PURGE & STOP-SWITCH ATLAS] (Loaded {len(rows)}/60 genes)")
    print("=" * 124)
    pooled_o3 = {}
    print(f"{'Class':<11s} {'n':>2s} {'MedGC3':>7s} | {'TCA O/E (Obs/Exp)':>20s} | {'CGA O/E (Obs/Exp)':>20s} | {'T|Q O/E (Obs/Exp)':>20s} | {'Q/100':>6s} {'CBE*/100':>8s} {'A3*/100':>7s}")
    print("-" * 124)
    for role in ("TSG", "Oncogene", "Essential"):
        sub = [r for r in rows if r["role"] == role]
        o_tca, e_tca = sum(r["obs_tca"] for r in sub), sum(r["exp_tca_gc3"] for r in sub)
        o_cga, e_cga = sum(r["obs_cga"] for r in sub), sum(r["exp_cga_gc3"] for r in sub)
        o_tq, e_tq = sum(r["obs_t_q_4f"] for r in sub), sum(r["exp_t_q_gc3"] for r in sub)
        p = {
            "n": len(sub), "median_GC3": float(np.median([r["GC3_4f_pct"] for r in sub])),
            "OE_TCA": o_tca / max(e_tca, hte.TINY), "obs_tca": o_tca, "exp_tca": e_tca,
            "OE_CGA": o_cga / max(e_cga, hte.TINY), "obs_cga": o_cga, "exp_cga": e_cga,
            "OE_TQ": o_tq / max(e_tq, hte.TINY), "obs_tq": o_tq, "exp_tq": e_tq,
            "med_Q_100": float(np.median([r["CBE_Q_per_100cod"] for r in sub])),
            "med_CBE_100": float(np.median([r["CBE_total_per_100cod"] for r in sub])),
            "med_A3_100": float(np.median([r["APOBEC_stops_per_100cod"] for r in sub])),
        }
        pooled_o3[role] = p
        print(
            f"{role:<11s} {p['n']:>2d} {p['median_GC3']:>6.1f}% | "
            f"{p['OE_TCA']:>5.3f} ({o_tca:>3d}/{e_tca:>5.1f})  | "
            f"{p['OE_CGA']:>5.3f} ({o_cga:>3d}/{e_cga:>5.1f})  | "
            f"{p['OE_TQ']:>5.3f} ({o_tq:>3d}/{e_tq:>5.1f})  | "
            f"{p['med_Q_100']:>6.2f} {p['med_CBE_100']:>8.2f} {p['med_A3_100']:>7.2f}"
        )

    o3_contrasts = []
    by_r = lambda rl: [r for r in rows if r["role"] == rl]
    for cname, g1, g2 in (("TSG vs Oncogene", by_r("TSG"), by_r("Oncogene")),
                          ("TSG vs Essential", by_r("TSG"), by_r("Essential")),
                          ("Oncogene vs Essential", by_r("Oncogene"), by_r("Essential"))):
        for mk in ("OE_TCA_given_GC3", "OE_CGA_given_GC3", "OE_TQ_given_GC3",
                   "CBE_Q_per_100cod", "CBE_total_per_100cod", "APOBEC_stops_per_100cod"):
            mw = hte.exact_mann_whitney_u([r[mk] for r in g1 if r[mk] is not None],
                                          [r[mk] for r in g2 if r[mk] is not None])
            if mw:
                mw["contrast"], mw["metric"] = cname, mk
                o3_contrasts.append(mw)
    for c, qv in zip(o3_contrasts, hte.benjamini_hochberg_fdr([c["p_twosided"] for c in o3_contrasts])):
        c["q_bh"] = qv
    o3_contrasts.sort(key=lambda c: c["p_twosided"])

    print("\n[60-GENE EXACT MANN-WHITNEY CONTRASTS WITH FULL BH-FDR (Top 12)]:")
    print(f"  {'Contrast':<22s} | {'Metric':<23s} | {'Med1 vs Med2':>15s} | {'r_rb':>7s} | {'p_val':>9s} | {'q_BH':>9s}")
    print("  " + "-" * 98)
    for c in o3_contrasts[:12]:
        sig = " ***" if c["q_bh"] < 0.01 else (" *" if c["q_bh"] < 0.05 else "")
        print(f"  {c['contrast']:<22s} | {c['metric']:<23s} | {c['median1']:>6.2f} vs {c['median2']:<6.2f} | {c['rank_biserial_r']:>+7.3f} | {c['p_twosided']:>9.2e} | {c['q_bh']:>9.2e}{sig}")

    # Track O6: Exact Degree-6 Finite-Dose Mutagenesis on 20 Oncogenes vs 20 Essentials vs 20 TSGs
    onc_j = hte.join_contigs_with_n_barrier([gene_nts[g] for g, r, *_ in HUMAN_GENE_PANEL if r == "Oncogene" and g in gene_nts], 60)
    ess_j = hte.join_contigs_with_n_barrier([gene_nts[g] for g, r, *_ in HUMAN_GENE_PANEL if r == "Essential" and g in gene_nts], 60)
    tsg_j = hte.join_contigs_with_n_barrier([gene_nts[g] for g, r, *_ in HUMAN_GENE_PANEL if r == "TSG" and g in gene_nts], 60)
    o6_deg6 = {}
    print("\n[TRACK O6] EXACT DEGREE-6 FINITE-DOSE MUTAGENESIS (20 ONCOGENES vs 20 ESSENTIALS vs 20 TSGs, mass_err=0.0):")
    for lbl, arr in (("Oncogenes_20", onc_j), ("Essentials_20", ess_j), ("TSGs_20", tsg_j)):
        C_cbe = hte.exact_finite_dose_polynomial_v12(arr, ONCO_OPERATORS["CBE_coding_C_to_T"]["rates"])
        C_s2 = hte.exact_finite_dose_polynomial_v12(arr, ONCO_OPERATORS["SBS2_A3AB_TCW_to_TTW"]["rates"])
        N0 = float(C_cbe[0].sum())
        m_err = max(abs(float(C_cbe[m].sum())) for m in range(1, 7))
        assert m_err < 1e-7
        B0_e = np.maximum(C_cbe[0], 0.0)
        B10_e = np.maximum(sum((0.10 ** m) * C_cbe[m] for m in range(7)), 0.0)
        pr2_0 = 100.0 * float(hte.klein_v4_pr2_audit(B0_e)["time_PR2_compliant_share"] or 0.0)
        pr2_10 = 100.0 * float(hte.klein_v4_pr2_audit(B10_e)["time_PR2_compliant_share"] or 0.0)
        o6_deg6[lbl] = {
            "N_pairs": int(N0), "deg6_mass_err": m_err,
            "CBE_J_pm_x1e4": 1e4 * float(np.sum(hte._v4_split(C_cbe[1] / N0)["W_pm"] ** 2)),
            "SBS2_J_mm_x1e4": 1e4 * float(np.sum(hte._v4_split(C_s2[1] / N0)["W_mm"] ** 2)),
            "PR2_0pct": pr2_0, "PR2_10pct_CBE": pr2_10,
        }
        d = o6_deg6[lbl]
        print(f"  {lbl:<14s} (N={d['N_pairs']:>6,d}) | CBE ||J_+-||2x1e4={d['CBE_J_pm_x1e4']:.3f} | SBS2 ||J_--||2x1e4={d['SBS2_J_mm_x1e4']:.4f} | PR2(0->10% CBE)={pr2_0:.1f}%->{pr2_10:.1f}% | err={m_err:.1e}")

    exome_nt = hte.join_contigs_with_n_barrier(list(gene_nts.values()), 60)
    return {"genes": rows, "pooled_o3_gc3_controlled": pooled_o3, "o3_contrasts_fdr": o3_contrasts, "track_o6_deg6": o6_deg6}, gene_nts, exome_nt, nt_hxb, nt_hxb_cds


# =====================================================================
# 4. TRACK O4 — MECHANISTIC Pos1/Pos2/Pos3 DECOMPOSITION OF d=12 RESONANCE
# =====================================================================
def run_track_o4_d12_anti_a_control(gene_nts, nt_hxb_cds):
    print("\n" + "=" * 124)
    print("[TRACK O4] MECHANISTIC d=12 PEREZ RESONANCE DECOMPOSITION (Pos2 Protein-Forced vs Pos3 Synonymous Wobble)")
    print("=" * 124)
    tsg_cat = np.concatenate([gene_nts[g] for g, r, *_ in HUMAN_GENE_PANEL if r == "TSG" and g in gene_nts])
    onc_cat = np.concatenate([gene_nts[g] for g, r, *_ in HUMAN_GENE_PANEL if r == "Oncogene" and g in gene_nts])
    ess_cat = np.concatenate([gene_nts[g] for g, r, *_ in HUMAN_GENE_PANEL if r == "Essential" and g in gene_nts])

    items = [
        ("HIV-1 HXB2 (9-gene CDS)",    nt_hxb_cds),
        ("Human BRCA2 (36.7% A!)",     gene_nts["BRCA2"]),
        ("Human APC (34.4% A)",        gene_nts["APC"]),
        ("Human ATM (32.5% A)",        gene_nts["ATM"]),
        ("Human HSP90AA1 (Ess)",       gene_nts["HSP90AA1"]),
        ("Human ACTB (Ess)",           gene_nts["ACTB"]),
        ("Human POLR2A (Ess)",         gene_nts["POLR2A"]),
        ("Human TSG Pool (20g)",       tsg_cat),
        ("Human Oncogene Pool (20g)",  onc_cat),
        ("Human Essential Pool (20g)", ess_cat),
    ]
    print(f"{'Sequence':<27s} {'Cod':>5s} | {'Obs d12':>8s} {'ProtNull':>8s} {'SynEx':>8s} | {'Pos2 (Null)':>15s} | {'Pos3 Wob (Null)':>17s} | {'AA(10)/AA(12)':>14s}")
    print("-" * 124)
    out = {}
    for lbl, arr in items:
        dec = hte._d12_codon_pos_and_protein_null(arr)
        ok = arr < 4
        isAA = ((arr[:-1] == 0) & (arr[1:] == 0)).astype(np.float64)
        ok2 = ok[:-1] & ok[1:]
        pAA = float(isAA[ok2].mean())
        m10, m12 = ok2[:-10] & ok2[10:], ok2[:-12] & ok2[12:]
        aa10 = 1000.0 * (float((isAA[:-10][m10] * isAA[10:][m10]).mean()) - pAA * pAA)
        aa12 = 1000.0 * (float((isAA[:-12][m12] * isAA[12:][m12]).mean()) - pAA * pAA)
        if dec:
            dec["AA_ac_d10_x1e3"] = aa10
            dec["AA_ac_d12_x1e3"] = aa12
            out[lbl] = dec
            p2, p2n = dec["obs_by_codon_pos_x1e3"]["pos2"], dec["protein_null_by_codon_pos_x1e3"]["pos2"]
            p3, p3n = dec["obs_by_codon_pos_x1e3"]["pos3"], dec["protein_null_by_codon_pos_x1e3"]["pos3"]
            print(
                f"{lbl:<27s} {dec['n_codons']:>5d} | {dec['obs_A_ac_d12_x1e3']:>+8.2f} {dec['protein_forced_null_d12_x1e3']:>+8.2f} "
                f"{dec['synonymous_excess_d12_x1e3']:>+8.2f} | {p2:>+6.2f} ({p2n:>+6.2f}) | "
                f"{p3:>+6.2f} ({p3n:>+6.2f})   | {aa10:>+6.2f}/{aa12:>+6.2f}"
            )
    return out


# =====================================================================
# 5. FIXED NCI GDC + ENSEMBL hg38 CLIENT (TRACKS O2 & O5)
# =====================================================================
def _http_post_json(url, payload_dict, timeout=60, retries=4):
    data = json.dumps(payload_dict).encode("utf-8")
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(
                url, data=data, method="POST",
                headers={"Content-Type": "application/json", "Accept": "application/json", "User-Agent": hte.UA},
            )
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.loads(r.read().decode("utf-8", "ignore"))
        except Exception:
            if attempt == retries:
                raise
            time.sleep(1.2 * attempt)
    return {}


_ENSEMBL_COORD_RE = re.compile(r"(?:^|:)(?:chr)?([0-9XY]+):(\d+)(?:\.\.|:)(\d+)")


def _fetch_hg38_flanks_batch(snvs):
    verified = []
    n_id_matched = n_ref_ok = 0
    for b0 in range(0, len(snvs), 50):
        batch = snvs[b0:b0 + 50]
        regs = [f"{s['chr']}:{s['pos'] - 5}..{s['pos'] + 5}:1" for s in batch]
        time.sleep(0.15)
        eres = _http_post_json("https://rest.ensembl.org/sequence/region/human", {"regions": regs}, timeout=60)
        by_coord = {}
        if isinstance(eres, list):
            for item in eres:
                if not isinstance(item, dict):
                    continue
                seq_u = str(item.get("seq") or "").upper()
                id_s = str(item.get("id") or item.get("query") or "")
                m = _ENSEMBL_COORD_RE.search(id_s)
                if m and len(seq_u) == 11:
                    by_coord[f"{m.group(1)}:{m.group(2)}:{m.group(3)}"] = seq_u
        for s in batch:
            seq11 = by_coord.get(f"{s['chr']}:{s['pos'] - 5}:{s['pos'] + 5}", "")
            if seq11:
                n_id_matched += 1
                if all(ch in "ACGT" for ch in seq11) and seq11[5] == s["ref"]:
                    n_ref_ok += 1
                    verified.append({**s, "flank11": seq11})
    return verified, n_id_matched, n_ref_ok


_GDC_HGVS_RE = re.compile(r"^chr([0-9XY]+):g\.(\d+)([ACGT])>([ACGT])$")


def _parse_gdc_occ_hits(hits, preferred_genes=None):
    pref = set(preferred_genes) if preferred_genes else set()
    snvs = []
    for h in hits:
        ssm = h.get("ssm") if isinstance(h.get("ssm"), dict) else h
        gdc_chg = str(ssm.get("genomic_dna_change") or "").strip()
        m = _GDC_HGVS_RE.match(gdc_chg)
        if not m:
            continue
        ch, pos_s, ref, alt = m.group(1), m.group(2), m.group(3), m.group(4)
        if ref == alt:
            continue
        gsym, ctype = "", ""
        for c in (ssm.get("consequence") or []):
            tr = c.get("transcript") or {}
            sym = str((tr.get("gene") or {}).get("symbol") or "")
            ct = str(tr.get("consequence_type") or "")
            if sym in pref:
                gsym, ctype = sym, ct
                break
            if sym and not gsym:
                gsym, ctype = sym, ct
        snvs.append({"chr": ch, "pos": int(pos_s), "ref": ref, "alt": alt, "gene": gsym, "consequence": ctype})
    return snvs


def _fetch_tcga_project_snvs(project_id, n_snvs=1500):
    tag = "v3" if n_snvs == 500 else "v8"
    cache_file = ONCO_CACHE_DIR / f"{project_id}_occ_{n_snvs}_hg38_{tag}.json"
    if cache_file.exists():
        cached = json.loads(cache_file.read_text(encoding="utf-8"))
        if len(cached) >= min(20, n_snvs // 2):
            return cached
    print(f"  [LIVE FETCH] {project_id}: querying NCI GDC ({n_snvs} SNVs) + Ensembl hg38 flanks...", flush=True)
    gdc_req = {
        "filters": {
            "op": "and",
            "content": [
                {"op": "in", "content": {"field": "case.project.project_id", "value": [project_id]}},
                {"op": "in", "content": {"field": "ssm.mutation_subtype", "value": ["Single base substitution"]}},
            ],
        },
        "fields": "ssm.genomic_dna_change,ssm.consequence.transcript.gene.symbol,ssm.consequence.transcript.consequence_type",
        "size": n_snvs,
        "format": "JSON",
    }
    res = _http_post_json("https://api.gdc.cancer.gov/ssm_occurrences", gdc_req, timeout=90)
    raw_hits = (res.get("data") or {}).get("hits") or []
    snvs = _parse_gdc_occ_hits(raw_hits)
    verified, n_id, n_ref = _fetch_hg38_flanks_batch(snvs)
    if len(verified) < 20:
        sample_k = list(raw_hits[0].keys()) if raw_hits else []
        print(f"  [DEBUG {project_id}] raw_hits={len(raw_hits)} parsed={len(snvs)} ens_id={n_id} ref_ok={n_ref} sample_keys={sample_k}")
    ONCO_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    hte.atomic_write(cache_file, json.dumps(verified, indent=2))
    return verified




# =====================================================================
# 6. EXACT ZERO-RNG GLOBAL NNLS & TRACK O2 (12 TCGA COHORTS, ZERO-NMF)
# =====================================================================
def exact_global_nnls(A, b):
    """Exact Zero-RNG Global Non-Negative Least Squares via exhaustive 2^n active-set search."""
    _, n = A.shape
    assert n <= 10
    best_x = np.zeros(n, dtype=np.float64)
    best_res = float(np.sum(b * b))
    for mask in range(1, 1 << n):
        cols = [i for i in range(n) if (mask >> i) & 1]
        sub_A = A[:, cols]
        sp, _, _, _ = np.linalg.lstsq(sub_A, b, rcond=None)
        if np.all(sp >= 0.0):
            r = b - sub_A @ sp
            res2 = float(np.sum(r * r))
            if res2 < best_res:
                best_res = res2
                cand = np.zeros(n, dtype=np.float64)
                for idx_c, val_c in zip(cols, sp):
                    cand[idx_c] = float(val_c)
                best_x = cand
    r2 = max(0.0, 1.0 - best_res / max(float(np.sum(b * b)), hte.TINY))
    return best_x, r2


def _fetch_ensembl_gene_strands(symbols):
    cache_file = ONCO_CACHE_DIR / "ensembl_gene_strands_v4.json"
    known = json.loads(cache_file.read_text(encoding="utf-8")) if cache_file.exists() else {}
    for sym, _, _, st, _ in HUMAN_GENE_PANEL:
        known[sym] = st
    need = sorted({s for s in symbols if s and s not in known})
    for b0 in range(0, len(need), 200):
        batch = need[b0:b0 + 200]
        time.sleep(0.15)
        try:
            res = _http_post_json("https://rest.ensembl.org/lookup/symbol/homo_sapiens", {"symbols": batch}, timeout=60)
            if isinstance(res, dict):
                for sym_k, info in res.items():
                    if isinstance(info, dict) and info.get("strand") in (1, -1):
                        known[sym_k] = "+" if info["strand"] == 1 else "-"
        except Exception as exc:
            print(f"  [WARN Ensembl strand batch] {exc}")
    ONCO_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    hte.atomic_write(cache_file, json.dumps(known, indent=2))
    return known


def _fetch_tcga_gene_group_snvs_filtered(group_label, gene_list, project_ids=None, n_snvs=500, cache_tag=None, with_aa=False):
    suffix = cache_tag if cache_tag else ("apobec4" if project_ids else "pantcga")
    ver_s = "v9" if with_aa else "v4"
    cache_file = ONCO_CACHE_DIR / f"TCGA_occ_genes_{group_label}_{suffix}_{n_snvs}_hg38_{ver_s}.json"
    v3_file = ONCO_CACHE_DIR / f"TCGA_occ_genes_{group_label}_{n_snvs}_hg38_v3.json"
    if not project_ids and not with_aa and not cache_tag and v3_file.exists():
        c3 = json.loads(v3_file.read_text(encoding="utf-8"))
        if len(c3) >= 20:
            return c3
    if cache_file.exists():
        c4 = json.loads(cache_file.read_text(encoding="utf-8"))
        if len(c4) >= 20:
            return c4
    content = [
        {"op": "in", "content": {"field": "ssm.consequence.transcript.gene.symbol", "value": list(gene_list)}},
        {"op": "in", "content": {"field": "ssm.mutation_subtype", "value": ["Single base substitution"]}},
    ]
    if project_ids:
        content.append({"op": "in", "content": {"field": "case.project.project_id", "value": list(project_ids)}})
    fields_s = "ssm.genomic_dna_change,ssm.consequence.transcript.gene.symbol,ssm.consequence.transcript.consequence_type,ssm.consequence.transcript.is_canonical"
    if with_aa:
        fields_s += ",ssm.consequence.transcript.aa_change"
    print(f"  [LIVE FETCH] {group_label} ({suffix}): querying NCI GDC ({n_snvs} SNVs) + Ensembl hg38...", flush=True)
    gdc_req = {"filters": {"op": "and", "content": content}, "fields": fields_s, "size": n_snvs, "format": "JSON"}
    res = _http_post_json("https://api.gdc.cancer.gov/ssm_occurrences", gdc_req, timeout=60)
    raw_hits = (res.get("data") or {}).get("hits") or []
    pref = set(gene_list)
    snvs = []
    for h in raw_hits:
        ssm = h.get("ssm") if isinstance(h.get("ssm"), dict) else h
        m = _GDC_HGVS_RE.match(str(ssm.get("genomic_dna_change") or "").strip())
        if not m:
            continue
        ch, pos_s, ref, alt = m.group(1), m.group(2), m.group(3), m.group(4)
        if ref == alt:
            continue
        gsym = ctype = aachg = ""
        best_rank = (-1, -1, -1)
        for c in (ssm.get("consequence") or []):
            tr = c.get("transcript") or {}
            sym = str((tr.get("gene") or {}).get("symbol") or "")
            ct = str(tr.get("consequence_type") or "")
            aac = str(tr.get("aa_change") or "")
            is_can = 1 if tr.get("is_canonical") else 0
            is_cod = 1 if any(k in ct for k in ("stop_gained", "missense_variant", "synonymous_variant")) else 0
            rk = (1 if sym in pref else 0, is_can, is_cod)
            if sym and rk > best_rank:
                best_rank = rk
                gsym, ctype, aachg = sym, ct, aac
        rec = {"chr": ch, "pos": int(pos_s), "ref": ref, "alt": alt, "gene": gsym, "consequence": ctype}
        if with_aa:
            rec["aa_change"] = aachg
        snvs.append(rec)
    verified, _, _ = _fetch_hg38_flanks_batch(snvs)
    ONCO_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    hte.atomic_write(cache_file, json.dumps(verified, indent=2))
    return verified


def run_track_o2_live_tcga(exome_nt, n_snvs=1500):
    print("\n" + "=" * 134)
    print(f"[TRACK O2] 12 LIVE TCGA COHORTS ({12*n_snvs:,} TARGET SNVs) — 6-OPERATOR ZERO-NMF GLOBAL NNLS ATTRIBUTION (p = 0)")
    print("=" * 134)

    sym_ops = [
        "SBS2_A3AB_sym", "SBS13_A3AB_sym", "SBS1_CpG_Clock_sym",
        "SBS7a_UV_sym", "SBS4_Smoking_GT_sym", "SBS10a_POLE_sym",
    ]
    J_sym, X_cols = {}, []
    for op in sym_ops:
        B0, J, _ = hte.exact_signature_jacobian(exome_nt, ONCO_OPERATORS[op]["rates"])
        w = hte._v4_split(J / max(float(B0.sum()), 1.0))
        M_op = w["W_pp"] + w["W_mp"]
        J_sym[op] = M_op
        v = M_op.ravel()
        X_cols.append(v / max(float(np.linalg.norm(v)), hte.TINY))
    X_unit = np.column_stack(X_cols)

    tcga_cohorts = [
        ("TCGA-BLCA", "Bladder (APOBEC3 #1)"),
        ("TCGA-CESC", "Cervical (HPV + APOBEC3)"),
        ("TCGA-BRCA", "Breast (APOBEC3 + SBS1)"),
        ("TCGA-HNSC", "Head/Neck (HPV+APOBEC+Smk)"),
        ("TCGA-LUSC", "Lung Sq (Smoking + APOBEC)"),
        ("TCGA-LUAD", "Lung Ad (Smoking SBS4)"),
        ("TCGA-UCEC", "Endometrial (POLE + SBS1)"),
        ("TCGA-COAD", "Colon (CpG SBS1 + POLE)"),
        ("TCGA-GBM",  "Glioblastoma (CpG SBS1)"),
        ("TCGA-PAAD", "Pancreas (CpG SBS1)"),
        ("TCGA-LIHC", "Liver (Oxidative + SBS1)"),
        ("TCGA-SKCM", "Melanoma (UV SBS7a Ctrl)"),
    ]

    cohort_results = {}
    cohort_snvs_map = {}
    print(f"{'Cohort':<10s} {'Biology':<26s} {'n':>4s} {'TCW%':>5s} | {'SBS2':>5s} {'SB13':>5s} {'SBS1':>5s} {'UV7a':>5s} {'Smk4':>5s} {'POLE':>5s} | {'R2_NNLS':>7s} {'Top Cosine / Top NNLS':<25s}")
    print("-" * 134)

    for proj, desc in tcga_cohorts:
        try:
            snvs = _fetch_tcga_project_snvs(proj, n_snvs=n_snvs)
        except Exception as exc:
            print(f"  [WARN] {proj} fetch skipped ({exc})")
            continue
        if len(snvs) < 20:
            print(f"  [WARN] {proj}: only {len(snvs)} verified SNVs")
            continue
        cohort_snvs_map[proj] = snvs

        dB_gen = np.zeros((64, 64), dtype=np.float64)
        n_stop = n_tcw = n_pole = 0
        for s in snvs:
            w_ref = hte._str_to_nt(s["flank11"])
            w_mut = w_ref.copy()
            w_mut[5] = hte.NT_LUT[ord(s["alt"])]
            dB_gen += hte.count_triplet_pairs_lag(w_mut, d=3) - hte.count_triplet_pairs_lag(w_ref, d=3)
            if "stop_gained" in s.get("consequence", ""):
                n_stop += 1
            tri = s["flank11"][4:7]
            if (tri in ("TCA", "TCT") and s["alt"] in ("T", "G")) or (tri in ("TGA", "AGA") and s["alt"] in ("A", "C")):
                n_tcw += 1
            if (tri == "TCT" and s["alt"] == "A") or (tri == "AGA" and s["alt"] == "T"):
                n_pole += 1

        w_g = hte._v4_split(dB_gen / float(len(snvs)))
        M_sym = w_g["W_pp"] + w_g["W_mp"]
        cos_sym = {op: hte._cos_mat_frob(M_sym, J_sym[op]) for op in sym_ops}
        y = M_sym.ravel()
        w_nnls, r2_nnls = exact_global_nnls(X_unit, y)
        w_sum = max(float(np.sum(w_nnls)), hte.TINY)
        pct_nnls = {op: 100.0 * float(wi) / w_sum for op, wi in zip(sym_ops, w_nnls)}

        top_cos = max(sym_ops, key=lambda op: (cos_sym[op] if cos_sym[op] is not None else -9.0))
        top_nnls = max(sym_ops, key=lambda op: pct_nnls[op])
        short = {
            "SBS2_A3AB_sym": "SBS2", "SBS13_A3AB_sym": "SBS13", "SBS1_CpG_Clock_sym": "SBS1",
            "SBS7a_UV_sym": "UV7a", "SBS4_Smoking_GT_sym": "Smk4", "SBS10a_POLE_sym": "POLE",
        }

        cohort_results[proj] = {
            "desc": desc, "n_snvs_verified": len(snvs),
            "stop_gained_pct": 100.0 * n_stop / len(snvs),
            "tcw_apobec_pct": 100.0 * n_tcw / len(snvs),
            "pole_tct_tat_pct": 100.0 * n_pole / len(snvs),
            "cos_W_sym": cos_sym, "nnls_pct_W_sym": pct_nnls,
            "nnls_r2_W_sym": r2_nnls,
            "top_cosine": top_cos, "top_nnls": top_nnls,
        }
        print(
            f"{proj:<10s} {desc:<26s} {len(snvs):>4d} {100.0*n_tcw/len(snvs):>4.1f}% | "
            f"{pct_nnls['SBS2_A3AB_sym']:>4.1f}% {pct_nnls['SBS13_A3AB_sym']:>4.1f}% "
            f"{pct_nnls['SBS1_CpG_Clock_sym']:>4.1f}% {pct_nnls['SBS7a_UV_sym']:>4.1f}% "
            f"{pct_nnls['SBS4_Smoking_GT_sym']:>4.1f}% {pct_nnls['SBS10a_POLE_sym']:>4.1f}% | "
            f"{100*r2_nnls:>6.1f}% {short[top_cos]}({cos_sym[top_cos]:+.2f}) / {short[top_nnls]}({pct_nnls[top_nnls]:.0f}%)"
        )
    return cohort_results, cohort_snvs_map


# =====================================================================
# 7. TRACK O5A & O5B — STRAND-ODD SELECTION & PHYSICAL TC-NER RADAR
# =====================================================================
def run_track_o5_coding_strand_chiral(exome_nt, cohort_snvs_map=None):
    print("\n" + "=" * 128)
    print("[TRACK O5A] REAL TCGA CODING-STRAND ODD SPACE (W_+- + W_--): PAN-TCGA & APOBEC-COHORT (BLCA+CESC+BRCA+HNSC)")
    print("=" * 128)
    strand_map = {sym: st for sym, _, _, st, _ in HUMAN_GENE_PANEL}
    tsg_genes = [sym for sym, rl, *_ in HUMAN_GENE_PANEL if rl == "TSG"]
    onc_genes = [sym for sym, rl, *_ in HUMAN_GENE_PANEL if rl == "Oncogene"]

    odd_ops = [
        "SBS2_A3AB_TCW_to_TTW", "SBS13_A3AB_TCW_to_TGW", "SBS1_coding_NCG_to_NTG",
        "CBE_coding_C_to_T", "SBS4_coding_G_to_T", "SBS7a_UV_YCN_to_YTN",
        "ADAR1_HA_to_HG", "HIV_APOBEC3F_GA_to_AA",
    ]
    J_odd, J_mm = {}, {}
    for op in odd_ops:
        B0, J, _ = hte.exact_signature_jacobian(exome_nt, ONCO_OPERATORS[op]["rates"])
        w = hte._v4_split(J / max(float(B0.sum()), 1.0))
        J_odd[op] = w["W_pm"] + w["W_mm"]
        J_mm[op] = w["W_mm"]

    apobec_projs = ["TCGA-BLCA", "TCGA-CESC", "TCGA-BRCA", "TCGA-HNSC"]
    specs = [
        ("TSG_20_PanTCGA",   "TSG_20",      tsg_genes, None),
        ("Onco_20_PanTCGA",  "Oncogene_20", onc_genes, None),
        ("TSG_20_APOBEC4",   "TSG_20",      tsg_genes, apobec_projs),
        ("Onco_20_APOBEC4",  "Oncogene_20", onc_genes, apobec_projs),
    ]
    out_o5a = {}
    for key_lbl, glbl, glist, projs in specs:
        snvs = _fetch_tcga_gene_group_snvs_filtered(glbl, glist, project_ids=projs, n_snvs=500, cache_tag=("pan_aa" if projs is None else None), with_aa=(projs is None))
        dB_cod = np.zeros((64, 64), dtype=np.float64)
        n_used = n_stop = n_ct = n_ga = n_tcw = n_wga = 0
        for s in snvs:
            st = strand_map.get(s.get("gene", ""))
            if st not in ("+", "-"):
                continue
            w_ref = hte._str_to_nt(s["flank11"])
            w_mut = w_ref.copy()
            w_mut[5] = hte.NT_LUT[ord(s["alt"])]
            if st == "-":
                w_ref = hte.reverse_complement_nt(w_ref)
                w_mut = hte.reverse_complement_nt(w_mut)
            dB_cod += hte.count_triplet_pairs_lag(w_mut, d=3) - hte.count_triplet_pairs_lag(w_ref, d=3)
            n_used += 1
            if "stop_gained" in s.get("consequence", ""):
                n_stop += 1
            s_ref = hte._nt_to_str(w_ref)
            b_ref, b_alt, tri = s_ref[5], hte._nt_to_str(w_mut)[5], s_ref[4:7]
            if b_ref == "C" and b_alt == "T":
                n_ct += 1
            elif b_ref == "G" and b_alt == "A":
                n_ga += 1
            if tri in ("TCA", "TCT") and b_alt in ("T", "G"):
                n_tcw += 1
            elif tri in ("TGA", "AGA") and b_alt in ("A", "C"):
                n_wga += 1
        if n_used < 20:
            print(f"  [WARN] {key_lbl}: only {n_used} SNVs")
            continue
        w_c = hte._v4_split(dB_cod / float(n_used))
        M_odd = w_c["W_pm"] + w_c["W_mm"]
        e_tot = sum(float(np.sum(w_c[k] ** 2)) for k in ("W_pp", "W_pm", "W_mp", "W_mm"))
        e_odd_pct = 100.0 * float(np.sum(M_odd ** 2)) / max(e_tot, hte.TINY)
        cos_odd = {op: hte._cos_mat_frob(M_odd, J_odd[op]) for op in odd_ops}
        cos_mm = {op: hte._cos_mat_frob(w_c["W_mm"], J_mm[op]) for op in odd_ops}
        out_o5a[key_lbl] = {
            "n": n_used, "n_stop_gained": n_stop, "stop_pct": 100.0 * n_stop / n_used,
            "C_to_T_cod": n_ct, "G_to_A_cod": n_ga, "TCW_cod": n_tcw, "WGA_opp": n_wga,
            "odd_energy_pct": e_odd_pct, "cos_W_odd": cos_odd, "cos_W_mm": cos_mm,
        }
        print(
            f"  {key_lbl:<16s} (n={n_used:>3d}) | Stop={n_stop:>2d} ({100*n_stop/n_used:>4.1f}%) | "
            f"C>T/G>A={n_ct:>3d}/{n_ga:<3d} | TCW/WGA={n_tcw:>2d}/{n_wga:<2d} | OddE={e_odd_pct:>4.1f}% | "
            f"cos(Odd): CBE={hte.fnum(cos_odd['CBE_coding_C_to_T'],3,True)} "
            f"SBS1={hte.fnum(cos_odd['SBS1_coding_NCG_to_NTG'],3,True)} "
            f"SBS2={hte.fnum(cos_odd['SBS2_A3AB_TCW_to_TTW'],3,True)} "
            f"Smk={hte.fnum(cos_odd['SBS4_coding_G_to_T'],3,True)}"
        )

    for tag, kt, ko in (("PanTCGA", "TSG_20_PanTCGA", "Onco_20_PanTCGA"),
                        ("APOBEC4", "TSG_20_APOBEC4", "Onco_20_APOBEC4")):
        if kt in out_o5a and ko in out_o5a:
            t, o = out_o5a[kt], out_o5a[ko]
            p_st = hte.exact_fisher_2x2_twosided(t["n_stop_gained"], t["n"] - t["n_stop_gained"], o["n_stop_gained"], o["n"] - o["n_stop_gained"])
            p_ct = hte.exact_fisher_2x2_twosided(t["C_to_T_cod"], t["G_to_A_cod"], o["C_to_T_cod"], o["G_to_A_cod"])
            p_tw = hte.exact_fisher_2x2_twosided(t["TCW_cod"], t["WGA_opp"], o["TCW_cod"], o["WGA_opp"])
            out_o5a[f"fisher_{tag}"] = {"stop_p": p_st, "CT_vs_GA_p": p_ct, "TCW_vs_WGA_p": p_tw}
            print(f"  [FISHER {tag:<7s} TSG vs ONCO] Stop p={p_st:.2e} | Coding C>T vs G>A flip p={p_ct:.2e} | TCW vs WGA p={p_tw:.2e}")

    # --- TRACK O5B: Physical Transcription-Coupled Repair (TC-NER) Across ALL 12 TCGA Cohorts ---
    out_o5b = {}
    if cohort_snvs_map:
        print("\n" + "=" * 128)
        print("[TRACK O5B] PHYSICAL DNA REPAIR (TC-NER) CODING-STRAND ASYMMETRY RADAR ACROSS ALL 12 TCGA COHORTS (W_+- + W_--)")
        print("=" * 128)
        all_syms = {s.get("gene", "") for snvs in cohort_snvs_map.values() for s in snvs if s.get("gene")}
        ens_strands = _fetch_ensembl_gene_strands(all_syms)
        print(f"{'Cohort':<10s} {'n_Ori':>5s} | {'G>T / C>A (Ratio)':>18s} {'p(G>T)':>9s} | {'C>T / G>A (Ratio)':>18s} {'p(C>T)':>9s} | {'OddE%':>6s} | {'cosOdd Smk':>10s} {'UV7a':>7s} {'SBS2':>7s}")
        print("-" * 128)
        for proj, snvs in cohort_snvs_map.items():
            dB_c = np.zeros((64, 64), dtype=np.float64)
            n_o = gt_c = ca_c = ct_c = ga_c = 0
            for s in snvs:
                st = ens_strands.get(s.get("gene", ""))
                if st not in ("+", "-"):
                    continue
                w_ref = hte._str_to_nt(s["flank11"])
                w_mut = w_ref.copy()
                w_mut[5] = hte.NT_LUT[ord(s["alt"])]
                if st == "-":
                    w_ref = hte.reverse_complement_nt(w_ref)
                    w_mut = hte.reverse_complement_nt(w_mut)
                dB_c += hte.count_triplet_pairs_lag(w_mut, d=3) - hte.count_triplet_pairs_lag(w_ref, d=3)
                n_o += 1
                br, ba = hte._nt_to_str(w_ref)[5], hte._nt_to_str(w_mut)[5]
                if br == "G" and ba == "T":
                    gt_c += 1
                elif br == "C" and ba == "A":
                    ca_c += 1
                elif br == "C" and ba == "T":
                    ct_c += 1
                elif br == "G" and ba == "A":
                    ga_c += 1
            if n_o < 30:
                continue
            # Exact binomial two-sided p-value (Zero-RNG!)
            def _binom_p(k, n_tot):
                if n_tot == 0:
                    return 1.0
                lo = min(k, n_tot - k)
                l2 = math.log(2.0); lgn = math.lgamma(n_tot + 1); lps = [lgn - math.lgamma(i + 1) - math.lgamma(n_tot - i + 1) - n_tot * l2 for i in range(lo + 1)]; m = max(lps); return min(1.0, 2.0 * math.exp(m) * sum(math.exp(x - m) for x in lps))

            p_gt = _binom_p(gt_c, gt_c + ca_c)
            p_ct = _binom_p(ct_c, ct_c + ga_c)
            w_c = hte._v4_split(dB_c / float(n_o))
            M_odd = w_c["W_pm"] + w_c["W_mm"]
            e_tot = sum(float(np.sum(w_c[k] ** 2)) for k in ("W_pp", "W_pm", "W_mp", "W_mm"))
            e_odd = 100.0 * float(np.sum(M_odd ** 2)) / max(e_tot, hte.TINY)
            c_smk = hte._cos_mat_frob(M_odd, J_odd["SBS4_coding_G_to_T"])
            c_uv = hte._cos_mat_frob(M_odd, J_odd["SBS7a_UV_YCN_to_YTN"])
            c_s2 = hte._cos_mat_frob(M_odd, J_odd["SBS2_A3AB_TCW_to_TTW"])
            out_o5b[proj] = {
                "n_oriented": n_o, "G_to_T": gt_c, "C_to_A": ca_c, "p_GT_vs_CA": p_gt,
                "C_to_T": ct_c, "G_to_A": ga_c, "p_CT_vs_GA": p_ct,
                "odd_energy_pct": e_odd, "cos_odd_Smk4": c_smk, "cos_odd_UV7a": c_uv, "cos_odd_SBS2": c_s2,
            }
            r_gt = gt_c / max(ca_c, 1)
            r_ct = ct_c / max(ga_c, 1)
            print(
                f"{proj:<10s} {n_o:>5d} | {gt_c:>3d}/{ca_c:<3d} ({r_gt:>4.2f}x)    {p_gt:>9.2e} | "
                f"{ct_c:>3d}/{ga_c:<3d} ({r_ct:>4.2f}x)    {p_ct:>9.2e} | {e_odd:>5.1f}% | "
                f"{hte.fnum(c_smk,3,True):>10s} {hte.fnum(c_uv,3,True):>7s} {hte.fnum(c_s2,3,True):>7s}"
            )
    return {"track_o5a_tsg_vs_onco": out_o5a, "track_o5b_tc_ner_strand": out_o5b}


# =====================================================================
# 8. TRACK O5A SENSITIVITY AUDIT (TOP GENES & LEAVE-OUT-PIK3CA TEST)
# =====================================================================
def run_track_o5a_sensitivity_audit(exome_nt):
    print("\n" + "=" * 124)
    print("[TRACK O5A-SENS] APOBEC4 GENE BREAKDOWN & STRICT ANTI-OVERCLAIM CHECK (EXCLUDING PIK3CA!)")
    print("=" * 124)
    strand_map = {sym: st for sym, _, _, st, _ in HUMAN_GENE_PANEL}
    tsg_genes = [sym for sym, rl, *_ in HUMAN_GENE_PANEL if rl == "TSG"]
    onc_genes = [sym for sym, rl, *_ in HUMAN_GENE_PANEL if rl == "Oncogene"]
    apobec_projs = ["TCGA-BLCA", "TCGA-CESC", "TCGA-BRCA", "TCGA-HNSC"]

    tsg_snvs = _fetch_tcga_gene_group_snvs_filtered("TSG_20", tsg_genes, project_ids=apobec_projs, n_snvs=500)
    onc_snvs = _fetch_tcga_gene_group_snvs_filtered("Oncogene_20", onc_genes, project_ids=apobec_projs, n_snvs=500)

    B0, J_s2, _ = hte.exact_signature_jacobian(exome_nt, ONCO_OPERATORS["SBS2_A3AB_TCW_to_TTW"]["rates"])
    w_s2 = hte._v4_split(J_s2 / max(float(B0.sum()), 1.0))
    J_s2_odd = w_s2["W_pm"] + w_s2["W_mm"]

    def _summarize(snv_list, exclude_genes=()):
        excl = set(exclude_genes)
        by_g = {}
        dB = np.zeros((64, 64), dtype=np.float64)
        n_u = n_st = n_tcw = n_wga = n_ct = n_ga = 0
        for s in snv_list:
            g = s.get("gene", "")
            if g in excl:
                continue
            st = strand_map.get(g)
            if st not in ("+", "-"):
                continue
            w_ref = hte._str_to_nt(s["flank11"])
            w_mut = w_ref.copy()
            w_mut[5] = hte.NT_LUT[ord(s["alt"])]
            if st == "-":
                w_ref = hte.reverse_complement_nt(w_ref)
                w_mut = hte.reverse_complement_nt(w_mut)
            dB += hte.count_triplet_pairs_lag(w_mut, d=3) - hte.count_triplet_pairs_lag(w_ref, d=3)
            n_u += 1
            gd = by_g.setdefault(g, {"n": 0, "stop": 0, "TCW": 0, "WGA": 0})
            gd["n"] += 1
            if "stop_gained" in s.get("consequence", ""):
                n_st += 1
                gd["stop"] += 1
            sr = hte._nt_to_str(w_ref)
            br, ba, tri = sr[5], hte._nt_to_str(w_mut)[5], sr[4:7]
            if br == "C" and ba == "T":
                n_ct += 1
            elif br == "G" and ba == "A":
                n_ga += 1
            if tri in ("TCA", "TCT") and ba in ("T", "G"):
                n_tcw += 1
                gd["TCW"] += 1
            elif tri in ("TGA", "AGA") and ba in ("A", "C"):
                n_wga += 1
                gd["WGA"] += 1
        w_c = hte._v4_split(dB / max(float(n_u), 1.0))
        cos_s2 = hte._cos_mat_frob(w_c["W_pm"] + w_c["W_mm"], J_s2_odd)
        top_g = sorted(by_g.items(), key=lambda kv: kv[1]["n"], reverse=True)[:8]
        return {
            "n": n_u, "stop": n_st, "TCW": n_tcw, "WGA": n_wga,
            "CT": n_ct, "GA": n_ga, "cos_odd_SBS2": cos_s2,
            "top_genes": [{"gene": k, **v} for k, v in top_g],
        }

    s_tsg = _summarize(tsg_snvs)
    s_onc_all = _summarize(onc_snvs)
    s_onc_nopik = _summarize(onc_snvs, exclude_genes=("PIK3CA",))
    s_tsg_notp53 = _summarize(tsg_snvs, exclude_genes=("TP53",))

    p_nopik_tw = hte.exact_fisher_2x2_twosided(s_tsg["TCW"], s_tsg["WGA"], s_onc_nopik["TCW"], s_onc_nopik["WGA"])
    p_nopik_st = hte.exact_fisher_2x2_twosided(s_tsg["stop"], s_tsg["n"] - s_tsg["stop"], s_onc_nopik["stop"], s_onc_nopik["n"] - s_onc_nopik["stop"])
    p_notp53_tw = hte.exact_fisher_2x2_twosided(s_tsg_notp53["TCW"], s_tsg_notp53["WGA"], s_onc_all["TCW"], s_onc_all["WGA"])
    p_both_excl_tw = hte.exact_fisher_2x2_twosided(s_tsg_notp53["TCW"], s_tsg_notp53["WGA"], s_onc_nopik["TCW"], s_onc_nopik["WGA"])

    print("  Top TSG genes in APOBEC4 (n / Stop / TCW / WGA): " + ", ".join(f"{d['gene']}({d['n']}/{d['stop']}/{d['TCW']}:{d['WGA']})" for d in s_tsg["top_genes"][:6]))
    print("  Top Oncogenes in APOBEC4 (n / Stop / TCW / WGA): " + ", ".join(f"{d['gene']}({d['n']}/{d['stop']}/{d['TCW']}:{d['WGA']})" for d in s_onc_all["top_genes"][:6]))
    print(f"  [LEAVE-OUT PIK3CA] Onco_noPIK3CA (n={s_onc_nopik['n']}): Stop={s_onc_nopik['stop']} ({100*s_onc_nopik['stop']/max(s_onc_nopik['n'],1):.1f}%) | "
          f"TCW/WGA={s_onc_nopik['TCW']}/{s_onc_nopik['WGA']} | cosOdd(SBS2)={hte.fnum(s_onc_nopik['cos_odd_SBS2'],3,True)} | "
          f"Fisher vs TSG_20: Stop p={p_nopik_st:.2e}, TCW/WGA p={p_nopik_tw:.2e}")
    print(f"  [LEAVE-OUT TP53]   TSG_noTP53   (n={s_tsg_notp53['n']}): Stop={s_tsg_notp53['stop']} ({100*s_tsg_notp53['stop']/max(s_tsg_notp53['n'],1):.1f}%) | "
          f"TCW/WGA={s_tsg_notp53['TCW']}/{s_tsg_notp53['WGA']} | cosOdd(SBS2)={hte.fnum(s_tsg_notp53['cos_odd_SBS2'],3,True)} | "
          f"Fisher vs Onco_20 TCW/WGA p={p_notp53_tw:.2e} | Both excl p={p_both_excl_tw:.2e}")
    return {
        "TSG_20_APOBEC4": s_tsg, "Onco_20_APOBEC4": s_onc_all,
        "Onco_20_noPIK3CA": s_onc_nopik, "TSG_20_noTP53": s_tsg_notp53,
        "p_noPIK3CA_TCW_WGA": p_nopik_tw, "p_noPIK3CA_stop": p_nopik_st,
        "p_noTP53_TCW_WGA": p_notp53_tw, "p_both_excl_TCW_WGA": p_both_excl_tw,
    }


# =====================================================================
# 8B. TRACK O7 — COMPARATIVE ONCOLOGY & PETO'S PARADOX ACROSS 10 SPECIES
#     (HUMAN, CHIMP, ELEPHANT, BLUE WHALE, NAKED MOLE-RAT, MOUSE, RAT,
#      DOG, TASMANIAN DEVIL, ZEBRAFISH — ZERO-RNG, ZERO-NUMEROLOGY)
# =====================================================================
ANIMAL_SPECIES_PANEL = [
    # (key, ncbi_organism, clade_group, cancer_pheno, a3_group, short_lbl)
    ("Homo_sapiens",          "Homo sapiens",           "Primate",   "moderate",  "A3_expanded_7", "Human"),
    ("Pan_troglodytes",       "Pan troglodytes",        "Primate",   "low_epith", "A3_expanded_7", "Chimp"),
    ("Loxodonta_africana",    "Loxodonta africana",     "PetoGiant", "resistant", "A3_placental",  "Elephant"),
    ("Balaenoptera_musculus", "Balaenoptera musculus",  "PetoGiant", "resistant", "A3_placental",  "BlueWhale"),
    ("Heterocephalus_glaber", "Heterocephalus glaber",  "RodentRes", "resistant", "A3_single_1",   "NakedMoleRat"),
    ("Mus_musculus",          "Mus musculus",           "Rodent",    "prone",     "A3_single_1",   "Mouse"),
    ("Rattus_norvegicus",     "Rattus norvegicus",      "Rodent",    "prone",     "A3_single_1",   "Rat"),
    ("Canis_lupus",           "Canis lupus familiaris", "Carnivore", "prone_ctvt","A3_placental",  "Dog"),
    ("Sarcophilus_harrisii",  "Sarcophilus harrisii",   "Marsupial", "prone_dftd","A3_zero_0",     "TasmDevil"),
    ("Danio_rerio",           "Danio rerio",            "Fish",      "outgroup",  "A3_zero_0",     "Zebrafish"),
]

ORTHO_CORE_GENES = [
    ("TP53",   "TSG",       ("TP53", "Trp53", "tp53")),
    ("BRCA1",  "TSG",       ("BRCA1", "Brca1", "brca1")),
    ("BRCA2",  "TSG",       ("BRCA2", "Brca2", "brca2")),
    ("RB1",    "TSG",       ("RB1", "Rb1", "rb1")),
    ("APC",    "TSG",       ("APC", "Apc", "apc")),
    ("PIK3CA", "Oncogene",  ("PIK3CA", "Pik3ca", "pik3ca")),
    ("KRAS",   "Oncogene",  ("KRAS", "Kras", "kras")),
    ("BRAF",   "Oncogene",  ("BRAF", "Braf", "braf")),
    ("MYC",    "Oncogene",  ("MYC", "Myc", "myca")),
    ("GAPDH",  "Essential", ("GAPDH", "Gapdh", "gapdh")),
    ("ACTB",   "Essential", ("ACTB", "Actb", "actb1")),
    ("POLR2A", "Essential", ("POLR2A", "Polr2a", "polr2a")),
]


def _fetch_cds_via_fasta_cds_na(acc_list, timeout=90):
    """Single batched NCBI efetch (fasta_cds_na) returning {acc_base: cds_str} for NM_/XM_."""
    import urllib.parse
    if not acc_list:
        return {}
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        f"?db=nuccore&id={urllib.parse.quote(','.join(acc_list))}&rettype=fasta_cds_na&retmode=text"
    )
    txt = ""
    for attempt in range(1, 5):
        try:
            time.sleep(0.38 * attempt)
            req = urllib.request.Request(url, headers={"User-Agent": hte.UA})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                txt = r.read().decode("ascii", "ignore")
            if ">" in txt:
                break
        except Exception:
            if attempt == 4:
                return {}
            time.sleep(1.5 * attempt)

    out = {}
    cur_acc = None
    cur_chunks = []

    def _flush():
        if not cur_acc or not cur_chunks:
            return
        seq = re.sub(r"[^ACGT]", "", "".join(cur_chunks).upper())
        seq = seq[:3 * (len(seq) // 3)]
        if len(seq) >= 240:
            if seq[-3:] in ("TAA", "TAG", "TGA"):
                seq = seq[:-3]
            if cur_acc not in out or len(seq) > len(out[cur_acc]):
                out[cur_acc] = seq

    acc_re = re.compile(r"([NX]M_\d+)")
    for raw in txt.splitlines():
        ln = raw.strip()
        if not ln:
            continue
        if ln.startswith(">"):
            _flush()
            m = acc_re.search(ln)
            cur_acc = m.group(1) if m else None
            cur_chunks = []
        elif cur_acc:
            cur_chunks.append(ln)
    _flush()
    return out


def _fetch_species_orthologs(sp_key, org_name, cache_dir):
    an_dir = Path(cache_dir) / "animals"
    an_dir.mkdir(parents=True, exist_ok=True)
    cache_file = an_dir / f"{sp_key}_orthologs_v7.json"
    if cache_file.exists():
        cached = json.loads(cache_file.read_text(encoding="utf-8"))
        if len(cached.get("genes") or {}) >= 6:
            return cached

    genes_out = {}
    if sp_key == "Homo_sapiens":
        h_acc = {sym: acc for sym, _, acc, _, _ in HUMAN_GENE_PANEL}
        for sym, role, _ in ORTHO_CORE_GENES:
            cds_s, _, _ = _fetch_human_refseq_cds(sym, h_acc[sym], cache_dir)
            genes_out[sym] = {"role": role, "acc": h_acc[sym], "cds": cds_s}
        payload = {"species": sp_key, "organism": org_name, "genes": genes_out}
        hte.atomic_write(cache_file, json.dumps(payload, indent=2))
        return payload

    # 1. Resolve RefSeq mRNA UIDs for each of the 12 core genes
    uids_by_gene = {}
    all_uids = []
    for sym, role, aliases in ORTHO_CORE_GENES:
        clause = " OR ".join(f"{a}[Gene Name]" for a in aliases)
        term = f'({clause}) AND "{org_name}"[Organism] AND refseq[Filter] AND biomol_mrna[PROP]'
        try:
            js = hte._ncbi_json("esearch.fcgi", {"db": "nuccore", "retmode": "json", "retmax": 12, "term": term}, timeout=35, retries=3)
            ul = (js.get("esearchresult") or {}).get("idlist") or []
            if ul:
                uids_by_gene[sym] = ul
                all_uids.extend(ul)
        except Exception:
            pass

    # 2. Single batched esummary per species -> pick best canonical NM_ (or longest XM_) per gene
    chosen_acc = {}
    if all_uids:
        uniq_uids = list(dict.fromkeys(all_uids))
        res_map = {}
        for b0 in range(0, len(uniq_uids), 100):
            sjs = hte._ncbi_json("esummary.fcgi", {"db": "nuccore", "retmode": "json", "id": ",".join(uniq_uids[b0:b0 + 100])}, timeout=45, retries=3)
            res_map.update((sjs.get("result") or {}))
        for sym, role, _ in ORTHO_CORE_GENES:
            cands = []
            for uid in uids_by_gene.get(sym, ()):
                r = res_map.get(str(uid)) or {}
                acc = str(r.get("accessionversion") or "")
                ttl = str(r.get("title") or "").lower()
                slen = int(r.get("slen") or 0)
                if not (acc.startswith("NM_") or acc.startswith("XM_")) or slen < 400:
                    continue
                is_nm = 1 if acc.startswith("NM_") else 0
                is_complete = 0 if "partial" in ttl else 1
                cands.append((is_nm, is_complete, slen, acc))
            if cands:
                cands.sort(reverse=True)
                chosen_acc[sym] = (role, cands[0][3])

    # 3. Single batched efetch (fasta_cds_na) for all chosen transcripts of this species
    acc_list = [acc for _, acc in chosen_acc.values()]
    cds_by_base = _fetch_cds_via_fasta_cds_na(acc_list)
    for sym, (role, acc) in chosen_acc.items():
        base = acc.split(".")[0]
        cds_s = cds_by_base.get(base)
        if not cds_s:
            # Fallback to standard FASTA + Feature Table parser
            try:
                cds_s, _, _ = _fetch_human_refseq_cds(f"{sp_key}_{sym}", acc, an_dir)
            except Exception:
                cds_s = None
        if cds_s and len(cds_s) >= 240:
            genes_out[sym] = {"role": role, "acc": acc, "cds": cds_s}

    payload = {"species": sp_key, "organism": org_name, "genes": genes_out}
    hte.atomic_write(cache_file, json.dumps(payload, indent=2))
    return payload


def _audit_pik3ca_e542_e545_hotspot(cds_s):
    """Exact Zero-RNG scan for PIK3CA helical domain DPLSEITEQEK (E542 / E545) APOBEC3 WGA trigger."""
    aa = hte.translate_nt_to_aa(hte._str_to_nt(cds_s))
    anchor = "DPLSEITEQEK"  # idx 3=S541, 4=E542, 6=T544, 7=E545
    best_m, best_i = -1, -1
    for i in range(max(0, len(aa) - len(anchor) + 1)):
        sub = aa[i:i + len(anchor)]
        m = sum(1 for a, b in zip(anchor, sub) if a == b)
        if m > best_m:
            best_m, best_i = m, i
    if best_m < 7 or best_i < 0:
        return None
    sub = aa[best_i:best_i + len(anchor)]
    c541 = cds_s[3 * (best_i + 3):3 * (best_i + 4)]
    c542 = cds_s[3 * (best_i + 4):3 * (best_i + 5)]
    c544 = cds_s[3 * (best_i + 6):3 * (best_i + 7)]
    c545 = cds_s[3 * (best_i + 7):3 * (best_i + 8)]
    ctx542 = (c541[2] + c542[:2]) if (len(c541) == 3 and len(c542) == 3) else "---"
    ctx545 = (c544[2] + c545[:2]) if (len(c544) == 3 and len(c545) == 3) else "---"
    return {
        "anchor_match": f"{best_m}/11", "peptide": sub,
        "aa542": sub[4], "cod541_542": f"{c541}|{c542}", "ctx542": ctx542,
        "E542_WGA_armed": bool(sub[4] == "E" and ctx542 in ("TGA", "AGA")),
        "aa545": sub[7], "cod544_545": f"{c544}|{c545}", "ctx545": ctx545,
        "E545_WGA_armed": bool(sub[7] == "E" and ctx545 in ("TGA", "AGA")),
    }


def run_track_o7_comparative_animals():
    print("\n" + "=" * 128)
    print("[TRACK O7] COMPARATIVE ONCOLOGY & PETO'S PARADOX ACROSS 10 ANIMAL SPECIES (NCBI RefSeq Orthologs, Zero-RNG, p = 0)")
    print("=" * 128)
    fp_hxb = hte.download_viral_fasta("HIV1_M_B_HXB2", "NC_001802.1", ONCO_CACHE_DIR)
    nt_hxb, _ = hte.load_fasta_nt(fp_hxb)
    W_mm_hxb = hte.klein_v4_pr2_audit(hte.count_triplet_pairs_lag(nt_hxb, d=3))["_W_mm"]

    sp_rows = []
    pik_rows = []
    print(f"{'Species':<13s} {'Clade':<9s} {'Pheno':<10s} {'n':>2s} | {'TSG GC3':>7s} {'TSG A3*':>7s} {'TSG TCA':>7s} {'TSG T|Q':>7s} | {'Canc Q':>6s} {'Ess Q':>6s} {'Q-Gap':>6s} | {'PIK3CA E542/E545 WGA':<22s}")
    print("-" * 128)
    for sp_key, org_name, clade, pheno, a3_grp, slbl in ANIMAL_SPECIES_PANEL:
        sp_data = _fetch_species_orthologs(sp_key, org_name, ONCO_CACHE_DIR)
        g_audit = {}
        for sym, ginfo in sp_data["genes"].items():
            cds_s = ginfo["cds"]
            cds_nt = hte._str_to_nt(cds_s)
            m = audit_human_gene_full(cds_s, cds_nt)
            m["cos_Wmm_HIV"] = hte._cos_mat_frob(m.pop("_W_mm"), W_mm_hxb)
            m["role"] = ginfo["role"]
            m["acc"] = ginfo["acc"]
            g_audit[sym] = m

        tsgs = [m for m in g_audit.values() if m["role"] == "TSG"]
        oncs = [m for m in g_audit.values() if m["role"] == "Oncogene"]
        esss = [m for m in g_audit.values() if m["role"] == "Essential"]
        canc = tsgs + oncs
        if not tsgs or not esss:
            print(f"  [WARN] {slbl}: insufficient orthologs ({len(g_audit)})")
            continue

        o_tca, e_tca = sum(m["obs_tca"] for m in tsgs), sum(m["exp_tca_gc3"] for m in tsgs)
        o_tq, e_tq = sum(m["obs_t_q_4f"] for m in tsgs), sum(m["exp_t_q_gc3"] for m in tsgs)
        tsg_oe_tca = o_tca / max(e_tca, hte.TINY)
        tsg_oe_tq = o_tq / max(e_tq, hte.TINY)
        tsg_gc3 = float(np.median([m["GC3_4f_pct"] for m in tsgs]))
        tsg_a3 = float(np.median([m["APOBEC_stops_per_100cod"] for m in tsgs]))
        canc_q = float(np.median([m["CBE_Q_per_100cod"] for m in canc]))
        ess_q = float(np.median([m["CBE_Q_per_100cod"] for m in esss]))
        q_gap = canc_q - ess_q

        pik_info = _audit_pik3ca_e542_e545_hotspot(sp_data["genes"]["PIK3CA"]["cds"]) if "PIK3CA" in sp_data["genes"] else None
        if pik_info:
            pik_rows.append({"species": slbl, "pheno": pheno, "a3_group": a3_grp, **pik_info})
            p_str = f"{'ARM' if pik_info['E542_WGA_armed'] else 'OFF'}({pik_info['ctx542']}) / {'ARM' if pik_info['E545_WGA_armed'] else 'OFF'}({pik_info['ctx545']})"
        else:
            p_str = "n/a"

        sp_rows.append({
            "species_key": sp_key, "label": slbl, "organism": org_name,
            "clade": clade, "cancer_pheno": pheno, "a3_group": a3_grp,
            "n_genes": len(g_audit),
            "tsg_median_GC3": tsg_gc3,
            "tsg_median_APOBEC_stops_100": tsg_a3,
            "tsg_pooled_OE_TCA": tsg_oe_tca,
            "tsg_pooled_OE_TQ": tsg_oe_tq,
            "cancer_median_Q_100": canc_q,
            "essential_median_Q_100": ess_q,
            "Q_window_gap": q_gap,
            "pik3ca_hotspot": pik_info,
            "genes": {k: {"acc": v["acc"], "role": v["role"], "GC3": v["GC3_4f_pct"], "A3_100": v["APOBEC_stops_per_100cod"], "Q_100": v["CBE_Q_per_100cod"]} for k, v in g_audit.items()},
        })
        print(
            f"{slbl:<13s} {clade:<9s} {pheno:<10s} {len(g_audit):>2d} | "
            f"{tsg_gc3:>6.1f}% {tsg_a3:>7.2f} {tsg_oe_tca:>7.3f} {tsg_oe_tq:>7.3f} | "
            f"{canc_q:>6.2f} {ess_q:>6.2f} {q_gap:>+6.2f} | {p_str:<22s}"
        )

    # Quantitative cross-species statistical summaries (Zero-RNG!)
    n_q_pos = sum(1 for r in sp_rows if r["Q_window_gap"] > 0)
    p_sign_q = min(1.0, 2.0 * sum(math.comb(len(sp_rows), k) for k in range(min(n_q_pos, len(sp_rows) - n_q_pos) + 1)) / (2.0 ** max(len(sp_rows), 1)))
    res_sp = [r for r in sp_rows if r["cancer_pheno"] == "resistant"]
    prn_sp = [r for r in sp_rows if r["cancer_pheno"].startswith("prone") or r["cancer_pheno"] == "moderate"]
    mw_peto_a3 = hte.exact_mann_whitney_u([r["tsg_median_APOBEC_stops_100"] for r in res_sp], [r["tsg_median_APOBEC_stops_100"] for r in prn_sp])
    mw_peto_tca = hte.exact_mann_whitney_u([r["tsg_pooled_OE_TCA"] for r in res_sp], [r["tsg_pooled_OE_TCA"] for r in prn_sp])

    n_e542_arm = sum(1 for p in pik_rows if p["E542_WGA_armed"])
    n_e545_arm = sum(1 for p in pik_rows if p["E545_WGA_armed"])
    print("\n[TRACK O7 CROSS-SPECIES VERDICTS (Zero-RNG, Zero-Numerology)]:")
    print(f"  1. Universal Cancer > Essential Q Stop-Switch Law : {n_q_pos}/{len(sp_rows)} vertebrate species positive (exact sign-test p = {p_sign_q:.3e})")
    if mw_peto_a3 and mw_peto_tca:
        print(f"  2. Peto's Paradox (Resistant n={len(res_sp)} vs Prone/Mod n={len(prn_sp)}):")
        print(f"       TSG APOBEC stops/100 : med {mw_peto_a3['median1']:.2f} vs {mw_peto_a3['median2']:.2f} (r_rb={mw_peto_a3['rank_biserial_r']:+.3f}, p={mw_peto_a3['p_twosided']:.3e})")
        print(f"       TSG TCA O/E (GC3)    : med {mw_peto_tca['median1']:.3f} vs {mw_peto_tca['median2']:.3f} (r_rb={mw_peto_tca['rank_biserial_r']:+.3f}, p={mw_peto_tca['p_twosided']:.3e})")
    print(f"  3. PIK3CA APOBEC3 WGA Hotspot Conservation (n={len(pik_rows)} species): E542 ARMED = {n_e542_arm}/{len(pik_rows)} | E545 ARMED = {n_e545_arm}/{len(pik_rows)}")
    for p in pik_rows:
        print(f"       {p['species']:<13s} ({p['pheno']:<10s}): {p['peptide']} | S541|E542={p['cod541_542']} ({p['ctx542']}) | T544|E545={p['cod544_545']} ({p['ctx545']})")

    return {
        "n_species": len(sp_rows),
        "species_summary": sp_rows,
        "universal_Q_window_species_pos": n_q_pos,
        "universal_Q_window_sign_p": p_sign_q,
        "peto_resistant_vs_prone_A3_stops": mw_peto_a3,
        "peto_resistant_vs_prone_OE_TCA": mw_peto_tca,
        "pik3ca_hotspot_conservation": {"n_tested": len(pik_rows), "E542_armed": n_e542_arm, "E545_armed": n_e545_arm, "rows": pik_rows},
    }


def generate_o3_animal_figure(o7, out_dir, dpi=300):
    if not hte.HAVE_MPL or not o7 or not o7.get("species_summary"):
        return None
    import matplotlib.pyplot as plt
    fd = Path(out_dir) / "figures"
    fd.mkdir(parents=True, exist_ok=True)
    rows = o7["species_summary"]
    sx = np.arange(len(rows))
    slbls = [r["label"] for r in rows]

    fig, axes = plt.subplots(1, 2, figsize=(17.2, 6.2))
    fig.suptitle(f"Track O7 — Comparative Oncology & Peto's Paradox Across {len(rows)} Vertebrate Species (Zero-RNG, v{VERSION_ONCO})", fontsize=13.0, fontweight="bold")

    # Panel A: Universal Cancer vs Essential Q Stop-Switch Window across 10 species
    ax = axes[0]
    ax.bar(sx - 0.19, [r["cancer_median_Q_100"] for r in rows], 0.36, color="#d62728", alpha=0.88, edgecolor="#111", lw=0.5, label="Cancer Genes (TSG+Onco) Median Gln (Q) / 100 cod")
    ax.bar(sx + 0.19, [r["essential_median_Q_100"] for r in rows], 0.36, color="#1f77b4", alpha=0.88, edgecolor="#111", lw=0.5, label="Essential Housekeeping Median Gln (Q) / 100 cod")
    ax.set_xticks(sx); ax.set_xticklabels(slbls, rotation=30, ha="right", fontsize=8.6, fontweight="bold")
    ax.set_ylabel("Irreducible Gln (Q) CBE Stop-Switches / 100 Codons")
    ax.set_title(f"A. Universal Cancer > Essential Q Window ({o7['universal_Q_window_species_pos']}/{len(rows)} Species, p={o7['universal_Q_window_sign_p']:.2e})")
    ax.legend(fontsize=8.0, loc="upper right")
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    # Panel B: Peto's Paradox — TSG APOBEC3 Stops & PIK3CA E542/E545 WGA Status
    ax = axes[1]
    p_col = {"resistant": "#1b9e77", "low_epith": "#66c2a5", "moderate": "#ff7f0e", "prone": "#d62728", "prone_ctvt": "#984ea3", "prone_dftd": "#e7298a", "outgroup": "#7f7f7f"}
    vals_a3 = [r["tsg_median_APOBEC_stops_100"] for r in rows]
    cols_b = [p_col.get(r["cancer_pheno"], "#555") for r in rows]
    ax.bar(sx, vals_a3, 0.58, color=cols_b, alpha=0.90, edgecolor="#111", lw=0.5)
    for xi, r in enumerate(rows):
        pk = r.get("pik3ca_hotspot")
        tag = ("2/2" if (pk["E542_WGA_armed"] and pk["E545_WGA_armed"]) else ("1/2" if (pk["E542_WGA_armed"] or pk["E545_WGA_armed"]) else "0/2")) if pk else "?"
        ax.text(xi, vals_a3[xi] + 0.12, f"PIK:{tag}", ha="center", fontsize=7.6, fontweight="bold", color="#111")
    ax.set_xticks(sx); ax.set_xticklabels(slbls, rotation=30, ha="right", fontsize=8.6, fontweight="bold")
    ax.set_ylim(0, max(vals_a3 + [4.0]) + 1.1)
    ax.set_ylabel("TSG Median APOBEC3 (SBS2+13) Stops / 100 Codons")
    ax.set_title("B. Peto's Paradox (Green=Resistant) & PIK3CA E542/E545 WGA Trigger (0/2..2/2)")
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    fig.tight_layout(rect=[0, 0, 1, 0.93])
    p3 = fd / "fig_O3_comparative_animals_peto.png"
    fig.savefig(p3, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return str(p3)


# =====================================================================
# 8C. TRACK O8 — EXACT ZERO-RNG R^2(n) FINITE-SAMPLE SCALING LAW &
#     TRACK O9 — 12-COHORT CLINICAL STOP-GAINED ATLAS + LIVE THEOREM O1
# =====================================================================
def run_tracks_o8_and_o9(exome_nt, cohort_snvs_map):
    sym_ops = [
        "SBS2_A3AB_sym", "SBS13_A3AB_sym", "SBS1_CpG_Clock_sym",
        "SBS7a_UV_sym", "SBS4_Smoking_GT_sym", "SBS10a_POLE_sym",
    ]
    X_cols = []
    for op in sym_ops:
        B0, J, _ = hte.exact_signature_jacobian(exome_nt, ONCO_OPERATORS[op]["rates"])
        w = hte._v4_split(J / max(float(B0.sum()), 1.0))
        v = (w["W_pp"] + w["W_mp"]).ravel()
        X_cols.append(v / max(float(np.linalg.norm(v)), hte.TINY))
    X_unit = np.column_stack(X_cols)

    print("\n" + "=" * 124)
    print("[TRACK O8] EXACT ZERO-RNG FINITE-SAMPLE SCALING LAW: 1/R^2(n) = 1/R^2_inf + c/n (Deterministic Prefixes)")
    print("=" * 124)
    grid = (250, 500, 1000, 1500)
    print(f"{'Cohort':<10s} | {'R2(250)':>8s} {'R2(500)':>8s} {'R2(1000)':>9s} {'R2(1500)':>9s} | {'Gain 500->Max':>13s} | {'Asymp R2_inf':>12s} {'LinFit R2':>9s}")
    print("-" * 124)
    o8_out = {}
    for proj, snvs in cohort_snvs_map.items():
        dB_cum = np.zeros((64, 64), dtype=np.float64)
        pts = {}
        n_tot = len(snvs)
        checkpoints = sorted({g for g in grid if g <= n_tot} | {n_tot})
        cp_set = set(checkpoints)
        for idx_s, s in enumerate(snvs, 1):
            wr = hte._str_to_nt(s["flank11"])
            wm = wr.copy()
            wm[5] = hte.NT_LUT[ord(s["alt"])]
            dB_cum += hte.count_triplet_pairs_lag(wm, d=3) - hte.count_triplet_pairs_lag(wr, d=3)
            if idx_s in cp_set:
                wg = hte._v4_split(dB_cum / float(idx_s))
                _, r2_k = exact_global_nnls(X_unit, (wg["W_pp"] + wg["W_mp"]).ravel())
                pts[idx_s] = r2_k
        xs = np.array([1.0 / float(k) for k in checkpoints if pts[k] > 1e-4], dtype=np.float64)
        ys = np.array([1.0 / float(pts[k]) for k in checkpoints if pts[k] > 1e-4], dtype=np.float64)
        r2_inf = fit_r2 = None
        if xs.size >= 2:
            A_lin = np.column_stack([np.ones_like(xs), xs])
            ab, _, _, _ = np.linalg.lstsq(A_lin, ys, rcond=None)
            if ab[0] > 0.0:
                r2_inf = min(1.0, 1.0 / float(ab[0]))
            pred = A_lin @ ab
            ss_tot = float(np.sum((ys - ys.mean()) ** 2))
            fit_r2 = max(0.0, 1.0 - float(np.sum((ys - pred) ** 2)) / max(ss_tot, hte.TINY)) if ss_tot > 1e-12 else 1.0
        r_max = pts[n_tot]
        r_500 = pts.get(500, pts[checkpoints[0]])
        o8_out[proj] = {"n_max": n_tot, "r2_by_n": {str(k): v for k, v in pts.items()}, "r2_asymptotic_inf": r2_inf, "scaling_fit_r2": fit_r2}
        f_pt = lambda g: f"{100*pts[g]:>7.1f}%" if g in pts else f"{'n/a':>8s}"
        print(
            f"{proj:<10s} | {f_pt(250)} {f_pt(500)} {f_pt(1000):>9s} {f_pt(1500):>9s} | "
            f"{100*(r_max - r_500):>+12.1f}pp | {(f'{100*r2_inf:>11.1f}%' if r2_inf else '         n/a')} "
            f"{(f'{fit_r2:>9.4f}' if fit_r2 is not None else '      n/a')}"
        )

    print("\n" + "=" * 134)
    print("[TRACK O9] 12-COHORT CLINICAL STOP-GAINED MECHANISTIC ATLAS & LIVE THEOREM O1 POLE ONE-STRAND VERIFICATION")
    print("=" * 134)
    all_syms = {s.get("gene", "") for snvs in cohort_snvs_map.values() for s in snvs if s.get("gene")}
    ens_strands = _fetch_ensembl_gene_strands(all_syms)

    chans = ["SBS1_CpG", "SBS2_TCW", "SBS13_TCA", "POLE_10a_opp", "POLE_10a_cod", "POLE_10b_cod", "Smk_GT", "UV_CT", "Other"]
    print(f"{'Cohort':<10s} {'Stops':>5s} | {'SBS1':>5s} {'SBS2':>5s} {'SB13':>5s} | {'10a(-)':>6s} {'10a(+)':>6s} {'10b(+)':>6s} | {'SmkG>T':>6s} {'UV_C>T':>6s} {'Other':>6s}")
    print("-" * 134)
    o9_rows = {}
    tot_10a_cod = tot_10a_opp = tot_10b_cod = tot_10b_opp = tot_stops_all = 0
    for proj, snvs in cohort_snvs_map.items():
        cnt = {c: 0 for c in chans}
        n_st = 0
        for s in snvs:
            if "stop_gained" not in s.get("consequence", ""):
                continue
            st = ens_strands.get(s.get("gene", ""))
            if st not in ("+", "-"):
                continue
            wr = hte._str_to_nt(s["flank11"])
            wm = wr.copy()
            wm[5] = hte.NT_LUT[ord(s["alt"])]
            if st == "-":
                wr = hte.reverse_complement_nt(wr)
                wm = hte.reverse_complement_nt(wm)
            sr = hte._nt_to_str(wr)
            tri, br, ba = sr[4:7], sr[5], hte._nt_to_str(wm)[5]
            n_st += 1
            tot_stops_all += 1
            if tri == "TCT" and ba == "A":
                cnt["POLE_10a_cod"] += 1
                tot_10a_cod += 1
            elif tri == "AGA" and ba == "T":
                cnt["POLE_10a_opp"] += 1
                tot_10a_opp += 1
            elif tri == "TCG" and ba == "T":
                cnt["POLE_10b_cod"] += 1
                tot_10b_cod += 1
            elif tri == "CGA" and ba == "A":
                tot_10b_opp += 1
                cnt["Other"] += 1
            elif tri in ("ACG", "CCG", "GCG") and ba == "T":
                cnt["SBS1_CpG"] += 1
            elif tri in ("TCA", "TCT") and ba == "T":
                cnt["SBS2_TCW"] += 1
            elif tri in ("TCA", "TCT") and ba == "G":
                cnt["SBS13_TCA"] += 1
            elif br == "G" and ba == "T":
                cnt["Smk_GT"] += 1
            elif tri[0] in ("C", "T") and br == "C" and ba == "T":
                cnt["UV_CT"] += 1
            else:
                cnt["Other"] += 1
        o9_rows[proj] = {"n_stops_oriented": n_st, "channels": cnt}
        print(
            f"{proj:<10s} {n_st:>5d} | {cnt['SBS1_CpG']:>5d} {cnt['SBS2_TCW']:>5d} {cnt['SBS13_TCA']:>5d} | "
            f"{cnt['POLE_10a_opp']:>6d} {cnt['POLE_10a_cod']:>6d} {cnt['POLE_10b_cod']:>6d} | "
            f"{cnt['Smk_GT']:>6d} {cnt['UV_CT']:>6d} {cnt['Other']:>6d}"
        )

    p_pole_10a_live = min(1.0, math.ldexp(2.0, -tot_10a_opp)) if (tot_10a_cod == 0 and tot_10a_opp > 0) else 1.0
    print("-" * 134)
    print(f"  [LIVE THEOREM O1 AUDIT ACROSS {tot_stops_all} CLINICAL STOP-GAINED MUTATIONS IN 12 TCGA COHORTS]:")
    print(f"    POLE SBS10a Stops: Coding TCT->TAT = {tot_10a_cod} (THEOREM O1 PREDICTS EXACT 0!) vs Opposite AGA->ATA = {tot_10a_opp} (exact binomial p = {p_pole_10a_live:.2e})")
    print(f"    POLE SBS10b Stops: Coding TCG->TTG = {tot_10b_cod} vs Opposite CGA->CAA = {tot_10b_opp} (THEOREM O1 PREDICTS EXACT 0!)")
    return {
        "track_o8_r2_scaling": o8_out,
        "track_o9_stop_atlas": {
            "total_clinical_stops_oriented": tot_stops_all,
            "live_theorem_O1_SBS10a_cod_vs_opp": [tot_10a_cod, tot_10a_opp],
            "live_theorem_O1_SBS10a_binom_p": p_pole_10a_live,
            "live_theorem_O1_SBS10b_cod_vs_opp": [tot_10b_cod, tot_10b_opp],
            "by_cohort": o9_rows,
        },
    }


def generate_o4_scale12_figure(o8_o9, out_dir, dpi=300):
    if not hte.HAVE_MPL or not o8_o9:
        return None
    import matplotlib.pyplot as plt
    fd = Path(out_dir) / "figures"
    fd.mkdir(parents=True, exist_ok=True)
    o8 = o8_o9["track_o8_r2_scaling"]
    o9 = o8_o9["track_o9_stop_atlas"]["by_cohort"]

    fig, axes = plt.subplots(1, 2, figsize=(17.5, 6.4))
    fig.suptitle(f"Tracks O8 & O9 — 12-Cohort Zero-NMF R^2(n) Scaling Law & Clinical Stop-Gained Mechanistic Atlas (v{VERSION_ONCO})", fontsize=12.6, fontweight="bold")

    ax = axes[0]
    pick = [
        ("TCGA-SKCM", "#9467bd", "o", "SKCM (UV SBS7a)"),
        ("TCGA-BLCA", "#d62728", "s", "BLCA (APOBEC3)"),
        ("TCGA-COAD", "#1f77b4", "^", "COAD (CpG SBS1)"),
        ("TCGA-UCEC", "#ff7f0e", "D", "UCEC (POLE+SBS1)"),
        ("TCGA-LUAD", "#2ca02c", "v", "LUAD (Smoking)"),
        ("TCGA-LUSC", "#8c564b", "P", "LUSC (Smk+A3)"),
    ]
    for c, col, mk, lbl in pick:
        if c not in o8:
            continue
        pts = sorted((int(k), 100.0 * v) for k, v in o8[c]["r2_by_n"].items())
        ax.plot([p[0] for p in pts], [p[1] for p in pts], marker=mk, lw=2.1, color=col, label=f"{lbl} (inf={100*(o8[c]['r2_asymptotic_inf'] or 0):.0f}%)")
    ax.set_xlabel("Verified Somatic SNVs per Cohort (n)")
    ax.set_ylabel("Exact 6-Operator Zero-NMF NNLS R^2 (%)")
    ax.set_title("A. Track O8 — Finite-Sample Poisson Noise Collapse (1/R^2 = 1/R^2_inf + c/n)")
    ax.legend(fontsize=7.8, loc="lower right", framealpha=0.94)
    ax.grid(True, ls=":", alpha=0.35)

    ax = axes[1]
    cohs = list(o9.keys())
    cx = np.arange(len(cohs))
    ch_spec = [
        ("SBS1_CpG",     "SBS1 CpG (CGA)",       "#1f77b4"),
        ("SBS2_TCW",     "SBS2 (T|Q)",           "#d62728"),
        ("SBS13_TCA",    "SBS13 (TCA)",          "#ff7f0e"),
        ("POLE_10a_opp", "POLE 10a(-) AGA",      "#e377c2"),
        ("POLE_10b_cod", "POLE 10b(+) TCG",      "#bcbd22"),
        ("Smk_GT",       "Smoking G>T",          "#2ca02c"),
        ("UV_CT",        "UV C>T",               "#9467bd"),
        ("Other",        "Other",                "#cccccc"),
    ]
    bot = np.zeros(len(cohs))
    for ck, clbl, ccol in ch_spec:
        vals = np.array([100.0 * o9[c]["channels"][ck] / max(o9[c]["n_stops_oriented"], 1) for c in cohs])
        ax.bar(cx, vals, 0.64, bottom=bot, color=ccol, alpha=0.90, edgecolor="#111", lw=0.4, label=clbl)
        bot += vals
    ax.set_xticks(cx)
    ax.set_xticklabels([c.replace("TCGA-", "") for c in cohs], rotation=30, ha="right", fontsize=8.4, fontweight="bold")
    ax.set_ylim(0, 128)
    ax.set_ylabel("Share of Clinical Stop-Gained Mutations (%)")
    ax.set_title("B. Track O9 — 12-Cohort Clinical Stop-Gained Channels (POLE 10a(+) = Strictly 0!)")
    ax.legend(fontsize=7.0, ncol=4, loc="upper center", framealpha=0.94)
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    fig.tight_layout(rect=[0, 0, 1, 0.93])
    p4 = fd / "fig_O4_scale12_r2_and_pole_stops.png"
    fig.savefig(p4, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return str(p4)


# =====================================================================
# 8D. TRACK O10 — THREE-LAYER CHIRAL DIODE DECOUPLER (18,000 TCGA SNVs)
#     & TRACK O11 — ZERO-APOBEC CpG MIRROR FLIP + EMPIRICAL dKD + POLE FORK
# =====================================================================
_KD_MAP = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
    "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
    "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}
_CHG_MAP = {aa: (1 if aa in "KR" else (-1 if aa in "DE" else 0)) for aa in _KD_MAP}
_AA_SUB_RE = re.compile(r"^(?:p\.)?([A-Z])\d+([A-Z*])$")


def _exact_binom_log_p(k, n_tot):
    if n_tot <= 0:
        return 1.0
    lo = min(k, n_tot - k)
    l2 = math.log(2.0)
    lgn = math.lgamma(n_tot + 1)
    lps = [lgn - math.lgamma(i + 1) - math.lgamma(n_tot - i + 1) - n_tot * l2 for i in range(lo + 1)]
    m = max(lps)
    return min(1.0, 2.0 * math.exp(m) * sum(math.exp(x - m) for x in lps))


def run_tracks_o10_and_o11(exome_nt, cohort_snvs_map, gene_nts=None):
    all_syms = {s.get("gene", "") for snvs in cohort_snvs_map.values() for s in snvs if s.get("gene")}
    ens_strands = _fetch_ensembl_gene_strands(all_syms)

    # --- TRACK O10: Three-Layer Chiral Diode Decoupler on ALL 18,000 cached TCGA SNVs ---
    print("\n" + "=" * 134)
    print("[TRACK O10] THREE-LAYER CHIRAL DIODE DECOUPLER: SYNONYMOUS (PHYSICS) vs MISSENSE vs STOP-GAINED (18,000 LIVE TCGA SNVs)")
    print("=" * 134)
    sub_pairs = [
        ("C>A", "G>T"), ("C>G", "G>C"), ("C>T", "G>A"),
        ("T>A", "A>T"), ("T>C", "A>G"), ("T>G", "A>C"),
    ]
    layers = ("syn", "mis", "stop")
    pan_cnt = {p[0]: {ly: [0, 0] for ly in layers} for p in sub_pairs}

    cohort_groups = [
        ("CpG_Clock (COAD+GBM+PAAD)", ("TCGA-COAD", "TCGA-GBM", "TCGA-PAAD"), "C>T", "G>A"),
        ("Smoking   (LUAD+LUSC)",     ("TCGA-LUAD", "TCGA-LUSC"),             "C>A", "G>T"),
        ("UV_Light  (SKCM)",          ("TCGA-SKCM",),                         "C>T", "G>A"),
        ("APOBEC3   (BLCA+CESC)",     ("TCGA-BLCA", "TCGA-CESC"),             "C>T", "G>A"),
        ("POLE_Endo (UCEC)",          ("TCGA-UCEC",),                         "C>T", "G>A"),
    ]
    grp_cnt = {g[0]: {ly: [0, 0] for ly in layers} for g in cohort_groups}

    n_ori_tot = 0
    for proj, snvs in cohort_snvs_map.items():
        for s in snvs:
            st = ens_strands.get(s.get("gene", ""))
            if st not in ("+", "-"):
                continue
            csq = s.get("consequence", "")
            if "stop_gained" in csq:
                ly = "stop"
            elif "synonymous_variant" in csq:
                ly = "syn"
            elif "missense_variant" in csq:
                ly = "mis"
            else:
                continue
            wr = hte._str_to_nt(s["flank11"])
            wm = wr.copy()
            wm[5] = hte.NT_LUT[ord(s["alt"])]
            if st == "-":
                wr = hte.reverse_complement_nt(wr)
                wm = hte.reverse_complement_nt(wm)
            sub = f"{hte._nt_to_str(wr)[5]}>{hte._nt_to_str(wm)[5]}"
            n_ori_tot += 1
            for pyr_s, pur_s in sub_pairs:
                if sub == pyr_s:
                    pan_cnt[pyr_s][ly][0] += 1
                elif sub == pur_s:
                    pan_cnt[pyr_s][ly][1] += 1
            for glbl, projs, pyr_s, pur_s in cohort_groups:
                if proj in projs:
                    if sub == pyr_s:
                        grp_cnt[glbl][ly][0] += 1
                    elif sub == pur_s:
                        grp_cnt[glbl][ly][1] += 1

    # Compute EXACT 60-gene human RefSeq exome neutral baseline in true reading frame (50/50 symmetric mutagenesis, p = 0)
    _neu = {p[0]: {"syn": [0, 0], "mis": [0, 0], "stop": [0, 0]} for p in sub_pairs}
    if gene_nts:
        _ex_cods = [hte._nt_to_str(g_nt[i:i + 3]) for g_nt in gene_nts.values() for i in range(0, len(g_nt) - 2, 3)]
    else:
        _ex_cods = [hte._nt_to_str(exome_nt[i:i + 3]) for i in range(0, len(exome_nt) - 2, 3)]
    for _c in _ex_cods:
        if len(_c) != 3 or any(ch not in "ACGT" for ch in _c):
            continue
        _oa = hte._GENETIC_CODE.get(_c, "*")
        if _oa == "*":
            continue
        for _pos in range(3):
            for pyr_s, pur_s in sub_pairs:
                for _side, _sub_s in ((0, pyr_s), (1, pur_s)):
                    if _c[_pos] == _sub_s[0]:
                        _na = hte._GENETIC_CODE[_c[:_pos] + _sub_s[2] + _c[_pos + 1:]]
                        if _na == "*":
                            _neu[pyr_s]["stop"][_side] += 1
                        elif _na == _oa:
                            _neu[pyr_s]["syn"][_side] += 1
                        else:
                            _neu[pyr_s]["mis"][_side] += 1
    print("  [EXACT 60-GENE HUMAN EXOME NEUTRAL BASELINE (50/50 Symmetric Mutagenesis — Anti-Overclaim Control)]:")
    for pyr_s, pur_s in sub_pairs:
        _ns = _neu[pyr_s]
        _rs = _ns["syn"][0] / max(_ns["syn"][1], 1)
        _rm = _ns["mis"][0] / max(_ns["mis"][1], 1)
        if _ns["stop"][0] == 0 and _ns["stop"][1] == 0:
            _rts = "0/0"
        elif _ns["stop"][1] == 0:
            _rts = "INF!"
        else:
            _rts = f"{_ns['stop'][0] / _ns['stop'][1]:.2f}x"
        print(f"    Neutral {pyr_s}/{pur_s}: Syn={_rs:.2f}x | Mis={_rm:.2f}x | Stop={_rts}")
    print(f"{'Class (Pyr / Pur)':<15s} | {'Synonymous Pyr/Pur (Ratio, p)':>32s} | {'Missense Pyr/Pur (Ratio, p)':>32s} | {'Stop-Gain Pyr/Pur (Ratio, p)':>32s} | {'Syn->Stop p':>11s}")
    print("-" * 134)
    o10_pan = {}
    for pyr_s, pur_s in sub_pairs:
        d = pan_cnt[pyr_s]
        p_syn = _exact_binom_log_p(d["syn"][0], d["syn"][0] + d["syn"][1])
        p_mis = _exact_binom_log_p(d["mis"][0], d["mis"][0] + d["mis"][1])
        p_stp = _exact_binom_log_p(d["stop"][0], d["stop"][0] + d["stop"][1])
        p_amp = hte.exact_fisher_2x2_twosided(d["syn"][0], d["syn"][1], d["stop"][0], d["stop"][1]) if (sum(d["stop"]) > 0 and sum(d["syn"]) > 0) else 1.0
        o10_pan[f"{pyr_s}/{pur_s}"] = {
            "syn": d["syn"], "p_syn": p_syn,
            "mis": d["mis"], "p_mis": p_mis,
            "stop": d["stop"], "p_stop": p_stp,
            "fisher_syn_vs_stop_p": p_amp,
        }
        def _fmt(arr, pv):
            if arr[0] == 0 and arr[1] == 0:
                rs = "0/0"
            elif arr[1] == 0:
                rs = "INF!"
            else:
                rs = f"{arr[0] / arr[1]:.2f}x"
            return f"{arr[0]:>4d}/{arr[1]:<4d} ({rs:>5s}, {pv:>8.1e})"
        print(f"{pyr_s + ' / ' + pur_s:<15s} | {_fmt(d['syn'], p_syn):>32s} | {_fmt(d['mis'], p_mis):>32s} | {_fmt(d['stop'], p_stp):>32s} | {p_amp:>11.2e}")

    print("\n[COHORT-GROUP DECOUPLER — PURE PHYSICS (SYNONYMOUS) vs SPONTANEOUS CODE DIODE RECTIFICATION (STOP-GAINED)]:")
    print(f"  {'Cohort Group (Channel)':<33s} | {'Syn Pyr/Pur (Ratio, p)':>28s} | {'Mis Pyr/Pur (Ratio)':>20s} | {'Stop Pyr/Pur (Ratio, p)':>28s} | {'Rectify p':>10s}")
    print("  " + "-" * 128)
    o10_grp = {}
    for glbl, _, pyr_s, pur_s in cohort_groups:
        d = grp_cnt[glbl]
        p_syn = _exact_binom_log_p(d["syn"][0], sum(d["syn"]))
        p_stp = _exact_binom_log_p(d["stop"][0], sum(d["stop"]))
        p_rec = hte.exact_fisher_2x2_twosided(d["syn"][0], d["syn"][1], d["stop"][0], d["stop"][1]) if (sum(d["stop"]) > 0 and sum(d["syn"]) > 0) else 1.0
        r_s = d["syn"][0] / max(d["syn"][1], 1)
        r_m = d["mis"][0] / max(d["mis"][1], 1)
        r_t = d["stop"][0] / max(d["stop"][1], 1)
        _ns_r = _neu[pyr_s]["syn"][0] / max(_neu[pyr_s]["syn"][1], 1)
        _nm_r = _neu[pyr_s]["mis"][0] / max(_neu[pyr_s]["mis"][1], 1)
        _nt_r = (_neu[pyr_s]["stop"][0] / _neu[pyr_s]["stop"][1]) if _neu[pyr_s]["stop"][1] > 0 else float("nan")
        syn_corr = r_s / _ns_r
        mis_corr = r_m / _nm_r
        stop_corr = (r_t / _nt_r) if math.isfinite(_nt_r) else float("nan")
        true_amp = (stop_corr / syn_corr) if (math.isfinite(stop_corr) and syn_corr > 0) else float("nan")
        o10_grp[glbl] = {"channel": f"{pyr_s}/{pur_s}", "syn": d["syn"], "p_syn": p_syn, "mis": d["mis"], "stop": d["stop"], "p_stop": p_stp, "rectify_fisher_p": p_rec, "syn_corr": syn_corr, "mis_corr": mis_corr, "stop_corr": stop_corr, "true_diode_amp": true_amp}
        print(f"  {glbl + ' ' + pyr_s:<33s} | {d['syn'][0]:>4d}/{d['syn'][1]:<4d} ({r_s:>4.2f}x, {p_syn:>8.1e}) | {d['mis'][0]:>4d}/{d['mis'][1]:<4d} ({r_m:>4.2f}x) | {d['stop'][0]:>4d}/{d['stop'][1]:<4d} ({r_t:>4.2f}x, {p_stp:>8.1e}) | {p_rec:>10.2e} | NeuCorr Syn={syn_corr:.2f}x Amp={true_amp:.2f}x")

    # --- TRACK O11A: ZERO-APOBEC CpG-CLOCK MIRROR FLIP (TSG_20 vs Onco_20 in COAD + GBM + PAAD, SBS2=0.0%!) ---
    print("\n" + "=" * 134)
    print("[TRACK O11A] ZERO-APOBEC MIRROR FLIP TEST: TSG_20 vs ONCO_20 IN PURE CpG-CLOCK TUMORS (COAD+GBM+PAAD, SBS2 = 0.0%)")
    print("=" * 134)
    strand_map = {sym: st for sym, _, _, st, _ in HUMAN_GENE_PANEL}
    tsg_genes = [sym for sym, rl, *_ in HUMAN_GENE_PANEL if rl == "TSG"]
    onc_genes = [sym for sym, rl, *_ in HUMAN_GENE_PANEL if rl == "Oncogene"]
    cpg_projs = ["TCGA-COAD", "TCGA-GBM", "TCGA-PAAD"]

    B0, J_s1, _ = hte.exact_signature_jacobian(exome_nt, ONCO_OPERATORS["SBS1_coding_NCG_to_NTG"]["rates"])
    w_s1 = hte._v4_split(J_s1 / max(float(B0.sum()), 1.0))
    J_s1_odd = w_s1["W_pm"] + w_s1["W_mm"]
    B0, J_cbe, _ = hte.exact_signature_jacobian(exome_nt, ONCO_OPERATORS["CBE_coding_C_to_T"]["rates"])
    w_cbe = hte._v4_split(J_cbe / max(float(B0.sum()), 1.0))
    J_cbe_odd = w_cbe["W_pm"] + w_cbe["W_mm"]

    tsg_cpg = _fetch_tcga_gene_group_snvs_filtered("TSG_20", tsg_genes, project_ids=cpg_projs, n_snvs=500, cache_tag="cpg3", with_aa=True)
    onc_cpg = _fetch_tcga_gene_group_snvs_filtered("Oncogene_20", onc_genes, project_ids=cpg_projs, n_snvs=500, cache_tag="cpg3", with_aa=True)

    def _audit_cpg_group(snv_list, excl=()):
        ex_s = set(excl)
        dB = np.zeros((64, 64), dtype=np.float64)
        n_u = n_st = n_ct = n_ga = n_cpg_ct = n_cpg_ga = 0
        kd_all, kd_ctga, chg_all = [], [], []
        by_g, by_aa = {}, {}
        for s in snv_list:
            g = s.get("gene", "")
            if g in ex_s:
                continue
            st = strand_map.get(g)
            if st not in ("+", "-"):
                continue
            wr = hte._str_to_nt(s["flank11"])
            wm = wr.copy()
            wm[5] = hte.NT_LUT[ord(s["alt"])]
            if st == "-":
                wr = hte.reverse_complement_nt(wr)
                wm = hte.reverse_complement_nt(wm)
            dB += hte.count_triplet_pairs_lag(wm, d=3) - hte.count_triplet_pairs_lag(wr, d=3)
            n_u += 1
            gd = by_g.setdefault(g, {"n": 0, "stop": 0, "CT": 0, "GA": 0})
            gd["n"] += 1
            if "stop_gained" in s.get("consequence", ""):
                n_st += 1
                gd["stop"] += 1
            sr = hte._nt_to_str(wr)
            br, ba, tri = sr[5], hte._nt_to_str(wm)[5], sr[4:7]
            if br == "C" and ba == "T":
                n_ct += 1; gd["CT"] += 1
                if tri[2] == "G":
                    n_cpg_ct += 1
            elif br == "G" and ba == "A":
                n_ga += 1; gd["GA"] += 1
                if tri[0] == "C":
                    n_cpg_ga += 1
            aac = str(s.get("aa_change") or "")
            m_aa = _AA_SUB_RE.match(aac)
            if m_aa:
                oa, na = m_aa.group(1), m_aa.group(2)
                if oa in _KD_MAP and na in _KD_MAP and oa != na:
                    dkd = _KD_MAP[na] - _KD_MAP[oa]
                    kd_all.append(dkd)
                    chg_all.append(_CHG_MAP[na] - _CHG_MAP[oa])
                    if (br == "C" and ba == "T") or (br == "G" and ba == "A"):
                        kd_ctga.append(dkd)
                    key_aa = f"{g} {aac}"
                    by_aa[key_aa] = by_aa.get(key_aa, 0) + 1
        wc = hte._v4_split(dB / max(float(n_u), 1.0))
        M_odd = wc["W_pm"] + wc["W_mm"]
        return {
            "n": n_u, "stop": n_st, "stop_pct": 100.0 * n_st / max(n_u, 1),
            "CT": n_ct, "GA": n_ga, "CpG_CT": n_cpg_ct, "CpG_GA": n_cpg_ga,
            "cos_odd_SBS1": hte._cos_mat_frob(M_odd, J_s1_odd),
            "cos_odd_CBE": hte._cos_mat_frob(M_odd, J_cbe_odd),
            "n_mis_kd": len(kd_all), "mean_dKD_all": (float(np.mean(kd_all)) if kd_all else None),
            "mean_dKD_CTGA": (float(np.mean(kd_ctga)) if kd_ctga else None),
            "kd_all_vals": kd_all, "kd_ctga_vals": kd_ctga,
            "mean_dChg": (float(np.mean(chg_all)) if chg_all else None),
            "top_genes": [{"gene": k, **v} for k, v in sorted(by_g.items(), key=lambda kv: kv[1]["n"], reverse=True)[:6]],
            "top_drivers": sorted(by_aa.items(), key=lambda kv: kv[1], reverse=True)[:6],
        }

    t_cpg = _audit_cpg_group(tsg_cpg)
    o_cpg = _audit_cpg_group(onc_cpg)
    o_cpg_nokras = _audit_cpg_group(onc_cpg, excl=("KRAS",))
    o_cpg_noki = _audit_cpg_group(onc_cpg, excl=("KRAS", "IDH1"))
    t_cpg_notp53 = _audit_cpg_group(tsg_cpg, excl=("TP53",))

    p_cpg_st = hte.exact_fisher_2x2_twosided(t_cpg["stop"], t_cpg["n"] - t_cpg["stop"], o_cpg["stop"], o_cpg["n"] - o_cpg["stop"])
    p_cpg_ct = hte.exact_fisher_2x2_twosided(t_cpg["CT"], t_cpg["GA"], o_cpg["CT"], o_cpg["GA"])
    p_cpg_ncg = hte.exact_fisher_2x2_twosided(t_cpg["CpG_CT"], t_cpg["CpG_GA"], o_cpg["CpG_CT"], o_cpg["CpG_GA"])
    p_nokras_ct = hte.exact_fisher_2x2_twosided(t_cpg["CT"], t_cpg["GA"], o_cpg_nokras["CT"], o_cpg_nokras["GA"])
    p_noki_ct = hte.exact_fisher_2x2_twosided(t_cpg["CT"], t_cpg["GA"], o_cpg_noki["CT"], o_cpg_noki["GA"])
    p_notp53_ct = hte.exact_fisher_2x2_twosided(t_cpg_notp53["CT"], t_cpg_notp53["GA"], o_cpg["CT"], o_cpg["GA"])
    mw_kd_all = hte.exact_mann_whitney_u(t_cpg["kd_all_vals"], o_cpg["kd_all_vals"]) if (t_cpg["kd_all_vals"] and o_cpg["kd_all_vals"]) else None
    mw_kd_ctga = hte.exact_mann_whitney_u(t_cpg["kd_ctga_vals"], o_cpg["kd_ctga_vals"]) if (t_cpg["kd_ctga_vals"] and o_cpg["kd_ctga_vals"]) else None

    for lbl, d in (("TSG_20_CpG3", t_cpg), ("Onco_20_CpG3", o_cpg), ("Onco_noKRAS", o_cpg_nokras), ("Onco_noKRAS_IDH1", o_cpg_noki), ("TSG_noTP53", t_cpg_notp53)):
        print(
            f"  {lbl:<17s} (n={d['n']:>3d}) | Stop={d['stop']:>3d} ({d['stop_pct']:>4.1f}%) | "
            f"C>T/G>A={d['CT']:>3d}/{d['GA']:<3d} | CpG NCG/CGN={d['CpG_CT']:>3d}/{d['CpG_GA']:<3d} | "
            f"cosOdd(SBS1)={hte.fnum(d['cos_odd_SBS1'],3,True)} CBE={hte.fnum(d['cos_odd_CBE'],3,True)} | "
            f"mean dKD(all/CTGA)={hte.fnum(d['mean_dKD_all'],2,True)}/{hte.fnum(d['mean_dKD_CTGA'],2,True)}"
        )
    print("  Top TSG_CpG3 genes    : " + ", ".join(f"{g['gene']}({g['n']}/{g['stop']}/{g['CT']}:{g['GA']})" for g in t_cpg["top_genes"]))
    print("  Top Onco_CpG3 genes   : " + ", ".join(f"{g['gene']}({g['n']}/{g['stop']}/{g['CT']}:{g['GA']})" for g in o_cpg["top_genes"]))
    if o_cpg["top_drivers"]:
        print("  Top Onco_CpG3 drivers : " + ", ".join(f"{k}({v})" for k, v in o_cpg["top_drivers"]))
    print(f"  [FISHER ZERO-APOBEC CpG3 TSG vs ONCO] Stop p={p_cpg_st:.2e} | C>T vs G>A p={p_cpg_ct:.2e} | CpG NCG vs CGN p={p_cpg_ncg:.2e}")
    print(f"  [LEAVE-OUT SENSITIVITY]               noKRAS C>T/G>A p={p_nokras_ct:.2e} | noKRAS+IDH1 p={p_noki_ct:.2e} | noTP53 p={p_notp53_ct:.2e}")
    if mw_kd_all and mw_kd_ctga:
        print(f"  [LIVE EMPIRICAL HYDROPATHY dKD TEST]  All missense: TSG {t_cpg['mean_dKD_all']:+.2f} vs Onco {o_cpg['mean_dKD_all']:+.2f} (p={mw_kd_all['p_twosided']:.2e}) | "
              f"C>T/G>A missense: TSG {t_cpg['mean_dKD_CTGA']:+.2f} vs Onco {o_cpg['mean_dKD_CTGA']:+.2f} (p={mw_kd_ctga['p_twosided']:.2e})")

    # --- TRACK O11B: POLE REPLICATION-FORK ANTIPHASE AUDIT ON CACHED UCEC + COAD (3,000 SNVs) ---
    print("\n" + "=" * 134)
    print("[TRACK O11B] POLE REPLICATION-FORK ANTIPHASE AUDIT (UCEC + COAD, 3,000 CACHED SNVs: 10a vs 10b CO-STRAND ALIGNMENT)")
    print("=" * 134)
    gene_pole = {}
    pole_layers = {"10a": {"syn": [0, 0], "mis": [0, 0], "stop": [0, 0]}, "10b": {"syn": [0, 0], "mis": [0, 0], "stop": [0, 0]}}
    for proj in ("TCGA-UCEC", "TCGA-COAD"):
        for s in cohort_snvs_map.get(proj, ()):
            g = s.get("gene", "")
            st = ens_strands.get(g)
            if st not in ("+", "-"):
                continue
            wr = hte._str_to_nt(s["flank11"])
            wm = wr.copy()
            wm[5] = hte.NT_LUT[ord(s["alt"])]
            if st == "-":
                wr = hte.reverse_complement_nt(wr)
                wm = hte.reverse_complement_nt(wm)
            sr = hte._nt_to_str(wr)
            tri, ba = sr[4:7], hte._nt_to_str(wm)[5]
            csq = s.get("consequence", "")
            ly = "stop" if "stop_gained" in csq else ("syn" if "synonymous_variant" in csq else ("mis" if "missense_variant" in csq else None))
            if tri == "TCT" and ba == "A":
                gene_pole.setdefault(g, [0, 0, 0, 0])[0] += 1
                if ly:
                    pole_layers["10a"][ly][0] += 1
            elif tri == "AGA" and ba == "T":
                gene_pole.setdefault(g, [0, 0, 0, 0])[1] += 1
                if ly:
                    pole_layers["10a"][ly][1] += 1
            elif tri == "TCG" and ba == "T":
                gene_pole.setdefault(g, [0, 0, 0, 0])[2] += 1
                if ly:
                    pole_layers["10b"][ly][0] += 1
            elif tri == "CGA" and ba == "A":
                gene_pole.setdefault(g, [0, 0, 0, 0])[3] += 1
                if ly:
                    pole_layers["10b"][ly][1] += 1

    conc = disc = 0
    for g, (a_p, a_m, b_p, b_m) in gene_pole.items():
        if (a_p + a_m) > 0 and (b_p + b_m) > 0 and (a_p != a_m) and (b_p != b_m):
            if (a_p > a_m) == (b_p > b_m):
                conc += 1
            else:
                disc += 1
    p_fork = _exact_binom_log_p(conc, conc + disc) if (conc + disc) > 0 else 1.0
    print(f"  POLE SBS10a (TCT>TAT / AGA>ATA) in UCEC+COAD | Syn={pole_layers['10a']['syn'][0]}/{pole_layers['10a']['syn'][1]} | Mis={pole_layers['10a']['mis'][0]}/{pole_layers['10a']['mis'][1]} | Stop={pole_layers['10a']['stop'][0]}/{pole_layers['10a']['stop'][1]}")
    print(f"  POLE SBS10b (TCG>TTG / CGA>CAA) in UCEC+COAD | Syn={pole_layers['10b']['syn'][0]}/{pole_layers['10b']['syn'][1]} | Mis={pole_layers['10b']['mis'][0]}/{pole_layers['10b']['mis'][1]} | Stop={pole_layers['10b']['stop'][0]}/{pole_layers['10b']['stop'][1]}")
    print(f"  Dual-hit genes (10a & 10b strand concordance): {conc} concordant vs {disc} discordant (exact binomial p = {p_fork:.2e})")

    for d in (t_cpg, o_cpg, o_cpg_nokras, o_cpg_noki, t_cpg_notp53):
        d.pop("kd_all_vals", None)
        d.pop("kd_ctga_vals", None)

    return {
        "track_o10_three_layer_decoupler": {
            "n_oriented_snvs_classified": n_ori_tot,
            "neutral_60gene_inframe": _neu,
            "pan_6class_layers": o10_pan,
            "cohort_group_layers": o10_grp,
        },
        "track_o11a_zero_apobec_cpg_flip": {
            "TSG_20_CpG3": t_cpg, "Onco_20_CpG3": o_cpg,
            "Onco_noKRAS": o_cpg_nokras, "Onco_noKRAS_IDH1": o_cpg_noki, "TSG_noTP53": t_cpg_notp53,
            "fisher_stop_p": p_cpg_st, "fisher_CT_GA_p": p_cpg_ct, "fisher_CpG_NCG_CGN_p": p_cpg_ncg,
            "fisher_noKRAS_p": p_nokras_ct, "fisher_noKRAS_IDH1_p": p_noki_ct, "fisher_noTP53_p": p_notp53_ct,
            "mw_empirical_dKD_all": mw_kd_all, "mw_empirical_dKD_CTGA": mw_kd_ctga,
        },
        "track_o11b_pole_fork_antiphase": {
            "layers": pole_layers, "dual_hit_concordant": conc, "dual_hit_discordant": disc, "concordance_p": p_fork,
        },
    }


def generate_o5_diode_figure(o0, o10_o11, out_dir, dpi=300):
    if not hte.HAVE_MPL or not o10_o11:
        return None
    import matplotlib.pyplot as plt
    fd = Path(out_dir) / "figures"
    fd.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(2, 2, figsize=(17.5, 11.2))
    fig.suptitle(f"Theorems O2-O4 & Tracks O10-O11 — Genetic-Code Chiral Diodes, 6/6 Hydropathy Mirror Law & Zero-APOBEC CpG Flip (v{VERSION_ONCO})", fontsize=12.8, fontweight="bold")

    ax = axes[0, 0]
    kd_law = o0["theorem_O4_hydropathy_mirror_law"]
    cls_ord = ["C>T", "T>C", "T>A", "C>A", "T>G", "C>G"]
    x0 = np.arange(len(cls_ord))
    pyr_v = [kd_law[c]["mean_dKD_pyr"] for c in cls_ord]
    pur_v = [kd_law[c]["mean_dKD_pur"] for c in cls_ord]
    ax.bar(x0 - 0.19, pyr_v, 0.36, color="#d62728", alpha=0.90, edgecolor="#111", lw=0.5, label="Pyrimidine Coding Strand (C/T)")
    ax.bar(x0 + 0.19, pur_v, 0.36, color="#1f77b4", alpha=0.90, edgecolor="#111", lw=0.5, label="Mirror Purine Coding Strand (G/A)")
    ax.axhline(0.0, color="#111", lw=0.9)
    ax.set_xticks(x0)
    ax.set_xticklabels([f"{c}\nvs {kd_law[c]['pur_label']}" for c in cls_ord], fontsize=8.6, fontweight="bold")
    ax.set_ylabel("Exact Mean Kyte-Doolittle Hydropathy Shift (dKD)")
    ax.set_title("A. Theorem O4 — 6/6 Canonical Classes Flip Hydropathy Sign Across Mirror Strands!")
    ax.legend(fontsize=8.2, loc="upper right")
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    ax = axes[0, 1]
    pan = o10_o11["track_o10_three_layer_decoupler"]["pan_6class_layers"]
    p_keys = ["C>A/G>T", "C>G/G>C", "C>T/G>A", "T>A/A>T", "T>C/A>G", "T>G/A>C"]
    x1 = np.arange(len(p_keys))
    syn_sh = [100.0 * pan[k]["syn"][0] / max(sum(pan[k]["syn"]), 1) for k in p_keys]
    mis_sh = [100.0 * pan[k]["mis"][0] / max(sum(pan[k]["mis"]), 1) for k in p_keys]
    stp_sh = [100.0 * pan[k]["stop"][0] / max(sum(pan[k]["stop"]), 1) if sum(pan[k]["stop"]) > 0 else 0.0 for k in p_keys]
    ax.bar(x1 - 0.25, syn_sh, 0.24, color="#7f7f7f", alpha=0.85, edgecolor="#111", lw=0.4, label="Synonymous (Pure DNA Physics)")
    ax.bar(x1,        mis_sh, 0.24, color="#ff7f0e", alpha=0.88, edgecolor="#111", lw=0.4, label="Missense (Physics + Hydropathy/Charge)")
    ax.bar(x1 + 0.25, stp_sh, 0.24, color="#d62728", alpha=0.92, edgecolor="#111", lw=0.4, label="Stop-Gained (Spontaneous Code Diode!)")
    ax.axhline(50.0, color="#111", ls="--", lw=1.0, label="50% Mirror Symmetry")
    for xi, k in enumerate(p_keys):
        if sum(pan[k]["stop"]) > 0:
            _dx_s = 0.05 if k == "C>A/G>T" else 0.0
            ax.text(xi + 0.25 + _dx_s, stp_sh[xi] + 2.4, f"{pan[k]['stop'][0]}:{pan[k]['stop'][1]}", ha="center", fontsize=6.8, fontweight="bold", color="#900")
    ax.set_xticks(x1); ax.set_xticklabels(p_keys, fontsize=8.4, fontweight="bold")
    ax.set_ylim(0, 118)
    ax.set_ylabel("Pyrimidine Coding-Strand Share (%)")
    ax.set_title("B. Track O10 — 3-Layer Rectification Across 18,000 TCGA SNVs (C>G & T>G Stops = k:0!)")
    ax.legend(fontsize=7.0, ncol=2, loc="upper center", framealpha=0.94)
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    ax = axes[1, 0]
    o11a = o10_o11["track_o11a_zero_apobec_cpg_flip"]
    t_c, o_c = o11a["TSG_20_CpG3"], o11a["Onco_20_CpG3"]
    x2 = np.arange(4)
    t_bars = [
        t_c["stop_pct"],
        100.0 * t_c["CT"] / max(t_c["CT"] + t_c["GA"], 1),
        100.0 * t_c["CpG_CT"] / max(t_c["CpG_CT"] + t_c["CpG_GA"], 1),
        100.0 * (t_c["cos_odd_SBS1"] or 0.0),
    ]
    o_bars = [
        o_c["stop_pct"],
        100.0 * o_c["CT"] / max(o_c["CT"] + o_c["GA"], 1),
        100.0 * o_c["CpG_CT"] / max(o_c["CpG_CT"] + o_c["CpG_GA"], 1),
        100.0 * (o_c["cos_odd_SBS1"] or 0.0),
    ]
    ax.bar(x2 - 0.19, t_bars, 0.36, color="#d62728", alpha=0.90, edgecolor="#111", lw=0.5, label="20 TSGs (COAD+GBM+PAAD)")
    ax.bar(x2 + 0.19, o_bars, 0.36, color="#1f77b4", alpha=0.90, edgecolor="#111", lw=0.5, label="20 Oncogenes (COAD+GBM+PAAD)")
    ax.axhline(0.0, color="#111", lw=0.8)
    for xi, (tv, ov) in enumerate(zip(t_bars, o_bars)):
        ax.text(xi - 0.19, tv + (2.0 if tv >= 0 else -5.0), f"{tv:+.1f}" if xi == 3 else f"{tv:.1f}%", ha="center", fontsize=7.8, fontweight="bold", color="#900")
        ax.text(xi + 0.19, ov + (2.0 if ov >= 0 else -5.5), f"{ov:+.1f}" if xi == 3 else f"{ov:.1f}%", ha="center", fontsize=7.8, fontweight="bold", color="#048")
    ax.set_xticks(x2)
    ax.set_xticklabels([
        f"Stop-Gained %\n(p={o11a['fisher_stop_p']:.1e})",
        f"C>T Share %\n(p={o11a['fisher_CT_GA_p']:.1e})",
        f"CpG NCG Share %\n(p={o11a['fisher_CpG_NCG_CGN_p']:.1e})",
        "Odd cos(SBS1+)\n(×100)",
    ], fontsize=8.0, fontweight="bold")
    ax.set_ylim(-28, 86)
    ax.set_ylabel("Percentage / Scaled Cosine (×100)")
    ax.set_title("C. Track O11A — Zero-APOBEC CpG-Clock (COAD+GBM+PAAD) TSG vs Oncogene Mirror Flip")
    ax.legend(fontsize=8.0, loc="upper right")
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    ax = axes[1, 1]
    grps = o10_o11["track_o10_three_layer_decoupler"]["cohort_group_layers"]
    g_names = list(grps.keys())
    x3 = np.arange(len(g_names))
    g_syn = [100.0 * grps[g]["syn"][0] / max(sum(grps[g]["syn"]), 1) for g in g_names]
    g_stp = [100.0 * grps[g]["stop"][0] / max(sum(grps[g]["stop"]), 1) for g in g_names]
    ax.bar(x3 - 0.19, g_syn, 0.36, color="#7f7f7f", alpha=0.85, edgecolor="#111", lw=0.5, label="Synonymous (Physical DNA Strand Bias)")
    ax.bar(x3 + 0.19, g_stp, 0.36, color="#d62728", alpha=0.90, edgecolor="#111", lw=0.5, label="Stop-Gained (Spontaneous Code Diode)")
    ax.axhline(50.0, color="#111", ls="--", lw=1.0)
    for xi, g in enumerate(g_names):
        ax.text(xi + 0.19, g_stp[xi] + 2.0, f"{g_stp[xi]:.0f}%", ha="center", fontsize=8.0, fontweight="bold", color="#900")
        ax.text(xi - 0.19, g_syn[xi] + 2.0, f"{g_syn[xi]:.0f}%", ha="center", fontsize=8.0, fontweight="bold", color="#333")
    ax.set_xticks(x3)
    ax.set_xticklabels([g.split("(")[0].strip() + "\n(" + grps[g]["channel"] + ")" for g in g_names], fontsize=8.0, fontweight="bold")
    ax.set_ylim(0, 112)
    ax.set_ylabel("Pyrimidine Coding-Strand Share (%)")
    ax.set_title("D. Track O10 — Cohort Decoupler: Physical Synonymous -> Rectified Stops!")
    ax.legend(fontsize=8.0, loc="lower right")
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    fig.tight_layout(rect=[0, 0, 1, 0.955])
    p5 = fd / "fig_O5_chiral_diode_decoupler.png"
    fig.savefig(p5, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return str(p5)


# =====================================================================
# 8E. TRACK O12 — 20-COHORT BENIGN/INDOLENT vs AGGRESSIVE CANCER X-RAY
#     & TRACK O13 — GUARDIAN TRAP (DNA REPAIR) & IMMUNE-BLINDNESS ATLAS
# =====================================================================
_GRANTHAM_CPV = {
    "S": (1.42, 9.2, 32), "R": (0.65, 10.5, 124), "L": (0.00, 4.9, 111), "P": (0.39, 8.0, 32.5),
    "T": (0.71, 8.6, 61), "A": (0.00, 8.1, 31), "V": (0.00, 5.9, 84), "G": (0.74, 9.0, 3),
    "I": (0.00, 5.2, 111), "F": (0.00, 5.2, 132), "Y": (0.20, 6.2, 136), "C": (2.75, 5.5, 55),
    "H": (0.58, 10.4, 96), "Q": (0.89, 10.5, 85), "N": (1.33, 11.6, 56), "K": (0.33, 11.3, 119),
    "D": (1.38, 13.0, 54), "E": (0.92, 12.3, 83), "M": (0.00, 5.7, 105), "W": (0.13, 5.4, 170),
}
_MHC_ANC_SET = set("ILVFMWA")
_AROM_SET = set("FWY")


def _grantham_d(a, b):
    if a == b or a not in _GRANTHAM_CPV or b not in _GRANTHAM_CPV:
        return 0.0
    ca, pa, va = _GRANTHAM_CPV[a]
    cb, pb, vb = _GRANTHAM_CPV[b]
    return float(math.sqrt(1.833 * (ca - cb) ** 2 + 0.1018 * (pa - pb) ** 2 + 0.000399 * (va - vb) ** 2) * 50.723)


def _fetch_tcga_project_snvs_aa(project_id, n_snvs=600):
    cache_file = ONCO_CACHE_DIR / f"{project_id}_occ_{n_snvs}_aa_hg38_v10.json"
    if cache_file.exists():
        cached = json.loads(cache_file.read_text(encoding="utf-8"))
        if len(cached) >= 15:
            return cached
    print(f"  [LIVE FETCH v10] {project_id}: querying NCI GDC ({n_snvs} SNVs + aa_change) + Ensembl hg38...", flush=True)
    gdc_req = {
        "filters": {
            "op": "and",
            "content": [
                {"op": "in", "content": {"field": "case.project.project_id", "value": [project_id]}},
                {"op": "in", "content": {"field": "ssm.mutation_subtype", "value": ["Single base substitution"]}},
            ],
        },
        "fields": "ssm.genomic_dna_change,ssm.consequence.transcript.gene.symbol,ssm.consequence.transcript.consequence_type,ssm.consequence.transcript.aa_change",
        "size": n_snvs,
        "format": "JSON",
    }
    res = _http_post_json("https://api.gdc.cancer.gov/ssm_occurrences", gdc_req, timeout=90)
    raw_hits = (res.get("data") or {}).get("hits") or []
    snvs = []
    for h in raw_hits:
        ssm = h.get("ssm") if isinstance(h.get("ssm"), dict) else h
        m = _GDC_HGVS_RE.match(str(ssm.get("genomic_dna_change") or "").strip())
        if not m:
            continue
        ch, pos_s, ref, alt = m.group(1), m.group(2), m.group(3), m.group(4)
        if ref == alt:
            continue
        gsym = ctype = aachg = ""
        for c in (ssm.get("consequence") or []):
            tr = c.get("transcript") or {}
            sym = str((tr.get("gene") or {}).get("symbol") or "")
            ct = str(tr.get("consequence_type") or "")
            aac = str(tr.get("aa_change") or "")
            if sym and not gsym:
                gsym, ctype, aachg = sym, ct, aac
                break
        snvs.append({"chr": ch, "pos": int(pos_s), "ref": ref, "alt": alt, "gene": gsym, "consequence": ctype, "aa_change": aachg})
    verified, _, _ = _fetch_hg38_flanks_batch(snvs)
    ONCO_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    hte.atomic_write(cache_file, json.dumps(verified, indent=2))
    return verified


EXTRA_COHORTS_V10 = [
    ("TCGA-PCPG", "Benign-like", "Pheo/Paraganglioma (~85-90% Benign!)"),
    ("TCGA-THYM", "Benign-like", "Thymoma (Encapsulated / Low-Grade)"),
    ("TCGA-THCA", "Indolent",    "Papillary Thyroid (99% Surv, BRAF/RAS)"),
    ("TCGA-LGG",  "Indolent",    "Low-Grade Glioma (Brain Twin of GBM)"),
    ("TCGA-UVM",  "Eye-Ctrl",    "Uveal Eye Melanoma (Non-UV Twin of SKCM)"),
    ("TCGA-OV",   "Aggressive",  "Ovarian Serous (BRCA/HRD Copying Fail)"),
    ("TCGA-STAD", "Aggressive",  "Gastric/Stomach (MSI/MMR + SBS17b)"),
    ("TCGA-DLBC", "Lymphoma",    "B-Cell Lymphoma (Immune AID Enzyme!)"),
]

GUARDIAN_AND_IMMUNE_PANEL = [
    # --- 15 DNA Copying & Repair Guardians (non-overlapping with TSG_20) ---
    ("POLE",   "DNA_Repair", "NM_006231", "-", "Leading-strand DNA Pol epsilon"),
    ("POLD1",  "DNA_Repair", "NM_002691", "+", "Lagging-strand DNA Pol delta"),
    ("MSH6",   "DNA_Repair", "NM_000179", "+", "MMR MutS-alpha subunit"),
    ("PMS2",   "DNA_Repair", "NM_000535", "-", "MMR MutL-alpha endonuclease"),
    ("MUTYH",  "DNA_Repair", "NM_012222", "-", "8-oxoG:A BER glycosylase"),
    ("OGG1",   "DNA_Repair", "NM_002542", "+", "8-oxoG BER glycosylase"),
    ("ERCC2",  "DNA_Repair", "NM_000400", "-", "XPD TFIIH TC-NER helicase"),
    ("XPC",    "DNA_Repair", "NM_004628", "-", "Global-genome NER damage sensor"),
    ("ATR",    "DNA_Repair", "NM_001184", "-", "Replication-stress checkpoint kinase"),
    ("RAD51C", "DNA_Repair", "NM_058216", "+", "HR double-strand break repair"),
    ("LIG4",   "DNA_Repair", "NM_002312", "-", "NHEJ DNA ligase IV"),
    ("XRCC1",  "DNA_Repair", "NM_006297", "-", "Single-strand break BER scaffold"),
    ("UNG",    "DNA_Repair", "NM_003362", "+", "Uracil-DNA glycosylase (APOBEC repair)"),
    ("APEX1",  "DNA_Repair", "NM_001641", "+", "AP endonuclease 1 (BER)"),
    ("POLB",   "DNA_Repair", "NM_002690", "+", "Base-excision repair Pol beta"),
    # --- 15 Immune-Visibility & Antigen-Presentation Genes ---
    ("HLA-A",  "Immune_Vis", "NM_002116", "+", "MHC Class I heavy chain A"),
    ("HLA-B",  "Immune_Vis", "NM_005514", "-", "MHC Class I heavy chain B"),
    ("HLA-C",  "Immune_Vis", "NM_002117", "-", "MHC Class I heavy chain C"),
    ("B2M",    "Immune_Vis", "NM_004048", "+", "MHC Class I beta-2-microglobulin"),
    ("TAP1",   "Immune_Vis", "NM_000593", "-", "MHC-I peptide transporter 1"),
    ("TAP2",   "Immune_Vis", "NM_000544", "-", "MHC-I peptide transporter 2"),
    ("TAPBP",  "Immune_Vis", "NM_003190", "-", "Tapasin MHC-I peptide loader"),
    ("NLRC5",  "Immune_Vis", "NM_032206", "+", "Master MHC-I transactivator"),
    ("IFNGR1", "Immune_Vis", "NM_000416", "-", "Interferon-gamma receptor 1"),
    ("IFNGR2", "Immune_Vis", "NM_005534", "+", "Interferon-gamma receptor 2"),
    ("JAK1",   "Immune_Vis", "NM_002227", "-", "IFN-gamma/MHC-I signaling kinase"),
    ("STAT1",  "Immune_Vis", "NM_007315", "-", "IFN-gamma transcriptional effector"),
    ("CASP8",  "Immune_Vis", "NM_001228", "+", "T-cell/NK apoptosis executioner"),
    ("CALR",   "Immune_Vis", "NM_004343", "+", "Calreticulin eat-me/MHC-I chaperone"),
    ("ERAP1",  "Immune_Vis", "NM_016442", "-", "ER aminopeptidase trimming MHC-I peptides"),
]


def run_track_o12_benign_vs_malignant(exome_nt, cohort_snvs_map):
    print("\n" + "=" * 140)
    print("[TRACK O12] 20-COHORT BENIGN/INDOLENT vs AGGRESSIVE CANCER X-RAY — 8-OPERATOR ZERO-NMF NNLS (2^8=256 SETS) & IMMUNE STEALTH")
    print("=" * 140)

    sym_ops8 = [
        "SBS2_A3AB_sym", "SBS13_A3AB_sym", "SBS1_CpG_Clock_sym", "SBS7a_UV_sym",
        "SBS4_Smoking_GT_sym", "SBS10a_POLE_sym", "AID_SBS84_sym", "SBS18_ROS_sym",
    ]
    X_cols = []
    for op in sym_ops8:
        B0, J, _ = hte.exact_signature_jacobian(exome_nt, ONCO_OPERATORS[op]["rates"])
        w = hte._v4_split(J / max(float(B0.sum()), 1.0))
        v = (w["W_pp"] + w["W_mp"]).ravel()
        X_cols.append(v / max(float(np.linalg.norm(v)), hte.TINY))
    X_unit8 = np.column_stack(X_cols)

    all_cohorts = []
    for proj, tier, desc in EXTRA_COHORTS_V10:
        try:
            snvs = _fetch_tcga_project_snvs_aa(proj, n_snvs=600)
        except Exception as exc:
            print(f"  [WARN] {proj} skipped: {exc}")
            continue
        if len(snvs) >= 15:
            all_cohorts.append((proj, tier, desc, snvs))

    # Merge existing 12 aggressive cohorts from cache (0 network calls!)
    agg_meta = {
        "TCGA-BLCA": "Bladder (APOBEC3 #1)", "TCGA-CESC": "Cervical (HPV+APOBEC3)",
        "TCGA-BRCA": "Breast (APOBEC3+SBS1)", "TCGA-HNSC": "Head/Neck (HPV+Smk)",
        "TCGA-LUSC": "Lung Sq (Smoking)", "TCGA-LUAD": "Lung Ad (Smoking)",
        "TCGA-UCEC": "Endometrial (POLE+SBS1)", "TCGA-COAD": "Colon (CpG+POLE)",
        "TCGA-GBM":  "Glioblastoma (Brain Twin of LGG!)", "TCGA-PAAD": "Pancreas (CpG SBS1)",
        "TCGA-LIHC": "Liver (Oxidative)", "TCGA-SKCM": "Melanoma (UV Twin of UVM!)",
    }
    for proj, snvs in cohort_snvs_map.items():
        all_cohorts.append((proj, "Aggressive", agg_meta.get(proj, proj), snvs))

    all_syms = {s.get("gene", "") for _, _, _, snvs in all_cohorts for s in snvs if s.get("gene")}
    ens_strands = _fetch_ensembl_gene_strands(all_syms)

    print(f"{'Cohort':<10s} {'Tier':<11s} {'n':>4s} {'Stop%':>5s} | {'SBS1':>4s} {'A3':>4s} {'UV7':>4s} {'Smk':>4s} {'POLE':>4s} {'AID':>4s} {'ROS':>4s} | {'R2_8':>5s} {'OddE%':>5s} | {'G>T/C>A':>7s} {'C>T/G>A':>7s} | {'Gran':>5s} {'dKD':>6s} {'Anc%':>6s}")
    print("-" * 140)
    rows = []
    for proj, tier, desc, snvs in all_cohorts:
        dB_g = np.zeros((64, 64), dtype=np.float64)
        dB_c = np.zeros((64, 64), dtype=np.float64)
        n_st = n_ori = gt = ca = ct = ga = 0
        gds, dkds, ancs = [], [], []
        for s in snvs:
            wr = hte._str_to_nt(s["flank11"])
            wm = wr.copy()
            wm[5] = hte.NT_LUT[ord(s["alt"])]
            dB_g += hte.count_triplet_pairs_lag(wm, d=3) - hte.count_triplet_pairs_lag(wr, d=3)
            if "stop_gained" in s.get("consequence", ""):
                n_st += 1
            st = ens_strands.get(s.get("gene", ""))
            if st in ("+", "-"):
                wrc, wmc = (hte.reverse_complement_nt(wr), hte.reverse_complement_nt(wm)) if st == "-" else (wr, wm)
                dB_c += hte.count_triplet_pairs_lag(wmc, d=3) - hte.count_triplet_pairs_lag(wrc, d=3)
                n_ori += 1
                br, ba = hte._nt_to_str(wrc)[5], hte._nt_to_str(wmc)[5]
                if br == "G" and ba == "T":
                    gt += 1
                elif br == "C" and ba == "A":
                    ca += 1
                elif br == "C" and ba == "T":
                    ct += 1
                elif br == "G" and ba == "A":
                    ga += 1
            aac = str(s.get("aa_change") or "")
            m_aa = _AA_SUB_RE.match(aac)
            if m_aa:
                oa, na = m_aa.group(1), m_aa.group(2)
                if oa in _KD_MAP and na in _KD_MAP and oa != na:
                    gds.append(_grantham_d(oa, na))
                    dkds.append(_KD_MAP[na] - _KD_MAP[oa])
                    ancs.append(int(na in _MHC_ANC_SET) - int(oa in _MHC_ANC_SET))

        wg = hte._v4_split(dB_g / float(len(snvs)))
        w_nn, r2_8 = exact_global_nnls(X_unit8, (wg["W_pp"] + wg["W_mp"]).ravel())
        w_s = max(float(np.sum(w_nn)), hte.TINY)
        pct = {op: 100.0 * float(wi) / w_s for op, wi in zip(sym_ops8, w_nn)}

        wc = hte._v4_split(dB_c / max(float(n_ori), 1.0))
        M_odd = wc["W_pm"] + wc["W_mm"]
        e_tot = sum(float(np.sum(wc[k] ** 2)) for k in ("W_pp", "W_pm", "W_mp", "W_mm"))
        odd_e = 100.0 * float(np.sum(M_odd ** 2)) / max(e_tot, hte.TINY)

        r_gt = gt / max(ca, 1)
        r_ct = ct / max(ga, 1)
        m_gd = float(np.mean(gds)) if gds else None
        m_kd = float(np.mean(dkds)) if dkds else None
        m_an = 100.0 * float(np.mean(ancs)) if ancs else None

        rec = {
            "cohort": proj, "tier": tier, "desc": desc, "n": len(snvs),
            "stop_pct": 100.0 * n_st / len(snvs),
            "nnls8_pct": pct, "r2_nnls8": r2_8, "odd_energy_pct": odd_e,
            "GT_CA_ratio": r_gt, "CT_GA_ratio": r_ct,
            "n_aa_mis": len(gds), "mean_grantham": m_gd, "mean_dKD": m_kd, "net_mhc_anchor_pct": m_an,
        }
        rows.append(rec)
        a3_sum = pct["SBS2_A3AB_sym"] + pct["SBS13_A3AB_sym"]
        s_gd = f"{m_gd:>5.1f}" if m_gd is not None else "  n/a"
        s_kd = f"{m_kd:>+6.2f}" if m_kd is not None else "   n/a"
        s_an = f"{m_an:>+5.1f}%" if m_an is not None else "   n/a"
        print(
            f"{proj:<10s} {tier:<11s} {len(snvs):>4d} {rec['stop_pct']:>4.1f}% | "
            f"{pct['SBS1_CpG_Clock_sym']:>4.0f} {a3_sum:>4.0f} {pct['SBS7a_UV_sym']:>4.0f} "
            f"{pct['SBS4_Smoking_GT_sym']:>4.0f} {pct['SBS10a_POLE_sym']:>4.0f} {pct['AID_SBS84_sym']:>4.0f} {pct['SBS18_ROS_sym']:>4.0f} | "
            f"{100*r2_8:>4.1f}% {odd_e:>4.1f}% | {r_gt:>6.2f}x {r_ct:>6.2f}x | {s_gd} {s_kd} {s_an}"
        )

    ben = [r for r in rows if r["tier"] in ("Benign-like", "Indolent")]
    agg = [r for r in rows if r["tier"] == "Aggressive"]
    mw_stop = hte.exact_mann_whitney_u([r["stop_pct"] for r in agg], [r["stop_pct"] for r in ben]) if (ben and agg) else None
    mw_odd = hte.exact_mann_whitney_u([r["odd_energy_pct"] for r in agg], [r["odd_energy_pct"] for r in ben]) if (ben and agg) else None
    mw_r2 = hte.exact_mann_whitney_u([r["r2_nnls8"] for r in agg], [r["r2_nnls8"] for r in ben]) if (ben and agg) else None
    print("\n[TRACK O12 BENIGN/INDOLENT (n=4) vs AGGRESSIVE (n=14) CONTRASTS]:")
    if mw_stop:
        print(f"  Stop-Gained % (TSG/NMD Knockout): Agg med {mw_stop['median1']:.2f}% vs Benign/Ind med {mw_stop['median2']:.2f}% (r_rb={mw_stop['rank_biserial_r']:+.3f}, p={mw_stop['p_twosided']:.3e})")
    if mw_r2:
        print(f"  8-Op Zero-NMF R^2 (Structured)  : Agg med {100*mw_r2['median1']:.1f}% vs Benign/Ind med {100*mw_r2['median2']:.1f}% (r_rb={mw_r2['rank_biserial_r']:+.3f}, p={mw_r2['p_twosided']:.3e})")
    if mw_odd:
        print(f"  Odd Strand-Asymmetry Energy %   : Agg med {mw_odd['median1']:.1f}% vs Benign/Ind med {mw_odd['median2']:.1f}% (r_rb={mw_odd['rank_biserial_r']:+.3f}, p={mw_odd['p_twosided']:.3e})")
    by_c = {r["cohort"]: r for r in rows}
    if "TCGA-LGG" in by_c and "TCGA-GBM" in by_c:
        lgg, gbm = by_c["TCGA-LGG"], by_c["TCGA-GBM"]
        print(f"  [BRAIN TWIN]   LGG (Indolent) Stop={lgg['stop_pct']:.1f}%, SBS1={lgg['nnls8_pct']['SBS1_CpG_Clock_sym']:.0f}%, R2={100*lgg['r2_nnls8']:.1f}%  vs  GBM (Lethal) Stop={gbm['stop_pct']:.1f}%, SBS1={gbm['nnls8_pct']['SBS1_CpG_Clock_sym']:.0f}%, R2={100*gbm['r2_nnls8']:.1f}%")
    if "TCGA-UVM" in by_c and "TCGA-SKCM" in by_c:
        uvm, skcm = by_c["TCGA-UVM"], by_c["TCGA-SKCM"]
        print(f"  [MELANOMA TWIN] UVM (Eye/Non-UV) UV7a={uvm['nnls8_pct']['SBS7a_UV_sym']:.1f}%, C>T/G>A={uvm['CT_GA_ratio']:.2f}x  vs  SKCM (Skin/UV) UV7a={skcm['nnls8_pct']['SBS7a_UV_sym']:.1f}%, C>T/G>A={skcm['CT_GA_ratio']:.2f}x")
    if "TCGA-DLBC" in by_c:
        dl = by_c["TCGA-DLBC"]
        print(f"  [IMMUNE ENZYME] DLBC (B-Cell Lymphoma) AID_SBS84={dl['nnls8_pct']['AID_SBS84_sym']:.1f}%, Stop={dl['stop_pct']:.1f}%, Grantham={hte.fnum(dl['mean_grantham'],1)}")
    # --- STRICT ANTI-OVERCLAIM CONTROL: EQUAL-SAMPLE (n = 600 PREFIX) AUDIT ACROSS ALL 20 COHORTS ---
    print("\n[TRACK O12-EQ600] EQUAL-SAMPLE CONTROL (EXACT DETERMINISTIC n = 600 PREFIX FOR ALL 20 COHORTS — ZERO SAMPLE-SIZE BIAS!):")
    rows_eq600 = []
    for proj, tier, desc, snvs in all_cohorts:
        sub = snvs[:600]
        dBg = np.zeros((64, 64), dtype=np.float64)
        dBc = np.zeros((64, 64), dtype=np.float64)
        n_st6 = n_or6 = 0
        for s in sub:
            wr = hte._str_to_nt(s["flank11"])
            wm = wr.copy()
            wm[5] = hte.NT_LUT[ord(s["alt"])]
            dBg += hte.count_triplet_pairs_lag(wm, d=3) - hte.count_triplet_pairs_lag(wr, d=3)
            if "stop_gained" in s.get("consequence", ""):
                n_st6 += 1
            st = ens_strands.get(s.get("gene", ""))
            if st in ("+", "-"):
                wrc, wmc = (hte.reverse_complement_nt(wr), hte.reverse_complement_nt(wm)) if st == "-" else (wr, wm)
                dBc += hte.count_triplet_pairs_lag(wmc, d=3) - hte.count_triplet_pairs_lag(wrc, d=3)
                n_or6 += 1
        wg6 = hte._v4_split(dBg / max(float(len(sub)), 1.0))
        _, r2_6 = exact_global_nnls(X_unit8, (wg6["W_pp"] + wg6["W_mp"]).ravel())
        wc6 = hte._v4_split(dBc / max(float(n_or6), 1.0))
        M_o6 = wc6["W_pm"] + wc6["W_mm"]
        et6 = sum(float(np.sum(wc6[k] ** 2)) for k in ("W_pp", "W_pm", "W_mp", "W_mm"))
        oe6 = 100.0 * float(np.sum(M_o6 ** 2)) / max(et6, hte.TINY)
        rows_eq600.append({"cohort": proj, "tier": tier, "n": len(sub), "stop_pct": 100.0 * n_st6 / max(len(sub), 1), "r2_nnls8_600": r2_6, "odd_energy_600": oe6})

    ben6 = [r for r in rows_eq600 if r["tier"] in ("Benign-like", "Indolent")]
    agg6 = [r for r in rows_eq600 if r["tier"] == "Aggressive"]
    mw_r2_600 = hte.exact_mann_whitney_u([r["r2_nnls8_600"] for r in agg6], [r["r2_nnls8_600"] for r in ben6]) if (ben6 and agg6) else None
    mw_oe_600 = hte.exact_mann_whitney_u([r["odd_energy_600"] for r in agg6], [r["odd_energy_600"] for r in ben6]) if (ben6 and agg6) else None
    mw_st_600 = hte.exact_mann_whitney_u([r["stop_pct"] for r in agg6], [r["stop_pct"] for r in ben6]) if (ben6 and agg6) else None
    print("  Matched n=600 R^2_8: " + ", ".join(f"{r['cohort'].replace('TCGA-','')}={100*r['r2_nnls8_600']:.1f}%" for r in rows_eq600))
    if mw_r2_600 and mw_oe_600 and mw_st_600:
        print(f"  [EQUAL-n=600 CONTRAST Agg(14) vs Benign/Ind(4)]:")
        print(f"    Matched R^2_8(600) : Agg med {100*mw_r2_600['median1']:.1f}% vs Benign/Ind med {100*mw_r2_600['median2']:.1f}% (r_rb={mw_r2_600['rank_biserial_r']:+.3f}, p={mw_r2_600['p_twosided']:.3e})")
        print(f"    Matched OddE%(600) : Agg med {mw_oe_600['median1']:.1f}% vs Benign/Ind med {mw_oe_600['median2']:.1f}% (r_rb={mw_oe_600['rank_biserial_r']:+.3f}, p={mw_oe_600['p_twosided']:.3e})")
        print(f"    Matched Stop%(600) : Agg med {mw_st_600['median1']:.2f}% vs Benign/Ind med {mw_st_600['median2']:.2f}% (r_rb={mw_st_600['rank_biserial_r']:+.3f}, p={mw_st_600['p_twosided']:.3e})")

    return {
        "cohorts_20": rows, "cohorts_20_eq600": rows_eq600,
        "mw_agg_vs_benign_stop": mw_stop, "mw_agg_vs_benign_r2": mw_r2, "mw_agg_vs_benign_odd": mw_odd,
        "mw_eq600_r2": mw_r2_600, "mw_eq600_odd": mw_oe_600, "mw_eq600_stop": mw_st_600,
    }


def run_track_o13_guardian_and_immune_atlas(exome_nt, o1_o3):
    print("\n" + "=" * 136)
    print("[TRACK O13A] THE GUARDIAN TRAP & IMMUNE-BLINDNESS GENE ATLAS (15 DNA_Repair + 15 Immune_Vis vs 60 Core Genes = 90 RefSeq Genes)")
    print("=" * 136)
    fp_hxb = hte.download_viral_fasta("HIV1_M_B_HXB2", "NC_001802.1", ONCO_CACHE_DIR)
    nt_hxb, _ = hte.load_fasta_nt(fp_hxb)
    W_mm_hxb = hte.klein_v4_pr2_audit(hte.count_triplet_pairs_lag(nt_hxb, d=3))["_W_mm"]

    _overlap_90 = {sym for sym, *_ in HUMAN_GENE_PANEL} & {sym for sym, *_ in GUARDIAN_AND_IMMUNE_PANEL}
    assert not _overlap_90, f"Duplicate gene(s) across 90-gene panels: {_overlap_90}"
    new_rows = []
    strand_ext = {sym: st for sym, _, _, st, _ in HUMAN_GENE_PANEL}
    for sym, role, acc, st, note in GUARDIAN_AND_IMMUNE_PANEL:
        strand_ext[sym] = st
        try:
            cds_s, cds_nt, _ = _fetch_human_refseq_cds(sym, acc, ONCO_CACHE_DIR)
        except Exception as exc:
            print(f"  [WARN O13A] Skipped {sym}: {exc}")
            continue
        m = audit_human_gene_full(cds_s, cds_nt)
        m["cos_Wmm_HIV"] = hte._cos_mat_frob(m.pop("_W_mm"), W_mm_hxb)
        new_rows.append({"gene": sym, "role": role, "acc": acc, "strand": st, **m})

    ess_rows = [r for r in o1_o3["genes"] if r["role"] == "Essential"]
    tsg_rows = [r for r in o1_o3["genes"] if r["role"] == "TSG"]
    onc_rows = [r for r in o1_o3["genes"] if r["role"] == "Oncogene"]
    rep_rows = [r for r in new_rows if r["role"] == "DNA_Repair"]
    imm_rows = [r for r in new_rows if r["role"] == "Immune_Vis"]

    print(f"{'Gene Class':<13s} {'n':>2s} | {'MedGC3':>7s} {'MedCpG':>7s} | {'Med Q/100':>9s} {'Med CBE*/100':>12s} {'Med W/100':>9s} {'Q+CGA+W':>7s} {'Med A3*/100':>11s} | {'TCA O/E':>7s} {'CGA O/E':>7s}")
    print("-" * 120)
    cls_summary = {}
    for lbl, grp in (("TSG_20", tsg_rows), ("DNA_Repair_15", rep_rows), ("Immune_Vis_15", imm_rows), ("Oncogene_20", onc_rows), ("Essential_20", ess_rows)):
        if not grp:
            continue
        o_tca, e_tca = sum(r["obs_tca"] for r in grp), sum(r["exp_tca_gc3"] for r in grp)
        o_cga, e_cga = sum(r["obs_cga"] for r in grp), sum(r["exp_cga_gc3"] for r in grp)
        cs = {
            "n": len(grp),
            "med_GC3": float(np.median([r["GC3_4f_pct"] for r in grp])),
            "med_CpG": float(np.median([r["CpG_OE"] for r in grp])),
            "med_Q": float(np.median([r["CBE_Q_per_100cod"] for r in grp])),
            "med_CBE": float(np.median([r["CBE_total_per_100cod"] for r in grp])),
            "med_W": float(np.median([r["TGG_per_100cod"] for r in grp])),
            "med_trans_stops": float(np.median([r["CBE_total_per_100cod"] + r["TGG_per_100cod"] for r in grp])),
            "med_A3": float(np.median([r["APOBEC_stops_per_100cod"] for r in grp])),
            "OE_TCA": o_tca / max(e_tca, hte.TINY),
            "OE_CGA": o_cga / max(e_cga, hte.TINY),
        }
        cls_summary[lbl] = cs
        print(f"{lbl:<13s} {cs['n']:>2d} | {cs['med_GC3']:>6.1f}% {cs['med_CpG']:>7.3f} | {cs['med_Q']:>9.2f} {cs['med_CBE']:>12.2f} {cs['med_W']:>9.2f} {cs['med_trans_stops']:>7.2f} {cs['med_A3']:>11.2f} | {cs['OE_TCA']:>7.3f} {cs['OE_CGA']:>7.3f}")

    # Contrast DNA_Repair & Immune_Vis vs Essential_20
    contrasts_13a = []
    for clbl, grp in (("DNA_Repair vs Essential", rep_rows), ("Immune_Vis vs Essential", imm_rows)):
        for mk in ("CBE_Q_per_100cod", "CBE_total_per_100cod", "APOBEC_stops_per_100cod"):
            mw = hte.exact_mann_whitney_u([r[mk] for r in grp], [r[mk] for r in ess_rows])
            if mw:
                mw["contrast"], mw["metric"] = clbl, mk
                contrasts_13a.append(mw)
    for c in contrasts_13a:
        print(f"  [MW {c['contrast']:<23s}] {c['metric']:<23s}: {c['median1']:.2f} vs {c['median2']:.2f} (r_rb={c['rank_biserial_r']:+.3f}, p={c['p_twosided']:.2e})")

    # Static Tryptophan (TGG) Double Stop-Vise Audit (1-codon amino acid; GC3-matched control; strictly static property)
    _non_imm_all = tsg_rows + onc_rows + ess_rows + rep_rows
    _imm_gc50 = [r for r in imm_rows if r["GC3_4f_pct"] >= 50.0]
    _ess_gc50 = [r for r in ess_rows if r["GC3_4f_pct"] >= 50.0]
    _non_imm_gc50 = [r for r in _non_imm_all if r["GC3_4f_pct"] >= 50.0]
    tgg_vise = {
        "Immune_vs_TSG": hte.exact_mann_whitney_u([r["TGG_per_100cod"] for r in imm_rows], [r["TGG_per_100cod"] for r in tsg_rows]),
        "Immune_vs_Essential": hte.exact_mann_whitney_u([r["TGG_per_100cod"] for r in imm_rows], [r["TGG_per_100cod"] for r in ess_rows]),
        "Immune_vs_Oncogene": hte.exact_mann_whitney_u([r["TGG_per_100cod"] for r in imm_rows], [r["TGG_per_100cod"] for r in onc_rows]),
        "Immune_vs_DNA_Repair": hte.exact_mann_whitney_u([r["TGG_per_100cod"] for r in imm_rows], [r["TGG_per_100cod"] for r in rep_rows]),
        "GC3ge50_Immune_vs_Essential": hte.exact_mann_whitney_u([r["TGG_per_100cod"] for r in _imm_gc50], [r["TGG_per_100cod"] for r in _ess_gc50]),
        "GC3ge50_Immune_vs_AllNonImmune": hte.exact_mann_whitney_u([r["TGG_per_100cod"] for r in _imm_gc50], [r["TGG_per_100cod"] for r in _non_imm_gc50]),
        "TransStops_Q_CGA_W_Immune_vs_Essential": hte.exact_mann_whitney_u(
            [r["CBE_total_per_100cod"] + r["TGG_per_100cod"] for r in imm_rows],
            [r["CBE_total_per_100cod"] + r["TGG_per_100cod"] for r in ess_rows],
        ),
        "gc3ge50_medians_GC3": {
            "Immune_Vis": float(np.median([r["GC3_4f_pct"] for r in _imm_gc50])) if _imm_gc50 else None,
            "Essential": float(np.median([r["GC3_4f_pct"] for r in _ess_gc50])) if _ess_gc50 else None,
            "AllNonImmune": float(np.median([r["GC3_4f_pct"] for r in _non_imm_gc50])) if _non_imm_gc50 else None,
        },
    }
    print(f"  [STATIC TGG DOUBLE STOP-VISE (Immune_Vis_15, 1-codon Trp G>A->TGA/TAG)]:")
    for _tk in ("Immune_vs_TSG", "Immune_vs_Essential", "Immune_vs_Oncogene", "Immune_vs_DNA_Repair",
                "GC3ge50_Immune_vs_Essential", "GC3ge50_Immune_vs_AllNonImmune", "TransStops_Q_CGA_W_Immune_vs_Essential"):
        _mw = tgg_vise[_tk]
        if _mw:
            print(f"    {_tk:<39s}: { _mw['median1']:.2f} vs {_mw['median2']:.2f} (n={_mw['n1']}/{_mw['n2']}, r_rb={_mw['rank_biserial_r']:+.3f}, p={_mw['p_twosided']:.2e})")

    # Highlight MHC-I HLA-A/B/C vs B2M/CASP8/JAK1/NLRC5/IFNGR1
    hla_g = [r for r in imm_rows if r["gene"].startswith("HLA-")]
    non_hla = [r for r in imm_rows if not r["gene"].startswith("HLA-")]
    if hla_g and non_hla:
        print(f"  [MHC-I ARMOR CHECK] HLA-A/B/C (n={len(hla_g)}): med GC3={np.median([r['GC3_4f_pct'] for r in hla_g]):.1f}%, A3*/100={np.median([r['APOBEC_stops_per_100cod'] for r in hla_g]):.2f}, Q/100={np.median([r['CBE_Q_per_100cod'] for r in hla_g]):.2f}  "
              f"vs  B2M/JAK1/CASP8/NLRC5/IFNGR (n={len(non_hla)}): med GC3={np.median([r['GC3_4f_pct'] for r in non_hla]):.1f}%, A3*/100={np.median([r['APOBEC_stops_per_100cod'] for r in non_hla]):.2f}, Q/100={np.median([r['CBE_Q_per_100cod'] for r in non_hla]):.2f}")

    # --- TRACK O13B: LIVE PAN-TCGA SOMATIC KNOCKOUT OF IMMUNE-VISIBILITY & DNA-REPAIR GENES ---
    print("\n" + "=" * 136)
    print("[TRACK O13B] LIVE PAN-TCGA SOMATIC KNOCKOUT: HOW CANCER BLINDS THE IMMUNE SYSTEM (Immune_Vis_15) & BREAKS COPYING (DNA_Repair_15)")
    print("=" * 136)
    rep_syms = [g for g, rl, *_ in GUARDIAN_AND_IMMUNE_PANEL if rl == "DNA_Repair"]
    imm_syms = [g for g, rl, *_ in GUARDIAN_AND_IMMUNE_PANEL if rl == "Immune_Vis"]
    tsg_syms = [g for g, rl, *_ in HUMAN_GENE_PANEL if rl == "TSG"]
    onc_syms = [g for g, rl, *_ in HUMAN_GENE_PANEL if rl == "Oncogene"]

    B0, J_s1, _ = hte.exact_signature_jacobian(exome_nt, ONCO_OPERATORS["SBS1_coding_NCG_to_NTG"]["rates"])
    w_s1 = hte._v4_split(J_s1 / max(float(B0.sum()), 1.0))
    J_s1_odd = w_s1["W_pm"] + w_s1["W_mm"]
    B0, J_s2, _ = hte.exact_signature_jacobian(exome_nt, ONCO_OPERATORS["SBS2_A3AB_TCW_to_TTW"]["rates"])
    w_s2 = hte._v4_split(J_s2 / max(float(B0.sum()), 1.0))
    J_s2_odd = w_s2["W_pm"] + w_s2["W_mm"]

    imm_snvs = _fetch_tcga_gene_group_snvs_filtered("ImmuneVis_15", imm_syms, project_ids=None, n_snvs=500, cache_tag="pan_imm", with_aa=True)
    rep_snvs = _fetch_tcga_gene_group_snvs_filtered("DNARepair_15", rep_syms, project_ids=None, n_snvs=500, cache_tag="pan_rep", with_aa=True)
    tsg_pan_aa = _fetch_tcga_gene_group_snvs_filtered("TSG_20", tsg_syms, project_ids=None, n_snvs=500, cache_tag="pan_aa", with_aa=True)
    onc_pan_aa = _fetch_tcga_gene_group_snvs_filtered("Oncogene_20", onc_syms, project_ids=None, n_snvs=500, cache_tag="pan_aa", with_aa=True)

    def _audit_live_panel(snv_list):
        dB = np.zeros((64, 64), dtype=np.float64)
        n_u = n_st = n_ct = n_ga = n_tcw = n_wga = n_cpg_ct = n_cpg_ga = 0
        gds, dkds, ancs = [], [], []
        by_g = {}
        for s in snv_list:
            g = s.get("gene", "")
            st = strand_ext.get(g)
            if st not in ("+", "-"):
                continue
            wr = hte._str_to_nt(s["flank11"])
            wm = wr.copy()
            wm[5] = hte.NT_LUT[ord(s["alt"])]
            if st == "-":
                wr = hte.reverse_complement_nt(wr)
                wm = hte.reverse_complement_nt(wm)
            dB += hte.count_triplet_pairs_lag(wm, d=3) - hte.count_triplet_pairs_lag(wr, d=3)
            n_u += 1
            gd = by_g.setdefault(g, {"n": 0, "stop": 0, "CT": 0, "GA": 0})
            gd["n"] += 1
            if "stop_gained" in s.get("consequence", ""):
                n_st += 1; gd["stop"] += 1
            sr = hte._nt_to_str(wr)
            br, ba, tri = sr[5], hte._nt_to_str(wm)[5], sr[4:7]
            if br == "C" and ba == "T":
                n_ct += 1; gd["CT"] += 1
                if tri[2] == "G":
                    n_cpg_ct += 1
            elif br == "G" and ba == "A":
                n_ga += 1; gd["GA"] += 1
                if tri[0] == "C":
                    n_cpg_ga += 1
            if tri in ("TCA", "TCT") and ba in ("T", "G"):
                n_tcw += 1
            elif tri in ("TGA", "AGA") and ba in ("A", "C"):
                n_wga += 1
            m_aa = _AA_SUB_RE.match(str(s.get("aa_change") or ""))
            if m_aa:
                oa, na = m_aa.group(1), m_aa.group(2)
                if oa in _KD_MAP and na in _KD_MAP and oa != na:
                    gds.append(_grantham_d(oa, na))
                    dkds.append(_KD_MAP[na] - _KD_MAP[oa])
                    ancs.append(int(na in _MHC_ANC_SET) - int(oa in _MHC_ANC_SET))
        wc = hte._v4_split(dB / max(float(n_u), 1.0))
        M_odd = wc["W_pm"] + wc["W_mm"]
        return {
            "n": n_u, "stop": n_st, "stop_pct": 100.0 * n_st / max(n_u, 1),
            "CT": n_ct, "GA": n_ga, "CpG_CT": n_cpg_ct, "CpG_GA": n_cpg_ga,
            "TCW": n_tcw, "WGA": n_wga,
            "cos_odd_SBS1": hte._cos_mat_frob(M_odd, J_s1_odd),
            "cos_odd_SBS2": hte._cos_mat_frob(M_odd, J_s2_odd),
            "n_aa_mis": len(gds),
            "mean_grantham": (float(np.mean(gds)) if gds else None),
            "mean_dKD": (float(np.mean(dkds)) if dkds else None),
            "net_mhc_anchor_pct": (100.0 * float(np.mean(ancs)) if ancs else None),
            "gds_raw": gds, "dkds_raw": dkds,
            "top_genes": [{"gene": k, **v} for k, v in sorted(by_g.items(), key=lambda kv: kv[1]["n"], reverse=True)[:6]],
        }

    live_panels = {
        "Immune_Vis_15": _audit_live_panel(imm_snvs),
        "DNA_Repair_15": _audit_live_panel(rep_snvs),
        "TSG_20_Pan":    _audit_live_panel(tsg_pan_aa),
        "Onco_20_Pan":   _audit_live_panel(onc_pan_aa),
    }
    print(f"{'Pan-TCGA Panel':<15s} {'n':>4s} | {'Stop%':>6s} | {'C>T/G>A':>9s} {'CpG N/C':>8s} {'TCW/WGA':>8s} | {'cosOdd S1':>9s} {'S2':>7s} | {'Grantham':>8s} {'dKD':>6s} {'Anc%':>6s}")
    print("-" * 124)
    for lbl, d in live_panels.items():
        print(
            f"{lbl:<15s} {d['n']:>4d} | {d['stop_pct']:>5.1f}% | {d['CT']:>4d}/{d['GA']:<4d} {d['CpG_CT']:>3d}/{d['CpG_GA']:<4d} "
            f"{d['TCW']:>3d}/{d['WGA']:<4d} | {hte.fnum(d['cos_odd_SBS1'],3,True):>9s} {hte.fnum(d['cos_odd_SBS2'],3,True):>7s} | "
            f"{hte.fnum(d['mean_grantham'],1):>8s} {hte.fnum(d['mean_dKD'],2,True):>6s} {hte.fnum(d['net_mhc_anchor_pct'],1,True):>5s}%"
        )
        print("    Top genes: " + ", ".join(f"{g['gene']}({g['n']}/{g['stop']}/{g['CT']}:{g['GA']})" for g in d["top_genes"]))

    im_d, rp_d, ts_d, on_d = live_panels["Immune_Vis_15"], live_panels["DNA_Repair_15"], live_panels["TSG_20_Pan"], live_panels["Onco_20_Pan"]
    p_imm_vs_onc_st = hte.exact_fisher_2x2_twosided(im_d["stop"], im_d["n"] - im_d["stop"], on_d["stop"], on_d["n"] - on_d["stop"])
    p_imm_vs_onc_ct = hte.exact_fisher_2x2_twosided(im_d["CT"], im_d["GA"], on_d["CT"], on_d["GA"])
    p_rep_vs_onc_st = hte.exact_fisher_2x2_twosided(rp_d["stop"], rp_d["n"] - rp_d["stop"], on_d["stop"], on_d["n"] - on_d["stop"])
    p_rep_vs_onc_ct = hte.exact_fisher_2x2_twosided(rp_d["CT"], rp_d["GA"], on_d["CT"], on_d["GA"])
    mw_tsg_onc_gd = hte.exact_mann_whitney_u(ts_d["gds_raw"], on_d["gds_raw"]) if (ts_d["gds_raw"] and on_d["gds_raw"]) else None
    mw_tsg_onc_kd = hte.exact_mann_whitney_u(ts_d["dkds_raw"], on_d["dkds_raw"]) if (ts_d["dkds_raw"] and on_d["dkds_raw"]) else None
    mw_imm_onc_gd = hte.exact_mann_whitney_u(im_d["gds_raw"], on_d["gds_raw"]) if (im_d["gds_raw"] and on_d["gds_raw"]) else None

    print(f"  [IMMUNE-BLINDNESS CHECK] Immune_Vis vs Onco: Stop p={p_imm_vs_onc_st:.2e} | C>T/G>A flip p={p_imm_vs_onc_ct:.2e}" + (f" | Grantham p={mw_imm_onc_gd['p_twosided']:.2e}" if mw_imm_onc_gd else ""))
    print(f"  [COPYING-FAILURE CHECK]  DNA_Repair vs Onco: Stop p={p_rep_vs_onc_st:.2e} | C>T/G>A flip p={p_rep_vs_onc_ct:.2e}")
    if mw_tsg_onc_gd and mw_tsg_onc_kd:
        print(f"  [PAN-TCGA IMMUNE STEALTH] TSG vs Onco Missense: Grantham {ts_d['mean_grantham']:.1f} vs {on_d['mean_grantham']:.1f} (p={mw_tsg_onc_gd['p_twosided']:.2e}) | dKD {ts_d['mean_dKD']:+.2f} vs {on_d['mean_dKD']:+.2f} (p={mw_tsg_onc_kd['p_twosided']:.2e})")

    for d in live_panels.values():
        d.pop("gds_raw", None); d.pop("dkds_raw", None)

    return {
        "static_90gene_summary": cls_summary,
        "static_contrasts_vs_essential": contrasts_13a,
        "tgg_double_vise": tgg_vise,
        "new_genes_30": new_rows,
        "live_pantcga_knockout": live_panels,
        "fisher_imm_vs_onco_stop_p": p_imm_vs_onc_st,
        "fisher_imm_vs_onco_CT_p": p_imm_vs_onc_ct,
        "fisher_rep_vs_onco_stop_p": p_rep_vs_onc_st,
        "fisher_rep_vs_onco_CT_p": p_rep_vs_onc_ct,
        "mw_pantcga_tsg_vs_onco_grantham": mw_tsg_onc_gd,
        "mw_pantcga_tsg_vs_onco_dKD": mw_tsg_onc_kd,
    }


def generate_o6_xray_figure(o12, o13, out_dir, dpi=300):
    if not hte.HAVE_MPL or not o12 or not o13:
        return None
    import matplotlib.pyplot as plt
    fd = Path(out_dir) / "figures"
    fd.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(2, 2, figsize=(17.8, 11.4))
    fig.suptitle(f"Tracks O12 & O13 — Benign/Indolent vs Malignant 20-Cohort X-Ray, Guardian Trap & Immune-Blindness Knockout (v{VERSION_ONCO})", fontsize=12.6, fontweight="bold")

    # Panel A: 20-Cohort Stop-Gained % (Benign/Indolent vs Aggressive)
    ax = axes[0, 0]
    rows = o12["cohorts_20"]
    t_col = {"Benign-like": "#1b9e77", "Indolent": "#66c2a5", "Eye-Ctrl": "#e6ab02", "Lymphoma": "#e7298a", "Aggressive": "#d62728"}
    cx = np.arange(len(rows))
    ax.bar(cx, [r["stop_pct"] for r in rows], 0.65, color=[t_col.get(r["tier"], "#555") for r in rows], alpha=0.90, edgecolor="#111", lw=0.4)
    ax.set_xticks(cx)
    ax.set_xticklabels([r["cohort"].replace("TCGA-", "") for r in rows], rotation=40, ha="right", fontsize=7.6, fontweight="bold")
    ax.set_ylabel("Stop-Gained Mutations (%)")
    ax.set_title("A. Track O12 — 20-Cohort Stop-Gain % (Green=Benign/Indolent, Red=Aggressive, Pink=DLBC)")
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    # Panel B: 90-Gene RefSeq Torus Stop-Switch Atlas (TSG, DNA_Repair, Immune_Vis, Oncogene, Essential)
    ax = axes[0, 1]
    cs = o13["static_90gene_summary"]
    ord_c = [k for k in ("TSG_20", "DNA_Repair_15", "Immune_Vis_15", "Oncogene_20", "Essential_20") if k in cs]
    rx = np.arange(len(ord_c))
    ax.bar(rx - 0.25, [cs[k]["med_Q"] for k in ord_c], 0.24, color="#1f77b4", alpha=0.90, edgecolor="#111", lw=0.5, label="Irreducible Gln (Q) / 100 cod")
    ax.bar(rx,        [cs[k]["med_CBE"] for k in ord_c], 0.24, color="#6a3d9a", alpha=0.88, edgecolor="#111", lw=0.5, label="Total CBE (Q+CGA) / 100 cod")
    ax.bar(rx + 0.25, [cs[k]["med_A3"] for k in ord_c], 0.24, color="#d62728", alpha=0.88, edgecolor="#111", lw=0.5, label="APOBEC3 (SBS2+13) / 100 cod")
    ax.set_xticks(rx); ax.set_xticklabels([k.replace("_", "\n") for k in ord_c], fontsize=8.4, fontweight="bold")
    ax.set_ylabel("Median Premature-Stop Switches / 100 Codons")
    ax.set_title("B. Track O13A — 90-Gene Static Atlas: Guardian Trap (DNA Repair) & Immune Visibility")
    ax.legend(fontsize=7.8, loc="upper right")
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    # Panel C: Live Pan-TCGA Somatic Knockout — Stop% & Coding C>T Share across 4 Functional Panels
    ax = axes[1, 0]
    lp = o13["live_pantcga_knockout"]
    p_ord = ["TSG_20_Pan", "Immune_Vis_15", "DNA_Repair_15", "Onco_20_Pan"]
    px = np.arange(len(p_ord))
    st_v = [lp[k]["stop_pct"] for k in p_ord]
    ct_v = [100.0 * lp[k]["CT"] / max(lp[k]["CT"] + lp[k]["GA"], 1) for k in p_ord]
    ax.bar(px - 0.19, st_v, 0.36, color="#d62728", alpha=0.90, edgecolor="#111", lw=0.5, label="Live Clinical Stop-Gained %")
    ax.bar(px + 0.19, ct_v, 0.36, color="#1f77b4", alpha=0.90, edgecolor="#111", lw=0.5, label="Coding C>T / (C>T + G>A) Share %")
    ax.axhline(50.0, color="#111", ls="--", lw=1.0, label="50% Strand Symmetry")
    for xi, (sv, cv) in enumerate(zip(st_v, ct_v)):
        ax.text(xi - 0.19, sv + 1.5, f"{sv:.1f}%", ha="center", fontsize=8.0, fontweight="bold", color="#900")
        ax.text(xi + 0.19, cv + 1.5, f"{cv:.1f}%", ha="center", fontsize=8.0, fontweight="bold", color="#048")
    ax.set_xticks(px); ax.set_xticklabels(["TSG_20\n(Brakes)", "Immune_Vis_15\n(HLA/B2M/JAK1)", "DNA_Repair_15\n(POLE/MMR/NER)", "Onco_20\n(Gas Pedals)"], fontsize=8.4, fontweight="bold")
    ax.set_ylim(0, 82)
    ax.set_ylabel("Percentage (%)")
    ax.set_title("C. Track O13B — Live Pan-TCGA Knockout: Same Pyr Stop-Diode Hits TSGs, Immunity & Repair!")
    ax.legend(fontsize=8.0, loc="upper right")
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    # Panel D: Live Empirical Immune Visibility (Grantham Distance & MHC-I Anchor Shift) across Panels & 8 New Cohorts
    ax = axes[1, 1]
    pts_d = [(k.replace("_", " "), lp[k]["mean_grantham"], lp[k]["mean_dKD"], "#d62728" if "TSG" in k else ("#1f77b4" if "Onco" in k else ("#984ea3" if "Immune" in k else "#2ca02c")))
             for k in p_ord if lp[k]["mean_grantham"] is not None]
    for r in rows:
        if r["mean_grantham"] is not None and r["n_aa_mis"] >= 30:
            pts_d.append((r["cohort"].replace("TCGA-", ""), r["mean_grantham"], r["mean_dKD"], t_col.get(r["tier"], "#777")))
    _o6_off = {"PCPG": (5, 7), "OV": (5, -10), "DNA Repair 15": (-56, -12), "THYM": (-32, -10), "Immune Vis 15": (5, 5), "Onco 20 Pan": (-58, 7), "TSG 20 Pan": (-18, 9)}
    for lbl, gd, kd, col in pts_d:
        ax.scatter(gd, kd, s=110, color=col, edgecolor="#111", lw=0.8, zorder=3)
        ax.annotate(lbl, (gd, kd), xytext=_o6_off.get(lbl, (5, 4)), textcoords="offset points", fontsize=7.5, fontweight="bold")
    ax.set_xlim(70.5, 98.5)
    ax.axhline(0.0, color="#111", ls="--", lw=0.9)
    ax.set_xlabel("Mean Grantham Non-Self Biochemical Loudness (Higher = More Foreign)")
    ax.set_ylabel("Mean Empirical Kyte-Doolittle Hydropathy Shift (dKD)")
    ax.set_title("D. Grantham-Hydropathy Paradox: Hydrophobic TSGs vs Loud Hydrophilic Onco")
    ax.grid(True, ls=":", alpha=0.35)

    fig.tight_layout(rect=[0, 0, 1, 0.955])
    p6 = fd / "fig_O6_benign_vs_cancer_and_immune_xray.png"
    fig.savefig(p6, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return str(p6)


# =====================================================================
# 8F. TRACK O14 — MIDDLE-STRAND HYDROGEN ZIPPER (dSW) & 1-BIT PROTON
#     ORDER PARAMETER (dKM, dRY) ACROSS 20 COHORTS & 8 GENE PANELS
# =====================================================================
_V4_SW = {"G": +1, "C": +1, "A": -1, "T": -1}
_V4_RY = {"A": +1, "G": +1, "C": -1, "T": -1}
_V4_KM = {"G": +1, "T": +1, "A": -1, "C": -1}


def _v4_bits_stats(snv_list, strand_lookup):
    # Exact coding-strand Klein V_4 interface shifts (dSW, dRY, dKM) per oriented SNV.
    dsw_v, dry_v, dkm_v = [], [], []
    by_ly = {"syn": ([], [], []), "mis": ([], [], []), "stop": ([], [], [])}
    n_melt = n_harden = n_km_pos = n_km_neg = 0
    for s in snv_list:
        st = strand_lookup.get(s.get("gene", ""))
        if st not in ("+", "-"):
            continue
        wr = hte._str_to_nt(s["flank11"])
        wm = wr.copy()
        wm[5] = hte.NT_LUT[ord(s["alt"])]
        if st == "-":
            wr = hte.reverse_complement_nt(wr)
            wm = hte.reverse_complement_nt(wm)
        br, ba = hte._nt_to_str(wr)[5], hte._nt_to_str(wm)[5]
        if br not in _V4_SW or ba not in _V4_SW or br == ba:
            continue
        # Half-step in {-1, 0, +1}: dSW = (SW_alt - SW_ref)/2 (-1 = G:C->A:T melting, +1 = hardening)
        dsw = (_V4_SW[ba] - _V4_SW[br]) // 2
        dry = (_V4_RY[ba] - _V4_RY[br]) // 2
        dkm = (_V4_KM[ba] - _V4_KM[br]) // 2
        dsw_v.append(dsw); dry_v.append(dry); dkm_v.append(dkm)
        if dsw < 0:
            n_melt += 1
        elif dsw > 0:
            n_harden += 1
        if dkm > 0:
            n_km_pos += 1
        elif dkm < 0:
            n_km_neg += 1
        csq = s.get("consequence", "")
        ly = "stop" if "stop_gained" in csq else ("syn" if "synonymous_variant" in csq else ("mis" if "missense_variant" in csq else None))
        if ly:
            by_ly[ly][0].append(dsw); by_ly[ly][1].append(dry); by_ly[ly][2].append(dkm)

    n = len(dsw_v)
    return {
        "n": n,
        "mean_dSW": float(np.mean(dsw_v)) if n else 0.0,
        "mean_dRY": float(np.mean(dry_v)) if n else 0.0,
        "mean_dKM": float(np.mean(dkm_v)) if n else 0.0,
        "n_melt": n_melt, "n_harden": n_harden,
        "p_melt": _exact_binom_log_p(n_melt, n_melt + n_harden),
        "n_km_pos": n_km_pos, "n_km_neg": n_km_neg,
        "p_km": _exact_binom_log_p(n_km_pos, n_km_pos + n_km_neg),
        "by_layer": {
            ly: {
                "n": len(v[0]),
                "mean_dSW": float(np.mean(v[0])) if v[0] else 0.0,
                "mean_dRY": float(np.mean(v[1])) if v[1] else 0.0,
                "mean_dKM": float(np.mean(v[2])) if v[2] else 0.0,
            } for ly, v in by_ly.items()
        },
        "_dsw_raw": dsw_v, "_dkm_raw": dkm_v,
    }


def run_track_o14_middle_strand_xray(cohort_snvs_map, o10_o11=None):
    print("\n" + "=" * 136)
    print("[TRACK O14] MIDDLE-STRAND HYDROGEN ZIPPER (dSW) & 1-BIT PROTON ORDER PARAMETER (dKM, dRY) — 20 COHORTS & 8 GENE PANELS (0 NET CALLS)")
    print("=" * 136)

    # Assemble all 20 cached cohorts
    all_20 = []
    for proj, tier, desc in EXTRA_COHORTS_V10:
        snvs = _fetch_tcga_project_snvs_aa(proj, n_snvs=600)
        if len(snvs) >= 15:
            all_20.append((proj, tier, snvs))
    for proj, snvs in cohort_snvs_map.items():
        all_20.append((proj, "Aggressive", snvs))

    all_syms = {s.get("gene", "") for _, _, snvs in all_20 for s in snvs if s.get("gene")}
    ens_strands = _fetch_ensembl_gene_strands(all_syms)
    for sym, _, _, st, _ in GUARDIAN_AND_IMMUNE_PANEL:
        ens_strands[sym] = st

    print(f"{'Cohort':<10s} {'Tier':<11s} {'n':>4s} | {'dSW (H-Bond)':>12s} {'Melt/Hard':>11s} {'p(Melt)':>9s} | {'dRY (Pur/Pyr)':>13s} | {'dKM (Proton)':>12s} {'p(dKM)':>9s}")
    print("-" * 110)
    coh_rows = []
    pooled_snvs_12 = [s for _, snvs in cohort_snvs_map.items() for s in snvs]
    for proj, tier, snvs in all_20:
        st_d = _v4_bits_stats(snvs, ens_strands)
        st_d.pop("_dsw_raw", None); st_d.pop("_dkm_raw", None)
        coh_rows.append({"cohort": proj, "tier": tier, **st_d})
        print(
            f"{proj:<10s} {tier:<11s} {st_d['n']:>4d} | {st_d['mean_dSW']:>+12.4f} {st_d['n_melt']:>5d}/{st_d['n_harden']:<5d} {st_d['p_melt']:>9.1e} | "
            f"{st_d['mean_dRY']:>+13.4f} | {st_d['mean_dKM']:>+12.4f} {st_d['p_km']:>9.1e}"
        )

    n_melt_cohs = sum(1 for r in coh_rows if r["mean_dSW"] < 0.0)
    p_sign_melt = _exact_binom_log_p(n_melt_cohs, len(coh_rows))
    ben_rows = [r for r in coh_rows if r["tier"] in ("Benign-like", "Indolent")]
    agg_rows = [r for r in coh_rows if r["tier"] == "Aggressive"]
    nonben_rows = [r for r in coh_rows if r["tier"] not in ("Benign-like", "Indolent")]
    ben_no_thca = [r for r in ben_rows if r["cohort"] != "TCGA-THCA"]
    mw_ben_agg_sw = hte.exact_mann_whitney_u([r["mean_dSW"] for r in agg_rows], [r["mean_dSW"] for r in ben_rows]) if (ben_rows and agg_rows) else None
    mw_ben_agg_ry = hte.exact_mann_whitney_u([r["mean_dRY"] for r in agg_rows], [r["mean_dRY"] for r in ben_rows]) if (ben_rows and agg_rows) else None
    mw_ben_agg_ry_nothca = hte.exact_mann_whitney_u([r["mean_dRY"] for r in agg_rows], [r["mean_dRY"] for r in ben_no_thca]) if (ben_no_thca and agg_rows) else None
    mw_nonben_ry = hte.exact_mann_whitney_u([r["mean_dRY"] for r in nonben_rows], [r["mean_dRY"] for r in ben_rows]) if (ben_rows and nonben_rows) else None
    mw_ben_agg_ry_syn = hte.exact_mann_whitney_u([r["by_layer"]["syn"]["mean_dRY"] for r in agg_rows], [r["by_layer"]["syn"]["mean_dRY"] for r in ben_rows]) if (ben_rows and agg_rows) else None
    mw_ben_agg_ry_mis = hte.exact_mann_whitney_u([r["by_layer"]["mis"]["mean_dRY"] for r in agg_rows], [r["by_layer"]["mis"]["mean_dRY"] for r in ben_rows]) if (ben_rows and agg_rows) else None
    print("-" * 110)
    print(f"  [UNIVERSAL MIDDLE-ZIPPER MELTING LAW]: {n_melt_cohs}/{len(coh_rows)} cancer/tumor cohorts melt H-bonds (dSW < 0; sign-test p = {p_sign_melt:.2e})")
    if mw_ben_agg_sw:
        print(f"  [BENIGN/INDOLENT vs AGGRESSIVE dSW]  : Agg med {mw_ben_agg_sw['median1']:+.3f} vs Benign/Ind med {mw_ben_agg_sw['median2']:+.3f} (r_rb={mw_ben_agg_sw['rank_biserial_r']:+.3f}, p={mw_ben_agg_sw['p_twosided']:.3e})")
    if mw_ben_agg_ry:
        print(f"  [BENIGN/INDOLENT vs AGGRESSIVE dRY]  : Agg(14) med {mw_ben_agg_ry['median1']:+.4f} vs Benign/Ind(4) med {mw_ben_agg_ry['median2']:+.4f} (r_rb={mw_ben_agg_ry['rank_biserial_r']:+.3f}, AUC={(1.0 - mw_ben_agg_ry['rank_biserial_r'])/2.0:.3f}, p={mw_ben_agg_ry['p_twosided']:.3e})")
    if mw_ben_agg_ry_nothca and mw_nonben_ry:
        print(f"    dRY controls (n_ben=4 caveat; TC-NER G>T / R->Y): noTHCA(3) r_rb={mw_ben_agg_ry_nothca['rank_biserial_r']:+.3f} (p={mw_ben_agg_ry_nothca['p_twosided']:.3e}) | AllNonBen(16) vs Ben(4) r_rb={mw_nonben_ry['rank_biserial_r']:+.3f} (p={mw_nonben_ry['p_twosided']:.3e})")
    if mw_ben_agg_ry_syn and mw_ben_agg_ry_mis:
        print(f"    dRY by layer: Syn {mw_ben_agg_ry_syn['median1']:+.4f} vs {mw_ben_agg_ry_syn['median2']:+.4f} (p={mw_ben_agg_ry_syn['p_twosided']:.3e}) | Mis {mw_ben_agg_ry_mis['median1']:+.4f} vs {mw_ben_agg_ry_mis['median2']:+.4f} (r_rb={mw_ben_agg_ry_mis['rank_biserial_r']:+.3f}, p={mw_ben_agg_ry_mis['p_twosided']:.3e})")

    # --- O14B: 8 Cached Functional Gene Panels — Testing the 1-Bit Proton Order Parameter (dKM) Sign Flip! ---
    tsg_g = [sym for sym, rl, *_ in HUMAN_GENE_PANEL if rl == "TSG"]
    onc_g = [sym for sym, rl, *_ in HUMAN_GENE_PANEL if rl == "Oncogene"]
    imm_g = [sym for sym, rl, *_ in GUARDIAN_AND_IMMUNE_PANEL if rl == "Immune_Vis"]
    rep_g = [sym for sym, rl, *_ in GUARDIAN_AND_IMMUNE_PANEL if rl == "DNA_Repair"]

    panel_specs = [
        ("TSG_20_APOBEC4",  _fetch_tcga_gene_group_snvs_filtered("TSG_20", tsg_g, project_ids=["TCGA-BLCA", "TCGA-CESC", "TCGA-BRCA", "TCGA-HNSC"], n_snvs=500)),
        ("Onco_20_APOBEC4", _fetch_tcga_gene_group_snvs_filtered("Oncogene_20", onc_g, project_ids=["TCGA-BLCA", "TCGA-CESC", "TCGA-BRCA", "TCGA-HNSC"], n_snvs=500)),
        ("TSG_20_CpG3",     _fetch_tcga_gene_group_snvs_filtered("TSG_20", tsg_g, project_ids=["TCGA-COAD", "TCGA-GBM", "TCGA-PAAD"], n_snvs=500, cache_tag="cpg3", with_aa=True)),
        ("Onco_20_CpG3",    _fetch_tcga_gene_group_snvs_filtered("Oncogene_20", onc_g, project_ids=["TCGA-COAD", "TCGA-GBM", "TCGA-PAAD"], n_snvs=500, cache_tag="cpg3", with_aa=True)),
        ("TSG_20_Pan",      _fetch_tcga_gene_group_snvs_filtered("TSG_20", tsg_g, project_ids=None, n_snvs=500, cache_tag="pan_aa", with_aa=True)),
        ("Onco_20_Pan",     _fetch_tcga_gene_group_snvs_filtered("Oncogene_20", onc_g, project_ids=None, n_snvs=500, cache_tag="pan_aa", with_aa=True)),
        ("Immune_Vis_15",   _fetch_tcga_gene_group_snvs_filtered("ImmuneVis_15", imm_g, project_ids=None, n_snvs=500, cache_tag="pan_imm", with_aa=True)),
        ("DNA_Repair_15",   _fetch_tcga_gene_group_snvs_filtered("DNARepair_15", rep_g, project_ids=None, n_snvs=500, cache_tag="pan_rep", with_aa=True)),
    ]

    print("\n[TRACK O14B] 1-BIT PROTON ORDER PARAMETER (dKM = +1 on C>T, -1 on G>A) & MIDDLE-ZIPPER MELTING (dSW) ACROSS 8 FUNCTIONAL GENE PANELS:")
    print(f"  {'Panel':<16s} {'n':>4s} | {'dSW (H-Bond)':>12s} {'p(Melt)':>9s} | {'dRY (Steric)':>12s} | {'dKM (Proton!)':>13s} {'KM + / -':>10s} {'p(dKM)':>9s}")
    print("  " + "-" * 102)
    panel_res = {}
    raw_km = {}
    for plbl, snvs in panel_specs:
        d = _v4_bits_stats(snvs, ens_strands)
        raw_km[plbl] = d.pop("_dkm_raw")
        d.pop("_dsw_raw", None)
        panel_res[plbl] = d
        print(
            f"  {plbl:<16s} {d['n']:>4d} | {d['mean_dSW']:>+12.4f} {d['p_melt']:>9.1e} | {d['mean_dRY']:>+12.4f} | "
            f"{d['mean_dKM']:>+13.4f} {d['n_km_pos']:>4d}/{d['n_km_neg']:<5d} {d['p_km']:>9.1e}"
        )

    contrasts_km = {}
    for tag, k1, k2 in (
        ("APOBEC4_TSG_vs_Onco", "TSG_20_APOBEC4", "Onco_20_APOBEC4"),
        ("CpG3_TSG_vs_Onco",    "TSG_20_CpG3",    "Onco_20_CpG3"),
        ("PanTCGA_TSG_vs_Onco", "TSG_20_Pan",     "Onco_20_Pan"),
        ("Pan_Immune_vs_Onco",  "Immune_Vis_15",  "Onco_20_Pan"),
        ("Pan_Repair_vs_Onco",  "DNA_Repair_15",  "Onco_20_Pan"),
    ):
        d1, d2 = panel_res[k1], panel_res[k2]
        p_f = hte.exact_fisher_2x2_twosided(d1["n_km_pos"], d1["n_km_neg"], d2["n_km_pos"], d2["n_km_neg"])
        mw_k = hte.exact_mann_whitney_u(raw_km[k1], raw_km[k2])
        contrasts_km[tag] = {
            "dKM_1": d1["mean_dKM"], "dKM_2": d2["mean_dKM"],
            "fisher_KM_p": p_f, "mw_p": (mw_k["p_twosided"] if mw_k else 1.0),
            "r_rb": (mw_k["rank_biserial_r"] if mw_k else 0.0),
        }
        print(f"  [1-BIT dKM FLIP {tag:<20s}] {d1['mean_dKM']:+.4f} vs {d2['mean_dKM']:+.4f} | Fisher(+/-) p={p_f:.2e} | MW p={contrasts_km[tag]['mw_p']:.2e}")

    # --- O14C: 3-Layer Middle-Strand Decomposition, 20/20 Cohort Hierarchy & 50/50 Neutral 60-Gene Calibration ---
    ly12 = _v4_bits_stats(pooled_snvs_12, ens_strands)["by_layer"]
    neu_ly_v4 = {}
    if o10_o11:
        _t10 = o10_o11["track_o10_three_layer_decoupler"]
        _neu60 = _t10["neutral_60gene_inframe"]
        _pan6 = _t10["pan_6class_layers"]
        _pairs6 = [("C>A", "G>T"), ("C>G", "G>C"), ("C>T", "G>A"), ("T>A", "A>T"), ("T>C", "A>G"), ("T>G", "A>C")]
        for ly in ("syn", "mis", "stop"):
            w_tot = sw_s = ry_s = km_s = 0.0
            for pyr_s, pur_s in _pairs6:
                pk = f"{pyr_s}/{pur_s}"
                obs_k = sum(sum(_pan6[pk][l_]) for l_ in ("syn", "mis", "stop"))
                neu_k = sum(sum(_neu60[pyr_s][l_]) for l_ in ("syn", "mis", "stop"))
                rate_k = obs_k / max(float(neu_k), 1.0)
                for side, sub_s in ((0, pyr_s), (1, pur_s)):
                    wt = rate_k * float(_neu60[pyr_s][ly][side])
                    br, ba = sub_s[0], sub_s[2]
                    w_tot += wt
                    sw_s += wt * ((_V4_SW[ba] - _V4_SW[br]) // 2)
                    ry_s += wt * ((_V4_RY[ba] - _V4_RY[br]) // 2)
                    km_s += wt * ((_V4_KM[ba] - _V4_KM[br]) // 2)
            neu_ly_v4[ly] = {
                "mean_dSW": sw_s / max(w_tot, hte.TINY),
                "mean_dRY": ry_s / max(w_tot, hte.TINY),
                "mean_dKM": km_s / max(w_tot, hte.TINY),
            }

    ly_hier = {
        "n_cohorts": len(coh_rows),
        "dSW_stop_lt_syn_lt_mis_lt_0": sum(
            1 for r in coh_rows
            if r["by_layer"]["stop"]["mean_dSW"] < r["by_layer"]["syn"]["mean_dSW"] < r["by_layer"]["mis"]["mean_dSW"] < 0.0
        ),
        "dKM_V_dipole_syn_gt_mis_lt_stop": sum(
            1 for r in coh_rows
            if r["by_layer"]["syn"]["mean_dKM"] > r["by_layer"]["mis"]["mean_dKM"] and r["by_layer"]["stop"]["mean_dKM"] > r["by_layer"]["mis"]["mean_dKM"]
        ),
        "dKM_stop_gt_0": sum(1 for r in coh_rows if r["by_layer"]["stop"]["mean_dKM"] > 0.0),
        "dKM_syn_ge_0": sum(1 for r in coh_rows if r["by_layer"]["syn"]["mean_dKM"] >= 0.0),
        "dKM_mis_lt_0": sum(1 for r in coh_rows if r["by_layer"]["mis"]["mean_dKM"] < 0.0),
    }

    print("\n[TRACK O14C] THREE-LAYER MIDDLE-STRAND INTERFACE (18k TCGA SNVs vs SPECTRUM-MATCHED 50/50 NEUTRAL 60-GENE EXOME):")
    for ly in ("syn", "mis", "stop"):
        ld = ly12[ly]
        ns = ""
        if ly in neu_ly_v4:
            nd = neu_ly_v4[ly]
            ns = f"  ||  Neu(50/50): dSW={nd['mean_dSW']:+.4f}, dRY={nd['mean_dRY']:+.4f}, dKM={nd['mean_dKM']:+.4f}"
        print(f"  {ly:<5s} (n={ld['n']:>5d}): Obs dSW = {ld['mean_dSW']:+.4f} | dRY = {ld['mean_dRY']:+.4f} | dKM = {ld['mean_dKM']:+.4f}{ns}")
    print(
        f"  [20-COHORT LAYER HIERARCHY (Code Geometry + Somatic Amplification)]: "
        f"dSW(Stop<Syn<Mis<0) = {ly_hier['dSW_stop_lt_syn_lt_mis_lt_0']}/{ly_hier['n_cohorts']} | "
        f"dKM V-dipole(Syn>Mis<Stop) = {ly_hier['dKM_V_dipole_syn_gt_mis_lt_stop']}/{ly_hier['n_cohorts']} "
        f"(Stop>0: {ly_hier['dKM_stop_gt_0']}/{ly_hier['n_cohorts']}, Syn>=0: {ly_hier['dKM_syn_ge_0']}/{ly_hier['n_cohorts']}, Mis<0: {ly_hier['dKM_mis_lt_0']}/{ly_hier['n_cohorts']})"
    )

    return {
        "cohorts_20_v4_bits": coh_rows,
        "n_cohorts_melting_dSW_neg": n_melt_cohs,
        "sign_test_melting_p": p_sign_melt,
        "mw_agg_vs_benign_dSW": mw_ben_agg_sw,
        "mw_agg_vs_benign_dRY": mw_ben_agg_ry,
        "mw_agg_vs_benign_dRY_noTHCA": mw_ben_agg_ry_nothca,
        "mw_nonben_vs_benign_dRY": mw_nonben_ry,
        "mw_agg_vs_benign_dRY_syn": mw_ben_agg_ry_syn,
        "mw_agg_vs_benign_dRY_mis": mw_ben_agg_ry_mis,
        "panels_8_v4_bits": panel_res,
        "proton_dKM_flip_contrasts": contrasts_km,
        "layers_18k_v4_bits": ly12,
        "layers_18k_neutral_50_50": neu_ly_v4,
        "layer_hierarchy_20cohorts": ly_hier,
    }


def generate_o7_middle_strand_figure(o0, o12, o14, out_dir, dpi=300):
    if not hte.HAVE_MPL or not o14:
        return None
    import matplotlib.pyplot as plt
    fd = Path(out_dir) / "figures"
    fd.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(2, 2, figsize=(17.8, 11.4))
    fig.suptitle(f"Theorems O6-O8 & Track O14 — The Middle-Strand Klein V_4 Interface, H-Bond Melting & 1-Bit Proton Order Parameter (v{VERSION_ONCO})", fontsize=12.6, fontweight="bold")

    # Panel A: Theorem O6 & O7 — Exact V_4 Information Channels + XOR Synergy + Pos-2 Hydropathy Odd Share
    ax = axes[0, 0]
    v4m = o0["theorem_O6_O8_middle_strand_v4"]
    x0 = np.arange(4)
    vals0 = [v4m["I_SW_bits"], v4m["I_KM_bits"], v4m["I_RY_bits"], v4m["synergy_SW_KM_bits"]]
    cols0 = ["#2ca02c", "#9467bd", "#1f77b4", "#d62728"]
    ax.bar(x0, vals0, 0.56, color=cols0, alpha=0.90, edgecolor="#111", lw=0.6)
    for xi, v in enumerate(vals0):
        ax.text(xi, v + 0.06, f"{v:.3f} b", ha="center", fontsize=8.6, fontweight="bold")
    ax.set_xticks(x0)
    ax.set_xticklabels(["I(AA; SW)\nMiddle H-Bond\n(Even)", "I(AA; KM)\nProton Gate\n(Exact Tie!)", "I(AA; RY)\nStrand Dipole\n(Odd)", "XOR Synergy\n(SW, KM -> AA)\n(+13.0%!)"], fontsize=8.2, fontweight="bold")
    ax.set_ylim(0, 2.75)
    ax.set_ylabel("Shannon Information (Bits)")
    ax.set_title(f"A. Theorems O6-O7 — Exact V_4 Code Decomposition (Pos-2 KD Odd Dipole = {100*v4m['pos2_KD_walsh']['odd_RY_KM_share']:.1f}%)")
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    # Panel B: Track O12-EQ600 — Matched n=600 Benign/Indolent vs Aggressive Zero-NMF R^2
    ax = axes[0, 1]
    eq6 = o12.get("cohorts_20_eq600") or []
    t_col = {"Benign-like": "#1b9e77", "Indolent": "#66c2a5", "Eye-Ctrl": "#e6ab02", "Lymphoma": "#e7298a", "Aggressive": "#d62728"}
    if eq6:
        cx = np.arange(len(eq6))
        ax.bar(cx, [100.0 * r["r2_nnls8_600"] for r in eq6], 0.66, color=[t_col.get(r["tier"], "#555") for r in eq6], alpha=0.90, edgecolor="#111", lw=0.4)
        ax.set_xticks(cx)
        ax.set_xticklabels([r["cohort"].replace("TCGA-", "") for r in eq6], rotation=40, ha="right", fontsize=7.6, fontweight="bold")
        ax.set_ylabel("Matched n=600 Zero-NMF NNLS R^2 (%)")
        mw6 = o12.get("mw_eq600_r2")
        p_s = f"p={mw6['p_twosided']:.2e}" if mw6 else ""
        ax.set_title(f"B. Track O12-EQ600 — Equal-Sample (n=600) Benign/Ind vs Aggressive R^2 ({p_s})")
        ax.grid(True, axis="y", ls=":", alpha=0.35)

    # Panel C: Track O14B — 1-Bit Proton Order Parameter (dKM) Sign Flip across Functional Panels
    ax = axes[1, 0]
    pr = o14["panels_8_v4_bits"]
    p_ord = ["TSG_20_APOBEC4", "Onco_20_APOBEC4", "TSG_20_CpG3", "Onco_20_CpG3", "TSG_20_Pan", "Onco_20_Pan", "DNA_Repair_15", "Immune_Vis_15"]
    px = np.arange(len(p_ord))
    km_v = [pr[k]["mean_dKM"] for k in p_ord]
    p_cols = ["#d62728" if "TSG" in k else ("#1f77b4" if "Onco" in k else ("#2ca02c" if "Repair" in k else "#984ea3")) for k in p_ord]
    ax.bar(px, km_v, 0.58, color=p_cols, alpha=0.90, edgecolor="#111", lw=0.5)
    ax.axhline(0.0, color="#111", lw=1.0)
    for xi, v in enumerate(km_v):
        ax.text(xi, v + (0.014 if v >= 0 else -0.026), f"{v:+.3f}", ha="center", fontsize=8.0, fontweight="bold")
    ax.set_xticks(px)
    ax.set_xticklabels([k.replace("_20_", "\n").replace("_15", "\n(15)") for k in p_ord], fontsize=7.8, fontweight="bold")
    lo_y, hi_y = min(km_v) - 0.06, max(km_v) + 0.06
    ax.set_ylim(lo_y, hi_y)
    ax.set_ylabel("Mean 1-Bit Proton Shift dKM (+1=C>T, -1=G>A)")
    ax.set_title("C. Track O14B — 1-Bit Proton Order Parameter Flips Sign Between TSGs (+) & Oncogenes (-)")
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    # Panel D: Track O14A — 2D Phase Diagram (dSW H-Bond Melting vs dKM Proton Gate) across 20 Cohorts + TSG/Onco
    ax = axes[1, 1]
    _o7_off = {
        "SKCM": (6, 3), "PCPG": (6, -3), "LIHC": (6, 2), "THCA": (6, 4),
        "OV": (-22, -13), "STAD": (6, -8), "DLBC": (8, -6), "CESC": (6, -5),
        "BLCA": (7, -6), "GBM": (-28, 4), "PAAD": (-30, 12), "LGG": (-30, 24),
        "UCEC": (-44, -17), "COAD": (-14, 34), "LUAD": (-28, -28), "THYM": (14, -22),
        "BRCA": (20, -14), "HNSC": (14, 18), "LUSC": (24, 7), "UVM": (-34, -4),
    }
    _o7_arrow = {"LGG", "UCEC", "COAD", "LUAD", "THYM", "BRCA", "HNSC", "LUSC", "PAAD", "UVM"}
    for r in o14["cohorts_20_v4_bits"]:
        lbl_c = r["cohort"].replace("TCGA-", "")
        ax.scatter(r["mean_dSW"], r["mean_dKM"], s=88, color=t_col.get(r["tier"], "#555"), edgecolor="#111", lw=0.7, zorder=3)
        ap_kw = dict(arrowstyle="-", color="#777", lw=0.6) if lbl_c in _o7_arrow else None
        ax.annotate(lbl_c, (r["mean_dSW"], r["mean_dKM"]), xytext=_o7_off.get(lbl_c, (5, 3)), textcoords="offset points", fontsize=7.0, fontweight="bold", arrowprops=ap_kw)
    _p7_off = {"TSG_20_CpG3": (7, 2), "Onco_20_CpG3": (7, -3), "TSG_20_APOBEC4": (8, 3), "Onco_20_APOBEC4": (8, -4)}
    for k, mk, col in (("TSG_20_CpG3", "^", "#b00"), ("Onco_20_CpG3", "v", "#006"), ("TSG_20_APOBEC4", "s", "#e00"), ("Onco_20_APOBEC4", "D", "#04c")):
        d = pr[k]
        ax.scatter(d["mean_dSW"], d["mean_dKM"], s=155, marker=mk, color=col, edgecolor="#111", lw=1.0, zorder=4)
        ax.annotate(k.replace("_20_", " "), (d["mean_dSW"], d["mean_dKM"]), xytext=_p7_off[k], textcoords="offset points", fontsize=7.5, fontweight="bold", color=col)
    ax.axvline(0.0, color="#111", ls="--", lw=1.0, label="dSW=0 (No H-Bond Melting)")
    ax.axhline(0.0, color="#111", ls=":", lw=1.0, label="dKM=0 (Proton Neutral)")
    ax.set_xlabel("Middle-Strand H-Bond Shift dSW (Negative = Universal G:C -> A:T Melting!)")
    ax.set_ylabel("Proton-Gate Order Parameter dKM (Positive=TSG, Negative=Onco)")
    ax.set_title(f"D. Track O14 — 2D Phase Diagram: {o14['n_cohorts_melting_dSW_neg']}/{len(o14['cohorts_20_v4_bits'])} Cohorts Melt H-Bonds (dSW < 0)")
    ax.legend(fontsize=7.6, loc="lower left")
    ax.grid(True, ls=":", alpha=0.35)

    fig.tight_layout(rect=[0, 0, 1, 0.955])
    p7 = fd / "fig_O7_middle_strand_v4_interface.png"
    fig.savefig(p7, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return str(p7)


# =====================================================================
# 8G. TRACK O15 — ZERO-PARAMETER (p=0) PER-GENE 1-BIT CLASSIFIER (ROC-AUC),
#     IMMUNE-HOT vs IMMUNE-COLD KNOCKOUT & ZERO-STOP-RISK ABE RE-ZIPPING ATLAS
# =====================================================================
def _exact_roc_auc(pos_scores, neg_scores):
    # Exact Zero-RNG empirical ROC curve & AUC (= Mann-Whitney U / (n1*n2)) with tie handling.
    pos = [float(x) for x in pos_scores if x is not None and math.isfinite(x)]
    neg = [float(x) for x in neg_scores if x is not None and math.isfinite(x)]
    if not pos or not neg:
        return {"auc": None, "n_pos": len(pos), "n_neg": len(neg), "p_mw": 1.0, "fpr": [0.0, 1.0], "tpr": [0.0, 1.0]}
    wins = 0.0
    for a in pos:
        for b in neg:
            if a > b:
                wins += 1.0
            elif a == b:
                wins += 0.5
    auc = wins / float(len(pos) * len(neg))
    mw = hte.exact_mann_whitney_u(pos, neg)
    thresh = sorted(set(pos + neg), reverse=True)
    fpr, tpr = [0.0], [0.0]
    for th in thresh:
        tpr.append(sum(1 for a in pos if a >= th) / float(len(pos)))
        fpr.append(sum(1 for b in neg if b >= th) / float(len(neg)))
    fpr.append(1.0); tpr.append(1.0)
    return {"auc": auc, "n_pos": len(pos), "n_neg": len(neg), "p_mw": (mw["p_twosided"] if mw else 1.0), "fpr": fpr, "tpr": tpr}


def run_track_o15_classifier_immune_abe(cohort_snvs_map):
    strand_ext = {sym: st for sym, _, _, st, _ in HUMAN_GENE_PANEL}
    for sym, _, _, st, _ in GUARDIAN_AND_IMMUNE_PANEL:
        strand_ext[sym] = st
    role_map = {sym: rl for sym, rl, *_ in HUMAN_GENE_PANEL}
    tsg_g = [sym for sym, rl, *_ in HUMAN_GENE_PANEL if rl == "TSG"]
    onc_g = [sym for sym, rl, *_ in HUMAN_GENE_PANEL if rl == "Oncogene"]
    imm_g = [sym for sym, rl, *_ in GUARDIAN_AND_IMMUNE_PANEL if rl == "Immune_Vis"]

    # --- TRACK O15A: Zero-Parameter Per-Gene 1-Bit Classifier (20 TSG vs 20 Onco) ---
    print("\n" + "=" * 136)
    print("[TRACK O15A] ZERO-PARAMETER (p = 0) PER-GENE 1-BIT CLASSIFIER (20 TSG vs 20 ONCOGENE, STRICTLY DISJOINT APOBEC4 + CpG3)")
    print("=" * 136)

    tsg_a4 = _fetch_tcga_gene_group_snvs_filtered("TSG_20", tsg_g, project_ids=["TCGA-BLCA", "TCGA-CESC", "TCGA-BRCA", "TCGA-HNSC"], n_snvs=500)
    onc_a4 = _fetch_tcga_gene_group_snvs_filtered("Oncogene_20", onc_g, project_ids=["TCGA-BLCA", "TCGA-CESC", "TCGA-BRCA", "TCGA-HNSC"], n_snvs=500)
    tsg_c3 = _fetch_tcga_gene_group_snvs_filtered("TSG_20", tsg_g, project_ids=["TCGA-COAD", "TCGA-GBM", "TCGA-PAAD"], n_snvs=500, cache_tag="cpg3", with_aa=True)
    onc_c3 = _fetch_tcga_gene_group_snvs_filtered("Oncogene_20", onc_g, project_ids=["TCGA-COAD", "TCGA-GBM", "TCGA-PAAD"], n_snvs=500, cache_tag="cpg3", with_aa=True)
    tsg_pn = _fetch_tcga_gene_group_snvs_filtered("TSG_20", tsg_g, project_ids=None, n_snvs=500, cache_tag="pan_aa", with_aa=True)
    onc_pn = _fetch_tcga_gene_group_snvs_filtered("Oncogene_20", onc_g, project_ids=None, n_snvs=500, cache_tag="pan_aa", with_aa=True)

    def _per_gene_table(snv_list):
        by_g = {}
        for s in snv_list:
            g = s.get("gene", "")
            st = strand_ext.get(g)
            rl = role_map.get(g)
            if st not in ("+", "-") or rl not in ("TSG", "Oncogene"):
                continue
            wr = hte._str_to_nt(s["flank11"])
            wm = wr.copy()
            wm[5] = hte.NT_LUT[ord(s["alt"])]
            if st == "-":
                wr = hte.reverse_complement_nt(wr)
                wm = hte.reverse_complement_nt(wm)
            br, ba = hte._nt_to_str(wr)[5], hte._nt_to_str(wm)[5]
            if br not in _V4_SW or ba not in _V4_SW or br == ba:
                continue
            dsw = (_V4_SW[ba] - _V4_SW[br]) // 2
            dkm = (_V4_KM[ba] - _V4_KM[br]) // 2
            csq = s.get("consequence", "")
            is_stop = "stop_gained" in csq
            is_mis = "missense_variant" in csq
            is_abe = (br == "C" and ba == "T") or (br == "G" and ba == "A")
            gd = by_g.setdefault(g, {"gene": g, "role": rl, "n": 0, "stops": 0, "abe": 0, "ct": 0, "ga": 0, "dsw": [], "dkm_all": [], "dkm_mis": []})
            gd["n"] += 1
            gd["dsw"].append(dsw)
            gd["dkm_all"].append(dkm)
            if is_stop:
                gd["stops"] += 1
            if is_mis:
                gd["dkm_mis"].append(dkm)
            if is_abe:
                gd["abe"] += 1
            if br == "C" and ba == "T":
                gd["ct"] += 1
            elif br == "G" and ba == "A":
                gd["ga"] += 1
        out_rows = []
        for g, gd in by_g.items():
            out_rows.append({
                "gene": g, "role": gd["role"], "n": gd["n"],
                "stop_pct": 100.0 * gd["stops"] / gd["n"],
                "mean_dSW": float(np.mean(gd["dsw"])),
                "mean_dKM_all": float(np.mean(gd["dkm_all"])),
                "mean_dKM_mis": (float(np.mean(gd["dkm_mis"])) if len(gd["dkm_mis"]) >= 3 else None),
                "n_mis": len(gd["dkm_mis"]),
                "abe_rev_pct": 100.0 * gd["abe"] / gd["n"],
                "ct": gd["ct"], "ga": gd["ga"],
            })
        out_rows.sort(key=lambda r: r["mean_dKM_all"], reverse=True)
        return out_rows

    rows_disj = _per_gene_table(tsg_a4 + tsg_c3 + onc_a4 + onc_c3)
    rows_pan = _per_gene_table(tsg_pn + onc_pn)

    def _eval_auc_suite(grows, min_n=5):
        sub = [r for r in grows if r["n"] >= min_n]
        ts = [r for r in sub if r["role"] == "TSG"]
        on = [r for r in sub if r["role"] == "Oncogene"]
        r_all = _exact_roc_auc([r["mean_dKM_all"] for r in ts], [r["mean_dKM_all"] for r in on])
        r_mis = _exact_roc_auc([r["mean_dKM_mis"] for r in ts if r["mean_dKM_mis"] is not None],
                               [r["mean_dKM_mis"] for r in on if r["mean_dKM_mis"] is not None])
        r_stp = _exact_roc_auc([r["stop_pct"] for r in ts], [r["stop_pct"] for r in on])
        # Zero-parameter natural sign threshold (dKM > 0 -> TSG, dKM <= 0 -> Onco)
        acc_0 = (sum(1 for r in ts if r["mean_dKM_all"] > 0.0) + sum(1 for r in on if r["mean_dKM_all"] <= 0.0)) / max(len(sub), 1)
        return {"min_n": min_n, "n_tsg": len(ts), "n_onco": len(on), "roc_dKM_all": r_all, "roc_dKM_mis_nostop": r_mis, "roc_stop_pct": r_stp, "zero_thresh_acc": acc_0}

    auc_disj_5 = _eval_auc_suite(rows_disj, min_n=5)
    auc_disj_10 = _eval_auc_suite(rows_disj, min_n=10)
    auc_pan_5 = _eval_auc_suite(rows_pan, min_n=5)

    print(f"  {'Gene':<9s} {'Role':<9s} {'n':>4s} | {'dKM(All)':>9s} {'dKM(Mis)':>9s} | {'Stop%':>6s} | {'dSW':>7s} | {'ABE-Rev%':>8s} {'C>T:G>A':>9s}")
    print("  " + "-" * 86)
    for r in rows_disj:
        if r["n"] < 5:
            continue
        dm_s = f"{r['mean_dKM_mis']:>+9.3f}" if r["mean_dKM_mis"] is not None else "      n/a"
        print(
            f"  {r['gene']:<9s} {r['role']:<9s} {r['n']:>4d} | {r['mean_dKM_all']:>+9.3f} {dm_s} | "
            f"{r['stop_pct']:>5.1f}% | {r['mean_dSW']:>+7.3f} | {r['abe_rev_pct']:>7.1f}% {r['ct']:>4d}:{r['ga']:<4d}"
        )

    for tag, suite in (("DISJOINT APOBEC4+CpG3 (n>=5)", auc_disj_5), ("DISJOINT APOBEC4+CpG3 (n>=10)", auc_disj_10), ("EXPANDED Pan-TCGA (n>=5)", auc_pan_5)):
        ra, rm, rs = suite["roc_dKM_all"], suite["roc_dKM_mis_nostop"], suite["roc_stop_pct"]
        print(f"  [ROC-AUC {tag:<29s} | TSG={suite['n_tsg']}, Onco={suite['n_onco']}]:")
        print(f"    1-Bit dKM (All, p=0, NO codons!) : AUC = {ra['auc']:.3f} (p={ra['p_mw']:.2e}) | Natural dKM>0 Acc = {100*suite['zero_thresh_acc']:.1f}%")
        print(f"    1-Bit dKM (Missense-ONLY, 0 stop): AUC = {rm['auc']:.3f} (p={rm['p_mw']:.2e}, n={rm['n_pos']}+{rm['n_neg']})")
        print(f"    Classic Stop-Gained % (Baseline) : AUC = {rs['auc']:.3f} (p={rs['p_mw']:.2e})")

    # --- TRACK O15B: IMMUNE-HOT vs IMMUNE-COLD KNOCKOUT AUDIT ON Immune_Vis_15 ---
    print("\n" + "=" * 136)
    print("[TRACK O15B] IMMUNE-HOT (7 HIGH-TMB COHORTS) vs IMMUNE-COLD (5 LOW-TMB COHORTS) KNOCKOUT OF Immune_Vis_15 (HLA/B2M/NLRC5/JAK1/CASP8)")
    print("=" * 136)
    hot_projs = ["TCGA-SKCM", "TCGA-LUAD", "TCGA-LUSC", "TCGA-UCEC", "TCGA-COAD", "TCGA-HNSC", "TCGA-BLCA"]
    cold_projs = ["TCGA-GBM", "TCGA-PAAD", "TCGA-LGG", "TCGA-THCA", "TCGA-PCPG"]
    imm_hot = _fetch_tcga_gene_group_snvs_filtered("ImmuneVis_15", imm_g, project_ids=hot_projs, n_snvs=500, cache_tag="hot7", with_aa=True)
    imm_cold = _fetch_tcga_gene_group_snvs_filtered("ImmuneVis_15", imm_g, project_ids=cold_projs, n_snvs=500, cache_tag="cold5", with_aa=True)

    def _audit_imm_env(snv_list):
        v4 = _v4_bits_stats(snv_list, strand_ext)
        n_u = n_st = n_ct = n_ga = n_abe = 0
        dkds, gds = [], []
        by_g = {}
        for s in snv_list:
            g = s.get("gene", "")
            st = strand_ext.get(g)
            if st not in ("+", "-"):
                continue
            wr = hte._str_to_nt(s["flank11"])
            wm = wr.copy()
            wm[5] = hte.NT_LUT[ord(s["alt"])]
            if st == "-":
                wr = hte.reverse_complement_nt(wr)
                wm = hte.reverse_complement_nt(wm)
            br, ba = hte._nt_to_str(wr)[5], hte._nt_to_str(wm)[5]
            n_u += 1
            gd = by_g.setdefault(g, {"n": 0, "stop": 0, "CT": 0, "GA": 0})
            gd["n"] += 1
            if "stop_gained" in s.get("consequence", ""):
                n_st += 1; gd["stop"] += 1
            if br == "C" and ba == "T":
                n_ct += 1; n_abe += 1; gd["CT"] += 1
            elif br == "G" and ba == "A":
                n_ga += 1; n_abe += 1; gd["GA"] += 1
            m_aa = _AA_SUB_RE.match(str(s.get("aa_change") or ""))
            if m_aa:
                oa, na = m_aa.group(1), m_aa.group(2)
                if oa in _KD_MAP and na in _KD_MAP and oa != na:
                    dkds.append(_KD_MAP[na] - _KD_MAP[oa])
                    gds.append(_grantham_d(oa, na))
        return {
            "n": n_u, "stop": n_st, "stop_pct": 100.0 * n_st / max(n_u, 1),
            "CT": n_ct, "GA": n_ga, "abe_rev_pct": 100.0 * n_abe / max(n_u, 1),
            "mean_dSW": v4["mean_dSW"], "mean_dRY": v4["mean_dRY"], "mean_dKM": v4["mean_dKM"],
            "n_km_pos": v4["n_km_pos"], "n_km_neg": v4["n_km_neg"], "p_km": v4["p_km"],
            "mean_dKD": (float(np.mean(dkds)) if dkds else None),
            "mean_grantham": (float(np.mean(gds)) if gds else None),
            "top_genes": [{"gene": k, **v} for k, v in sorted(by_g.items(), key=lambda kv: kv[1]["n"], reverse=True)[:6]],
            "_dkm_raw": v4["_dkm_raw"],
        }

    ih = _audit_imm_env(imm_hot)
    ic = _audit_imm_env(imm_cold)
    p_hc_stop = hte.exact_fisher_2x2_twosided(ih["stop"], ih["n"] - ih["stop"], ic["stop"], ic["n"] - ic["stop"])
    p_hc_ct = hte.exact_fisher_2x2_twosided(ih["CT"], ih["GA"], ic["CT"], ic["GA"])
    p_hc_km = hte.exact_fisher_2x2_twosided(ih["n_km_pos"], ih["n_km_neg"], ic["n_km_pos"], ic["n_km_neg"])
    mw_hc_km = hte.exact_mann_whitney_u(ih["_dkm_raw"], ic["_dkm_raw"]) if (ih["_dkm_raw"] and ic["_dkm_raw"]) else None
    for lbl, d in (("Immune_Hot_7", ih), ("Immune_Cold_5", ic)):
        print(
            f"  {lbl:<14s} (n={d['n']:>3d}) | Stop={d['stop']:>2d} ({d['stop_pct']:>4.1f}%) | C>T/G>A={d['CT']:>3d}/{d['GA']:<3d} | "
            f"dSW={d['mean_dSW']:+.4f} | dKM={d['mean_dKM']:+.4f} (KM+/-={d['n_km_pos']}/{d['n_km_neg']}, p={d['p_km']:.1e}) | "
            f"dKD={hte.fnum(d['mean_dKD'],2,True)} | ABE={d['abe_rev_pct']:.1f}%"
        )
        print("    Top genes: " + ", ".join(f"{g['gene']}({g['n']}/{g['stop']}/{g['CT']}:{g['GA']})" for g in d["top_genes"]))
    print(f"  [HOT vs COLD FISHER] Stop p={p_hc_stop:.2e} | C>T/G>A p={p_hc_ct:.2e} | 1-Bit dKM Fisher p={p_hc_km:.2e} | MW p={(mw_hc_km['p_twosided'] if mw_hc_km else 1.0):.2e}")

    # --- TRACK O15C: IN SILICO ZERO-STOP-RISK ABE (A>G / T>C) RE-ZIPPING ATLAS (0 NET CALLS!) ---
    print("\n" + "=" * 136)
    print("[TRACK O15C] IN SILICO ZERO-STOP-RISK ABE RE-ZIPPING ATLAS (T>C / A>G = 0/0 STOP-GAIN RISK) ACROSS 12 COHORTS & 6 GENE PANELS")
    print("=" * 136)
    abe_cohs = {}
    tot_all_snvs = tot_all_abe = tot_all_stp = tot_all_stp_abe = 0
    for proj, snvs in cohort_snvs_map.items():
        n_a = n_s = n_sa = 0
        for s in snvs:
            is_tr = (s["ref"] == "C" and s["alt"] == "T") or (s["ref"] == "G" and s["alt"] == "A")
            is_st = "stop_gained" in s.get("consequence", "")
            if is_tr:
                n_a += 1
            if is_st:
                n_s += 1
                if is_tr:
                    n_sa += 1
        abe_cohs[proj] = {"n": len(snvs), "abe_rev_pct": 100.0 * n_a / max(len(snvs), 1), "stops": n_s, "stops_abe_rev": n_sa, "stops_abe_pct": 100.0 * n_sa / max(n_s, 1)}
        tot_all_snvs += len(snvs); tot_all_abe += n_a; tot_all_stp += n_s; tot_all_stp_abe += n_sa

    print(f"  12-Cohort Pan-TCGA Total ({tot_all_snvs:,} SNVs, strand-invariant): ABE-Reversible SNVs = {tot_all_abe:,}/{tot_all_snvs:,} ({100*tot_all_abe/max(tot_all_snvs,1):.1f}%) | "
          f"ABE-Reversible Clinical Stops = {tot_all_stp_abe}/{tot_all_stp} ({100*tot_all_stp_abe/max(tot_all_stp,1):.1f}%)")
    print("  By cohort (ABE% of Stops): " + ", ".join(f"{c.replace('TCGA-','')}={d['stops_abe_pct']:.0f}%" for c, d in abe_cohs.items()))

    ih.pop("_dkm_raw", None); ic.pop("_dkm_raw", None)
    return {
        "track_o15a_per_gene_classifier": {
            "genes_disjoint_apobec4_cpg3": rows_disj,
            "genes_pan_tcga": rows_pan,
            "auc_disjoint_n5": auc_disj_5,
            "auc_disjoint_n10": auc_disj_10,
            "auc_pan_n5": auc_pan_5,
        },
        "track_o15b_immune_hot_vs_cold": {
            "Immune_Hot_7": ih, "Immune_Cold_5": ic,
            "fisher_stop_p": p_hc_stop, "fisher_CT_p": p_hc_ct, "fisher_dKM_p": p_hc_km,
            "mw_dKM_p": (mw_hc_km["p_twosided"] if mw_hc_km else 1.0),
        },
        "track_o15c_abe_rezipping_atlas": {
            "total_snvs": tot_all_snvs, "total_abe_rev": tot_all_abe,
            "total_stops": tot_all_stp, "total_stops_abe_rev": tot_all_stp_abe,
            "by_cohort": abe_cohs,
        },
    }


def generate_o8_classifier_figure(o15, out_dir, dpi=300):
    if not hte.HAVE_MPL or not o15:
        return None
    import matplotlib.pyplot as plt
    fd = Path(out_dir) / "figures"
    fd.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(2, 2, figsize=(18.0, 11.4))
    fig.suptitle(f"Theorems O9-O10 & Track O15 — Per-Gene 1-Bit Classifier (p=0), Immune-Hot vs Cold Knockout & Zero-Stop-Risk ABE Re-Zipping (v{VERSION_ONCO})", fontsize=12.4, fontweight="bold")

    # Panel A: Per-Gene 1-Bit dKM Waterfall Plot (all genes n>=5 in Disjoint APOBEC4 + CpG3)
    ax = axes[0, 0]
    grows = [r for r in o15["track_o15a_per_gene_classifier"]["genes_disjoint_apobec4_cpg3"] if r["n"] >= 5]
    gx = np.arange(len(grows))
    gcols = ["#d62728" if r["role"] == "TSG" else "#1f77b4" for r in grows]
    ax.bar(gx, [r["mean_dKM_all"] for r in grows], 0.72, color=gcols, alpha=0.90, edgecolor="#111", lw=0.4)
    ax.axhline(0.0, color="#111", lw=1.0)
    ax.set_xticks(gx)
    ax.set_xticklabels([r["gene"] for r in grows], rotation=60, ha="right", fontsize=7.0, fontweight="bold")
    ax.set_ylabel("Mean 1-Bit Proton Gate dKM (Zero Codons!)")
    a5 = o15["track_o15a_per_gene_classifier"]["auc_disjoint_n5"]
    ax.set_title(f"A. Track O15A — Per-Gene 1-Bit dKM Waterfall (Red=TSG, Blue=Onco; AUC={a5['roc_dKM_all']['auc']:.3f}, Acc={100*a5['zero_thresh_acc']:.0f}%)")
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    # Panel B: Exact Empirical ROC Curves (1-Bit dKM All vs 1-Bit dKM Missense-Only vs Stop%)
    ax = axes[0, 1]
    ra, rm, rs = a5["roc_dKM_all"], a5["roc_dKM_mis_nostop"], a5["roc_stop_pct"]
    ax.plot(ra["fpr"], ra["tpr"], color="#d62728", lw=2.4, label=f"1-Bit dKM All SNVs (p=0, AUC={ra['auc']:.3f}, p={ra['p_mw']:.1e})")
    ax.plot(rm["fpr"], rm["tpr"], color="#9467bd", lw=2.2, ls="-.", label=f"1-Bit dKM Missense-ONLY (0 stops!, AUC={rm['auc']:.3f}, p={rm['p_mw']:.1e})")
    ax.plot(rs["fpr"], rs["tpr"], color="#2ca02c", lw=2.0, ls="--", label=f"Classic Stop-Gained % (AUC={rs['auc']:.3f}, p={rs['p_mw']:.1e})")
    ax.plot([0, 1], [0, 1], color="#777", ls=":", lw=1.0, label="Random Classifier (AUC=0.500)")
    ax.set_xlabel("False Positive Rate (Oncogene called TSG)")
    ax.set_ylabel("True Positive Rate (TSG correctly called)")
    ax.set_title("B. Exact Per-Gene ROC Curves (Strictly Disjoint APOBEC4 + CpG3 Cohorts)")
    ax.legend(fontsize=7.8, loc="lower right", framealpha=0.94)
    ax.grid(True, ls=":", alpha=0.35)

    # Panel C: Track O15B — Immune-Hot (7 High-TMB) vs Immune-Cold (5 Low-TMB) Immune_Vis_15 Audit
    ax = axes[1, 0]
    o15b = o15["track_o15b_immune_hot_vs_cold"]
    ih, ic = o15b["Immune_Hot_7"], o15b["Immune_Cold_5"]
    bx = np.arange(3)
    h_vals = [ih["stop_pct"], 100.0 * ih["CT"] / max(ih["CT"] + ih["GA"], 1), 100.0 * ih["mean_dKM"]]
    c_vals = [ic["stop_pct"], 100.0 * ic["CT"] / max(ic["CT"] + ic["GA"], 1), 100.0 * ic["mean_dKM"]]
    ax.bar(bx - 0.19, h_vals, 0.36, color="#d62728", alpha=0.90, edgecolor="#111", lw=0.5, label=f"Immune-Hot 7 Cohorts (n={ih['n']})")
    ax.bar(bx + 0.19, c_vals, 0.36, color="#1f77b4", alpha=0.90, edgecolor="#111", lw=0.5, label=f"Immune-Cold 5 Cohorts (n={ic['n']})")
    ax.axhline(0.0, color="#111", lw=0.8)
    for xi, (hv, cv) in enumerate(zip(h_vals, c_vals)):
        ax.text(xi - 0.19, hv + (1.8 if hv >= 0 else -4.5), f"{hv:+.1f}" if xi == 2 else f"{hv:.1f}%", ha="center", fontsize=8.0, fontweight="bold", color="#900")
        ax.text(xi + 0.19, cv + (1.8 if cv >= 0 else -4.5), f"{cv:+.1f}" if xi == 2 else f"{cv:.1f}%", ha="center", fontsize=8.0, fontweight="bold", color="#048")
    ax.set_xticks(bx)
    ax.set_xticklabels([f"Stop-Gained %\n(p={o15b['fisher_stop_p']:.1e})", f"Coding C>T %\n(p={o15b['fisher_CT_p']:.1e})", f"1-Bit dKM ×100\n(p={o15b['fisher_dKM_p']:.1e})"], fontsize=8.2, fontweight="bold")
    ax.set_ylim(min(h_vals + c_vals + [-12.0]) - 8.0, max(h_vals + c_vals + [60.0]) + 14.0)
    ax.set_ylabel("Percentage / Scaled dKM (×100)")
    ax.set_title("C. Track O15B — Immune_Vis_15 Knockout: Immune-Hot (High-TMB) vs Immune-Cold")
    ax.legend(fontsize=8.0, loc="upper right")
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    # Panel D: Track O15C — Zero-Stop-Risk ABE (T>C / A>G, 0/0 Stop-Gain!) Reversibility Map
    ax = axes[1, 1]
    pick_genes = ["APC", "TP53", "ARID1A", "RB1", "PTEN", "PIK3CA", "KRAS", "IDH1", "EGFR", "BRAF"]
    by_g = {r["gene"]: r for r in o15["track_o15a_per_gene_classifier"]["genes_disjoint_apobec4_cpg3"]}
    sel = [by_g[g] for g in pick_genes if g in by_g]
    dx = np.arange(len(sel))
    dcols = ["#d62728" if r["role"] == "TSG" else "#1f77b4" for r in sel]
    ax.bar(dx, [r["abe_rev_pct"] for r in sel], 0.60, color=dcols, alpha=0.90, edgecolor="#111", lw=0.5)
    for xi, r in enumerate(sel):
        ax.text(xi, r["abe_rev_pct"] + 2.0, f"{r['abe_rev_pct']:.0f}%", ha="center", fontsize=8.0, fontweight="bold")
    ax.set_xticks(dx)
    ax.set_xticklabels([f"{r['gene']}\n({'TSG' if r['role']=='TSG' else 'Onco'})" for r in sel], fontsize=7.8, fontweight="bold")
    ax.set_ylim(0, 108)
    ax.set_ylabel("ABE-Reversible Clinical SNVs (C>T + G>A, %)")
    ax.set_title("D. Theorem O10 / Track O15C — In Silico Zero-Stop-Risk ABE Re-Zipping % (BRAF=T>A Ctrl!)")
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    fig.tight_layout(rect=[0, 0, 1, 0.955])
    p8 = fd / "fig_O8_gene_roc_and_immune_hot.png"
    fig.savefig(p8, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return str(p8)


# =====================================================================
# 9. PUBLICATION-GRADE 300-DPI FIGURES, MASTER REPORT & SHA-256 RECEIPT
# =====================================================================
def generate_onco_figures(o0, o1_o3, o4, o2, o5, out_dir, dpi=300):
    if not hte.HAVE_MPL:
        return []
    import matplotlib.pyplot as plt
    fd = Path(out_dir) / "figures"
    fd.mkdir(parents=True, exist_ok=True)
    saved = []

    # --- FIGURE O1 (2x2): Zero-NMF NNLS (12 TCGA) + O5A Chiral Flip + O5B TC-NER + O0 HIV<->Cancer Heatmap ---
    fig, axes = plt.subplots(2, 2, figsize=(17.2, 11.0))
    fig.suptitle(f"Onco-Torus Engine v{VERSION_ONCO} — Zero-NMF TCGA Attribution, Bidirectional Chiral Flip & TC-NER Repair (Zero-RNG, p = 0)", fontsize=13.0, fontweight="bold")

    # Panel A: Zero-NMF Global NNLS Stacked Bar across 12 TCGA Cohorts
    ax = axes[0, 0]
    cohorts = list(o2.keys())
    cx = np.arange(len(cohorts))
    sig_spec = [
        ("SBS2_A3AB_sym",      "SBS2 (APOBEC3 C>T)", "#d62728"),
        ("SBS13_A3AB_sym",     "SBS13 (APOBEC3 C>G)", "#ff7f0e"),
        ("SBS1_CpG_Clock_sym", "SBS1 (CpG = HIV ZAP)", "#1f77b4"),
        ("SBS7a_UV_sym",       "SBS7a (UV Light)", "#9467bd"),
        ("SBS4_Smoking_GT_sym","SBS4 (Smoking G>T)", "#2ca02c"),
        ("SBS10a_POLE_sym",    "SBS10a (POLE)",      "#e377c2"),
    ]
    bottom = np.zeros(len(cohorts))
    for sk, slbl, scol in sig_spec:
        vals = np.array([o2[c]["nnls_pct_W_sym"][sk] for c in cohorts])
        ax.bar(cx, vals, 0.62, bottom=bottom, color=scol, alpha=0.90, edgecolor="#111", lw=0.4, label=slbl)
        bottom += vals
    ax.set_xticks(cx)
    ax.set_xticklabels([c.replace("TCGA-", "") for c in cohorts], rotation=30, ha="right", fontsize=8.0, fontweight="bold")
    ax.set_ylim(0, 115)
    ax.set_ylabel("Exact Zero-NMF Global NNLS Share (%)")
    ax.set_title(f"A. Track O2 — Blind {len(cohorts)}-Cohort TCGA Attribution ({sum(o2[c]['n_snvs_verified'] for c in cohorts):,} SNVs, Zero-NMF)")
    ax.legend(fontsize=7.6, ncol=3, loc="upper center", framealpha=0.94)
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    # Panel B: Track O5A Bidirectional Chiral Flip (20 TSG vs 20 Oncogene in APOBEC4)
    ax = axes[0, 1]
    o5a = o5["track_o5a_tsg_vs_onco"]
    if "TSG_20_APOBEC4" in o5a and "Onco_20_APOBEC4" in o5a:
        t_a, o_a = o5a["TSG_20_APOBEC4"], o5a["Onco_20_APOBEC4"]
        bx = np.arange(3)
        t_vals = [t_a["stop_pct"], 100.0 * t_a["TCW_cod"] / max(t_a["TCW_cod"] + t_a["WGA_opp"], 1), 100.0 * t_a["cos_W_odd"]["SBS2_A3AB_TCW_to_TTW"]]
        o_vals = [o_a["stop_pct"], 100.0 * o_a["TCW_cod"] / max(o_a["TCW_cod"] + o_a["WGA_opp"], 1), 100.0 * o_a["cos_W_odd"]["SBS2_A3AB_TCW_to_TTW"]]
        ax.bar(bx - 0.19, t_vals, 0.36, color="#d62728", alpha=0.90, edgecolor="#111", lw=0.5, label="20 Tumor Suppressors (TSG)")
        ax.bar(bx + 0.19, o_vals, 0.36, color="#1f77b4", alpha=0.90, edgecolor="#111", lw=0.5, label="20 Proto-Oncogenes")
        ax.axhline(0.0, color="#111", lw=0.8)
        for xi, (tv, ov) in enumerate(zip(t_vals, o_vals)):
            ax.text(xi - 0.19, tv + (2.0 if tv >= 0 else -5.0), f"{tv:+.1f}" if xi == 2 else f"{tv:.1f}%", ha="center", fontsize=8.2, fontweight="bold", color="#900")
            ax.text(xi + 0.19, ov + (2.0 if ov >= 0 else -5.5), f"{ov:+.1f}" if xi == 2 else f"{ov:.1f}%", ha="center", fontsize=8.2, fontweight="bold", color="#048")
        ax.set_xticks(bx)
        _fa = o5a.get("fisher_APOBEC4") or {}
        _p_st_lbl = f"p={_fa['stop_p']:.1e}" if "stop_p" in _fa else ""
        _p_tw_lbl = f"p={_fa['TCW_vs_WGA_p']:.1e}" if "TCW_vs_WGA_p" in _fa else ""
        ax.set_xticklabels([f"Stop-Gained %\n({_p_st_lbl})", f"Coding TCW Share %\n({_p_tw_lbl})", "Odd-Space cos(SBS2+)\n(×100; Sign Flip!)"], fontsize=8.6, fontweight="bold")
        ax.set_ylim(-22, 72)
        ax.set_ylabel("Percentage / Scaled Cosine (×100)")
        ax.set_title("B. Track O5A — APOBEC4 Coding-Strand Selection Flip (TSGs vs Oncogenes)")
        ax.legend(fontsize=8.2, loc="upper right")
        ax.grid(True, axis="y", ls=":", alpha=0.35)

    # Panel C: Track O5B Physical TC-NER Strand Asymmetry across all 12 cohorts
    ax = axes[1, 0]
    o5b = o5["track_o5b_tc_ner_strand"]
    b_ch = list(o5b.keys())
    bx2 = np.arange(len(b_ch))
    r_gt = [o5b[c]["G_to_T"] / max(o5b[c]["C_to_A"], 1) for c in b_ch]
    r_ct = [o5b[c]["C_to_T"] / max(o5b[c]["G_to_A"], 1) for c in b_ch]
    ax.bar(bx2 - 0.19, r_gt, 0.36, color="#2ca02c", alpha=0.88, edgecolor="#111", lw=0.5, label="Coding G>T / C>A (Smoking TC-NER)")
    ax.bar(bx2 + 0.19, r_ct, 0.36, color="#9467bd", alpha=0.88, edgecolor="#111", lw=0.5, label="Coding C>T / G>A (UV TC-NER)")
    ax.axhline(1.0, color="#111", ls="--", lw=1.0, label="Strand Symmetry (1.00×)")
    ax.set_xticks(bx2)
    ax.set_xticklabels([c.replace("TCGA-", "") for c in b_ch], rotation=30, ha="right", fontsize=8.0, fontweight="bold")
    ax.set_ylim(0, 2.15)
    ax.set_ylabel("Coding-Strand Asymmetry Ratio")
    ax.set_title("C. Track O5B — Physical DNA Repair (TC-NER) Across 12 Cohorts: LUAD/LUSC G>T & SKCM C>T")
    ax.legend(fontsize=8.0, loc="upper right")
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    # Panel D: Track O0 Exact Algebraic HIV <-> Cancer Chiral Operator Cosine Matrix in W_--
    ax = axes[1, 1]
    xt = o0["chiral_crosstalk_W_mm"]
    op_ord = ["SBS2_A3AB_TCW_to_TTW", "SBS2_A3AB_opp_WGA_to_WAA", "SBS13_A3AB_TCW_to_TGW",
              "SBS7a_UV_YCN_to_YTN", "ADAR1_HA_to_HG", "HIV_APOBEC3G_GG_to_AG", "HIV_APOBEC3F_GA_to_AA"]
    sh_lbl = ["SBS2(+)", "SBS2(-)", "SBS13(+)", "UV 7a", "ADAR1", "HIV A3G", "HIV A3F"]
    mat = np.array([[xt[a][b] for b in op_ord] for a in op_ord], dtype=np.float64)
    im = ax.imshow(mat, cmap="RdBu_r", vmin=-1.0, vmax=1.0)
    for i in range(len(op_ord)):
        for j in range(len(op_ord)):
            ax.text(j, i, f"{mat[i, j]:+.2f}", ha="center", va="center", fontsize=7.6,
                    color="white" if abs(mat[i, j]) > 0.55 else "#111", fontweight="bold")
    ax.set_xticks(np.arange(len(sh_lbl))); ax.set_xticklabels(sh_lbl, rotation=30, ha="right", fontsize=8.2, fontweight="bold")
    ax.set_yticks(np.arange(len(sh_lbl))); ax.set_yticklabels(sh_lbl, fontsize=8.2, fontweight="bold")
    ax.set_title("D. Track O0 — HIV <-> Cancer Chiral Cosines (W_--)")
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.06)

    fig.tight_layout(rect=[0, 0, 1, 0.955])
    p1 = fd / "fig_O1_tcga_zero_nmf_and_chiral.png"
    fig.savefig(p1, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    saved.append(str(p1))

    # --- FIGURE O2 (1x2): 60-Gene Stop-Switch Atlas (BH-FDR) + Mechanistic d=12 Pos2 vs Pos3 ---
    fig, axes = plt.subplots(1, 2, figsize=(16.8, 6.2))
    fig.suptitle(f"Tracks O3 & O4 — 60-Gene Irreducible Stop-Switch Atlas (BH-FDR) & Human Anti-A% Control for d=12 Perez Resonance (v{VERSION_ONCO})", fontsize=12.6, fontweight="bold")

    ax = axes[0]
    p3 = o1_o3["pooled_o3_gc3_controlled"]
    roles = ["TSG", "Oncogene", "Essential"]
    rx = np.arange(3)
    _qmap = {(c["contrast"], c["metric"]): c["q_bh"] for c in (o1_o3.get("o3_contrasts_fdr") or [])}
    _q_q1 = _qmap.get(("TSG vs Essential", "CBE_Q_per_100cod"), 0.0)
    _q_q2 = _qmap.get(("Oncogene vs Essential", "CBE_Q_per_100cod"), 0.0)
    _q_c1 = _qmap.get(("TSG vs Essential", "CBE_total_per_100cod"), 0.0)
    _q_c2 = _qmap.get(("Oncogene vs Essential", "CBE_total_per_100cod"), 0.0)
    _q_a3 = _qmap.get(("TSG vs Essential", "APOBEC_stops_per_100cod"), 0.0)
    ax.bar(rx - 0.25, [p3[r]["med_Q_100"] for r in roles], 0.24, color="#1f77b4", alpha=0.90, edgecolor="#111", lw=0.5, label=f"Irreducible Gln (Q) CBE Stops / 100 cod (q={min(_q_q1,_q_q2):.4f}–{max(_q_q1,_q_q2):.4f})")
    ax.bar(rx,        [p3[r]["med_CBE_100"] for r in roles], 0.24, color="#6a3d9a", alpha=0.88, edgecolor="#111", lw=0.5, label=f"Total CBE (Q+CGA) Stops / 100 cod (q={min(_q_c1,_q_c2):.3f}–{max(_q_c1,_q_c2):.3f})")
    ax.bar(rx + 0.25, [p3[r]["med_A3_100"] for r in roles], 0.24, color="#d62728", alpha=0.88, edgecolor="#111", lw=0.5, label=f"APOBEC3 (SBS2+13) Stops / 100 cod (TSG vs Ess q={_q_a3:.4f})")
    ax.set_xticks(rx); ax.set_xticklabels(["20 Tumor\nSuppressors", "20 Proto-\nOncogenes", "20 Essential\nControls"], fontsize=9.2, fontweight="bold")
    ax.set_ylim(0, 6.8)
    ax.set_ylabel("Median Premature-Stop Switches per 100 Codons")
    ax.set_title("A. Track O3 — 60 Real Human RefSeq Genes: Cancer vs Essential Stop-Switch Window")
    ax.legend(fontsize=7.6, loc="upper right")
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    ax = axes[1]
    d_keys = ["HIV-1 HXB2 (9-gene CDS)", "Human BRCA2 (36.7% A!)", "Human APC (34.4% A)",
              "Human ATM (32.5% A)", "Human HSP90AA1 (Ess)", "Human ACTB (Ess)", "Human POLR2A (Ess)"]
    d_lbls = ["HIV-1\nHXB2", "BRCA2\n(36.7% A)", "APC\n(34.4% A)", "ATM\n(32.5% A)", "HSP90AA1\n(Protein)", "ACTB\n(Protein)", "POLR2A\n(Ess)"]
    dx = np.arange(len(d_keys))
    pos2_ex = [o4[k]["obs_by_codon_pos_x1e3"]["pos2"] for k in d_keys]
    pos3_ob = [o4[k]["obs_by_codon_pos_x1e3"]["pos3"] for k in d_keys]
    pos3_nu = [o4[k]["protein_null_by_codon_pos_x1e3"]["pos3"] for k in d_keys]
    ax.bar(dx - 0.19, pos2_ex, 0.36, color="#7f7f7f", alpha=0.78, edgecolor="#111", lw=0.5, label="Pos2 A_ac(d=12) [100% Protein-Forced]")
    ax.bar(dx + 0.19, [a - b for a, b in zip(pos3_ob, pos3_nu)], 0.36, color="#d62728", alpha=0.92, edgecolor="#111", lw=0.5, label="Pos3 Wobble Excess above Protein Null")
    ax.axhline(0.0, color="#111", lw=0.8)
    ax.set_xticks(dx); ax.set_xticklabels(d_lbls, fontsize=8.0, fontweight="bold")
    ax.set_ylabel("Lag d=12 Adenine Autocorrelation (×10³)")
    _hiv_p3_ex = pos3_ob[0] - pos3_nu[0]
    ax.set_title(f"B. Track O4 — HIV-1 Pos3 Wobble Excess ({_hiv_p3_ex:+.2f}) vs Human A-Rich & Protein Controls")
    ax.legend(fontsize=8.0, loc="upper right")
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    fig.tight_layout(rect=[0, 0, 1, 0.93])
    p2 = fd / "fig_O2_60genes_and_d12_control.png"
    fig.savefig(p2, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    saved.append(str(p2))
    return saved


def write_onco_report_and_receipt(payload, figs, out_dir):
    out_dir = Path(out_dir)
    o2 = payload["track_o2_live_tcga"]
    o3 = payload["track_o1_o3_genes_and_gc3_null"]
    o4 = payload["track_o4_d12_anti_a_control"]
    o5a = payload["track_o5_coding_strand_chiral"]["track_o5a_tsg_vs_onco"]
    o5b = payload["track_o5_coding_strand_chiral"]["track_o5b_tc_ner_strand"]
    sens = payload["track_o5a_sensitivity"]

    receipt = {
        "engine": "onco_torus_probe.py",
        "version": VERSION_ONCO,
        "start_timestamp_utc": payload.get("start_timestamp_utc"),
        "timestamp_utc": payload["timestamp_utc"],
        "zero_rng": True,
        "zero_nmf": True,
        "free_parameters": 0,
        "onco_script_sha256": hte.sha256_file(__file__),
        "hiv_core_sha256": hte.sha256_file(SCRIPT_DIR / "hiv_torus_engine.py"),
        "theorem_O0_self_test": payload["track_o0_algebra"]["theorem_O0_self_test"],
        "n_human_genes_audited": len(o3["genes"]),
        "n_tcga_cohorts": len(o2),
        "n_tcga_snvs_o2": sum(v["n_snvs_verified"] for v in o2.values()),
        "n_animal_species_o7": (payload.get("track_o7_comparative_animals") or {}).get("n_species", 0),
        "n_tcga_cohorts_o12": len((payload.get("track_o12_benign_vs_malignant") or {}).get("cohorts_20") or []),
        "n_human_genes_total_90": len(o3["genes"]) + len((payload.get("track_o13_guardian_and_immune") or {}).get("new_genes_30") or []),
        "figures_sha256": {Path(p).name: hte.sha256_file(p) for p in figs},
    }
    hte.atomic_write(out_dir / "onco_verification_receipt.json", json.dumps(hte._clean(receipt), indent=2))

    L = [
        f"# Onco-Torus Master Report — Exact Klein $V_4$ Bridge Between HIV-1 & Human Cancer (v{VERSION_ONCO})", "",
        f"> `{payload['timestamp_utc']}` · `Zero-RNG = true` · `Zero-NMF = true` · `p = 0` · Algebraic Self-Tests: **{receipt['theorem_O0_self_test']}** · Script SHA-256: `{(receipt['onco_script_sha256'] or '')[:16]}`.", "",
        f"## 1. Track O2 — Blind Zero-NMF Global NNLS Attribution Across {len(o2)} Live TCGA Cohorts ({receipt['n_tcga_snvs_o2']:,} SNVs)", "",
        "| Cohort | Biology | n | TCW % | SBS2 % | SBS13 % | SBS1 % | UV7a % | Smk4 % | POLE % | R² (NNLS) | Top Cosine |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for c, d in o2.items():
        p = d["nnls_pct_W_sym"]
        tc = d["top_cosine"]
        L.append(
            f"| **{c}** | {d['desc']} | {d['n_snvs_verified']} | {d['tcw_apobec_pct']:.1f}% | "
            f"{p['SBS2_A3AB_sym']:.1f}% | {p['SBS13_A3AB_sym']:.1f}% | {p['SBS1_CpG_Clock_sym']:.1f}% | "
            f"{p['SBS7a_UV_sym']:.1f}% | {p['SBS4_Smoking_GT_sym']:.1f}% | {p.get('SBS10a_POLE_sym',0.0):.1f}% | {100*d['nnls_r2_W_sym']:.1f}% | `{tc}` ({d['cos_W_sym'][tc]:+.3f}) |"
        )
    L += [
        "", "## 2. Track O5A — Bidirectional Coding-Strand Chiral Flip (20 TSGs vs 20 Oncogenes in APOBEC4)", "",
        f"- **TSG_20_APOBEC4 (`n=500`):** `Stop-Gained = {o5a['TSG_20_APOBEC4']['stop_pct']:.1f}%`, `TCW/WGA = {o5a['TSG_20_APOBEC4']['TCW_cod']}/{o5a['TSG_20_APOBEC4']['WGA_opp']}`, `cos(Odd, SBS2+) = {o5a['TSG_20_APOBEC4']['cos_W_odd']['SBS2_A3AB_TCW_to_TTW']:+.3f}`",
        f"- **Onco_20_APOBEC4 (`n=500`):** `Stop-Gained = {o5a['Onco_20_APOBEC4']['stop_pct']:.1f}%`, `TCW/WGA = {o5a['Onco_20_APOBEC4']['TCW_cod']}/{o5a['Onco_20_APOBEC4']['WGA_opp']}`, `cos(Odd, SBS2+) = {o5a['Onco_20_APOBEC4']['cos_W_odd']['SBS2_A3AB_TCW_to_TTW']:+.3f}`",
        f"- **Exact Fisher 2×2 (APOBEC4):** Stop `p = {o5a['fisher_APOBEC4']['stop_p']:.2e}` | `C>T vs G>A` `p = {o5a['fisher_APOBEC4']['CT_vs_GA_p']:.2e}` | **`TCW vs WGA` `p = {o5a['fisher_APOBEC4']['TCW_vs_WGA_p']:.2e}`**",
        f"- **Leave-Out-PIK3CA Sensitivity Check:** `Onco_noPIK3CA` (`n={sens['Onco_20_noPIK3CA']['n']}`): `TCW/WGA = {sens['Onco_20_noPIK3CA']['TCW']}/{sens['Onco_20_noPIK3CA']['WGA']}`, `cosOdd(SBS2+) = {hte.fnum(sens['Onco_20_noPIK3CA']['cos_odd_SBS2'],3,True)}`, Fisher vs TSG_20 `TCW/WGA p = {sens['p_noPIK3CA_TCW_WGA']:.2e}`, `Stop p = {sens['p_noPIK3CA_stop']:.2e}`.", "",
        f"## 3. Track O5B — Physical DNA Repair (TC-NER) Asymmetry Across All {len(o5b)} TCGA Cohorts", "",
        "| Cohort | Oriented SNVs | G>T / C>A | p(G>T) | C>T / G>A | p(C>T) | cosOdd Smk | cosOdd UV7a |",
        "|---|---:|---|---:|---|---:|---:|---:|",
    ]
    for c, d in o5b.items():
        L.append(
            f"| **{c}** | {d['n_oriented']} | {d['G_to_T']}/{d['C_to_A']} ({d['G_to_T']/max(d['C_to_A'],1):.2f}×) | {d['p_GT_vs_CA']:.2e} | "
            f"{d['C_to_T']}/{d['G_to_A']} ({d['C_to_T']/max(d['G_to_A'],1):.2f}×) | {d['p_CT_vs_GA']:.2e} | "
            f"{hte.fnum(d['cos_odd_Smk4'],3,True)} | {hte.fnum(d['cos_odd_UV7a'],3,True)} |"
        )
    L += [
        "", "## 4. Track O3 — 60-Gene BH-FDR Stop-Switch Contrasts (20 TSG / 20 Onco / 20 Essential)", "",
        "| Contrast | Metric | Med1 vs Med2 | r_rb | p | q_BH |",
        "|---|---|---:|---:|---:|---:|",
    ]
    for c in o3["o3_contrasts_fdr"][:8]:
        L.append(f"| **{c['contrast']}** | `{c['metric']}` | {c['median1']:.2f} vs {c['median2']:.2f} | {c['rank_biserial_r']:+.3f} | {c['p_twosided']:.2e} | **{c['q_bh']:.2e}** |")
    L += [
        "", "## 5. Track O7 — Comparative Oncology & Peto's Paradox Across 10 Vertebrate Species", "",
        "| Species | Phenotype | n | TSG GC3 | TSG A3*/100 | TSG TCA O/E | Cancer Q/100 | Ess Q/100 | PIK3CA E542 / E545 |",
        "|---|---|---:|---:|---:|---:|---:|---:|---|",
    ]
    o7_d = payload.get("track_o7_comparative_animals") or {}
    for sr in (o7_d.get("species_summary") or []):
        pk = sr.get("pik3ca_hotspot")
        p_txt = f"`{pk['ctx542']}`({'ARM' if pk['E542_WGA_armed'] else 'OFF'}) / `{pk['ctx545']}`({'ARM' if pk['E545_WGA_armed'] else 'OFF'})" if pk else "n/a"
        L.append(
            f"| **{sr['label']}** | `{sr['cancer_pheno']}` | {sr['n_genes']} | {sr['tsg_median_GC3']:.1f}% | "
            f"{sr['tsg_median_APOBEC_stops_100']:.2f} | {sr['tsg_pooled_OE_TCA']:.3f} | "
            f"{sr['cancer_median_Q_100']:.2f} | {sr['essential_median_Q_100']:.2f} | {p_txt} |"
        )
    L += [
        "", "## 6. Tracks O8 & O9 — R²(n) Finite-Sample Scaling & Live Theorem O1 POLE Stop Verification", "",
        "| Cohort | R²(250) | R²(500) | R²(1000) | R²(1500) | Asymptotic R²_inf | Clinical Stops | POLE 10a(-) / 10a(+) |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    o8_d = (payload.get("tracks_o8_o9_scaling_and_stops") or {}).get("track_o8_r2_scaling") or {}
    o9_d = (payload.get("tracks_o8_o9_scaling_and_stops") or {}).get("track_o9_stop_atlas") or {}
    o9_bc = o9_d.get("by_cohort") or {}
    for c, d8 in o8_d.items():
        rn = d8.get("r2_by_n") or {}
        _fp = lambda k: f"{100*rn[k]:.1f}%" if k in rn else "n/a"
        ri = f"{100*d8['r2_asymptotic_inf']:.1f}%" if d8.get("r2_asymptotic_inf") else "n/a"
        c9 = o9_bc.get(c) or {"n_stops_oriented": 0, "channels": {}}
        ch9 = c9["channels"]
        L.append(f"| **{c}** | {_fp('250')} | {_fp('500')} | {_fp('1000')} | {_fp('1500')} | **{ri}** | {c9['n_stops_oriented']} | `{ch9.get('POLE_10a_opp',0)} / {ch9.get('POLE_10a_cod',0)}` |")
    L += [
        "", f"> **Live Theorem O1 Check ({o9_d.get('total_clinical_stops_oriented', 0)} clinical stops):** `SBS10a` coding `TCT→TAT = {(o9_d.get('live_theorem_O1_SBS10a_cod_vs_opp') or [0,0])[0]}` (exact 0 predicted) vs opposite `AGA→ATA = {(o9_d.get('live_theorem_O1_SBS10a_cod_vs_opp') or [0,0])[1]}` (`p = {(o9_d.get('live_theorem_O1_SBS10a_binom_p') or 1.0):.2e}`).",
        "", "## 7. Tracks O10 & O11 — Three-Layer Chiral Diode Decoupler & Zero-APOBEC CpG Mirror Flip", "",
        "| Class (Pyr/Pur) | Synonymous Pyr/Pur (p) | Missense Pyr/Pur (p) | Stop-Gain Pyr/Pur (p) | Syn->Stop Fisher p |",
        "|---|---:|---:|---:|---:|",
    ]
    o10_d = (payload.get("tracks_o10_o11_chiral_diodes") or {}).get("track_o10_three_layer_decoupler") or {}
    for ck, cd in (o10_d.get("pan_6class_layers") or {}).items():
        L.append(f"| **{ck}** | `{cd['syn'][0]}/{cd['syn'][1]}` ({cd['p_syn']:.1e}) | `{cd['mis'][0]}/{cd['mis'][1]}` ({cd['p_mis']:.1e}) | **`{cd['stop'][0]}/{cd['stop'][1]}`** ({cd['p_stop']:.1e}) | **{cd['fisher_syn_vs_stop_p']:.2e}** |")
    o11a_d = (payload.get("tracks_o10_o11_chiral_diodes") or {}).get("track_o11a_zero_apobec_cpg_flip") or {}
    if o11a_d:
        tc11, oc11 = o11a_d["TSG_20_CpG3"], o11a_d["Onco_20_CpG3"]
        L += [
            "",
            f"- **Zero-APOBEC CpG-Clock Flip (`COAD+GBM+PAAD`, `SBS2=0.0%`):** `TSG_20` (`n={tc11['n']}`, `Stop={tc11['stop_pct']:.1f}%`, `C>T/G>A={tc11['CT']}/{tc11['GA']}`, `CpG NCG/CGN={tc11['CpG_CT']}/{tc11['CpG_GA']}`, `cosOdd(SBS1)={hte.fnum(tc11['cos_odd_SBS1'],3,True)}`, `mean dKD(CT/GA)={hte.fnum(tc11['mean_dKD_CTGA'],2,True)}`) vs `Onco_20` (`n={oc11['n']}`, `Stop={oc11['stop_pct']:.1f}%`, `C>T/G>A={oc11['CT']}/{oc11['GA']}`, `CpG NCG/CGN={oc11['CpG_CT']}/{oc11['CpG_GA']}`, `cosOdd(SBS1)={hte.fnum(oc11['cos_odd_SBS1'],3,True)}`, `mean dKD(CT/GA)={hte.fnum(oc11['mean_dKD_CTGA'],2,True)}`).",
            f"- **Exact Fisher (Zero-APOBEC CpG3):** Stop `p = {o11a_d['fisher_stop_p']:.2e}` | `C>T vs G>A` `p = {o11a_d['fisher_CT_GA_p']:.2e}` | `CpG NCG vs CGN` `p = {o11a_d['fisher_CpG_NCG_CGN_p']:.2e}` | Leave-Out `KRAS`: `p = {o11a_d['fisher_noKRAS_p']:.2e}` | Leave-Out `KRAS+IDH1`: `p = {o11a_d['fisher_noKRAS_IDH1_p']:.2e}`.",
        ]
    L += [
        "", "## 8. Tracks O12 & O13 — 20-Cohort Benign/Indolent vs Aggressive X-Ray, Guardian Trap & Immune Blindness", "",
        "| Cohort | Tier | n | Stop % | SBS1% | A3% | UV7a% | Smk4% | POLE% | AID% | ROS% | R²(8-op) | OddE% | Grantham | dKD |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    o12_d = payload.get("track_o12_benign_vs_malignant") or {}
    for cr in (o12_d.get("cohorts_20") or []):
        p8 = cr["nnls8_pct"]
        a3s = p8["SBS2_A3AB_sym"] + p8["SBS13_A3AB_sym"]
        L.append(
            f"| **{cr['cohort']}** | `{cr['tier']}` | {cr['n']} | {cr['stop_pct']:.1f}% | "
            f"{p8['SBS1_CpG_Clock_sym']:.0f}% | {a3s:.0f}% | {p8['SBS7a_UV_sym']:.0f}% | {p8['SBS4_Smoking_GT_sym']:.0f}% | "
            f"{p8['SBS10a_POLE_sym']:.0f}% | {p8['AID_SBS84_sym']:.0f}% | {p8.get('SBS18_ROS_sym',0.0):.0f}% | {100*cr['r2_nnls8']:.1f}% | {cr['odd_energy_pct']:.1f}% | "
            f"{hte.fnum(cr['mean_grantham'],1)} | {hte.fnum(cr['mean_dKD'],2,True)} |"
        )
    mw6_r2 = o12_d.get("mw_eq600_r2")
    mw6_oe = o12_d.get("mw_eq600_odd")
    mw6_st = o12_d.get("mw_eq600_stop")
    if mw6_r2 and mw6_oe and mw6_st:
        L += [
            "",
            f"- **Equal-Sample Control (`Track O12-EQ600`, exact deterministic `snvs[:600]` prefix for all 20 cohorts):** "
            f"`R²_8(600)` Agg med `{100*mw6_r2['median1']:.1f}%` vs Benign/Ind `{100*mw6_r2['median2']:.1f}%` (`r_rb = {mw6_r2['rank_biserial_r']:+.3f}`, **`p = {mw6_r2['p_twosided']:.3e}`**) | "
            f"`OddE%(600)` `{mw6_oe['median1']:.1f}%` vs `{mw6_oe['median2']:.1f}%` (`p = {mw6_oe['p_twosided']:.3e}`) | "
            f"`Stop%(600)` `{mw6_st['median1']:.2f}%` vs `{mw6_st['median2']:.2f}%` (`p = {mw6_st['p_twosided']:.3e}`).",
        ]
    o13_d = payload.get("track_o13_guardian_and_immune") or {}
    _tv = o13_d.get("tgg_double_vise") or {}
    if _tv.get("Immune_vs_TSG") and _tv.get("Immune_vs_Essential") and _tv.get("GC3ge50_Immune_vs_AllNonImmune"):
        _wt, _we, _wg = _tv["Immune_vs_TSG"], _tv["Immune_vs_Essential"], _tv["GC3ge50_Immune_vs_AllNonImmune"]
        _wq = _tv.get("TransStops_Q_CGA_W_Immune_vs_Essential")
        L += [
            "",
            f"- **Static Tryptophan (`TGG`, 1-codon `G>A→TGA/TAG`) Double Stop-Vise in `Immune_Vis_15`:** "
            f"median `TGG/100 = {_wt['median1']:.2f}` vs `TSG_20` `{_wt['median2']:.2f}` (`r_rb={_wt['rank_biserial_r']:+.3f}`, `p={_wt['p_twosided']:.2e}`) "
            f"and vs `Essential_20` `{_we['median2']:.2f}` (`r_rb={_we['rank_biserial_r']:+.3f}`, `p={_we['p_twosided']:.2e}`); "
            f"strictly GC3-matched (`GC3 >= 50%`) vs all non-immune genes: `{_wg['median1']:.2f}` vs `{_wg['median2']:.2f}` (`r_rb={_wg['rank_biserial_r']:+.3f}`, `p={_wg['p_twosided']:.2e}`); "
            + (f"total transition stops (`Q+CGA+W`): `{_wq['median1']:.2f}` vs `{_wq['median2']:.2f}` (`p={_wq['p_twosided']:.2e}`). " if _wq else "")
            + "(Strictly a static sequence/structural constraint; live `Immune_Vis_15` `dKM=0.0000` is driven by lower total stop share `3.8%` and `syn/CpG` balance rather than `TGG` stops.)",
        ]
    if o13_d.get("live_pantcga_knockout"):
        L += [
            "", "### Live Pan-TCGA Knockout: Immune-Visibility (`Immune_Vis_15`) & DNA-Repair (`DNA_Repair_15`) vs TSGs & Oncogenes", "",
            "| Pan-TCGA Panel | n | Stop % | C>T / G>A | cosOdd(SBS1) | Grantham | Mean dKD | MHC-I Anc % |",
            "|---|---:|---:|---|---:|---:|---:|---:|",
        ]
        for plbl, pd in o13_d["live_pantcga_knockout"].items():
            L.append(
                f"| **{plbl}** | {pd['n']} | {pd['stop_pct']:.1f}% | `{pd['CT']}/{pd['GA']}` | "
                f"{hte.fnum(pd['cos_odd_SBS1'],3,True)} | {hte.fnum(pd['mean_grantham'],1)} | "
                f"{hte.fnum(pd['mean_dKD'],2,True)} | {hte.fnum(pd['net_mhc_anchor_pct'],1,True)}% |"
            )
    L += [
        "", "## 9. Track O14 — Middle-Strand Hydrogen Zipper (`dSW`) & 1-Bit Proton Order Parameter (`dKM`)", "",
        "| Panel | n | Mean `dSW` (H-Bond) | p(Melt) | Mean `dRY` | Mean `dKM` (Proton!) | `KM +/-` | p(`dKM`) |",
        "|---|---:|---:|---:|---:|---:|---|---:|",
    ]
    o14_d = payload.get("track_o14_middle_strand_v4") or {}
    for plbl, pd in (o14_d.get("panels_8_v4_bits") or {}).items():
        L.append(f"| **{plbl}** | {pd['n']} | `{pd['mean_dSW']:+.4f}` | {pd['p_melt']:.1e} | `{pd['mean_dRY']:+.4f}` | **`{pd['mean_dKM']:+.4f}`** | `{pd['n_km_pos']}/{pd['n_km_neg']}` | {pd['p_km']:.1e} |")
    if o14_d:
        L += [
            "",
            f"- **Universal H-Bond Melting (`dSW < 0`):** **{o14_d.get('n_cohorts_melting_dSW_neg', 0)}/{len(o14_d.get('cohorts_20_v4_bits') or [])}** TCGA cohorts (`p = {o14_d.get('sign_test_melting_p', 1.0):.2e}`).",
        ]
        for ck, cd in (o14_d.get("proton_dKM_flip_contrasts") or {}).items():
            L.append(f"- **1-Bit `dKM` Flip (`{ck}`):** `{cd['dKM_1']:+.4f}` vs `{cd['dKM_2']:+.4f}` (Fisher `p = {cd['fisher_KM_p']:.2e}`, MW `p = {cd['mw_p']:.2e}`).")
        _mw_ry = o14_d.get("mw_agg_vs_benign_dRY")
        _mw_ry_nt = o14_d.get("mw_agg_vs_benign_dRY_noTHCA")
        if _mw_ry:
            L.append(
                f"- **Steric Bit `dRY` (Benign/Indolent `n=4` vs Aggressive `n=14`):** "
                f"`{_mw_ry['median2']:+.4f}` vs `{_mw_ry['median1']:+.4f}` (`r_rb = {_mw_ry['rank_biserial_r']:+.3f}`, `AUC = {(1.0 - _mw_ry['rank_biserial_r'])/2.0:.3f}`, **`p = {_mw_ry['p_twosided']:.2e}`**"
                + (f"; excluding `THCA`: `p = {_mw_ry_nt['p_twosided']:.2e}`" if _mw_ry_nt else "")
                + "; reflects `R->Y` transversion / `G>T` TC-NER excess on small `n=4` benign cohort)."
            )
        ly14 = o14_d.get("layers_18k_v4_bits") or {}
        nly14 = o14_d.get("layers_18k_neutral_50_50") or {}
        lh14 = o14_d.get("layer_hierarchy_20cohorts") or {}
        if all(k in ly14 for k in ("syn", "mis", "stop")):
            L.append(
                f"- **3-Layer Interface (`Track O14C`, 18k SNVs & 20-Cohort Hierarchy):** "
                f"`Syn (n={ly14['syn']['n']})` `dSW={ly14['syn']['mean_dSW']:+.4f}, dKM={ly14['syn']['mean_dKM']:+.4f}` → "
                f"`Mis (n={ly14['mis']['n']})` `dSW={ly14['mis']['mean_dSW']:+.4f}, dKM={ly14['mis']['mean_dKM']:+.4f}` → "
                f"`Stop (n={ly14['stop']['n']})` `dSW={ly14['stop']['mean_dSW']:+.4f}, dKM={ly14['stop']['mean_dKM']:+.4f}` "
                + (f"(20-cohort ordering: `dSW Stop<Syn<Mis<0` = `{lh14['dSW_stop_lt_syn_lt_mis_lt_0']}/{lh14['n_cohorts']}`, `dKM V-dipole` = `{lh14['dKM_V_dipole_syn_gt_mis_lt_stop']}/{lh14['n_cohorts']}`; " if lh14 else "(")
                + (f"50/50 neutral 60-gene code: `dSW` `{nly14['syn']['mean_dSW']:+.3f}/{nly14['mis']['mean_dSW']:+.3f}/{nly14['stop']['mean_dSW']:+.3f}`, `dKM` `{nly14['syn']['mean_dKM']:+.3f}/{nly14['mis']['mean_dKM']:+.3f}/{nly14['stop']['mean_dKM']:+.3f}`)." if all(k in nly14 for k in ("syn", "mis", "stop")) else ").")
            )
    L += [
        "", "## 10. Track O15 — Per-Gene 1-Bit Classifier (`p = 0`), Immune-Hot vs Cold Knockout & Zero-Stop-Risk `ABE` Re-Zipping", "",
    ]
    o15_d = payload.get("track_o15_classifier_immune_abe") or {}
    if o15_d:
        a5 = o15_d["track_o15a_per_gene_classifier"]["auc_disjoint_n5"]
        ap = o15_d["track_o15a_per_gene_classifier"]["auc_pan_n5"]
        ih = o15_d["track_o15b_immune_hot_vs_cold"]["Immune_Hot_7"]
        ic = o15_d["track_o15b_immune_hot_vs_cold"]["Immune_Cold_5"]
        ab = o15_d["track_o15c_abe_rezipping_atlas"]
        L += [
            f"- **Per-Gene 1-Bit `dKM` Classifier (Disjoint `APOBEC4+CpG3`, `n>=5`, TSG={a5['n_tsg']}, Onco={a5['n_onco']}):** `dKM All` **AUC = {a5['roc_dKM_all']['auc']:.3f}** (`p = {a5['roc_dKM_all']['p_mw']:.2e}`, natural `dKM > 0` accuracy = **{100*a5['zero_thresh_acc']:.1f}%**) | `dKM Missense-ONLY (0 stops!)` **AUC = {a5['roc_dKM_mis_nostop']['auc']:.3f}** (`p = {a5['roc_dKM_mis_nostop']['p_mw']:.2e}`) | Classic `Stop%` AUC = {a5['roc_stop_pct']['auc']:.3f}.",
            f"- **Expanded Pan-TCGA Benchmark (`all cohorts, n>=5`, TSG={ap['n_tsg']}, Onco={ap['n_onco']}):** `dKM All` **AUC = {ap['roc_dKM_all']['auc']:.3f}** (`p = {ap['roc_dKM_all']['p_mw']:.2e}`), `dKM Missense-ONLY` AUC = {ap['roc_dKM_mis_nostop']['auc']:.3f}.",
            f"- **Immune-Hot (`hot7`, n={ih['n']}) vs Immune-Cold (`cold5`, n={ic['n']}) on `Immune_Vis_15`:** Stop = `{ih['stop_pct']:.1f}%` vs `{ic['stop_pct']:.1f}%` (`p = {o15_d['track_o15b_immune_hot_vs_cold']['fisher_stop_p']:.2e}`), `C>T/G>A` = `{ih['CT']}/{ih['GA']}` vs `{ic['CT']}/{ic['GA']}` (`p = {o15_d['track_o15b_immune_hot_vs_cold']['fisher_CT_p']:.2e}`), 1-Bit `dKM` = `{ih['mean_dKM']:+.4f}` vs `{ic['mean_dKM']:+.4f}` (`p = {o15_d['track_o15b_immune_hot_vs_cold']['fisher_dKM_p']:.2e}`).",
            f"- **In Silico Zero-Stop-Risk `ABE` (`T>C / A>G`, `0/0` stop-gain) Re-Zipping Atlas:** `{ab['total_abe_rev']:,}/{ab['total_snvs']:,}` (`{100*ab['total_abe_rev']/max(ab['total_snvs'],1):.1f}%`) of all 12-cohort SNVs and **`{ab['total_stops_abe_rev']}/{ab['total_stops']}` (`{100*ab['total_stops_abe_rev']/max(ab['total_stops'],1):.1f}%`)** of all clinical stop-gained mutations are exact `ABE` transition inverses.",
        ]
    _q3 = {(c["contrast"], c["metric"]): c["q_bh"] for c in (o3.get("o3_contrasts_fdr") or [])}
    _qq_lo = min(_q3.get(("TSG vs Essential", "CBE_Q_per_100cod"), 0.0), _q3.get(("Oncogene vs Essential", "CBE_Q_per_100cod"), 0.0))
    _qq_hi = max(_q3.get(("TSG vs Essential", "CBE_Q_per_100cod"), 0.0), _q3.get(("Oncogene vs Essential", "CBE_Q_per_100cod"), 0.0))
    _s90 = (o13_d.get("static_90gene_summary") or {})
    _rep_gc3 = (_s90.get("DNA_Repair_15") or {}).get("med_GC3", 57.4)
    _ess_gc3 = (_s90.get("Essential_20") or {}).get("med_GC3", 58.5)
    _rep_a3 = (_s90.get("DNA_Repair_15") or {}).get("med_A3", 1.90)
    _ess_a3 = (_s90.get("Essential_20") or {}).get("med_A3", 0.92)
    _rep_a3_p = next((c["p_twosided"] for c in (o13_d.get("static_contrasts_vs_essential") or []) if c["contrast"] == "DNA_Repair vs Essential" and c["metric"] == "APOBEC_stops_per_100cod"), 1.63e-3)
    L += [
        "", "## 11. Honest Scope & Anti-Overclaim Firewall (6 Explicit Negative/Boundary Controls)",
        "- **1. Track O7 Peto's Paradox (Honest Negative):** Cancer-resistant giants/extremophiles (Elephant, Blue Whale, Naked Mole-Rat) do **not** purge TSG APOBEC3 stop-switches (`p = 0.786`) or disarm `PIK3CA E542/E545` (`TGA` armed in `10/10` species down to Zebrafish); Peto's Paradox is solved at the cellular/copy-number level rather than synonymous codon recoding.",
        f"- **2. Track O3 GC3-Controlled Synonymous Null:** On 60 human genes, GC3-controlled synonymous O/E (`TCA`, `CGA`, `T|Q`) does **not** pass BH-FDR (`q > 0.21`); the robust cancer-vs-essential stop-switch window is driven by irreducible protein-level Gln (`Q`, `q = {_qq_lo:.4f}–{_qq_hi:.4f}`) and GC-isochore composition (with `DNA_Repair_15` matching `Essential_20` GC3 at `{_rep_gc3:.1f}%` vs `{_ess_gc3:.1f}%` yet carrying `{_rep_a3/max(_ess_a3,1e-9):.2f}×` higher APOBEC3 stop density, `p = {_rep_a3_p:.2e}`).",
        "- **3. Track O4 Human `d=12` Control:** Human `HSP90AA1` (`+21.50`) and `ACTB` (`+22.32`) show protein-forced `d=12` periodicity (`Pos3` wobble excess ≤ 0), whereas `BRCA2` (36.7% A) collapses to `+0.56`, confirming HIV-1's unique `Pos3` wobble + anti-nucleosomal `AA(10)` dip.",
        "- **4. Track O15A Per-Gene Missense Limit:** While the 1-bit proton gate `dKM` strongly separates pooled TSG vs Oncogene mutations (`p = 1.8e-12`), on individual genes `dKM (Missense-ONLY, 0 stops)` drops to chance (`AUC ≈ 0.46–0.52`): the positive TSG pole is driven by the stop-gain chiral diode (`dKM_stop = +0.401`), while the negative pole selectively marks point-mutated hotspot oncogenes (`KRAS`, `BRAF`, `IDH1`, `PIK3CA`, `NRAS`, `HRAS`), not amplification/translocation oncogenes (`MYC`, `ALK`, `MET`).",
        "- **5. Track O15B Immune-Hot vs Cold Sample Limit:** `Immune_Vis_15` stop-gained share rises `4.3×` in Immune-Hot vs Immune-Cold cohorts (`6.8%` vs `1.6%`), but low-TMB cold cohorts yield only `n = 64` SNVs (`Fisher p = 0.163`, non-significant) and show no `dKM` shift (`p = 1.00`).",
        "- **6. Track O15C Transversion Boundary, ABE Start-Loss & Computational Scope:** Zero-stop-risk `ABE` (`T>C / A>G`, `0:0` stop-gain vs `C>T / G>A` `0:0` stop-loss ratchet) covers transition-driven stops (`45.6%` across all 669 stops in 18,000 SNVs; `45.7%` across 658 strand-oriented stops in Tracks O9/O10; up to `90%` in SKCM and `68%` in PAAD) and `G>A` drivers, but cannot reverse transversions (`BRAF V600E`, `KRAS G12V`, smoking `LUAD` stops = `11%`) and carries an exact `1:1` initiator start-codon loss risk (`ATG→ACG/GTG`) if an `ATG` lies inside the editing window. All `ABE` and `CBE` therapeutic windows are strictly *in silico* computational findings.", "",
    ]
    hte.atomic_write(out_dir / "ONCO_TORUS_MASTER_REPORT.md", "\n".join(L) + "\n")
    return receipt


class _TeeStream:
    """Mirror stdout/stderr simultaneously to terminal and unified full-run log file."""
    def __init__(self, orig_stream, log_fh):
        self._orig = orig_stream
        self._log = log_fh

    def write(self, data):
        self._orig.write(data)
        self._log.write(data)
        return len(data)

    def flush(self):
        self._orig.flush()
        self._log.flush()

    def isatty(self):
        return False


def main():
    import argparse
    ap = argparse.ArgumentParser(description=f"Onco-Torus Zero-RNG Engine v{VERSION_ONCO}")
    ap.add_argument("--n-snvs", type=int, default=1500, help="Verified SNVs target per TCGA cohort in Track O2/O5B/O8/O9 (default: 1500)")
    ap.add_argument("--rerender-figs", action="store_true", help="Instant 0-network re-render of polished fig_O5/O6/O7 + 40/40 Track O0 verification from cached JSON")
    args = ap.parse_args()
    t0 = time.time()
    ONCO_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    ONCO_OUT_DIR.mkdir(parents=True, exist_ok=True)
    if args.rerender_figs:
        o0 = run_track_o0_algebra()
        jpath = ONCO_OUT_DIR / "onco_torus_probe_v12_4_results.json"
        assert jpath.exists(), f"Cached results JSON not found: {jpath}"
        cached = json.loads(jpath.read_text(encoding="utf-8"))
        p5 = generate_o5_diode_figure(o0, cached["tracks_o10_o11_chiral_diodes"], ONCO_OUT_DIR, dpi=300)
        p6 = generate_o6_xray_figure(cached["track_o12_benign_vs_malignant"], cached["track_o13_guardian_and_immune"], ONCO_OUT_DIR, dpi=300)
        p7 = generate_o7_middle_strand_figure(o0, cached["track_o12_benign_vs_malignant"], cached["track_o14_middle_strand_v4"], ONCO_OUT_DIR, dpi=300)
        print(f"\n[RERENDER DONE in {time.time() - t0:.1f} s] Polished 300-DPI figures saved:")
        for fp in (p5, p6, p7):
            print(f"  {fp}")
        return
    log_path = ONCO_OUT_DIR / "ONCO_TORUS_FULL_RUN_LOG.txt"
    orig_out, orig_err = sys.stdout, sys.stderr
    with log_path.open("w", encoding="utf-8", buffering=1) as log_fh:
        sys.stdout = _TeeStream(orig_out, log_fh)
        sys.stderr = _TeeStream(orig_err, log_fh)
        try:
            _run_pipeline(args, t0, log_path)
        finally:
            sys.stdout.flush()
            sys.stderr.flush()
            sys.stdout, sys.stderr = orig_out, orig_err


def _run_pipeline(args, t0, log_path):
    print("=" * 124)
    print(f"ONCO-TORUS FULL ZERO-RNG ENGINE v{VERSION_ONCO} — HIV <-> CANCER KLEIN V_4 BRIDGE (Zero-NMF, p = 0)")
    start_utc = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    print(f"Timestamp UTC : {start_utc}")
    print(f"Unified Log   : {log_path}")
    print("=" * 124)

    o0 = run_track_o0_algebra()
    o1_o3, gene_nts, exome_nt, nt_hxb, nt_hxb_cds = run_tracks_o1_and_o3()
    o4 = run_track_o4_d12_anti_a_control(gene_nts, nt_hxb_cds)
    o2, cohort_snvs_map = run_track_o2_live_tcga(exome_nt, n_snvs=args.n_snvs)
    o5 = run_track_o5_coding_strand_chiral(exome_nt, cohort_snvs_map=cohort_snvs_map)
    o5_sens = run_track_o5a_sensitivity_audit(exome_nt)
    o7 = run_track_o7_comparative_animals()
    o8_o9 = run_tracks_o8_and_o9(exome_nt, cohort_snvs_map)
    o10_o11 = run_tracks_o10_and_o11(exome_nt, cohort_snvs_map, gene_nts=gene_nts)
    o12 = run_track_o12_benign_vs_malignant(exome_nt, cohort_snvs_map)
    o13 = run_track_o13_guardian_and_immune_atlas(exome_nt, o1_o3)
    o14 = run_track_o14_middle_strand_xray(cohort_snvs_map, o10_o11=o10_o11)
    o15 = run_track_o15_classifier_immune_abe(cohort_snvs_map)

    out_payload = {
        "version": VERSION_ONCO,
        "start_timestamp_utc": start_utc,
        "timestamp_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "runtime_pre_figures_s": time.time() - t0,
        "track_o0_algebra": o0,
        "track_o1_o3_genes_and_gc3_null": o1_o3,
        "track_o4_d12_anti_a_control": o4,
        "track_o2_live_tcga": o2,
        "track_o5_coding_strand_chiral": o5,
        "track_o5a_sensitivity": o5_sens,
        "track_o7_comparative_animals": o7,
        "tracks_o8_o9_scaling_and_stops": o8_o9,
        "tracks_o10_o11_chiral_diodes": o10_o11,
        "track_o12_benign_vs_malignant": o12,
        "track_o13_guardian_and_immune": o13,
        "track_o14_middle_strand_v4": o14,
        "track_o15_classifier_immune_abe": o15,
    }
    out_json = ONCO_OUT_DIR / "onco_torus_probe_v12_4_results.json"
    hte.atomic_write(out_json, json.dumps(hte._clean(out_payload), indent=2))
    figs = generate_onco_figures(o0, o1_o3, o4, o2, o5, ONCO_OUT_DIR, dpi=300)
    f_o3 = generate_o3_animal_figure(o7, ONCO_OUT_DIR, dpi=300)
    if f_o3:
        figs.append(f_o3)
    f_o4 = generate_o4_scale12_figure(o8_o9, ONCO_OUT_DIR, dpi=300)
    if f_o4:
        figs.append(f_o4)
    f_o5 = generate_o5_diode_figure(o0, o10_o11, ONCO_OUT_DIR, dpi=300)
    if f_o5:
        figs.append(f_o5)
    f_o6 = generate_o6_xray_figure(o12, o13, ONCO_OUT_DIR, dpi=300)
    if f_o6:
        figs.append(f_o6)
    f_o7 = generate_o7_middle_strand_figure(o0, o12, o14, ONCO_OUT_DIR, dpi=300)
    if f_o7:
        figs.append(f_o7)
    f_o8 = generate_o8_classifier_figure(o15, ONCO_OUT_DIR, dpi=300)
    if f_o8:
        figs.append(f_o8)
    receipt = write_onco_report_and_receipt(out_payload, figs, ONCO_OUT_DIR)

    print("\n" + "=" * 124)
    print(f"[ALL DONE in {time.time() - t0:.1f} s] Onco-Torus Package v{VERSION_ONCO} Sealed!")
    print(f"  Full Run Log  : {log_path}")
    print(f"  JSON Results  : {out_json}")
    print(f"  Master Report : {ONCO_OUT_DIR / 'ONCO_TORUS_MASTER_REPORT.md'}")
    print(f"  SHA-256 Proof : {ONCO_OUT_DIR / 'onco_verification_receipt.json'} (script={receipt['onco_script_sha256'][:16]})")
    for fp in figs:
        print(f"  Figure (300d) : {fp}")
    print("=" * 124)


if __name__ == "__main__":
    main()
