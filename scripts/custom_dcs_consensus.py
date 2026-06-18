#!/usr/bin/env python3
"""
custom_dcs_consensus.py
-----------------------
Construit un consensus duplex directement depuis le grouped.bam
(fgbio GroupReadsByUmi), sans passer par fgbio CallDuplexConsensusReads.

Différence avec fgbio :
  fgbio CallDuplexConsensusReads applique un modèle de qualité Bayésien
  interne qui masque des positions en N avant FilterConsensusReads.
  Ces positions masquées déclenchent ensuite --max-no-calls et font
  rejeter des familles entières.

  Ce script utilise un vote majoritaire simple (sans masquage interne),
  puis applique exactement les mêmes filtres que FilterConsensusReads.

Paramètres CallDuplexConsensusReads :
  --min-reads 2 1 1  (identique à fgbio)

Filtres FilterConsensusReads (identiques à fgbio) :
  --min-base-quality               30
  --max-base-error-rate            0.1
  --max-read-error-rate            0.025
  --min-mean-base-quality          30
  --max-no-calls                   0.1
  --require-single-strand-agreement true

Sortie TSV : CHR POS REF ALT DEPTH ALT_COUNT VAF FAMILY_ID MEAN_BQ

Entrée :
    argv[1]  grouped.bam (trié + indexé, tag MI présent)
    argv[2]  sample_id
    argv[3]  sortie TSV

Dépendances : pysam, pandas, numpy
"""
from __future__ import annotations

import sys
import re
from collections import defaultdict, Counter
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

# ── CallDuplexConsensusReads ──────────────────────────────────────────────────
MIN_READS_TOTAL = 2    # --min-reads total
MIN_READS_A     = 1    # --min-reads brin A
MIN_READS_B     = 1    # --min-reads brin B

# ── FilterConsensusReads (identique à fgbio) ──────────────────────────────────
MIN_BQ       = 30      # --min-base-quality
MAX_BASE_ERR = 0.10    # --max-base-error-rate
MAX_READ_ERR = 0.025   # --max-read-error-rate
MIN_MEAN_BQ  = 30.0    # --min-mean-base-quality
MAX_NO_CALLS = 0.10    # --max-no-calls
REQUIRE_SSA  = True    # --require-single-strand-agreement

CHROMOSOMES = {f"chr{i}" for i in list(range(1, 23)) + ["X", "Y"]}

# ── Arguments ─────────────────────────────────────────────────────────────────
grouped_bam = sys.argv[1]
sample_id   = sys.argv[2]
output_tsv  = sys.argv[3]

Path(output_tsv).parent.mkdir(parents=True, exist_ok=True)
print(f"[custom_dcs] BAM    : {grouped_bam}")
print(f"[custom_dcs] sample : {sample_id}")


# ── Fonctions ─────────────────────────────────────────────────────────────────

def parse_mi(tag: str):
    m = re.match(r"^(.+)/([AB])$", str(tag))
    return (m.group(1), m.group(2)) if m else (str(tag), None)


def pileup_strand(reads: list) -> dict:
    """
    Empile les bases d'un brin. Filtre BQ < MIN_BQ.
    Retourne {ref_pos: {"bases": [...], "bqs": [...], "ref": str}}
    """
    pile = defaultdict(lambda: {"bases": [], "bqs": [], "ref": None})
    for read in reads:
        if read.is_unmapped:
            continue
        bq  = read.query_qualities
        seq = read.query_sequence
        if seq is None:
            continue
        try:
            pairs = read.get_aligned_pairs(matches_only=True, with_seq=True)
        except Exception:
            continue
        for qp, rp, rb in pairs:
            q = int(bq[qp]) if bq is not None else 0
            if q < MIN_BQ:
                continue
            b = seq[qp].upper()
            if b == "N":
                continue
            pile[rp]["bases"].append(b)
            pile[rp]["bqs"].append(q)
            if pile[rp]["ref"] is None and rb:
                pile[rp]["ref"] = rb.upper()
    return dict(pile)


def build_consensus(pile: dict) -> dict | None:
    """
    Vote majoritaire + filtres FilterConsensusReads.
    Retourne {ref_pos: {"base", "bq", "ref"}} ou None si famille rejetée.
    """
    if not pile:
        return None

    consensus = {}
    for rp, data in pile.items():
        bases, bqs, ref = data["bases"], data["bqs"], data["ref"] or "N"
        if not bases:
            continue
        total    = len(bases)
        ctr      = Counter(bases)
        maj, n   = ctr.most_common(1)[0]
        err_frac = (total - n) / total

        if err_frac > MAX_BASE_ERR:           # --max-base-error-rate → N
            consensus[rp] = {"base": "N", "bq": 0.0, "ref": ref}
        else:
            mean_bq = float(np.mean([bqs[i] for i, b in enumerate(bases) if b == maj]))
            consensus[rp] = {"base": maj, "bq": mean_bq, "ref": ref}

    if not consensus:
        return None

    vals    = list(consensus.values())
    n_pos   = len(vals)
    n_n     = sum(1 for v in vals if v["base"] == "N")
    n_err   = sum(1 for v in vals
                  if v["base"] not in ("N",) and v["ref"] != "N" and v["base"] != v["ref"])
    bq_vals = [v["bq"] for v in vals if v["base"] != "N"]
    mean_bq = float(np.mean(bq_vals)) if bq_vals else 0.0

    if n_n   / n_pos > MAX_NO_CALLS:          # --max-no-calls
        return None
    if n_err / n_pos > MAX_READ_ERR:          # --max-read-error-rate
        return None
    if mean_bq < MIN_MEAN_BQ:                 # --min-mean-base-quality
        return None

    return consensus


# ── Lecture + groupement ───────────────────────────────────────────────────────
print("[custom_dcs] Lecture du BAM ...", flush=True)

bam = pysam.AlignmentFile(grouped_bam, "rb")
families: dict = defaultdict(lambda: defaultdict(lambda: {"A": [], "B": []}))

n_reads = 0
for read in bam.fetch():
    chrom = read.reference_name
    if chrom not in CHROMOSOMES or not read.has_tag("MI"):
        continue
    fam_id, strand = parse_mi(read.get_tag("MI"))
    if strand in ("A", "B"):
        families[chrom][fam_id][strand].append(read)
        n_reads += 1

bam.close()
print(f"[custom_dcs] {n_reads:,} reads — {sum(len(v) for v in families.values()):,} familles")


# ── Appel des variants ────────────────────────────────────────────────────────
print("[custom_dcs] Construction des consensus ...", flush=True)

records = []
stats   = Counter()

for chrom, chrom_fams in families.items():
    for fam_id, strands in chrom_fams.items():

        a_reads = strands["A"]
        b_reads = strands["B"]

        # ── --min-reads 2 1 1 ────────────────────────────────────────────────
        if (len(a_reads) + len(b_reads) < MIN_READS_TOTAL
                or len(a_reads) < MIN_READS_A
                or len(b_reads) < MIN_READS_B):
            stats["filtered_min_reads"] += 1
            continue

        # ── Consensus par brin + FilterConsensusReads ────────────────────────
        a_cons = build_consensus(pileup_strand(a_reads))
        b_cons = build_consensus(pileup_strand(b_reads))

        if a_cons is None:
            stats["filtered_strand_A"] += 1
            continue
        if b_cons is None:
            stats["filtered_strand_B"] += 1
            continue

        # ── --require-single-strand-agreement ────────────────────────────────
        if REQUIRE_SSA:
            shared = set(a_cons) & set(b_cons)
            disc   = [p for p in shared
                      if a_cons[p]["base"] not in ("N",)
                      and b_cons[p]["base"] not in ("N",)
                      and a_cons[p]["base"] != b_cons[p]["base"]]
            if disc:
                stats["filtered_SSA"] += 1
                continue

        stats["families_pass"] += 1

        # ── Variants DCS : positions partagées où A == B != REF ──────────────
        for rp in set(a_cons) & set(b_cons):
            a, b = a_cons[rp], b_cons[rp]
            if a["base"] == "N" or b["base"] == "N":
                continue
            ref = a["ref"] or b["ref"]
            if not ref or ref == "N":
                continue
            if a["base"] != b["base"] or a["base"] == ref:
                continue

            alt = a["base"]

            # comptes bruts depuis le pileup
            a_pile = pileup_strand(a_reads).get(rp, {"bases": []})
            b_pile = pileup_strand(b_reads).get(rp, {"bases": []})
            depth_a     = len(a_pile["bases"])
            depth_b     = len(b_pile["bases"])
            alt_count_a = Counter(a_pile["bases"])[alt]
            alt_count_b = Counter(b_pile["bases"])[alt]
            depth       = depth_a + depth_b
            alt_count   = alt_count_a + alt_count_b

            records.append({
                "CHR":       chrom,
                "POS":       rp + 1,
                "REF":       ref,
                "ALT":       alt,
                "DEPTH":     depth,
                "ALT_COUNT": alt_count,
                "VAF":       round(alt_count / depth, 4) if depth > 0 else 0.0,
                "FAMILY_ID": fam_id,
                "MEAN_BQ":   round((a["bq"] + b["bq"]) / 2, 1),
            })

# ── Résumé ────────────────────────────────────────────────────────────────────
print("\n[custom_dcs] Résumé :")
for k, v in sorted(stats.items()):
    print(f"  {k:40s} : {v:,}")

df = pd.DataFrame(records) if records else pd.DataFrame(
    columns=["CHR","POS","REF","ALT","DEPTH","ALT_COUNT","VAF","FAMILY_ID","MEAN_BQ"])

if not df.empty:
    df = df.sort_values(["CHR", "POS"])

print(f"\n[custom_dcs] Variants DCS : {len(df):,}")
df.to_csv(output_tsv, sep="\t", index=False)
print(f"[custom_dcs] Sortie : {output_tsv}")
