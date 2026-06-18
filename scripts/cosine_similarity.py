#!/usr/bin/env python3
"""
cosine_similarity.py
--------------------
Calcule la similarité cosinus entre la matrice 96 trinucléotides
du cfDNA DCS et plusieurs signatures COSMIC (SBS4, SBS2, SBS13).

Entrée :
    argv[1]  matrice cfDNA  (TSV 96 lignes × 1 colonne)
    argv[2]  SBS4
    argv[3]  SBS2
    argv[4]  SBS13
    argv[5]  sample_id
    argv[6]  sortie TSV
    argv[7]  sortie PDF
"""
from __future__ import annotations
import sys
import re
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

# ── Arguments ────────────────────────────────────────────────────────────────
cfdna_file  = sys.argv[1]
sbs4_file   = sys.argv[2]
sbs2_file   = sys.argv[3]
sbs13_file  = sys.argv[4]
sample_id   = sys.argv[5]
output_tsv  = sys.argv[6]
output_pdf  = sys.argv[7]

SIGNATURES = {
    "SBS4":  sbs4_file,
    "SBS2":  sbs2_file,
    "SBS13": sbs13_file,
}

# ── Couleurs COSMIC SBS ───────────────────────────────────────────────────────
VARIANT_COLORS = {
    "C>A": "#45BEEE",
    "C>G": "#000000",
    "C>T": "#E42D26",
    "T>A": "#CDC9CA",
    "T>C": "#A2CD61",
    "T>G": "#EDC6C5",
}

def get_variant(ctx: str) -> str:
    m = re.search(r"\[([A-Z]>[A-Z])\]", ctx)
    return m.group(1) if m else "?"

def load_matrix(path: str) -> pd.Series:
    df = pd.read_csv(path, sep="\t", index_col=0)
    if df.shape[0] != 96:
        raise ValueError(f"{path} : attendu 96 lignes, trouvé {df.shape[0]}")
    return df.iloc[:, 0].astype(float)

def normalize(v: pd.Series) -> np.ndarray:
    arr = v.values.astype(float)
    s = arr.sum()
    return arr / s if s > 0 else arr

def cosine_sim(a: np.ndarray, b: np.ndarray) -> float:
    na, nb = np.linalg.norm(a), np.linalg.norm(b)
    if na == 0 or nb == 0:
        return float("nan")
    return float(np.dot(a, b) / (na * nb))

# ── Chargement cfDNA ──────────────────────────────────────────────────────────
print(f"cfDNA  : {cfdna_file}")
cfdna_vec = load_matrix(cfdna_file)
cfdna_norm = normalize(cfdna_vec)

# ── Calcul cosine pour chaque signature ──────────────────────────────────────
results = []
sig_vecs = {}

for sig_name, sig_file in SIGNATURES.items():
    print(f"Signature : {sig_file}")
    sig_vec = load_matrix(sig_file)

    shared = cfdna_vec.index.intersection(sig_vec.index)
    if len(shared) != 96:
        raise ValueError(f"Seulement {len(shared)}/96 contextes partagés pour {sig_name}")

    sig_vec_aligned   = sig_vec.loc[shared]
    cfdna_vec_aligned = cfdna_vec.loc[shared]
    sig_norm          = normalize(sig_vec_aligned)
    cfdna_norm_aligned = normalize(cfdna_vec_aligned)

    cos = cosine_sim(cfdna_norm_aligned, sig_norm)
    print(f"Cosine similarity {sig_name} ({sample_id}) = {cos:.4f}")

    results.append({
        "sample_id":         sample_id,
        "signature":         sig_name,
        "cfdna_mutations":   int(cfdna_vec.sum()),
        "cosine_similarity": round(cos, 4),
    })
    sig_vecs[sig_name] = (sig_vec_aligned, sig_norm, cos)

contexts = list(shared)
colors   = [VARIANT_COLORS.get(get_variant(c), "gray") for c in contexts]
x        = np.arange(len(contexts))

# ── TSV sortie ───────────────────────────────────────────────────────────────
Path(output_tsv).parent.mkdir(parents=True, exist_ok=True)
out_df = pd.DataFrame(results)
out_df.to_csv(output_tsv, sep="\t", index=False)
print(f"[ok] TSV : {output_tsv}")

# ── PDF : une page par signature ─────────────────────────────────────────────
Path(output_pdf).parent.mkdir(parents=True, exist_ok=True)
with PdfPages(output_pdf) as pdf:
    for sig_name, (sig_vec, sig_norm, cos) in sig_vecs.items():
        cfdna_norm_plot = normalize(cfdna_vec.loc[contexts])

        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(14, 7))
        fig.subplots_adjust(hspace=0.55)

        for ax, vec, label, n_mut in [
            (ax1, cfdna_norm_plot, f"cfDNA DCS — {sample_id}", int(cfdna_vec.sum())),
            (ax2, sig_norm,        sig_name,                    int(sig_vec.sum())),
        ]:
            ax.bar(x, vec, color=colors, width=1.0, linewidth=0)
            ax.set_xlim(-0.5, len(contexts) - 0.5)
            ax.set_ylim(0, max(vec.max() * 1.15, 0.01))
            ax.set_xticks([])
            ax.set_ylabel("Fréquence", fontsize=9)
            ax.set_title(f"{label}  ({n_mut} mutations)", fontsize=10, fontweight="bold")
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)

        handles = [plt.Rectangle((0,0),1,1, color=c, label=v)
                   for v, c in VARIANT_COLORS.items()]
        ax1.legend(handles=handles, fontsize=7, ncol=6,
                   loc="upper right", frameon=False)

        color_score = "darkgreen" if cos >= 0.8 else ("darkorange" if cos >= 0.6 else "darkred")
        fig.suptitle(f"{sig_name} — Cosine similarity = {cos:.4f}",
                     fontsize=13, fontweight="bold", color=color_score)

        pdf.savefig(fig, bbox_inches="tight")
        plt.close(fig)

print(f"[ok] PDF : {output_pdf}")