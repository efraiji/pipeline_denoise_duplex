#!/usr/bin/env python3
"""
Réordonne une matrice SBS96 de l'ordre MutationalPatterns vers l'ordre SigProfiler.
Usage: python reorder_matrice_SBS96.py input.tsv output.tsv
"""

import sys

BASES = ['A', 'C', 'G', 'T']
MUT_TYPES = ['C>A', 'C>G', 'C>T', 'T>A', 'T>C', 'T>G']

SIGPROFILER_ORDER = [
    f"{b5}[{mut}]{b3}"
    for b5 in BASES
    for mut in MUT_TYPES
    for b3 in BASES
]

def reorder(input_file, output_file):
    lines = open(input_file).readlines()

    # Ligne 1 = nom de l'échantillon
    sample = lines[0].strip()

    # Lignes suivantes = MutationType\tvaleur
    rows = {}
    for line in lines[1:]:
        line = line.strip()
        if not line:
            continue
        parts = line.split('\t')
        rows[parts[0]] = parts[1]

    missing = [k for k in SIGPROFILER_ORDER if k not in rows]
    if missing:
        print(f"Avertissement: {len(missing)} contextes manquants: {missing[:5]}...")

    with open(output_file, 'w') as f:
        f.write(f"MutationType\t{sample}\n")
        for mut in SIGPROFILER_ORDER:
            val = rows.get(mut, "0")
            f.write(f"{mut}\t{val}\n")

    print(f"Matrice réordonnée : {len(SIGPROFILER_ORDER)} contextes x 1 échantillon")
    print(f"Sauvegardée : {output_file}")

if __name__ == '__main__':
    if len(sys.argv) != 3:
        print("Usage: python reorder_sigprofiler_sbs96.py input.tsv output.tsv")
        sys.exit(1)
    reorder(sys.argv[1], sys.argv[2])