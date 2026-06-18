#!/usr/bin/env python3
"""
Réordonne une matrice SBS96 en ordre COSMIC.
Usage: python reorder_matrice.py input.tsv output.tsv
"""
 
import sys
import csv
 
BASES = ['A', 'C', 'G', 'T']
MUT_TYPES = ['C>A', 'C>G', 'C>T', 'T>A', 'T>C', 'T>G']
 
COSMIC_ORDER = [
    f"{b5}[{mut}]{b3}"
    for mut in MUT_TYPES
    for b5 in BASES
    for b3 in BASES
]
 
def reorder(input_file, output_file):
    with open(input_file) as f:
        reader = csv.DictReader(f, delimiter='\t')
        rows = {row['MutationType']: row for row in reader}
        samples = [c for c in next(iter(rows.values())).keys() if c != 'MutationType']
 
    missing = [k for k in COSMIC_ORDER if k not in rows]
    if missing:
        print(f"Avertissement: {len(missing)} contextes manquants: {missing[:5]}...")
 
    with open(output_file, 'w', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['MutationType'] + samples)
        for mut in COSMIC_ORDER:
            if mut in rows:
                writer.writerow([mut] + [rows[mut][s] for s in samples])
 
    print(f"Matrice réordonnée ({len(COSMIC_ORDER)} contextes x {len(samples)} échantillons)")
    print(f"Sauvegardée : {output_file}")
 
if __name__ == '__main__':
    if len(sys.argv) != 3:
        print("Usage: python reorder_cosmic_sbs96.py input.tsv output.tsv")
        sys.exit(1)
    reorder(sys.argv[1], sys.argv[2])