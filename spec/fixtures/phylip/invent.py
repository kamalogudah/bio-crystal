"""Writes the invented alignments that generate.sh gives to PHYLIP.

Every sequence is random (seeded) or derived from one by point changes and
gaps, so no record comes from a database. Names are PHYLIP's strict
10-character field, and two of them contain a space.

    python3 -I invent.py OUTPUT_DIR
"""
import random
import sys
from pathlib import Path

rng = random.Random(20261010)
NAMES = ["Alpha", "Beta", "Gamma 1", "Gamma 2", "Delta", "Epsilon", "Zeta", "Eta", "Theta"]


def mutate(seq, alphabet, rate):
    return "".join(rng.choice(alphabet) if rng.random() < rate else c for c in seq)


def tree(root, alphabet, count, rate):
    """Seeded copies of *root* along a ladder, each a mutation of the last."""
    seqs, current = [], root
    for _ in range(count):
        current = mutate(current, alphabet, rate)
        seqs.append(mutate(current, alphabet, rate / 2))
    return seqs


def gaps(seq, count):
    seq = list(seq)
    for _ in range(count):
        start = rng.randrange(1, len(seq) - 4)
        for i in range(start, start + rng.randint(1, 3)):
            seq[i] = "-"
    return "".join(seq)


def groups(seq):
    return " ".join(seq[i:i + 10] for i in range(0, len(seq), 10))


def write(path, rows, interleaved, width):
    length = len(rows[0][1])
    lines = [f"{len(rows):5d}{length:5d}"]
    if interleaved:
        for block in range(0, length, width):
            if block:
                lines.append("")
            for name, seq in rows:
                head = f"{name:<10}" if block == 0 else " " * 10
                lines.append(head + " " + groups(seq[block:block + width]))
    else:
        for name, seq in rows:
            for block in range(0, length, width):
                head = f"{name:<10}" if block == 0 else " " * 10
                lines.append(head + " " + groups(seq[block:block + width]))
    path.write_text("\n".join(lines) + "\n")


def main():
    out = Path(sys.argv[1])
    dna = tree("".join(rng.choice("ACGT") for _ in range(84)), "ACGT", len(NAMES), 0.08)
    dna_rows = [(name, gaps(seq, 1) if i % 3 == 2 else seq) for i, (name, seq) in enumerate(zip(NAMES, dna))]
    write(out / "dna.interleaved.phy", dna_rows, True, 40)
    write(out / "dna.sequential.phy", dna_rows, False, 40)
    protein = tree("".join(rng.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(46)), "ACDEFGHIKLMNPQRSTVWY", 6, 0.1)
    write(out / "protein.phy", [(name, gaps(seq, 1)) for name, seq in zip(NAMES, protein)], True, 50)


main()
