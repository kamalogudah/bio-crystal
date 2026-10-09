"""Writes the invented sequences that generate.sh aligns and converts with
EMBOSS: a random (seeded) protein and DNA sequence each, two variants of
each made by point changes, insertions, and deletions, and the last 30 bases
of the DNA. No record comes from a database.

    python3 -I invent.py OUTPUT_DIR
"""
import random
import sys
from pathlib import Path

rng = random.Random(20261012)


def variant(seq, alphabet, rate):
    out = []
    for c in seq:
        r = rng.random()
        if r < rate:
            out.append(rng.choice(alphabet))
        elif r < rate * 1.4:
            continue
        elif r < rate * 1.8:
            out.append(c + "".join(rng.choice(alphabet) for _ in range(rng.randint(1, 4))))
        else:
            out.append(c)
    return "".join(out)


def fasta(path, records):
    with open(path, "w") as out:
        for name, description, seq in records:
            out.write(f">{name} {description}\n")
            for i in range(0, len(seq), 60):
                out.write(seq[i:i + 60] + "\n")


def main():
    out = Path(sys.argv[1])
    aa = "ACDEFGHIKLMNPQRSTVWY"
    protein = "M" + "".join(rng.choice(aa) for _ in range(119))
    fasta(out / "protein.fa", [("protA", "invented protein", protein)])
    fasta(out / "proteins.fa", [(f"protB{n}", f"variant {n} of protA", variant(protein, aa, 0.15 * n)) for n in (1, 2)])
    dna = "".join(rng.choice("ACGT") for _ in range(150))
    fasta(out / "dna.fa", [("dnaA", "invented DNA", dna)])
    fasta(out / "dnas.fa", [(f"dnaB{n}", f"variant {n} of dnaA", variant(dna, "ACGT", 0.1 * n)) for n in (1, 2)])
    fasta(out / "dna_end.fa", [("dnaEnd", "last 30 bases of dnaA", dna[-30:])])


main()
