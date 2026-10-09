"""Writes the invented sequences that generate.sh searches with MEME and MAST.

Each of 12 random (seeded) DNA sequences carries a variant of one or two
planted motifs, on either strand, at positions listed in planted.tsv
(one-based, closed, in top-strand coordinates). Each of 8 random proteins
carries a variant of one planted motif. No record comes from a database.

    python3 -I invent.py OUTPUT_DIR
"""
import random
import sys
from pathlib import Path

rng = random.Random(20261011)
MOTIFS = {"m1": "TGACGTCATCGA", "m2": "GGGATTTCCC"}


def revcomp(seq):
    return seq[::-1].translate(str.maketrans("ACGT", "TGCA"))


def variant(motif):
    seq = list(motif)
    if rng.random() < 0.5:
        i = rng.randrange(len(seq))
        seq[i] = rng.choice("ACGT")
    return "".join(seq)


def main():
    out = Path(sys.argv[1])
    records, planted = [], ["sequence\tmotif\tstrand\tstart\tend"]
    for n in range(12):
        seq = list("".join(rng.choice("ACGT") for _ in range(rng.randint(90, 140))))
        names = ["m1"] if n % 3 else ["m1", "m2"]
        used = []
        for name in names:
            site = variant(MOTIFS[name])
            strand = "-" if rng.random() < 0.4 else "+"
            if strand == "-":
                site = revcomp(site)
            while True:
                start = rng.randrange(0, len(seq) - len(site))
                if all(start + len(site) <= a or b <= start for a, b in used):
                    break
            used.append((start, start + len(site)))
            seq[start:start + len(site)] = site
            planted.append(f"seq{n + 1:02d}\t{name}\t{strand}\t{start + 1}\t{start + len(site)}")
        records.append((f"seq{n + 1:02d}", f"invented sequence {n + 1}", "".join(seq)))
    with open(out / "sequences.fa", "w") as fasta:
        for name, description, seq in records:
            fasta.write(f">{name} {description}\n")
            for i in range(0, len(seq), 60):
                fasta.write(seq[i:i + 60] + "\n")
    (out / "planted.tsv").write_text("\n".join(planted) + "\n")
    with open(out / "proteins.fa", "w") as fasta:
        for n in range(8):
            seq = "".join(rng.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(rng.randint(60, 90)))
            start = rng.randrange(0, len(seq) - 10)
            seq = seq[:start] + variant("WKHGCDPMRL") + seq[start + 10:]
            fasta.write(f">prot{n + 1} invented protein {n + 1}\n{seq}\n")


main()
