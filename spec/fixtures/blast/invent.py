"""Writes the invented sequences that generate.sh searches with BLAST+.

Every sequence is random (seeded) or derived from one by point changes,
insertions, deletions, reversal, or translation, so no record comes from a
database. Run with: python3 -I invent.py OUTPUT_DIR
"""
import random
import sys
from pathlib import Path

rng = random.Random(20261008)
AA = "ACDEFGHIKLMNPQRSTVWY"
NT = "ACGT"
CODONS = {
    "A": "GCT", "C": "TGT", "D": "GAT", "E": "GAA", "F": "TTT", "G": "GGT",
    "H": "CAT", "I": "ATT", "K": "AAA", "L": "CTG", "M": "ATG", "N": "AAT",
    "P": "CCG", "Q": "CAG", "R": "CGT", "S": "TCT", "T": "ACC", "V": "GTT",
    "W": "TGG", "Y": "TAT",
}


def rand(alphabet, n):
    return "".join(rng.choice(alphabet) for _ in range(n))


def mutate(seq, alphabet, rate):
    return "".join(rng.choice(alphabet) if rng.random() < rate else c for c in seq)


def revcomp(seq):
    return seq[::-1].translate(str.maketrans("ACGT", "TGCA"))


def back_translate(protein):
    return "".join(CODONS[a] for a in protein)


def fasta(path, records):
    with open(path, "w") as out:
        for name, seq in records:
            out.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                out.write(seq[i:i + 60] + "\n")


out = Path(sys.argv[1])

# Proteins.
kinase = "M" + rand(AA, 299)
motif = rand(AA, 70)
p_kinase = kinase
p_paralog = kinase[:40] + mutate(kinase[40:260], AA, 0.35) + rand(AA, 30)
p_repeat = rand(AA, 30) + motif + rand(AA, 50) + mutate(motif, AA, 0.15) + rand(AA, 40)
p_other = "M" + rand(AA, 179)
q_kinase = mutate(kinase[:120], AA, 0.05) + "GSG" + mutate(kinase[120:200], AA, 0.05) + mutate(kinase[208:], AA, 0.05)
q_orphan = "M" + rand(AA, 89)
q_repeat = rand(AA, 10) + mutate(motif, AA, 0.05) + rand(AA, 10)

fasta(out / "proteins.fa", [
    ("sp|INV001|KIN1_INVNT Invented kinase 1 with a deliberately long description that BLAST must wrap over several lines in its text report OS=Inventia nominata", p_kinase),
    ("sp|INV002|KIN2_INVNT Invented kinase paralog <isoform 2> & variants OS=Inventia nominata", p_paralog),
    ("sp|INV003|REP1_INVNT Invented repeat protein OS=Inventia nominata", p_repeat),
    ("sp|INV004|OTH1_INVNT Invented unrelated protein OS=Inventia nominata", p_other),
])
fasta(out / "protein_queries.fa", [
    ("qkin1 invented kinase variant with an insertion and a deletion", q_kinase),
    ("qorphan1 invented protein without homologs", q_orphan),
    ("qrep1 invented repeat motif", q_repeat),
])

# Nucleotides.
chrom = rand(NT, 1500)
segment_a = rand(NT, 300)
segment_b = rand(NT, 260)
n_chrom = chrom
n_mixed = rand(NT, 100) + segment_a + rand(NT, 120) + revcomp(mutate(segment_b, NT, 0.04)) + rand(NT, 80)
qn_chrom = mutate(chrom[200:500], NT, 0.03) + "ACGTA" + mutate(chrom[500:700], NT, 0.03) + mutate(chrom[712:900], NT, 0.03)
qn_mixed = rand(NT, 20) + mutate(segment_a, NT, 0.02) + rand(NT, 40) + segment_b + rand(NT, 20)
qn_orphan = rand(NT, 240)

fasta(out / "nucleotides.fa", [
    ("chrInv1 invented chromosome fragment", n_chrom),
    ("plsInv2 invented plasmid with a forward and a reverse-complement segment", n_mixed),
])
fasta(out / "nucleotide_queries.fa", [
    ("qchr1 invented read from chrInv1", qn_chrom),
    ("qmix1 invented read matching both strands of plsInv2", qn_mixed),
    ("qorphan2 invented read without homologs", qn_orphan),
])

# Translated: a reverse-strand coding region one base into the read, and a
# forward one in the second frame.
coding = back_translate(q_kinase[10:110])
repeat_coding = back_translate(mutate(motif, AA, 0.05))
fasta(out / "translated_queries.fa", [
    ("qtx1 invented transcript coding kinase on the reverse strand", rand(NT, 31) + revcomp(coding) + rand(NT, 40)),
    ("qtx2 invented transcript coding the repeat motif in frame 2", rand(NT, 1) + repeat_coding + rand(NT, 20)),
])
