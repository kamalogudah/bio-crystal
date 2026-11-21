"""Writes the evolver control files and the invented alignments that
generate.sh analyses with PAML.

The codon alignment is simulated by PAML's evolver in two partitions on one
tree: 90 codons under purifying selection (omega 0.1) and 40 under positive
selection (omega 3), whose branches are scaled by their higher substitution
rate so that both partitions share synonymous distances. A seeded shuffle
interleaves them. No record comes from a database.

    python3 -I invent.py control WORK   # writes slow.dat and fast.dat
    python3 -I invent.py mix WORK       # reads slow.txt and fast.txt
"""
import random
import re
import sys
from pathlib import Path

TREE = "((((alpha:0.12,beta:0.18):0.06,gamma:0.30):0.05,delta:0.22):0.04,epsilon:0.15,zeta:0.25);"
SLOW, FAST = 90, 40
TOTAL = SLOW + FAST
BASES = "TCAG"
AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODE = {a + b + c: AMINO[16 * i + 4 * j + k]
        for i, a in enumerate(BASES) for j, b in enumerate(BASES) for k, c in enumerate(BASES)}


def rate(omega):
    """Relative substitutions per codon: about 0.86 synonymous and 2.14
    nonsynonymous sites per codon under equal codon frequencies."""
    return 0.86 + 2.14 * omega


def scaled(factor):
    return re.sub(r":([0-9.]+)", lambda m: f":{float(m.group(1)) * factor:.4f}", TREE)


def control(path, seed, codons, omega, factor):
    frequencies = [0 if CODE[codon] == "*" else 1 / 61 for codon in CODE]
    rows = [" ".join(f"{x:.8f}" for x in frequencies[i:i + 4]) for i in range(0, 64, 4)]
    path.write_text(f" 0\n {seed}\n6 {codons} 1\n-1\n{scaled(factor)}\n{omega}\n2.5\n" + "\n".join(rows) + "\n")


def read(path):
    lines = [line for line in path.read_text().splitlines() if line.strip()]
    count = int(lines[0].split()[0])
    return {line.split(None, 1)[0]: line.split(None, 1)[1].replace(" ", "") for line in lines[1:1 + count]}


def phylip(path, rows):
    width = len(next(iter(rows.values())))
    path.write_text(f"  {len(rows)}  {width}\n\n" + "".join(f"{name:<10}  {seq}\n" for name, seq in rows.items()))


def main():
    work = Path(sys.argv[2])
    if sys.argv[1] == "control":
        control(work / "slow.dat", 20261009, SLOW, 0.1, 1.0)
        control(work / "fast.dat", 20261011, FAST, 3.0, rate(3.0) / rate(0.1))
        return
    slow, fast = read(work / "slow.txt"), read(work / "fast.txt")
    picks = set(random.Random(20261009).sample(range(TOTAL), FAST))
    codons = {}
    for name in slow:
        s = f = 0
        seq = ""
        for i in range(TOTAL):
            if i in picks:
                seq += fast[name][f:f + 3]
                f += 3
            else:
                seq += slow[name][s:s + 3]
                s += 3
        codons[name] = seq
    phylip(work / "codons.phy", codons)
    phylip(work / "proteins.phy",
           {name: "".join(CODE[seq[i:i + 3]] for i in range(0, len(seq), 3)) for name, seq in codons.items()})


main()
