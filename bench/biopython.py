"""Biopython baseline for the bio-crystal benchmarks. See bench/README.md.

    bench/baselines.sh python FORMAT MODE IN [ITERATIONS]

FORMAT is fasta, fastq, or genbank; the modes do the work of the bio-crystal
modes of the same name (bench/fasta.cr, fastq.cr, genbank.cr) with Biopython's
public API, and print the same report. `SeqIO.parse` builds a `SeqRecord`
with parsed feature locations, so GenBank `read` here does the work of
bio-crystal's `convert`. `lowlevel` uses the string-tuple parsers
(`SimpleFastaParser`, `FastqGeneralIterator`), which do not decode quality
scores. Run each mode in its own process: peak RSS covers the whole process.
"""

import hashlib
import os
import platform
import resource
import sys
import time

import Bio
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqIO.FastaIO import FastaWriter, SimpleFastaParser
from Bio.SeqIO.QualityIO import FastqGeneralIterator
from Bio.SeqRecord import SeqRecord


def fasta_pass(handle, mode, sink):
    records = residues = 0
    if mode == "lowlevel":
        for _title, seq in SimpleFastaParser(handle):
            records += 1
            residues += len(seq)
        return records, residues
    writer = FastaWriter(sink, wrap=70) if mode == "transform" else None
    for record in SeqIO.parse(handle, "fasta"):
        records += 1
        residues += len(record.seq)
        if writer:
            writer.write_record(record.upper())
    return records, residues


def masked(record):
    scores = record.letter_annotations["phred_quality"]
    seq = "".join(c if q >= 20 else "N" for c, q in zip(str(record.seq), scores))
    return SeqRecord(Seq(seq), id=record.id, name=record.name, description=record.description,
                     letter_annotations={"phred_quality": scores})


def fastq_pass(handle, mode, sink):
    records = residues = 0
    if mode == "lowlevel":
        for _title, seq, _qual in FastqGeneralIterator(handle):
            records += 1
            residues += len(seq)
        return records, residues
    output = []
    for record in SeqIO.parse(handle, "fastq"):
        records += 1
        residues += len(record.seq)
        if mode == "transform":
            output.append(masked(record))
            if len(output) == 1000:
                SeqIO.write(output, sink, "fastq-illumina")
                output.clear()
    if output:
        SeqIO.write(output, sink, "fastq-illumina")
    return records, residues


def genbank_pass(handle, mode, sink):
    records = residues = 0
    output = []
    for record in SeqIO.parse(handle, "genbank"):
        records += 1
        residues += len(record.seq)
        if mode == "transform":
            output.append(record)
            if len(output) == 100:
                SeqIO.write(output, sink, "genbank")
                output.clear()
    if output:
        SeqIO.write(output, sink, "genbank")
    return records, residues


MODES = {
    "fasta": ("read", "lowlevel", "transform"),
    "fastq": ("read", "lowlevel", "transform"),
    "genbank": ("read", "transform"),
}

OPTIONS = {
    ("fasta", "lowlevel"): "SimpleFastaParser",
    ("fasta", "read"): "SeqIO.parse 'fasta'",
    ("fasta", "transform"): "SeqIO.parse 'fasta', FastaWriter wrap 70",
    ("fastq", "lowlevel"): "FastqGeneralIterator, qualities not decoded",
    ("fastq", "read"): "SeqIO.parse 'fastq' (Sanger)",
    ("fastq", "transform"): "SeqIO.parse 'fastq', SeqIO.write 'fastq-illumina'",
    ("genbank", "read"): "SeqIO.parse 'genbank'",
    ("genbank", "transform"): "SeqIO.parse 'genbank', SeqIO.write 'genbank'",
}


def peak_rss_mib():
    maxrss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return maxrss / (1024.0 * 1024.0) if sys.platform == "darwin" else maxrss / 1024.0


def main(argv):
    if len(argv) < 3 or argv[1] not in MODES.get(argv[0], ()):
        sys.exit("usage: biopython.py fasta|fastq|genbank MODE IN [ITERATIONS]")
    format_name, mode, path = argv[:3]
    iterations = int(argv[3]) if len(argv) > 3 else 5
    run_pass = globals()[f"{format_name}_pass"]

    def one_pass():
        with open(path) as handle, open(os.devnull, "w") as sink:
            return run_pass(handle, mode, sink)

    size = os.path.getsize(path)
    with open(path, "rb") as handle:
        checksum = hashlib.file_digest(handle, "sha256").hexdigest()
    records, residues = one_pass()  # warm-up, untimed
    times = []
    for _ in range(iterations):
        start = time.perf_counter()
        one_pass()
        times.append(time.perf_counter() - start)
    median = sorted(times)[len(times) // 2]
    mib = size / (1024.0 * 1024.0)

    print(f"implementation: Biopython {Bio.__version__}")
    print(f"python:         {platform.python_implementation()} {platform.python_version()}")
    print(f"platform:       {sys.platform} {platform.machine()}")
    print(f"mode:           {mode} ({OPTIONS[(format_name, mode)]})")
    print(f"input:          {os.path.basename(path)} {size} bytes, sha256 {checksum}")
    print(f"records:        {records}, residues {residues}")
    print(f"timing:         1 warm-up + {iterations} timed passes; median {round(median, 4)} s, min {round(min(times), 4)} s")
    print(f"throughput:     {round(records / median)} records/s, {round(mib / median, 1)} MiB/s")
    print(f"peak RSS:       {round(peak_rss_mib(), 1)} MiB")


if __name__ == "__main__":
    main(sys.argv[1:])
