# Benchmarks

Absolute throughput and peak memory for bio-crystal parsers. This follows the protocol
in [`plan.md`](../plan.md) §3.6. Comparisons with BioRuby and Biopython will be added
here with pinned versions, next to these absolute numbers.

## FASTA

```sh
bench/fasta.sh bench/results/<date>-<os>-<arch>.txt
```

The script builds [`fasta.cr`](fasta.cr) with `--release`, then generates two
deterministic corpora into `bench/data/` (git-ignored). It runs each mode on each corpus
in a separate process, so peak RSS is per mode:

- **read**: parse every record with `Bio::Fasta::Reader` and sum the lengths.
- **transform**: parse, apply `Bio::Sequence#upcase`, and write with `Bio::Fasta::Writer`
  (width 70) to the null device.

Each run does one untimed warm-up pass, then 5 timed passes, and reports the median.
Throughput is records/s and input MiB/s. Peak RSS comes from `getrusage` and covers the
whole process: checksum, warm-up, and all passes.

### Corpora

`bin/bench_fasta generate OUT RECORDS MIN MAX SEED` writes `RECORDS` records with lengths
uniform in `MIN..MAX`. Residues are lower-case `acgtn` from a fixed xorshift64* generator,
wrapped at 60 columns. The same arguments produce the same bytes on every platform.
Regenerate the corpora and compare their SHA-256 with the table before comparing results.

| Corpus | Command | Bytes | Records | SHA-256 |
| --- | --- | --- | --- | --- |
| small | `generate bench/data/small.fa 1000 100 2000 42` | 1,095,655 | 1,000 | `b4731afa66bd574586c2c206614af75219b738ec57e55fe3dd4d679ee12953d1` |
| large | `generate bench/data/large.fa 100000 100 2000 42` | 110,271,574 | 100,000 | `5a71ceb9c49aa2cea475b07734fc270247c14c45099866e40fbe0c5c48587561` |

### Results

Raw output: [`results/2026-10-01-linux-x86_64.txt`](results/2026-10-01-linux-x86_64.txt).

Implementation: bio-crystal 0.1.0 (the FASTA slice change on top of `352d141`). Crystal
1.21.1, LLVM 20.1.8, `--release`. Linux x86_64 on an Intel Core i5-8365U @ 1.60GHz
laptop.

| Corpus | Mode | Records/s | MiB/s | Peak RSS |
| --- | --- | ---: | ---: | ---: |
| small | read | 248,552 | 259.7 | 7.9 MiB |
| small | transform | 98,170 | 102.6 | 8.1 MiB |
| large | read | 238,441 | 250.8 | 8.0 MiB |
| large | transform | 143,103 | 150.5 | 8.0 MiB |

Peak RSS stays the same from the 1 MiB corpus to the 105 MiB corpus. The reader holds a
64 KiB input buffer and the current record, not the stream. Laptop CPU scaling makes
timings vary by roughly ±20% between runs, so compare medians from the same machine.
