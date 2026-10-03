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

## FASTQ

```sh
bench/fastq.sh bench/results/<date>-<os>-<arch>-fastq.txt
```

The script builds [`fastq.cr`](fastq.cr) with `--release` and generates two deterministic Sanger
corpora into `bench/data/`, then runs each mode on each corpus in its own process, as for FASTA:

- **read**: parse every record with `Bio::Fastq::Reader` (Sanger) and sum the lengths.
- **flatfile**: read `Bio::Fastq` entries through `Bio::Fastq.open` (`Bio::FlatFile` with the
  FASTQ splitter) and convert each with `#to_biosequence`.
- **transform**: parse, mask residues below Phred 20 with `N`, and write Illumina 1.3+ FASTQ
  (unwrapped) to the null device.

Timing, warm-up, and peak RSS are measured as for FASTA.

### Corpora

`bin/bench_fastq generate OUT RECORDS MIN MAX SEED` writes `RECORDS` unwrapped records with
lengths uniform in `MIN..MAX`, upper-case `ACGTN` residues, and Phred scores from 2 to 41 that
fall along each read, all from the same xorshift64* generator as the FASTA corpora.

| Corpus | Command | Bytes | Records | SHA-256 |
| --- | --- | --- | --- | --- |
| small | `generate bench/data/small.fq 5000 50 300 42` | 1,930,176 | 5,000 | `9dcf6a68fdd3609c2b7bfbfe31e2be37384c3cb1bd3af844c86d70154d3aa9ec` |
| large | `generate bench/data/large.fq 250000 50 300 42` | 96,482,061 | 250,000 | `39825463c4b45a408de247f8920a1930059b9554ff81424c7f43dc8bed11483e` |

### Results

Raw output: [`results/2026-10-03-linux-x86_64-fastq.txt`](results/2026-10-03-linux-x86_64-fastq.txt).

Implementation: bio-crystal 0.1.0 (the FASTQ change on top of `e9c5fa3`). Crystal 1.21.1,
LLVM 20.1.8, `--release`. Linux x86_64 on an Intel Core i5-8365U @ 1.60GHz laptop.

| Corpus | Mode | Records/s | MiB/s | Peak RSS |
| --- | --- | ---: | ---: | ---: |
| small | read | 262,314 | 96.6 | 8.6 MiB |
| small | flatfile | 77,591 | 28.6 | 8.9 MiB |
| small | transform | 83,162 | 30.6 | 8.6 MiB |
| large | read | 178,599 | 65.7 | 8.4 MiB |
| large | flatfile | 91,294 | 33.6 | 9.0 MiB |
| large | transform | 48,850 | 18.0 | 8.5 MiB |

Peak RSS stays the same from the 1.8 MiB corpus to the 92 MiB corpus: the reader holds a
64 KiB input buffer and the current record. Each record keeps four bytes per quality score, so
records cost more to build than FASTA records of the same length. The `flatfile` mode is slower
than `read` because the splitter copies each record before the entry parser reads it again, and
because an entry keeps its quality characters and decodes them separately. Use
`Bio::Fastq::Reader` when the `Bio::DB` entry is not needed. Laptop CPU scaling makes timings
vary by roughly ±30% between runs (the small and large `read` medians differ by that much), so
compare medians from the same machine.
