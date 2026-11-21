# Benchmarks

Absolute throughput and peak memory for bio-crystal parsers, and the same work done by pinned
BioRuby and Biopython versions on the same files. This follows the protocol in
[`plan.md`](../plan.md) §3.6:

- **Inputs**: small (about 1 MiB) and large (about 100 MiB) synthetic corpora per format,
  generated deterministically by [`support.cr`](support.cr) and checked against
  [`corpora.sha256`](corpora.sha256) by [`corpora.sh`](corpora.sh) before every run.
- **Implementations**: bio-crystal built with `--release`; BioRuby and Biopython at the versions
  pinned in [`baselines/`](baselines/) (see [Baselines](#baselines)).
- **Warm-up and timing**: each mode of each implementation runs in its own process, which does
  one untimed warm-up pass and then 5 timed passes over the whole file, and reports the median.
- **Measures**: records/s and input MiB/s from the median pass, and the process's peak resident
  memory (`getrusage` for bio-crystal and Biopython, `VmHWM` for BioRuby) over the checksum,
  warm-up, and all passes.
- **Reports**: every run prints the implementation and runtime versions, platform, mode and
  parser options, input name, size, and SHA-256, counts, timings, throughput, and peak RSS. Raw
  reports are kept in [`results/`](results/) next to the exact command that produced them.

Speedups are only quoted beside the absolute numbers they are computed from. The ≥5× BioRuby
target in [`plan.md`](../plan.md) is an aspiration, not a release gate: these numbers are for
finding bottlenecks.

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

## GenBank

```sh
bench/genbank.sh bench/results/<date>-<os>-<arch>-genbank.txt
```

The script builds [`genbank.cr`](genbank.cr) with `--release`, generates two deterministic
corpora into `bench/data/`, and runs each mode on each corpus in its own process, as for FASTA:

- **read**: parse every `Bio::GenBank` entry through `Bio::FlatFile.open(Bio::GenBank, path)`
  (strict). Every field is parsed when the entry is created; feature locations stay text.
- **convert**: also convert each entry with `#to_biosequence` and parse every feature's
  location with `Bio::Feature#locations`.
- **transform**: convert each entry and write it with `Bio::GenBank::Writer` to the null device.

### Corpora

`bin/bench_genbank generate OUT RECORDS MIN MAX SEED` writes `RECORDS` genomic DNA records with
lengths uniform in `MIN..MAX` and `acgtn` residues from the same xorshift64* generator. Each
record has the header fields NCBI writes (accession and version, keywords, source and lineage, two
references with authors, title, journal, and PubMed ID, a two-line comment), a `source` feature,
and a `gene` and `CDS` pair about every 1,500 bp. CDSs are on either strand, a quarter of them
joined from two exons, each with six qualifiers and a `/translation` of the CDS's length. About
half the bytes are the `ORIGIN` sequence and a third the feature table.
[`corpus_spec.cr`](../spec/bench/corpus_spec.cr) checks the generator against the checksums.

| Corpus | Command | Bytes | Records | SHA-256 |
| --- | --- | --- | --- | --- |
| small | `generate bench/data/small.gb 50 1000 20000 42` | 1,129,353 | 50 | `45780df9b48612cc828c170a9ecad57db30822be8e0be803c94f4337ad279021` |
| large | `generate bench/data/large.gb 5000 1000 20000 42` | 109,020,068 | 5,000 | `45169f9edda7b24735aa40a5ecf4b2a796a1d99bff900fd5cf4a4b012f68bee9` |

The bio-crystal GenBank results are in the [comparison](#comparison-with-bioruby-and-biopython)
below.

## Packed sequences

```sh
bench/packed.sh bench/results/<date>-<os>-<arch>-packed.txt [MBP]
```

Builds [`packed.cr`](packed.cr) with `--release` and runs each mode in its own process
on one synthetic chromosome of 250 Mbp (chr1 is 249 Mbp): `string` (a `String`),
`packed2` and `packed4` (`Bio::PackedSequence`, built chunk by chunk with
`Builder`, never as one `String`), `file` (`Bio::FileSequence` over a 60-column FASTA
file, generated into git-ignored `bench/data/`), and `views` (allocation). The chromosome
is deterministic (xorshift64\*, seed 7): a 10 kb gap, then segments of 200–20,000
residues that are unique (upper-case ACGT, one R or Y per 100,000), repeats
(lower-case), or gaps (`N`, twice as long), with probabilities 70/25/5%. It has 2,770
runs of non-ACGT bytes and 4,471 runs of lower case. Every mode prints the same FNV-1a
checksum of all 250 M residues (`5be55cf92e339897`), so the modes agree at this scale.

Raw output: [`results/2026-11-21-linux-x86_64-packed.txt`](results/2026-11-21-linux-x86_64-packed.txt).
Same machine and build as above (i5-8365U, Crystal 1.21.1, `--release`); single runs,
timings vary about ±30%.

| Mode | Residue data | Peak RSS | Random `byte_at` | 1 kb slice + `to_s` | Full scan |
| --- | --- | --- | --- | --- | --- |
| `String` | 238.4 MiB | 283.1 MiB | 16 ns | 6.1 µs (copy) | n/a |
| `PackedSequence`, two-bit | 60.2 MiB (62.5 MB data + runs) | 86.3 MiB | 79 ns | 2.0 µs | 0.83 s (301 Mres/s) |
| `PackedSequence`, four-bit | 119.5 MiB | 146.1 MiB | 60 ns | 3.5 µs | 1.07 s (234 Mres/s) |
| `FileSequence` | 0 held; 242 MiB file | 30.8 MiB | 201 µs (one 64 KiB block read per random position) | 13 µs | n/a |

Peak RSS includes about 9.5 MiB at start-up, and for the packed modes the 1 MiB chunks and
the benchmark's 1,000,000 positions. The two-bit build ran at 57 Mresidues/s (4.4 s for
250 Mbp). The packed rows never hold the chromosome as a `String`.

Two-bit is 25% of the `String` (the bound is 25%, plus 0.1% for runs and the run index);
four-bit is 50%. Two-bit memory grows with the number of non-ACGT *runs*, 17 bytes each: a
sequence that alternates `ACGT` with `N` is larger than a `String`.

### View allocation

`views` makes 10,000,000 chains `packed[a, n].reverse_complement[7, 20_000].rna[3, 1_000]`:
**0 bytes** allocated, 21.8 ns per chain (a view is a `struct`, and a view of a view is a
new struct on the same source). A 50,000-residue `String#byte_slice` allocates 50,016 bytes
and took 6.5 µs; materialising the same window of a packed view with `#to_s` allocates the
same 50,016 bytes and took 45 µs (decoding 50,000 residues, about 1.1 Gresidues/s). Making
a view never copies residues; reading one decodes only what is read.

## Baselines

[`bioruby.rb`](bioruby.rb) and [`biopython.py`](biopython.py) do the work of each bio-crystal
mode with BioRuby's and Biopython's public APIs, read the same corpora, and print the same report.
Neither library is a dependency of the shard. [`baselines.sh`](baselines.sh) installs them into
git-ignored directories under `baselines/` and runs them:

```sh
bench/baselines.sh setup                                   # needs Ruby + Bundler, and uv
bench/baselines.sh ruby genbank convert bench/data/small.gb 5
bench/baselines.sh python fastq read bench/data/small.fq 5
```

| Implementation | Version | Pinned by | Runtime |
| --- | --- | --- | --- |
| BioRuby | `bio` gem 2.0.6 | [`Gemfile.lock`](baselines/Gemfile.lock) (with gem checksum) | Ruby 4.0.0, no JIT (`RUBY_DESCRIPTION` is in each report) |
| Biopython | 1.88, with numpy 2.5.3 | [`requirements.txt`](baselines/requirements.txt) (`--require-hashes`) | CPython 3.13.7 installed by uv (`PYTHON_VERSION`) |

Both use default runtime settings, including the garbage collector. Licenses are recorded in
[`LICENSES/provenance.md`](../LICENSES/provenance.md#benchmark-baselines-installed-not-imported).
The modes match as follows:

| Format | bio-crystal | BioRuby | Biopython |
| --- | --- | --- | --- |
| FASTA | `read`: `Bio::Fasta::Reader` | `Bio::FlatFile` + `Bio::FastaFormat`, `#length` | `read`: `SeqIO.parse`; `lowlevel`: `SimpleFastaParser` |
| FASTA | `transform`: upper-case, write width 70 | `Bio::Sequence#output(:fasta, width: 70)` | `SeqRecord#upper`, `FastaWriter(wrap=70)` |
| FASTQ | `read`: `Bio::Fastq::Reader` (Sanger), scores decoded | `Bio::Fastq` entries, `#quality_scores` | `read`: `SeqIO.parse 'fastq'`; `lowlevel`: `FastqGeneralIterator` (scores not decoded) |
| FASTQ | `flatfile`: `Bio::Fastq` entries, `#to_biosequence` | — | — |
| FASTQ | `transform`: mask below Phred 20, write Illumina 1.3+ | `#mask_with_quality_score`, `output(:fastq_illumina)` | masked `SeqRecord`, `SeqIO.write 'fastq-illumina'` |
| GenBank | `read`: all fields parsed, locations as text | each field accessor called (BioRuby parses lazily) | — |
| GenBank | `convert`: `#to_biosequence`, `Feature#locations` | `#to_biosequence`, `Feature#locations` | `read`: `SeqIO.parse 'genbank'` (builds `SeqRecord`s with parsed locations) |
| GenBank | `transform`: write with `Bio::GenBank::Writer` | `output(:genbank)` | `SeqIO.write 'genbank'` |

## Comparison with BioRuby and Biopython

```sh
bench/compare.sh bench/results/<date>-<os>-<arch>-compare.txt [ITERATIONS]
crystal run bench/summarize.cr -- bench/results/<date>-<os>-<arch>-compare.txt
```

[`compare.sh`](compare.sh) checks the corpora, sets up the baselines, and runs every mode of
every implementation on every corpus, writing each command (`$ ...`) above its report.
[`summarize.cr`](summarize.cr) turns the raw file into the tables below. **Work** is the
bio-crystal mode doing the same work; **bio-crystal speedup** is bio-crystal MiB/s over that row's
MiB/s on the same input, so below 1× means the baseline was faster.

Raw output: [`results/2026-10-03-linux-x86_64-compare.txt`](results/2026-10-03-linux-x86_64-compare.txt).

Platform: Linux 7.0.0 x86_64 on an Intel Core i5-8365U @ 1.60GHz laptop (`powersave`
governor, desktop session running). bio-crystal 0.1.0 (this change on top of `d2fe1bd`), Crystal
1.21.1, LLVM 20.1.8, `--release`. BioRuby 2.0.6 on Ruby 4.0.0; Biopython 1.88 on CPython 3.13.7.
Command: `bench/compare.sh bench/results/2026-10-03-linux-x86_64-compare.txt 5`.

#### FASTA

| Corpus | Work | Implementation (mode) | Records/s | MiB/s | Peak RSS | bio-crystal speedup |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| small | read | bio-crystal (read) | 207,550 | 216.9 | 9.5 MiB | — |
| small | read | BioRuby (read) | 31,255 | 32.7 | 27.6 MiB | 6.6× |
| small | read | Biopython (lowlevel) | 120,916 | 126.3 | 43.3 MiB | 1.7× |
| small | read | Biopython (read) | 102,157 | 106.7 | 43.3 MiB | 2.0× |
| small | transform | bio-crystal (transform) | 117,860 | 123.2 | 9.4 MiB | — |
| small | transform | BioRuby (transform) | 7,779 | 8.1 | 30.1 MiB | 15.2× |
| small | transform | Biopython (transform) | 36,488 | 38.1 | 43.3 MiB | 3.2× |
| large | read | bio-crystal (read) | 97,736 | 102.8 | 9.6 MiB | — |
| large | read | BioRuby (read) | 37,551 | 39.5 | 50.4 MiB | 2.6× |
| large | read | Biopython (lowlevel) | 142,841 | 150.2 | 43.3 MiB | 0.7× |
| large | read | Biopython (read) | 109,949 | 115.6 | 43.3 MiB | 0.9× |
| large | transform | bio-crystal (transform) | 70,705 | 74.4 | 9.3 MiB | — |
| large | transform | BioRuby (transform) | 9,113 | 9.6 | 43.8 MiB | 7.8× |
| large | transform | Biopython (transform) | 50,401 | 53.0 | 43.4 MiB | 1.4× |

#### FASTQ

| Corpus | Work | Implementation (mode) | Records/s | MiB/s | Peak RSS | bio-crystal speedup |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| small | read | bio-crystal (read) | 361,913 | 133.2 | 9.5 MiB | — |
| small | read | BioRuby (read) | 19,541 | 7.2 | 28.5 MiB | 18.5× |
| small | read | Biopython (lowlevel) | 473,803 | 174.4 | 43.3 MiB | 0.8× |
| small | read | Biopython (read) | 114,851 | 42.3 | 43.3 MiB | 3.1× |
| small | flatfile | bio-crystal (flatfile) | 87,795 | 32.3 | 9.8 MiB | — |
| small | transform | bio-crystal (transform) | 56,550 | 20.8 | 9.2 MiB | — |
| small | transform | BioRuby (transform) | 4,079 | 1.5 | 33.3 MiB | 13.9× |
| small | transform | Biopython (transform) | 17,990 | 6.6 | 46.3 MiB | 3.2× |
| large | read | bio-crystal (read) | 225,333 | 82.9 | 9.2 MiB | — |
| large | read | BioRuby (read) | 22,697 | 8.4 | 37.9 MiB | 9.9× |
| large | read | Biopython (lowlevel) | 460,284 | 169.4 | 43.3 MiB | 0.5× |
| large | read | Biopython (read) | 110,020 | 40.5 | 43.4 MiB | 2.0× |
| large | flatfile | bio-crystal (flatfile) | 96,727 | 35.6 | 9.9 MiB | — |
| large | transform | bio-crystal (transform) | 64,165 | 23.6 | 9.3 MiB | — |
| large | transform | BioRuby (transform) | 4,487 | 1.7 | 37.3 MiB | 13.9× |
| large | transform | Biopython (transform) | 16,619 | 6.1 | 46.2 MiB | 3.9× |

#### GenBank

| Corpus | Work | Implementation (mode) | Records/s | MiB/s | Peak RSS | bio-crystal speedup |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| small | read | bio-crystal (read) | 1,122 | 24.2 | 10.2 MiB | — |
| small | read | BioRuby (read) | 499 | 10.7 | 25.2 MiB | 2.3× |
| small | convert | bio-crystal (convert) | 900 | 19.4 | 10.2 MiB | — |
| small | convert | BioRuby (convert) | 554 | 11.9 | 28.2 MiB | 1.6× |
| small | convert | Biopython (read) | 919 | 19.8 | 43.6 MiB | 1.0× |
| small | transform | bio-crystal (transform) | 650 | 14.0 | 10.3 MiB | — |
| small | transform | BioRuby (transform) | 83 | 1.8 | 31.2 MiB | 7.8× |
| small | transform | Biopython (transform) | 441 | 9.5 | 45.6 MiB | 1.5× |
| large | read | bio-crystal (read) | 907 | 18.9 | 10.4 MiB | — |
| large | read | BioRuby (read) | 555 | 11.5 | 36.0 MiB | 1.6× |
| large | convert | bio-crystal (convert) | 959 | 20.0 | 10.3 MiB | — |
| large | convert | BioRuby (convert) | 547 | 11.4 | 36.4 MiB | 1.8× |
| large | convert | Biopython (read) | 843 | 17.5 | 43.5 MiB | 1.1× |
| large | transform | bio-crystal (transform) | 633 | 13.2 | 10.4 MiB | — |
| large | transform | BioRuby (transform) | 82 | 1.7 | 35.8 MiB | 7.8× |
| large | transform | Biopython (transform) | 478 | 9.9 | 48.0 MiB | 1.3× |

Timings on this laptop vary a lot between runs: bio-crystal's large-FASTA `read` median was
102.8 MiB/s here and 250.8 MiB/s in the FASTA run above on the same file, and the small and large
GenBank `read` medians differ by about 30%. Treat ratios within about 2× of 1 as ties until they are repeated
on a quiet machine with a fixed CPU frequency. Peak RSS is stable: bio-crystal stays at 9–10 MiB
for every format and size, BioRuby uses 25–50 MiB, and Biopython 43–48 MiB (most of it the
interpreter and numpy).

### Bottlenecks

What the numbers point at, most important first. None of it is fixed in this change.

1. **GenBank parsing** is the slowest bio-crystal parser, at 19–24 MiB/s against 83–217 MiB/s for
   FASTA and FASTQ reads, and only level with Biopython's `SeqIO` (1.0–1.1× on `convert`). Timing
   the stages on the small corpus (best of 5, and again with the feature table or the `ORIGIN`
   block removed) splits a 93 ms `read` into about 5 ms for the splitter, 28 ms for the
   `Bio::NCBIDB` tag split, and 60 ms for field parsing. The `ORIGIN` block costs about half the
   total and the feature table about 40%. Both come from copying and per-line allocation: the
   entry is copied from the splitter's buffer to a `String`, then line by line into one
   `String::Builder` per field (`raw.chomp` allocates each line). Field parsers then split each
   field into line `String`s again. The feature table adds `strip` and substrings per line, and
   each sequence line allocates a substring for its position check before its residues are
   appended byte by byte. Scanning the raw entry's bytes in place, tag split and `ORIGIN`
   included, is the obvious next step.
2. **FASTQ `transform`** runs at 21–24 MiB/s, a sixth to a quarter of FASTQ `read`. Masking builds a new
   record and the writer re-encodes every score. It is still 3–4× Biopython and 14× BioRuby.
3. **FASTQ `read` decodes every quality score** into an `Int32` (four bytes a score).
   Biopython's `FastqGeneralIterator`, which keeps the quality string, is 1.3–2× faster than
   bio-crystal `read`. A reader mode that defers decoding would close that gap.
4. **`flatfile` access** (FASTQ through `Bio::FlatFile`, GenBank's own path) copies each record
   before parsing it again; FASTQ `flatfile` is 2.3–4.1× slower than `Bio::Fastq::Reader`.

Against BioRuby, bio-crystal ranges from 1.6× (GenBank `read` and `convert`) to 18.5× (small
FASTQ `read`). It is over the plan's aspirational 5× for FASTQ and for FASTA and GenBank
`transform`, and under it for GenBank parsing and large-FASTA `read` in this run.

## Pairwise alignment (`Bio::MSA`)

```sh
bench/msa.sh bench/results/<date>-<os>-<arch>-msa.txt
```

Aligns a random DNA sequence with a mutated copy by `full` (traceback table), `linear`
(Hirschberg, linear memory), and `anchored` (exact 12-mers), each in its own process, at 2, 5,
and 10 kb, and prints time and peak resident memory. Numbers and what they show are in
[`optimization.md`](../optimization.md).
