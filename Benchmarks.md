# Benchmarks

This is the performance record for bio-crystal and comparable alternatives. Update it
alongside features and optimizations so performance, memory use, and gaps in measurement
remain visible as the library grows.

The current cross-library measurements cover FASTA, FASTQ, and GenBank against BioRuby
and Biopython. They are **historical results from 2026-10-03**, not measurements of the
current checkout. No new benchmark run was performed when this document was created.
Other features remain unmeasured unless explicitly linked below.

## Recorded comparison

Source: [raw comparison report](bench/results/2026-10-03-linux-x86_64-compare.txt).
The [benchmark guide](bench/README.md) contains the full small- and large-input tables,
corpus definitions, and API mappings.

| Setting | Recorded value |
| --- | --- |
| bio-crystal | 0.1.0, reported revision `d2fe1bd-dirty`; the exact working-tree patch is not preserved in the report |
| Crystal build | Crystal 1.21.1, LLVM 20.1.8, `--release` |
| BioRuby | `bio` 2.0.6, Ruby 4.0.0, no JIT |
| Biopython | 1.88, CPython 3.13.7 |
| Host | Intel Core i5-8365U @ 1.60 GHz, Linux 7.0.0-34-generic, x86_64 |
| Conditions | Laptop, `powersave` governor, desktop session running |
| Sampling | Separate process per implementation/mode/input; one warm-up, five timed passes; median pass reported |
| Memory | Process peak RSS over checksum, warm-up, and timed passes, including runtime overhead |

### Large-input throughput and memory

Each cell shows **input MiB/s / peak RSS MiB**. Higher throughput and lower RSS are
preferable. Compare cells within the same row; the formats and operations do different
amounts of work. MiB means 1,048,576 bytes.

| Work | Input bytes / records | bio-crystal | BioRuby | Biopython |
| --- | ---: | ---: | ---: | ---: |
| FASTA read | 110,271,574 / 100,000 | 102.8 / 9.6 | 39.5 / 50.4 | 115.6 / 43.3 |
| FASTA uppercase and write | 110,271,574 / 100,000 | 74.4 / 9.3 | 9.6 / 43.8 | 53.0 / 43.4 |
| FASTQ read with decoded qualities | 96,482,061 / 250,000 | 82.9 / 9.2 | 8.4 / 37.9 | 40.5 / 43.4 |
| FASTQ flat-file entry conversion | 96,482,061 / 250,000 | 35.6 / 9.9 | — | — |
| FASTQ mask and write | 96,482,061 / 250,000 | 23.6 / 9.3 | 1.7 / 37.3 | 6.1 / 46.2 |
| GenBank parse fields, locations as text | 109,020,068 / 5,000 | 18.9 / 10.4 | 11.5 / 36.0 | — |
| GenBank convert, including parsed locations | 109,020,068 / 5,000 | 20.0 / 10.3 | 11.4 / 36.4 | 17.5 / 43.5 |
| GenBank convert and write | 109,020,068 / 5,000 | 13.2 / 10.4 | 1.7 / 35.8 | 9.9 / 48.0 |

An em dash means no matching measurement in the existing harness, not lack of support.
Biopython's GenBank `read` mode is compared with bio-crystal `convert`, because it builds
sequence records with parsed feature locations. BioRuby's lazy field accessors are forced
in its GenBank `read` benchmark.

Biopython also has lighter parser modes, which deserve separate visibility:

| Large-input mode | MiB/s | Peak RSS MiB | Difference in work |
| --- | ---: | ---: | --- |
| Biopython `SimpleFastaParser` | 150.2 | 43.3 | Produces title/sequence tuples rather than full sequence records |
| Biopython `FastqGeneralIterator` | 169.4 | 43.3 | Returns quality characters without decoding scores |

The FASTQ low-level result does less work than bio-crystal's quality-decoding reader;
it is useful context rather than an equivalent-work speedup comparison.

### What these results establish

In this run, bio-crystal used less process peak RSS than either baseline in every
matched row. BioRuby had lower throughput in every matched row. Biopython's large FASTA
read was faster than bio-crystal's, and its low-level parsers were faster on both large
FASTA and FASTQ inputs. GenBank conversion throughput was close between bio-crystal and
Biopython.

Timing variance limits stronger conclusions. The same laptop recorded bio-crystal
large FASTA read at 250.8 MiB/s in the [October 1 run](bench/results/2026-10-01-linux-x86_64.txt)
and 102.8 MiB/s in this comparison. Repeat close results on a quiet machine with controlled
CPU settings before claiming an improvement or regression. These synthetic, warm-cache
workloads do not establish performance on compressed files, cold storage, real-world
datasets, or every supported format. Streaming RSS also depends on the largest record,
not just total file size.

## Reproduce a comparison

Run from the repository root. The full comparison needs Crystal, Ruby with Bundler,
and `uv`; baseline setup may download pinned dependencies. The baselines are benchmark
dependencies, not dependencies of the shard.

```sh
# Choose a new, unique filename for each run; the runner overwrites an existing file.
bench/compare.sh bench/results/YYYY-MM-DD-linux-x86_64-compare.txt 5
crystal run bench/summarize.cr -- bench/results/YYYY-MM-DD-linux-x86_64-compare.txt
```

The runner builds release binaries, generates missing deterministic corpora, verifies
their [SHA-256 checksums](bench/corpora.sha256), installs the pinned baselines, and records
commands and reports. Pins are in [Gemfile.lock](bench/baselines/Gemfile.lock) and
[requirements.txt](bench/baselines/requirements.txt). The summarizer prints Markdown tables;
review them and add the relevant results to this document.

For bio-crystal-only measurements:

```sh
bench/fasta.sh bench/results/YYYY-MM-DD-linux-x86_64-fasta.txt
bench/fastq.sh bench/results/YYYY-MM-DD-linux-x86_64-fastq.txt
bench/genbank.sh bench/results/YYYY-MM-DD-linux-x86_64-genbank.txt
```

Compilation, baseline installation, and corpus generation are outside parser timing.
Transform modes write to the null device, so they measure parsing, transformation, and
serialization without measuring persistent output storage. Peak RSS is a whole-process
measure, not an allocation count or an isolated measurement of parser memory.

## Feature coverage and next measurements

This table tracks measurement coverage, not implementation status or feature parity.
Proposed comparisons need an equivalent workload and a pinned adapter before numbers
can be published.

| Feature area | Evidence available | Next measurement |
| --- | --- | --- |
| FASTA readers and writers | Cross-library small/large read and transform results | Rerun on current revision; add long-record and real-data inputs |
| FASTQ readers and writers | Cross-library read and transform; bio-crystal flat-file conversion | Rerun; separate quality decoding, masking, and serialization costs |
| GenBank readers and writers | Cross-library read/convert/transform results | Rerun after parser/writer changes; vary feature and qualifier density |
| EMBL and feature-table writers | Targeted before/after measurements in [optimization log](optimization.md) | Add reproducible read/convert/write comparisons |
| Newick and trees | Targeted time/RSS measurements in [optimization log](optimization.md) | Add pinned alternative adapters and deep/wide/balanced input series |
| GFF3 | No benchmark report linked here | Measure streaming records and feature assembly separately |
| Sequence operations | No dedicated benchmark report linked here | Measure complement, reverse complement, translation, and quality conversion by sequence length |
| Alignments and PHYLIP | No benchmark report linked here | Separate parsing, writing, and consensus; vary sequence count and alignment width |
| Flat-file indexing | No benchmark report linked here | Separate index build, cold open, and lookup; record index size and RSS |
| BLAST, PAML, MEME, and EMBOSS integration | No benchmark report linked here | Separate report parsing and wrapper overhead from external tool execution |
| Other database parsers and structures | No benchmark report linked here | Add representative inputs and operation-specific adapters as features change |
| Pathways and restriction enzymes | No benchmark report linked here | Measure graph operations and digest analysis with explicit input sizes |
| NCBI/PubMed clients | No benchmark report linked here | Benchmark local response parsing separately from live service latency and rate limiting |

BioRuby and Biopython are the measured alternatives. Extend comparisons to other
libraries or command-line tools when they provide the same operation; record their exact
versions, options, output semantics, and any remaining differences. Do not infer a library's
performance from its implementation language or present a proposed adapter as measured.

## Updating this document as features land

For each performance-relevant feature or optimization:

1. Define the operation and correctness checks first. Match record counts, residue counts,
   decoded values, and transformation semantics across implementations. Counts alone do
   not establish output equivalence; check representative parsed fields and serialized output
   outside timing. The existing checksum checks establish input identity.
2. Extend the harness where needed. Keep deterministic inputs, checksum manifests, pinned
   alternatives, release builds, and separate processes. Include small and large inputs;
   add stress shapes when record length, nesting, or feature density changes complexity.
3. Run the previous and new revisions on the same host with the same settings and inputs.
   Record full commit hashes and preserve any working-tree patch if a build is dirty.
   Keep raw reports for both revisions. Repeat runs when changes are close to observed noise.
4. Append a dated entry below with absolute measurements, commands, input checksums,
   runtime versions, host conditions, and links to raw reports. Calculate throughput
   speedup as new MiB/s divided by baseline MiB/s for equivalent work on identical input.
   For latency, use baseline time divided by new time. Label the direction explicitly.
5. Update coverage and the summary when a newer comparable run is available. Preserve
   historical reports and explain changes in workload or baselines. Record targeted
   optimization reasoning and behavioral verification in [optimization.md](optimization.md).

Benchmark timings are diagnostic evidence, not a fixed CI pass/fail threshold on a shared
runner. Keep correctness checks separate and investigate reproducible regressions.

### Entry template

Copy this template for the next run; placeholders are not measurements.

```markdown
### YYYY-MM-DD: Feature or performance change

- Revisions: previous FULL_SHA; new FULL_SHA; clean tree or saved patch link.
- Work: exact APIs, parser options, transformation, and output destination.
- Inputs: generator/source, bytes, records/residues/nodes, SHA-256, and license if added.
- Environment: CPU, RAM, OS, governor/load, compiler flags, library/runtime versions.
- Method: warm-ups, timed passes, independent repeats, median and observed spread.
- Command and raw reports: links for previous, new, and alternative runs.
- Correctness: checks performed outside timing and any differences between adapters.

| Input / operation | Implementation / revision | Median time | Records/s | MiB/s | Peak RSS MiB |
| --- | --- | ---: | ---: | ---: | ---: |
| INPUT / OPERATION | IMPLEMENTATION / SHA | TIME | RATE | RATE | RSS |

Interpretation: measured change, variability, limitations, and follow-up.
```

## Measurement history

| Date | Scope | Evidence |
| --- | --- | --- |
| 2026-10-01 | bio-crystal FASTA read and transform | [Raw report](bench/results/2026-10-01-linux-x86_64.txt) |
| 2026-10-03 | bio-crystal FASTQ read, flat-file conversion, and transform | [Raw report](bench/results/2026-10-03-linux-x86_64-fastq.txt) |
| 2026-10-03 | FASTA, FASTQ, GenBank comparison with BioRuby and Biopython | [Raw report](bench/results/2026-10-03-linux-x86_64-compare.txt) |
| 2026-10-15 | Targeted Newick memory/parsing and INSDC writer improvements | [Optimization log](optimization.md); separate from the cross-library comparison |
