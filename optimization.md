# Optimizations

A log of every performance and memory change made to bio-crystal: what was slow, how it was
found, what changed, and the numbers before and after. Add an entry for each optimization in
the same change that makes it, newest first, and keep the earlier entries as they are.

Each entry records:

- **Problem**: the behaviour and how it scaled (linear, quadratic, unbounded).
- **Found by**: the benchmark, fuzz case, or profile that showed it.
- **Change**: what the code does now, and why it is equivalent.
- **Measurements**: before and after on the same machine and build, with the inputs used.
- **Verification**: the specs and fuzz runs that show behaviour did not change.

Unless an entry says otherwise, measurements are from a Linux x86_64 laptop (Intel Core
i5-8365U @ 1.60GHz, `powersave` governor), Crystal 1.21.1, LLVM 20.1.8, `--release`. Timings on
this machine vary by about ±30% between runs, so each comparison below ran the old and new
builds back to back, and only differences much larger than that are claimed. Throughput
benchmarks of the parsers are in [`bench/README.md`](bench/README.md); this file is for
targeted fixes.

## 2026-11-21: CE structure alignment: cached fragment scores and flat matrices

**Problem.** The first `Bio::Structure::CEAlign` recomputed the 28-term dissimilarity of a
candidate fragment pair every time the path search asked about it (once per candidate gap, per
step, per starting fragment pair), through closures over nested `Array(Array(Float64))`
distance matrices. A 76 × 76 residue alignment (ubiquitin against a rotated copy of itself) took
0.34 to 0.49 s, and most of that was the same numbers recomputed.

**Found by.** Timing the first version in `--release` while writing the specs: the specs took
12 s in a debug build, almost all of it in `CEAlign`.

**Change.** `CEAlign::Search` computes the dissimilarity of every fragment pair once into one
flat `Array(Float64)`, stores the two distance matrices flat (`row * n + column`, read with
`unsafe_fetch` on indices already range-checked by the caller), and replaces the closures with
methods. The search order, the candidates considered, and the thresholds are unchanged, so the
alignments are identical.

**Measurements.** `--release`, Crystal 1.21.1, old and new binaries run back to back, three runs
each (1UBQ CA atoms, 76 residues; 1CRN, 46 residues):

| Alignment | Before | After | Pairs and RMSD, before and after |
| --- | ---: | ---: | --- |
| 1UBQ against a rotated copy | 339, 494, 423 ms | 91, 87, 91 ms | 76 pairs, 0.0 Å, both |
| 1UBQ against 1CRN | 133, 203, 109 ms | 26, 27, 29 ms | 40 pairs, 8.561 Å, both |

About 4.5× on the self-alignment and 4–5× on the unrelated pair. The old and new ranges do not
overlap, so the gain is well beyond this machine's ±30% run-to-run noise.

**Verification.** `spec/bio/structure/ce_align_spec.cr` passes unchanged (full-length self
alignment, alignment across a six-residue deletion, noisy copy, unrelated structures, empty
alignment, argument checks). The pair counts and RMSDs above are the same before and after.

## 2026-11-21: k-d tree neighbour search in Shrake–Rupley SASA

**Problem.** `SASA.compute` needs, for each atom, the atoms whose spheres can touch it. Scanning
every atom makes that O(n²) in distance tests before any surface points are tested.

**Found by.** Design of `Bio::Structure::SASA` (issue #47); measured against a scan-everything
variant of the same algorithm written for the comparison.

**Change.** The neighbours come from `KDTree#each_within` (radius: this atom's sphere plus the
largest sphere), then are filtered by the exact touching test. The areas are identical to the
scan's.

**Measurements.** `--release`, 100 points, probe 1.4 Å, three runs each:

| Atoms | k-d tree | Scan everything | Total area, both |
| ---: | ---: | ---: | ---: |
| 327 (1CRN) | 5.9–6.5 ms | 5.8 ms | 2967.44 Å² |
| 359 (2MAG model 1) | 7.1–8.3 ms | 7.0 ms | 2518.554 Å² |
| 2,872 (eight copies of 2MAG model 1, 60 Å apart) | 57.3 ms | 112.2 ms | 20148.432 Å² |

At protein-domain sizes (a few hundred atoms) the tree gains nothing and costs about a build
(under 1 ms); it pays above a couple of thousand atoms, where it halves the time here and the gap
widens with size (the scan is quadratic). It stays because assemblies and the `NeighborSearch`
that shares it are that size. One run per large case: the 2× is indicative, not precise.

**Verification.** `spec/bio/structure/spatial_spec.cr`: the k-d tree's radius queries equal brute
force for 40 query points at six radii including points exactly on the radius; the SASA specs
check the analytic area of one and two spheres and a buried atom.

## 2026-11-21: pairwise alignment in linear memory (Hirschberg with affine gaps)

**Problem.** Global affine-gap alignment with a traceback table (`Aligner#full`) keeps one byte
per cell, so memory grows with the product of the lengths: 107 MiB peak RSS for two 10 kb
sequences, about 1 GiB at 30 kb, and 25 GB for two 160 kb ones. Progressive alignment of
long sequences, or of profiles joined near the root of a guide tree, cannot afford that.

**Found by.** The design of `Bio::MSA` (issue #46): the table size is `(n + 1)(m + 1)` bytes plus
the score rows, which `bench/msa.sh` confirms.

**Change.** `Aligner#linear` is Hirschberg's divide and conquer with the affine-gap corrections
of Myers and Miller (1988). It finds, by a forward and a reverse sweep of two rows each, the
cell and state at which an optimal path crosses the middle row, and recurses on the two
rectangles, with the cost of opening a gap waived where a gap crosses the cut. Memory is the
four score vectors of the second sequence's length plus the list of steps. `Mode::Auto` uses it
above `linear_cells` (25 million cells, a 25 MB table) and `Mode::Anchored` aligns the stretches
between anchors in it above that size. The score is the same optimum; the alignment returned
can differ among equally good ones.

**Measurements.** `bench/msa.sh`, `--release`, one process per row; a random DNA sequence and a
copy with 2% substitutions and short indels, `Scoring.nucleotide`. Raw output is in
`bench/results/2026-11-21-linux-x86_64-msa.txt`.

| Length | Full time | Full peak RSS | Linear time | Linear peak RSS | Anchored (12-mers) time |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2,000 | 0.173 s | 14 MiB | 0.243 s | 10 MiB | 0.002 s |
| 5,000 | 1.049 s | 34 MiB | 1.376 s | 11 MiB | 0.004 s |
| 10,000 | 4.728 s | 107 MiB | 5.547 s | 11 MiB | 0.044 s |

Full memory grows with the product of the lengths and linear memory does not (11 MiB is the
runtime, the two sequences, and the step list). Linear costs about 1.2× the time here, less than
the 2× the extra sweep suggests. Anchoring is fast because these sequences are 98% identical
and the anchors leave only short stretches between them; the anchored score equals the optimum
in all three runs. For unrelated or repeat-rich sequences it would find few anchors and give
no speed-up, and an anchored alignment is not guaranteed optimal.

**Verification.** `spec/bio/msa/aligner_spec.cr`: the full and linear scores equal an
exhaustive enumeration on 750 random pairs and a memoized recursion on 160 longer ones, for gap
models including open = extend and extend = 0; the score of the returned steps equals the
reported one; a 3,000 × 3,000 example grows the heap by under 2 MB where the table would take
9 MB.

## 2026-11-21: packed sequences, one quarter of a String's memory, and 3–4× faster random access with a run index

**Problem.** A chromosome as a `String` costs a byte per residue: a 250 Mbp chromosome is
238 MiB of residues and 283 MiB peak RSS, and every partial slice copies. Soft-masking and
`N` runs make a plain two-bit array insufficient (case and non-ACGT bytes would be lost).

**Found by.** `bench/packed.cr` on a 250 Mbp synthetic chromosome (issue #44).

**Change.**

- `Bio::PackedSequence` (`src/bio/packed_sequence.cr`) keeps two bits per residue, plus
  sorted run lists for non-ACGT bytes (two-bit only) and for lower case, so the round trip is
  lossless. A four-bit encoding keeps IUPAC codes and `-` with no exception list.
- Windows, reversal, complement, and RNA/DNA are `Residues::View` structs over the source
  (`src/bio/residues.cr`): no heap allocation, flattened when composed.
- Random access first did two binary searches over the run lists (2,770 and 4,471 runs): a
  chain of dependent cache misses per residue. A bucket index (one `Int32` per 4,096
  residues, 0.4% of the residue data) now narrows each search to the runs of one bucket,
  and the search steps without data-dependent branches.

**Measurements.** 250 Mbp synthetic chromosome, whole-process peak RSS, run alone:

| | `String` | two-bit | four-bit |
| --- | --- | --- | --- |
| Residue data | 238.4 MiB | 60.2 MiB | 119.5 MiB |
| Peak RSS | 283.1 MiB | 86.3 MiB | 146.1 MiB |

Two-bit random `byte_at` (1,000,000 random positions), before and after the run index and
branchless search: 257 and 323 ns (two runs, binary search); 320, 410, and 390 ns (branchless
search alone); 110, 82, 83, and 79 ns (with the index). Without any runs it is 12 ns in cache
and 32–35 ns over 12.5 MiB. The `String` is 16 ns. The first, concurrent benchmark launch was
discarded (two copies ran at once).

**Verification.** All three encodings and the `String` give the same FNV-1a checksum over the
250 M residues; `spec/bio/packed_sequence_spec.cr` compares every position and random windows
of a sequence with runs on and around every bucket boundary against `String`.

## 2026-10-15: Newick trees, about 35% less memory per node and 2–3× faster parsing

**Problem.** Parsing a Newick tree took about 540 bytes of heap per node, whatever the tree's
shape. An 8 MiB tree nested 4 million levels deep needed more than 4 GiB, and under a 4 GB
memory limit the allocator returned NULL and the process crashed (signal 11).

**Found by.** The `deep nesting` input of `bin/fuzz newick --stress` (see
[`fuzz/README.md`](fuzz/README.md)), then measuring peak RSS per node for 1 million-node
trees.

**Change.**

- `Bio::Tree` (`src/bio/tree.cr`) kept, per node, an `Array(Edge)` of child edges, an
  `Edge?` parent edge, an entry in a `Set` of nodes with a parent, and an entry in a
  `Hash(Node, Array(Edge))` of children, besides the `Hash(Node, Int32)` index. It now keeps
  three `Int32` arrays indexed by preorder position: parent index, depth, and clade end.
  - A node's parent edge is `@edges[i - 1]`, because edges are already stored in the
    preorder of their child.
  - Its children are found from the clade ends: the first child is at `i + 1` and each next
    sibling at the previous child's clade end.
  - The constructor links each node's edges in order with three `Int32` arrays instead of a
    hash of arrays, walks them in preorder with an explicit stack (deep trees still cannot
    overflow the call stack), and reuses the numbering hash as the preorder index.
- `Bio::Newick::Reader` (`src/bio/db/newick.cr`) allocated a `Frame` object with its own
  children `Array` for every `(`. It now keeps one list of pending children per reader and a
  stack of `Int32` start offsets into it.

**Measurements.** One tree per process, parsed with `Bio::Newick.parse`; peak RSS from
`getrusage`. The input shapes:

- **deep**: `(` × n, `a`, `)` × n.
- **wide**: n leaves under one root.
- **pairs**: n/2 cherries `(aI:1,bI:2)I:0.5` under one root.

| Tree (n = 1,000,000) | Nodes | Before: time, peak RSS, B/node | After: time, peak RSS, B/node |
| --- | ---: | --- | --- |
| deep | 1,000,001 | 1.89 s, 521 MiB, 546 | 0.79 s, 324 MiB, 340 |
| wide | 1,000,001 | 1.38 s, 498 MiB, 522 | 0.83 s, 375 MiB, 393 |
| pairs | 1,500,001 | 3.75 s, 795 MiB, 556 | 1.96 s, 544 MiB, 380 |

`Bio::Tree.new` alone, from 1 million prebuilt edges (three runs each, old then new build):

| Shape | Before | After |
| --- | --- | --- |
| chain | 1.75–2.63 s | 1.04–1.32 s |
| star | 1.09–1.61 s | 0.82–1.07 s |

Memory is still linear in the number of nodes: what remains is mostly the nodes, their label
strings, and the edges themselves. A tree from untrusted input should still be read with
`max_tree_size:`, which rejects it before it is built.

**Verification.** All 1,940 offline specs pass, including the tree and Newick specs. The
seeded fuzz runs (`bin/fuzz newick 20000 1`) give the same parsed, rejected, and unwritable
counts as before the change. `bin/fuzz newick --stress` now passes its 1 million-node deep
and wide trees.

## 2026-10-15: GenBank and EMBL feature-table writer, linear line wrapping

**Problem.** Writing a feature qualifier or location took time quadratic in its length once
the text held any non-ASCII character. Writing a record with one 45 KB qualifier took 3.3–3.8 s.

**Found by.** Fuzz cases (`bin/fuzz genbank` and `bin/fuzz embl`, seed 1, iterations 6928,
1864, and 3637) that exceeded the fuzzer's time limit. Timing each stage showed that parsing
took milliseconds and writing took seconds.

**Change.** `hard_wrap` and `word_wrap` in
`src/bio/db/insdc/feature_table_writer.cr` indexed the `String` by character position.
Crystal does that in constant time for ASCII-only strings and by scanning from the start
otherwise. `word_wrap` also filtered the whole list of break points for every output line.
Both now work on an `Array(Char)`, and `word_wrap` walks the break points forward once. The
block passed to `hard_wrap` now receives the character before the cut instead of an index into
the string. The lines produced are unchanged.

**Measurements.** Writing each fuzz record (parsed with `lenient: true`) with `#output`:

| Record | Before | After |
| --- | ---: | ---: |
| GenBank, iteration 6928 (47 KB) | 3.67 s | 0.003 s |
| EMBL, iteration 1864 (47 KB) | 3.29 s | 0.003 s |
| EMBL, iteration 3637 (51 KB) | 3.77 s | 0.005 s |

**Verification.** All offline specs pass, including the GenBank and EMBL writer round trips.
`bin/fuzz genbank 20000 1` and `bin/fuzz embl 20000 1` report no findings.

## 2026-10-15: INSDC location parser, linear tokenizing

**Problem.** `Bio::Locations.parse` took time quadratic in the number of tokens: 1.8 s for a
location nested 8,192 levels deep, which is rejected after 256 levels, and 4.0 s for a valid
`join` of 16,384 ranges.

**Found by.** The same slow fuzz cases as the writer entry, whose feature locations nested
`complement(` thousands of times. Timing parses of deep and wide locations showed each
doubling of the input quadrupling the time.

**Change.** The tokenizer (`src/bio/location.cr`) converted every token's byte offset to a
character column for error messages. That conversion called `String#ascii_only?`, which in
Crystal 1.21 scans every byte of the string on each call, so tokenizing was O(tokens ×
length). The tokenizer now counts characters as it advances, which gives the same 1-based
columns, non-ASCII text included, at no cost per token.

**Measurements.** Time for `Bio::Locations.parse`:

- **deep**: `complement(` × n, `1..4`, `)` × n, which is rejected for depth.
- **wide**: `join(` followed by `1..2,` × 2n and `3..4)`.

| n | Deep, before | Deep, after | Wide, before | Wide, after |
| ---: | ---: | ---: | ---: | ---: |
| 1,024 | 0.026 s | 0.001 s | 0.075 s | 0.003 s |
| 2,048 | 0.109 s | 0.002 s | 0.226 s | 0.003 s |
| 4,096 | 0.472 s | 0.003 s | 1.02 s | 0.008 s |
| 8,192 | 1.782 s | 0.004 s | 3.962 s | 0.013 s |

A `join` of 8,192 `replace(1,"é")` elements (non-ASCII) parses in 0.009 s.

**Verification.** All offline specs pass, including the location error-column specs. An error
after a non-ASCII character still reports its character column (`join(1..2,é)` gives column
11).
