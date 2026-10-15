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
