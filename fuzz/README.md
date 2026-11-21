# Fuzzer

`fuzz/fuzz.cr` fuzzes one supported parser at a time. It checks that an input either parses or
fails with a typed error — `Bio::ParseError` (which includes `Bio::LocationError`) or
`Bio::FormatDetectionError` — rather than crashing, raising an unexpected exception, or reading
without bound.

## Build

```sh
crystal build --release fuzz/fuzz.cr -o bin/fuzz
```

## Usage

```sh
bin/fuzz TARGET                    # corpus, then 10,000 mutations (the default)
bin/fuzz TARGET ITERATIONS [SEED]  # corpus, then ITERATIONS mutations
bin/fuzz TARGET --only N [SEED]    # one mutated input, to replay it from its numbers
bin/fuzz TARGET --stress           # the generated adversarial inputs (see below)
bin/fuzz TARGET --replay FILE...   # replay saved inputs
```

`TARGET` is one of `fasta`, `fastq`, `genbank`, `embl`, `gff3`, or `newick`. The run prints a
`parsed`, `rejected`, `unwritable`, and `finding` tally, then exits non-zero if there was any
finding. With `--only`, set `FUZZ_DUMP=1` to write the mutated input to stdout.

## Inputs

- **Corpus**: the seed files in [`corpus/TARGET`](corpus) and the regression cases in
  `spec/fixtures/fuzz/TARGET`, run as they are.
- **Mutations**: structure-aware edits of a random corpus entry — bit flips, byte edits, token
  insertion, line edits and moves, splices from another corpus file, repeated tokens, and number
  replacement. The same corpus, seed, and iteration number produce the same input on every
  platform, so any case can be replayed from its numbers alone. A mutated input is at most 64 KiB.
- **Stress**: inputs no small mutation reaches — one 4 MiB line, millions of empty lines or
  headers, NUL and `0xFF` runs, deep nesting, huge declared sizes, parent cycles, and wide
  polytomies.

Every input runs through each parser mode that applies — strict and lenient, `Bio::FlatFile`, and
auto-detection — and, for the formats that have them, record conversion, feature-location parsing,
splicing, and writing the record back and re-reading it.

## Findings

While an input runs it is written to `fuzz/findings/current-TARGET`, so a crash leaves the input
behind. An input is a **finding** if it raises anything but a typed parse error, or exceeds a time
or heap limit that scales with the input size (a few seconds and a few hundred bytes of heap per
input byte — far above linear behavior, far below quadratic or unbounded). The input is saved to
`fuzz/findings/TARGET-<sha256>.bin`. Minimize a finding and add it to `spec/fixtures/fuzz/TARGET`
as a regression case. `bin/fuzz` and `fuzz/findings/` are git-ignored.

## Status

Mutation fuzzing over the seed corpus reports no findings for any of the six targets. The
adversarial `--stress` inputs also parse or fail with typed errors rather than crashing or reading
without bound. The largest stress case — Newick "deep nesting", a million open and a million close
parentheses — sits at the edge of the time limit, so `--stress` on `newick` can report a
slow-but-bounded finding on a busy or throttled machine.
