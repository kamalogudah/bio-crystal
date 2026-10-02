# Shared contracts

These rules apply to every bio-crystal type and parser. Later formats (FASTQ, GenBank, EMBL,
GFF, and others) follow them instead of inventing their own. Each section links the API that
implements it; the API docs (`crystal docs`) repeat the details next to the code, and the specs
named below check them.

## Coordinates

Internally, every position is **zero-based** and every interval is **half-open**: `start` is the
index of the first residue, `stop` is one past the last, and `stop - start` is the length. This
matches Crystal's `String` and `Range` indexing. `Bio::Span` holds such an interval, with `Int64`
positions because some assemblies are longer than `Int32::MAX`.

File formats that count differently are converted explicitly, where they are parsed and
written, and nowhere else:

| Format field | Convention | To a `Bio::Span` |
| --- | --- | --- |
| INSDC `a..b`, GFF3 `start`/`end`, SAM/VCF `POS` | one-based, closed | `Span.from_one_based(a, b)` |
| INSDC site `a^a+1` (between two bases) | one-based | `Span.from_one_based(a + 1, a)`, an empty span |
| BED `chromStart`/`chromEnd` | zero-based, half-open | `Span.new(chromStart, chromEnd)` |

`Span#to_one_based` is the exact inverse of `Span.from_one_based`. PDB residue numbers are
author labels with insertion codes, not sequence coordinates. They get their own model and are
never converted to a `Span`.

```crystal
# INSDC "complement(<345..500)"
span = Bio::Span.from_one_based(345, 500, strand: Bio::Strand::Reverse,
  start_fuzziness: Bio::Span::Fuzziness::Before)
span.start        # => 344
span.stop         # => 500
span.size         # => 156
span.to_one_based # => {345, 500}

Bio::Sequence.new("ACGTACGT")[Bio::Span.new(2, 5).to_range].seq # => "GTA"
```

A span also carries what the formats can say about it:

- **Strand**: `Bio::Strand` is `Forward` (`+`), `Reverse` (`-`), `Unstranded` (`.`), or
  `Unknown` (`?`), matching the GFF strand column. INSDC `complement(...)` is `Reverse`.
- **Fuzzy ends**: `start_fuzziness` and `stop_fuzziness` are `Exact`, `Before` (INSDC `<`), or
  `After` (`>`). The coordinate is the bound written in the file.
- **Remote records**: `accession` names the record a span refers to, as in INSDC
  `J00194.1:100..202`; it is `nil` for the record holding the span.
- **Circular molecules**: `Bio::Sequence#topology` is `Linear` or `Circular`. A single span
  always has `start <= stop`, so a feature that crosses the origin is two spans, as INSDC writes
  it: `join(9..10,1..2)` on a 10 bp molecule is
  `[Span.from_one_based(9, 10), Span.from_one_based(1, 2)]`.

### INSDC locations

`Bio::Locations.parse` reads a full INSDC location into a tree that keeps the text's
structure, and `#to_s` writes it back unchanged (spaces and line breaks between tokens are
dropped). The leaves are `Bio::Location`s: a `Bio::Span` plus how INSDC wrote it.

| INSDC | Zero-based span | Notes |
| --- | --- | --- |
| `340..565` | `339...565` | `Location::Kind::Range`; `a..b` needs `a <= b` |
| `467` | `466...467` | `Kind::Base` |
| `123^124` | `123...123` (empty) | `Kind::Site`; only adjacent residues |
| `<1..>888` | `0...888` | `start_fuzziness` `Before`, `stop_fuzziness` `After` |
| `J00194.1:100..202` | `99...202`, `accession` `J00194.1` | remote |
| `complement(x)` | strand `Reverse` | on a `join`/`order`, sets `Locations#complement?` |
| `join(...)`, `order(...)` | one span per leaf | nest to `Locations::MAX_DEPTH` |
| `replace(x,"acgt")` | as `x` | `Location#replacement` is `"acgt"` |

Iterating a `Bio::Locations` yields its leaves in biological order with every `complement`
applied: `complement(join(1..3,7..9))` yields `complement(7..9)`, then `complement(1..3)`.
`spans` gives their spans, which `Bio::Sequence::Common#splice` takes, as it does the
expression itself.

On a circular molecule (`topology: :circular`), `n^1` is the site between the last residue and
the first (the empty span `n...n`), and with `sequence_length:` a range that crosses the origin
is split: `9..2` on 10 bp is `join(9..10,1..2)`. Otherwise a reversed range raises. With
`sequence_length:`, local positions past the end raise.

Malformed or unsupported text raises `Bio::LocationError`, a `Bio::ParseError` with format
`INSDC location`, the `location` text, and the one-based `column` of the offending token:

```
Expected ',' or ')' after a location, found number 3 at column 11 of "join(1..2 3..4)" (format INSDC location)
```

Not supported: within-positions (`(102.110)`, `102.110`), `one-of(...)`, `gap(...)`,
`bond(...)`, `group(...)`, and a `replace` sequence that is not letters only.

Specs: [`coordinates_spec.cr`](spec/bio/coordinates_spec.cr),
[`location_spec.cr`](spec/bio/location_spec.cr).

## Sequence ownership and lifetimes

- `Bio::Sequence`, the strings it holds, and its lists (features, references, quality scores,
  ...) are immutable. Lists are read-only `Slice`s: writing to one raises. The constructor copies
  any list that is not already a read-only `Slice`, so changing the caller's array later does not
  change the record. A record can be kept, shared between fibers, and used as a hash key.
- `Bio::Sequence::NA` and `Bio::Sequence::AA` are immutable values wrapping a `String`, not
  `String` subclasses as in BioRuby. They have no `!` methods; every operation returns a new
  value.
- `seq` and `to_s` return the stored `String` itself; neither copies.
- Slicing and every transformation return a new `Sequence`. A partial slice copies its residues
  and quality scores, so it never keeps a large original alive. Unchanged residues, as in a full-range slice, may be
  shared, which is safe because they are immutable. There are no views yet. When packed storage
  and views arrive (v2), a view will keep its source buffer alive and say so.
- A parser builds each record from its own copies. It may reuse its input and scratch buffers
  for the next record, but records it has returned never change and never refer to those
  buffers. `Bio::Fasta::Reader` keeps one fixed input buffer and the record being built.
- Writers do not keep records after `write` returns, and they do not close or flush the `IO`.

Specs: "ownership" in [`sequence_spec.cr`](spec/bio/sequence_spec.cr), "buffer reuse and
ownership" in [`reader_spec.cr`](spec/bio/db/fasta/reader_spec.cr) (an `IO` overwrites every
buffer it filled before refilling it).

## Format detection

`Bio::FormatDetector` looks at the first bytes of an input (at most `HEAD_SIZE`, 4096) and
returns the name of the only format that matches. Each format registers a matcher when its file
is required. Detection never guesses:

- No match raises `Bio::FormatDetectionError` with empty `candidates`. Its message says whether
  the input was empty and which formats were checked.
- Several matches raise `Bio::FormatDetectionError` listing every match in `candidates`, and
  `ambiguous?` is `true`.
- Detection from an `IO` peeks at its buffer and consumes nothing, so the same `IO` then goes to
  the reader. An `IO` that cannot peek raises `ArgumentError`.
- When the format is known, use its reader directly; readers never run detection. Variants that
  the first bytes cannot settle, such as a FASTQ quality encoding, are never guessed (not even
  from one record) and stay an explicit reader option. Records store decoded quality scores
  with their scale (`Bio::Sequence#quality_score_type`); `Bio::Sequence::QualityScore`
  documents how each FASTQ variant maps them to ASCII.

```crystal
detector = Bio::FormatDetector.default
detector.detect(">seq1\nACGT\n") # => "FASTA"
detector.detect("ID   X\n")      # raises: Unknown input format (checked FASTA)

pir = Bio::FormatDetector.default.register("PIR") { |head| head.size > 3 && head[3] == ';'.ord }
pir.detect(">P1;CRAB\nALPHA CRYSTALLIN\nMDI*\n")
# raises: Ambiguous input format (candidates: FASTA, PIR)
```

Specs: [`format_detector_spec.cr`](spec/bio/format_detector_spec.cr).

## Parser errors, strict and lenient

Parsers are **strict** by default and raise `Bio::ParseError` at the first malformed field. The
error fills in everything known at that point: `format` always; the 1-based `line_number` and
0-based `byte_offset` of the offending byte; and the `entry_id` of the record being parsed once
its header has been read (and is itself readable). `message` repeats the known fields:

```
Invalid sequence character '1' (format FASTA, line 2, byte 5, entry a)
```

A parser that offers **`lenient: true`** logs each such error as a warning, with the
`Bio::ParseError` attached to the `Log` entry, and recovers as its documentation lists. Each
parser documents a strict/lenient table. For FASTA (`Bio::Fasta`, log source `bio.fasta`):

| Malformed input | Strict | Lenient |
| --- | --- | --- |
| Line before the first header | raises | skips the line |
| Invalid byte in a sequence line | raises | drops the byte; one warning per line |
| Header that is not valid UTF-8 | raises | replaces invalid bytes with U+FFFD |

Lenient mode never hides I/O errors and parses well-formed input exactly as strict mode does.

```crystal
Bio::Fasta::Reader.new(IO::Memory.new(">a\nAC1GT\n"), lenient: true).first.seq # => "ACGT"
```

Writers have no lenient mode. They raise `ArgumentError`, before writing anything, for a record
they could not write so that it reads back unchanged.

Specs: "errors" and "lenient mode" in [`reader_spec.cr`](spec/bio/db/fasta/reader_spec.cr).

## Record conversion and what writers preserve

`Bio::DB` is the base class for a parsed entry of a specific format. Its
`to_biosequence : Bio::Sequence` converts the entry to the normalized biological model:

- Residues without line breaks or whitespace, the entry ID, the definition, the topology, and
  whichever of the other `Bio::Sequence` fields the format holds: accessions, versions, dates,
  molecule type, organism and classification, keywords, comments, features, references,
  database links, and quality scores with their scale. Fields the format lacks stay `nil` or
  empty.
- No layout: line width, column alignment, blank lines, and comments are dropped.
- The result owns its data and stays valid after the entry or parser moves on.

Formats whose records are already sequences, like FASTA, yield `Bio::Sequence` directly, and
`Bio::Sequence#to_biosequence` returns itself. Writers accept either.

Each writer lists the fields it preserves. A round trip compares those fields, not bytes; a
byte-exact test exists only where a writer promises it.

| Writer | Preserves | Drops | Byte-exact |
| --- | --- | --- | --- |
| `Bio::Fasta::Writer` | `entry_id`, `definition`, `seq` | `topology` (reads back `Linear`); line width and other layout | stable once written with the same width |

Specs: [`db_spec.cr`](spec/bio/db_spec.cr), [`writer_spec.cr`](spec/bio/db/fasta/writer_spec.cr),
[`round_trip_spec.cr`](spec/bio/db/fasta/round_trip_spec.cr).
