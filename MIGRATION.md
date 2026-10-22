# Migrating from BioRuby to bio-crystal

bio-crystal ports the observable behavior of BioRuby to Crystal, but not its
API shape: Crystal has no `method_missing`, no `String` subclassing, and no
dynamic formatter lookup, and this project uses typed values, eager errors, and
immutable records throughout. This guide lists the deliberate differences so a
BioRuby user can find the equivalent call and understand the output changes.
It covers the 1.0 core (Phases 1–6).

Read this together with:

- [`LICENSES/coverage.md`](LICENSES/coverage.md) — the audit table: upstream
  test file, local API, Crystal example count, status, and reason for every
  module, plus the per-case detail behind each status.
- [`CONTRACTS.md`](CONTRACTS.md) — the shared coordinate, error, and
  parser/writer rules.
- [`plan.md`](plan.md) — the phase boundaries and the 1.0.0 definition.

## Installing and requiring

```sh
shards install                                # or add to shard.yml
```

```crystal
require "bio-crystal"                 # the whole core
require "bio-crystal/bio/data/codon_table"   # or one module at a time
```

`require "bio-crystal"` replaces `require "bio"`. The per-module paths map for
the most part with a `bio-crystal/` prefix (`require "bio/sequence"` becomes
`require "bio-crystal/bio/sequence"`), though a few are renamed (`bio/db/gff`
becomes `bio-crystal/bio/db/gff3`). A selective require pulls in only what it
needs, which is how the core stays free of runtime dependencies; the full list
is compiled by [`spec/selective_require_spec.cr`](spec/selective_require_spec.cr).

## Status vocabulary

- **adapted** — upstream behavior checked by a Crystal spec restated with
  original test data. Most of the core.
- **adapted (partial)** — the same, with cases still deferred or unsupported.
- **ported** — no upstream test applies; checked against original fixtures and
  the format/service specification.
- **replaced** — a new public API stands in for the BioRuby one.
- **deferred** — planned, not implemented yet.
- **skipped** — deliberately not ported.

## Design principles behind the differences

1. **Values are immutable.** `Bio::Sequence`, `Bio::Sequence::NA`/`AA`,
   `Bio::Feature`, `Bio::Tree`, and `Bio::Alignment` are immutable records.
   There are no `!` methods, no `seq=`, and no `features <<`. A change returns
   a new value: `copy_with(...)`, `with_qualifier(...)`, `push`, `splice`, etc.
2. **Everything is typed.** Parsed fields are `Int32`/`Float64`/enums/records,
   not strings with the type left to convention. A value the input does not
   give is `nil`, never `""`, `0`, or a guessed default.
3. **Errors are eager and typed.** Malformed input raises a `Bio::` error
   (`Bio::ParseError`, `Bio::FormatDetectionError`, `Bio::LocationError`, …) at
   the first problem, with the format, line/byte offset, and entry ID filled
   in, instead of returning a partially parsed object or a bare `RuntimeError`.
   Parsers document their strict/lenient split in `CONTRACTS.md`.
4. **No dynamic dispatch.** Formatters and adapters are registered explicitly;
   there is no `method_missing` fallback. An unknown method is a compile error.
5. **No shell.** External programs are run with argument arrays through
   `Bio::Command`; option strings are never split, and shell escaping helpers
   do not exist.
6. **Coordinates are zero-based and half-open.** Internally every interval is
   a half-open `Bio::Span`; formats that count from one convert at the
   boundary (`Bio::Span.from_one_based`). See `CONTRACTS.md`.

## Cheat sheet: common calls

| BioRuby | bio-crystal | Notes |
| --- | --- | --- |
| `Bio::Sequence::NA.new(s)` | `Bio::Sequence::NA.new(s)` | Same name; normalizes case and strips whitespace. |
| `seq.complement!` | `seq.complement` | Returns a new value; the reverse complement is `reverse_complement`. |
| `seq.subseq(1, 10)` | `seq.subseq(1, 10)` | Positional and zero-based; see `Bio::Sequence::Common`. |
| `seq.translate(frame)` | `seq.translate(frame, table, unknown)` | Table is a `Bio::CodonTable` or its Int32 id. |
| `seq.gc_content` | `seq.gc_content` | Returns `Float64`. |
| `seq.output(:fasta)` | `seq.output(:fasta)` | Formatters registered through `Bio::Sequence::Format`. |
| `seq.seq` / `seq.seq = ...` | `seq.seq` / `seq.copy_with(seq: ...)` | The setter is gone; `copy_with` replaces it. |
| `Bio::FlatFile.open(FastaFormat, path)` | `Bio::FlatFile.open(Bio::FastaFormat, path)` | Same, but detection failures raise typed errors. |
| `entry.entry_id`, `entry.definition` | same | `nil` when the format has no such field. |
| `Bio::Tree` mutators (`!`, `add_node`) | new-value methods | Immutable tree; `tree.to_newick` writes Newick. |
| `Bio::Alignment` mutators (`!`) | new-value methods | `aln.remove_all_gaps`, `aln.normalize`, `aln.convert_match` return new alignments. |
| `Bio::Blast.local(program, db)` | `Bio::Blast::Runner.new(program, db: db)` | BLAST+ programs, not legacy `blastall`. |
| `Bio::Command.query_command` (string) | `Bio::Command.query([program] + args)` | Arguments are an `Array(String)`, never a split string; takes an optional stdin `Input`. |
| `Bio::Command.run` (string) | `Bio::Command.run([program] + args)` | Same, without capturing stdout. |
| `ref.format('genome biol')` | `ref.format(:genome_biol)` | Styles are `Bio::Reference::Style` members; an unknown one does not compile. |
| `ref.bibtex('misc', key, {'url' => false, 'note' => x})` | `ref.bibtex("misc", key, fields: {"note" => x}, omit: {"url"})` | Values are LaTeX-escaped. |

For the exact signature and return type of any call, see the type's API docs
(`crystal docs`).

## Module notes

Each section gives the differences that matter when moving code; the coverage
table links the matching upstream tests and per-case status.

### Data tables

`Bio::NucleicAcid`, `Bio::AminoAcid`, and `Bio::CodonTable` are immutable
modules/classes rather than mutable `NAMES`/`WEIGHT`/`TABLES` hashes. Lookups
raise (`ArgumentError`, `KeyError`) on invalid input; the `?` variants
(`name?`, `CodonTable[id]?`) return `nil`. `CodonTable#translate` is
case-insensitive and treats `U` as `T`; `#with(codon, aa)` returns a modified
copy and never changes a built-in table. The tables follow NCBI `gc.prt`
4.6, so a few codons differ from BioRuby's older copy (for example, code 1 has
no `gtg` start).

### Sequence operations

`Bio::Sequence::NA` and `::AA` are immutable value types, not `String`
subclasses: every operation returns a new value, there are no `!` methods, and
there is no `[]=`/`seq=`; use `copy_with`. `Bio::Sequence` holds the record
fields (`entry_id`, `definition`, `features`, `references`, `dblinks`,
`comments`, quality scores, …) as typed getters; `Bio::Sequence::Common`
supplies `subseq`, `window_search`, `splice`, `size`, and `to_s` to both
residue types. As in BioRuby, `complement` is the reverse complement;
`reverse_complement`, `forward_complement`, and `reverse` are also provided.

### Sequence output formats and adapters

Formatters are registered explicitly and selected by symbol/string
(`seq.output(:fasta)`); there is no `method_missing` lookup and no formatter
guessing. Options are typed constructor arguments, not a trailing hash.

### Locations and features

Positions are zero-based and half-open everywhere. `Bio::Span` is the shared
interval type and `Bio::Location`/`Bio::Locations` build the nested, stranded
location tree that INSDC records express; `Bio::Locations` is not a flattened
one-based list, and `Bio::Span.from_one_based`/`#to_one_based` convert at the
format boundary. `Bio::Feature` and `Bio::Feature::Qualifier` are immutable
(`with_qualifier`); `Bio::Features` is not ported. `Bio::Sequence::DBLink` and
`Bio::Reference` cover database links and references.

### References and genetic maps

`Bio::Reference` is built with named arguments (`Bio::Reference.new(title: ..., year: 2001)`)
rather than a hash; a missing field is `nil`, not `""`, and `volume`, `issue`, and `pubmed`
are `String`s. Its citation styles keep BioRuby's layouts, with these differences: every
field is written on one line with whitespace collapsed, BibTeX and bibitem output is
LaTeX-escaped and rejects unsafe keys, BibTeX leaves missing fields out, EndNote and BibTeX
also write the DOI, and `pubmed_url` is `https://pubmed.ncbi.nlm.nih.gov/<id>/` (or `nil`).
`bibtex` takes `fields:` and `omit:` instead of a hash whose `false` values remove fields.
The `embl` and `rd` styles are not offered: EMBL reference lines come from
`Bio::EMBL::Writer`.

`Bio::Map::ActsLikeMap` and `ActsLikeMarker` keep their mapping lists themselves, so an
including class declares no `mappings_as_map` accessor; the lists are read-only, and
`SimpleMap` attributes are set only by its constructor. Passing a non-map or non-marker is a
compile error rather than a `RuntimeError`. Positions are `Bio::Locations` (zero-based once
parsed) checked against the map's length, `Mapping#<=>` compares the bounds of the whole
location, and `Mapping#==` is identity. `ordered_mappings` is new.

### FlatFile framework and detection

`Bio::FlatFile` streams entries of a known or detected format from a path or
any `IO`, decompresses gzip by magic bytes, and holds only the current entry.
Detection that finds no format, several, or one without an entry class raises
`Bio::FormatDetectionError` rather than guessing; pass the class to `open` to
skip detection. `Bio::FlatFile::Splitter`, `Delimited`, `AutoDetect`,
`Bio::FormatDetector`, and the `Bio::NCBIDB`/`Bio::EMBLDB` bases are the plug-in
points; `Bio::KEGGDB` exists. `BufferedInputStream` is deferred.

### FASTA

`Bio::Fasta::Reader`/`::Writer` read and write FASTA, `.gz` by magic bytes, and
keep each entry's raw header instead of regenerating it as BioRuby does.
`Bio::FastaDefline`, `Bio::FastaNumericFormat`, and `Bio::Fasta::Formatter`
cover defline parsing and formatting; `Bio::Fasta::QualWriter` writes QUAL.

### FASTQ

`Bio::Fastq::Reader`/`::Writer` handle the common encodings; the encoding is an
explicit reader option and is never guessed or defaulted, and bad quality
strings raise instead of silently truncating. `Bio::Fastq::Splitter` and
`::Encoding` are provided.

### GenBank

`Bio::GenBank`, `Bio::GenPept`, `Bio::RefSeq`, and `Bio::DDBJ` parse eagerly
into typed fields; a missing field is `nil`, and qualifiers keep their original
text. `Bio::GenBank::Locus` models the locus line and `Bio::GenBank::Writer`
writes GenBank. Entries are readable and writable through `Bio::FlatFile`.

### EMBL and UniProtKB

`Bio::EMBL` and `Bio::EMBL::Writer` cover the EMBL flat file; `Bio::UniProtKB`
reads UniProtKB, and `Bio::SPTR`, `Bio::SwissProt`, `Bio::TrEMBL`, and
`Bio::UniProt` classify the release. UniProtKB is read-only, and structured
comment (`CC`) topic readers and evidence tags are deferred.

### GFF3

`Bio::GFF3::Reader` reads GFF3 with `Record`, `Block`, `Feature`, `Attribute`,
`Target`, `SequenceRegion`, and `Directive`. GFF1, GFF2, GTF, and the GFF3
writer are deferred.

### Trees and Newick

`Bio::Tree` is an immutable rooted tree of `Tree::Node`/`Tree::Edge`; reshaping
returns a new tree instead of mutating in place. `Bio::Newick::Reader`/
`::Writer` and `Bio::Newick.parse` read and write Newick (`.gz` by magic
bytes); Nexus is deferred.

### Alignments

`Bio::Alignment` is immutable (returning a new alignment for `remove_all_gaps`,
`normalize`, `convert_match`, …) and offers `Row`, `Site`, `Names`, and
`Format`; consensus is a method (`consensus_string`, `consensus_iupac`).
Writers cover ClustalW, FASTA, PHYLIP, GCG MSF, and
MOLPHY; reading alignment files is deferred.

### External programs

`Bio::Command` runs external programs with argument arrays (`Bio::Command.run`,
`Bio::Command::Result`, `Bio::Command::Input`) and raises `Bio::CommandError`
on failure. The shell-escaping helpers, temporary-directory helpers, and HTTP
helpers of BioRuby are not ported — use `Process`, `File.tempname`, and
`HTTP::Client`. `Bio::FlatFile`/`Bio::FlatFileIndex` cover the file indexing
that BioRuby did with `fastacmd`.

### BLAST

`Bio::Blast` uses one report model for every layout (XML, tabular, text) and
returns one report per query (`Bio::Blast.reports`). A field a layout does not
give is `nil`, never a guessed value; spans are zero-based `Bio::Span`s; the
REXML/XMLParser back ends are replaced by the libxml2 streaming reader. The
runner is `Bio::Blast::Runner`, which runs BLAST+ programs and rejects options
it sets itself (`Runner::RESERVED_OPTIONS`); legacy `Bio::Blast.local` (`blastall`)
and `Bio::Blast::NCBIOptions` have no equivalent. RPS-BLAST, bl2seq, remote
searches via the reporter, and WU-BLAST are deferred or skipped.

### PAML

`Bio::PAML` exposes `Control`, `Codeml`, `Baseml`, `Yn00`, `Rates`, `Report`,
and model types with typed values and checked control files; `baseml` and
`yn00` report parsing are new work.

### PHYLIP

`Bio::Phylip::PhylipFormat`, `::AlignmentReader`, `::DistanceMatrixReader`, and
`::DistanceMatrix` are ported with no applicable upstream test and are checked
against PHYLIP 3.697 output.

### MEME and MAST

`Bio::Meme::MotifFile`, `::Motif`, and `::Site` are the MEME model;
`Bio::Meme::Mast` reads MAST reports (`Mast::Report`, `Mast::Hit`). Note that
`Bio::Meme::Motif` is a MEME motif — BioRuby's `Motif` was a MAST hit. The
MEME reader is new.

### EMBOSS

`Bio::EMBOSS` runs EMBOSS programs with argument arrays and typed errors;
`Bio::EMBOSS::PairwiseReport` parses pairwise reports. There are no upstream
tests.

### NCBI E-utilities, PubMed, and MEDLINE

`Bio::NCBI::REST` and its `SearchResult`, `DbInfo`, `DocSum`, `LinkSet`,
`History`, `RateLimiter`, and `Transport` types return typed results instead
of regexp-scanned strings; there are no shortcut modules. `Bio::PubMed` and
`Bio::MEDLINE`/`::Reader` parse PubMed and MEDLINE; the deprecated
`PubMed.search`/`query`/`pmfetch` and class-method forms are unsupported, a
missing MEDLINE field is `nil`, and malformed lines raise instead of folding
into the previous field.

### Flat-file index

`Bio::FlatFileIndex` builds and reads the OBDA `flat/1` layout, readable by
other OBDA tools; only uncompressed regular files can be indexed, and a changed
source raises rather than returning a wrong entry. There is no Berkeley DB
backend; an SQLite-backed index is planned as a separate optional shard.

## Not ported

The statuses below follow [`plan.md`](plan.md) §3 (out of scope for 1.x) and
the Phase 3–6 module tables.

### Deferred (planned for 1.x or later)

- GFF1, GFF2, and GTF parsing; the GFF3 writer (`db/gff.rb`).
- Alignment file readers and the remaining multi-aligners — ClustalW, MAFFT,
  MUSCLE, ProbCons, and T-Coffee — behind a shared `Bio::Alignment::Factory`.
- Nexus and other tree formats beyond Newick.
- The `Bio::PDB` hierarchy and Sanger chromatogram (ABIF/SCF) readers.
- KEGG flat-file modules and KGML; UniProtKB structured `CC` topics and
  evidence tags; a UniProtKB writer.
- RPS-BLAST reports, bl2seq, remote BLAST through the reporter, and WU-BLAST.
- `BufferedInputStream`.

### Replaced

- `Bio::Blast.local` / legacy `blastall` → `Bio::Blast::Runner` (BLAST+).
- `appl/blast/rexml.rb` and XMLParser back ends → the libxml2 streaming reader.
- `io/fastacmd.rb` → `Bio::FlatFileIndex` (and a `blastdbcmd` wrapper later).
- Shell string helpers → `Process`/`Bio::Command` argument arrays.
- `Bio::Sequence::Format` `method_missing` lookup → explicit registration.

### Skipped (not planned)

- `io/flatfile/bdb.rb` (Berkeley DB indexing).
- `io/das.rb` and `io/hinv.rb` (DAS and H-Inv are retired).
- `db/fantom.rb` (the FANTOM XML service is gone).
- Ruby compatibility layers: `compat/features.rb`, `compat/references.rb`,
  `sequence/compat.rb`.
- `Bio::Blast::NCBIOptions` (legacy `blastall` option parsing).
- `Bio::Features` (the mutable feature collection).
- `method_missing`-based conveniences.
- `Bio::Reference#rd` (RD, the Ruby Document format, has no escape syntax).

If you relied on one of these, check [`plan.md`](plan.md) or open an issue
before building on it.

## Getting help

- Coverage and per-case reasons: [`LICENSES/coverage.md`](LICENSES/coverage.md).
- Shared rules for coordinates, errors, parsers, and writers:
  [`CONTRACTS.md`](CONTRACTS.md).
- Worked examples for every supported type: [`examples/`](examples) and the
  API docs from `crystal docs`.
- Upstream provenance and licenses: [`LICENSES/provenance.md`](LICENSES/provenance.md),
  [`NOTICE`](NOTICE).
