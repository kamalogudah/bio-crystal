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
| BLAST HSP `from`/`to` | one-based, closed, `from > to` on a reverse strand or negative frame | `Span.from_one_based(min, max)`, `Strand::Reverse` if `from > to` |
| PAML site (codeml empirical Bayes tables, `rates`) | one-based codon or residue of the analysed alignment | `Span.from_one_based(site, site)` |
| MEME site `Start`, MAST `hit_start`/`hit_end` | one-based, closed, leftmost to rightmost on the given sequence on either strand | `Span.from_one_based(start, end, strand:)` with the `+`/`-` strand, `Unstranded` without one |
| EMBOSS pairwise alignment line positions | one-based, closed; a line of gaps only repeats the previous position (`0` before the first residue) | `Span.from_one_based(first, last)` of the aligned residues |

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

### GFF3 coordinates

`Bio::GFF3::Reader` converts the `start` and `end` columns with `Span.from_one_based` where it
parses a line, and nowhere else: `chr1 . gene 1000 9000 . - .` is the span `999...9000` with
strand `Reverse`. The strand column maps to `Bio::Strand` one to one, and `start` must not
exceed `end`. `##sequence-region` and `Target` coordinates convert the same way. A zero-length
feature (GFF3 writes an insertion site with `start == end`) reads as the base it names.

Specs: [`coordinates_spec.cr`](spec/bio/coordinates_spec.cr),
[`location_spec.cr`](spec/bio/location_spec.cr),
[GFF3 `reader_spec.cr`](spec/bio/db/gff3/reader_spec.cr).

## Features, qualifiers, and database links

`Bio::Feature` is one feature-table entry: a key (`feature`), the INSDC location text
(`position`), and its qualifiers. `Bio::Sequence::DBLink` is a cross-reference to another
database. Both are immutable values; their lists are read-only `Slice`s copied at construction.

| Field | Type | Optional? |
| --- | --- | --- |
| `Feature#feature` | `String` | required |
| `Feature#position` | `String`, INSDC location text | required; parsed on demand |
| `Feature#qualifiers` | `Slice(Feature::Qualifier)` in file order | empty when there are none |
| `Qualifier#qualifier` | `String`, the name without `/` | required |
| `Qualifier#value` | `String?`, unquoted and unescaped | `nil` for `/pseudo`; `""` for `/note=""` |
| `Qualifier#quoted?` | `Bool` | `false` without a value |
| `DBLink#database`, `#id` | `String` | required, never empty (`ArgumentError`) |
| `DBLink#secondary_ids` | `Slice(String)` in record order | empty when there are none; `-` kept |

- **Locations**: `position` keeps the text as written, so a feature whose location the parser
  does not support (`one-of(...)`, within-positions) can still be read, held, and written.
  `Feature#locations` parses it with `Bio::Locations.parse`, giving fuzzy ends, remote
  accessions, and strands; `Bio::Sequence#locations_of(feature)` parses it against the record's
  topology and length, and `Bio::Sequence#splice(feature)` extracts its residues. A feature can
  also be built from a `Bio::Locations`, whose `to_s` becomes `position`.
- **Repeated qualifiers**: nothing is merged or reordered. `#[]?` gives the first value,
  `#values(name)` every non-`nil` value in order, and `#to_h` groups them by name.
- **Quoting** is part of the value's type: INSDC writes most values in quotes but some bare
  (`/codon_start=1`, `/rpt_type=tandem`, `/anticodon=(pos:34..36,aa:Phe)`, `/citation=[1]`).
  `Qualifier::UNQUOTED` lists the bare ones from the INSDC Feature Table Definition, and
  `quoted?` defaults from it. Readers pass what they read, so records that break the convention
  are written back as read. `Qualifier#to_s` writes `/name="value"` with `"` doubled.
- **Conversions**: `Feature#db_xrefs` and `DBLink.from_db_xref` read `/db_xref="db:id"`,
  splitting at the first `:`; `DBLink#to_db_xref` writes it back. `DBLink.parse_embl_dr_line`
  (secondary text kept as one field) and `.parse_uniprot_dr_line` (each `;` a new field) read
  `DR` lines.
- **From GFF3**: `Bio::GFF3::Record#to_feature` and `Bio::GFF3::Feature#to_feature` use the
  type as `feature`, write the span as INSDC text (`a..b`, a single base as `a`,
  `complement(...)` on the reverse strand; the lines of a multi-line feature as one
  `join(...)` in biological order), and add one quoted qualifier per attribute value, in
  order. The source, score, phase, and a `.` or `?` strand stay on the GFF3 record.
- **Through sequence transformations**: features are kept by changes that do not move residues
  (`copy_with`, case changes, `forward_complement`, one-character masks) and dropped by those
  that do (see `Bio::Sequence`). Mapping locations through slices and reverse complements is
  not implemented yet.

### Requirements for the GenBank and EMBL writers (0.3.0)

Recorded here so the Phase 2 writers meet them; each is a writer spec. `Bio::GenBank::Writer`
([`writer_spec.cr`](spec/bio/db/genbank/writer_spec.cr),
[`round_trip_spec.cr`](spec/bio/db/genbank/round_trip_spec.cr)) and `Bio::EMBL::Writer`
([`writer_spec.cr`](spec/bio/db/embl/writer_spec.cr),
[`round_trip_spec.cr`](spec/bio/db/embl/round_trip_spec.cr)) meet them through one shared
feature-table writer, and both readers use one feature-table parser.

1. **Layout.** GenBank feature lines start the key at column 6 and the location and qualifiers
   at column 22; EMBL prefixes every line with `FT   ` and uses the same columns after it.
   Lines are at most 79 (GenBank) or 80 (EMBL) characters, except that a word longer than a
   line is written whole (see 3).
2. **Locations.** Write `position` unchanged, wrapping after a `,` where one fits and never
   before a `/`. Readers join location lines without whitespace (and drop spaces between tokens),
   so `Locations.parse` reads it back the same. Never re-derive it from parsed spans: that would
   drop the text of unsupported syntax.
3. **Qualifiers.** Write them in `qualifiers` order, repeats included, using `Qualifier#to_s`
   (quotes from `quoted?`, `"` doubled, flags as `/name`). Wrap quoted text only at a single
   space (one with no space beside it), dropping that space; a word longer than the line is
   written whole on a longer line, since breaking it would read back with a space. Break
   `/translation` at the line width, and unquoted values after a `,` where possible, never
   before a `/`. A reader joins continuation lines of a quoted value with a space, except
   `/translation`, which it joins without one, and joins unquoted values without one; the
   writer's round-trip spec checks each pair.
4. **Rejecting what cannot be written** (`ArgumentError`, before writing anything): an empty
   key, a key longer than 15 characters or containing whitespace, a qualifier name that is
   empty or contains whitespace, `=`, or `/`, an unquoted value containing whitespace or `"`,
   a value containing a line break or control character, a `/translation` containing
   whitespace or `"`, and a `position` that is empty or contains whitespace other than spaces
   between tokens.
5. **Database links.** EMBL writes each `dblinks` entry as `DR   database; id; secondary.`,
   joining `secondary_ids` with `; `. The UniProtKB reader reads them back with
   `DBLink.parse_uniprot_dr_line`; the EMBL reader uses `.parse_embl_dr_line`, so a link with
   several secondary identifiers reads back from EMBL as one joined identifier, which the EMBL
   writer lists in its preserves table. GenBank writes them on the `DBLINK` line as
   `database: id`, which has no secondary identifiers, so the GenBank writer drops them and
   lists that in its preserves table. `/db_xref` qualifiers stay qualifiers in both formats.
6. **Round trips** compare `feature`, `position`, and the qualifier list (name, value,
   `quoted?`) element by element, and `database`, `id`, and `secondary_ids` of each link.

Specs: [`feature_spec.cr`](spec/bio/feature_spec.cr),
[`dblink_spec.cr`](spec/bio/sequence/dblink_spec.cr),
[GFF3 `feature_spec.cr`](spec/bio/db/gff3/feature_spec.cr).

## References and citation formats

`Bio::Reference` is an immutable bibliographic record: every field is optional (`nil`, or an
empty read-only `Slice` for lists) and kept as the record wrote it. It writes itself as a
citation with `format(style)` or the method of each `Reference::Style`: `general`, `endnote`,
`bibitem`, `bibtex`, `nature`, `science`, `genome_biol`, `current`, `genome_res`, `nar`,
`trends`, and `cell`, the layouts of BioRuby's `Bio::Reference`.

- **Fields written.** Each method's documentation lists the fields it writes; the others are
  left out of that style. `endnote` and `bibtex` also write the DOI (`%R`, `doi`) and, without
  a `url`, the `pubmed_url` (`https://pubmed.ncbi.nlm.nih.gov/<id>/`). A missing field is an
  empty string in the plain-text styles, as in BioRuby, and has no tag or field in EndNote and
  BibTeX.
- **One line per field.** Every value is written with each run of whitespace, line breaks, and
  control characters as one space, trimmed; blank authors are left out. No field can start an
  EndNote tag line or end a BibTeX field.
- **LaTeX.** `bibtex` and `bibitem` escape `\ { } & % $ # _ ~ ^` (braces as
  `\textbraceleft{}`/`\textbraceright{}`, so they always balance for BibTeX), put an author
  whose name contains the word `and` in braces, and join a page range with `--`. `url` and
  `doi` are written as they are, apart from percent-encoding braces, backslashes, whitespace,
  and control characters, because BibTeX tools read them verbatim.
- **Rejected input** (`ArgumentError`): a citation key that is empty or has whitespace or one
  of `,{}()"#%'=\~` (including the default `PMID:<id>`), and a BibTeX entry type or field name
  that is not a letter followed by letters, digits, `_`, or `-`.

Specs: [`reference_spec.cr`](spec/bio/reference_spec.cr),
[`annotations_spec.cr`](spec/bio/annotations_spec.cr).

## Genetic maps

`Bio::Map` places markers on maps. A class that includes `Bio::Map::ActsLikeMap` is a map and
one that includes `ActsLikeMarker` is a marker (a class can be both); `SimpleMap` and `Marker`
are ready-made ones. Only classes can include them, since mappings refer to their map and
marker by identity.

- **Mappings.** `add_mapping_as_map(marker, location)` and `add_mapping_as_marker(map,
  location)` add one immutable `Mapping` to both sides, unless the same map, marker, and equal
  location are already mapped. The lists (`mappings_as_map`, `mappings_as_marker`) are
  read-only copies in insertion order.
- **Coordinates.** A position is a `Bio::Locations` in the map's units, given as INSDC text or
  a parsed value, or `nil` for an unplaced marker. Positions are whole units, zero-based and
  half-open once parsed, like every location. Malformed text raises `Bio::LocationError`; a
  remote position or one that ends past `map_length` (`SimpleMap#length`; `nil` means no
  limit) raises `ArgumentError`. Either way nothing is added.
- **Ordering.** `Mapping#<=>` compares the start, then the end, of the location's bounds, so a
  `join` sorts by its leftmost part and strand is ignored. Comparing mappings on different
  maps, or an unplaced one, raises `ArgumentError`. `==` and `hash` are identity: two markers
  at one position are distinct mappings with `<=>` giving `0`. `ordered_mappings` sorts a map's
  placed mappings by position, ties in insertion order, then the unplaced ones.

Specs: [`map_spec.cr`](spec/bio/map_spec.cr).

## Trees

`Bio::Tree` is the tree model that Newick reading and writing use and that Nexus reading will
target. Phase 4 added tree algorithms, the `rooted` field, and Newick/NHX output; it kept the
fields and rules of 0.4.0 below, and later additions must too.

| Type | Field | Type | Optional? |
| --- | --- | --- | --- |
| `Tree::Node` | `name` | `String?` | `nil` without a label; `""` for Newick `''` |
| | `support` | `Float64?`, finite | `nil` when not given |
| | `nhx` | `Slice({String, String})`, in order | empty when there are none |
| | `comments` | `Slice(String)`, brackets removed, in order | empty when there are none |
| `Tree::Edge` | `parent`, `child` | `Tree::Node` | required; never the same node |
| | `distance` | `Float64?`, finite, may be negative | `nil` when unknown, which differs from `0.0` |
| `Tree` | `root` | `Tree::Node` | required |
| | `root_distance` | `Float64?` | the length written above the root (`(a,b):0.1;`) |
| | `rooted` | `Bool?` | `true` for Newick `[&R]`, `false` for `[&U]`, `nil` when not said |
| | `nodes`, `edges` | read-only `Slice`s in preorder | `edges` empty for a single node |

- **Structure lives in the tree.** A node holds only its own data and has identity: `==` and
  `hash` are the object's, so two leaves named `a` are two nodes. One node may belong to
  several trees, so a subtree or a rerooted tree can reuse nodes. Nodes, edges, and trees are
  immutable; operations that change a tree's shape return a new `Tree`.
- **Always rooted.** A tree has one root, every other node has exactly one parent, and every
  node is reachable from the root; `Tree.new` raises `ArgumentError` otherwise. Newick writes
  an unrooted tree as a root with three or more children, and that is how it is held. `rooted`
  records only what the source said; no method guesses it from the shape or changes behaviour
  because of it. `unroot` turns a two-child root into a three-child one and sets it `false`.
- **Order.** Children keep the order of their edges (for Newick, the order in the text).
  `nodes`, `each`, `leaves`, and `descendants` are in preorder, `postorder` children first.
  Building, reading, and traversing are iterative, so depth is limited by memory, not by
  the call stack.
- **Queries.** `parent`, `parent_edge`, `children`, `child_edges`, `leaf?`, `depth`,
  `ancestors` (parent first), `descendants`, `leaves` (all, or of one clade, a leaf being its
  own), `adjacent_nodes` (parent first) and `degree`, `edge(a, b)` (either direction),
  `lowest_common_ancestor` (of two nodes or a list; a node is its own ancestor), `path(a, b)`
  (through the lowest common ancestor), `distance(a, b)`, `total_distance`, `distance_matrix`
  (by default of the leaves), `adjacency_matrix` (by default of every node; edges, or a block's
  value per edge), and `node_named`. A node from another tree raises `KeyError`. None of them
  exposes the reader.
- **Missing lengths.** A `nil` length is unknown, never zero: `distance`, `total_distance`,
  and `distance_matrix` give `nil` where a branch they need has none, and where two branches
  are joined into one the result is their sum, or `nil` if either is unknown. (BioRuby counts
  an unknown length as zero.) A `nil` `root_distance` means no branch is written above the
  root, so it adds nothing.
- **New trees.** `subtree(node)` (the clade), `subtree(nodes)` (a connected set; a
  disconnected one raises `ArgumentError`), `subtree_with_all_paths(nodes)` (rooted at their
  lowest common ancestor), `remove_nonsense_nodes` (drops single-child nodes, including a
  single-child root), and `unroot` return new trees that share nodes and unchanged edges with
  the old one. A subtree's `root_distance` is the branch above its root. Children keep their
  order; removed nodes' names, support, and annotations are dropped.
- **Support and annotations.** `support` is whatever the source gives (a bootstrap count or a
  posterior probability) and is never guessed from labels: Newick internal labels are names
  unless the reader is given `internal_labels: :support`. NHX tags of the branch above a node
  (`L`, `W`) are kept with the node's own tags in `nhx`.

### Newick output

`Bio::Newick::Writer`, `Tree#to_newick`, `#to_nhx`, and `#output(:newick | :nhx)` write one
tree per line ending in `;`.

- **Round trip.** By default the reader reads what the writer writes into an equal tree: the
  same shape, child order, names, branch lengths (bit for bit, shortest decimal form, no
  trailing `.0`), `root_distance`, support, NHX tags, comments, and `rooted`. Node identity is
  not kept. Labels are written unquoted where possible (spaces as `_`), otherwise quoted.
- **Support.** `support:` places it: `:molphy` (`a:0.5[98]`, default), `:label` (`(a,b)98`, read
  back with `internal_labels: :support`), `:nhx` (`[&&NHX:B=98]`), or `:none`.
- **Strict.** Anything the reader could not read back unchanged raises `ArgumentError` before
  any output: a lone node with nothing to write, a comment that would read as support, NHX, or
  rooting or has unbalanced brackets, an NHX tag holding `:`, `[`, `]` (or a key holding `=` or
  whitespace), a `B` tag that is not the node's support, or a named internal node with
  `support: :label`.
- **NHX.** Tags are text pairs kept in order. Typed fields (`S`, `T`, `E`, `D`, `L`, `W`) are
  not interpreted, branch tags stay with the node below the branch, and BEAST/FigTree
  `[&key=value]` annotations are kept as raw comments; see the `Bio::Newick` docs.

Specs: [`tree_spec.cr`](spec/bio/tree_spec.cr),
[Newick `reader_spec.cr`](spec/bio/db/newick/reader_spec.cr),
[Newick `writer_spec.cr`](spec/bio/db/newick/writer_spec.cr).

## Alignments

`Bio::Alignment` is the multiple alignment model that the writers below use now and that
alignment readers (Phase 5) will build. It is immutable: every operation returns a new
alignment with the same settings.

| Field | Type | Notes |
| --- | --- | --- |
| `rows` | read-only `Slice(Alignment::Row)`, in the order given | each `Row` has a `name : String` and `seq : String` |
| `alphabet` | `Alphabet?` (`Nucleotide`, `Protein`) | from `NA`-only or `AA`-only input, or `alphabet:`; else `nil` |
| `gap_symbols` | `String?` | `nil` means every printable ASCII symbol that is not a letter |
| `gap_char` | `Char`, a gap symbol | written where the alignment adds a gap; `-` by default |
| `missing_char` | `Char`, printable ASCII | written where a consensus has no answer; `?` by default |

- **Input.** Rows are built from `String`, `Bio::Sequence`, `Bio::Sequence::NA`, and
  `Bio::Sequence::AA` values, from a list or from `{name, value}` pairs. Residues are kept as the
  value holds them (an `NA` is lower case, an `AA` upper case) and must be printable ASCII
  (`!` to `~`); anything else raises `ArgumentError`. Positions count bytes from 0.
- **Names.** Names are unique. A `Bio::Sequence` is named by its `definition`, then its
  `entry_id`. A row without a name, or with one already taken, gets the next free serial
  number (`"0"`, `"1"`, ...) counting from at least its own index, as BioRuby's `store` does.
- **Lengths.** Rows may differ in length and are never padded or cut when built. `length` is
  the longest row's length, and `aligned?` tells whether every row has it. Past the end of a
  shorter row, the row reads as `gap_char` in sites, consensus, match lines, `lstrip`/`rstrip`,
  and every writer except FASTA. `normalize` pads rows explicitly. Slices take alignment
  columns; a row shorter than a slice gives the part it has, which may be `""`.
- **Gaps.** `gap?` decides what is a gap. `remove_all_gaps` deletes gaps from every row,
  `lstrip`/`rstrip`/`strip` drop all-gap columns at either end (interior all-gap columns stay),
  and a consensus treats gaps as `GapMode` says: `Count` (as residues), `Propagate` (any gap
  makes the column a gap), or `Ignore` (left out; an all-gap column gives `gap_char`).
- **Out of range.** `site` and `slice` raise `IndexError` outside the alignment; thresholds
  outside 0 to 1 and invalid symbols raise `ArgumentError`.
- **Writers.** Each format registers itself in `Bio::Alignment::Format` when its file is
  required (`bio-crystal/bio/alignment/clustal`, `fasta`, `phylip`, `msf`, `molphy`), so
  requiring the model alone loads none. A writer raises `ArgumentError` before writing for
  input its format cannot hold: no rows or no columns (except FASTA), or invalid options.

Specs: [`alignment_spec.cr`](spec/bio/alignment_spec.cr),
[`site_spec.cr`](spec/bio/alignment/site_spec.cr),
[`writers_spec.cr`](spec/bio/alignment/writers_spec.cr).

## External programs

Every wrapper that runs a program (local BLAST, PAML, MAST, EMBOSS, and the other Phase 5
applications) goes through `Bio::Command`, so these rules hold for all of them:

- **No shell.** A command is the program and its arguments as an array. Each element is
  passed as one literal argument; nothing is quoted, expanded, globbed, or split. The program
  is a path or a name looked up in the parent's `PATH`. Wrappers build argument arrays and
  never accept a command-line string.
- **Streams.** Standard input is the null device unless `input:` gives a `String`, `Bytes`, or
  `IO`. What the program does not read is discarded, and once it exits the runner stops
  waiting for input, so an `IO` that never ends cannot hang a run; the caller's `IO` is never
  closed. Standard error is
  always captured. Standard output is captured, or streamed to a block; output the block does
  not read is discarded. All three are serviced concurrently, so no pipe can fill and block.
- **Failure.** A program that cannot be started (missing, not executable, missing working
  directory), exits nonzero, or is killed by a signal raises `Bio::CommandError` with the
  command, `exit_status` or `signal`, and `stderr`; start failures keep the OS error as
  `cause`. `check: false` returns the failed `Result` instead. If a streaming block raises,
  the program is killed and reaped before the exception propagates.
- **Timeouts.** With `timeout:`, a program still running is sent `SIGTERM`, then `SIGKILL`
  after `kill_after:` (5 seconds by default), and `Bio::CommandError#timed_out?` is raised
  whatever `check:` says. If programs it started keep its output open, the runner closes the
  pipes after another `kill_after:` and returns; it does not kill them (no process groups).
- **Tests.** Specs run the scripts in `spec/support/command/`; a wrapper's default specs use
  recorded reports or stub programs, never the real tool.

Specs: [`command_spec.cr`](spec/bio/command_spec.cr).

## BLAST reports

`Bio::Blast` reads BLAST reports into one model whatever the layout: `Report` (one query) →
`Iteration` (a search; one per PSI-BLAST round) → `Hit` → `Hsp`. Its lists are read-only
`Slice`s.

- **Readers.** `TextReader` (`-outfmt 0`), `TabularReader` (`-outfmt 6`/`7`, legacy `-m 8`/`9`),
  and `XMLReader` (`-outfmt 5`) stream one report per query, holding only the report being
  read, and follow the "Streaming flat files" rules for gzip, `max_line_size`, and closing.
  `Bio::Blast.reader`/`.open`/`.reports` detect the layout from the first bytes
  (`Bio::Blast.detect`); BLAST is not registered with `Bio::FormatDetector`.
- **libxml2.** `XMLReader` is in `bio-crystal/bio/blast/xml`, not in `require "bio-crystal"`,
  because requiring `xml` links libxml2 into every program. Requiring it registers XML with
  `Bio::Blast.reader`; without it, XML input raises `ArgumentError` naming the require. It never
  loads external DTDs or entities.
- **Coordinates.** `Hsp#query_from`/`query_to`/`hit_from`/`hit_to` are BLAST's one-based
  coordinates in alignment order (`from > to` on a reverse strand or negative frame), as text and
  tabular reports write them; `XMLReader` swaps the low-to-high pairs XML writes for negative
  translated frames. `Hsp#query_span` and `#hit_span` are the zero-based `Bio::Span`s (see the
  table above). The same search gives the same values in every layout.
- **Missing fields are `nil`.** A layout that does not state a field leaves it `nil`, never a
  value guessed from another field: text reports have no query identifier, tabular reports no
  parameters or statistics. Frames are kept as written (XML writes `0` for proteins, tabular
  `1`, text nothing).
- **Errors.** The readers are strict and have no lenient mode: a report has no record
  boundary to resynchronise on. Malformed input raises `Bio::ParseError` with format
  `BLAST text`, `BLAST tabular`, or `BLAST XML`, the line (and byte, for text and tabular), and
  the query being read as `entry_id`. Lines a text report adds that the reader does not use are
  skipped; anything it uses is checked.
- **Runner.** `Bio::Blast::Runner` builds a BLAST+ command as an argument array and runs it
  through `Bio::Command` (see "External programs"), with the query on standard input, and
  parses standard output as it is written. A failed run raises `Bio::CommandError`, which wins
  over a `Bio::ParseError` of its partial output.

Specs: [`blast_spec.cr`](spec/bio/blast_spec.cr), [`text_spec.cr`](spec/bio/blast/text_spec.cr),
[`tabular_spec.cr`](spec/bio/blast/tabular_spec.cr), [`xml_spec.cr`](spec/bio/blast/xml_spec.cr),
[`runner_spec.cr`](spec/bio/blast/runner_spec.cr), [`bioruby_spec.cr`](spec/bio/blast/bioruby_spec.cr).

## Program reports: PAML, PHYLIP, MEME/MAST, EMBOSS

`Bio::PAML`, `Bio::Phylip`, `Bio::Meme`, and `Bio::EMBOSS` read the reports these programs
write. Each parser has a typed model; none needs the program installed.

- **Models.** A value the report does not print is `nil`, never a default: codeml's `kappa` of an
  amino acid model, `omega` of a site-class model, MAST's `score` in MAST 4 lists. Numbers are
  `Float64` or `Int32`; PAML's `nan` and `-1` "not estimable" values are kept as printed.
- **Reading.** Report parsers take the text or an `IO` and hold the report in memory, since the
  programs write each report whole. The PHYLIP readers stream one data set or matrix at a time
  (`AlignmentReader`, `DistanceMatrixReader`), so bootstrap files of any size stay bounded by
  one replicate, and take `max_line_size`. Input must be UTF-8.
- **Errors.** Parsers are strict and have no lenient mode. Malformed input raises
  `Bio::ParseError` with the format (`PAML codeml`, `PAML baseml`, `PAML yn00`, `PAML rates`,
  `PAML control`, `PHYLIP`, `PHYLIP distance`, `MEME`, `MAST`, `EMBOSS pair`), the line and byte
  offset, and the record (taxon, motif, sequence) as `entry_id` when known. Positions a report
  prints are checked against what they count (EMBOSS line positions against residues, PHYLIP
  rows against the header length, MEME sites against the motif width).
- **Coordinates.** Each parser keeps the program's one-based numbers in its fields and offers
  the zero-based `Bio::Span` (see the table above). PHYLIP names are strict 10-character fields by
  default (`Bio::Phylip::Names::Relaxed` reads them to the first whitespace); PHYLIP site numbers
  are one-based and a `Bio::Alignment` counts columns from 0. MEME prints sites in the motif's
  orientation, reverse complemented on `-`, at the same leftmost position as on `+`.
- **Control files.** `Bio::PAML::Control` writes `key = value` lines in the order options were
  set. Keys are a letter and then letters, digits, or `_`; string values are one word without
  whitespace, control characters, `*` (PAML's comment), or `=`; floats must be finite; lists are
  numbers. Anything else raises `ArgumentError`, so no value can add an option or hide one.
- **Runners.** `Bio::PAML::Codeml`, `Baseml`, and `Yn00` write the control file, alignment
  (PAML's sequential format), and tree into a new temporary directory, run the program there with
  the control file as its only argument, and remove the directory; `Bio::Meme::Mast` and
  `Bio::EMBOSS` pass files and options as arguments and parse standard output. All go through
  `Bio::Command` (see "External programs"); reserved options and file names starting with `-`
  raise `ArgumentError`. Their specs run the stub programs in `spec/support/command/`. PHYLIP and
  MEME have no runner: PHYLIP programs take their options as menu answers, and MEME writes a
  directory of reports.

Specs: [`paml_spec.cr`](spec/bio/paml_spec.cr), [`paml/bioruby_spec.cr`](spec/bio/paml/bioruby_spec.cr),
[`paml/runner_spec.cr`](spec/bio/paml/runner_spec.cr), [`phylip_spec.cr`](spec/bio/phylip_spec.cr),
[`meme_spec.cr`](spec/bio/meme_spec.cr), [`emboss_spec.cr`](spec/bio/emboss_spec.cr).

## Remote services: NCBI E-utilities

`Bio::NCBI::REST` is the E-utilities client and `Bio::PubMed` builds on it. Both are separate
requires (`bio-crystal/bio/ncbi`, `bio-crystal/bio/pubmed`), not part of `require
"bio-crystal"`, because `HTTP::Client` links OpenSSL and the responses are read with libxml2.
Later web clients (TogoWS, EBI dbfetch) follow the same rules.

- **Requests.** Every request is a form-encoded POST carrying `tool`, `email` (when known), and
  `api_key` (when set); defaults come from `Bio::NCBI.default_email`/`default_tool`/
  `default_api_key`, which read `NCBI_EMAIL` and `NCBI_API_KEY` at startup. Options without a
  keyword argument go in `params:`; a key the method sets itself raises `ArgumentError`. ID lists
  are sent in batches and an empty list sends nothing.
- **Rate limit.** 3 requests per second without an API key and 10 with one, through a
  `RateLimiter` shared by every client in the process that uses the same key, so concurrent
  fibers stay within NCBI's limit together. Retries wait for it too.
- **Retries.** No response (`Bio::NCBI::Transport::Error`) and HTTP 429, 500, 502, 503, and 504
  are retried `max_retries` times (3), waiting `Retry-After` seconds when sent, else
  `retry_delay` (1 s) doubled per attempt, capped at `max_retry_delay` (1 min). Other statuses
  are not retried.
- **Errors.** A failed request raises `Bio::NetworkError` with `url` (the request as a URL,
  `api_key` redacted, values over 100 characters shortened), `status_code` (`nil` without a
  response, 200 for an `<ERROR>` NCBI reports in a successful XML response), `server_message`
  (the JSON `error`, the `<ERROR>` texts, or the start of an HTML page), `attempts`, and the
  transport error as `cause`. ESummary logs the IDs it has no summary for as warnings on
  `bio.ncbi` and raises only when it returns no summary at all. A response that is not the
  expected XML raises `Bio::ParseError` with format `E-utilities XML`; external DTDs are never
  loaded.
- **Results.** Typed values (`SearchResult`, `DbInfo`, `DocSum`, `LinkSet`, `History`); IDs are
  strings. A `History` names its database, and passing it with another raises `ArgumentError`.
- **MEDLINE.** `Bio::MEDLINE` (in `require "bio-crystal"`) reads the MEDLINE display format
  strictly: a line that is neither a `TAG - value` field nor an indented continuation raises
  `Bio::ParseError` with format `MEDLINE`, the line number, and the PMID. Missing fields are
  `nil` or empty arrays. `Bio::MEDLINE::Reader` streams blank-line separated records.
- **Tests.** The default specs never reach NCBI: `ReplayTransport` replays the responses in
  `spec/fixtures/eutils` (recorded by its `record.sh`) and checks each request's form, and
  `FakeClock` checks rate limits and backoff without sleeping. Live specs use `network_it`.

Specs: [`ncbi/rest_spec.cr`](spec/bio/ncbi/rest_spec.cr), [`pubmed_spec.cr`](spec/bio/pubmed_spec.cr),
[`db/medline_spec.cr`](spec/bio/db/medline_spec.cr).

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
  documents how each FASTQ variant maps them to ASCII. `Bio::Fastq::Reader` and
  `Bio::Fastq::Writer` require a `Bio::Fastq::Encoding`; `"FASTQ"` detection names no variant,
  and its `Bio::Fastq` entries decode nothing until given one. A numeric QUAL file does not
  name its scale, so its records have none until the caller sets one.
- FASTA and numeric QUAL both start with `>`; the first data line tells them apart (residues
  for `"FASTA"`, a number for `"QUAL"`). Input whose first record has no data is FASTA.
  `"FASTQ"` starts with `@` followed by a line of residues, a `+` line, or a blank line, so
  SAM headers (`@HD`, then another `@` line) do not match.
- `"GenBank"` and `"GenPept"` start with a `LOCUS` line; the unit after its length tells them
  apart (`bp` or `rc` for GenBank, `aa` for GenPept), so they never both match.
- `"EMBL"` and `"UniProtKB"` start with an `ID` line ending in the length; its unit tells them
  apart (`BP` for EMBL, `AA` for UniProtKB).
- `"GFF3"` starts with `##gff-version 3` (or `3.x`); other versions, such as GFF2, do not match.
  A GFF3 file is one annotation set rather than a stream of entries, so it has no
  `Bio::FlatFile` entry class: `Bio::FlatFile.auto` raises `Bio::FormatDetectionError` naming
  it, and `Bio::GFF3::Reader` reads it.
- Newick is not registered: a tree starts with `(`, which says too little about the input.
  `Bio::Newick::Reader` reads it.

```crystal
detector = Bio::FormatDetector.default
detector.detect(">seq1\nACGT\n") # => "FASTA"
detector.detect("ID   X\n")      # raises: Unknown input format (checked FASTA)

pir = Bio::FormatDetector.default.register("PIR") { |head| head.size > 3 && head[3] == ';'.ord }
pir.detect(">P1;CRAB\nALPHA CRYSTALLIN\nMDI*\n")
# raises: Ambiguous input format (candidates: FASTA, PIR)
```

Specs: [`format_detector_spec.cr`](spec/bio/format_detector_spec.cr).

## Streaming flat files

`Bio::FlatFile` reads entries of any registered format, one at a time, from any `IO`.

- **Explicit or detected.** `Bio::FlatFile.open(Bio::FastaFormat, path_or_io)` reads a known
  format and never runs detection, so it also reads input that detection finds ambiguous.
  `Bio::FlatFile.auto(path_or_io)` detects the format with `Bio::FormatDetector` (see above)
  and returns `Bio::DB` entries; unknown or ambiguous input, or a detected format with no
  registered entry class, raises `Bio::FormatDetectionError`. `.foreach` yields entries and
  `.detect` names the format. Detection reads its head through the reader's own buffer, so
  pipes, sockets, and gzip streams need no `IO#peek`.
- **Entry classes.** A format is a `Bio::DB` subclass with two class methods,
  `flat_file_splitter` (a new `Bio::FlatFile::Splitter`) and
  `from_flat_file(entry : RawEntry, *, lenient : Bool)`. Registering it with
  `Bio::FlatFile::AutoDetect.register(name, klass)`, under the name of its detector, makes
  `.auto` find it. `Bio::FastaFormat` is the first.
- **Splitters** cut the input into raw entries. `Bio::FlatFile::Delimited` splits at header
  lines (FASTA `>`), terminator lines (`//`), or both; formats whose boundaries are not line
  prefixes (FASTQ, binary formats) subclass `Splitter`. `Bio::Fastq::Splitter` is the first: a
  wrapped quality line may begin with `@`, so it counts quality characters against residues.
- **Gzip** is recognised by its magic bytes (`1f 8b`), not by file name, and decompressed as it
  is read, concatenated members included. `gzip: true` or `false` overrides the check.
  Positions in errors and entries count decompressed bytes.
- **Bounded memory.** A reader holds one fixed `Buffer` (64 KiB) and the entry being parsed,
  never seeks, and never reads the whole input; `max_entry_size:` on a splitter caps one entry
  and raises `Bio::ParseError` in both modes when exceeded, even inside a single line.
- **Buffer ownership.** A splitter reuses one scratch buffer. `RawEntry#bytes` is a read-only
  view of it, valid until the next entry is read; `RawEntry#to_s` and `Reader#entry_raw` copy.
  Parsed entries copy what they keep and stay valid after the reader moves on.
- **Closing.** Path forms and block forms close what they opened. Readers over a caller's
  `IO` close a decompressing wrapper they created but leave the `IO` open unless
  `sync_close: true`.
- **Errors.** Splitters and parsers follow the strict/lenient rules below, with positions in
  the whole input. `Delimited` logs to `bio.flat_file` unless given another log
  (`Bio::FastaFormat` uses `bio.fasta`):

| Malformed input (`Delimited`) | Strict | Lenient |
| --- | --- | --- |
| Non-blank line where an entry should start with the header | raises | skips the line |
| A terminator line with no entry before it | raises | skips the line |
| Input ends inside an entry before its terminator | raises | returns the entry |
| A header line inside an entry before its terminator | raises | ends the entry there |
| Entry larger than `max_entry_size` | raises | raises |

### Tagged entry bases

`Bio::NCBIDB` (GenBank-style, with `Bio::KEGGDB` defaulting to a 12-column tag) and
`Bio::EMBLDB` (two-letter line codes) split an entry's text into tagged fields for format
classes to build on: `tags`, `exists?`, `fields(tag)` (each occurrence), `get(tag)` (all,
joined), `fetch(tag, skip)` (tag column removed, whitespace collapsed), `field_lines(tag)`, and
NCBI `subfields`. Repeated tags are kept in order. The `//` terminator and blank lines belong to
no field; EMBL `XX` lines end a field and reference codes (`RN`, `RA`, ...) count as `R`. Text
that belongs to no field raises `Bio::ParseError` at its position. Formats built on them
(`Bio::GenBank`, `Bio::GenPept`) find where each field starts in the input, so their errors
inside a field carry its line and byte offset too. `Bio::EMBL` and `Bio::UniProtKB` do the same
on `Bio::EMBLDB`; since UniProtKB writes no `XX` lines, consecutive references share one `R`
field and are split at each `RN` line.

Specs: [`flat_file_spec.cr`](spec/bio/io/flat_file_spec.cr),
[`splitter_spec.cr`](spec/bio/io/flat_file/splitter_spec.cr),
[`buffer_spec.cr`](spec/bio/io/flat_file/buffer_spec.cr),
[`tagged_spec.cr`](spec/bio/db/tagged_spec.cr),
[`format_spec.cr`](spec/bio/db/fasta/format_spec.cr).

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

`Bio::Fastq`, `Bio::GenBank`, `Bio::EMBL`, `Bio::UniProtKB`, and `Bio::GFF3` document their own
tables in the same form; GenBank's covers LOCUS lines, feature tables, references, DBLINK items, and sequence
lines, and EMBL's the `ID`, `DT`, reference, `DR`, feature, `SQ`, and sequence lines, including
residue counts and both declared lengths. GFF3's covers each column, attributes, `%` escapes,
directives, multi-line features, and `Parent` links; its entry ID is the line's `ID`, and the
embedded `##FASTA` section reports `Bio::Fasta` errors with positions in the whole file.
`Bio::Newick::Reader` has no lenient mode: a tree is one nested expression with nothing to
resynchronise on, so every malformed tree raises, with the line and byte offset of the
offending byte (or of the opening quote or bracket that is never closed). The BLAST readers
have none either (see "BLAST reports").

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
- A format with scores but no residues (numeric QUAL) gives a *scores-only* record: empty
  `seq` and its `quality_scores`. It is the one exception to "one score per residue";
  `Bio::FastaNumericFormat#apply_to` pairs the scores with their FASTA record.

Formats whose records are already sequences, like FASTA, yield `Bio::Sequence` directly, and
`Bio::Sequence#to_biosequence` returns itself. Writers accept either.

`Bio::FastaFormat#to_biosequence` keeps the header's first word as `entry_id` and the whole
header as `definition`, as `Bio::Fasta::Reader` does, and adds what `Bio::FastaDefline` reads
from the header: `primary_accession`, `secondary_accessions`, and an NCBI GI number as
`DBLink("GI", gi)` in `other_seqids`. Headers without them give the reader's record unchanged.

Each writer lists the fields it preserves. A round trip compares those fields, not bytes; a
byte-exact test exists only where a writer promises it.

`Bio::GenBank#to_biosequence` (and `Bio::GenPept`'s) fills every `Bio::Sequence` field a
GenBank entry holds; the `SOURCE` common name, `CONTIG`, `DBSOURCE`, reference `CONSRTM`, and
other fields with no `Bio::Sequence` counterpart stay on the entry (`#common_name`, `#contig`,
`get`, ...). Through `Bio::GenBank::Writer`, a parse → `to_biosequence` → write → parse round
trip gives back an equal record.

| Writer | Preserves | Drops | Byte-exact |
| --- | --- | --- | --- |
| `Bio::Fasta::Writer` | `entry_id`, `definition`, `seq` | `topology` (reads back `Linear`); line width and other layout | stable once written with the same width |
| `"fasta"` output format (`Bio::Fasta::Formatter`) | same as `Bio::Fasta::Writer` | same | same bytes as `Bio::Fasta::Writer` with the same width |
| `"raw"` output format | `seq` | everything else; no newline | yes |
| `Bio::Fasta::QualWriter`, `"fasta_numeric"` output format | the header as for FASTA, `quality_scores` | `seq`, `quality_score_type`, layout | stable once written with the same width |
| `"qual"` output format | as `"fasta_numeric"`, with scores converted to Phred when their scale is known | as `"fasta_numeric"` | as `"fasta_numeric"` |
| `Bio::GenBank::Writer`, `"genbank"` output format | `seq`, `entry_id`, `definition`, `topology`, `strandedness`, `division`, `date_modified`, accessions, `sequence_version`, the GI number in `other_seqids`, `keywords`, `species`, `classification`, `comments`, `molecule_type` (a `LOCUS` word or `"protein"`, which writes GenPept), features, `database` and `id` of `dblinks`, and every reference field GenBank has a line for | quality scores, `date_created`, `data_class`, releases, `entry_version`, `organelle`, other `other_seqids`, `secondary_ids`, reference `doi`/`abstract`/`url`/`mesh`/`affiliations`; empty comment lines; whitespace runs in text fields | stable once written; not the original file, whose `SOURCE` common name and other fields are not written |
| `Bio::EMBL::Writer`, `"embl"` output format | `seq`, `entry_id`, `definition`, `topology`, `molecule_type`, `data_class`, `division`, both dates and releases, `entry_version`, `sequence_version`, accessions, `keywords`, `species`, `classification`, `organelle`, `comments` (empty lines too), features, `database` and `id` of `dblinks` and one secondary identifier, and every reference field EMBL has a line for (`doi` included) | quality scores, `strandedness`, `other_seqids`, reference `abstract`/`url`/`mesh`/`affiliations`; several `secondary_ids` or reference `comments` are joined into one; whitespace runs in text fields; `XXX` reads back as `nil` | stable once written; not the original file, whose `PR`, `CO`, and other lines without a `Bio::Sequence` field are not written |

`Bio::EMBL#to_biosequence` fills every `Bio::Sequence` field an EMBL entry holds; `PR`, `CO`, and
the `SQ` base counts stay on the entry. Through `Bio::EMBL::Writer` a parse → `to_biosequence`
→ write → parse round trip gives back an equal record. `Bio::UniProtKB#to_biosequence` gives a
`"protein"` record with the same fields (the `DE` text without evidence tags as `definition`);
UniProtKB has no writer, and its parsed `GN`, `OX`, `OH`, `PE`, and comment topics stay on the
entry.

Through `Bio::FastaFormat` and `Bio::FastaNumericFormat`, a parse → `to_biosequence` → write →
parse round trip gives back equal entries and equal records (header identifiers included),
because the header is written back unchanged.

GFF3 has no entry class and no writer yet. `Bio::GFF3::Reader#annotated_sequences` gives each
record of the `##FASTA` section as `Bio::Fasta::Reader` reads it, with `features` set to the
GFF3 features whose seqid is its `entry_id` (converted as in
[Features](#features-qualifiers-and-database-links)), and `topology` `Circular` when one of them
has `Is_circular=true`. Features of a seqid without a sequence are dropped.

Specs: [`db_spec.cr`](spec/bio/db_spec.cr), [`writer_spec.cr`](spec/bio/db/fasta/writer_spec.cr),
[GenBank `round_trip_spec.cr`](spec/bio/db/genbank/round_trip_spec.cr),
[EMBL `round_trip_spec.cr`](spec/bio/db/embl/round_trip_spec.cr),
[`round_trip_spec.cr`](spec/bio/db/fasta/round_trip_spec.cr),
[`format_spec.cr`](spec/bio/db/fasta/format_spec.cr),
[`qual_writer_spec.cr`](spec/bio/db/fasta/qual_writer_spec.cr),
[GFF3 `fasta_spec.cr`](spec/bio/db/gff3/fasta_spec.cr).

## Output formats and entry adapters

`Bio::Sequence#output(format)` writes a record in a format chosen by name, and
`Bio::Sequence::Adapter` maps a parsed entry's fields onto `Bio::Sequence`. Neither uses
run-time method lookup.

- **Registration**: each output format is a `Bio::Sequence::Format::Formatter`, registered under
  a lower-case name when its file is required (`bio/db/fasta` registers `"fasta"`). Names match
  without regard to case. Registering a name again replaces it.
- **Unknown formats**: `output` raises `Bio::UnknownFormatError` (a `Bio::Error`) with the
  requested `name` and the `known` names, before writing anything.
- **Same record either way**: a registered formatter writes exactly what the format's own
  writer writes with default options, so `seq.output(:fasta)` and `Bio::Fasta::Writer` give the
  same bytes and read back as the same record. Options are typed formatter arguments:
  `seq.output(Bio::Fasta::Formatter.new(width: 60))`.
- **Invalid records**: a formatter raises the writer's `ArgumentError` before writing.
- **Adapters**: `def_to_biosequence :entry_id, seq: residues, features: feature_table, ...`
  inside a `Bio::DB` (or any type that includes `Bio::Sequence::Adapter`) expands to a plain
  `Bio::Sequence.new` call. Unknown, duplicated, or missing (`seq`) fields are macro errors and
  wrongly typed values are type errors. A `nil` value leaves a nilable field `nil`, gives an
  empty list for a list field, and gives `Topology::Linear` for `topology`. `seq` must be a
  `String`.
- `Bio::DB#output` converts with `to_biosequence` first, so any entry can be written in any
  registered format.

```crystal
seq = Bio::Sequence.new("ACGT", entry_id: "s1")
seq.output(:fasta)   # => ">s1\nACGT\n"
seq.output(:nexus) # raises: Unknown output format "nexus" (known: raw, fasta, ...)
```

Specs: [`format_spec.cr`](spec/bio/sequence/format_spec.cr),
[`adapter_spec.cr`](spec/bio/sequence/adapter_spec.cr).
