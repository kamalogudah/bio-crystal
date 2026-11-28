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
| `Bio::Pathway.new(rels)`, `graph.append(rel)` | `Bio::Pathway.new(rels)`, `graph.with_relation(rel)` | Immutable, typed `Pathway(N, W)`; `nodes` lists the nodes, `node_count` counts them. |
| `Bio::RestrictionEnzyme.new('EcoRI')` | `Bio::RestrictionEnzyme.new(rebase, "EcoRI")` | Names are looked up in a `Bio::REBASE` read from local files. |
| `Analysis.cut(seq, 'EcoRI', {view_ranges: true})` | `Analysis.cut(seq, "EcoRI", rebase: rebase, view_ranges: true)` | Returns `Fragments` or an `Analysis::Status` instead of a symbol. |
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

### Packed sequences and views (`Bio::Residues`)

BioRuby has no equivalent: its `Bio::Sequence::NA` is a `String` subclass, so
every sequence is a byte per residue and every slice a copy. Here
`Bio::PackedSequence` holds nucleotides in two or four bits (lossless: case,
`N` runs, IUPAC codes, and gaps come back exactly), `Bio::FileSequence` reads a
FASTA file on demand (`.fai` or `OffsetIndex`), and `Bio::RemoteSequence`
fetches blocks through a `Fetcher` (NCBI EFetch on the v1 client with
`require "bio-crystal/bio/remote_sequence/ncbi"`). Slices and the
`reverse`, `forward_complement`, `reverse_complement`, `rna`, and `dna` views
are zero-allocation structs; `#to_s` and `#to_na` copy out. Unlike BioRuby's
`NA#complement`, which is the reverse complement, a view has no bare
`complement`. Sizes are `Int64`. See `CONTRACTS.md` for lifetime and
ownership rules.

### Gene models, coordinate mapping, and genomic parsers

BioRuby has no gene model: `Bio::Feature` and `Bio::Locations` give the
splice of one feature, and `Bio::GFF` reads records without relations.
`Bio::GeneModel` adds chromosome → gene → transcript → exon / intron / CDS /
UTR with strand-aware splicing, `Transcript#protein`, and position mapping
between genomic, mRNA (cDNA), CDS, and protein coordinates. Positions are
zero-based and half-open; `genomic_to_mrna?` and friends return `nil` for an
intron, a UTR (when mapping to the CDS), or an out-of-range position, and the
same method without `?` raises `Bio::GeneModel::CoordinateError` with the
`Region`. `GeneModel.from_gff3` builds a model from a `Bio::GFF3::Block`.

New readers, each strict by default and `lenient: true` to skip and log:
`Bio::UCSC::RefFlat`, `Bio::UCSC::CytoBand`, `Bio::HGNC`, `Bio::GeneID`
(GFF2), and `Bio::GeneMark` (GTF). Also `Bio::FeatureGC` (GC of features and
transcript parts), `Bio::Fasta::Splitter`, `Bio::GFF3::Writer`, and
`Bio::GFF3::UniProtConverter` (BLAST/SearchIO hits against UniProt to
`protein_match` GFF3). `annotation` is a Crystal keyword, so the readers'
`Annotation` builders are named `gene_models`.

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

Tree construction and editing are in `Bio::Phylo` (`require "bio-crystal"`; the PhyloXML, NeXML, and
CDAO formats need `require "bio-crystal/bio/phylo/xml"`). BioRuby has no tree builder, so the
equivalents here are Biopython's: `DistanceCalculator`/`DistanceTreeConstructor` become
`Bio::Phylo::JukesCantor#matrix` (and friends) with `Construct.upgma`/`.neighbor_joining`;
`Bio.Phylo.Consensus` becomes `Bio::Phylo::Consensus`; `root_with_outgroup`, `root_at_midpoint`,
`ladderize`, `prune`, `collapse`, and `trace` are methods on `Bio::Tree` that **return a new tree**
instead of changing it. Differences to expect: a saturated or unmatched pair raises
`Bio::Phylo::DistanceError` (no infinity), neighbor joining returns an unrooted tree, consensus
support is a percentage (0–100) and clades are rooted unless `rooted: false`, rerooting moves
support with its branch, and `prune` joins branches by summing lengths (unknown if either is).

### Motifs

Motif models, scanning, and motif formats are in `Bio::Motif` (`require "bio-crystal"`; XMS needs
`require "bio-crystal/bio/motif/xms"` and the JASPAR REST client
`require "bio-crystal/bio/motif/jaspar_rest"`). BioRuby has no PSSM scanner, so the equivalents are
Biopython's `Bio.motifs`: `motif.counts` is `Bio::Motif::PFM`, `counts.normalize(pseudocounts=...)`
and `.log_odds()` become `PFM#to_pwm` and `#to_pssm`, `pssm.search(seq, threshold=...)` becomes
`PSSM#scan`, and `pssm.distribution().threshold_fpr()` becomes `PSSM#threshold_fpr`. Differences to
expect: a `Float64` pseudocount is the **total** for a position, shared out by the background
(a tool that adds the amount to every letter needs `n_letters` times as much here); hits are `Bio::Motif::Hit` with a zero-based `Bio::Span`
(never negative positions: the strand is `Hit#strand`, and a reverse hit's span is on the forward
coordinates of the sequence); windows with ambiguity codes are skipped unless you pass an
`Ambiguity`; a threshold no site can reach is `Infinity`; `degenerate_consensus` uses a documented
frequency cutoff rather than Cavener's rule; counts are `Float64`. `Bio::Meme::Motif` (MEME reports)
is unchanged; `Bio::Motif::MEME.read` returns the same motifs as PFMs.

### Secondary structure, assemblies, and crystals

`Bio::Structure::DSSP.compute(structure)` replaces running `mkdssp`: it returns a `DSSP::Result`
whose rows carry the columns of a classic DSSP file (`ss`, `turns`, `bp1`/`bp2`, `ladders`, `sheet`,
`acc`, `phi`/`psi`, ...); `result.to_s` writes the file and `DSSP.read` reads one. `ss_char` gives
`-` for a blank, as Biopython's `DSSP` and `DSSP.parse` do; the row's `ss` keeps the blank. Residue
indices, partner numbers, and hydrogen-bond offsets count the lines of the file, chain-break lines
included, as DSSP does. Accessibility is a few Å² away from DSSP's own, not identical. The result
includes DSSP 4's `P` (polyproline II) and its column 18.

`structure.assemblies` lists the assemblies a file defines (PDB `REMARK 350` or mmCIF
`_pdbx_struct_assembly*`); `assembly.build(structure)` gives a new `Structure` of all copies, with chain IDs `A`, `A-2`, `A-3` (`naming: :pool` gives single
letters for the PDB writer). Chain matching is by `label_asym_id` for mmCIF assemblies and author
chain for PDB `REMARK 350`, on whichever of the two the structure was read with. Coordinates are
Cartesian ångströms; the source structure is not changed.

`SpaceGroup.find("P 21 21 21")` (or its number, or the `P212121` spelling) gives the operations;
`Cell#reciprocal`, `#metric_tensor`, and `Symmetry.mates(structure, cutoff)` cover the crystal
geometry. Only 71 groups are tabulated; for another group give the operators from the file.

### Contacts, chemistry, mappings, density maps, and the archive

`Contacts.between(atoms_a, atoms_b, cutoff)` and `Interface.between(chain_a, chain_b)` replace
neighbour-search loops and NACCESS-style buried-area scripts; areas are in Å² and the total buried
area counts both partners (halve it for the per-side figure many papers quote).
`Chemistry.bonds`, `.net_charge`, and `.entities(model)` perceive covalent bonds, the charge at a pH
(an approximate pKa table; replace it with `pka:`), and polymer/ligand/water entities.
`structure.seqres` holds the declared sequence and `SeqresAlignment.align(structure, chain)` maps it
to residues. `CCD.parse` reads Chemical Component Dictionary files; `CCD::Cache` (needs
`require "bio-crystal/bio/structure/remote"`) downloads and keeps them. `SIFTS.parse_mappings`
reads PDBe's UniProt mapping JSON. `BasePairs.find(model)` and `.steps(pairs)` give base-pair and
step parameters; **they follow the Olson et al. definitions in outline but are not numerically the
same as 3DNA's** (see the module docs). `Density::Map.read_file` reads CCP4 and MRC2014 maps
(gzip too). `PDBeClient`, `EMDBClient`, and `PDBMirror` (all in the `remote` file) fetch from PDBe,
EMDB, and the wwPDB archive; `MirrorLayout` and `Obsolete` work offline.

### Alignments

`Bio::Alignment` is immutable (returning a new alignment for `remove_all_gaps`,
`normalize`, `convert_match`, …) and offers `Row`, `Site`, `Names`, and
`Format`; consensus is a method (`consensus_string`, `consensus_iupac`).
Writers cover ClustalW, FASTA, PHYLIP, GCG MSF, and
MOLPHY. Readers are `Bio::Alignment::MultiFastaFormat` (aligned FASTA),
`Bio::ClustalW::Report` (`.aln`, including MUSCLE, ProbCons, and T-Coffee
output), `Bio::GCG::Msf`, and `Bio::Phylip::AlignmentReader`; each returns an
immutable `Bio::Alignment`. See "Multiple alignment programs" for the
factories.

### Pathways

`Bio::Pathway(N, W)` is an immutable, typed graph of `Bio::Relation(N, W)`s:

- `append`/`delete` become `with_relation`/`without_relation`, and
  `directed`/`undirected` become `to_directed`/`to_undirected`; each returns a
  new graph. There is no `clear_relations!`, `index`, or `label`.
- `nodes` lists the nodes (BioRuby: their count); `node_count` and
  `edge_count` count them, and an undirected edge counts once.
- Node and neighbor order follow the relations, so results are the same on
  every run; `to_matrix`/`dump_matrix`/`floyd_warshall` take an `order:`, and
  `subgraph` takes the nodes to keep. `to_matrix` returns rows, not a `Matrix`.
- `dijkstra`, `bellman_ford`, and `floyd_warshall` leave unreachable nodes out
  (`nil` in the matrix) instead of `Infinity`; `dijkstra` raises for negative
  values; `bellman_ford` returns `nil` for a negative cycle (BioRuby `false`).
- `depth_first_search` returns a named tuple with every classified edge as a
  `{from, to}` pair (BioRuby kept one per node); the search is iterative.
- `cliquishness` is `nil` for fewer than two neighbors. `cliques` lists the
  maximal cliques (BioRuby's `clique` and `common_subgraph` raise
  `NotImplementedError`). `kruskal` keeps every node, giving a spanning forest.
- Shortest-path and spanning-tree methods need numeric edge values; other
  values fail to compile. A node not in the graph raises `KeyError`.

### Restriction enzymes

`Bio::RestrictionEnzyme` is a module; `.new` returns a
`Bio::RestrictionEnzyme::DoubleStranded`, as in BioRuby.

- No enzyme list is bundled: `RestrictionEnzyme.rebase` and `.enzyme_name?`
  are not ported. Read REBASE with `Bio::REBASE.read` and pass it:
  `RestrictionEnzyme.new(rebase, "EcoRI")`, `RestrictionEnzyme.new(entry)`, or
  `Analysis.cut(seq, "EcoRI", rebase: rebase)`.
- `Analysis.cut` also cuts sites on the complementary strand of enzymes whose
  site is not its own reverse complement (BioRuby searched the primary strand
  only, so it missed half the sites of enzymes such as BbvI or AarI).
  Palindromic enzymes give BioRuby's results.
- `Analysis.cut` returns `Fragments` or an `Analysis::Status`
  (`SequenceEmpty`, `NoCutsFound`, `TooManyPermutations`) instead of a symbol;
  `max_permutations:` and `view_ranges:` are named arguments.
- `SingleStrand` holds its pattern instead of being a `String`; patterns are
  checked (IUPAC codes only, no `x`, no `^^`, not both cut symbols and cuts).
  A `DoubleStranded` cut pair needs a cut on each strand.
- The `Range` namespace is gone: `SequenceRange`, `CutRange`,
  `VerticalCutRange`, `HorizontalCutRange`, `CutRanges`, and `CalculatedCuts`
  sit directly under `Bio::RestrictionEnzyme`. `SortedNumArray` and
  `DenseIntArray` become `Array`/`Set`, and `CalculatedCuts#dup` copies its
  lists.
- The cut symbol is always `^` (`CUT_SYMBOL`); `set_cut_symbol` changed a
  global and is not ported. Circular sequences are unsupported, as in BioRuby.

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
and `Bio::Blast::NCBIOptions` have no equivalent. RPS-BLAST, legacy bl2seq,
and WU-BLAST are explicit extensions of the same model:
`Bio::Blast::RPSBlast.reports` (the text reader, checked to be RPS-BLAST),
`Bio::Blast::Bl2seq.reports` (text without a program line; `program`,
`version`, `reference`, and `db` are `nil` rather than undefined), and
`Bio::Blast::WUBlastReader` (`Format::WUBlast`, detected from the `WashU`
version; P-values in `Hsp#pvalue` and `#sum_n`). WU-BLAST is discontinued, so
it is parser-only and `Runner` rejects it. `Report#version_number` and
`#version_date` split the version line. Remote searches are `Bio::NCBI::QBlast`
([below](#unified-search-results-biosearchio)).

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

### HMMER and FASTA search reports

`Bio::HMMER.reports` reads HMMER 2 `hmmpfam` and `hmmsearch` text into
`Report`, `Hit`, and `Hsp` with typed fields: BioRuby's `program`,
`parameter`, and `query_info` hashes become `program_name`, `version`,
`parameters`, `query_name`, `accession`, and `description` (`[none]` is
`nil`); `Hit#num` is `domain_count`; `statistical_detail` values are
`Float64` and the top-hit summaries `TopHits` records. `append_hsp`,
`target_def` (`"<4> ..."`), and the constant frames are not kept. HMMER 3
output is read by `Bio::SearchIO::HMMER3` (below); `Bio::HMMER.reports` still
rejects it. `Bio::HMMER::Runner` replaces `Bio::HMMER.new(...).query`.

`Bio::Fasta::Report.parse` reads FASTA package `-m 10` output, one report per
query (`1>>>` line), with `al_cons` kept apart as `Hit#consensus` (BioRuby
appends it to the library sequence), queries without hits read as empty
reports, and `Side#span` giving zero-based spans. `Bio::Fasta::Runner`
replaces `Bio::Fasta.local`; the remote GenomeNet server is not supported.

### Unified search results (`Bio::SearchIO`)

BioRuby has a separate report class per program. `Bio::SearchIO` reads BLAST
text, tabular, XML, and XML2, HMMER 2 and 3 (text, `--tblout`, `--domtblout`),
FASTA `-m 10`, Exonerate `vulgar:`/`cigar:`, PSL, InterProScan XML, and
HH-suite HHR into one model, `QueryResult` → `Hit` → `HSP` → `Fragment`
(BioPerl's and Biopython's SearchIO design; the code is original).
`Bio::SearchIO.parse(input)` detects the layout; `BlastAdapter`,
`Hmmer2Adapter`, `FastaAdapter`, and `BlatAdapter` convert the v1 reports,
which are unchanged. Every span is a zero-based half-open `Bio::Span` with a
strand, so one alignment has the same coordinates in every layout; layouts
differ in which side of a reverse-complement match they mark, which
`Fragment#query_forward` normalizes. `bio-crystal/bio/search_io/xml`
is needed for the XML layouts, as `bio-crystal/bio/blast/xml` is for v1.

`Bio::NCBI::QBlast` (`bio-crystal/bio/ncbi/qblast`) replaces BioRuby's remote
BLAST classes with NCBI's URL API on the E-utilities transport: `submit`,
`status`, `fetch`, `wait`, and `search`, spaced and polled as NCBI asks.

Not read: `nhmmer` output, `jackhmmer` rounds (only the text layout of a
single search is read), HMMER 3's other layouts, BLAST JSON, ASN.1, and SAM
(`-outfmt 15`, `17`, `18`), and BLAST XML2 `bl2seq` results.

### Progressive MSA (`Bio::MSA`)

`Bio::MSA` is new: BioRuby only runs external aligners. `Bio::MSA.align` builds a guide tree
(UPGMA from pairwise alignment or k-mer distances, or a `Bio::Tree` you give), aligns profiles
along it, and refines; `Bio::MSA.align_pair` aligns two sequences in `Full`, `Linear` (Hirschberg
with Myers–Miller affine gaps, linear memory), or `Anchored` mode. The score is the sum of pairs
with affine gaps and identity has three named bases; both are defined in the module docs. No
substitution matrix is bundled: load one with `SubstitutionMatrix.from_aaindex2` or `.parse`, and
scale it with `scaled`, `scaled_to`, `shifted`, or `negated`. Protein input needs `scoring:`.
Results come back as the immutable `Bio::Alignment` and a `Bio::Tree`.

### Multiple alignment programs

`Bio::ClustalW`, `Bio::MAFFT`, `Bio::Muscle`, `Bio::Probcons`, and
`Bio::Tcoffee` are `Bio::Alignment::Factory` subclasses (BioRuby's
`FactoryTemplate`): `new(options, executable:, env:, timeout:)`, then `query`
(a `Result` with the alignment, raw output, and standard error),
`query_by_filename`, or `align`. Input is written to a private temporary
directory and the program runs through `Bio::Command`; options that would
change where or in what format it writes are rejected. `Bio::Muscle` runs
MUSCLE 5 (`-align`/`-output`) unless `legacy: true` (MUSCLE 3, as BioRuby).
BioRuby's `query_string`, `query_align` with sequence classes, and mutable
`output`/`log` attributes are replaced by `Result`.

### GCG, BLAT, sim4, and Spidey

`Bio::GCG::Msf` and `Bio::GCG::Seq` are strict readers (lengths and names are
checked; checksums are reported by `validate_checksum`, not enforced);
`Seq#seq` is a `String`, and `Seq.to_gcg` writes the same text as BioRuby.
`Bio::Blat::Report` reads `psl` and `pslx` with every column checked; block
coordinates are zero-based `Bio::Span`s with a strand (BioRuby: one-based
`query_from`/`hit_to`), and `score`/`percent_identity` follow UCSC.
`Bio::Sim4::Report` and `Bio::Spidey::Report` keep BioRuby's exons, introns,
and segment pairs; a side without positions is `nil` (BioRuby: `0`), percent
identities are `Float64` (BioRuby: strings), and malformed reports raise
`Bio::ParseError`. Spidey and sim4 runners: `Bio::Sim4::Runner` runs sim4;
Spidey is no longer distributed and has no runner.

### NCBI E-utilities, PubMed, and MEDLINE

`Bio::NCBI::REST` and its `SearchResult`, `DbInfo`, `DocSum`, `LinkSet`,
`History`, `RateLimiter`, and `Transport` types return typed results instead
of regexp-scanned strings; there are no shortcut modules. `Bio::PubMed` and
`Bio::MEDLINE`/`::Reader` parse PubMed and MEDLINE; the deprecated
`PubMed.search`/`query`/`pmfetch` and class-method forms are unsupported, a
missing MEDLINE field is `nil`, and malformed lines raise instead of folding
into the previous field.

### LITDB

`Bio::LITDB` reads LITDB entries directly or through `Bio::FlatFile` (and is
detected). A missing field is `nil`; in `#reference` the year is an `Int32`
(`1991`, not `"(1991)"`) and author names are stripped.

### KEGG and KGML

`require "bio-crystal"` loads `Bio::KEGG::GENES`, `GENOME`, `ENZYME`, `COMPOUND`, `GLYCAN`,
`REACTION`, `ORTHOLOGY`, `PATHWAY`, `MODULE`, `DRUG`, `BRITE`, and `EXPRESSION`; each entry
class reads one entry, streams through `Bio::FlatFile`, and is detected from its `ENTRY` line.

- `Bio::KEGG` is a module, and the entry classes inherit from `Bio::KEGG::Entry`. BioRuby's
  `Bio::KEGG::Common::*AsHash` mixins are Crystal modules with an abstract `*_as_strings`
  method, so a class that includes one without the method fails to compile.
- A missing field is `nil`, an empty array, or an empty hash (BioRuby: `""`, or a crash in
  `split`). `mass`, `aalen`, `ntlen`, and `GENOME#statistics` counts are `nil` when absent
  (BioRuby: `0` or `0.0`).
- `GENES#entry` is the `ENTRY` text; BioRuby's hash is `#entry_hash`. `REACTION#rpairs` values
  are tuples. `KEGG::Common::References#references` gives `Bio::Reference`s with an `Int32`
  year. `DBLINKS` lines that repeat a database add to its IDs instead of replacing them.
- `EXPRESSION` is immutable: `orf2ratio` and `orf2rgb` are computed on call; thresholds return
  exactly the ORFs beyond them; malformed rows raise `Bio::ParseError`.
- `Bio::KEGG::KGML` is a separate require (`bio-crystal/bio/db/kegg/kgml`, which links
  libxml2). It reads with the streaming `XML::Reader` instead of REXML into immutable records:
  there are no setters, absent integers are `nil` (BioRuby `0`), every relation subtype is
  kept, and malformed XML or missing required attributes raise `Bio::ParseError` with the line.

### GO

- `Bio::GO::OBO` is new: a streaming reader for OBO 1.2/1.4 ontologies (BioRuby reads only
  the retired DAG-Edit flat files).
- `Bio::Ontology::Graph` is new: terms, typedefs, synonyms, and `is_a`/`relationship` triples
  built from `Bio::GO::OBO` for any OBO 1.2/1.4 ontology (GO, SO, ChEBI, HPO), with ancestor
  and descendant traversal that survives cycles and skips obsolete terms. BioRuby has none.
- `Bio::GO::Ontology` (DAG-Edit) keeps its relations as `Relation` records instead of
  subclassing `Bio::Pathway`; headers are stored as text instead of evaluated as Ruby code;
  further parents on a term line become relations.
- `Bio::GO::GeneAssociation` reads GAF 2.x columns 16 and 17 and `qualifiers`; `to_str` is
  `to_s`; malformed lines raise. `GeneAssociation::Reader` streams a file.
- `Bio::GO::External2go` is an immutable `Indexable` of `Mapping` records, not an `Array` of
  hashes; `set_date`/`set_desc` become constructor arguments; `.parse` raises
  `Bio::ParseError` instead of `RuntimeError`.

### PROSITE

- `nr`/`statistics` keep the values as written; `release` is `{release, sequences}` and
  `total`, `positive`, `unknown`, and `false_pos` are `{hits, sequences}` tuples.
- `taxon_range(true)` becomes `taxon_range_expanded`; `skip_flag` becomes `skip_flag?`;
  `site` and `max_repeat` are `nil` without their comment.
- `RU` lines are the rule (BioRuby files them under the reference code `R`).
- `pa2re` parses the pattern and raises `Bio::PROSITE::PatternError` with the column of an
  invalid element, instead of rewriting the text; `[G>]` becomes `(?:[G]|$)`.
- Reading `prosite.dat` through `Bio::FlatFile` skips its `CC` release notes.

### AAindex

- Residues are `Char`s and values `Float64?` (`NA` and `-` are `nil`).
- `AAindex1#index(type)` becomes `#index`, `#index_strings`, `#zscores`, and `#index_integers`;
  z-scores divide by the standard deviation.
- `AAindex2#matrix` is `Array(Array(Float64?))`, not a Ruby `Matrix`; there is no determinant,
  rank, or transpose. `old_matrix` (AAindex 5.0 and earlier) is not ported.
- `AAindex.auto` raises `Bio::ParseError` for text with neither an `I` nor an `M` field.

### REBASE

- `Bio::REBASE.new(enzymes, references, suppliers)` takes `String`s or `IO`s;
  `.read(paths...)` reads files. Nothing is downloaded: fetch `emboss_e`, `emboss_r`, and
  `emboss_s` for a release once and read them locally.
- Entries are immutable `Bio::REBASE::Enzyme` records, not dynamic hashes. `each` yields
  `{name, enzyme}`. `suppliers` are `Char`s; `supplier_names` is `nil` for an unknown code.
  Without a references file `organism`, `methylation`, and `source` are `nil` (BioRuby `""`),
  and `isoschizomers` is an `Array` (BioRuby: the comma-separated `String`).
  `primary_strand_cuts` and `complementary_strand_cuts` list the cuts without the zeros.
- `save_yaml` and `load_yaml` are not ported. `Bio::RestrictionEnzyme` reads `Enzyme`
  records from local REBASE files instead of a bundled YAML file (see
  [Restriction enzymes](#restriction-enzymes)).
- Malformed lines raise `Bio::ParseError` with the file and line; an `emboss_r` entry with no
  references is read correctly.

### GEO SOFT

- `Bio::SOFT.new(text_or_io)` and `.read(path)` (gzip accepted); `.each_entity` streams.
- Entities are `Bio::SOFT::Entity` objects with `String` keys: `entity["title"]` is the first
  value and `entity.values("contributor")` every value (BioRuby: a `String` or an `Array`
  under a `Symbol`).
- `platform`, `series`, `database`, `dataset`, and `Entity#table` raise `KeyError` when
  absent; the `?` forms give `nil`. `platforms` and `databases` keep every one.
- Tables run from `!*_table_begin` to `!*_table_end` and need no `#` lines; cells are not
  stripped, so empty cells are kept. `Row#[](name)` ignores case and raises `KeyError` for an
  unknown column; `Row#[]?` gives `nil`.
- A repeated `^DATASET` section is merged into one entity. Malformed lines raise
  `Bio::ParseError` (BioRuby: `RuntimeError`).

### NBRF/PIR, Lasergene, and TRANSFAC

- `Bio::NBRF#seq` is a `String`; `naseq`/`aaseq` raise `ArgumentError` for the other kind;
  `seq_class` is `nil` for an unknown type. `Bio::NBRF.to_nbrf` takes keyword arguments. NBRF
  input is detected as `"NBRF"`, and FASTA detection no longer matches `>P1;`-style headers.
  A missing final `*` raises unless `lenient: true`.
- `Bio::Lasergene#seq` is the residues as written; use `naseq` or `aaseq` instead of
  BioRuby's guessed sequence class. `comments` keeps line breaks. Lasergene files are not
  detected by `Bio::FlatFile`.
- `Bio::TRANSFAC.auto(text)` picks `MATRIX`, `SITE`, `FACTOR`, `GENE`, `CLASS`, or `CELL`
  from the accession, as `Bio::FlatFile` does. Per-line fields (`dt`, `bf`, `dr`, ...) are
  arrays. `MATRIX#ma` is rows of `Float64` with `matrix_header` and `consensus` (BioRuby: a
  Ruby `Matrix`). `FACTOR#in` is `interacting_factors`. `references` gives `Bio::Reference`s.

### PDB

`Bio::PDB` reads PDB files (`Bio::PDB.read(path)`, `.new(text)`) into typed,
immutable records and an immutable model/chain/residue/atom hierarchy:

- Each record type is a class with typed getters named after BioRuby's fields
  in snake case: `record.idCode` → `id_code`, `atom.resSeq` → `res_seq`,
  `atom.tempFactor` → `temp_factor`, `iCode`/`ICode` → `i_code`. Blank fields
  are `nil` (BioRuby `" "` or `""`), numbers are `Int32?`/`Float64?`, and
  records are parsed when read; a malformed number raises `Bio::ParseError`.
- Text runs to the PDB format 3.3 columns, so current files keep their whole
  titles (BioRuby cuts 1CRN's to `"...AT ATOMIC RESOLUTIO"`); `JRNL` titles
  join their lines with spaces; `REMARK 2` resolutions are read in both the
  2.3 and 3.3 layouts. Serial and residue numbers may be hybrid-36.
- The hierarchy is built once. `addModel`, `addChain`, `addResidue`,
  `addLigand`, `addAtom`, `addSolvent`, `removeSolvent`, and `rehash` are
  gone: build with `Residue.new(name, number, i_code, atoms)`,
  `Chain.new(id, residues, heterogens)`, `Model.new(serial, chains)`, and
  `Bio::PDB.new(models:)`. Each object belongs to one parent. Hierarchy
  objects sort with `<=>` as upstream but are equal only to themselves.
- `#[]` raises `KeyError` where BioRuby returns `nil`; use `#[]?`.
  `helix(id)`, `turn(id)`, `sheet(id)`, `dbref(chain)`, and `seqres(chain)`
  take text. `Model#solvents` is the `HOH` heterogens (an array, not a
  chain). `atom.anisou.siguij` is `atom.siguij`.
- `remark(n)` drops only a blank first line and gives records for every
  number; `remark_text(n)` gives the text. `seqres` reads `DA`/`DC`/...
  chains as DNA. `#reference` (the `JRNL` citation as a `Bio::Reference`) is
  new.
- Geometry: `geometricCentre` → `geometric_centre`, `centreOfGravity` →
  `centre_of_gravity` (an element without a mass raises instead of being read
  by its first letter), `Utils.distance`, `Utils.dihedral_angle` (raises for
  collinear points), `Utils.rad2deg`. `Coordinate` is a struct, not a
  `Vector`. `Utils#finder` is not ported; use `find_atom` and the other
  `find_*` methods.
- `Bio::PDB::ChemicalComponent` reads het dictionary entries
  (`.parse_all`, `::Reader`), which BioRuby 2.0.6 cannot (its record lookup
  never matches).

### Structure model, mmCIF, and spatial analysis (`Bio::Structure`)

BioRuby has no equivalent of this; it is new, and it sits beside `Bio::PDB` rather than replacing
it. `Bio::PDB` keeps the BioRuby record view; `Bio::Structure` is the Biopython-style SMCRA model
(`Structure` → `Model` → `Chain` → `Residue` → `Atom`) with `full_id` tuples, **mutable** so
that a superposition can move atoms in place. There is no converter between the two yet: read
the file with whichever you need (`Bio::Structure.read(path)` chooses `.pdb`, `.cif`, `.bcif`,
`.xml` by extension or content, and unpacks `.gz`).

- **Disorder.** `Residue#[]` returns a `DisorderedAtom` where altlocs exist, and a chain holds a
  `DisorderedResidue` where one ID carries several residue names. They answer for the selected
  member (greatest occupancy, then first; change it with `select_altloc` / `select_resname`);
  `atoms(true)` lists every altloc.
- **IDs.** Residue IDs are `{hetero_field, number, insertion_code}` with the hetero field `" "`,
  `"W"` (water), or `"H_NAME"`. `chain[5]` is `chain[{" ", 5, ' '}]`. mmCIF chains are
  keyed by `auth_asym_id` (or `label_asym_id` with `chain: :label`); the other is kept on each
  residue (`auth_asym_id`, `label_asym_id`, `label_seq_id`) and written back.
- **Coordinates and rotations** use `Vec3` and `Mat3`, with the column-vector convention
  `p' = R·p + t` (`Transform#apply`); Biopython's `rotran` multiplies row vectors, so its rotation
  is the transpose of `Transform#rotation`. Angles are radians. `Vec3.dihedral` is the IUPAC
  sign (clockwise from the near bond, looking along b→c, is positive).
- **Errors.** Missing keys raise `KeyError`; malformed files raise `Bio::ParseError` with a
  line number (PDB, CIF) or a message naming the encoding (BinaryCIF). A PDB write of a chain ID
  longer than one character raises `ArgumentError`; write mmCIF.
- **Analysis defaults differ from the usual tools:** `SASA` uses 100 points (raise `points:`;
  960 is typical), `ResidueDepth` measures to the probe-centre surface and is not MSMS depth,
  `Exposure` with `Direction::CA` uses a simplified direction, and `CEAlign` gives no Z-score.
- **External programs** (DSSP, NACCESS, P-SEA) have parsers that work without the program; their
  `run` methods take a `command:` template with `{in}`/`{out}`, because their command lines were
  not verified against current releases. Downloads (`PDBList`, `AlphaFold`) need
  `require "bio-crystal/bio/structure/remote"`.
- **Not ported or not done:** biological assemblies (`BIOMT`), `SCALEn`/`ORIGXn`, MMTF, BinaryCIF
  and PDBML writers, mmCIF categories beyond atoms, cell, and the header items.

### Sanger chromatograms

`Bio::Abif` and `Bio::Scf` read from bytes, an `IO`, or a path
(`Bio::Abif.read("x.ab1")`) rather than through `Bio::FlatFile`, and are
immutable: `complement` returns a new chromatogram and `complement!` is gone.
Lists are read-only `Slice(Int32)`s. Every offset and count is checked, and a
truncated or malformed file raises `Bio::ParseError` with the byte offset.
ABIF `short` and `long` values are signed, `char` data is a `String`, and
`version` is a `String` (`"1.01"`); `data(name, n)` decodes any entry and
`entry(name, n)` gives it whole. SCF versions 1.x to 3.x are read (BioRuby:
exactly `"2.00"` and `"3.00"`). A missing dye mobility is `nil`.
`to_biosequence` carries Phred quality scores.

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
- Nexus and other tree formats beyond Newick.
- PDB and chromatogram detection in `Bio::FlatFile`, and indexing of chemical
  component dictionaries (`PDBChemicalComponentParser`).
- KEGG `keggtab.rb`, BRITE hierarchy (htext) files, and AAindex2 `old_matrix`;
  UniProtKB structured `CC` topics and evidence tags; a UniProtKB writer.
- BioRuby's `Bio::Blast::Remote` (GenomeNet and the legacy NCBI form
  service): `Bio::NCBI::QBlast` talks to NCBI's current BLAST URL API instead.
- `BufferedInputStream`.

### Replaced

- `Bio::Blast.local` / legacy `blastall` → `Bio::Blast::Runner` (BLAST+).
- `Bio::Alignment::FactoryTemplate` → `Bio::Alignment::Factory`;
  `Bio::Fasta.local` → `Bio::Fasta::Runner`; `Bio::HMMER#query` →
  `Bio::HMMER::Runner`.
- `appl/blast/rexml.rb` and XMLParser back ends → the libxml2 streaming reader.
- `io/fastacmd.rb` → `Bio::FlatFileIndex` (and a `blastdbcmd` wrapper later).
- Shell string helpers → `Process`/`Bio::Command` argument arrays.
- `Bio::Sequence::Format` `method_missing` lookup → explicit registration.
- `Bio::RestrictionEnzyme.rebase` (bundled YAML) → a `Bio::REBASE` read from
  local files and passed in.

### Skipped (not planned)

- `io/flatfile/bdb.rb` (Berkeley DB indexing).
- `io/das.rb` and `io/hinv.rb` (DAS and H-Inv are retired).
- `db/fantom.rb` (the FANTOM XML service is gone; `test_fantom.rb` only queries it).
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
