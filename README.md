# bio-crystal

[![CI](https://github.com/kamalogudah/bio-crystal/actions/workflows/ci.yml/badge.svg)](https://github.com/kamalogudah/bio-crystal/actions/workflows/ci.yml)

Bioinformatics for [Crystal](https://crystal-lang.org), starting as an idiomatic port of
[BioRuby](https://github.com/bioruby/bioruby) under the familiar `Bio::` namespace.
Later versions add selected [Biopython](https://github.com/biopython/biopython) and
[BioJava](https://github.com/biojava/biojava) features. The core shard uses only the Crystal
standard library; integrations that need other shards will ship separately.

See [`plan.md`](plan.md) for the full roadmap. Coverage of the BioRuby core (upstream tests,
local API, Crystal example counts, and per-case reasons) is audited in
[`LICENSES/coverage.md`](LICENSES/coverage.md); the deliberate API differences and the modules
and subformats that are not ported are in [`MIGRATION.md`](MIGRATION.md).

## Status

**Pre-1.0 release review (current version 0.1.0).** The APIs below exist today. Everything else in the
roadmap is planned, not implemented. The public API is frozen at the 1.0.0 tag; the
compatibility and semantic-versioning policy is in
[Compatibility and API stability](#compatibility-and-api-stability).

| Area | Public API | Status |
| --- | --- | --- |
| Namespace and version | `Bio`, `Bio::VERSION` | available |
| Errors | `Bio::Error`, `Bio::ParseError`, `Bio::FormatDetectionError`, `Bio::NetworkError` (URL, status, server message, attempts), `Bio::CommandError` | available |
| Upstream provenance | [`LICENSES/provenance.md`](LICENSES/provenance.md), [`NOTICE`](NOTICE) | available |
| Sequence record | `Bio::Sequence` (residues, identifiers, accessions, organism, features, references, database links, quality scores, topology; slicing, `subseq`, `window_search`, `composition`, `total`, `randomize`, `splice`, complements, translation) | available |
| Coordinates | `Bio::Span`, `Bio::Strand`, `Bio::Topology` (zero-based, half-open; one-based conversion) | available |
| Entry base class | `Bio::DB` (`entry_id`, `definition`, `to_biosequence`) | available |
| Format detection | `Bio::FormatDetector` (FASTA, QUAL, FASTQ, GenBank, GenPept, EMBL, UniProtKB, and GFF3 registered) | available |
| FASTA read, transform, write | `Bio::Fasta::Reader` (strict or lenient), `Bio::Fasta::Writer`, `Bio::Sequence#to_fasta` | available |
| FASTA headers and QUAL | `Bio::FastaDefline` (NCBI, EMBL/ENA, UniProtKB, and KEGG deflines), `Bio::FastaNumericFormat` (numeric QUAL), `Bio::Fasta::QualWriter`, `output(:qual)` | available |
| Nucleotide, amino acid, and codon data | `Bio::NucleicAcid` (IUPAC codes, complements, weights, `to_re`), `Bio::AminoAcid` (1/3-letter codes, names, weights), `Bio::CodonTable` (all 27 NCBI genetic codes) | available |
| Nucleic and amino acid sequences | `Bio::Sequence::NA` (complements, six-frame translation, GC metrics, weight, names, DNA/RNA), `Bio::Sequence::AA` (weight, codes, names) | available |
| Features and database links | `Bio::Feature` (key, INSDC location text parsed by `#locations`, repeated and flag qualifiers with INSDC quoting, `db_xrefs`), `Bio::Sequence#splice(feature)`, `Bio::Sequence::DBLink` (`/db_xref` and EMBL/UniProt `DR` lines) | available |
| References | `Bio::Reference` (bibliographic fields; general, EndNote, BibTeX, bibitem, Nature, Science, Genome Biology, Genome Research, NAR, Current Biology, Trends, and Cell citations with escaped output) | available |
| Genetic maps | `Bio::Map::SimpleMap`, `Bio::Map::Marker`, and the `ActsLikeMap`/`ActsLikeMarker` mixins (mappings at checked `Bio::Locations` positions, ordering by position) | available |
| Quality scores and masking | `Bio::Sequence::QualityScore` (Phred/Solexa scores and error probabilities), `Bio::Sequence#convert_quality_scores`, `#error_probabilities`, `Bio::Sequence::SequenceMasker` (mask by score, probability, or predicate) | available |
| Locations | `Bio::Locations.parse` (INSDC `join`, `order`, `complement`, `replace`, fuzzy `<`/`>` ends, remote accessions, sites, circular origin crossing), `Bio::Location`, `Bio::LocationError` | available |
| Streaming flat files | `Bio::FlatFile` (`open(Klass, path_or_io)`, `auto`, `foreach`, `detect`; transparent gzip by magic bytes), `Bio::FlatFile::Delimited` and custom splitters, `Bio::FlatFile::AutoDetect`, `Bio::FastaFormat` | available |
| Tagged entry bases | `Bio::NCBIDB`, `Bio::KEGGDB`, `Bio::EMBLDB` (`tags`, `get`, `fetch`, `field_lines`, `subfields`) | available |
| FASTQ read and write | `Bio::Fastq::Reader` and `Bio::Fastq::Writer` (Sanger, Solexa, Illumina 1.3+ as an explicit `Bio::Fastq::Encoding`; wrapped records; strict or lenient), `Bio::Fastq` entries for `Bio::FlatFile`, `output(:fastq_*)` | available |
| GenBank read and write | `Bio::GenBank` and `Bio::GenPept` entries (LOCUS through ORIGIN, wrapped fields, feature tables with qualifiers, references, DBLINK; strict or lenient), `Bio::RefSeq` and `Bio::DDBJ` aliases, `Bio::GenBank::Writer`, `output(:genbank)` | available |
| EMBL read and write | `Bio::EMBL` entries (both `ID` layouts, `DT` releases, wrapped fields, references with `RX`/`RG`, `DR`, feature tables; strict or lenient), `Bio::EMBL::Writer`, `output(:embl)` | available |
| UniProtKB read | `Bio::UniProtKB` entries (`ID`, `DT`, structured `DE`, `GN`, `OX`, `OH`, references, `CC` topics, `DR`, `PE`, both `FT` layouts, `SQ`; evidence tags removed; strict or lenient), `Bio::SPTR`, `Bio::SwissProt`, `Bio::TrEMBL`, `Bio::UniProt` aliases; no UniProtKB writer | available |
| GFF3 read | `Bio::GFF3::Reader` (streaming feature lines with one-based coordinates converted to `Bio::Span`, escaped attributes, strand and phase, directives, `Target`; strict or lenient), `Bio::GFF3::Block` (multi-line features, `Parent` and `Derives_from` resolved between `###`), conversion to `Bio::Feature`, the `##FASTA` section with features attached; GFF2, GTF, and a GFF3 writer not yet | available |
| Trees and Newick read and write | `Bio::Tree` (immutable rooted tree: `Tree::Node` with name, support, NHX tags, and comments; `Tree::Edge` with branch length; `[&R]`/`[&U]` rooting; parents, children, leaves, ancestors, descendants, paths, lowest common ancestors, distances, total length, distance and adjacency matrices, clades and other subtrees, removing single-child nodes, unrooting), `Bio::Newick::Reader` and `Bio::Newick.parse` (quoted labels, polytomies, comments, Molphy and NHX support, several trees per stream; strict), `Bio::Newick::Writer`, `Tree#to_newick`, `#to_nhx` (lossless round trip; Molphy, label, or NHX support); typed NHX fields and Nexus not yet | available |
| Multiple alignments | `Bio::Alignment` (immutable named rows of unequal or equal length from strings or sequences; sites, consensus with IUPAC codes and gap modes, ClustalW match lines, `convert_match`/`convert_unmatch`, gap removal, strip, slicing, windows, concatenation), writers for ClustalW, FASTA, PHYLIP (interleaved and sequential), GCG MSF, and MOLPHY, each loaded on its own require; alignment readers not yet | available |
| External programs | `Bio::Command` (`run` with argument arrays and no shell, captured or streamed stdout, captured stderr, `input:`, `env:`, `chdir:`, `timeout:`; `query`; `Bio::CommandError` with exit status, signal, or timeout and stderr) | available |
| BLAST reports and BLAST+ | `Bio::Blast` (one `Report` → `Iteration` → `Hit` → `Hsp` model; streaming `TextReader` for `-outfmt 0`, `TabularReader` for `-outfmt 6`/`7` and legacy `-m 8`/`9` with named columns, `XMLReader` for `-outfmt 5` in `bio-crystal/bio/blast/xml`; layout detection; PSI-BLAST rounds; coordinates as `Bio::Span`s), `Bio::Blast::Runner` (BLAST+ programs through `Bio::Command`); RPS-BLAST and bl2seq text, WU-BLAST, XML2/JSON, and remote BLAST not yet | available |
| PAML | `Bio::PAML::Control` (checked control-file builder and parser), `Bio::PAML::Codeml::Report` (codon and amino acid models; site models M0 to M8 with site classes, `Parameters in M7`/`M8`, branch tables, NEB and BEB sites, likelihood ratio tests), `Bio::PAML::Baseml::Report`, `Bio::PAML::Yn00::Report` (NG86, YN00, LWL85, LWL85m, LPB93), `Bio::PAML::Rates`; runners `Bio::PAML::Codeml`, `Baseml`, `Yn00` through `Bio::Command`; several trees or data sets per run not yet | available |
| PHYLIP | `Bio::Phylip::PhylipFormat` and `AlignmentReader` (interleaved and sequential, strict or relaxed names, bootstrap replicates), `Bio::Phylip::DistanceMatrix` and `DistanceMatrixReader` (square and triangular, written as dnadist); no runner (PHYLIP programs are interactive) | available |
| MEME suite | `Bio::Meme::MotifFile` (MEME text reports and the minimal motif format: probability matrices, statistics, sites), `Bio::Meme::Mast::Report` (MAST 4 and 5 hit lists), `Bio::Meme::Mast` runner; MEME XML/HTML, FIMO, Tomtom, and a MEME runner not yet | available |
| EMBOSS | `Bio::EMBOSS.run`, `seqret`, `entret`, `revseq`, `transeq`, `needle`, `water` through `Bio::Command`; `Bio::EMBOSS::PairwiseReport` (`srspair` and `pair` alignment reports); other report formats not yet | available |
| NCBI E-utilities | `Bio::NCBI::REST` in `bio-crystal/bio/ncbi` (EInfo, ESearch with paging, EFetch, ESummary, ELink, EPost; history server `WebEnv`/`query_key`; `email`, `tool`, and API key; shared rate limit of 3 or 10 requests per second; retries with backoff and `Retry-After`; HTTP errors as `Bio::NetworkError`) | available |
| PubMed and MEDLINE | `Bio::PubMed` in `bio-crystal/bio/pubmed` (search, count, fetch by PMID or history into `Bio::MEDLINE`, text, XML, or `Bio::Reference`), `Bio::MEDLINE` and `Bio::MEDLINE::Reader` (MEDLINE display format, `#reference`) | available |
| Flat-file index | `Bio::FlatFileIndex` in `bio-crystal/bio/io/flat_file_index` (OBDA `flat/1` index of FASTA, FASTQ, GenBank, GenPept, EMBL, and UniProtKB files: build, incremental `update`, fetch by primary or secondary ID, byte offsets, duplicate-ID policies, stale-source checks; regular uncompressed files only); Berkeley DB indexes not supported, SQLite planned as a separate shard | available |
| Other BioRuby modules | — | planned for 0.4.0 to 1.x; see `plan.md` §4 |
| Biopython / BioJava additions | — | planned for 2.x; see `plan.md` §5 |

Upstream test coverage is tracked per test file in [`LICENSES/coverage.md`](LICENSES/coverage.md).
The rules every type and parser follows (coordinates, ownership, detection, errors, and record
conversion) are in [`CONTRACTS.md`](CONTRACTS.md).

## Installation

Requires Crystal >= 1.21.1.

1. Add the dependency to your `shard.yml`:

   ```yaml
   dependencies:
     bio-crystal:
       github: kamalogudah/bio-crystal
   ```

2. Run `shards install`.

## Compatibility and API stability

The current 1.0 release audit and tagging gate are recorded in
[`RELEASE.md`](RELEASE.md).

bio-crystal supports Crystal 1.21.1 and later (the `crystal: '>= 1.21.1'` constraint in
`shard.yml`). That is the oldest release the offline specs, the formatter check, ameba, the docs
build, and the example are run against, so raising it is a breaking change.

Everything under the `Bio::` namespace that this README or the `crystal docs` output documents is
public API. From the 1.0.0 tag the public API is frozen and follows
[semantic versioning](https://semver.org):

- a **major** release may remove or change public types, methods, or their signatures;
- a **minor** release adds API and may add optional arguments, but existing calls keep working;
- a **patch** release fixes behavior or documentation without changing the API.

Before 1.0.0 the API may still change between releases. The contracts every type and parser
follows are in [`CONTRACTS.md`](CONTRACTS.md); deliberate differences from BioRuby and the
modules that are not ported are in [`MIGRATION.md`](MIGRATION.md).

## Usage

`require "bio-crystal"` loads everything. You can also require only what you need, for example
`require "bio-crystal/bio/db/fasta"` or `require "bio-crystal/bio/errors"`.

### FASTA

`Bio::Fasta::Reader` parses records lazily from any `IO`: a file, `STDIN`, a pipe, or a
`Compress::Gzip::Reader`. It keeps only the current record in memory. Each record is a
`Bio::Sequence`, and transformations return new records. `Bio::Fasta::Writer` writes them back
out, wrapping lines at 70 residues by default.

```crystal
require "bio-crystal"

File.open("input.fa") do |input|
  writer = Bio::Fasta::Writer.new(STDOUT, width: 60)
  Bio::Fasta::Reader.new(input).each do |record|
    next if record.size < 100
    writer << record.upcase.reverse
  end
end

record = Bio::Fasta::Reader.new(IO::Memory.new(">sp|P1|X demo\nMKV\nLA\n")).first
record.entry_id   # => "sp|P1|X"
record.definition # => "sp|P1|X demo"
record.seq        # => "MKVLA"
record[1...3].seq # => "KV" (zero-based, half-open)
record.to_fasta   # => ">sp|P1|X demo\nMKVLA\n"
```

Parsing is strict. Sequence lines may hold ASCII letters, `*`, `-`, and `.`. Whitespace inside
them is dropped, and blank lines are ignored. Anything else raises `Bio::ParseError` with the
line number, byte offset, and entry ID. Pass `lenient: true` to log those problems to the
`bio.fasta` log source and skip them instead. Writing what you read and parsing it again gives back
equal records: the same entry ID, definition, and residues. The full policy is in the
`Bio::Fasta` API docs. [`examples/fasta_transform.cr`](examples/fasta_transform.cr) is a
runnable filter:

```sh
crystal run examples/fasta_transform.cr -- spec/fixtures/fasta/example1.txt 500
```

`Bio::FastaDefline` reads the identifiers in a header, and `Bio::FastaNumericFormat` reads
numeric QUAL files, whose scores pair with their FASTA records:

```crystal
entry = Bio::FastaFormat.new(">gi|5|ref|NP_000002.2| example protein [Homo sapiens]\nMSGE\n")
entry.gi                                 # => "5"
entry.accession                          # => "NP_000002"
entry.to_biosequence.primary_accession   # => "NP_000002"
Bio::FastaDefline.new(">sp|P04637|P53_HUMAN Cellular tumor antigen p53 OS=Homo sapiens OX=9606 GN=TP53 PE=1 SV=4")
  .uniprot.try(&.gene)                   # => "TP53"

scores = Bio::FastaNumericFormat.new(">r1\n40 40 30 12\n")
read = scores.apply_to(Bio::Sequence.new("ACGT", entry_id: "r1"), :phred)
read.mask_with_quality_score(20, 'N').seq # => "ACGN"
read.to_qual                              # => ">r1\n40 40 30 12\n"
```

### FASTQ

`Bio::Fastq::Reader` streams FASTQ records as `Bio::Sequence`, with the quality characters
decoded to scores. The quality encoding is a required option: `:sanger` (Phred + 33, also
Illumina 1.8+), `:solexa` (Solexa + 64), or `:illumina13` (Phred + 64, Illumina 1.3 to 1.7).
It is never guessed, because a file whose characters all lie between `@` and `~` is valid in
all three. `Bio::Fastq::Writer` writes records in any encoding, converting between the Phred
and Solexa scales and clamping to the encoding's range.

```crystal
File.open("reads.fastq") do |input|
  writer = Bio::Fastq::Writer.new(STDOUT, encoding: :sanger)
  Bio::Fastq::Reader.new(input, encoding: :illumina13).each do |read|
    writer << read.mask_with_quality_score(20, 'N')
  end
end

read = Bio::Fastq::Reader.new(IO::Memory.new("@r1 demo\nACGT\n+\nII5#\n"), encoding: :sanger).first
read.entry_id                     # => "r1"
read.quality_scores.try(&.to_a)   # => [40, 40, 20, 2]
read.to_fastq(:solexa)            # => "@r1 demo\nACGT\n+\nhhT>\n"
read.output(:fastq_illumina)      # => "@r1 demo\nACGT\n+\nhhTB\n"
```

Sequence and quality lines may wrap, and wrapped quality lines may start with `@` or `+`: the
reader counts quality characters instead of recognizing lines. A missing `+` line, a quality
field longer or shorter than the sequence, whitespace or other invalid bytes, and quality
characters outside the encoding's range raise `Bio::ParseError` with the line number, byte
offset, and entry ID. `lenient: true` recovers only where the record's length stays known (stray
lines between records, a different title on the `+` line, characters below the encoding's
range); the `Bio::Fastq` API docs list each case. Through `Bio::FlatFile`, entries keep their
quality characters as read: `Bio::Fastq.open(path, encoding: :sanger)` decodes them, and entries
from `Bio::FlatFile.auto` have no encoding until `#with_encoding` gives them one.

The specs read every example file of Cock et al. (2010), the reference set for FASTQ parsers:
each valid file in each variant, each conversion byte for byte, and each malformed file.

### GenBank

`Bio::GenBank` reads GenBank entries (and RefSeq and DDBJ, which share the format) through
`Bio::FlatFile`, one entry at a time; `Bio::GenPept` reads the protein form. Fields keep
BioRuby's names, and `#to_biosequence` gives the normalized record that
`Bio::GenBank::Writer` writes back.

```crystal
Bio::FlatFile.open(Bio::GenBank, "records.gb.gz") do |file|
  file.each do |entry|
    entry.accession                   # => "U49845"
    entry.organism                    # => "Saccharomyces cerevisiae"
    entry.each_cds do |cds|
      cds.position                    # => "complement(3300..4037)"
      cds["translation"]              # wrapped lines joined
      entry.to_biosequence.splice(cds) # the CDS residues
    end
  end
end

writer = Bio::GenBank::Writer.new(STDOUT)
Bio::FlatFile.foreach(Bio::GenBank, "records.gb") { |entry| writer << entry.to_biosequence.upcase }
```

Locations, quoted qualifiers, and other fields may wrap over any number of lines. Malformed
LOCUS lines, feature tables (bad indentation, a qualifier before any feature, a missing
location, an unclosed quote), references, DBLINK items, and sequence lines raise
`Bio::ParseError` with the line, byte offset, and entry ID; `lenient: true` logs them to
`bio.genbank` and recovers as the `Bio::GenBank` API docs list. Writing a parsed record and
reading it back gives an equal record. The `SOURCE` common name, `CONTIG`, and reference
`CONSRTM` have no `Bio::Sequence` field and are not written; the `Bio::GenBank::Writer` docs list
everything a round trip keeps and drops.

### EMBL and UniProtKB

`Bio::EMBL` reads ENA's EMBL entries, in the current `ID` layout and the one before release 87,
and `Bio::EMBL::Writer` writes them; `Bio::UniProtKB` reads Swiss-Prot and TrEMBL entries, which
share EMBL's two-letter line codes. Both are built on `Bio::EMBLDB` and read the feature table
with the same rules as GenBank.

```crystal
Bio::FlatFile.open(Bio::EMBL, "records.embl.gz") do |file|
  file.each do |entry|
    entry.accession               # => "AB090716"
    entry.molecule_type           # => "genomic DNA"
    entry.date_modified           # => "14-NOV-2006"
    entry.to_biosequence.to_embl  # writes it back
  end
end

Bio::FlatFile.foreach(Bio::UniProtKB, "uniprot_sprot.dat.gz") do |entry|
  entry.protein_name # => "Replication protein 1a"
  entry.gene_names   # from GN
  entry.ox           # => {"NCBI_TaxID" => ["12322"]}
  entry.cc("FUNCTION")
end
```

Each sequence line must end with the right residue count, and the residues must match the
`ID` and `SQ` lengths; malformed `ID`, `DT`, reference, `DR`, feature, and sequence lines raise
`Bio::ParseError` with their position, or are logged to `bio.embl` (`bio.uniprotkb`) and
recovered from with `lenient: true`. Writing a parsed EMBL record and reading it back gives an
equal record, and GenBank records convert to EMBL and back. The `Bio::UniProtKB` docs list the
BioRuby features not ported (structured readers for individual comment topics, evidence tags as
values, the `HI` line, a UniProtKB writer).

### GFF3

`Bio::GFF3::Reader` streams the feature lines of a GFF3 file one at a time, holding only the
current line. Coordinates become zero-based, half-open `Bio::Span`s with the strand column as
their strand; attributes are unescaped, with repeated tags and comma-separated values kept in
order.

```crystal
Bio::GFF3::Reader.open("annotation.gff3.gz") do |reader|
  reader.each do |record|
    record.span.to_one_based # => {1000, 9000}, as written in the file
    record.span.to_range     # => 999...9000
    record.parent_ids        # => ["mrna1"]
  end
  reader.sequence_regions # the ##sequence-region directives read so far
end

# Multi-line features and Parent links, resolved between ### directives.
Bio::GFF3::Reader.open("annotation.gff3") do |reader|
  reader.each_block do |block|
    block.roots.each do |gene|
      block.children(gene).each { |mrna| puts "#{gene.id} -> #{mrna.id}" }
    end
    block["cds1"].to_feature.position # => "complement(join(150..200,650..900))"
  end
end

# The ##FASTA section, with each sequence's features attached.
Bio::GFF3::Reader.open("genome.gff3") do |reader|
  reader.annotated_sequences.each do |seq|
    seq.features.each { |feature| puts seq.splice(feature).translate.seq if feature.feature == "CDS" }
  end
end
```

Malformed columns, attributes, escapes, and directives raise `Bio::ParseError` with their line,
byte offset, and the line's `ID`, or are logged to `bio.gff3` and recovered from with
`lenient: true`; the `Bio::GFF3` docs list each case. GFF2, GTF, and writing GFF3 are not
supported yet.

### Trees and Newick

`Bio::Newick::Reader` reads the trees of a Newick stream into `Bio::Tree`, one per `;`.
Labels are unquoted (`_` reads as a space) or quoted (`'it''s'`), any node may have any number
of children, and bracketed comments after a node give its support (`[98]`), NHX tags
(`[&&NHX:S=human]`), or other annotations.

```crystal
tree = Bio::Newick.parse("((human:0.5,chimp:0.5)apes:0.25[98],'house mouse':1.5)root;")
apes = tree.node_named("apes").not_nil!
tree.children(apes).map(&.name)        # => ["human", "chimp"]
apes.support                           # => 98.0
tree.parent_edge(apes).try(&.distance) # => 0.25
tree.leaves.map(&.name)                # => ["human", "chimp", "house mouse"]
tree.distance(tree.leaves.first, tree.leaves.last) # => 2.25

# Support values written as internal labels, read only when asked.
Bio::Newick.parse("((a,b)95,c);", internal_labels: :support).nodes[1].support # => 95.0

Bio::Newick::Reader.open("bootstrap.nwk.gz") do |reader|
  reader.each { |replicate| puts replicate.leaves.size }
end
```

Trees are immutable: algorithms that reshape one return a new tree that shares its nodes. A
missing branch length stays unknown (`nil`) through distances and joined branches.

```crystal
tree = Bio::Newick.parse("((human:0.5,chimp:0.5)apes:0.25,(mouse:1)rodents:0.75);")
human, chimp, mouse = tree.leaves
tree.lowest_common_ancestor(human, chimp).name # => "apes"
tree.distance_matrix                           # => [[0.0, 1.0, 2.5], [1.0, 0.0, 2.5], [2.5, 2.5, 0.0]]
tree.remove_nonsense_nodes.to_newick           # => "((human:0.5,chimp:0.5)apes:0.25,mouse:1.75);\n"
tree.subtree_with_all_paths([human, mouse]).size # => 5
tree.unroot.to_newick                          # => "[&U] (human:0.5,chimp:0.5,(mouse:1)rodents:1);\n"

apes = Bio::Newick.parse("((a,b)[98]:0.5,c);")
apes.to_newick                 # => "((a,b):0.5[98],c);\n"
apes.to_newick(support: :label) # => "((a,b)98:0.5,c);\n"
apes.to_nhx                    # => "((a,b):0.5[&&NHX:B=98],c);\n"

Bio::Newick::Writer.open("out.nwk", indent: "  ") { |writer| writer << tree }
```

Malformed trees raise `Bio::ParseError` with their line and byte offset. The writer writes what
the reader reads back unchanged and raises `ArgumentError` for anything it could not (for
example an NHX value containing `:`). NHX tags are kept as text pairs: typed fields (`S`, `T`,
`E`, `D`, `L`, `W`) and BEAST-style `[&key=value]` annotations are not interpreted. Nexus
`TREES` blocks are planned.

### Multiple alignments

`Bio::Alignment` holds named rows of residues and gaps and reads them column by column. Rows
may come from strings or sequence records and may differ in length; a shorter row reads as
gaps past its end. Every operation returns a new alignment.

```crystal
require "bio-crystal/bio/alignment"
require "bio-crystal/bio/alignment/clustal" # each writer is its own require

aln = Bio::Alignment.new({
  "human" => Bio::Sequence::NA.new("ATGC-TAGCA"),
  "chimp" => Bio::Sequence::NA.new("ATGC-TAGCT"),
  "mouse" => Bio::Sequence::NA.new("ATGCATAG"),
})
aln.length                       # => 10
aln.site(4).to_s                 # => "--a"
aln.consensus_string             # => "atgc?tag??"
aln.consensus_string(0.5, gap_mode: :ignore) # => "atgcatagca"
aln.consensus_iupac              # => "atgc?tag??"
aln.match_line                   # => "**** ***  "
aln.convert_match.sequences      # => ["atgc-tagca", "....-....t", "....a..."]
aln.normalize.slice(6..).sequences # => ["agca", "agct", "ag--"]
aln.remove_all_gaps.lengths      # => [9, 9, 8]
puts aln.output(:clustal)
```

Writers for ClustalW (`clustal`), FASTA (`fasta`), PHYLIP (`phylip`, `phylipnon`), GCG MSF
(`msf`), and MOLPHY (`molphy`) follow BioRuby's layout and name cleaning; options are
constructor arguments of each formatter, such as
`Bio::Alignment::PhylipFormatter.new(interleaved: false, width: 50)`. The `Bio::Alignment`
docs list the differences from BioRuby. Reading alignment files is planned (Phase 5).

### Coordinates and format detection

Positions are zero-based and intervals half-open everywhere. Formats that count from one convert
at the boundary:

```crystal
span = Bio::Span.from_one_based(345, 500, strand: Bio::Strand::Reverse) # INSDC complement(345..500)
span.start        # => 344
span.to_one_based # => {345, 500}

Bio::FormatDetector.default.detect(">seq1\nACGT\n") # => "FASTA"
```

Unknown or ambiguous input raises `Bio::FormatDetectionError` rather than guessing. See
[`CONTRACTS.md`](CONTRACTS.md) for the full rules.

### Flat files

`Bio::FlatFile` streams entries of a known or detected format from a path or any `IO` (`STDIN`,
a pipe, an HTTP response body), decompressing gzip input recognised by its magic bytes. Only
the current entry is held in memory.

```crystal
# Known format: no detection.
Bio::FlatFile.open(Bio::FastaFormat, "reads.fa.gz") do |file|
  file.each { |entry| puts "#{entry.entry_id}\t#{entry.size}" }
end

# Detected format: entries are Bio::DB, convertible with to_biosequence.
Bio::FlatFile.foreach("unknown.txt") { |entry| puts entry.to_biosequence.output(:fasta) }

Bio::FlatFile.auto(STDIN) { |file| file.each { |entry| puts entry.entry_id } }
```

Detection that finds no format, several, or one without an entry class raises
`Bio::FormatDetectionError`; pass the class to `open` instead. New formats plug in with a
`Bio::FlatFile::Splitter` and, for tag-based text, the `Bio::NCBIDB`/`Bio::EMBLDB` bases.

### Flat-file index

`Bio::FlatFileIndex` fetches entries by ID from large files without reading them from the
start. The index is a directory in the OBDA `flat/1` layout, readable by other OBDA tools.

```crystal
Bio::FlatFileIndex.build("gb.idx", ["gbpri1.seq", "gbpri2.seq"], format: Bio::GenBank)

Bio::FlatFileIndex.open("gb.idx") do |index|
  index["SCU49845"].as(Bio::GenBank).definition # by LOCUS name
  index["U49845.1"].entry_id                    # by ACCESSION or VERSION
  index.locate("U49845").first.offset           # byte offset, without reading
end

Bio::FlatFileIndex.update("gb.idx", ["gbpri3.seq"]) # re-reads only new and changed files
```

Only uncompressed regular files can be indexed; pipes, devices, and gzip files raise
`Bio::FlatFileIndex::UnseekableSourceError`. A fetch from a file that changed since it was
indexed raises `StaleSourceError` rather than returning the wrong entry. Duplicate primary IDs
raise by default; `duplicates: :first` or `:all` keeps them. There is no Berkeley DB backend;
an SQLite-backed index is planned as a separate optional shard so this one stays
dependency-free.

### Nucleotides, amino acids, and genetic codes

The data modules are immutable and safe to share between fibers. Each can be required on its
own, for example `require "bio-crystal/bio/data/codon_table"`.

```crystal
Bio::NucleicAcid.bases('R')                # => "ag"
Bio::NucleicAcid.ambiguity_code("ct")      # => 'y'
Bio::NucleicAcid.complement('K')           # => 'M'
Bio::NucleicAcid.to_re("tgyca") =~ "TGTCA" # => 0 (ignores case)

Bio::AminoAcid.to_3('W')                   # => "Trp"
Bio::AminoAcid.to_1("tryptophan")          # => 'W'
Bio::AminoAcid.weight("MKV")               # peptide weight, less water per bond

table = Bio::CodonTable[2]                 # NCBI code 2, Vertebrate Mitochondrial
table.translate("UGA")                     # => 'W' (case-insensitive; U reads as T)
table.translate("agr")                     # => '*' (AGA and AGG are both stops here)
table.translate("nnn")                     # => 'X' (ambiguous)
table.stop_codons                          # => ["taa", "tag", "aga", "agg"]
Bio::CodonTable[1].with("tga", 'U')        # a modified copy; built-in tables never change
```

Invalid symbols raise `ArgumentError` (`table[codon]` and `CodonTable[id]` raise `KeyError`, like
`Hash#[]`); the `?` variants (`name?`, `CodonTable[id]?`,
`table[codon]?`) return `nil` instead. The codon tables are NCBI's `gc.prt` version 4.6, so
they differ from BioRuby's older copy in a few places (for example, code 1 has no `gtg`
start). [`LICENSES/coverage.md`](LICENSES/coverage.md) lists every difference.

### Sequence operations

`Bio::Sequence::NA` and `Bio::Sequence::AA` hold normalized residues (whitespace removed; NA
lower-cased, AA upper-cased) and port BioRuby's operations. Unlike BioRuby, they are immutable
values, not `String` subclasses: every method returns a new value and there are no `!` methods.
As in BioRuby, `complement` is the **reverse** complement.

```crystal
na = Bio::Sequence::NA.new("ATGCAT GCAAAA")
na.reverse_complement.seq # => "ttttgcatgcat"
na.translate.seq          # => "MHAK"
na.translate(4, 11).seq   # => "FCMH" (reverse strand, NCBI code 11)
na.gc_percent             # => 33
na.subseq(1, 3).seq       # => "atg" (one-based, both ends included, as in BioRuby)
na.window_search(3, 3) { |codon| puts codon }
na.splice([Bio::Span.new(0, 3), Bio::Span.new(6, 9, strand: Bio::Strand::Reverse)]).seq # => "atgtgc"

record = Bio::Sequence.new("ATGAAATGA", entry_id: "g1", quality_scores: [30] * 9)
record.reverse_complement.seq # => "TCATTTCAT" (case kept; quality scores reversed)
record.translate.seq          # => "MK*"
record.na.gc_content          # => 0.222...
```

`Bio::Sequence` keeps every metadata field BioRuby's has (accessions, versions, dates, species,
classification, keywords, features, references, database links, quality scores, ...). Its lists
are read-only `Slice`s. Its API docs list which fields each transformation keeps; for example,
slicing also slices the quality scores, and anything that moves residues drops the features.

### Quality scores and masking

A record's `quality_scores` are decoded integers on the scale its `quality_score_type` names
(`Phred` or `Solexa`), not FASTQ characters. The scale is never guessed from the values; the
API docs of `Bio::Sequence::QualityScore` list how each FASTQ variant (Sanger, Solexa,
Illumina 1.3+) maps scores to ASCII, which the FASTQ reader and writer take as an explicit option.

```crystal
Bio::Sequence::QualityScore::Phred.error_probability(20)        # => 0.01
Bio::Sequence::QualityScore::Phred.from_error_probability(0.01) # => 20
Bio::Sequence::QualityScore::Phred.to_solexa(10)                # => 10 (9.54, rounded half away from zero)

read = Bio::Sequence.new("ACGTACGT", quality_scores: [10, 30, 40, 5, 30, 30, 20, 40],
  quality_score_type: :phred)
read.convert_quality_scores(:solexa).quality_score_type    # => Solexa
read.mask_with_quality_score(20, 'N').seq                   # => "NCGNACGT"
read.mask_with_error_probability(0.01, 'N').seq             # => "NCGNACGT"
read.mask_with_enumerator(0...read.size, '-', &.even?).seq  # => "-C-T-C-T"
```

Negative Phred scores and probabilities outside 0 to 1 raise `ArgumentError`. A one-character
mask keeps the quality scores and features; a longer or empty mask (insert or delete, as in
BioRuby) drops them.

### Features and database links

A `Bio::Feature` keeps its INSDC location text and its qualifiers in file order, repeats and
flags included. `locations` parses the text; the record splices a feature's residues.

```crystal
cds = Bio::Feature.new("CDS", "complement(join(1..3,7..9))", [
  Bio::Feature::Qualifier.new("gene", "abc"),
  Bio::Feature::Qualifier.new("codon_start", "1"),
  Bio::Feature::Qualifier.new("db_xref", "taxon:9606"),
  Bio::Feature::Qualifier.new("note", "first"),
  Bio::Feature::Qualifier.new("note", "second"),
  Bio::Feature::Qualifier.new("pseudo"),
])
cds.values("note")                 # => ["first", "second"]
cds.has_qualifier?("pseudo")       # => true
cds.qualifiers[1].to_s             # => "/codon_start=1" (INSDC writes it unquoted)
cds.db_xrefs.first.database        # => "taxon"
cds.locations.strand               # => Reverse

record = Bio::Sequence.new("atgcccttt", features: [cds])
record.splice(cds).seq             # => "aaacat"

Bio::Sequence::DBLink.parse_uniprot_dr_line("DR   EMBL; Z14088; CAA78466.1; -; mRNA.").secondary_ids
# => Slice["CAA78466.1", "-", "mRNA"]
```

### External programs

`Bio::Command` runs a program from an array, never a shell string, so every element reaches
the program as one literal argument. Standard error is captured, and a program that cannot
start, exits nonzero, or is killed raises `Bio::CommandError`.

```crystal
require "bio-crystal/bio/command"

result = Bio::Command.run(["sort", "-r"], input: "a\nb\n")
result.stdout    # => "b\na\n"
result.exit_code # => 0

Bio::Command.run(["printf", "%s|", "my reads.fa", "$(whoami)"]).stdout
# => "my reads.fa|$(whoami)|"

begin
  Bio::Command.run(["ls", "no such file"])
rescue error : Bio::CommandError
  error.exit_status # => 2 (GNU ls)
  error.stderr      # => "ls: cannot access 'no such file': No such file or directory\n"
end

# Stream a large output; the block's value is returned once the program exits.
lines = Bio::Command.run(["cat", "reads.fa"]) { |stdout| stdout.each_line.count(&.starts_with?('>')) }
```

`run(..., check: false)` returns the `Result` of a failed program instead of raising, and
`Bio::Command.query(cmd, input)` returns standard output (BioRuby's `query_command`). `env:`,
`clear_env:`, and `chdir:` are passed to the program. `timeout: 30.minutes` stops a program
that runs longer (`SIGTERM`, then `SIGKILL` after `kill_after:`, 5 seconds by default) and
raises `Bio::CommandError` with `timed_out?`. The `Bio::Command` docs list the
differences from BioRuby. Application wrappers (local BLAST, PAML, MAST, EMBOSS) build on it.

### BLAST reports

`Bio::Blast` reads text (`-outfmt 0`), tabular (`-outfmt 6` and `7`, legacy `-m 8` and `9`), and
XML (`-outfmt 5`) reports into one model, `Report` → `Iteration` → `Hit` → `Hsp`, one report per
query, streaming. No reader needs BLAST+ installed.

```crystal
require "bio-crystal/bio/blast"

Bio::Blast.open("hits.tsv") do |reader| # layout detected; gzip too
  reader.each do |report|
    report.hits.each do |hit|
      hsp = hit.hsps.first
      puts [report.query_id, hit.hit_id, hsp.evalue, hsp.bit_score].join('\t')
      # BLAST's one-based ends in alignment order, e.g. 331 and 20 on a minus frame,
      # and the zero-based span, e.g. 19...331 with Strand::Reverse.
      {hsp.query_from, hsp.query_to, hsp.query_span}
    end
  end
end

Bio::Blast.reports(File.read("hits.txt")).map(&.query_def)
```

Without `# Fields:` comments, name the columns of `-outfmt "6 qseqid sseqid ..."` with
`Bio::Blast::TabularReader.new(io, fields: %w[qseqid sseqid ...])`. The XML reader links
libxml2, so it is a separate require:

```crystal
require "bio-crystal/bio/blast/xml"

Bio::Blast::XMLReader.open("hits.xml") { |reader| reader.each { |report| p report.statistics.kappa } }
```

`Bio::Blast::Runner` runs a local BLAST+ program without a shell and parses its output while
it runs (tabular with alignments by default, or `format: :text` or `:xml`):

```crystal
blast = Bio::Blast::Runner.new("blastp", db: "swissprot", options: ["-evalue", "1e-5"])
blast.command # => ["blastp", "-db", "swissprot", "-evalue", "1e-5", "-outfmt", "7 qseqid ...", "-query", "-"]
blast.query(Bio::Sequence.new("MKVLAAGIVALLLAAGCSS", entry_id: "q1")).each do |report|
  report.hits.each { |hit| puts "#{hit.hit_id}\t#{hit.evalue}" }
end
```

A failed run (missing database, bad option, timeout) raises `Bio::CommandError` with BLAST's
standard error; output that does not parse raises `Bio::ParseError`. `Bio::Blast` lists the
differences from BioRuby, and `CONTRACTS.md` the coordinate and error rules.

### PAML, PHYLIP, MEME, and EMBOSS

Parsers for the reports of PAML, PHYLIP, the MEME suite, and EMBOSS need none of the programs
installed. Each keeps the program's one-based positions and gives zero-based `Bio::Span`s.

```crystal
require "bio-crystal/bio/paml"

report = Bio::PAML::Codeml::Report.open("results.txt") # NSsites = 0 3
m0, m3 = report.models
m0.omega                                   # => 0.53444
m3.classes.map(&.w)                        # => [0.0, 0.22731, 2.88842]
report.significant                         # => true (M3 against M0 at 1%)
report.nb_sites.not_nil!.map(&.position)   # => [5, 11, 13, ...]

control = Bio::PAML::Control.new(seqfile: "codons.phy", NSsites: [0, 3], omega: 1.5)
control.to_s # => "seqfile = codons.phy\nNSsites = 0 3\nomega = 1.5\n"
control["seqfile"] = "my codons.phy" # raises ArgumentError: PAML would read only "my"

Bio::PAML::Codeml.new({"NSsites" => [0, 3], "seqtype" => 1}).query(alignment, tree) # runs codeml
```

```crystal
require "bio-crystal/bio/phylip"
require "bio-crystal/bio/meme"
require "bio-crystal/bio/emboss"

Bio::Phylip::PhylipFormat.new(File.read("infile")).alignment.names  # => ["Alpha", "Gamma 1", ...]
Bio::Phylip::DistanceMatrix.new(File.read("outfile"))["Alpha", "Beta"] # => 0.088872

motif = Bio::Meme::MotifFile.open("meme.txt").motifs.first
{motif.alt_id, motif.width, motif.evalue} # => {"MEME-1", 12, 4.0e-32}
Bio::Meme::Mast::Report.open("hits.txt").each { |hit| p({hit.sequence_name, hit.strand, hit.span}) }

aln = Bio::EMBOSS::PairwiseReport.open("needle.txt").alignments.first
{aln.identity, aln.length, aln.start2, aln.end2} # => {96, 131, 1, 127}
Bio::EMBOSS.transeq(Bio::Sequence.new("ATGGCCAAGTAA", entry_id: "orf1")).first.seq # runs transeq: "MAK*"
```

`CONTRACTS.md` lists the coordinate conventions of each report, and each module's docs the
differences from BioRuby.

### NCBI E-utilities and PubMed

The E-utilities client and PubMed link OpenSSL and libxml2, so they are separate requires.
Requests are rate limited (3 per second, or 10 with an API key, shared by every client in the
process), retried on HTTP 429 and 5xx with backoff, and failures raise `Bio::NetworkError`
with the request URL (API key redacted), status, and NCBI's message.

```crystal
require "bio-crystal/bio/pubmed"

Bio::NCBI.default_email = "me@example.org" # or set NCBI_EMAIL; NCBI_API_KEY sets the key
pubmed = Bio::PubMed.new
pubmed.count("bioruby")                         # => 8
pmids = pubmed.esearch("bioruby", limit: 5)     # => ["31278684", ...]
pubmed.efetch(pmids).each { |record| puts "#{record.pmid}\t#{record.title}" }
pubmed.references(["20739307"]).first.pages     # => "2617-2619"

ncbi = Bio::NCBI::REST.new
result = ncbi.esearch("nuccore", "Mycoplasma genitalium[orgn] AND complete genome", retmax: 0, use_history: true)
ncbi.efetch("nuccore", result.history.not_nil!, rettype: "fasta", batch_size: 50) { |chunk| print chunk }
ncbi.esummary("pubmed", [20739307]).first["Title"].value # => "BioRuby: bioinformatics software ..."
ncbi.elink("pubmed", [20739307], db: "pmc").first.ids_for("pubmed_pmc") # => ["2951089"]
```

`Bio::MEDLINE` itself has no network dependency and is part of `require "bio-crystal"`:

```crystal
Bio::MEDLINE::Reader.open("pubmed.txt") { |reader| reader.each { |record| p record.reference } }
```

### Errors

```crystal
require "bio-crystal"

puts Bio::VERSION # => "0.1.0"

begin
  raise Bio::ParseError.new("Missing '>' header", format: "FASTA", line_number: 1_i64)
rescue error : Bio::ParseError
  puts error.message     # => "Missing '>' header (format FASTA, line 1)"
  puts error.line_number # => 1
end
```

Parsers will raise these errors with the format, line or byte offset, and entry ID filled in.
API documentation is generated with `crystal docs` (see below).

## Development

```sh
crystal spec --tag '~network'          # offline specs (what CI runs)
crystal tool format --check            # formatting (use `crystal tool format` to fix)
shards install                         # fetch development dependencies (ameba)
mkdir -p bin && crystal build -o bin/ameba lib/ameba/bin/ameba.cr
bin/ameba                              # lint
crystal docs                           # API docs into ./docs (open docs/index.html)
BIO_NETWORK=1 crystal spec --tag network   # specs that contact remote services
bench/fasta.sh                         # FASTA throughput and peak-memory benchmark
bench/fastq.sh                         # FASTQ throughput and peak-memory benchmark
bench/genbank.sh                       # GenBank throughput and peak-memory benchmark
bench/compare.sh                       # all three formats against pinned BioRuby and Biopython
```

CI ([`.github/workflows/ci.yml`](.github/workflows/ci.yml)) runs the offline specs on Linux and
macOS with both the latest Crystal and the minimum supported version (1.21.1). It also runs the
formatter check and ameba, and builds the API docs (uploaded as the `api-docs` artifact). It also
builds the example and the benchmark, and pipes the example's output back into itself. Network
specs run nightly in a separate workflow.

Benchmark method and recorded results are in [`bench/README.md`](bench/README.md).
Every performance or memory optimization, with its before-and-after measurements, is logged in
[`optimization.md`](optimization.md).
Malformed-input fuzzing of the supported parsers is described in [`fuzz/README.md`](fuzz/README.md).

### Spec helpers

`spec/spec_helper.cr` provides:

- `fixture_path("fasta", "example1.txt")`: absolute path under `spec/fixtures`. It raises if the
  file is missing or the path escapes the fixtures directory.
- `fixture_io("fasta", "example1.txt") { |io| ... }`: opens the fixture in binary mode for the
  block and closes it afterwards.
- `network_it "description" { ... }`: an example tagged `network`. It stays pending unless
  `BIO_NETWORK=1` is set, so a plain `crystal spec` never touches the network.
- `ReplayTransport`, `FakeClock`, and `replay_client`: an E-utilities client that answers from
  the recorded responses in `spec/fixtures/eutils` (re-recorded by its `record.sh`) and checks
  rate limits and backoff on a fake clock, without sleeping or touching the network.
- `used_heap`: used heap bytes after a full `GC.collect` (`GC.stats.heap_size - free_bytes`).
  Bounded-memory specs sample it before and after a stream and assert the growth is small; unlike
  raw `GC.stats.heap_size`, which also counts free pages the runtime keeps, it does not drift when
  many specs share one process.

## Contributing

1. Fork the repository and create a branch from `main`.
2. Pick an issue, or open one first for anything outside [`plan.md`](plan.md).
3. Add specs under `spec/`, mirroring the `src/` layout. Cover boundary cases such as empty
   input, malformed records, and missing trailing newlines, not only the happy path.
4. Before you push, run the offline specs, the formatter check, ameba, and `crystal docs`.
5. Open a pull request that describes what changed and how you tested it.

Rules specific to this project:

- **Public API**: everything lives under `Bio::`. The core shard must not add runtime
  dependencies; put integrations that need other shards in a separate optional shard.
- **Upstream code and fixtures**: before copying any file from BioRuby or Biopython, follow the
  procedure in [`LICENSES/provenance.md`](LICENSES/provenance.md). Pin the commit and record the
  path, license, required notices, destination, and SHA-256. Copy fixtures byte for byte.
- **BioJava clean-room rule**: BioJava is LGPL-2.1. Use it only as a feature checklist. Never
  copy or translate its source, tests, or fixtures.
- **Coverage**: when porting a module, inventory the relevant upstream tests and record each one
  as `passed`, `adapted`, `unsupported`, or `deferred`, with a reason, in
  [`LICENSES/coverage.md`](LICENSES/coverage.md), and keep its row in the Phase 1–6 summary
  table (upstream path, local API, Crystal example count, status) current.
- **Migration**: record any deliberate API difference from BioRuby, and any newly deferred or
  skipped subformat, in [`MIGRATION.md`](MIGRATION.md).
- **Network**: write specs that contact remote services with `network_it`, so the default run stays
  offline.
- **Shared contracts**: new types and parsers follow [`CONTRACTS.md`](CONTRACTS.md). A parser
  documents its strict/lenient table, and a writer lists the fields it preserves.

## License

MIT; see [`LICENSE`](LICENSE). Third-party fixtures and their notices are listed in
[`NOTICE`](NOTICE) and [`LICENSES/`](LICENSES/).

## Contributors

- [Paul Oguda](https://github.com/kamalogudah) - creator and maintainer
