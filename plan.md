# bio-crystal — Porting Plan

A plan to port [BioRuby](https://github.com/bioruby/bioruby) to Crystal (**version 1**),
then add features that BioRuby does not have from
[Biopython](https://github.com/biopython/biopython) and
[BioJava](https://github.com/biojava/biojava) (**version 2**).

- Target Crystal: `>= 1.21.1` (per `shard.yml`)
- Upstream survey used for this plan: BioRuby, Biopython, and BioJava `master` as of
  2026-10-01. Before importing source or fixtures, record the exact commit SHA, source path,
  license, and destination in a provenance manifest; branch names are not reproducible snapshots.

---

## 1. Goals and non-goals

### Goals
1. **A reliable BioRuby-inspired core** (sequences, locations, features, streaming flat-file
   parsers, basic alignment and trees) under a familiar `Bio::` namespace. Track broader
   BioRuby coverage module by module rather than making it a condition of 1.0.
2. **Idiomatic Crystal**, not a line-by-line transliteration: static types, structs where cheap,
   iterators/blocks, compile-time macros instead of `method_missing`/`eval`.
3. **Performance**: streaming parsers that do not load whole input files, byte-level sequence
   operations, and measured peak memory. The ≥5× BioRuby throughput target for
   FASTA/FASTQ/GenBank is an aspiration, not a release gate until a benchmark is defined.
4. **Zero runtime dependencies in the core shard** (Crystal stdlib only: `XML`, `JSON`,
   `HTTP::Client`, `Compress::Gzip`, `Process`).
5. **Traceable test coverage**: inventory relevant BioRuby tests and fixtures, then record
   each test as passed, adapted, unsupported, or deferred with a reason.

### Non-goals (v1)
- Dead web services and protocols (DAS, H-Inv, FANTOM, GenomeNet-specific endpoints if offline).
- Berkeley DB (`bdb`) indexing — replaced by a native index format.
- Ruby-specific compatibility layers (`compat/*`, `sequence/compat.rb`).
- The interactive `bioruby` shell (already removed upstream; Crystal is compiled, so no REPL port).

---

## 2. Licensing and provenance (resolve before importing code or fixtures)

- **BioRuby** includes `COPYING`, `BSDL`, and a `LEGAL` file that identifies exceptions.
  Check the applicable notice for each source file and fixture; do not assume one license
  covers the entire tree.
- **Biopython** uses the *Biopython License Agreement* by default; individual files may
  offer BSD 3-Clause as another choice. Check each file header and the repository license.
- This repo's own code is currently **MIT**. For any derived file or copied fixture, record
  the exact upstream commit, path, applicable license, required notices, and local destination
  in `LICENSES/provenance.md`. Preserve the applicable copyright and license text in
  `NOTICE`/`LICENSES/`; review the proposed distribution terms before publishing a release.
  Keep third-party fixtures byte-for-byte and record their source and license separately.
- **BioJava** is **LGPL-2.1**. Do not translate or copy its source into the MIT shard. Use it
  as a feature checklist and validate independently implemented algorithms against published
  specifications, papers, and observed outputs. Check the provenance of public database
  fixtures before copying them as well.

---

## 3. Architecture and Crystal design decisions

### 3.1 Namespace and layout

Use a top-level `Bio` module (matching BioRuby) instead of the scaffolded `Bio::Crystal`.
Keep the shard name `bio-crystal`; `src/bio-crystal.cr` just requires `src/bio.cr`.

```
src/
  bio-crystal.cr            # require "./bio"
  bio.cr                    # module Bio; VERSION; requires the core
  bio/
    errors.cr               # Bio::Error hierarchy
    data/                   # na.cr, aa.cr, codon_table.cr
    sequence/               # sequence.cr, na.cr, aa.cr, generic.cr, quality_score.cr, masker.cr, format.cr
    location.cr feature.cr reference.cr map.cr pathway.cr
    alignment/              # alignment.cr, formats/
    tree/                   # tree.cr, output.cr
    db/                     # base.cr, fasta/, fastq/, genbank/, embl/, kegg/, pdb/, gff.cr, ...
    io/                     # flat_file/, ncbi_rest.cr, pubmed.cr, togows.cr, fetch.cr, registry.cr
    appl/                   # blast/, hmmer/, clustalw/, mafft/, paml/, ...
    util/                   # restriction_enzyme/, contingency_table.cr, sirna.cr, color_scheme/
spec/                       # mirrors src/ layout
spec/fixtures/              # copied from bioruby test/data (+ NOTICE)
bench/                      # throughput benchmarks
```

Users can require pieces selectively (`require "bio-crystal/bio/db/genbank"`) to keep
compile times low; `require "bio-crystal"` pulls in everything.

### 3.2 Translating Ruby idioms

| BioRuby idiom | Crystal approach |
|---|---|
| `Bio::Sequence::NA < String` (subclassing String) | Crystal `String` is immutable and not subclassable. Wrap data: `class Bio::Sequence::NA` holding `Bytes` (or `String`) and including `Indexable(UInt8)`/`Comparable`. Provide `to_s`. |
| In-place mutation (`complement!`, `gsub!`) | Return new objects; offer `complement!` only on a mutable `Bytes`-backed buffer where useful. |
| `method_missing` delegation (`Bio::Sequence` → NA/AA) | `forward_missing_to @seq` macro or explicit `delegate`. |
| Lazily parsed fields cached in `@data` hash | Crystal lazy getters: `getter definition : String { parse_definition }`. |
| Duck-typed `Bio::DB` entries | Abstract class `Bio::DB` with abstract defs (`entry_id`, `definition`, `to_biosequence`). |
| FlatFile autodetection returning any class | Registry of `Bio::DB` subclasses with `self.detect?(head : String) : Bool`; `FlatFile(T)` is generic when the format is known, returns `Bio::DB` (downcast with `.as`) when auto-detected. |
| Open classes / monkey patching | Avoid. Use modules and reopen only within the shard. |
| Hash-of-anything return values | Small `record`/`struct` types (`record Bio::GenBank::Locus, name : String, length : Int64, ...`). |
| `nil` returns for missing fields | Nilable types (`String?`) — the compiler forces callers to handle absence. |
| REXML | `XML::Reader` (streaming, libxml2) for BLAST/KGML/UniProt XML. |
| `open-uri` / `Net::HTTP` | `HTTP::Client` with retry + rate limiting (NCBI: 3 req/s, 10 with API key). |
| `Open3` / `Bio::Command` | `Process.run` / `Process.new` with `IO` pipes; `Bio::Command` module keeps the BioRuby API. |
| Integer (bignum) | `Int64` for genomic coordinates (some assemblies exceed `Int32::MAX`), `Int32` elsewhere; `Float64` for scores. |

### 3.3 Core abstractions (settle in Phase 1, reused everywhere)

- `Bio::Sequence` — generic record: `seq`, `entry_id`, `definition`, `features`, `references`,
  `dblinks`, `quality_scores`, `molecule_type`, `topology`, etc. (BioRuby's "biosequence").
- `Bio::DB#to_biosequence` — every parser converts to `Bio::Sequence`; every writer
  (`format_fasta`, `format_genbank`, `format_embl`, `format_fastq`) consumes it.
- `Bio::FlatFile` — streaming entry iterator over any `IO` (files, gzip, STDIN, HTTP body).
  Uses a pluggable **splitter** (delimiter-based, or format-specific for FASTQ/ABIF).
- `Bio::Command` — safe external-program execution (argument arrays, never shell strings).

Before expanding beyond FASTA, document and test these shared contracts (settled in
[`CONTRACTS.md`](CONTRACTS.md) and applied to the Phase 0 types):

- **Coordinates**: use zero-based, half-open sequence ranges internally; convert explicitly
  at INSDC, GFF, BED, and other sequence-format boundaries. Model PDB residue numbering
  separately. Preserve strand, fuzzy positions, remote accessions, and circular topology
  where a format supports them.
- **Sequence ownership**: public `String` values are immutable; mutable `Bytes` buffers
  have explicit ownership and copying rules. Views retain their source buffer. Document
  whether `to_s` copies and whether a parser may reuse an input buffer after yielding.
- **Format detection**: return a typed error for unknown or ambiguous input, allow callers
  to select a format explicitly, and never guess a FASTQ quality encoding from one record.
- **Record conversion**: `to_biosequence` defines a normalized biological model and may
  omit layout details. Writers document which fields they preserve. Round-trip checks compare
  documented record semantics, with separate byte-exact tests only where promised.
- **Parser errors**: include format, line or byte offset, and entry ID when available;
  specify the malformed-field policy for both strict and lenient parsing.

### 3.4 Error handling

```crystal
class Bio::Error < Exception; end
class Bio::ParseError < Bio::Error; end        # carries line number / entry id
class Bio::FormatDetectionError < Bio::Error; end
class Bio::NetworkError < Bio::Error; end
class Bio::CommandError < Bio::Error; end      # carries exit status + stderr
```

Parsers are strict by default; a `lenient: true` option logs and skips malformed fields.

### 3.5 Performance principles

- Sequence ops (complement, translate, GC, composition) on `Bytes` with 256-entry lookup tables.
- `IO#each_line(chomp: true)` and buffered reads; no regex on hot paths where a byte scan works.
- Avoid per-character `String` allocation; build output with `String::Builder`/`IO::Memory`.
- Concurrency (fibers / execution contexts) is opt-in and only for I/O (parallel downloads),
  not inside parsers.

### 3.6 Tooling

- `crystal spec`, with network tests tagged and excluded by default:
  `crystal spec --tag '~network'`.
- `crystal tool format --check` and [ameba](https://github.com/crystal-ameba/ameba) (dev dependency) in CI.
- GitHub Actions: Linux + macOS, Crystal latest + minimum version.
- API docs via `crystal docs` published to GitHub Pages.
- `bench/` benchmarks compared against BioRuby and Biopython on the same files.
- Benchmark protocol: pin implementation versions and input checksums; report platform,
  command, parser options, warm-up policy, records/s, input MiB/s, and peak resident memory
  for small and large FASTA, FASTQ, and GenBank corpora. Keep the raw results and script in
  `bench/`; publish relative speedups only alongside absolute measurements.

---

## 4. Version 1 — BioRuby port

The `0.x` versions below are planning targets, not gates that require every listed module.
Ship a version when its stated core exit criteria pass; move unfinished optional modules to
the coverage backlog. File paths refer to BioRuby `lib/bio/`.

### Phase 0 — Foundation (0.1.0)
- [ ] Rename module to `Bio`, add `src/bio.cr`, errors, version constant.
- [x] Add `LICENSES/provenance.md`; pin upstream commits and record licenses before imports.
- [x] Copy only the FASTA fixtures used by the first slice, with their notices.
- [x] CI pipeline, formatter, ameba, docs build.
- [x] Spec helpers: `fixture_path`, `fixture_io`, network tag.
- [x] README: scope, status table, contribution guide.
- [x] **First complete slice**: public sequence representation, `IO`-based FASTA reader,
      FASTA writer, structured parse errors, tests, and a reproducible benchmark. Test
      bounded memory across a multi-record file and parse → write → parse semantics.

Exit criteria: a user can read, transform, and write FASTA through the public API; the
fixture provenance, CI result, and benchmark command are recorded. Phase 1 and Phase 2
extend these initial types and streaming interfaces rather than replacing them.

### Phase 1 — Core data and sequences (0.2.0)

| BioRuby | Crystal | Notes |
|---|---|---|
| `data/na.rb` | `Bio::NucleicAcid` | IUPAC codes, weights, regex for ambiguity. |
| `data/aa.rb` | `Bio::AminoAcid` | 1↔3 letter names, weights. |
| `data/codontable.rb` | `Bio::CodonTable` | All NCBI translation tables; start/stop codons. |
| `sequence.rb`, `sequence/common.rb`, `generic.rb` | `Bio::Sequence`, `Bio::Sequence::Common` | Generic record + shared methods (`window_search`, `subseq`, `composition`, `total`, `randomize`, `splice`). |
| `sequence/na.rb` | `Bio::Sequence::NA` | `complement`, `reverse_complement`, `translate(frame, table)`, `gc_percent`, `gc_skew`, `molecular_weight`, `to_re`, `names`, `dna`/`rna`. |
| `sequence/aa.rb` | `Bio::Sequence::AA` | `molecular_weight`, `codes`, `names`. |
| `sequence/quality_score.rb` | `Bio::Sequence::QualityScore` | Phred/Solexa conversion. |
| `sequence/sequence_masker.rb` | `Bio::Sequence::SequenceMasker` | Mask by quality/predicate. |
| `sequence/format.rb`, `format_raw.rb` | `Bio::Sequence::Format` | Output dispatch (`seq.output(:fasta)`); writers register via macro. |
| `sequence/adapter.rb` | `Bio::Sequence::Adapter` | Macro-generated mapping from DB entries to `Bio::Sequence`. |
| `sequence/dblink.rb` | `Bio::Sequence::DBLink` | |
| `location.rb` | `Bio::Location`, `Bio::Locations` | Full INSDC location grammar: `join`, `complement`, `order`, `<`/`>` fuzzy ends, remote accessions. Write a proper tokenizer/parser. |
| `feature.rb` | `Bio::Feature`, `Bio::Feature::Qualifier` | |
| `reference.rb` | `Bio::Reference` | Includes BibTeX/EndNote/NAR/etc. formatters. |
| `map.rb` | `Bio::Map` | Genetic map/marker (low priority within phase). |

Exit criteria: the core sequence, location, and feature contracts pass their relevant
ported upstream tests and boundary cases. Reference formatters and genetic maps were
tracked separately (#30) and are implemented; RD output is not ported (see
[`MIGRATION.md`](MIGRATION.md)).

### Phase 2 — FlatFile framework and core formats (0.3.0)

The 0.3.0 gate is streaming FASTQ, GenBank, and EMBL read/write through the Phase 0
interfaces, with semantic round trips and bounded memory. The remaining aliases and
subformats in the table can follow incrementally.

| BioRuby | Crystal |
|---|---|
| `io/flatfile.rb`, `flatfile/buffer.rb`, `splitter.rb`, `autodetection.rb` | `Bio::FlatFile`, splitters, `Bio::FlatFile::AutoDetect` |
| `db.rb` | `Bio::DB`, `Bio::NCBIDB`, `Bio::EMBLDB`, `Bio::KEGGDB` base classes (tag/field tokenizers) |
| `db/fasta.rb`, `fasta/defline.rb`, `qual.rb`, `format_fasta.rb`, `format_qual.rb`, `*_to_biosequence.rb` | `Bio::FastaFormat`, `Bio::FastaNumericFormat`, `Bio::FastaDefline` (NCBI/EMBL/UniProt deflines) |
| `db/fastq.rb`, `format_fastq.rb` | `Bio::Fastq` (Sanger, Solexa, Illumina 1.3+ variants, validation) |
| `db/genbank/*` (genbank, genpept, refseq, ddbj, common, format_genbank) | `Bio::GenBank`, `Bio::GenPept`, `Bio::RefSeq`, `Bio::DDBJ` + writer |
| `db/embl/*` (embl, sptr, uniprotkb, swissprot, trembl, uniprot, common, format_embl) | `Bio::EMBL`, `Bio::UniProtKB` (aliases `SPTR`, `SwissProt`, `TrEMBL`) + writer |

Additional deliverables:
- [x] Transparent gzip input (`Compress::Gzip`) detected by magic bytes.
- [x] `Bio::FlatFile.auto(path) { |file| ... }` (yields the reader, like `open`),
      `Bio::FlatFile.foreach(path) { |entry| ... }`, and `Bio::FlatFile.open(Klass, path)`;
      `Bio::GenBank` plugs in when it defines `flat_file_splitter` and `from_flat_file`.
- [x] Round-trip specs: parse → `to_biosequence` → write → parse preserves each format's
      documented biological fields; test layout preservation only where supported.
- [x] Extend the Phase 0 benchmark to FASTQ and GenBank, then compare with pinned
      BioRuby/Biopython versions using the `bench/` protocol.

### Phase 3 — Additional database parsers (0.4.0)

Grouped by priority:

**High** (widely used)
| BioRuby | Notes |
|---|---|
| `db/gff.rb` | GFF2, GFF3 (incl. `##FASTA` section, escaping), GTF. |
| `db/pdb/*` (pdb, model, chain, residue, atom, chemicalcomponent, utils) | `Bio::PDB` hierarchy, record types, `Bio::PDB::ChemicalComponent`. Geometry utils (distance, dihedral, centroid). |
| `db/sanger_chromatogram/*` (abif, scf, chromatogram) | Binary parsing with `IO#read_bytes(Int32, IO::ByteFormat::BigEndian)`. |
| `db/newick.rb`, `db/nexus.rb` | Build a minimal `Bio::Tree` node/edge/distance model first, then parse Newick and Nexus into it. Phase 4 extends tree algorithms and output. |
| `db/medline.rb`, `db/litdb.rb` | Produce `Bio::Reference`. |

**Medium**
| BioRuby | Notes |
|---|---|
| `db/kegg/*` (genes, genome, enzyme, compound, glycan, reaction, orthology, pathway, module, drug, brite, expression, keggtab, common) | Shared `KEGGDB` tag parser; mixins (`DblinksAsHash`, `PathwaysAsHash`, ...) become Crystal modules. |
| `db/kegg/kgml.rb` | KGML XML via `XML::Reader`. |
| `db/go.rb` | GO ontology (OBO flat-file), GO annotations, external2go. |
| `db/prosite.rb` | PROSITE entries + pattern → regex conversion. |
| `db/aaindex.rb` | AAindex1 / AAindex2. |
| `db/rebase.rb` | REBASE enzyme data (feeds `util/restriction_enzyme`). |
| `db/soft.rb` | NCBI GEO SOFT (platform/series/sample). |

**Low**
| BioRuby | Notes |
|---|---|
| `db/nbrf.rb` | NBRF/PIR. |
| `db/lasergene.rb` | DNAStar Lasergene. |
| `db/transfac.rb` | TRANSFAC (licensing of data restricts testing; parser only). |
| `db/fantom.rb` | **Skip** — FANTOM XML service is gone. |

### Phase 4 — Alignment, trees, pathways, utilities (0.5.0)

Extend the Phase 3 tree model here; keep its public node and edge contracts compatible.

| BioRuby | Crystal | Notes |
|---|---|---|
| `alignment.rb` | `Bio::Alignment` | Original/sequence arrays, consensus (IUPAC), `match_line`, `convert_match`/`convert_unmatch`, `remove_all_gaps`, slicing, writers (ClustalW, FASTA, PHYLIP, MSF, Molphy). Split the 2,000+ line Ruby file into modules. |
| `tree.rb`, `tree/output.rb` | `Bio::Tree` | Generic graph tree: nodes/edges, distances, LCA, ancestors, subtree, Newick/NHX output, `remove_nonsense_nodes`, `adjacency_matrix`. |
| `pathway.rb` | `Bio::Pathway`, `Bio::Relation` | Graph algorithms: BFS/DFS, Dijkstra, Bellman-Ford, Floyd-Warshall, Kruskal, subgraph, cliques. |
| `util/restriction_enzyme/*` (30 files) | `Bio::RestrictionEnzyme` | Enzyme lookup (REBASE), double/single strand cut models, `Analysis.cut`, fragments. Largest utility; port tests first (TDD). |
| `util/contingency_table.rb` | `Bio::ContingencyTable` | Mutual information / co-evolution scores on alignments. |
| `util/sirna.rb` | `Bio::SiRNA` | Uitei / Reynolds rules, shRNA design. |
| `util/color_scheme/*` | `Bio::ColorScheme` | Zappo, Taylor, hydropathy, helix, strand, turn, buried, nucleotide. Macro-generated tables. |

### Phase 5 — Application wrappers and report parsers (0.6.0 – 0.7.0)

Two layers per tool: a **report parser** (pure, testable with fixtures) and an optional
**runner** (`Bio::Command`-based). Parsers come first; runners are thin.

**0.6.0 — BLAST family and alignment programs**
| BioRuby | Notes |
|---|---|
| `appl/blast.rb`, `blast/report.rb`, `blast/format0.rb`, `blast/format8.rb`, `blast/rexml.rb`, `blast/ncbioptions.rb` | Default text (format 0), tabular (`-outfmt 6/7`, legacy `-m 8/9`), XML (`-outfmt 5`) via streaming `XML::Reader`. Report → Iteration → Hit → HSP object model. Runner for BLAST+ (`blastn`, `blastp`, ...). |
| `appl/blast/rpsblast.rb`, `appl/bl2seq/report.rb` | RPS-BLAST, bl2seq. |
| `appl/blast/wublast.rb` | WU-BLAST (discontinued) — parser only, low priority. |
| `appl/blast/remote.rb`, `blast/genomenet.rb` | Remote BLAST: implement **NCBI BLAST URL API** first; GenomeNet/DDBJ only if endpoints still live. |
| `appl/hmmer.rb`, `hmmer/report.rb` | HMMER 2 report (add HMMER 3 in v2 via SearchIO). |
| `appl/fasta.rb`, `fasta/format10.rb` | FASTA suite `-m 10` output. |
| `appl/clustalw.rb`, `clustalw/report.rb` | |
| `appl/mafft.rb`, `mafft/report.rb`, `appl/muscle.rb`, `appl/probcons.rb`, `appl/tcoffee.rb` | Common `Bio::Alignment::Factory` interface. |
| `appl/gcg/msf.rb`, `gcg/seq.rb` | GCG MSF and sequence formats. |
| `appl/blat/report.rb`, `appl/sim4.rb`, `sim4/report.rb`, `appl/spidey/report.rb` | Spliced-alignment reports. |

**0.7.0 — Prediction, phylogenetics, and other tools**
| BioRuby | Notes |
|---|---|
| `appl/paml/*` (common, codeml, baseml, yn00, rates, reports) | Control-file builder + report parsers. |
| `appl/phylip/alignment.rb`, `phylip/distance_matrix.rb` | |
| `appl/meme/motif.rb`, `meme/mast.rb`, `mast/report.rb` | |
| `appl/emboss.rb` | Runner + `seqret`-style helpers. |
| `appl/genscan/report.rb` | |
| `appl/iprscan/report.rb` | InterProScan (legacy formats; add TSV/XML for v5). |
| `appl/psort.rb`, `psort/report.rb`, `appl/pts1.rb`, `appl/sosui/report.rb`, `appl/targetp/report.rb`, `appl/tmhmm/report.rb` | Report parsers; remote web submissions only where services still exist (verify each). |

### Phase 6 — Remote data access and indexing (0.8.0)

| BioRuby | Crystal | Notes |
|---|---|---|
| `io/ncbirest.rb` | `Bio::NCBI::REST` | E-utilities: einfo, esearch, efetch, esummary, elink, epost; API key, email, tool params; rate limit; history server (WebEnv). |
| `io/pubmed.rb` | `Bio::PubMed` | Built on `NCBI::REST`, returns `Bio::MEDLINE`. |
| `io/togows.rb` | `Bio::TogoWS` | REST client (verify service availability). |
| `io/fetch.rb` | `Bio::Fetch` | EBI dbfetch. |
| `io/registry.rb` | `Bio::Registry` | OBDA registry config (low priority). |
| `io/flatfile/index.rb`, `indexer.rb` | `Bio::FlatFileIndex` | OBDA flat index (read/write). **Drop `bdb.rb`**; optional SQLite-backed index in a separate shard. |
| `io/fastacmd.rb` | **Replace** with `blastdbcmd` wrapper. |
| `io/das.rb`, `io/hinv.rb` | **Skip** — DAS protocol and H-Inv services are retired. |

All network specs tagged `network`, plus recorded-response fixtures so the default suite
runs offline.

### Phase 7 — Hardening and 1.0.0
- [x] Support the defined 1.0 core: sequence data and operations; locations and features;
      streaming FASTA, FASTQ, GenBank, and EMBL readers and writers; a GFF3 reader;
      basic alignment and tree models; Newick input/output. Document unsupported subformats.
      *(Audited: all listed modules implemented and green; unsupported subformats are in
      [`MIGRATION.md`](MIGRATION.md).)*
- [x] Publish a module and upstream-test coverage table with passed, adapted,
      unsupported, and deferred statuses and reasons. Every supported API passes its
      applicable tests; deferred BioRuby modules are not represented as ported.
      *([`LICENSES/coverage.md`](LICENSES/coverage.md) now opens with a Phase 1–6 summary
      table: upstream path, local API, example counts, status, and reason.)*
- [x] API documentation and examples for every supported public type; a migration guide
      records deliberate differences from BioRuby.
      *([`MIGRATION.md`](MIGRATION.md); `crystal docs` builds the API reference.)*
- [x] Publish the benchmark protocol, raw results, throughput, and peak memory in README.
      *(The protocol, raw reports, and comparison tables are in
      [`bench/README.md`](bench/README.md), linked from the README's Development section; every
      finding is logged in [`optimization.md`](optimization.md).)*
- [x] Fuzz supported parsers with malformed input; failures are typed parse errors rather
      than process crashes or unbounded reads.
      *([`fuzz/`](fuzz/README.md) fuzzes the six supported parsers; mutation runs over the seed
      corpus report no findings, and malformed input raises typed `Bio::ParseError` or
      `Bio::FormatDetectionError` rather than crashing or reading without bound.)*
- [x] Verify the provenance manifest, notices, and release package contents.
      *(Every imported BioRuby fixture and notice in
      [`LICENSES/provenance.md`](LICENSES/provenance.md) was verified byte-for-byte against its
      pinned upstream commit; the tracked package contents were audited against the manifest.)*
- [ ] Freeze public API; semantic versioning from 1.0.0.
      *(The compatibility and semantic-versioning policy is documented in the README's
      Compatibility and API stability section; the freeze takes effect at the 1.0.0 tag.)*

The remaining Phase 3–6 modules form an incremental 1.x backlog. Their proposed `0.x`
labels above are planning targets and can be reassigned after the 1.0 core is ready.

### BioRuby module coverage checklist (maintain actual status)

The table lives in [`LICENSES/coverage.md`](LICENSES/coverage.md) (the module summary and the
per-case tables), with upstream path, local API, status (`ported`, `adapted`, `deferred`,
`skipped`), Crystal example counts, and reason. [`MIGRATION.md`](MIGRATION.md) holds the
BioRuby API differences and the deferred/replaced/skipped lists. Update both only when
behavior is implemented and tested.
Planned skips: `compat/features.rb`, `compat/references.rb`, `sequence/compat.rb`,
`io/das.rb`, `io/hinv.rb`, `io/flatfile/bdb.rb`, `db/fantom.rb`. Planned replacements:
`io/fastacmd.rb` → `blastdbcmd`; `appl/blast/rexml.rb` → `XML::Reader` parser.

---

## 5. Version 2 — Biopython and BioJava features not in BioRuby

Prioritized in tiers as a feature backlog. The `2.x` labels are provisional grouping
targets, not promises to ship every listed feature together. Prioritize one coherent
capability at a time with its own API, fixtures, tests, and benchmark where relevant.
Biopython's C extensions (`_pairwisealigner.c`, `kdtrees.c`, `cluster.c`, `_pwm.c`,
`_twoBitIO.c`, ...) require independent Crystal implementations where selected.

### Tier 1 — High-value, frequently requested (2.0.0)

**Pairwise alignment** (`Bio.Align.PairwiseAligner`, `Bio.Align.substitution_matrices`)
- Needleman–Wunsch, Smith–Waterman, Gotoh affine gaps, end-gap control, global/local/semiglobal.
- Score-only fast path; iterator over all optimal alignments.
- Bundled matrices: BLOSUM/PAM series, NUC.4.4, etc., loaded at compile time.
- Codon-aware alignment (`Bio.codonalign`, `_codonaligner.c`).

**Alignment formats** (`Bio.Align.*`, `Bio.AlignIO`)
- Read/write: Stockholm, A2M, MAF, bigMaf, BED, bigBed, PSL, bigPsl, SAM, UCSC chain,
  HH-suite `.hhr`, Exonerate, Mauve, tabular BLAST, Nexus, MSF, PHYLIP, Clustal, EMBOSS.
- `AlignInfo`: summary, PSSM, information content; `Align.analysis`.

**Sequence utilities** (`Bio.SeqUtils`)
- `gc_fraction` with ambiguity handling, `molecular_weight` (mono/avg, ds/ss), `six_frame_translations`.
- `MeltingTemp` (Wallace, GC, nearest-neighbor tables, salt corrections).
- `ProtParam` (pI, instability, GRAVY, aromaticity, flexibility, secondary-structure fraction, extinction coefficients), `IsoelectricPoint`.
- `CheckSum` (crc32, crc64, GCG, SEGUID), `lcc` (local composition complexity), Codon Adaptation Index.

**Extra sequence formats** (`Bio.SeqIO`)
- 2bit, nib, SFF, PHD, ACE, SeqXML, UniProt XML, SnapGene, Xdna, GCK, IntelliGenetics (ig),
  tab, GFA 1/2, IMGT, `fasta-2line`, PDB SEQRES/ATOM, mmCIF SEQRES/atom.
- Random access: `Bio::SeqIO.index` (in-memory offsets) and `index_db` (SQLite, optional shard).
- BGZF read/write (`Bio.bgzf`) with virtual offsets.

**Unified search results** (`Bio.SearchIO`, new `Bio.Blast` parser, `Bio.Blast.NCBIWWW`)
- One QueryResult → Hit → HSP → HSPFragment model across BLAST (XML/XML2/tabular/text),
  HMMER 3 (text, tblout, domtblout), Exonerate, BLAT PSL, FASTA m10, InterProScan XML, HH-suite.
- `qblast`-style NCBI remote search on top of Phase 6 HTTP layer.

### Tier 2 — Structural biology and phylogenetics (2.1.0)

**`Bio::PDB` expansion** (beyond BioRuby's PDB parser)
- SMCRA hierarchy (Structure/Model/Chain/Residue/Atom) with disorder handling.
- Parsers: mmCIF (`MMCIFParser`, `MMCIF2Dict`), BinaryCIF, PDBML; writers: PDBIO, mmCIFIO.
- Geometry: `Vector`, rotation matrices, `Superimposer`/`SVDSuperimposer`, QCP (`qcprot`).
- `NeighborSearch` on a native KD-tree; Shrake–Rupley SASA; half-sphere exposure (`HSExposure`); residue depth.
- `Polypeptide` builders (CA–CA / C–N), `Selection`, `Dice`, `FragmentMapper`.
- Internal coordinates (`internal_coords`, `PICIO`, `SCADIO`), CE-align (`cealign`).
- Wrappers: DSSP, NACCESS, PSEA. Downloads: `PDBList`, AlphaFold DB client.
- Requires a small linear-algebra module (3×3/4×4 matrices, SVD) — implement in-house.

**`Bio::Phylo` expansion**
- `TreeConstruction`: distance calculators (identity, BLOSUM62, ...), UPGMA, NJ, parsimony
  scorer/searcher (NNI), tree constructor.
- `Consensus`: strict, majority-rule, Adam; bootstrap trees and support values.
- Formats: PhyloXML, NeXML, CDAO (in addition to Newick/Nexus from v1).
- Tree utilities: rooting (midpoint/outgroup), ladderize, prune, collapse, `common_ancestor`, `trace`.
- Drawing: ASCII and SVG output.

**Motifs** (`Bio.motifs`)
- Motif, PFM/PWM/PSSM, background models, pseudocounts, consensus/degenerate consensus.
- Fast PSSM scanning (both strands), score thresholds (`thresholds.py`).
- Formats: JASPAR (pfm/sites/jaspar), MEME, MAST, TRANSFAC, AlignACE, ClusterBuster, XMS, MEME minimal.
- Optional JASPAR REST client.

### Tier 3 — Databases and web services (2.3.0)

- **Entrez**: full XML parser driven by NCBI DTD/XSD (Biopython's `Entrez.Parser`), plus
  ecitmatch, egquery, espell on top of v1 `NCBI::REST`.
- **ExPASy**: ENZYME, Prosite, Prodoc, ScanProsite client, Cellosaurus.
- **SwissProt** keyword list (`KeyWList`); **UniProt GOA** (GAF/GPA/GPI).
- **KEGG REST** client (`Bio.KEGG.REST`) complementing v1 flat-file KEGG parsers.
- **SCOP** (Cla, Des, Dom, Hie, Raf, Residues).
- **BioSQL** loader/reader (via `crystal-db`, separate optional shard).
- Skip: `Bio.UniGene` (NCBI retired UniGene).

### Tier 4 — Analysis and statistics (2.4.0)

- **Restriction** analysis à la `Bio.Restriction`: enzyme classes by supplier,
  `RestrictionBatch`, `Analysis` with print formats, REBASE-to-dictionary generator
  (complements v1 `RestrictionEnzyme`).
- **Cluster** (`Bio.Cluster`): k-means/k-medians, k-medoids, hierarchical (single/complete/
  average/centroid), SOM, PCA, distance matrices.
- **HMM** (`Bio.HMM`): Markov model builder, Baum–Welch and known-state trainers, Viterbi.
- **PopGen**: GenePop parser and utilities.
- **CAPS**: cleaved amplified polymorphic sequence detection.
- Skip deprecated/removed Biopython modules: `kNN`, `LogisticRegression`, `NaiveBayes`,
  `MarkovModel`, `pairwise2` (superseded by `PairwiseAligner`).

### Tier 5 — Niche formats and visualization (2.5.0+)

- **Sequencing**: ACE and PHD assembly formats (`Bio.Sequencing`).
- **Affy** CEL files (v3/v4); **phenotype** (Biolog phenotype microarray, curve fitting).
- **NMR** (xpk peak lists, NOE tools); **Compass** output; **EMBOSS** Primer3/PrimerSearch outputs.
- **Graphics** (`Bio.Graphics`): GenomeDiagram (linear/circular), BasicChromosome,
  Comparative, Distribution, KGML pathway rendering. Biopython relies on ReportLab — here,
  generate **SVG natively** (PDF/PNG via external converters, optional).

### v2 coverage map (Biopython → bio-crystal)

| Biopython | BioRuby equivalent (v1) | v2 action |
|---|---|---|
| `Seq`, `SeqRecord`, `SeqFeature` | `Sequence`, `Feature`, `Location` | Extend v1 types (e.g., `SimpleLocation`/`CompoundLocation` semantics, `extract`). |
| `SeqIO` | `FlatFile` + formats | Add missing formats, `index`, `index_db`. |
| `AlignIO`, `Align` | `Alignment` | Pairwise aligner, many new formats. |
| `Blast`, `SearchIO` | `appl/blast`, `appl/hmmer`, ... | Unified model, HMMER 3, more tools. |
| `PDB` | `db/pdb` (basic) | Major expansion. |
| `Phylo`, `Nexus` | `Tree`, `db/newick`, `db/nexus` | Construction, consensus, new formats. |
| `motifs` | `appl/meme` (partial) | New module. |
| `Entrez`, `Medline` | `io/ncbirest`, `io/pubmed`, `db/medline` | Full XML parser. |
| `ExPASy`, `SwissProt`, `UniProt` | `db/embl/uniprotkb`, `db/prosite` | Clients and new parsers. |
| `KEGG` | `db/kegg/*` | REST client. |
| `Geo` | `db/soft` | Covered by v1. |
| `Restriction` | `util/restriction_enzyme` | Supplier data and analysis API. |
| `Pathway` | `pathway.rb` | Covered by v1. |
| `Cluster`, `HMM`, `PopGen`, `CAPS` | — | New modules. |
| `SCOP`, `Affy`, `phenotype`, `NMR`, `Compass`, `Sequencing`, `Graphics` | — | New modules (lower priority). |
| `bgzf`, `codonalign`, `SeqUtils`, `Data.IUPACData`/`PDBData` | partial in `data/*` | New / extend. |

### 5.1 BioJava features not in BioRuby

BioJava's modules are `core`, `alignment`, `genome`, `structure`, `structure-gui`, `aa-prop`,
`protein-disorder`, `modfinder`, `ontology`, `survival`, `ws`, `protein-comparison-tool`.
Many of its features already appear in the Biopython tiers above (FASTQ variants, 2bit,
qblast, Shrake–Rupley ASA, SCOP, superposition, tree construction). Below are only the
features that are in **neither BioRuby nor the Biopython tiers**, or where BioJava goes much
further. All are **clean-room reimplementations** (see section 2).

#### Tier 1 additions (2.0.0) — sequences and genomes

**Memory-efficient sequence storage and views** (`core.sequence.storage`, `core.sequence.views`)
- 2-bit / 4-bit packed nucleotide storage for chromosome-scale sequences (4–8× less memory).
- Zero-copy views: reversed, complemented, RNA, and windowed views over one buffer.
- Lazy proxy sequences that fetch from a file offset or a remote source (UniProt, GenBank)
  only when read.
- Crystal fit: `struct` views over `Bytes` with `Indexable(UInt8)` — cheap and fast.

**Gene model hierarchy** (`core.sequence`)
- `ChromosomeSequence → GeneSequence → TranscriptSequence → ExonSequence / IntronSequence /
  CDSSequence`, with start/stop codon features, strand-aware splicing, and protein products.
- Builds on v1 `Bio::Sequence`, `Bio::Location` and GFF parsing.

**Genomic coordinate mapping** (`genome.util`, `genome.parsers`)
- Convert between genomic, mRNA/cDNA, CDS and protein coordinates (`ChromosomeMappingTools`,
  `ProteinMappingTools`) using UCSC refFlat gene positions.
- Parsers: UCSC refFlat gene positions, HGNC gene names, UCSC cytobands, GeneID GFF2,
  GeneMark GTF; GC statistics over features; split large FASTA files.
- Convert BLAST hits against UniProt into GFF3 features (`genome.homology`).

**Progressive multiple sequence alignment** (`alignment`)
- A native MSA: distance matrix → guide tree → profile–profile alignment, with refinement.
  Neither BioRuby nor Biopython has one (both call external tools).
- Linear-memory global alignment (Guan–Uberbacher), anchored pairwise alignment, and
  fractional identity/similarity scorers. Extends the Tier 1 pairwise aligner.
- Substitution matrices built from AAindex2 (reuses the v1 `Bio::AAindex` parser) and scaled
  matrices.

**Generic ontologies** (`ontology`)
- OBO 1.4 parser and an ontology graph model (terms, synonyms, triples, relationship
  traversal, ancestor/descendant queries) for GO, SO, ChEBI, HPO and others.
  Generalises BioRuby's GO-only parser.

#### Tier 2 additions (2.1.0) — structure core

Added alongside the Biopython `Bio::PDB` expansion:
- **Native DSSP secondary-structure assignment** (`structure.secstruc`): hydrogen bonds,
  bridges, ladders, helices, plus DSSP file read/write. Biopython only wraps the external
  `mkdssp` program.
- **Biological assemblies** (`structure.quaternary`): build assemblies from PDB/mmCIF
  transformation operators.
- **Crystallography** (`structure.xtal`): space groups (symop library), unit cell, Bravais
  lattices, crystal-symmetry mates and lattice building.
- **Contacts and interfaces** (`structure.contact`): grid-based atom/residue contact search,
  protein–protein interface detection with buried surface area, and interface clustering.
- **Structure perception**: bond inference (`BondMaker`), formal charges, entity detection,
  SEQRES-to-ATOM alignment, and identifiers for residue ranges and substructures.
- **Chemical Component Dictionary** (`structure.chem`): on-demand download and caching of
  ligand definitions with bonds. Extends BioRuby's `ChemicalComponent` parser.
- **SIFTS** (`structure.io.sifts`): residue-level mappings from PDB to UniProt.
- **Nucleic-acid base-pair parameters** (`structure.basepairs`): 3DNA-style shear, stretch,
  stagger, buckle, propeller, opening, and step parameters.
- **Density maps** (`structure.io.density`): CCP4/MRC map reader and EMDB/PDBe map fetching.
- **Local PDB mirror** (`LocalPDBDirectory`): directory layout, obsolete-entry handling,
  automatic download.
- Skip **MMTF** read/write: RCSB has retired the format. Use BinaryCIF (Biopython tier) instead.

#### Tier 2b (2.2.0) — structure comparison and classification

- **Pairwise structural alignment**: CE, CE-CP (circular permutations), and FATCAT rigid and
  flexible (`structure.align.ce`, `.fatcat`). Biopython has only CE-align.
- **Multiple structure alignment** (`structure.align.multiple`): Monte-Carlo optimised MSTA
  with block/block-set model.
- **Quaternary structure alignment** (`QsAlign`): compare whole assemblies.
- **Symmetry detection**: quaternary point-group and helical symmetry, plus stoichiometry
  (`structure.symmetry.core`); internal repeat symmetry (CE-Symm, `symmetry.internal`).
- **Subunit clustering** (`structure.cluster`) by sequence and structure similarity.
- **Domain assignment**: PDP algorithm (`structure.domain.pdp`).
- **Classification databases**: CATH and ECOD (`structure.cath`, `structure.ecod`), next to
  SCOP from Tier 3.
- **Alignment output**: AFPChain-style XML and FATCAT/CE text output, so results can be
  checked against the RCSB tools.

#### Tier 3 additions (2.3.0) — protein analysis and services

- **PROFEAT descriptors** (`aa-prop.profeat`): composition/transition/distribution features
  for machine learning. Extends Biopython's `ProtParam` with user-defined element/amino-acid
  mass tables.
- **Protein disorder prediction**: RONN (`protein-disorder`). Neural-network model weights
  must be reimplemented from the paper/data, or obtained under a compatible licence.
- **Protein modifications** (`modfinder`): registry of PSI-MOD/RESID modifications and
  detection of PTMs, crosslinks and attached ligands in structures; PhosphoSitePlus dataset
  parser.
- **Remote HMMER** (`ws.hmmer`): EBI HMMER web API (hmmscan/phmmer) client returning SearchIO
  objects.

#### Tier 4 additions (2.4.0) — biostatistics

- **Survival analysis** (`survival`): Kaplan–Meier estimator, log-rank test, Cox proportional
  hazards (Breslow/Efron ties, strata, Wald test, residuals). Kaplan–Meier plots as SVG through
  the Tier 5 graphics layer.
- Needs a small numeric module (matrix inverse/Cholesky) shared with Tier 2 geometry.

#### Out of scope from BioJava
- `structure-gui`, `protein-comparison-tool`: Swing/Jmol desktop GUIs and Java Web Start.
- `ForesterWrapper`: Java-specific bridge (Phylo output is covered by Biopython-derived formats).
- Java infrastructure (`SoftHashMap`, `ConcurrencyTools`, XML writers): replaced by Crystal stdlib.

### BioJava coverage map

| BioJava module | Already covered by | New in bio-crystal from BioJava |
|---|---|---|
| `core` | v1 sequences, FASTA/GenBank/EMBL, BLAST parsers; Biopython CheckSum (CRC64) | Packed storage, views, proxy loaders, gene model hierarchy, AAindex matrices |
| `alignment` | Biopython PairwiseAligner, Phylo TreeConstruction | Progressive MSA, Guan–Uberbacher, anchored aligner |
| `genome` | v1 FASTQ/GFF; Biopython 2bit | Coordinate mapping, refFlat/HGNC/cytoband/GeneMark parsers, BLAST→GFF3 |
| `structure` | v1 PDB; Biopython PDB tier (mmCIF, SASA, superposition, SCOP) | DSSP, assemblies, crystallography, interfaces, CE-CP/FATCAT/multiple/quaternary alignment, symmetry, PDP, CATH/ECOD, SIFTS, base pairs, density maps |
| `aa-prop` | Biopython ProtParam | PROFEAT descriptors, custom mass tables |
| `protein-disorder` | — | RONN |
| `modfinder` | — | PTM registry and detection |
| `ontology` | v1 GO parser | Generic OBO ontologies |
| `survival` | — | Kaplan–Meier, Cox regression |
| `ws` | Biopython qblast | EBI HMMER client |
| `structure-gui`, `protein-comparison-tool` | — | Skipped |

---

## 6. Testing strategy

1. **Inventory upstream tests before each module** (BioRuby `test/unit/bio/**`). Record
   each as passed, adapted, unsupported, or deferred with a reason; translate relevant
   assertions and add Crystal-specific cases for ownership, types, and error behavior.
2. **Fixtures**: import only the BioRuby `test/data/*` or Biopython `Tests/` files used
   by a supported feature. Keep copied bytes intact and record commit, path, license,
   and checksum in the provenance manifest.
3. **Round-trip tests** for every writer against its documented semantic fields;
   separately test byte-exact output only for formats that promise it.
4. **Cross-implementation checks**: a script (outside CI) that runs BioRuby/Biopython on the
   same inputs and diffs JSON dumps against bio-crystal output.
5. **Property tests** for sequence ops (e.g., `revcomp(revcomp(s)) == s`, translation frames).
6. **Fuzzing** parsers before 1.0 and 2.0.
7. **Network** tests tagged and run on a nightly schedule only.

---

## 7. Milestones summary

| Release | Content |
|---|---|
| 0.1.0 | Foundation plus a usable FASTA read/transform/write slice, tests, provenance, and benchmark |
| 0.2.0 | Data tables, sequences, locations, features; references as ready |
| 0.3.0 | FlatFile plus FASTQ/GenBank/EMBL read and write; FASTA integration; additional subformats as ready |
| 0.4.0 target | GFF3, minimal Tree, Newick; additional Phase 3 parsers as ready |
| 0.5.0 target | Basic Alignment and expanded Tree; Phase 4 utilities as ready |
| 0.6.0–0.8.0 targets | Incremental Phase 5–6 application, service, and indexing modules as ready |
| **1.0.0** | Supported core gate in Phase 7, documented coverage, provenance, benchmarks, API freeze |
| 1.x | Deferred BioRuby modules from Phases 3–6, released independently |
| 2.0.0 | Pairwise aligner, alignment formats, SeqUtils, new SeqIO formats, SearchIO · *BioJava:* packed storage/views, gene models, coordinate mapping, progressive MSA, OBO ontologies |
| 2.1.0 | Bio::PDB expansion, Phylo expansion, motifs · *BioJava:* native DSSP, assemblies, crystallography, interfaces, SIFTS, chem-comp dictionary |
| 2.2.0 | *BioJava:* CE-CP/FATCAT/multiple/quaternary structure alignment, symmetry, PDP domains, CATH/ECOD |
| 2.3.0 | Entrez XML, ExPASy, UniProt GOA, KEGG REST, SCOP, BioSQL · *BioJava:* PROFEAT, RONN disorder, PTM detection, EBI HMMER |
| 2.4.0 | Restriction analysis, Cluster, HMM, PopGen, CAPS · *BioJava:* survival analysis |
| 2.5.0+ | Niche formats, Graphics (SVG) |

---

## 8. Risks and mitigations

| Risk | Mitigation |
|---|---|
| Ruby dynamism (String subclassing, `method_missing`, duck typing) doesn't map to Crystal | Decide core types in Phase 1 and document them; accept API differences where needed and list them in a "Differences from BioRuby" doc. |
| Compile times grow with a large shard | Granular requires; avoid heavy generic instantiation; keep macros simple. |
| Upstream web services are retired or changed | Verify each endpoint before porting; prefer NCBI/EBI official REST APIs. |
| Union-type explosion from auto-detected parsers | Abstract `Bio::DB` base + explicit `.as(T)`; generic `FlatFile(T)` when format is known. |
| Scope creep (BioRuby + Biopython is huge) | Gate 1.0 on its named core; maintain an honest coverage table and ship remaining modules incrementally. |
| Licensing mistakes when porting code | Pin source commits; record each copied file and fixture in the provenance manifest; verify notices before release. |
| LGPL contamination from BioJava | Never translate BioJava source; implement from papers; review PRs touching BioJava-inspired modules. |
| Structure algorithms (CE, FATCAT, DSSP, symmetry) are hard to verify | Validate against RCSB/BioJava/mkdssp outputs on a benchmark set of PDB entries (comparing output only, not code). |

---

## 9. Open decisions

1. **Namespace**: `Bio::` (recommended, BioRuby-compatible) vs keeping `Bio::Crystal`.
2. **Sequence storage**: `Bytes` (fastest, mutable buffers) vs `String` (simpler API). Recommendation: `String` publicly, `Bytes` internally for hot paths.
3. **API fidelity**: keep BioRuby method names (`naseq`, `aaseq`, `seq.complement`) vs adopt Biopython/Crystal naming where they differ. Recommendation: BioRuby names in v1, add Biopython-style aliases in v2 only where they add clarity.
4. **Optional shards**: monorepo with sub-shards (`bio-crystal-sqlite`, `bio-crystal-graphics`) vs everything in one shard behind requires.
