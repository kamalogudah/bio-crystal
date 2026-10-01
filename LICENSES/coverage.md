# Upstream test coverage

Status is against the current Crystal implementation, not against upstream.
`adapted` means the upstream behavior is checked by a Crystal spec restated
with original test data; `partial` means only some test cases in the file
apply yet, with the rest listed below. Update this table as tests are adapted;
link each Crystal spec and give a reason for any unsupported behavior. The pinned BioRuby snapshot is recorded
in [`provenance.md`](provenance.md). No upstream test
source has been copied.

## FASTA

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| `test/unit/bio/db/test_fasta.rb` | FASTA record parsing, IDs, definitions, sequence extraction, record boundaries | adapted (partial) | [`reader_spec.cr`](../spec/bio/db/fasta/reader_spec.cr) "BioRuby header and sequence semantics"; per-case status [below](#testfastarb). |
| `test/unit/bio/db/fasta/test_fasta_to_biosequence.rb` | Conversion to sequence model | adapted (partial) | `Bio::Fasta::Reader` yields `Bio::Sequence` directly; per-case status [below](#test_fasta_to_biosequencerb). |
| `test/unit/bio/test_sequence.rb` | `Bio::Sequence::NA`/`AA` construction, slicing, composition, complement, translation | deferred | NA/AA types are Phase 1. The generic cases (blank sequence has size 0; `[start, count]` is zero-based) are mirrored in [`sequence_spec.cr`](../spec/bio/sequence_spec.cr). |
| `test/unit/bio/db/fasta/test_defline.rb` | Rich FASTA definition parsing | deferred | Basic ID/description in first slice; specialized header fields belong to a later format expansion. |
| `test/unit/bio/db/fasta/test_defline_misc.rb` | Additional definition variants | deferred | Specialized header parsing belongs to later format expansion. |
| `test/unit/bio/io/test_flatfile.rb` | Generic flat-file streaming, including FASTA | deferred | `Bio::Fasta::Reader` streams FASTA from any `IO` ([`round_trip_spec.cr`](../spec/bio/db/fasta/round_trip_spec.cr) checks bounded memory); the shared `Bio::FlatFile` API is Phase 2. |
| `test/unit/bio/io/flatfile/test_splitter.rb` | Delimiter-based record splitting | deferred | Shared FlatFile framework is Phase 2; first slice should cover multi-record FASTA directly. |
| `test/unit/bio/io/flatfile/test_buffer.rb` | Internal buffer behavior | deferred | Phase 2 internal framework; no direct Crystal equivalent yet. |
| `test/unit/bio/io/flatfile/test_autodetection.rb` | Format autodetection | adapted (partial) | FASTA cases adapted in [`format_detector_spec.cr`](../spec/bio/format_detector_spec.cr); per-case status [below](#shared-contracts). |
| `test/unit/bio/db/fasta/test_format_qual.rb` | QUAL writer | deferred | QUAL is outside the FASTA-only first slice. |
| `test/unit/bio/appl/test_fasta.rb` | External FASTA application | unsupported | External application integration belongs in an optional shard. |
| `test/functional/bio/appl/test_fasta.rb` | External FASTA application | unsupported | Requires external tools; core shard remains dependency-free. |
| `test/unit/bio/io/test_fastacmd.rb` | `fastacmd` process client | unsupported | Requires an external tool; an optional integration can track this later. |

### `test_fasta.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestFastaFirstName` (all six) | adapted | `first_name` is `Bio::Sequence#entry_id`. An empty header gives `nil`, not `""`. |
| `test_entry_id`, `test_definition` (KEGG locus header) | adapted | Entry ID is the first word; definition is the whole header. |
| `test_seq`, `test_length`, `test_naseq`, `test_nalen` sequence values | adapted | Wrapped lines are joined; residue case is preserved. |
| `test_entry_id` (`gi\|…` header) | deferred | BioRuby special-cases NCBI `gi` IDs; this slice returns the whole first word. Rich deflines are Phase 2. |
| `test_identifiers`, `test_gi`, `test_accession(s)`, `test_acc_version`, `test_locus` | deferred | `Bio::FastaDefline` parsing is Phase 2. |
| `test_naseq_class`, `test_aaseq`, `test_aalen` | deferred | `Bio::Sequence::NA`/`AA` are Phase 1. |
| `test_entry`, `test_data`, `test_entry_overrun`, `test_query` | unsupported | The streaming reader does not keep raw entry text. Revisit with `Bio::FlatFile` in Phase 2. |
| `test_delimiter` (`DELIMITER`, `RS`) | unsupported | Records are split by a byte scanner, not a delimiter constant. Revisit with Phase 2 splitters. |

### `test_fasta_to_biosequence.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_seq` | adapted | The reader yields the sequence directly. |
| No-accession `test_entry_id`, `test_definition` | adapted | Same first-word and whole-header rules. |
| Locus `test_entry_id`, `test_definition` | adapted | Same rules; double spaces in the definition are kept. |
| GI and multi-accession `test_entry_id`, `test_definition` | deferred | These expect accession-based IDs and a definition without the ID, which need Phase 2 defline parsing. |
| `primary_accession`, `secondary_accessions`, `other_seqids` | deferred | Accession fields are added to `Bio::Sequence` in Phase 1 and filled from deflines in Phase 2. |

## Data tables

Upstream tests for `Bio::NucleicAcid`, `Bio::AminoAcid`, and `Bio::CodonTable`, read at the
pinned BioRuby commit; no test source copied. The Crystal types are modules and immutable
values, so BioRuby's mutable constant hashes (`NAMES`, `WEIGHT`, `TABLES`, ...) and instance
forms (`Bio::NucleicAcid.new`) become lookup methods. Deliberate differences are listed per case.

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| `test/unit/bio/data/test_na.rb` | IUPAC codes, names, weights, `to_re` | adapted | [`na_spec.cr`](../spec/bio/data/na_spec.cr) "BioRuby test_na.rb"; per-case status below. |
| `test/unit/bio/data/test_aa.rb` | One/three-letter codes, names, `to_re` | adapted | [`aa_spec.cr`](../spec/bio/data/aa_spec.cr) "BioRuby test_aa.rb"; per-case status below. |
| `test/unit/bio/data/test_codontable.rb` | Built-in and custom codon tables | adapted | [`codon_table_spec.cr`](../spec/bio/data/codon_table_spec.cr) "BioRuby test_codontable.rb"; per-case status below. |

### `test_na.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_NAMES` (`NAMES['a'] == 'a'`) | adapted | The lower-case `NAMES` entries are regex fragments; `bases('a')` gives `"a"` and `bases('y')` gives `"ct"`. |
| `test_NAMES_1_to_name`, `test_accessor`, `test_name` | adapted | `name('A')` is `"Adenine"`, in either case. `M` is named `"Amino"` (IUPAC), not BioRuby's `"aroMatic"`, and `N` is `"Any"`. |
| `test_WEIGHT`, `test_weight` | adapted | `weight('a')` is 135.15. Symbol keys (`:adenine`, `:water`, ...) become `weight(Char)` and `WATER_WEIGHT`-style constants. |
| `test_weight_rna` | adapted | A free base's weight does not depend on RNA, so `weight(Char)` takes no `rna` flag. `weight(String, rna: true)` weighs polymers; a one-base `String` is a polymer too, unlike BioRuby. |
| `test_to_re` | adapted | Same pattern source and the argument is unchanged. The regex ignores case, and symbols that are not codes raise `ArgumentError` instead of becoming `.`. |
| `test_names`, `test_na` | unsupported | They return the mutable `NAMES` hash. Tables are not exposed as mutable values; use the lookup methods. |

### `test_aa.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_bio_aminoacid`, `test_13`, `test_one2three`, `test_to_3_*` | adapted | `to_3` accepts a one-letter code, three-letter code, or name in any case. |
| `test_1n`, `test_one2name`, `test_three2name` | adapted | `name` accepts any form. Ambiguity names are plain (`"asparagine or aspartic acid"`), without BioRuby's `[DN]` suffixes. |
| `test_to_1_*`, `test_three2one`, `test_name2one`, `test_name2three` | adapted | `to_1` and `to_3` resolve any form; the separate `one2three`-style methods are not ported. |
| `test_to_re` | adapted | Same pattern source. The regex ignores case and `*` matches a literal stop; unknown symbols raise `ArgumentError` instead of becoming `.`. |

### `test_codontable.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_Definitions`, `test_definition` | adapted | Names follow NCBI `gc.prt` 4.6 (`"Standard"`, not `"Standard (Eukaryote)"`). |
| `test_Starts`, `test_start` | adapted | Code 1 starts are NCBI's `ttg ctg atg`; BioRuby adds `gtg`. Other codes also follow the current NCBI starts. |
| `test_stops`, `test_stop`, `test_start_codon?`, `test_stop_codon?` | adapted | Same results. Predicates also accept `U` and ambiguity codes, and count NCBI's context-dependent stops (codes 27, 28, 31). |
| `test_Tables`, `test_table`, `test_each` | adapted | No `TABLES` hash: `ncbieaa` gives the 64 residues in `TCAG` order, and the table is `Enumerable` over codon/residue pairs. |
| `test_self_accessor`, `TestCodonTable#test_Tables` | adapted | `CodonTable[id]` returns a shared immutable table; unknown ids raise `KeyError`. All 27 NCBI codes are present (BioRuby has 17) and are checked against `gc.prt`. |
| `test_self_copy`, `test_set_accessor` | adapted | Tables are immutable; `with(codon, residue)` returns a modified copy and leaves the shared table unchanged. |
| `test_accessor` | adapted | `["tra"]` and `["tar"]` resolve to `*`. `[]` raises `KeyError` where BioRuby returns `nil`; `[]?` returns `nil`, and `translate` returns `X`. |
| `test_revtrans` | adapted | `reverse_translate('M')`; an unknown residue gives `[]`, not `nil`. |

## Shared contracts

Upstream tests for the contracts in [`CONTRACTS.md`](../CONTRACTS.md): coordinates, ownership,
detection, and record conversion. Read at the pinned BioRuby commit; no test source copied.

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| `test/unit/bio/test_location.rb` | INSDC location strings to `Bio::Location(s)` | adapted (partial) | Coordinate results adapted; string parsing is Phase 1. Per-case status below. |
| `test/unit/bio/test_db.rb` | `Bio::DB` base and tag/field access | adapted (partial) | Abstract entry contract adapted; tag tokenizers are Phase 2. Per-case status below. |
| `test/unit/bio/io/flatfile/test_autodetection.rb` | Format autodetection | adapted (partial) | Per-case status below. |
| `test/unit/bio/sequence/test_common.rb` | `Bio::Sequence::Common` methods | adapted (partial) | Per-case status below. |
| `test/unit/bio/io/flatfile/test_buffer.rb` | `BufferedInputStream` (gets, ungets, prefetch, file-open arguments) | deferred | Ruby `IO` wrapper with no Crystal counterpart yet; Phase 2 FlatFile decides. The reader's own buffer reuse is checked in [`reader_spec.cr`](../spec/bio/db/fasta/reader_spec.cr) "buffer reuse and ownership". |

### `test_location.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_normal` (`123..456`, strand 1) | adapted (partial) | [`coordinates_spec.cr`](../spec/bio/coordinates_spec.cr): `from_one_based(123, 456)` is `122...456`, forward strand by default. Parsing the string is Phase 1. BioRuby keeps one-based positions; bio-crystal converts at this boundary. |
| `test_hat` (`754^755`) | adapted (partial) | A site between bases is the empty span `754...754` ("maps INSDC sites between bases to empty spans"). Parsing and the `carat` flag are Phase 1. |
| `test_complement` (`complement(53^54)`) | adapted (partial) | Strand -1 is `Bio::Strand::Reverse` ("represents INSDC complement(<345..>500)"). Parsing is Phase 1. |
| `test_should_not_modify_argument`, `test_replace_single_base` | deferred | Location string parsing and `replace(...)` are Phase 1. |
| `TestLocationsRoundTrip` (`test_locations_to_s`, `test_locations_roundtrip`) | deferred | Formatting and parsing the full grammar (`join`, `order`, fuzzy and remote positions) are Phase 1; the span fields they need exist. |

### `test_db.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestDB#test_entry_id` (`NotImplementedError`) | adapted | `entry_id`, `definition`, and `to_biosequence` are `abstract def`s, so a subclass that omits one fails to compile; no runtime spec is possible. [`db_spec.cr`](../spec/bio/db_spec.cr) checks a complete subclass. |
| `TestDB#test_open`, `test_tags`, `test_exists`, `test_get`, `test_fetch` | deferred | Tag-based field access belongs to the Phase 2 flat-file base classes. |
| `TestNCBIDB`, `TestEMBLDB` | deferred | `Bio::NCBIDB`/`Bio::EMBLDB` tokenizers are Phase 2. |

### `test_autodetection.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_fastaformat` | adapted | Both BioRuby fixtures detect as `"FASTA"` ([`format_detector_spec.cr`](../spec/bio/format_detector_spec.cr)). |
| `test_fastanumericformat` | adapted (partial) | The same numeric text is not detected as FASTA ("does not match numeric quality files"). Detecting it as QUAL waits for the QUAL format. |
| All other formats (`test_genbank`, `test_embl`, `test_fastq`, `test_blast`, …) | deferred | Each is added with its format, which registers a matcher; ambiguity between matchers raises instead of choosing. |

### `test_common.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_to_s`, `test_seq`, `TestSequenceCommonSubseq#test_to_s_returns_self_as_string` | adapted | [`sequence_spec.cr`](../spec/bio/sequence_spec.cr): `seq` and `to_s` return the stored `String` itself. |
| `test_subseq_*` (one-based `subseq`, errors below 1) | deferred | `subseq` is Phase 1. It will keep BioRuby's one-based arguments as a documented boundary that converts with `Bio::Span.from_one_based`, which already rejects positions below 1. |
| `test_to_str`, `test_push`, `test_concat`, `test_sum`, `test_window_search`, `test_total`, `test_composition`, `test_splicing`, normalize and randomize classes | deferred | `Bio::Sequence::Common` is Phase 1. `to_str` has no Crystal equivalent (no implicit conversion), and `push`/`concat` mutate, which `Bio::Sequence` does not allow. |

## Crystal boundary specs

[`reader_spec.cr`](../spec/bio/db/fasta/reader_spec.cr) covers empty and blank
input, empty sequences, a bare `>`, multi-record boundaries, wrapped and
over-long lines, mixed case, whitespace and CRLF, missing headers, invalid
characters and headers, a final line without a newline, every input chunk
size, and error line/offset/entry context.
[`writer_spec.cr`](../spec/bio/db/fasta/writer_spec.cr) covers wrapping and
header rules and rejecting records that would not read back unchanged.
[`round_trip_spec.cr`](../spec/bio/db/fasta/round_trip_spec.cr) covers parse →
write → parse semantics, the read/transform/write workflow, and bounded heap
growth over a 64 MiB stream, plus layout normalization. The same reader spec
also covers lenient recovery and logging, and records that survive buffer
reuse. [`coordinates_spec.cr`](../spec/bio/coordinates_spec.cr),
[`format_detector_spec.cr`](../spec/bio/format_detector_spec.cr), and
[`db_spec.cr`](../spec/bio/db_spec.cr) cover the shared contracts.
The data table specs cover every IUPAC code, invalid symbols (gaps, stops,
digits, non-ASCII), empty input, ambiguous codons that do and do not resolve,
context-dependent stops, every NCBI code against `gc.prt`, and sharing tables
between fibers. [`selective_require_spec.cr`](../spec/selective_require_spec.cr)
compiles each data module's documented lookups with only its own `require`.
No spec uses the network.
