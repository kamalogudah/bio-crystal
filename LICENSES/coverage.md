# FASTA upstream test coverage

Status is against the current Crystal implementation, not against upstream.
`adapted` means the upstream behavior is checked by a Crystal spec restated
with original test data; `partial` means only some test cases in the file
apply yet, with the rest listed below. Update this table as tests are adapted;
link each Crystal spec and give a reason for any unsupported behavior. The pinned BioRuby snapshot is recorded
in [`provenance.md`](provenance.md). No upstream test
source has been copied.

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
| `test/unit/bio/io/flatfile/test_autodetection.rb` | Format autodetection | deferred | Phase 2; first slice takes explicit FASTA input. |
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

### Crystal boundary specs

[`reader_spec.cr`](../spec/bio/db/fasta/reader_spec.cr) covers empty and blank
input, empty sequences, a bare `>`, multi-record boundaries, wrapped and
over-long lines, mixed case, whitespace and CRLF, missing headers, invalid
characters and headers, a final line without a newline, every input chunk
size, and error line/offset/entry context.
[`writer_spec.cr`](../spec/bio/db/fasta/writer_spec.cr) covers wrapping and
header rules and rejecting records that would not read back unchanged.
[`round_trip_spec.cr`](../spec/bio/db/fasta/round_trip_spec.cr) covers parse →
write → parse semantics, the read/transform/write workflow, and bounded heap
growth over a 64 MiB stream. No FASTA spec uses the network.
