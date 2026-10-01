# FASTA upstream test coverage

Status is against the current Crystal implementation, not against upstream.
`deferred` means the relevant FASTA reader/writer is not implemented yet.
Update this table as tests are adapted; link each Crystal spec and give a
reason for any unsupported behavior. The pinned BioRuby snapshot is recorded
in [`provenance.md`](provenance.md). No upstream test
source has been copied.

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| `test/unit/bio/db/test_fasta.rb` | FASTA record parsing, IDs, definitions, sequence extraction, record boundaries | deferred | First slice reader pending; use imported multi-record and mixed-case fixtures plus malformed-input boundary specs. |
| `test/unit/bio/db/fasta/test_fasta_to_biosequence.rb` | Conversion to sequence model | deferred | Public sequence representation pending. |
| `test/unit/bio/db/fasta/test_defline.rb` | Rich FASTA definition parsing | deferred | Basic ID/description in first slice; specialized header fields belong to a later format expansion. |
| `test/unit/bio/db/fasta/test_defline_misc.rb` | Additional definition variants | deferred | Specialized header parsing belongs to later format expansion. |
| `test/unit/bio/io/test_flatfile.rb` | Generic flat-file streaming, including FASTA | deferred | First slice uses an `IO` reader; shared FlatFile framework is Phase 2. |
| `test/unit/bio/io/flatfile/test_splitter.rb` | Delimiter-based record splitting | deferred | Shared FlatFile framework is Phase 2; first slice should cover multi-record FASTA directly. |
| `test/unit/bio/io/flatfile/test_buffer.rb` | Internal buffer behavior | deferred | Phase 2 internal framework; no direct Crystal equivalent yet. |
| `test/unit/bio/io/flatfile/test_autodetection.rb` | Format autodetection | deferred | Phase 2; first slice takes explicit FASTA input. |
| `test/unit/bio/db/fasta/test_format_qual.rb` | QUAL writer | deferred | QUAL is outside the FASTA-only first slice. |
| `test/unit/bio/appl/test_fasta.rb` | External FASTA application | unsupported | External application integration belongs in an optional shard. |
| `test/functional/bio/appl/test_fasta.rb` | External FASTA application | unsupported | Requires external tools; core shard remains dependency-free. |
| `test/unit/bio/io/test_fastacmd.rb` | `fastacmd` process client | unsupported | Requires an external tool; an optional integration can track this later. |

For the first slice, add Crystal specs for empty input, empty sequence,
multi-record boundaries, wrapped lines, mixed case, whitespace policy,
missing headers, malformed headers, and final lines without a newline. Test
parse → write → parse semantics and bounded memory separately. Network tests
must use the `network` tag and stay offline in the default spec run.
