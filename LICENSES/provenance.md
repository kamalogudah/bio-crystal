# Upstream provenance and import procedure

This inventory records files copied into `bio-crystal`. The repository's own
Crystal code is MIT licensed under the top-level [`LICENSE`](../LICENSE).
An upstream project's repository license is a starting point, not proof that
every file or biological record in its tree has the same rights.

## Pinned upstream snapshots and license boundaries

| Project | Commit | Boundary and source of terms | Imported here |
| --- | --- | --- | --- |
| [BioRuby](https://github.com/bioruby/bioruby) | `47968752183684dd950a07c658e3779302c79103` | [`COPYING`](https://github.com/bioruby/bioruby/blob/47968752183684dd950a07c658e3779302c79103/COPYING) offers the Ruby license or 2-clause BSDL; [`BSDL`](https://github.com/bioruby/bioruby/blob/47968752183684dd950a07c658e3779302c79103/BSDL) contains its terms. [`LEGAL`](https://github.com/bioruby/bioruby/blob/47968752183684dd950a07c658e3779302c79103/LEGAL) lists exceptions, including GPL/LGPL samples and separately restricted UniProt records. Check file headers and data origins too. | Two FASTA test fixtures and their license/notice files below. |
| [Biopython](https://github.com/biopython/biopython) | `590285be7eaed8a21e5fc14290a66e591ea70ed8` | [`LICENSE.rst`](https://github.com/biopython/biopython/blob/590285be7eaed8a21e5fc14290a66e591ea70ed8/LICENSE.rst) says the Biopython License Agreement applies by default; some individual files explicitly offer BSD 3-Clause as an alternative. Inspect each header, fixture origin, and any bundled data terms before copying. | None. |
| [NCBI genetic codes](https://ftp.ncbi.nlm.nih.gov/entrez/misc/data/gc.prt) | `gc.prt` Version 4.6 (`Last-Modified: Wed, 10 Jun 2020 17:12:15 GMT`), pinned by the SHA-256 below because the FTP file has no commit history | Data produced by NCBI, a U.S. Government agency, and not subject to copyright in the United States; the [NCBI policy](https://www.ncbi.nlm.nih.gov/home/about/policies/) asks that NCBI be credited as the source. The file names its original contributors in its header comments, which are kept. | `gc.prt` and the codon tables transcribed from it (below). |
| [BioJava](https://github.com/biojava/biojava) | `8f151db1d376ed0311979bd6bc2131f0eea11c1a` | [`LICENSE`](https://github.com/biojava/biojava/blob/8f151db1d376ed0311979bd6bc2131f0eea11c1a/LICENSE) is LGPL-2.1. Module or data files can have additional notices. | None. |

The BioJava **clean-room rule** is: use its public feature list as a checklist
only. Do not copy or translate BioJava source, tests, or fixtures into this MIT
shard. Implement from independently published specifications and papers; compare
behavior with observed outputs without using its implementation as a template.
Review any BioJava-inspired contribution against this rule. A public database
record found in a BioJava test still needs its own provenance and rights check.

## Imported files

All checksums are SHA-256 of the exact upstream bytes. The selected BioRuby
FASTA files are not listed as exceptions in its pinned `LEGAL`; the BSDL option
in `COPYING` is recorded for these repository fixtures. The underlying sequence
records have no separate source attribution in these files, so their data rights
must be checked again at release review.

| Upstream path at pinned commit | Applicable license / required notice | Destination | SHA-256 |
| --- | --- | --- | --- |
| `test/data/fasta/example1.txt` | BioRuby BSDL option; retain [`COPYING`](BioRuby-COPYING), [`BSDL`](BioRuby-BSDL), and [`LEGAL`](BioRuby-LEGAL) via [`NOTICE`](../NOTICE). | `spec/fixtures/fasta/example1.txt` | `7b441d36bd74e2bb8662c58aee4fd9003efe79a59eb0449558f4855d839c3bf8` |
| `test/data/fasta/example2.txt` | BioRuby BSDL option; same required notice files. | `spec/fixtures/fasta/example2.txt` | `228e65bbb2986163fae76f27c57f046d0b3bc3f76cabd0f9f8dc65e6ad31460a` |
| `COPYING` | BioRuby's licensing statement; preserve verbatim. | `LICENSES/BioRuby-COPYING` | `5aa669eff3739ec0aed66dd1b5fbbd30cdcc4187616996c33fd21634f518a4ad` |
| `BSDL` | BioRuby's 2-clause BSDL text; preserve verbatim. | `LICENSES/BioRuby-BSDL` | `a5e3042dacb53eebda91f3b1caefbfec8307711df8c4ed1ed20e4e97c43307a4` |
| `LEGAL` | BioRuby's exception/copyright notices; preserve verbatim. | `LICENSES/BioRuby-LEGAL` | `d115520d3f27bf19f5dd8c941fde93c062b5d7188435decaaa497a5686e01618` |

| NCBI `gc.prt` (Version 4.6) | U.S. Government work; credit NCBI via [`NOTICE`](../NOTICE). | `spec/fixtures/ncbi/gc.prt` | `2aecbdd09ecc5e0d233c105090a593737298ef93d88f6bc0c1bef26df6051a04` |

`example1.txt` supplies a multi-record, wrapped FASTA sample with spaces in
sequence lines; `example2.txt` supplies a single record with mixed case. They
are reserved for the first FASTA reader/writer slice. `gc.prt` is the
source of every built-in `Bio::CodonTable`;
[`codon_table_spec.cr`](../spec/bio/data/codon_table_spec.cr) parses it and
checks each table against the compiled data. No other upstream fixture has
been imported.

## Transcribed data

These values were typed into Crystal source from the files below; no upstream
code was copied. Checksums are of the upstream file at the pinned commit.

| Upstream file | Values taken | Original source (as cited upstream) | Destination | SHA-256 of upstream file |
| --- | --- | --- | --- | --- |
| BioRuby `lib/bio/data/na.rb` (BSDL option) | Nucleotide weights for a, c, g, t, u; deoxyribose/ribose phosphate, hydrogen, and water weights; the IUPAC ambiguity code sets | Weights calculated with BioPerl's `Bio::Tools::SeqStats`; codes from Faisst and Meyer, Nucleic Acids Res. 20:3-26 (1992), and the INSDC feature table | `src/bio/data/na.cr` | `850ef4c7403ac98b365d1988c407c61b9a3dd4b5b6762baec2b037bb5066553e` |
| BioRuby `lib/bio/data/aa.rb` (BSDL option) | One- and three-letter codes, names, and residue weights | IUPAC-IUBMB nomenclature; weights from AAindex FASG760101 (Fasman, *Handbook of Biochemistry and Molecular Biology*, 3rd ed., 1976) | `src/bio/data/aa.cr` | `bf576ddcba497d15cd6c5f8afe632c6b9cf38de7251f9071c252b0ba93f2054b` |
| NCBI `gc.prt` (above) | `id`, first `name`, `ncbieaa`, and `sncbieaa` of all 27 genetic codes | NCBI Taxonomy genetic codes | `src/bio/data/codon_table.cr` | `2aecbdd09ecc5e0d233c105090a593737298ef93d88f6bc0c1bef26df6051a04` |
| BioRuby `lib/bio/db/fasta/defline.rb` (BSDL option; not a `LEGAL` exception) | The `NSIDs` table of database codes and their fields, the `KillWords` list, and the defline parsing rules (identifier, colon, and word patterns; EC number and bracket scanning; word splitting and trimming) | NCBI `formatdb` documentation and WU-BLAST identifier FAQ, as cited upstream | `src/bio/db/fasta/defline.cr` | `fcdfd55ef2a8d8cd372434d71e0eb3b0ccbf401c9975a167925082ee9ea7068e` |

BioRuby's `lib/bio/data/codontable.rb` (SHA-256
`46669654ec3aaabc3ee528abea9e34b869d2046f8d199f1919b12203236d4b8c`) was read
for its API only. Its tables are an older NCBI snapshot (17 codes, ending at
23), so the data comes from `gc.prt` instead.

BioRuby's `lib/bio/sequence/quality_score.rb` (SHA-256
`c2d70f1176a0963fa87abac2a9e66d5e06e36bb81a2bd273f17eb95b0901efe7`) and
`lib/bio/sequence/sequence_masker.rb` (SHA-256
`abc2025635a695ff52d0f746c035e16a2369da9c08c064ea5dbeab9df9e37d22`) were read
for their API and for the published Phred and Solexa formulas only;
`src/bio/sequence/quality_score.cr` and `src/bio/sequence/masker.cr` are
independent implementations, and no upstream code or fixture was copied.

BioRuby's `lib/bio/feature.rb` (SHA-256
`c81e5b88bd493dd28a434d6b7c90381bf1bbe1eadaeba28d826bc1d615e6dd91`),
`lib/bio/sequence/dblink.rb` (SHA-256
`7b7700570bfd70021b052ab7b62c95ff2313c1c39a181387d101f56e31446c58`), and
`lib/bio/sequence/format.rb` (SHA-256
`53b39789a0a9a69f55ec1c2e22db861b38a827f6625ce17f2cda5e9ab1a14412`) were read
for their API and feature-table layout only. `src/bio/feature.cr` and
`src/bio/sequence/dblink.cr` are independent implementations; the list of
unquoted qualifiers comes from the value formats in the INSDC Feature Table
Definition Document, not from BioRuby (which quotes any value with a
non-digit). No upstream code or fixture was copied.

BioRuby's `lib/bio/io/flatfile.rb` (SHA-256
`84792c667f395994d596ffed28458790133c913524acbe3f9e65d70cbd023d5b`),
`lib/bio/io/flatfile/buffer.rb` (SHA-256
`4e0e8b0a29a36f3a258fde71bf198c067ad34dbdaced2e8929183f8d692bcbf1`),
`lib/bio/io/flatfile/splitter.rb` (SHA-256
`53fa09ff87513a6284c2a54ed8c2079a5cbb32fb13d34e34b9fbd07da7a11326`),
`lib/bio/io/flatfile/autodetection.rb` (SHA-256
`66225091db1d345efa5bd726f73be3759c8c25c0e50700bb202c0d234f8cfe2e`), and
`lib/bio/db.rb` (SHA-256
`c6dd11c7ae74dd0a91d17dbcf7b2137638bca7698215bbfe7039658f15d69b2d`) were read
at the pinned commit for their API (`open`, `auto`, `foreach`, entry
positions, splitter roles, and the `NCBIDB`/`EMBLDB` tag rules) only.
`src/bio/io/flat_file.cr`, `src/bio/io/flat_file/*.cr`, and
`src/bio/db/tagged.cr` are independent implementations; no upstream code,
test, or fixture was copied. The tokenizer and FlatFile specs use original
test text. No BioJava source was consulted.

`src/bio/db/fasta/defline.cr` is a Crystal port of BioRuby's `defline.rb` under its BSDL
option, recorded above, so that `Bio::FastaDefline` gives the same results; the `ENA` code,
versioned-accession and UniProtKB field parsing, and duplicate-free `accessions` are additions
written from NCBI, ENA, and UniProt header documentation. BioRuby's `lib/bio/db/fasta.rb`
(SHA-256 `3274262b991fb8e18cf467f750aa077dbe0458262af5f5094d03b0fa82bfb804`),
`lib/bio/db/fasta/qual.rb` (SHA-256
`50c95a33c14d14fc0f93f7fd1858ce8a547d648b297e952d1de56bc791f9adf6`),
`lib/bio/db/fasta/format_qual.rb` (SHA-256
`11435edd1f11ef00ae7a83405555d774386902a62d886d3261cf13ef77ed86e3`),
`lib/bio/db/fasta/fasta_to_biosequence.rb` (SHA-256
`be1fbf4bc481f11772ca1961afb6187ee7a40073254fefad0010a42d88a6d731`), and
`lib/bio/db/fasta/qual_to_biosequence.rb` (SHA-256
`7f3997bde56110f67c646884ace71637ef925f58a3fa4edf625aefe6e165a7ce`) were read for their API,
QUAL line layout, and field mapping only; `src/bio/db/fasta/format.cr`, `qual.cr`, and
`qual_writer.cr` are independent implementations. The defline, QUAL, and FASTA conversion
specs use original headers and scores. Their expected defline and accession values were
produced by running BioRuby at the pinned commit on those original headers, outside this
repository; no BioRuby test source, test data, or output file is included. No BioJava source
was consulted.

## Procedure for each future import

1. Select the smallest set of files a supported feature or test actually uses.
   Record the exact upstream commit SHA and repository URL; never use a moving
   branch or tag as the only reference.
2. Inspect each file header, repository license, exception list, adjacent
   notices, and original biological data source. Identify the applicable
   license and every copyright/attribution condition. If rights are unclear,
   defer the import or create original test data.
3. Download the exact file from the pinned commit to a temporary location.
   Calculate `sha256sum` on that file. **Before copying it into this repository**,
   add one manifest row with upstream path, commit (in the snapshot table or
   row), license, required notices, destination, and SHA-256. Record any
   notices themselves as imported files.
4. Copy the file byte-for-byte; do not normalize line endings, wrap sequence
   lines, edit headers, or strip trailing whitespace. Preserve required license
   and copyright text in `NOTICE` and `LICENSES/`, and link it from the row.
5. Verify each destination against its recorded checksum (`sha256sum
   spec/fixtures/fasta/* spec/fixtures/ncbi/*` for the current set). Add the upstream test case to
   the [coverage table](coverage.md) with `passed`, `adapted`,
   `unsupported`, or `deferred` and a reason. Add Crystal boundary specs as the
   relevant parser or writer is implemented. Keep network specs tagged
   `network` and excluded in the default offline run.
6. Before publishing a release, review all manifest rows, data origins,
   preserved notices, dependency licenses, and proposed distribution terms.
   Resolve ambiguous rights or remove the file before release.
