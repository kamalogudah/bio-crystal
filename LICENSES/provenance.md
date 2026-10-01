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

`example1.txt` supplies a multi-record, wrapped FASTA sample with spaces in
sequence lines; `example2.txt` supplies a single record with mixed case. They
are reserved for the first FASTA reader/writer slice. No other upstream fixture
has been imported.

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
   spec/fixtures/fasta/*` for the current set). Add the upstream test case to
   the [coverage table](coverage.md) with `passed`, `adapted`,
   `unsupported`, or `deferred` and a reason. Add Crystal boundary specs as the
   relevant parser or writer is implemented. Keep network specs tagged
   `network` and excluded in the default offline run.
6. Before publishing a release, review all manifest rows, data origins,
   preserved notices, dependency licenses, and proposed distribution terms.
   Resolve ambiguous rights or remove the file before release.
