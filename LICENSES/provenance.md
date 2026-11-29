# Upstream provenance and import procedure

## Domains and structure classification (issue #53)

`src/bio/structure/domains.cr`, `src/bio/structure/quaternary_symmetry.cr`,
`spec/bio/structure/domains_spec.cr`, and
`spec/bio/structure/quaternary_symmetry_spec.cr` are independently written. No
upstream code, tests, or fixtures were imported; there is no upstream artifact
to pin or checksum. The PDP module implements a documented geometric
heuristic, not a translation of the original PDP implementation. CATH and ECOD
identifiers are parsed from their published identifier conventions (including
the ECOD X/H/T/F hierarchy and AlphaFold domain IDs). No BioJava source was
copied or translated. The reference-structure specs read the already pinned
wwPDB entries `1AIE`, `3SSI`, `2HHB`, `1HHO`, and `1UBQ` (see the wwPDB archive
row below); no new fixture was added. The applicable upstream test inventory
is deferred and its status is recorded in
[`coverage.md`](coverage.md#domains-and-structure-classification-issue-53).

## Unified SearchIO results and HMMER 3 (issue #43)

`src/bio/search_io.cr`, `src/bio/search_io/`, `src/bio/ncbi/qblast.cr`, and
their specs under `spec/bio/search_io/` and `spec/bio/ncbi/qblast_spec.cr`
are independently written. **No upstream source, test, or fixture was
imported, read, or translated** for this work, so there is no upstream
artifact to pin or checksum and no manifest row is added. No BioJava source
was copied or translated. The class design (query result, hit, HSP, fragment)
follows the layering BioPerl and Biopython's SearchIO document publicly; the
code is not derived from either.

Every fixture is original, invented, and written to the layout the program's
documentation describes:

| Directory | Contents and how it was made |
| --- | --- |
| `spec/fixtures/search_io/cross/` | One 60-base match of an invented query to an invented target, in BLAST tabular, XML, and XML2, PSL, FASTA `-m 10`, and Exonerate, on the same and on opposite strands. Written by `spec/fixtures/search_io/generate_cross.py`. |
| `spec/fixtures/search_io/hmmer3/` | `hmmsearch` and `hmmscan` text reports, and `--tblout` and `--domtblout` tables, for an invented 80-position model and invented sequences. Written by `generate_hmmer3.py` in HMMER 3.4's layout; the programs were not run. |
| `spec/fixtures/search_io/exonerate/` | `vulgar:` and `cigar:` records with `C4 Alignment:` headers, written by hand. |
| `spec/fixtures/search_io/hhsuite/` | One `.hhr` file of invented sequences, written by hand to hhsearch 3.3's layout. |
| `spec/fixtures/search_io/interproscan/` | Two invented proteins in InterProScan 5 XML, written by hand. |
| `spec/fixtures/search_io/qblast/` | NCBI BLAST URL API pages (the `QBlastInfoBegin` blocks of Put and status responses). **Written by hand to the documented layout, except `recorded_put.html` and `recorded_status_waiting.html`, which are real NCBI pages recorded 2026-11-20 with `record.sh` (RID `G14SZU7E014`; the search stayed WAITING for 30 minutes, so no real READY page or report was captured).** The report replayed by the specs is the original BLAST+ 2.16.0 `spec/fixtures/blast/blastp.xml`. |

The HMMER 3, Exonerate, HH-suite, and InterProScan layouts were written from
the programs' public documentation and the author's knowledge of their
output, so a field that real output prints differently from these fixtures
would not have been caught. Recording real outputs from the installed programs
(pinning the program version, and checksumming each file here) is the way to
close that gap.

The v1 BLAST, HMMER 2, FASTA, and BLAT fixtures used by the adapter specs are
the ones already described below.

## SeqUtils calculations (issue #41)

`src/bio/seq_utils.cr`, `spec/bio/seq_utils_spec.cr`, and
`SEQUTILS.md` are independently written. No upstream code, tests, or
fixtures were imported for these files, so there is no upstream artifact to
pin or checksum. No BioJava source was copied or translated. The CRC and
SEGUID test vectors are short published algorithm check strings written
inline in the specs; see `SEQUTILS.md` for definitions and conventions.
Checksum outputs were compared with published examples in Biopython 1.88's
`Bio.SeqUtils.CheckSum` API documentation (upstream file is covered by its
Biopython License Agreement / BSD 3-Clause option; no source or fixture was
copied): <https://biopython.org/docs/1.88/api/Bio.SeqUtils.html>.

This inventory records files copied into `bio-crystal`. The repository's own
Crystal code is MIT licensed under the top-level [`LICENSE`](../LICENSE).
An upstream project's repository license is a starting point, not proof that
every file or biological record in its tree has the same rights.

The published shard includes the tracked source, specifications, fixtures,
documentation, `LICENSE`, `NOTICE`, and `LICENSES/` files. The runtime dependency
list is empty; `ameba` is a development dependency only. The top-level MIT
license applies to original code. Imported BioRuby material retains the BSDL
option and notices below, UniProtKB records retain CC BY 4.0 attribution, and
the FASTQ examples retain their README permission and citation. These terms
travel with the package and are not replaced by its `license: MIT` metadata.

## Pinned upstream snapshots and license boundaries

| Project | Commit | Boundary and source of terms | Imported here |
| --- | --- | --- | --- |
| [BioRuby](https://github.com/bioruby/bioruby) | `47968752183684dd950a07c658e3779302c79103` | [`COPYING`](https://github.com/bioruby/bioruby/blob/47968752183684dd950a07c658e3779302c79103/COPYING) offers the Ruby license or 2-clause BSDL; [`BSDL`](https://github.com/bioruby/bioruby/blob/47968752183684dd950a07c658e3779302c79103/BSDL) contains its terms. [`LEGAL`](https://github.com/bioruby/bioruby/blob/47968752183684dd950a07c658e3779302c79103/LEGAL) lists exceptions, including GPL/LGPL samples and separately restricted UniProt records. Check file headers and data origins too. | Two FASTA test fixtures, the 51 FASTQ example files of Cock et al. (2010), two GenBank/GenPept records, two EMBL records, three CC BY 4.0 UniProtKB records, four BLAST reports, five PAML codeml outputs and control files, one MAST hit list, one LITDB entry, three Sanger chromatograms (one ABIF, two SCF), two HMMER 2 reports, two ClustalW alignments, one GCG MSF alignment, three sim4 reports, two bl2seq reports, one RPS-BLAST report, and their license/notice files below. |
| [Biopython](https://github.com/biopython/biopython) | `590285be7eaed8a21e5fc14290a66e591ea70ed8` | [`LICENSE.rst`](https://github.com/biopython/biopython/blob/590285be7eaed8a21e5fc14290a66e591ea70ed8/LICENSE.rst) says the Biopython License Agreement applies by default; some individual files explicitly offer BSD 3-Clause as an alternative. Inspect each header, fixture origin, and any bundled data terms before copying. | None. |
| [NCBI genetic codes](https://ftp.ncbi.nlm.nih.gov/entrez/misc/data/gc.prt) | `gc.prt` Version 4.6 (`Last-Modified: Wed, 10 Jun 2020 17:12:15 GMT`), pinned by the SHA-256 below because the FTP file has no commit history | Data produced by NCBI, a U.S. Government agency, and not subject to copyright in the United States; the [NCBI policy](https://www.ncbi.nlm.nih.gov/home/about/policies/) asks that NCBI be credited as the source. The file names its original contributors in its header comments, which are kept. | `gc.prt` and the codon tables transcribed from it (below). |
| [NCBI E-utilities](https://www.ncbi.nlm.nih.gov/books/NBK25501/) | Responses recorded 2026-10-09 by `spec/fixtures/eutils/record.sh` (PubMed build `Build-2026.10.08.23.37`), pinned by the SHA-256s below because the service has no versions | Responses produced by NCBI, a U.S. Government agency, and not subject to copyright in the United States; the [NCBI policy](https://www.ncbi.nlm.nih.gov/home/about/policies/) asks that NCBI be credited. PubMed citations are NLM data, but publishers may hold copyright in abstracts, so every `AB`/`OAB` field is replaced by a placeholder. | 21 recorded responses in `spec/fixtures/eutils/` (below). |
| [wwPDB archive](https://www.wwpdb.org/) | Entries downloaded 2026-10-22 from `https://files.rcsb.org/download/<ID>.pdb` (RCSB PDB, PDB format 3.3), pinned by the SHA-256s below with each file's `Last-Modified` date, because the archive has no commits | The wwPDB [usage policy](https://www.wwpdb.org/about/usage-policies) makes the data files of the PDB archive available under the [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) public domain dedication and encourages users to attribute the original authors of the structure data. | Three entries in `spec/fixtures/pdb/` (below). |
| [BioJava](https://github.com/biojava/biojava) | `8f151db1d376ed0311979bd6bc2131f0eea11c1a` | [`LICENSE`](https://github.com/biojava/biojava/blob/8f151db1d376ed0311979bd6bc2131f0eea11c1a/LICENSE) is LGPL-2.1. Module or data files can have additional notices. | None. |

The BioJava **clean-room rule** is: use its public feature list as a checklist
only. Do not copy or translate BioJava source, tests, or fixtures into this MIT
shard. Implement from independently published specifications and papers; compare
behavior with observed outputs without using its implementation as a template.
Review any BioJava-inspired contribution against this rule. A public database
record found in a BioJava test still needs its own provenance and rights check.

GFF3 (`Bio::GFF3`) imports nothing. BioRuby's `test/unit/bio/db/test_gff.rb` was read at
the pinned commit only to inventory its cases; it builds its records from inline text, and the
specs restate those cases with original records (see [`coverage.md`](coverage.md#gff3)). The
format follows the Sequence Ontology GFF3 specification (version 1.26); no BioJava source was
consulted.

Trees (`Bio::Tree`) and Newick (`Bio::Newick`) import nothing. BioRuby's
`test/unit/bio/db/test_newick.rb` (SHA-256
`7c286aa14155675349458bc971d226018d630b21136a5d0aed083f85c357fc84`),
`test/unit/bio/test_tree.rb` (SHA-256
`8e7180c932f9089515e04d1b80814edf2c35c43bdfea6a2f660b046b93906255`), and
`test/unit/bio/db/test_nexus.rb` were read at the pinned commit only to inventory their cases;
the specs restate them with original trees (see [`coverage.md`](coverage.md#trees-and-newick)).
For the Phase 4 algorithms and Newick/NHX output, `lib/bio/tree.rb` (SHA-256
`dc30e3e3b4581e18232c462db9f7cc9efa8332cb2270a5439b3eef61d2138bfd`) and
`lib/bio/tree/output.rb` (SHA-256
`17ea33c97e003b34b9c275dfe4fa76db47d85b93d7dd551a4e844fa57d6db1fe`) were read only to list
the behaviours to cover and the differences to document; no code was translated, as the
immutable rooted model shares none of BioRuby's graph-based implementation. The format follows
the PHYLIP Newick description (<https://phylipweb.github.io/phylip/newicktree.html>) and the
NHX tag convention; `unroot` follows the documented behaviour of ape's `unroot` (no source
read). No BioJava or Biopython source was consulted.

Alignments (`Bio::Alignment`) are a Crystal port of BioRuby's `lib/bio/alignment.rb` (SHA-256
`da8f7d2014c10029443383287799a38d3212bc4e8b5733feb9fb35db8f0f3e33`; Copyright (C) 2003, 2005,
2006 GOTO Naohisa) under its BSDL option, recorded above, so that consensus, match lines, gap
handling, name cleaning, and the ClustalW, FASTA, PHYLIP, MSF, and MOLPHY writers give the same
results; `Bio::Alignment::MsfFormatter.checksum` ports `Bio::GCG::Seq.calc_checksum` from
`lib/bio/appl/gcg/seq.rb` (SHA-256
`4aae0d8bde943bf48bd28128c9a9206ba0d75a437420f3023c58d0035edc7f40`) the same way. The
immutable model, the module split, and the documented differences are new. BioRuby's
`test/unit/bio/test_alignment.rb` (SHA-256
`26080b340327d505f3f2d50b91d8b935803e12323ba4845edd09386a2d99d444`) was read only to inventory
its cases; the specs restate them with original sequences (see
[`coverage.md`](coverage.md#alignments)). No test source or data is copied. The files in
`spec/fixtures/alignment/` are original: invented sequences written by these writers and
compared byte for byte with the output of BioRuby 2.0.6 on the same input. No Biopython or
BioJava source was consulted; Biopython 1.88's `Bio.AlignIO` was run only as an outside reader
of the output.

Reference citation styles (`Bio::Reference`) and genetic maps (`Bio::Map`) port behaviour
from BioRuby under its BSDL option, recorded above; no file is imported. The citation styles
are a Crystal port of the formatters in `lib/bio/reference.rb` (SHA-256
`6ab8b77b9542615a3117e4abec8a53f7ecc6a6cdb02664a39716d2af5c966664`; Copyright (C) 2001, 2006,
2008 Toshiaki Katayama, Ryan Raaum, Jan Aerts), so that each style lays out its fields as
BioRuby does; the field cleaning, LaTeX and URL escaping, key checks, DOI output, and PubMed
URL are new. `Bio::Map` keeps the module and method names of `lib/bio/map.rb` (SHA-256
`6cebe3741e51ddecc3698a644e8b3d26ce79c16bf6c86b6342b01b3d6be5decc`; Copyright (C) 2006 Jan
Aerts) under the same option; its storage, typing, position checks, and ordering are new.
BioRuby's `test/unit/bio/test_reference.rb` (SHA-256
`d4f8666fb4feeba5ad264bd5190395b3e1e13cb72b3718ad9661fd75ecb662dd`) and
`test/unit/bio/test_map.rb` (SHA-256
`dca4449203d7909e2bd1794d51ae1ff374d96cb8a26dae9cc881ca68591c4e5f`) were read at the pinned
commit only to inventory their cases; the specs restate them with original references,
markers, and maps (see [`coverage.md`](coverage.md#references-and-citation-formats) and
[`coverage.md`](coverage.md#genetic-maps)). The expected citations in
`spec/bio/reference_spec.cr` are the output of BioRuby 2.0.6 for those original references.
No test source or data is copied. No Biopython or BioJava source was consulted.

External programs (`Bio::Command`) import nothing. BioRuby's `lib/bio/command.rb` (SHA-256
`41b3eaaae3842fef5a1a3bb57064f7f1751eae57af0a044987471e22dcffb7f4`),
`test/unit/bio/test_command.rb` (SHA-256
`0f0a637a6e55d4662d8d0c0abfbcb72e9cb6326e02468d6eadb3ed4f6166fcda`),
`test/functional/bio/test_command.rb` (SHA-256
`6518efe0c6719b692b591b37531665f35d0182e50880a4f6bdcd1427efa33214`),
`test/network/bio/test_command.rb` (SHA-256
`0f601cf30ab7c8b786a14fa323a204c577f878063207eb3682fae485b596d3ed`), and
`test/data/command/echoarg2.sh` (SHA-256
`8899571341d86d26900d235b234fe156034d4177a8dca172cebac099cf05391e`) were read at the pinned
commit only to list the behaviours to cover (see [`coverage.md`](coverage.md#external-programs));
no code was translated, since the runner is built on Crystal's `Process.new` with argument
arrays. The test programs in `spec/support/command/` are original. No Biopython or BioJava
source was consulted.

BLAST reports (`Bio::Blast`) import four BioRuby reports (listed below) and no code.
BioRuby's `lib/bio/appl/blast.rb` (SHA-256
`45f837cc43b54798c535f30afe92c0330ee4aa3d630710bb6987c16d9f2284a0`),
`lib/bio/appl/blast/report.rb` (SHA-256
`86d9fc9175ffc7ec4ec04af26140be437186eb2f533abea96872c65af120546a`),
`lib/bio/appl/blast/format0.rb` (SHA-256
`bdaa706ea5bfc501145f36c6f6c67c5a91b981cd458764d9290bbfd78e853b89`),
`lib/bio/appl/blast/format8.rb` (SHA-256
`e5de459c710c3a819f17ed3f6e37ff708dd34b040ab063191418911d01581e0b`),
`lib/bio/appl/blast/rexml.rb` (SHA-256
`bfd93b105ccd8608df03e69076b80165ef72b4c7578922a779c3071ad364bf0f`), and
`lib/bio/appl/blast/ncbioptions.rb` (SHA-256
`345225a780c91d01ce15b07a5458aeb369f738c8ebf1de765ab1bc07e83d60e1`) were read at the pinned
commit only to list the fields, legacy layouts, and quirks to cover (such as the left-out
iterations of `blastall` 2.2.18 XML) and the differences to document; the readers are new code
for the streaming model, with a line parser for text and tabular reports and libxml2's
`XML::Reader` for XML. Its tests `test/unit/bio/appl/blast/test_report.rb` (SHA-256
`5c594a1d27cc0df53fd742624e3432ade45e5b7f0a04715856c3ebb177cc8ceb`),
`test/unit/bio/appl/test_blast.rb` (SHA-256
`426dfb0f018d2e50d8b3d49c74c37c8a67964d9e3facabd4ae95b4a9916f65aa`),
`test/unit/bio/appl/blast/test_ncbioptions.rb` (SHA-256
`6eb352cc3d4e477a8b79a5ccad49ff12878c5a6897e5ae805cf451a9ecd9fdbf`),
`test/unit/bio/appl/blast/test_rpsblast.rb` (SHA-256
`3c64c828275aed53e60e6d03b9cd6f13f33deab55cc38dcad5a23648157e1a7a`),
`test/unit/bio/appl/bl2seq/test_report.rb` (SHA-256
`e09fa6635d8ea55f76d4f55bc8aa124937f384b212fa66bfa8c8daa234baa077`),
`test/network/bio/appl/test_blast.rb` (SHA-256
`fa79d918dacf14b7067dc739803056a7b042b53eff2cf7f05da8c09323a2b45e`),
`test/network/bio/appl/blast/test_remote.rb` (SHA-256
`e5ab96a61b39d1f8ed01f41623b42f0c85c2c4c708534e88ff0822351c71839b`), and the BLAST cases of
`test/unit/bio/io/flatfile/test_autodetection.rb` were read to inventory their cases (see
[`coverage.md`](coverage.md#blast)); no test source is copied.

The other files in `spec/fixtures/blast/` are original. `invent.py` writes random (seeded)
protein and nucleotide sequences, and variants of them made by point changes, insertions,
deletions, reverse complement, and back-translation, to `proteins.fa`, `protein_queries.fa`,
`nucleotides.fa`, `nucleotide_queries.fa`, and `translated_queries.fa`; no record comes from a
database. `generate.sh` searches them with NCBI BLAST+ 2.16.0 (the `ncbi/blast` Docker image,
pinned by digest `sha256:d7329b9c524e9d16009d6a132c292fc0c255a9eb23f02f4fda211287fcec4699`;
`VERSION` holds its `-version` output) and writes `blastp`, `blastn`, and `blastx` reports in
text (`.txt`), XML (`.xml`), tabular (`.tsv`), commented tabular (`.commented.tsv`), and
commented tabular with named columns (`.fields.commented.tsv`), `blastn.fields.tsv`, and
PSI-BLAST reports (`psiblast.txt`, `psiblast.xml`, `psiblast.commented.tsv`). BLAST+ is a U.S.
Government work (NCBI) in the public domain; its output carries no third-party data here. Text
reports print the time of the run as the database's "Posted date", so regenerating changes
only that line. No Biopython or BioJava source was consulted. The original files are
`VERSION`, `blastn.commented.tsv`, `blastn.fields.commented.tsv`,
`blastn.fields.tsv`, `blastn.tsv`, `blastn.txt`, `blastn.xml`, `blastp.commented.tsv`,
`blastp.fields.commented.tsv`, `blastp.tsv`, `blastp.txt`, `blastp.xml`, `blastx.commented.tsv`,
`blastx.fields.commented.tsv`, `blastx.tsv`, `blastx.txt`, `blastx.xml`, `generate.sh`,
`invent.py`, `nucleotide_queries.fa`, `nucleotides.fa`, `protein_queries.fa`, `proteins.fa`,
`psiblast.commented.tsv`, `psiblast.txt`, `psiblast.xml`, `translated_queries.fa`.

PAML, PHYLIP, MEME/MAST, and EMBOSS reports (`Bio::PAML`, `Bio::Phylip`, `Bio::Meme`,
`Bio::EMBOSS`) import six BioRuby fixtures (listed below) and no code. BioRuby's
`lib/bio/appl/paml/common.rb` (SHA-256
`f51e3d86da609f98b69d5b9ad2e3ee16d6e4ed9085966cc5e973dfac1204d050`),
`lib/bio/appl/paml/common_report.rb` (SHA-256
`a6bf1e607f9d94f754900c1e5d14d1a42dbaf70b9f123ef8f37cefd5bcef7163`),
`lib/bio/appl/paml/codeml.rb` (SHA-256
`c2bf12cf6488e7d2f3d6f10c8cf762f4865c8bdf8f2630d9aabb7374f2336143`),
`lib/bio/appl/paml/codeml/report.rb` (SHA-256
`e68c2fb738adbb7e5acfc86c413e64407e0ae99f761de934e195210ef0e2a94b`),
`lib/bio/appl/paml/codeml/rates.rb` (SHA-256
`12567fe7006ba7132a429618989bf69bfe47e2ffbdc9b5d86c06b0bcb91bda5d`),
`lib/bio/appl/paml/baseml.rb` (SHA-256
`57e1ba4b3a8b914c9165e6ac4c99e9c8d3229bc6bab99c4befc99e0fbe4c8808`),
`lib/bio/appl/paml/baseml/report.rb` (SHA-256
`9a4c272ea61596c13451459b6dcf3b386a3149ca20f972bd1b2ac0177ab82734`),
`lib/bio/appl/paml/yn00.rb` (SHA-256
`17fc612d7db16c1035adc7979da1d611a667210fb0a6bc94f50e7b6b600649cb`),
`lib/bio/appl/paml/yn00/report.rb` (SHA-256
`bd7d8221c4272671781bf8f07a4405f30bb0b1ac804c0077da34cdb361678fff`),
`lib/bio/appl/phylip/alignment.rb` (SHA-256
`74ab9a941fc46def4555c416d5502eaf884d8fe7da4499b14a57df98c5d15ec2`),
`lib/bio/appl/phylip/distance_matrix.rb` (SHA-256
`24455644af9afe549c082972df362c5caa3d3eea3db29b2298f975a05d3c6626`),
`lib/bio/appl/meme/mast.rb` (SHA-256
`049a1b347bca7ab4da381faa5462a083b8179f1a9da0f78910d8257202545475`),
`lib/bio/appl/meme/mast/report.rb` (SHA-256
`76c792a5489122379fb2babc428df70a6dffcfb0c98c36ab84b4377a601d6ac7`),
`lib/bio/appl/meme/motif.rb` (SHA-256
`7176b41894d500bb58fb39b86ba1e71601b5d8edb4f0054347c6a529ae6e8e19`), and
`lib/bio/appl/emboss.rb` (SHA-256
`deb9645f09998c1f6f5dbef7a97a2e5fb491328634ab4d50f09b2f1afa8ec2e1`) were read at the pinned
commit only to list the fields, defaults, and quirks to cover and the differences to document;
the parsers are new code that reads each report's layout line by line, and the runners are
built on `Bio::Command`. BioRuby's baseml and yn00 reports are empty classes, and it has no
MEME report parser or EMBOSS report parser, so those parsers follow the programs' own output,
checked against the fixtures below. The control-file defaults of `Bio::PAML::Codeml`,
`Baseml`, and `Yn00` are the values BioRuby chose (parameter names and numbers, not code). Its
tests `test/unit/bio/appl/paml/test_codeml.rb` (SHA-256
`2655e4d54333730df3da5f2e8a50b6334372afeb1ef76ac4b9e5d4298cb6383a`),
`test/unit/bio/appl/paml/codeml/test_rates.rb` (SHA-256
`6ca9a122158df0a041e5bdadc966ad813e00a39003ee8cfa0b7e21a52fd536a6`),
`test/unit/bio/appl/paml/codeml/test_report.rb` (SHA-256
`e63b924619d50a7e31ac08b2c63396e7229259808af11d742f45e6f5c5a91a3b`),
`test/unit/bio/appl/paml/codeml/test_report_single.rb` (SHA-256
`5d7a42b3817bab81a0d90dd657aa1bb74e4fe4fb75501e63cd53f34bdcd99521`),
`test/unit/bio/appl/meme/test_mast.rb` (SHA-256
`950ddde79bcfdeb37c3c43cad0a2a60cab27df5539c1eb088f4411464808133e`),
`test/unit/bio/appl/meme/test_motif.rb` (SHA-256
`008a325ed4d51b674aceb8b04fc630a08858a6f19c7cf6fb4a98bc5b17b1f39d`), and
`test/unit/bio/appl/meme/mast/test_report.rb` (SHA-256
`60e9fcfe36ef69e95511954056361f86cbd8ca764552b7ccb8e57e7e95361473`) were read to inventory
their cases (see [`coverage.md`](coverage.md#paml)); no test source is copied. BioRuby has no
PHYLIP or EMBOSS tests. No Biopython or BioJava source was consulted.

The other files in `spec/fixtures/paml/`, `spec/fixtures/phylip/`, `spec/fixtures/meme/`, and
`spec/fixtures/emboss/` are original. Each directory's `invent.py` writes random (seeded)
sequences, or variants of them made by point changes, insertions, and deletions, and its
`generate.sh` runs the program on them in a container image pinned by digest, recording the
program's version in `VERSION`: PAML 4.10.10
(`quay.io/biocontainers/paml@sha256:0cc80584314881e9695926a4c0c83fa396dd9d261c8a7d67a27615bdf9ca259d`;
the codon alignment itself is simulated by PAML's `evolver`), PHYLIP 3.697
(`quay.io/biocontainers/phylip@sha256:567ca7014610bee983b4b773c14f95e3466e60edcb30e73d6296f586786768aa`),
the MEME suite 5.5.9
(`quay.io/biocontainers/meme@sha256:d7190afc62a2a1e2a050ab165274014b4d5a8ef559f8bbced405c57d2bf86353`),
and EMBOSS 6.6.0
(`quay.io/biocontainers/emboss@sha256:a9bf499a690de7950a3f553793ea45daa947c63946a43edaefdbcfb0e9960a97`).
The program outputs carry no third-party data: their sequences are the invented ones, and
their text is the programs' own report layout. The original files are, in `paml/`:
`VERSION`, `aaml.rates`, `aaml.txt`, `baseml.rates`, `baseml.txt`, `codeml-m0.txt`,
`codeml-m0m3.txt`, `codeml-m1m2.txt`, `codeml-m7m8.txt`, `codeml.ctl`, `codons.phy`,
`generate.sh`, `invent.py`, `proteins.phy`, `species.tree`, `yn00.txt`; in `phylip/`:
`VERSION`, `dna.boot.dist`, `dna.boot.phy`, `dna.dist`, `dna.interleaved.phy`,
`dna.lower.dist`, `dna.sequential.phy`, `generate.sh`, `invent.py`, `protein.dist`,
`protein.phy`; in `meme/`: `VERSION`, `dna.mast.txt`, `dna.meme.txt`, `dna.motifs.txt`,
`dna.norc.mast.txt`, `generate.sh`, `invent.py`, `planted.tsv`, `protein.mast.txt`,
`protein.meme.txt`, `proteins.fa`, `sequences.fa`; in `emboss/`: `VERSION`, `dna.fa`,
`dna_end.fa`, `dnas.fa`, `generate.sh`, `invent.py`, `needle.endgaps.txt`, `needle.pair.txt`,
`needle.txt`, `protein.fa`, `proteins.fa`, `revseq.fa`, `seqret.embl`, `transeq.fa`, `water.txt`.
PAML and MEME reports print the time a run took and EMBOSS alignment reports the time of the
run (`Rundate`), so regenerating changes only those lines.

Secondary search and alignment reports (`Bio::HMMER`, `Bio::Fasta::Report`, `Bio::ClustalW`,
`Bio::MAFFT`, `Bio::Muscle`, `Bio::Probcons`, `Bio::Tcoffee`, `Bio::Alignment::Factory`,
`Bio::Alignment::MultiFastaFormat`, `Bio::GCG`, `Bio::Blat`, `Bio::Sim4`, `Bio::Spidey`, and the
`Bio::Blast::RPSBlast`, `Bl2seq`, and `WUBlastReader` extensions; issue #36) import eleven BioRuby
fixtures (listed below). The sim4 and Spidey readers follow BioRuby's way of cutting a report into
exons, introns, and alignment segments, and `Bio::GCG::Seq.to_gcg` writes BioRuby's layout, so
those parts are a Crystal port of `lib/bio/appl/sim4/report.rb` (SHA-256
`9482280372a299c66ed8a073cbf433db28caf5a9fa7d5257f7e2312aadd38ce6`; Copyright (C) 2004 GOTO
Naohisa), `lib/bio/appl/spidey/report.rb` (SHA-256
`e7ec75fc26c812cc81deaa8653dfba4418ce4910a4ae63cc6dc6e938673b17df`; Copyright (C) 2004 GOTO
Naohisa), and `lib/bio/appl/gcg/seq.rb` (SHA-256
`4aae0d8bde943bf48bd28128c9a9206ba0d75a437420f3023c58d0035edc7f40`; Copyright (C) 2003, 2006
GOTO Naohisa) under their BSDL option, recorded above, with the same notice files.
`lib/bio/appl/fasta/format10.rb` (SHA-256
`9bf77b83abc82ab68e6c1f61092a6816b2356bf6aec6018dbd36f401dbb46e7a`),
`lib/bio/appl/blat/report.rb` (SHA-256
`1c97d4b9deb9901ec00ac643fd795812aa9bf3c687fa3f89bab91b7730bb3376`), and
`lib/bio/appl/blast/wublast.rb` (SHA-256
`e10886505ef1146cd2dd1abbd4cb67dcc7c58c05d04054369dc40e774ea1de02`) were read only to list the
fields and layout details to cover; those parsers, and the HMMER, ClustalW, MSF, and aligned-FASTA
readers, the PSL reader (which follows the UCSC PSL description and UCSC's published `pslScore`
and `pslCalcMilliBad` formulas), and the runners on `Bio::Command`, are new code. The tests
`test/unit/bio/appl/hmmer/test_report.rb` (SHA-256
`f489009ae37bd1faeb13457d930c6171e4b794edc57d7966ab85c2be4d9fdd27`),
`test/unit/bio/appl/blast/test_rpsblast.rb` (SHA-256
`3c64c828275aed53e60e6d03b9cd6f13f33deab55cc38dcad5a23648157e1a7a`),
`test/unit/bio/appl/bl2seq/test_report.rb` (SHA-256
`e09fa6635d8ea55f76d4f55bc8aa124937f384b212fa66bfa8c8daa234baa077`),
`test/unit/bio/appl/clustalw/test_report.rb` (SHA-256
`65be968bc6209b5be175d60a6a6a8315dd9b82357fec031e49efc947d8af289f`),
`test/unit/bio/appl/gcg/test_msf.rb` (SHA-256
`6141d95c384c546ad13806cc309765368080492ade7e28775f32a63beded8286`),
`test/unit/bio/appl/mafft/test_report.rb` (SHA-256
`3a07eaad07bc3b85661b1d4f352d1a0e1b67833f24ac56fc0a1412e0f6418381`),
`test/unit/bio/appl/sim4/test_report.rb` (SHA-256
`37ae8fd648b611cecec0cfaf17cd3dbb9da97dd657c327a3496e6c5ee65fd91e`), and
`test/unit/bio/appl/test_fasta.rb` (SHA-256
`b71c71d83d5a20423be288dbc8fe297ee1084bd44c1c9ee89b22da21275755bd`) were read to inventory their
cases (see [`coverage.md`](coverage.md#secondary-search-and-alignment-reports)); no test source is
copied. They were read from the BioRuby 2.0.6 gem, whose copies differ from the pinned commit only
in quoting and line wrapping (the same cases); the checksums above are of the pinned commit's files,
and the library files are identical in both. No Biopython or BioJava source was consulted.

None of the programs is installed for the specs, so the other fixtures of these modules are
original and were written by hand to each program's published layout, with their alignment rows,
counts, and coordinates computed by one-off scripts (not kept) so that every figure agrees with
the residues shown. All sequences are invented; no record comes from a database. They are, in
`spec/fixtures/blat/`: `mrna.psl`, `mrna-nohead.psl`, `protein.pslx` (PSL as described by UCSC);
in `spec/fixtures/spidey/`: `spidey.txt` (the Spidey 1.40 layout); in
`spec/fixtures/fasta_search/`: `fasta36-m10.txt` (FASTA 36 `-m 10`); in `spec/fixtures/blast/`:
`wublastp.txt` (WU-BLAST 2.0MP); and in `spec/fixtures/alignment_tools/`: `aligned.fa`,
`muscle.aln`, `tcoffee.aln` (aligned FASTA and the MUSCLE and T-Coffee ClustalW headers). No
program output was recorded for them. As a check of the files, BioRuby 2.0.6's BLAT, Spidey,
FASTA, and WU-BLAST readers were run on them and read the same values as these parsers, except
where BioRuby's own behaviour differs as recorded in
[`coverage.md`](coverage.md#secondary-search-and-alignment-reports).

`Bio::MEDLINE` is a Crystal port of BioRuby's `lib/bio/db/medline.rb` (SHA-256
`4c78a0c7db33b0b7ccedc9fc6b3446c1edd8bef9686b1422d71c63c3b59dd454`; Copyright (C) 2001, 2005
Toshiaki Katayama) under its BSDL option, recorded above, so that the tag accessors, the author
formatting (`"Kane DW"` to `"Kane, D. W."`, suffixes, capitalised surnames), and the page
expansion give the same results; the strict line parser, the reader, and the documented
differences are new. `Bio::NCBI::REST` and `Bio::PubMed` import nothing: BioRuby's
`lib/bio/io/ncbirest.rb` (SHA-256
`b11b32639908c0ce9c36abf990ec306024d326d42b27d2ebb29a3337aa9bcd15`) and `lib/bio/io/pubmed.rb`
(SHA-256 `32e55d50fb999afa66a146de25e427300aa3d06c73cfcc42d06381b58a2bd9ac`) were read at the
pinned commit only to list the behaviours to cover (paging, batching, the 1/3 s interval, the
`tool`/`email` parameters) and the differences to document; the client follows NCBI's
E-utilities documentation (<https://www.ncbi.nlm.nih.gov/books/NBK25499/>), including its
usage guidelines and rate limits. BioRuby's `test/unit/bio/db/test_medline.rb` (SHA-256
`94d4833973182a17886f12c68ad36947cc4390df5cb46fc6bd786f7453daf4bc`) and
`test/network/bio/io/test_pubmed.rb` (SHA-256
`fa33d027557b40a80da40d34df16f32e8a0c00af6ee0e7fea589a43d80b3c692`) were read to inventory
their cases (see [`coverage.md`](coverage.md#ncbi-e-utilities-pubmed-and-medline)); no test
source is copied, and BioRuby's `test/data/medline/20146148_modified.medline` is not imported:
the specs restate its cases on the recorded responses below. No Biopython or BioJava source was
consulted.

`Bio::FlatFileIndex` imports nothing. BioRuby's `lib/bio/io/flatfile/index.rb` (SHA-256
`d73e284969629cadd7d745abae567d92ffe60df0e76c2dccf1aa498314546b23`),
`lib/bio/io/flatfile/indexer.rb` (SHA-256
`07b629888b34645ac50a2b011dcb61506c655648b79580040cead344291bce5b`), and
`lib/bio/io/flatfile/bdb.rb` (SHA-256
`a0151a2360d3e2a0604e37b78830c26c9da2f84a29d89015476e35a525a7d26e`) were read at the pinned
commit only to learn the OBDA `flat/1` on-disk layout (`config.dat` settings, the 4-digit record
width, space-padded `key_<NS>.key` and `id_<NS>.index` records sorted in byte order), so that
indexes interoperate, and to list the behaviours to cover and the differences to document (see
[`coverage.md`](coverage.md#flat-file-index)). No code was translated: the builder, the
incremental update, source validation, and the duplicate policies are new, and the Berkeley DB
backend is dropped. BioRuby has no tests for these files. The specs use fixtures already listed
above and original records written by the specs. No Biopython or BioJava source was consulted.

`Bio::LITDB` is a Crystal port of BioRuby's `lib/bio/db/litdb.rb` (SHA-256
`87e1716604ee85e915b579384dfc1cb8b9038bd94f4528e80e4bd18c1835fbb8`; Copyright (C) 2001 Toshiaki
Katayama) under its BSDL option, recorded above, so that the fields, the keyword split, and the
`VOLUME` to `Bio::Reference` conversion give the same results; the flat-file wiring, typed year,
and documented differences are new. BioRuby's `test/unit/bio/db/test_litdb.rb` (SHA-256
`773f28e79ce97449e81f70ec6289cb77656d759340ded46feaf513c1fbdc69b0`) was read only to inventory its
cases (see [`coverage.md`](coverage.md#litdb)); no test source is copied. Its fixture
`test/data/litdb/1717226.litdb` is imported (below): a bibliographic citation of Boyd et al.
(1991), *Gene* 103:45-52, with no abstract. No Biopython or BioJava source was consulted.

The Sanger chromatogram readers (`Bio::SangerChromatogram`, `Bio::Abif`, `Bio::Scf`) are a
Crystal port of BioRuby's `lib/bio/db/sanger_chromatogram/chromatogram.rb` (SHA-256
`ced38af257a97fc6ca02ad8f4fb94354bf662b286da6d1e743b0b9842e1deccf`), `abif.rb` (SHA-256
`35137a2bf5e99400ce8f9f7ed58cb70ebb2263dda5db2f91d7df9c1bdfa24c09`), `scf.rb` (SHA-256
`f8fb3148e3110577eecd8852635f0a9d4da9b8117f0cc7c9a833ef1d3eb9b4f5`), and
`chromatogram_to_biosequence.rb` (SHA-256
`4a22c7c7063b42ca96f2809acae97ace54e65ac5ea93d7160ccff2c3bef7dc73`) (Copyright (C) 2009 Anthony
Underwood) under the BSDL option, so that the tags read, the trace order, the reverse complement,
and the quality calculation give the same results. The bounds checks, the element type decoding
(which follows Applied Biosystems' published ABIF file format specification, with signed `short`
and `long`), the version 3 difference decoding with 8- and 16-bit wrapping (as the SCF format
description of the Staden Package defines it), and the errors are new. BioRuby's
`test/unit/bio/db/sanger_chromatogram/test_abif.rb` (SHA-256
`a4f2e035a56d0092d73e49d481121db5b8fc1bf65ae0e6c871b5b321eca36182`) and `test_scf.rb` (SHA-256
`d726500baee437a7c9a73f77fefd1d0caa47668e822ad7e50b49e73d7a487d43`) were read only to inventory
their cases (see [`coverage.md`](coverage.md#sanger-chromatograms)); no test source is copied. Their
three chromatograms are imported (below); the small ABIF and SCF files the boundary specs need are
built by the specs. The expected values beyond BioRuby's test constants are the output of BioRuby
2.0.6 on the same files. No Biopython or BioJava source was consulted.

`Bio::PDB` is a Crystal port of BioRuby's `lib/bio/db/pdb.rb` (SHA-256
`095afb155fe328583cd1f4f2d96f7c656fec94a2ece3b5f3b1e1df86b6ec7c20`), `lib/bio/db/pdb/pdb.rb`
(SHA-256 `e7416aa8324409869f165dd8f685a391c7fc4b0737b94f2db8c0b4b5e4e06dd0`), `atom.rb` (SHA-256
`61ccec828daa470a6ebc7fb698c888b705cc9bdcf02001205ce5483e04f5517a`), `residue.rb` (SHA-256
`8dbf4c456d5ea3209fba942a5268a1961cdf36174389467d81832e0ad735a62c`), `chain.rb` (SHA-256
`fcc331bce74ede4c489b299c5a12bfabd6a378f6498c5c5653e38eed468efe6c`), `model.rb` (SHA-256
`8f6c635d43d53ecb8704538886d334dd633ac74cc536776593868477d22b1818`), `utils.rb` (SHA-256
`745441ec3af231ef5ceaa1c4b2a9d1cde4b809460c6bd7bec724c29c870bf9d3`), and `chemicalcomponent.rb`
(SHA-256 `56041809309243d1aafd10f495ff2d0de4287e9920ff140e9be752be06da7d56`) (Copyright (C)
2003-2006 GOTO Naohisa and Alex Gutteridge) under the BSDL option: the record column definitions,
record type selection, continuation rule, model/chain/residue grouping, atom name justification,
`SEQRES` sequence rule, and the plane-based dihedral angle are transcribed from them so that
records, hierarchies, and geometry match. The typed record classes, the immutable hierarchy, the
format 3.3 column widths, hybrid-36 numbers, and the errors are new. BioRuby's
`test/unit/bio/db/pdb/test_pdb.rb` (SHA-256
`a47512336c9f3f7d63ce7d54affb8021b9d522481a69d24e5673f53036219683`) was read only to inventory its
cases (see [`coverage.md`](coverage.md#pdb)); no test source or data is copied: its inline
records, taken from wwPDB entries, are restated on the three entries imported below and on
original lines written by the specs. The expected geometry is the output of BioRuby 2.0.6 on those
entries, and the dihedral sign is also checked against the standard `atan2` formula. No Biopython
or BioJava source was consulted.

The KEGG, KGML, GO, PROSITE, and AAindex parsers (`Bio::KEGG` and its entry classes,
`Bio::KEGG::KGML`, `Bio::GO`, `Bio::PROSITE`, `Bio::AAindex`) import nothing. They are Crystal
ports, under the BSDL option recorded above, of BioRuby's `lib/bio/db/kegg/common.rb` (SHA-256
`1d82681f5af2225323853e320096ad29dccd445c0f94a58be5642b5fe30aec61`), `genes.rb`
(`83f6177bdedd2ff8bd8ab65087a42245fdf48b7b0d339f5b100cc65a3c4e8e82`), `genome.rb`
(`5ca081daa7eb5d032d79a9f19cd8a262e4098d07f196aa89ed5ec3ba7d458a80`), `enzyme.rb`
(`4ddd7fb884c937f033ccfa53c3534c99587589cec3b1189fe61ce65a6c93e6e2`), `compound.rb`
(`202f1eeaa6715d177c7089c13d30d12eb8edab28a3a8e21f05d66652b07f7e95`), `glycan.rb`
(`de0c9aabcc82cc881f0c3bec1245207f1e5786866fc0b80f463d16ec9332c528`), `reaction.rb`
(`a38f78c0a6899e764513b6bc09476e2791dd58b318c41619590bfe9f87c3be0d`), `orthology.rb`
(`f59f9e6ba2c2bbedd763454a628047a6064e5f3624be070785a55de42510c861`), `pathway.rb`
(`ac160959b42b4c087455ab26926230fddd8b4645fb70978974aff41cf641a926`), `module.rb`
(`70b6356ec28b45c313dbea40b5d65e65c6f8b3d5441e60805adddbb887843eba`), `drug.rb`
(`b5ef401b465659835991cb1658f078cd9d84b72a7efa7ff029d404919078b7e7`), `brite.rb`
(`88a3057e5f31e1faead4b282b0a6ff1a1806f388cde96869602eccd834ce6e9b`), `expression.rb`
(`8f4213871035a65826092c39a47a5f0302e57fe9a9e296f056faf76c3027023d`), `kgml.rb`
(`ff14c6e4c22e27045063e4acf774132c2918a744bc0bda756a32738b4dc8fb65`), `lib/bio/db/go.rb`
(`7a99bab65b50eb4b43b1426002c523a4ec6c610529495caee9c0f4771ba7eac1`), `lib/bio/db/prosite.rb`
(`bcc3742802852de9c18e758e370b22189d5c725a273d007945e27a6bcf7b5078`), and `lib/bio/db/aaindex.rb`
(`465cdb104eb7cbf0ac2dc1335c42c7d6567dd7fac39146c0f51d7cdd2529cad6`) (Copyright (C) 2001-2010
Toshiaki Katayama, Masumi Itoh, Kozo Nishida, Shuichi Kawashima, and Mitsuteru C. Nakao, as their
headers name each file's holders): the field names, the line and hash splitting, the
`ENTRY` columns, the reference and journal patterns, the GO flat-file and mapping patterns, the
PROSITE statistics and cross-reference patterns, and the AAindex field layout follow them so that
accessors give BioRuby's values. The streaming and detection, the typed records and errors, the
OBO 1.2/1.4 reader (written from the OBO 1.4 syntax specification,
<https://owlcollab.github.io/oboformat/doc/obo-syntax.html>), GAF 2.x columns, the PROSITE
pattern parser (written from the PROSITE user manual's pattern syntax), and the streaming KGML
reader (written from the KGML 0.7.2 element and attribute definitions) are new. `keggtab.rb`
(`8746e7d99d099528bb6c32cd2b15f075d7b51a6c6f1afc515e72a29886d7555e`) was read but not ported.

BioRuby's tests `test/unit/bio/db/kegg/test_compound.rb`
(`00778283f37c603166750e119dcf1647dddbcb5ef7a4540e8ce34b965de83ed4`), `test_drug.rb`
(`36809f310d9ca277c9d2247b44f437472fa2dafa298b5eff0f8b3f9b6ce3c9e1`), `test_enzyme.rb`
(`19d66e0236cc2a48645f083a6e35f091cfc6bdc52894fc4afbe9972456d72981`), `test_genes.rb`
(`1a6a8308d0cd9cb9833dbd352efccba7409eaa7d530565e6ff685a64f5a9cef8`), `test_genome.rb`
(`b5b2f1c5c494de3f11a4e04e874ff4adabe6cdd78e658c14d25331eae945d43e`), `test_glycan.rb`
(`31373e2afc7c990ede086867dc854b83e220dd168584a1a7406683bc1d55744c`), `test_kgml.rb`
(`f74104643bfe5c1af2f2a1f5a8444c8205d391fe5699714465d4c6a5f6ca04b6`), `test_module.rb`
(`4aeb390ad15fe9c1f112defc1e440cc3d68e93b4f98ed1fd46746d53d0ef5ccf`), `test_orthology.rb`
(`6a51cd5b6201c5871974b798cd919a98e77fca447b9910266b036e6eeb298e48`), `test_pathway.rb`
(`4ab194b4005f03ee605aabd4157058aedc6795dbb34ecda17f034e67405fe592`), `test_reaction.rb`
(`ca33587773a0eafdeca6f92220a456444a81887a013e446feb39a8f67a5ffdf2`), `test/unit/bio/db/test_go.rb`
(`82a6dbac049aa815591b82c82ac01a2e604c69f7c47fa61567c52bd645361d3a`), `test_prosite.rb`
(`f9ef3be3b430f69ce051ba0e2e8d3c386a17f5e6f78c93205ae0d754e12e0e77`), and `test_aaindex.rb`
(`cf1fdd1403057dd2b20a2ec9e1507dd5156707b797c3c5f72f91bdbf9aa276bd`) were read only to inventory
their cases (see [`coverage.md`](coverage.md#kegg-flat-file-framework)); no test source is copied.
Their data is not imported even though BioRuby's `LEGAL` lists no exception for it: the
`test/data/KEGG` records are KEGG database entries, whose redistribution Kanehisa Laboratories
restricts (<https://www.kegg.jp/kegg/legal.html>); `test/data/prosite/prosite.dat` is PROSITE
data, distributed by SIB under CC BY-NC-ND 4.0, whose non-commercial and no-derivatives terms an
MIT shard cannot carry; the GO and AAindex samples are not needed. Every fixture in
`spec/fixtures/kegg/`, `go/`, `prosite/`, and `aaindex/` is original: invented identifiers
(`dmo`, `T99001`, `C99001`, `GO:0099xxx`, `DEMO:`, `PS99001`, `DEMO000101`, ...), names, and
values written in each format's layout. The KGML file `test/data/KEGG/test.kgml` is BioRuby's
own mock data and was read only, like the KEGG records, to check the parser's output beside
BioRuby 2.0.6 outside the test suite. No Biopython or BioJava source was consulted.

The REBASE, GEO SOFT, NBRF/PIR, Lasergene, and TRANSFAC readers (`Bio::REBASE`, `Bio::SOFT`,
`Bio::NBRF`, `Bio::Lasergene`, `Bio::TRANSFAC`) import nothing. They are Crystal ports, under the
BSDL option recorded above, of BioRuby's `lib/bio/db/rebase.rb` (SHA-256
`d5913b0ba399fcf4f694e7efab6be6aa09ef5b2c449be4ec2b1c165bcfae7ebe`), `soft.rb`
(`8aaa8b3bbab6b26c0b8a80f6361f42422208b83b6da3142dd6106950d3297ccc`), `lasergene.rb`
(`ab810df2b17490d5b9e55de9e96999ccb14ca3d2e8bb19614a8ff34f169d1f44`) (Copyright (c) 2005-2007
Midwinter Laboratories, LLC, and 2007 Center for Biomedical Research Informatics, University of
Minnesota; author Trevor Wennblom), `nbrf.rb`
(`662f0b5ac3817bdaee7822faa93d325fc268dddfebcc821a2c240fc1a68b9f17`; Copyright (C) 2001-2003,
2006 Naohisa Goto, 2001-2002 Toshiaki Katayama), and `transfac.rb`
(`3ab86eebe4675524c4394743cc01a9658bb4249b233c1a3d481ad74f45d2d6e9`; Copyright (C) 2001
Shuichi Kawashima): the EMBOSS column order and cut-site fields, the `emboss_r` line order and
the REBASE reference patterns, the SOFT line types and key prefixes, the NBRF header and
sequence types, the Lasergene header layouts and statistics, and the TRANSFAC line codes follow
them so that accessors give BioRuby's values. The typed records, the errors, SOFT table
boundaries, merged sections, and streaming, NBRF detection, and the TRANSFAC class dispatch and
matrix reader are new. The SOFT behaviour follows NCBI's SOFT documentation
(<https://www.ncbi.nlm.nih.gov/geo/info/soft.html>); TRANSFAC follows the public TRANSFAC 7.0
flat-file layout. `lib/bio/util/restriction_enzyme.rb`
(`e7d7674fd1219b879129c62fb1f89e84943167572961c11238e7a8e6e2ec8137`) was read only to list the
fields its `initialize_with_rebase` takes from an entry.

BioRuby's tests `test/unit/bio/db/test_rebase.rb`
(`2b322ef47f3c4c1e8e8c3c5ed8acfbad2a5e05c32aff2842404e2d3f9422ac73`), `test_soft.rb`
(`ae006907c70163d64dc2803878d31e64f91bbaeb6ecea6fdac3ea8c0efbf0b78`), `test_nbrf.rb`
(`fcab859a2717aa3f836bf8f9cc2363787a5738b5dd3a1be9c5aa83ba0e35892a`), `test_lasergene.rb`
(`ee23ee8dbc6930d98960ea16f9b5b848dff1130cadfea436f3fd0c9a2287a0af`), and `test_fantom.rb`
(`a5d3c20ebd673fd4e11bc07f2c98bf3d17f3a8653afbfc026a40935f417c0608`), with `lib/bio/db/fantom.rb`
(`df4cb4028ff7f360313e1ba638968c6c55ac99890a10bf76fc759a0076ee46ee`), were read only to inventory
their cases (see [`coverage.md`](coverage.md#rebase-geo-soft-and-legacy-sequence-formats)); no
test source is copied. Their data is not imported: `test/data/soft/GDS100_partial.soft`
(`1bfefad740153929f2e57e33eb45487558e52da5e577f6a1c690c06f7af5ed0b`) and
`GSE3457_family_partial.soft`
(`dbb03aadc6b6db0a5a80b05b6b09ace4725fbdbd2862c6925d0a7c72b68aaef3`) are GEO records, which NCBI
distributes without restriction but whose submitters may claim rights in them; the REBASE lines
inlined in `test_rebase.rb` are REBASE data (New England Biolabs); `test/data/pir/CRAB_ANAPL.pir`
(`b7737f32f814f8f9cdae8b3759794e531ed2b731cc1661f6fe5c8e1c00ec0ef3`) is a UniProt record, which
BioRuby's `LEGAL` restricts; and TRANSFAC records are licensed by their distributor. Every
fixture in `spec/fixtures/rebase/`, `soft/`, `nbrf/`, `lasergene/`, and `transfac/` is original:
invented enzymes (`DemAI` ...), organisms, suppliers, references, GEO accessions (`GSE99001`,
`GPL99001`, `GSM9900x`, `GDS99001`), sequences, and TRANSFAC entries (`M99001`, ...) written in
each format's layout. No Biopython or BioJava source was consulted.

Graphs (`Bio::Pathway`, `Bio::Relation`) and restriction enzymes (`Bio::RestrictionEnzyme`)
import nothing. They are Crystal ports, under the BSDL option recorded above, of BioRuby's
`lib/bio/pathway.rb` (SHA-256 `5982e2883256041ea1e648ac8a4267416f9bb9b7cdb96f4e8af33242e43eba73`;
Copyright (C) 2001 Toshiaki Katayama, Shuichi Kawashima) and of
`lib/bio/util/restriction_enzyme.rb`
(`e7d7674fd1219b879129c62fb1f89e84943167572961c11238e7a8e6e2ec8137`) with these files under
`lib/bio/util/restriction_enzyme/` (Copyright (c) 2005-2007 Midwinter Laboratories, LLC; author
Trevor Wennblom): `single_strand.rb`
(`c3ff0739c9bf6e94d07e8073c7ef8529232ab1d63287cfe1d36ea881b874e997`),
`single_strand_complement.rb`
(`d902cedac2129460a1fdd3408cd8bdb8314d72f051aeca1da93c34ffd5892b4b`),
`single_strand/cut_locations_in_enzyme_notation.rb`
(`ce42561e0bb4f43c5997abc10c32684ffa37951970b54224332e6952118e49cf`), `double_stranded.rb`
(`7bbb2d56b33b7113fe61cd4912471b28f34c4c3f56d039043c8eeee91322aa42`),
`double_stranded/aligned_strands.rb`
(`4c9f832512c7bd714f3519f2e4cbcae641eabe20b861d2a2b5b05128306b6e0d`),
`double_stranded/cut_location_pair.rb`
(`9d849388f0f6691ab87d3fdfe1e6d55698df79049b93bc09972d4bf98bfdded6`),
`double_stranded/cut_location_pair_in_enzyme_notation.rb`
(`5281b2833ece6cae6cd3ddcafa38e261a4b427f3cb6909903459e40a3cbfec88`),
`double_stranded/cut_locations.rb`
(`e03d803b8352255ec227013a1639d0a9e8511ddfbbf11939e82984ee7f208382`),
`double_stranded/cut_locations_in_enzyme_notation.rb`
(`146790c0b04376c7da456928908f66f356858e146bc869006992120686cbf0f1`), `string_formatting.rb`
(`20825b401ea6644b78825f1dcedda3872eb163f1feb71bf37400baaf13403c0b`), `cut_symbol.rb`
(`2a6790db38055526a6e31eadaa4ad293ce81974c2d98fe8e94499179d6235750`), `range/cut_range.rb`
(`d6eb663412027fe3eedd58b7a61893efa3eb63b717f8130c8e0d84c829cac176`), `range/cut_ranges.rb`
(`445bdf55e5fae021d47c756b9c9eca99788a9b93acb20a2c01d2ad1017acf188`),
`range/horizontal_cut_range.rb`
(`d0b69341d3850ad289b3989854a790f04002e1203b8db371d72a7891accf2686`),
`range/vertical_cut_range.rb`
(`a1de1d7275e4f383e76e4077ed0df18f4c9caa801bfb5d2fa30754fc3a36e3d6`), `range/sequence_range.rb`
(`60b0dceb2416e6e37d8f7687d201048a85e0d714319005d9fe688f840b82f617`),
`range/sequence_range/calculated_cuts.rb`
(`40717e8a47517c716bdde2bd5cc5bf3ee16e04c82a708b48a1d2fc2e03408cf1`),
`range/sequence_range/fragment.rb`
(`4ca9358cbb51642e05589d68c591cee14b739154de2af58296928e1a966544e5`),
`range/sequence_range/fragments.rb`
(`c987a84db406b24885ec99a03481d065750f77e6cc2eccb715f8300d6863b045`), `analysis.rb`
(`48976b6810297a7cef36018626d762f9313ea22da0dae58ef69dc7a6b1297f67`), and `analysis_basic.rb`
(`b8be9dc6bb6b4ffda522cd6970e1ff894773472c20a7f2e987d584b53a4edffc`). The traversal orders and
edge classes, the shortest-path relaxations, `dump_matrix`/`dump_list` layouts, enzyme notation,
padding, strand alignment, cut calculation, fragment bins, site competition, and the order of
permutations follow them so that results are BioRuby's. The typed immutable graph, Kruskal's
union-find, the Dijkstra heap, the iterative depth-first search, the errors, the reverse-strand
site search, and the `Status` results are new; maximal cliques follow Bron and Kerbosch (Commun.
ACM 16:575, 1973) with Tomita et al.'s pivot (Theor. Comput. Sci. 363:28, 2006). BioRuby's
internal integer lists `sorted_num_array.rb`
(`b88d7eb04fa5a22c1ba80684bf2d2eb0631fe23642e05195169506b061099d97`) and `dense_int_array.rb`
(`59b4af71044e7e56f36f9e25278e98b3f080668ce6c69be2921e0266e1bb37f9`; Copyright (C) 2011 Naohisa
Goto, Tomoaki Nishiyama) were read only to confirm the set semantics that `Array` and `Set`
replace.

BioRuby's tests `test/unit/bio/test_pathway.rb`
(`8599c11dede4cc4fcd8b32453a5257b60c4da7b00d96fbdf847d68c56bdf5ba8`),
`test/unit/bio/util/test_restriction_enzyme.rb`
(`278e353e412b8201b85a2d91127f05c9bbd1635f6babe981bc2d13f7be5b2d12`), and under
`test/unit/bio/util/restriction_enzyme/`: `test_single_strand.rb`
(`dcbb6f3a53b230247c71d4b996205b175d381d907004fa59738c5d49942822e6`),
`test_single_strand_complement.rb`
(`b5bbe7153c33932b8a0dd323d7977e46902b061d33e396ecfe86aad10621b73e`), `test_double_stranded.rb`
(`ba03b20f171f3ab5515fa85229666cfc4e9624982f303adfc353846985d8b6ab`), `test_string_formatting.rb`
(`26b33a15718710a0811c28227d0519b8219ffa9acb804f7533da81252568caf5`), `test_cut_symbol.rb`
(`4e42feefd50f62e8a9ddc243c98580c2824aab15e44a5bd653c113aced10a669`), `test_analysis.rb`
(`989412dff0f03a5c5b782b134895093dc203e67a51c50debbeedbb7e1767a676`), `test_sorted_num_array.rb`
(`dae9a45ece3e47c6d088d2c6106b7bb56b5b646b2748954147e3a17bad69f29b`), `test_dense_int_array.rb`
(`0960c747ceb726a4f576ce9f8ccd21a5fd5639769a879ce4a33f60cf7abd7c63`),
`single_strand/test_cut_locations_in_enzyme_notation.rb`
(`007b9699213ab05922b274895928e5d1c120f98ae8b3a43246954ee6eafb827a`),
`double_stranded/test_aligned_strands.rb`
(`2571914dd061576cafd389d8814b61d24062ba8dd86b883e8e62314137a00762`),
`double_stranded/test_cut_location_pair.rb`
(`d49b9b95bf462e1676196293adfb1d307378424537bcd6066b97230343e5d2e9`),
`double_stranded/test_cut_location_pair_in_enzyme_notation.rb`
(`144eae5ae706c0669e1431cdc34a8af81b20b3a6530d02cdd8a7e9184264383d`),
`double_stranded/test_cut_locations.rb`
(`48a2cb7a7e11b6e046e0461ce436fe15677d8c3e02c34ec8fe3495a8bfb5ef56`),
`double_stranded/test_cut_locations_in_enzyme_notation.rb`
(`2e422cd448edfbb14ddb8c22d713a045fb4914c4b762639a66e689f28a7cc2b4`),
`analysis/test_calculated_cuts.rb`
(`68873db22199ea5e48fe1896eace74895bfbcc056d5fc96419bab2a07e08b001`),
`analysis/test_cut_ranges.rb`
(`6b99c65ddb556a27ec2ab12112c6aaf1a55b3ce2d30887e9f55eb86da04efc73`), and
`analysis/test_sequence_range.rb`
(`3e6a67c0dc578e11c9025e499c835175d4f69ebfcf2b114d446f667beb3d6267`) were read only to inventory
their cases (see [`coverage.md`](coverage.md#pathways-and-restriction-enzymes)); no test source is
copied. The graphs, sequences, and patterns in `spec/bio/pathway_spec.cr` and
`spec/bio/restriction_enzyme/` are original, except the cut layouts of the three `analysis/`
tests, which are bare positions on a digit ruler with no sequence data and are restated because
they define the fragment model. Expected values were compared with BioRuby 2.0.6 run outside the
test suite on the same inputs; the digest was also compared on 1,900 random sequences and
enzymes, with the reverse-strand search added to BioRuby for that comparison. The enzymes come
from the invented `spec/fixtures/rebase/` files above; the enzyme names in BioRuby's tests
(`EcoRII`, `HincII`, `AarI`) come from its bundled REBASE copy, which is not imported. No
Biopython or BioJava source was consulted.

The files in `spec/fixtures/eutils/` are NCBI's responses to the requests in its `record.sh`,
which sends only `tool=bio-crystal` (no email address or API key). They are unmodified except
that each MEDLINE abstract (`AB`, `OAB`, with its continuation lines) is replaced by
`(Abstract omitted from this fixture; see PubMed.)`, and that the client address NCBI echoes
in `http429.json` is replaced by the documentation address `192.0.2.1`. `http429.json` (one of
six parallel EInfo requests) and `http502.html` (a transient gateway error) were captured by
hand with the same requests and cannot be re-recorded on demand. Bibliographic data (titles,
author names, affiliations, MeSH headings) are kept as NCBI serves them. Re-recording changes
the files, as PubMed grows and `WebEnv` values differ per session; update the checksums below
and the specs that name values.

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

| `test/data/fastq/error_diff_ids.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/error_diff_ids.fastq` | `fb28be12cda772adc2ca0d29c7b1159b439472ad8383406b2be512249bda347e` |
| `test/data/fastq/error_double_qual.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/error_double_qual.fastq` | `bcd0f39312b6629a9bcbf5e260bd99f2edddd27ecb77df91bdeeda1bb7d351c0` |
| `test/data/fastq/error_double_seq.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/error_double_seq.fastq` | `14b7fdfed604a3eb005d03cbe11d419cdccf81426bf6de1930fc06bf934dbd14` |
| `test/data/fastq/error_long_qual.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/error_long_qual.fastq` | `4649efbe152fcc28e1c39b2721ce52f147252a7ee0b55ceb22d535dae1277d48` |
| `test/data/fastq/error_no_qual.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/error_no_qual.fastq` | `28b8205b4b3ed0d76ff1e2aec7ffffb0ca506cb99f057b4270ba37f7a5a51129` |
| `test/data/fastq/error_qual_del.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/error_qual_del.fastq` | `843acd2731c024662a481a9ff87349f4372cb407850fdd1e1b6d1c1dcc72de54` |
| `test/data/fastq/error_qual_escape.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/error_qual_escape.fastq` | `12659079d3d9f9348990d3c540988d3dd21dd80a5abebbe9527b5a24eb2a3e2c` |
| `test/data/fastq/error_qual_null.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/error_qual_null.fastq` | `72af9fe18e7f35688f717b685771f6da3fb1534d54f3af0437be97ecf4c617eb` |
| `test/data/fastq/error_qual_space.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/error_qual_space.fastq` | `0156eb0603451e674f6c49416aa9842f6851d253f55a6765fb932960ce885f8f` |
| `test/data/fastq/error_qual_tab.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/error_qual_tab.fastq` | `c2a85269fc0b2f6b0b8dc02d6026b583b82638fcc8e76f2888bbcef1da57f015` |
| `test/data/fastq/error_qual_unit_sep.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/error_qual_unit_sep.fastq` | `a819e7f2a4d33695eb1916112d4ca95ab16bd58f7fcf1ef4798d854b59ceeae3` |
| `test/data/fastq/error_qual_vtab.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/error_qual_vtab.fastq` | `24629e256f3ad949817c8e0c1f5e117c1d62fc64b96d74fa0b9ffb9a52b56274` |
| `test/data/fastq/error_short_qual.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/error_short_qual.fastq` | `f92205c3a8e15c4cb233fd3de4876f2ef0d34ab5693db30a9da6149bcdebe0dd` |
| `test/data/fastq/error_spaces.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/error_spaces.fastq` | `478e3f6c09d4f4ac82b68b3607c7d5860fb0c3192b7f04772694067301e6e767` |
| `test/data/fastq/error_tabs.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/error_tabs.fastq` | `bcf82ae47fca310a4ab418438f6158d47e9e93d5a4b8d0258230c58f15674301` |
| `test/data/fastq/error_trunc_at_plus.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/error_trunc_at_plus.fastq` | `785fe4189c44bb5503b51a9e26ac58127cfb8cdea2ebe244213d2bf5deae7b0d` |
| `test/data/fastq/error_trunc_at_qual.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/error_trunc_at_qual.fastq` | `894945d96905c98e3e70d10b25e7ed702f151da44d4f4d56e7a479f30e844bd0` |
| `test/data/fastq/error_trunc_at_seq.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/error_trunc_at_seq.fastq` | `445e7f307bb609c84a138a8b2e036aad4c9a8343029af9ac8ba3864aff7fe680` |
| `test/data/fastq/error_trunc_in_plus.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/error_trunc_in_plus.fastq` | `c1993b571312617ae0acbc9226bcd616e3cee246c237e87be5c02148bf11ef29` |
| `test/data/fastq/error_trunc_in_qual.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/error_trunc_in_qual.fastq` | `07e2bb6d586f5130181db31822e5c311413d99bdfca61aac376983b85144c953` |
| `test/data/fastq/error_trunc_in_seq.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/error_trunc_in_seq.fastq` | `6e7bf90bde5e7b011d52b7b4c956734818b9a52fa04a34e978d3b405293b7fa0` |
| `test/data/fastq/error_trunc_in_title.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/error_trunc_in_title.fastq` | `15592000903ec62f12a22835bd0194e85b1c40ead8732c70e6f95e265c74db33` |
| `test/data/fastq/illumina_full_range_as_illumina.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/illumina_full_range_as_illumina.fastq` | `dc2cbaea780de049b285d2b13c0f9a7cb270f7e493a2233b9846060b56ca3e77` |
| `test/data/fastq/illumina_full_range_as_sanger.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/illumina_full_range_as_sanger.fastq` | `4148a8f6ae111de3d10933e1055dadb932e6f93926f75cf3983d36646fe37e90` |
| `test/data/fastq/illumina_full_range_as_solexa.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/illumina_full_range_as_solexa.fastq` | `8c7499a7f6dc5a0c6a2a8af7c5051e6c47dbc10bf106e721db50e40634925a5d` |
| `test/data/fastq/illumina_full_range_original_illumina.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/illumina_full_range_original_illumina.fastq` | `dc2cbaea780de049b285d2b13c0f9a7cb270f7e493a2233b9846060b56ca3e77` |
| `test/data/fastq/longreads_as_illumina.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/longreads_as_illumina.fastq` | `3be788dd8a50564cb7b2bdddd3005c41dc85ec866242f8979d1223b97f370447` |
| `test/data/fastq/longreads_as_sanger.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/longreads_as_sanger.fastq` | `9b1f6ac49d2a2bfc60170ac1edf5a772a3bfa1dd9d731d4f36524f6c7f9321f6` |
| `test/data/fastq/longreads_as_solexa.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/longreads_as_solexa.fastq` | `a922d878e416ecc7df755f0e263dfe31078bebf298f1c85e6a5c980a6cc38bf5` |
| `test/data/fastq/longreads_original_sanger.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/longreads_original_sanger.fastq` | `09b5f250b24d2744fdcfb49d5372ed92666e4d6d3e694a466509e2f179880261` |
| `test/data/fastq/misc_dna_as_illumina.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/misc_dna_as_illumina.fastq` | `8c059e0f208320e2443ff5ae1f5c6c2be741a38f48caaf967c269ae264b35a28` |
| `test/data/fastq/misc_dna_as_sanger.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/misc_dna_as_sanger.fastq` | `56d7fb3045c6f0ef3e2a4e35c4e4ccca79674c4a561e4e5f70a164e0d2393f51` |
| `test/data/fastq/misc_dna_as_solexa.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/misc_dna_as_solexa.fastq` | `5323e24d25cf1ca763dd002553a80424c4e4e2011bd677eb60ba05ea3d7c410d` |
| `test/data/fastq/misc_dna_original_sanger.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/misc_dna_original_sanger.fastq` | `56d7fb3045c6f0ef3e2a4e35c4e4ccca79674c4a561e4e5f70a164e0d2393f51` |
| `test/data/fastq/misc_rna_as_illumina.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/misc_rna_as_illumina.fastq` | `8c421caeb94ff3a46da42307e67f8ad21ef02763793f2a695872651e2b203635` |
| `test/data/fastq/misc_rna_as_sanger.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/misc_rna_as_sanger.fastq` | `b50686397fc812ecf7c726901acc1f127be1d29dcb6039bf35970e378ba51893` |
| `test/data/fastq/misc_rna_as_solexa.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/misc_rna_as_solexa.fastq` | `073dd9509de2be068bae20cae68c546727c8043de53298a3093afbffa9dda3f2` |
| `test/data/fastq/misc_rna_original_sanger.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/misc_rna_original_sanger.fastq` | `b50686397fc812ecf7c726901acc1f127be1d29dcb6039bf35970e378ba51893` |
| `test/data/fastq/README.txt` | Permission notice of Cock et al. (2010) in this file; preserve verbatim and cite the paper via [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/README.txt` | `aca3f26a1c8d8bab7dca1e1cf8ba73d14d3ae34575f8d348b2ab5eb4d365d5d8` |
| `test/data/fastq/sanger_full_range_as_illumina.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/sanger_full_range_as_illumina.fastq` | `dfd416a2f4bfe648e968c915f322e98123eaf13cc7c3bd4344323471cf01ddde` |
| `test/data/fastq/sanger_full_range_as_sanger.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/sanger_full_range_as_sanger.fastq` | `daa8500ee0d0b8242c65991f4965b1ec445cf9f57565b838d3ba760e5313cb00` |
| `test/data/fastq/sanger_full_range_as_solexa.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/sanger_full_range_as_solexa.fastq` | `a7ce416a53df877a08592025830be338b345330c61064ce2499532f6a2497d40` |
| `test/data/fastq/sanger_full_range_original_sanger.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/sanger_full_range_original_sanger.fastq` | `daa8500ee0d0b8242c65991f4965b1ec445cf9f57565b838d3ba760e5313cb00` |
| `test/data/fastq/solexa_full_range_as_illumina.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/solexa_full_range_as_illumina.fastq` | `cea9449b8602d7a29b6eaa45a0ecb2edd3e25cb3273f1476e05ffd3766da7cbb` |
| `test/data/fastq/solexa_full_range_as_sanger.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/solexa_full_range_as_sanger.fastq` | `10b0c1a68a40b726229f23f0989637e6479513965bb9c450ac81eee1ce796808` |
| `test/data/fastq/solexa_full_range_as_solexa.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/solexa_full_range_as_solexa.fastq` | `e6c95762306bf1cbfd7bb952215fc20751caf2448c083f6fdf4414dc8f96e8c1` |
| `test/data/fastq/solexa_full_range_original_solexa.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/solexa_full_range_original_solexa.fastq` | `e6c95762306bf1cbfd7bb952215fc20751caf2448c083f6fdf4414dc8f96e8c1` |
| `test/data/fastq/wrapping_as_illumina.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/wrapping_as_illumina.fastq` | `cceaae4b9273ceabe155ab40724f96d56c725b920fa94ddeb0a0c21f9fc8e0ae` |
| `test/data/fastq/wrapping_as_sanger.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/wrapping_as_sanger.fastq` | `f8272a035e8908a7939f525de403563f726b577e37bae419aae8de55bc4502c0` |
| `test/data/fastq/wrapping_as_solexa.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/wrapping_as_solexa.fastq` | `73211e22ce6ce16d579f3ee1a2dc0eec913e20799185655305bbbd7670364811` |
| `test/data/fastq/wrapping_original_sanger.fastq` | Cock et al. (2010) FASTQ example data; "permission is granted to freely distribute and modify" per `test/data/fastq/README.txt`. Keep that README and the citation in [`NOTICE`](../NOTICE). | `spec/fixtures/fastq/wrapping_original_sanger.fastq` | `6f692d81aad84c258e0dc42c6ca8dcf7b7da694c177a3e948820dd1ffb6e017a` |

| `test/data/genbank/SCU49845.gb` | BioRuby BSDL option for the file; the record is GenBank U49845.1 (NCBI), on which NCBI places no restrictions of use or distribution (see below). Same required notice files via [`NOTICE`](../NOTICE). | `spec/fixtures/genbank/SCU49845.gb` | `e9a1e1626188afc7168680a9c0039be85f1298f140165d6cb67c707b0b6fd660` |
| `test/data/genbank/CAA35997.gp` | BioRuby BSDL option for the file; the record is GenPept CAA35997.1 (NCBI, derived from EMBL X51700.1), under the same NCBI terms (see below). Same required notice files via [`NOTICE`](../NOTICE). | `spec/fixtures/genbank/CAA35997.gp` | `b4b7f655fe65d35ea050d4d0d8fba18caa5bd156db50438f6be0b3c480ad95a2` |

| `test/data/embl/AB090716.embl` | BioRuby BSDL option for the file; the record is ENA/EMBL AB090716.1 (pre-release-87 layout), INSDC data without use restrictions (see below). Same required notice files via [`NOTICE`](../NOTICE). | `spec/fixtures/embl/AB090716.embl` | `0cf0a12b44f6472a021abcf4dc38f2f8a64d6dd4049463056057968e2ce0f0f4` |
| `test/data/embl/AB090716.embl.rel89` | BioRuby BSDL option for the file; the same record in the release-87+ layout, same INSDC terms. Same required notice files via [`NOTICE`](../NOTICE). | `spec/fixtures/embl/AB090716.embl.rel89` | `ac5f6d55a30fc5f050f0d8ab1f50fb206707385e7b8434daf02dd7ed623f55a0` |

| `test/data/blast/b0002.faa.m0` | BioRuby BSDL option for the file; a `blastall` 2.2.10 text report of E. coli thrA (KEGG GENES `eco:b0002`) searched against itself. The query definition line is KEGG GENES annotation text; re-check its data rights at release review. Same required notice files via [`NOTICE`](../NOTICE). | `spec/fixtures/blast/bioruby/b0002.faa.m0` | `2479b6f0b728c354edbf01fe600cd7884308e1e6a22913a7420e23af75cbfd75` |
| `test/data/blast/b0002.faa.m7` | BioRuby BSDL option; the same search as XML, same data note. Same required notice files. | `spec/fixtures/blast/bioruby/b0002.faa.m7` | `bb7d1c37f92f8a36527c02efb6f6352294eb1acf688ea6caedb7b934f9817e8f` |
| `test/data/blast/b0002.faa.m8` | BioRuby BSDL option; the same search as `-m 8` tabular. Same required notice files. | `spec/fixtures/blast/bioruby/b0002.faa.m8` | `6c329cdca78f16508223e98bcbe25cb26e96d8e24180439e1ca913034fd261e6` |
| `test/data/blast/blastp-multi.m7` | BioRuby BSDL option; a `blastall` 2.2.18 XML report of E. coli K-12 proteins (GenBank AAC77338.1 to AAC77341.1, NCBI) against E. coli O157:H7 Sakai (BA000007, DDBJ), INSDC data without use restrictions. Same required notice files. | `spec/fixtures/blast/bioruby/blastp-multi.m7` | `c99e14d4bcb868f03515051dd8c0c32da98f580e22b9212425b6c775d6b8fa06` |
| `test/data/paml/codeml/control_file.txt` | BioRuby BSDL option for the file; a codeml control file (parameter names and values, no sequence data). Same required notice files via [`NOTICE`](../NOTICE). | `spec/fixtures/paml/bioruby/control_file.txt` | `1dea05cfccc9947e7730d1997d3a4ddb7be6c18792b4d09e6b56460420567366` |
| `test/data/paml/codeml/output.txt` | BioRuby BSDL option for the file; an AAML (codeml, PAML 4 June 2007) report on PAML's `abglobin.aa` example, five alpha and beta globin sequences printed in the report. The sequences come from PAML's example data; re-check their data rights at release review. Same required notice files. | `spec/fixtures/paml/bioruby/output.txt` | `aa4dfcbc3cbbf663558c2129d338285ca1d541a29ad0104c55765b552bfdb3f5` |
| `test/data/paml/codeml/rates` | BioRuby BSDL option for the file; the codeml rates file of an AAML run on four yeast proteins (`FYDL177C`, `PYDL177C`, `MYDL177C`, `BYDL177C`, orthologues of S. cerevisiae YDL177C), whose alignment columns it prints. Re-check the data rights of the sequences at release review. Same required notice files. | `spec/fixtures/paml/bioruby/rates` | `613b284a3821ed6c1cc2f6f03db46b509cb045ac45763fe66e1ca7c0b15af081` |
| `test/data/paml/codeml/models/results0-3.txt` | BioRuby BSDL option for the file; a codeml report (models M0 and M3) on six Phytophthora infestans coding sequences (`PITG_23253T0` to `PITG_23293T0`, Broad Institute T30-4 genome annotation), printed in the report. Re-check their data rights at release review. Same required notice files. | `spec/fixtures/paml/bioruby/results0-3.txt` | `b7689667764422c4c0c118e245cd88d58519482eb92debdf445f53b5db5ac154` |
| `test/data/paml/codeml/models/results7-8.txt` | BioRuby BSDL option for the file; the same sequences under models M7 and M8, same data note. Same required notice files. | `spec/fixtures/paml/bioruby/results7-8.txt` | `37d4a57c457c55ac5e09b585c7020cdbb79a765833e85b41674c26aea9032f01` |
| `test/data/meme/mast.out` | BioRuby BSDL option for the file; a MAST 4 hit list naming eleven PDB chains by NCBI identifier (for example `gi\|33357914\|pdb\|1P85\|M`), with motif numbers, positions, and p-values but no sequence. Same required notice files. | `spec/fixtures/meme/bioruby/mast.out` | `0b4335e26f7f1e3558443ed2d6c96e3f1403bda23599b41bfc54d403ad674222` |
| `test/data/HMMER/hmmpfam.out` | BioRuby BSDL option for the file; a HMMER 2.3.2 `hmmpfam` report of UniProtKB/Swiss-Prot 104K_THEPA against Pfam (model PF04385.4), printing four fragments of that sequence and the Pfam consensus. UniProtKB data is CC BY 4.0 and Pfam CC0; re-check the attribution needed for the printed fragments at release review. Same required notice files via [`NOTICE`](../NOTICE). | `spec/fixtures/hmmer/bioruby/hmmpfam.out` | `e832f4b86eebeb3d956ca1ecef073986f108f22553916975a061b49d61c55c02` |
| `test/data/HMMER/hmmsearch.out` | BioRuby BSDL option; a HMMER 2.2g `hmmsearch` of HMMER's `7tm_1` demonstration model against UniProtKB/Swiss-Prot P08908 (5H1A_HUMAN), printing that sequence's aligned region; same data note. Same required notice files. | `spec/fixtures/hmmer/bioruby/hmmsearch.out` | `575ce8e79d16903c9cf7670748e88bad399066ef5b9bb35f93cb36298d76b8f9` |
| `test/data/clustalw/example1.aln` | BioRuby BSDL option; a ClustalW 2.0.9 alignment of a query and four proteins named by NCBI identifiers (sp P10425, sp P25910, gi 2984094, pir S25844). Re-check the data rights of the sequences at release review. Same required notice files. | `spec/fixtures/clustalw/bioruby/example1.aln` | `c42d8d3ae4600eb9450f98e211f9325b84af2580cc486f333b59bfa75c28bff5` |
| `test/data/clustalw/example1-seqnos.aln` | BioRuby BSDL option; the same alignment with residue counts (`-seqnos=on`), same data note. Same required notice files. | `spec/fixtures/clustalw/bioruby/example1-seqnos.aln` | `b9bf2f48dee39221526a9a27260ceb4e8f04f5be561a2512d395096f7106211c` |
| `test/data/gcg/pileup-aa.msf` | BioRuby BSDL option; a GCG PileUp MSF alignment of six proteins named by GenBank gi numbers (`xx_3183087` and so on, NCBI). Re-check the data rights of the sequences at release review. Same required notice files. | `spec/fixtures/gcg/bioruby/pileup-aa.msf` | `94a8f78752867af033bc76e9541f8a8a1e5ad2c52030364c6655bb3a8f1b7cb8` |
| `test/data/sim4/simple-A4.sim4` | BioRuby BSDL option; a sim4 `A=4` alignment of two sample sequences (`sample10-1.fst`, `sample10-2.fst`) whose origin the file does not give; re-check at release review. Same required notice files. | `spec/fixtures/sim4/bioruby/simple-A4.sim4` | `ab1a4c389192697f64269ca4af532edd7ee94977ef0ca5c64694bef727bb6768` |
| `test/data/sim4/simple2-A4.sim4` | BioRuby BSDL option; the same sequences with two more cDNA bases, same data note. Same required notice files. | `spec/fixtures/sim4/bioruby/simple2-A4.sim4` | `dce2c8000b726b2ead80fae52e4765da3572e174534e691e919d38d9787fd301` |
| `test/data/sim4/complement-A4.sim4` | BioRuby BSDL option; a complement-strand sim4 `A=4` alignment of two further sample sequences, same data note. Same required notice files. | `spec/fixtures/sim4/bioruby/complement-A4.sim4` | `49975dc65d349b605448e7248be76ae2f91fcab52bc9ae14e45d202bfa21f244` |
| `test/data/bl2seq/cd8a_cd8b_blastp.bl2seq` | BioRuby BSDL option; a legacy `bl2seq` blastp report of UniProtKB/Swiss-Prot CD8A_HUMAN (P01732) against CD8B_HUMAN (P10966), printing an aligned fragment of each; same data note as the HMMER reports. Same required notice files. | `spec/fixtures/blast/bioruby/cd8a_cd8b_blastp.bl2seq` | `bacf6a696044c0751edd37d72025326ac19417e39f76139e1ac568d54c098e2f` |
| `test/data/bl2seq/cd8a_p53_e-5blastp.bl2seq` | BioRuby BSDL option; the same query against P53 with `-e 1e-5`, no alignment printed. Same required notice files. | `spec/fixtures/blast/bioruby/cd8a_p53_e-5blastp.bl2seq` | `7f6e883493ac3be2114dfe4794e4a324bb67e7e9064c211bed60a6527c783b33` |
| `test/data/rpsblast/misc.rpsblast` | BioRuby BSDL option; an RPS-BLAST 2.2.18 report of three queries (a test sequence, a random sequence, and GenBank AAD49229.2) against Pfam 22.0 via CDD, printing Pfam family descriptions (CC0) and aligned fragments. Re-check the data rights of the queries at release review. Same required notice files. | `spec/fixtures/blast/bioruby/misc.rpsblast` | `9e44883a6a78e25db6da697431f3d64a6844cc4fd05d39e2bc2eca7b4cf428c4` |
| `test/data/litdb/1717226.litdb` | BioRuby BSDL option for the file; a LITDB citation of Boyd et al. (1991) *Gene* 103:45-52 (title, journal, keywords, authors; no abstract). Same required notice files via [`NOTICE`](../NOTICE). | `spec/fixtures/litdb/1717226.litdb` | `dcacd8b0a50aa28d404086920e9f9caab8beb064499540015ffb2d9ee6209c98` |
| `test/data/sanger_chromatogram/test_chromatogram_abif.ab1` | BioRuby BSDL option for the file (not a `LEGAL` exception); an ABI 3730 trace (sample `3276528`) of a 428-base read, contributed with the readers in 2009. Its biological origin is not documented; re-check its data rights at release review. Same required notice files. | `spec/fixtures/sanger_chromatogram/test_chromatogram_abif.ab1` | `8dcd2b30c70cc4ca455868b9f0df5dc588c54ff0be00066810c11442acd6effc` |
| `test/data/sanger_chromatogram/test_chromatogram_scf_v2.scf` | BioRuby BSDL option; the same trace converted to SCF version 2, same data note. Same required notice files. | `spec/fixtures/sanger_chromatogram/test_chromatogram_scf_v2.scf` | `bc906663f3e6051bad5bd77d351c855991ce7dd4f68ba59909245aafe918153e` |
| `test/data/sanger_chromatogram/test_chromatogram_scf_v3.scf` | BioRuby BSDL option; the same trace as SCF version 3, same data note. Same required notice files. | `spec/fixtures/sanger_chromatogram/test_chromatogram_scf_v3.scf` | `db84e92dc2aacbf0d84f003593494292e8799a4677c003f6b7d19ff4abfd0061` |
| `test/data/uniprot/P03589.uniprot` | UniProtKB/Swiss-Prot P03589 (entry version 78), CC BY 4.0 per BioRuby's `LEGAL` and the record's own `CC` notice; attribute the UniProt Consortium and link the license via [`NOTICE`](../NOTICE). Unmodified. | `spec/fixtures/uniprot/P03589.uniprot` | `d7ee59f00a3925284eeca7b526a402c9df32e9db47ea77d7e32bedbec9fd5729` |
| `test/data/uniprot/P28907.uniprot` | UniProtKB/Swiss-Prot P28907 (entry version 213), CC BY 4.0 as above. Unmodified. | `spec/fixtures/uniprot/P28907.uniprot` | `23fb46703635e35499c4f6aee93fb5e221394f176ec4ee2753ea7f591d116604` |
| `test/data/uniprot/P49144.uniprot` | UniProtKB/Swiss-Prot P49144 (entry version 127), CC BY 4.0 as above. Unmodified. | `spec/fixtures/uniprot/P49144.uniprot` | `2ea799f5c09ad8a8a532776fc157aa60101bfe3b5dd9e73ad312cda4f2af8b9e` |

`example1.txt` supplies a multi-record, wrapped FASTA sample with spaces in
sequence lines; `example2.txt` supplies a single record with mixed case. They
are reserved for the first FASTA reader/writer slice. `gc.prt` is the
source of every built-in `Bio::CodonTable`;
[`codon_table_spec.cr`](../spec/bio/data/codon_table_spec.cr) parses it and
checks each table against the compiled data.

The `spec/fixtures/fastq/` files are the example set published with P.J.A. Cock,
C.J. Fields, N. Goto, M.L. Heuer and P.M. Rice, "The Sanger FASTQ file format for
sequences with quality scores, and the Solexa/Illumina FASTQ variants", *Nucleic
Acids Research* 38(6):1767-1771 (2010), doi:10.1093/nar/gkp1137, as BioRuby
vendors them at the pinned commit (they also ship with Biopython and BioPerl). Their
`README.txt`, copied with them, grants permission to freely distribute and modify
them and asks that the README be kept and the paper cited; both are done, and the
files are unmodified as it requests. They are not listed in BioRuby's `LEGAL`. The
`longreads` and `wrapping` reads derive from public Roche 454 and NCBI Short Read
Archive runs; the other records are artificial. The FASTQ specs
([`spec/bio/db/fastq/`](../spec/bio/db/fastq)) read every file. No other upstream
fixture has been imported, except the GenBank, EMBL, and UniProtKB records below.

`spec/fixtures/genbank/SCU49845.gb` (GenBank U49845.1, *Saccharomyces cerevisiae*
TCP1-beta, AXL2, and REV7) and `CAA35997.gp` (GenPept CAA35997.1, bovine bone Gla
protein) are the records BioRuby's `test_genbank.rb` and `test_genpept.rb` read,
copied byte for byte. They are not listed in BioRuby's `LEGAL`, so the BSDL option
of its `COPYING` applies to the files. The data are NCBI GenBank records; the
[GenBank release notes](https://ftp.ncbi.nlm.nih.gov/genbank/gbrel.txt) state that
"NCBI places no restrictions on the use or distribution of the GenBank data", while
noting that submitters may claim rights in what they submitted. Both records are
published research sequences (Roemer et al., *Genes Dev.* 10:777-793, 1996; Kiefer
et al., EMBL X51700) with no such claim in the record; recheck at release review.
The GenBank specs ([`spec/bio/db/genbank/`](../spec/bio/db/genbank)) read both.

`spec/fixtures/embl/AB090716.embl` and `AB090716.embl.rel89` (ENA AB090716.1, a
*Haplochromis* LWS opsin gene, in the layouts before and after EMBL release 87) are the
records BioRuby's `test_embl.rb`, `test_embl_rel89.rb`, and `test_embl_to_bioseq.rb` read,
copied byte for byte. They are not listed in BioRuby's `LEGAL`, so the BSDL option of its
`COPYING` applies to the files. The data are INSDC records, which the
[INSDC policy](https://www.insdc.org/policy/) makes available without restriction on use or
distribution; the submitter's published contact details in the first reference are part of
the public record. Recheck at release review.

`spec/fixtures/uniprot/P03589.uniprot`, `P28907.uniprot`, and `P49144.uniprot` are the
UniProtKB/Swiss-Prot entries BioRuby's `test_uniprotkb_P03589.rb`, `test_uniprotkb_P28907.rb`,
and `test_uniprotkb_P49144.rb` read, copied byte for byte. BioRuby's `LEGAL` lists them as
"Copyrighted by the UniProt Consortium ... Distributed under the Creative Commons Attribution
(CC BY 4.0) License", as each record's own `CC` lines state; the attribution and license link
are in [`NOTICE`](../NOTICE), and the files are unmodified. BioRuby's
`test/data/uniprot/p53_human.uniprot` is **not** imported: its notice permits use only "as long
as its content is in no way modified", a condition this MIT shard does not take on for a test
fixture. The cases that read it are restated with original text (see
[`coverage.md`](coverage.md#uniprotkb)). The EMBL and UniProtKB specs
([`spec/bio/db/embl/`](../spec/bio/db/embl)) read all five files.


### NCBI E-utilities recorded responses

| Recorded response | Request | Destination | SHA-256 |
| --- | --- | --- | --- |
| `efetch_bad_db.xml` | EFetch from an unknown database (HTTP 400). | `spec/fixtures/eutils/efetch_bad_db.xml` | `eb29917ef110d5398d873c25668518b4738b7e1e777963a0cef6c22e2dde0448` |
| `efetch_history_0.txt` | EFetch MEDLINE from that history, `retstart=0`, `retmax=5`; abstracts replaced. | `spec/fixtures/eutils/efetch_history_0.txt` | `4d4546ee17e37fcbad6c2b5f0a556d49e85a7288aeb4af4fd181d5d1da8d0e59` |
| `efetch_history_5.txt` | The same, `retstart=5`, `retmax=3`; abstracts replaced. | `spec/fixtures/eutils/efetch_history_5.txt` | `27bfd9f35ef61c8a460f4e0e8df3de66ac825f643c43f7cf71a937fc61eb502e` |
| `efetch_medline.txt` | EFetch MEDLINE of PMIDs 20739307 and 16734914; abstracts replaced. | `spec/fixtures/eutils/efetch_medline.txt` | `4b49d111eea3fff18e3a02784456b630a13dcba9b3ce8f2d02c1946e79683f4c` |
| `einfo.xml` | EInfo database list. | `spec/fixtures/eutils/einfo.xml` | `7762bbbe5dff952c569e127b33c6d7a0667a3d4efc6042117474650da26e67be` |
| `einfo_pubmed.xml` | EInfo for `db=pubmed`. | `spec/fixtures/eutils/einfo_pubmed.xml` | `d8c87c791b1b1a5efb4f7dfadf8f6e5dba5d731fe22fda6863dc964f36434203` |
| `elink.xml` | ELink `pubmed_pmc` of PMIDs 20739307 and 16734914. | `spec/fixtures/eutils/elink.xml` | `321d8e77c6993fcbbae0a7ec27531bf4f5113c6bcbd067a002028d36ef198062` |
| `elink_history.xml` | The same with `cmd=neighbor_history`. | `spec/fixtures/eutils/elink_history.xml` | `b25333c687bd84d6fdf04b94727d61e1149e19f37e529b6e095a9428ccf4b342` |
| `epost.xml` | EPost of PMIDs 20739307 and 16734914. | `spec/fixtures/eutils/epost.xml` | `a4cd49c4928b4bcd8724534f3786b90201799640f39b7a7bb0d9b1b59ed1497d` |
| `epost_invalid.xml` | EPost of an invalid ID (`<ERROR>`s). | `spec/fixtures/eutils/epost_invalid.xml` | `f1bc7ea36d76b906f71d0b02a18a77c2673ed35ca0a6657f882a6cc735964fd6` |
| `esearch_bioruby_0.xml` | ESearch `term=bioruby`, `retmax=3`, `retstart=0`. | `spec/fixtures/eutils/esearch_bioruby_0.xml` | `1be8c2d108f8e87d313ca17cf037f6715664fc4b51ca2d570394263ad0e40117` |
| `esearch_bioruby_3.xml` | The same, `retstart=3`. | `spec/fixtures/eutils/esearch_bioruby_3.xml` | `b410f9d87f742c78c35f413b5fa53d515170ea355b1a0bddf9e5692459d5fe0b` |
| `esearch_bioruby_6.xml` | The same, `retstart=6`. | `spec/fixtures/eutils/esearch_bioruby_6.xml` | `c2d855da63346652be4df099c9e01d7503608cb75f20d3704cd7775e9f9bf2ab` |
| `esearch_count.xml` | ESearch `rettype=count`. | `spec/fixtures/eutils/esearch_count.xml` | `404434bd7ae5cd89bbab536b3827864899ac6b0694e45ee044552a9c08aef0a9` |
| `esearch_empty_term.xml` | ESearch with an empty term (an `<ERROR>`). | `spec/fixtures/eutils/esearch_empty_term.xml` | `6879d61fa619c835d7c91b3bfbeed94b97414cf22de985fc45a2c2e343168f1a` |
| `esearch_history.xml` | ESearch `usehistory=y`. | `spec/fixtures/eutils/esearch_history.xml` | `0143f4b3ef4226cb561346cc81b95106e48a64658ce6f405f1c3c7cbb4d8590e` |
| `esearch_not_found.xml` | ESearch with a phrase that matches nothing. | `spec/fixtures/eutils/esearch_not_found.xml` | `ef94cdde21d1b2351630f62bb385a51b1e8bf52516abc450e36b5e6594b95fb8` |
| `esummary.xml` | ESummary (version 1.0) of PMIDs 20739307 and 16734914. | `spec/fixtures/eutils/esummary.xml` | `36e725758ce2e9f2da846d038b264a9113b95f837bea3d033d3d33beb9fca074` |
| `esummary_partial.xml` | ESummary of 20739307 and an unknown UID. | `spec/fixtures/eutils/esummary_partial.xml` | `0c52fae7a57f7238e7cbc9dd866e30c9d04c9c99aa502c08cb34c65146ee29b1` |
| `http429.json` | A real HTTP 429 body, captured by hand; client address replaced by `192.0.2.1`. | `spec/fixtures/eutils/http429.json` | `8835a129758e08d61aaf1719f1bff5a9eaff3bd436db098bb2b0679737600f42` |
| `http502.html` | A real HTTP 502 page from NCBI, captured by hand. | `spec/fixtures/eutils/http502.html` | `8128514a9917b6dcdf20f7ee24d6b00a27b2a6aa0f971acb988f358f25ac4005` |

### wwPDB entries

Downloaded byte for byte from RCSB PDB on 2026-10-22; CC0 1.0 per the wwPDB usage policy, which
encourages attributing the structures' authors. [`NOTICE`](../NOTICE) names each entry's primary
citation (its `JRNL` record) and the wwPDB.

| Entry | Contents (`Last-Modified`) | Destination | SHA-256 |
| --- | --- | --- | --- |
| [1CRN](https://doi.org/10.2210/pdb1CRN/pdb) | Crambin, X-ray at 1.5 Å: one chain of 46 residues, helices, a sheet, three disulfides, `CONECT`s, no `HETATM` (22 Sep 2025). | `spec/fixtures/pdb/1CRN.pdb` | `42199a30a0701864a2a5cc76cd7f35cc544cd0e65fbcf63e03c166543249b811` |
| [1UBQ](https://doi.org/10.2210/pdb1UBQ/pdb) | Ubiquitin, X-ray at 1.8 Å: 76 residues and 58 waters, a five-stranded sheet (22 Sep 2025). | `spec/fixtures/pdb/1UBQ.pdb` | `d4a6812d8951cf6594e6a0763f089e35f5a80b62acb3c117b2c5565228a7b161` |
| [2MAG](https://doi.org/10.2210/pdb2MAG/pdb) | Magainin 2, solution NMR: ten models of 23 residues and an `NH2` cap with `HET`, `LINK`, `SITE`, and `CONECT` records (22 Sep 2025). | `spec/fixtures/pdb/2MAG.pdb` | `eb2ae17c68f1753f27f81dd7d191ddd9542a007881f885eec40818cb870466b7` |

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

BioRuby's `lib/bio/db/fastq.rb` (SHA-256
`082b7159dff931a6352ae96be4cc829b3cea70e694f5e13219fe43e15bc9b0bd`),
`lib/bio/db/fastq/format_fastq.rb` (SHA-256
`f166e399a02954c34ae024c23d6147c40c553937d41c933c045e42a9f21eac4c`),
`lib/bio/db/fastq/fastq_to_biosequence.rb` (SHA-256
`d54dd813f68f84101914ab4790e19d16df526a577d33f2f34e273d8c5ddf9696`), and
`test/unit/bio/db/test_fastq.rb` (SHA-256
`53c6e4e1622ce5a770147413587ab3a82a4063aae1bfaeed4243d1a8e3d8ca53`) were read at the
pinned commit for their API, option names, and the test inventory in
[`coverage.md`](coverage.md) only. `src/bio/db/fastq.cr` and `src/bio/db/fastq/*.cr`
are independent implementations of the format as Cock et al. (2010) describe it; no
upstream code or test source was copied. Expected scores in the FASTQ specs are
computed from the published offsets, not taken from BioRuby. No Biopython or BioJava
source was consulted.

BioRuby's `lib/bio/db/genbank/common.rb` (SHA-256
`a2c4f07a9a4c3f340485b9567605a012c92627086331d23d77e38c7b30281370`), `genbank.rb` (SHA-256
`882fb7d27ca272b81e2853139510a58c41ac3ad44ae497790dbd8caa751590d1`), `genpept.rb` (SHA-256
`8317e99c04999c216d5234034ecbfad0c679ca42d5e8793aab551fc8cfba2f7b`), `refseq.rb` (SHA-256
`e45d2dc1df5df3693183c8786bb346884cdf99580ae14adeca9ba7c23219aacc`), `ddbj.rb` (SHA-256
`e6feabd45f3ffbb79d7158a4e3b784b504680e282a63cf29429f6c41fe29f6b4`),
`genbank_to_biosequence.rb` (SHA-256
`f09815c7600e410e67356fddcf4ccc7f7c1894b1903a942a5c86cebaf1d36413`), and
`format_genbank.rb` (SHA-256
`05eef2f3b2a247b9715a8b68f921386486b1e3929e290e6a62b9d435e81af02d`), and the tests
`test/unit/bio/db/genbank/test_common.rb` (SHA-256
`ff5c4eddecc9de4f3a6fe4e4a0ec36c7c28b8b0d29c4b77e56b211f98ad50a9e`), `test_genbank.rb`
(SHA-256 `7758deb804360a033a3fb0130853d1a2be7e3af3e5ccbb12aa10daede4973325`), and
`test_genpept.rb` (SHA-256
`707d17ada4c43302132b895214d82c61f19287602fc4d85cabfa4d42d1812fb9`) were read at the pinned
commit for their API, field mapping, and the test inventory in [`coverage.md`](coverage.md).
`src/bio/db/genbank.cr` and `src/bio/db/genbank/*.cr` are independent implementations of the
format as NCBI's GenBank release notes and the INSDC Feature Table Definition describe it. To
give the same results, three small rules follow BioRuby under its BSDL option: the `JOURNAL`
pattern that splits volume, issue, pages, and year; the author-name conversion (`Roemer,T.` to
`Roemer, T.` and back); and the writer's molecule-type fallback pattern
(`DNA|(t|r|m|u|sn|sno)?RNA`). No upstream test source was copied; the GenBank specs use the two
imported records and original text. No Biopython or BioJava source was consulted.

BioRuby's `lib/bio/db/embl/common.rb` (SHA-256
`3a5df476c3fe893c6510c7fae5c09ee773d7eb8995ccc9aad90e1d686e29071e`), `embl.rb` (SHA-256
`54848d40b35c342e371326bc03f51dca70efa0df2a2495a32321cfa570a0d3ea`), `embl_to_biosequence.rb`
(SHA-256 `68591ecd39e1f856e9c55abd8b471514f64db35b8e14ef39eb3a1470c1e91096`), `format_embl.rb`
(SHA-256 `acfe0de3fae62f716606ebe369128dd9a3d43723907c55692218d41b74579353`), `uniprotkb.rb`
(SHA-256 `cff5bbdf87498edd3686abc95850cdce27355133beb5833c8f24c7d2d1463745`), `sptr.rb` (SHA-256
`e79684fdfa252015db904b6d2c71e964a3f76cd9c2e543b81b8e76e3fcafac24`), `swissprot.rb` (SHA-256
`6342f1da2cc42dc0f4a86b5f3d5cbf732df92cd99423016b590dcb4345142ddf`), `trembl.rb` (SHA-256
`22624086c24b46fed4ff3b4783465c0bfd3918a6e90cf1bba14c0b3dfcb3a300`), and `uniprot.rb` (SHA-256
`bfb2a60218b048128f33bbaba9539a5c5b0b76851d9b1bd9281b9e32c8c5ff54`), and the tests under
`test/unit/bio/db/embl/`: `test_common.rb` (SHA-256
`25b89a6ad10234092d1b185f793615badd0852f45f8212880cdaca8cd2bc118d`), `test_embl.rb` (SHA-256
`00373329215e125590b7d78b448a7ebcf7b8b9dcfaa852c8b84a211f924bd7a2`), `test_embl_rel89.rb`
(SHA-256 `b61e043f574f6e8b1efecac178dee46a019bdfb362fe05a9b8ff1f865f354f2d`),
`test_embl_new_part.rb` (SHA-256
`8a9f2464aeef4047ffcb8a91f1182e58f5547a6c37af726173f21462cf4d955e`), `test_embl_to_bioseq.rb`
(SHA-256 `f3e236895dc067947e8ac84decccd32cff2393f4f5822c8d03a248abda0f45ba`),
`test_uniprotkb.rb` (SHA-256 `ebb6dc67ea7ce9188d93872ae5b2e80fa47ffe18a168c2b6c08430dc22815320`),
`test_uniprotkb_new_part.rb` (SHA-256
`b1ad7000ad05ff407993be11fc33ebd6fcb52188c8633d1145070d38a01287ca`),
`test_uniprotkb_2023_format.rb` (SHA-256
`3f6f8da9b853d9aea5831f366df63ea3cffd8c2cbed98a29907cfbe9288002ff`),
`test_uniprotkb_P03589.rb` (SHA-256
`ddb9b51a68425201fc027beb21fc7461f307f74485d87c74d2b1a3f6158e611c`),
`test_uniprotkb_P28907.rb` (SHA-256
`8e2f18282dd4010ebcf6e8e2832c88fb95adcd91290df480cea4272a900c0e7c`),
`test_uniprotkb_P49144.rb` (SHA-256
`d814de0e108993b90dfc80663d955191395f3ae938404881d8d037897349cbcb`), and `test_uniprot.rb`
(SHA-256 `0f9be67b087294507889dd6b19f990fa644d34a66b7d3e71e3b5ffd61a28b30e`) were read at the
pinned commit for their API, field mapping, and the test inventory in
[`coverage.md`](coverage.md). `src/bio/db/embl.cr`, `src/bio/db/embl/*.cr`,
`src/bio/db/uniprotkb.cr`, and `src/bio/db/insdc/*.cr` are independent implementations of the
formats as the ENA (EMBL) user manual, the UniProtKB user manual, and the INSDC Feature Table
Definition describe them. To give the same results, these small rules follow BioRuby under its
BSDL option: the shape of the `RL` pattern that splits journal, volume, issue, pages, and year;
the author conversion (`Terai Y.` to `Terai, Y.`, a comma before the last word) and `RG`
consortia appended to the authors; and, for UniProtKB, the `synonyms` rules (`EC` numbers as
`"EC n"`, `Allergen=` and `CD_antigen=` prefixes, names inside `Includes`/`Contains` left out)
and the old-layout `DE` rules (the name before the first `(` or `[`, `" (Fragment)"` added). No
upstream test source was copied; the specs use the five imported records and original text. No
Biopython or BioJava source was consulted.

## Benchmark baselines (installed, not imported)

[`bench/`](../bench/README.md) compares bio-crystal with BioRuby and Biopython.
`bench/baselines.sh setup` installs them from their package registries into
git-ignored directories under `bench/baselines/`. No source, test, or data file
of either is copied into this repository or distributed with the shard, and
neither is a dependency of the shard. The lock files pin the exact packages:

| Package | Version | Pinned by | License (package metadata) |
| --- | --- | --- | --- |
| [`bio`](https://rubygems.org/gems/bio/versions/2.0.6) (BioRuby) | 2.0.6 | [`Gemfile.lock`](../bench/baselines/Gemfile.lock), `sha256=e2c39b0c30967457b9b636ede3e567b00ec06ca1752b7d27135b7b2762df05f1` | Ruby (`COPYING` also offers BSDL, as above) |
| [`biopython`](https://pypi.org/project/biopython/1.88/) | 1.88 | [`requirements.txt`](../bench/baselines/requirements.txt), hashes of every wheel and the sdist | `LicenseRef-Biopython-License-Agreement` |
| [`numpy`](https://pypi.org/project/numpy/2.5.3/) (Biopython dependency) | 2.5.3 | same | `BSD-3-Clause AND 0BSD AND MIT AND Zlib AND CC0-1.0` |

The released `bio` 2.0.6 gem is a different snapshot from the BioRuby commit
pinned above for fixtures; results name the gem version. The benchmark
scripts [`bioruby.rb`](../bench/bioruby.rb) and
[`biopython.py`](../bench/biopython.py) are original code that calls each
library's public API. The benchmark corpora are synthetic: generated by
[`bench/support.cr`](../bench/support.cr) from a fixed seed, pinned by
[`bench/corpora.sha256`](../bench/corpora.sha256), and derived from no
upstream record.

## Packed sequence storage and zero-copy views (issue #44)

`src/bio/residues.cr`, `src/bio/packed_sequence.cr`, `src/bio/file_sequence.cr`,
`src/bio/remote_sequence.cr`, `src/bio/remote_sequence/ncbi.cr`, their specs
(`spec/bio/residues_spec.cr`, `packed_sequence_spec.cr`,
`file_sequence_spec.cr`, `remote_sequence_spec.cr`), and `bench/packed.cr`
are independently written. **No upstream source, test, or fixture was
imported, read, or translated** for this work, so there is no upstream
artifact to pin or checksum and no manifest row is added. **No BioJava source
was copied or translated.**

Formats and layouts used, from their public descriptions only:

- The two-bit layout with an exception list for non-ACGT runs and a run list
  for soft-masking follows the idea of UCSC's `.2bit` (N blocks and mask
  blocks); the byte layout here is different and the code is not derived from
  UCSC's.
- The FASTA line layout (`line_bases`, `line_width`, record offset) and the
  five-column `.fai` index are those documented for `samtools faidx`; only the
  format is used.
- The remote proxy uses NCBI EFetch's documented `seq_start` and `seq_stop`
  parameters.

No fixture files were added. The specs build their FASTA files, indexes, and
remote responses in code from invented residues; the benchmark's chromosome is
a deterministic synthetic sequence (see `bench/README.md`).

## Gene models, coordinate mapping, and genomic parsers (issue #45)

`src/bio/gene_model.cr`, `src/bio/gene_model/{text,gtf_like,gff3}.cr`,
`src/bio/refflat.cr`, `src/bio/cytoband.cr`, `src/bio/hgnc.cr`,
`src/bio/geneid.cr`, `src/bio/genemark.cr`, `src/bio/feature_gc.cr`,
`src/bio/fasta_splitter.cr`, `src/bio/blast_gff3.cr`,
`src/bio/db/gff3/writer.cr`, and their specs (`spec/bio/gene_model_spec.cr`,
`gene_model_gff3_spec.cr`, `genomic_parsers_spec.cr`, `feature_gc_spec.cr`,
`fasta_splitter_spec.cr`, `blast_gff3_spec.cr`, `gff3_writer_spec.cr`) are
independently written. **No upstream source, test, or fixture was imported,
read, or translated** for this work, so there is no upstream commit, path,
license, or checksum to pin and no manifest row is added. **No BioJava source
was copied or translated**, and none was consulted.

Formats are implemented from their public descriptions only. The spec data is
invented, inline in the spec files (no fixture files were added), and was
written to those layouts. **None of it is output of the real program or
database**, so it shows that the readers follow the documented layout and not
that they accept every real file. Before relying on a reader for real data,
record a real sample, pin it here with its source, version, license, and
SHA-256, and add it to the spec.

| Reader | Layout used | Source of the description | Real sample checked |
| --- | --- | --- | --- |
| `Bio::UCSC::RefFlat` | 11 tab-separated columns (gene, transcript, chrom, strand, txStart, txEnd, cdsStart, cdsEnd, exonCount, exonStarts, exonEnds), zero-based half-open | UCSC Genome Browser table schema for `refFlat` | no |
| `Bio::UCSC::CytoBand` | 5 columns (chrom, start, end, name, gieStain), zero-based half-open; stain values `gneg`, `gpos25..100`, `acen`, `gvar`, `stalk` | UCSC `cytoBand` / `cytoBandIdeo` schema | no |
| `Bio::HGNC` | header-driven TSV; current (`hgnc_id`, `symbol`, `alias_symbol`, ...) and legacy (`HGNC ID`, `Approved symbol`, ...) column names | genenames.org download documentation | no |
| `Bio::GeneID` | GFF2, 9 columns; exon features `First`, `Internal`, `Terminal`, `Single`; the group is the gene name | geneid manual's GFF output description | no |
| `Bio::GeneMark` | GTF2.2, 9 columns; `gene_id` and `transcript_id` attributes; `CDS`, `start_codon`, `stop_codon` | GTF2.2 specification and GeneMark's GTF output description | no |
| `Bio::GFF3::Writer`, `UniProtConverter` | GFF3 1.26 escaping; `protein_match`/`match_part` with `Target`; UniProt `sp|ACC|ENTRY` and `tr|` identifiers and accession pattern | Sequence Ontology GFF3 specification; UniProt accession and FASTA header documentation | no |

Interpretations that are choices rather than facts of the formats, and that a
real sample could prove wrong:

- GeneID's and GeneMark's *frame* column is read as the GFF *phase* (bases to
  skip to the first full codon).
- A GeneMark `stop_codon` outside the `CDS` rows is added to the CDS, and one
  inside them changes nothing.
- refFlat has no frame, so the CDS is complete (`phase` 0).
- HGNC multi-valued columns split at `|`, and at `,` for the older symbol
  columns.

The coverage table in [`coverage.md`](coverage.md#gene-models-coordinate-mapping-and-genomic-parsers-issue-45)
lists the upstream tests that have not been inventoried.

## Progressive MSA and generic OBO ontologies (issue #46)

`src/bio/msa.cr`, `src/bio/msa/{substitution_matrix,aligner,guide_tree}.cr`,
`src/bio/ontology.cr`, and their specs (`spec/bio/msa_spec.cr`,
`spec/bio/msa/aligner_spec.cr`, `spec/bio/msa/substitution_matrix_spec.cr`,
`spec/bio/ontology_spec.cr`) are independently written. **No upstream source,
test, or fixture was imported, read, or translated** for this work, so there is
no upstream commit, path, license, or checksum to pin and no manifest row is
added. **No BioJava source was copied or translated**, and none was consulted.
The two capabilities share no code and can be reviewed separately: MSA reads
`Bio::AAindex1`/`Bio::AAindex2` and writes `Bio::Alignment`/`Bio::Tree`;
`Bio::Ontology` reads `Bio::GO::OBO` stanzas.

Algorithms, from their published descriptions only: Needleman–Wunsch (1970) and
Gotoh (1982) affine-gap global alignment; Hirschberg (1975) with the affine-gap
corrections of Myers and Miller (1988) for linear memory; UPGMA (Sokal and
Michener, 1958); the sum-of-pairs score and tree-dependent restricted
partitioning for refinement, as widely described (MUSCLE, Edgar 2004). OBO is
implemented from the OBO 1.4 syntax and semantics documents by the existing
`Bio::GO::OBO` reader plus the new graph layer.

Data:

- **No substitution matrix is bundled.** BLOSUM62 and the like are read by the
  user from AAindex2 or the NCBI text layout; a matrix transcribed by hand
  could not be checked offline. The specs use the invented AAindex fixtures
  already in `spec/fixtures/aaindex/` (see the manifest) and small inline
  matrices.
- **The one published example** is the Needleman–Wunsch alignment of
  `GCATGCU` and `GATTACA` (match +1, mismatch −1, gap −1: best score 0; the
  alignments `GCA-TGCU`, `GCAT-GCU`, and `GCATG-CU` against `G-ATTACA` are
  optimal), from the Wikipedia article "Needleman–Wunsch algorithm". It was
  recalled from memory and not re-fetched; the spec re-derives the score
  independently by exhaustive enumeration, so it cannot pass on a misremembered
  number unless the number is also right.
- Every other input (sequences, ontologies) is **invented**, inline in the
  specs, written to the layouts of the OBO 1.4 specification and to the way GO,
  SO, ChEBI, and HPO use it. No real `go.obo`, `so.obo`, `chebi.obo`, or
  `hp.obo` was read. Property tests use fixed seeds (`Random.new(seed)`).

The issue lists pairwise alignment as a prerequisite "as available". The
repository has none (`src/bio/pairwise_alignment.cr` is a two-line require that
loads itself), so `Bio::MSA::Aligner` implements the pairwise engine.

## Motif models, PSSM scanning, and motif formats (issue #49)

`src/bio/motif.cr`, `src/bio/motif/*.cr`, `spec/bio/motif/*`, and `spec/fixtures/motif/*` are
independently written. **No upstream source, test, or fixture was imported, read, or translated**,
so there is no upstream commit, path, license, or checksum to pin and no row is added to the
"Imported files" manifest. **No BioJava source was copied or translated, and none was consulted.**
Biopython (`Bio.motifs`), BioPerl, and the MEME suite were not read for this work; the public
names `PFM`, `PWM`, `PSSM`, `consensus`, `degenerate_consensus`, and the threshold names
(`fpr`, `fnr`, `balanced`) follow their published terminology only. The existing
`Bio::Meme::MotifFile` (this repository) is reused to read MEME motif files.

The **format layouts were written from memory of the formats' public descriptions and of what other
libraries read and write; none was checked against the format's own specification or against
files produced by JASPAR, TRANSFAC, MEME, AlignACE, Cluster-Buster, or NestedMICA, and none of
those programs is installed here.** TRANSFAC is a licensed database and no TRANSFAC data was read
(`demo.transfac` is hand-written in its entry layout). The JASPAR REST JSON field names and URLs
(`matrix_id`, `pfm`, `results`, `next`, `/api/v1/matrix/`) are from memory of the API as documented
and were not fetched; the recorded responses are hand-written, not captured from the service.
The live example is tagged `network` and has never been run.

Original fixtures in `spec/fixtures/motif/` (hand-written; the matrices are invented, `DEMO0001.1`
and so on, and are **not** JASPAR or TRANSFAC entries, so no third-party notice applies):

| File | Origin | SHA-256 |
| --- | --- | --- |
| `demo.jaspar` | hand-written, JASPAR lettered layout, two matrices | `9bfe0ed881cdbbd3375f3042f8b3b3d8e9c09025e36deb0f22ef460217539a13` |
| `demo.pfm` | hand-written, headerless four-row layout | `415324f879cf3372d5a884105f899a7dbf88409dd786443f714a14e4113a924c` |
| `demo.transfac` | hand-written, TRANSFAC entry layout, two entries | `1b7c70e2058afca5f47bedab23faf1df355f1b9510e2a8c688d579f1543969d5` |
| `demo.meme` | hand-written, MEME minimal motif format | `54fbbc2a3de846b305931663ce6a3d3e0e1d761e32ee31fb199585864297c7b1` |
| `demo.alignace` | hand-written in the layout the reader documents | `2a3af2f270c146fdae4a43840a8af289ed6bab09ce1e374543bb315a623fe4de` |
| `demo.clusterbuster` | hand-written, one row of A C G T counts per position | `a6c08ba44dc40a9de89e37babdb1288aac20a09f6e4f6618991e268b00f5c356` |
| `demo.xms` | hand-written, XMS `motifset` | `3de939319d239571c5dcc748c78560fb6c239062f9726b5b3ed3296d51596e6b` |
| `jaspar_rest/matrix.json` | hand-written REST matrix response | `baf133c7cd832b01ffaeb42c5e646b25edb12f5294a648da5935ae728d30b442` |
| `jaspar_rest/search_1.json`, `search_2.json` | hand-written REST search pages | `55a3351002d3676882a6eb2212da734f5beb0ada69b647aefb21947e3300392d`, `65a64abd6e0937c617b748b5f5af54c00b9249b6464d146d323f2dac00841d12` |

Algorithms and formulas, from published descriptions only:

- Log-odds scoring `log2(p / background)` with pseudocounts spread by the background: the
  standard position-weight-matrix construction (Stormo et al. 1982, *Nucleic Acids Res.* 10, 2997;
  Wasserman and Sandelin 2004, *Nat. Rev. Genet.* 5, 276). The pseudocount convention (a total per
  position shared by the background) is this library's, stated in `PFM#to_pwm`.
- Score distribution by dynamic programming over positions with scores rounded to a step
  (as in the exact methods of Staden 1989 and Touzet and Varré 2007); thresholds from the tail
  probabilities (false positive and false negative rates). The worked examples in the specs are
  computed by hand with binary fractions.
- Information content: Schneider et al. (1986), *J. Mol. Biol.* 188, 415, as the relative entropy
  to the background (no small-sample correction).
- The degenerate consensus rule (all letters at or above a frequency) is **this library's own** and
  is not Cavener's (1987) or any program's; it is documented in `PFM#degenerate_consensus`.

## Procedure for each future import

## EBI Dbfetch and TogoWS recorded responses

No upstream source or test file was imported for the Phase 6 services. The
current endpoint shape was checked against EMBL-EBI's [Dbfetch REST
documentation](https://www.ebi.ac.uk/Tools/dbfetch/syntax.jsp) and the TogoWS
REST description in the [TogoWS paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC2896079/).
On 2026-11-10, HTTPS GET requests to the supported endpoint forms returned
HTTP 200 for ENA `L12344` FASTA and UniProt `P04637` FASTA respectively. These
responses are recorded verbatim in `spec/fixtures/services/` and checked by
opt-in live specs. The records are service output; no source code is copied.

| Destination | Request | Recorded | SHA-256 |
| --- | --- | --- | --- |
| `spec/fixtures/services/ebi_L12344.fasta` | `https://www.ebi.ac.uk/Tools/dbfetch/dbfetch/ena_sequence/L12344/fasta?style=raw` | 2026-11-10 | `82c0ea91c7fb15c4bd7e909e17ad37c11601a554c5129df3a6b613acd6f25ca4` |
| `spec/fixtures/services/togows_P04637.fasta` | `https://togows.org/entry/uniprot/P04637.fasta` | 2026-11-10 | `86fc809f1fe26aac485c2aa526e13334ba5d71a2258d4615022f6f0d82fe7d78` |

Both clients use HTTPS GET and expose a configurable per-request timeout
(default 30 seconds). They do not retry requests and impose no client-side
rate limit; callers should follow each service's current usage policy. Any
non-2xx response raises `Bio::NetworkError` with its HTTP status and response
body, while connection, TLS, and timeout failures are wrapped with their
cause. `blastdbcmd` is run with literal argument arrays through
`Bio::Command`; absent executables raise `Bio::CommandError`.

BioRuby's `test/network/bio/io/test_biofetch.rb` and
`test/network/bio/io/test_togows.rb` were inventoried at the pinned commit
above; case dispositions are in `coverage.md`. Retired DAS, H-Inv, and
GenomeNet services were not implemented. OBDA registry parsing is deferred.

## Structure model, I/O, geometry, and spatial analysis (issue #47)

`src/bio/structure.cr`, `src/bio/structure/*.cr`, and `spec/bio/structure/*` with
`spec/support/structure.cr` are independently written. **No upstream source, test, or fixture was
imported, read, or translated**, so there is no upstream commit, path, license, or upstream
checksum to pin and no row is added to the "Imported files" manifest. **No BioJava source was
copied or translated, and none was consulted.** Biopython, the other library whose public design
this follows in shape (the SMCRA hierarchy and `full_id` tuples are the standard published model,
Hamelryck and Manderick, 2003), was not read for this work either; no Biopython file, test, or
fixture is in the repository.

Existing fixtures reused as inputs, already in the manifest above and unchanged:
`spec/fixtures/pdb/1CRN.pdb`, `1UBQ.pdb`, and `2MAG.pdb`.

Algorithms and data, from published descriptions only:

- SMCRA hierarchy and ID conventions: Hamelryck and Manderick (2003), *Bioinformatics* 19, 2308.
- Rigid superposition: Kabsch (1976), *Acta Cryst.* A32, 922 (the SVD form); Horn (1987), *J. Opt.
  Soc. Am. A* 4, 629 (the 4×4 quaternion matrix); Theobald (2005), *Acta Cryst.* A61, 478 (the
  characteristic-polynomial route to the largest eigenvalue).
- SVD of a 3×3 matrix by one-sided Jacobi rotations (Hestenes, 1958) and symmetric eigenproblems
  by cyclic Jacobi rotations.
- Solvent-accessible surface: Shrake and Rupley (1973), *J. Mol. Biol.* 79, 351; the golden-spiral
  point lattice. **Radii** (`SASA::RADII`) are the Bondi (1964) van der Waals values for H, C, N, O,
  S, P, the halogens, and Se; the metal-ion values are rounded literature values typed from
  memory and are **not verified against a source here**. They only matter for structures
  containing those ions, and `radii:` overrides them.
- Half-sphere exposure and contact number: Hamelryck (2005), *Proteins* 59, 38. The CA-only
  direction here is a simplified definition (see the module docs), not the published pseudo-CB.
- Maximum accessible surface per residue, for DSSP relative accessibility: the theoretical values
  of Tien et al. (2013), *PLoS ONE* 8, e80635, **typed from memory and not re-checked**.
- Chi-angle atom definitions: the IUPAC-IUB 1970 side-chain torsion nomenclature.
- Combinatorial extension: Shindyalov and Bourne (1998), *Protein Eng.* 11, 739. The thresholds
  (`d0` 3 Å, `d1` 4 Å, window 8, gap 30) are the published defaults as recalled; the refinement
  by dynamic programming on superposed distances (a score of `1/(1+(d/2.5)²)`) is this
  implementation's own and is not part of CE.
- Formats: wwPDB PDB format 3.3 column layout; the CIF 1.1 syntax; the mmCIF `_atom_site` and
  `_atom_site_anisotrop` categories of the PDBx/mmCIF dictionary; the BinaryCIF encoding
  specification (MessagePack container; `ByteArray`, `FixedPoint`, `IntervalQuantization`,
  `RunLength`, `Delta`, `IntegerPacking`, `StringArray`); the PDBML naming rule (category
  `xxxCategory`, items as attributes or child elements). The BinaryCIF and PDBML layouts were
  written from memory of the specifications and checked against an independent writer
  (`generate.py`), not against a file produced by the wwPDB or Mol\*, so conformance to real
  `.bcif` and `.xml` downloads is **unverified**.
- DSSP, NACCESS, and P-SEA output layouts: from the programs' documented column layouts, as
  remembered. **No real output of any of the three programs was read** and none of the programs
  is installed here. The wrappers' command lines (`mkdssp in out`, `naccess in`, `psea in`) are
  likewise unverified against the current releases; the `command:` argument exists so they can be
  corrected without a code change.
- RCSB and AlphaFold endpoints: `https://files.rcsb.org/download/<ID>.{pdb,cif,xml}`,
  `https://models.rcsb.org/<ID>.bcif`, `https://alphafold.ebi.ac.uk/api/prediction/<accession>`
  and the `pdbUrl`/`cifUrl`/`bcifUrl` fields of its JSON, as remembered; **no live request has
  been made** (the `network` specs are written and skipped).

Original fixtures, all in `spec/fixtures/structure/`, not imported (invented coordinates; two
altlocs, a point-mutation residue, an insertion code, a water, a zinc ion, anisotropic
displacement, two models, and a cell). `generate.py` is the source of the first four: it writes
the same atoms as PDB, mmCIF, PDBML, and BinaryCIF with the Python standard library only (its own
MessagePack writer), so the Crystal readers are tested against an independent writer. The
`tools/` files were written by a throwaway script that is not kept; the files are the source.

| File | Origin | SHA-256 |
| --- | --- | --- |
| `disorder.pdb` | `generate.py` | `43a6621689a143e1eb0c28a6008870240c68bc3227a7aec0ab853a5c34e91ff4` |
| `disorder.cif` | `generate.py` | `369bc90104440cbabdbe1e35923c96413bbf2f4329abbb821694784fba3730cf` |
| `disorder.xml` | `generate.py` | `eb721ac24509894d94a1ce82e126e8e8cc8cdc7736ed429883f251b5304d9fd6` |
| `disorder.bcif` | `generate.py` | `50bdcc042bb9a937fb967085051fb6230e96fd560c8a6d44ab9b6e56bf00ad18` |
| `generate.py` | original | `02223e96ed36bc8cde9d664563f6acbbc46f96f75fd8d469c55fb0f361c1af1a` |
| `tools/example.dssp` | original, DSSP layout | `087ea2d4db62c08d35b0440d537a0181e49c56bafdde5bb4c8ae46a85499a5f2` |
| `tools/example.rsa` | original, NACCESS layout | `b81e37ce46a210c7a91493a5444babed92448258eccd67ac64471194745d4ba9` |
| `tools/example.sea` | original, P-SEA layout | `92ca349e0e96d331f3daa038cc5b2998f2d40de47cffb397180d5bcd9ec68b09` |
| `tools/alphafold.json` | original, AlphaFold DB response shape | `89f341e72f4aeb43ba08a104bb62fe4cb4e67cc93481f5a6790757d41b7d856e` |

The spec helper's ideal-backbone builder (`build_backbone` in `spec/support/structure.cr`) uses
standard bond lengths (N–CA 1.458 Å, CA–C 1.525 Å, C–N 1.329 Å) and angles (111.2°, 116.2°,
121.7°) as typed constants; it does not read any data file.

Reference values in the specs are analytic (the area of one sphere and of two overlapping
spheres, a one-dimensional misfit RMSD of √0.02, the ideal-backbone angles, the sequence of
ubiquitin), not outputs of another program, because none is installed. The "published reference"
acceptance criterion is therefore met by definitions and closed forms, not by comparison with
Biopython, ProDy, or DSSP output; see `coverage.md`.

## Phylogenetic construction, consensus, formats, and drawing (issue #48)

`src/bio/phylo.cr`, `src/bio/phylo/*.cr`, `spec/bio/phylo/*`, and `spec/fixtures/phylo/*` are
independently written. **No upstream source, test, or fixture was imported, read, or translated**,
so there is no upstream commit, path, license, or checksum to pin and no row is added to the
"Imported files" manifest. **No BioJava source was copied or translated, and none was consulted.**
Biopython (`Bio.Phylo`) and BioRuby (`Bio::Tree`, `Bio::Phylip`) were not read for this work; where
a behavior is named after theirs (`trace`, `root_with_outgroup`, the Newick support conventions)
only the public name and documented meaning were used.

Original fixtures in `spec/fixtures/phylo/` (hand-written or produced by this code and checked by
eye; no upstream data, so no third-party notice applies):

| File | Origin | SHA-256 |
| --- | --- | --- |
| `mammals.nwk` | hand-written five-leaf tree | `6a4d824dfd2fd4fc6473a8aedaf30ac3d8acdcc7fabefb28d5559651546ddd64` |
| `mammals.phylogram.txt`, `mammals.cladogram.txt` | `Tree#to_ascii`, checked against the tree | `975d5c24203a8b41931a2e337601e715dc0f75b34c04040bbb36c1d055ec5313`, `084e35de94ec43a6ffd429959a0060a8ed46e91870442a5fd6bef9099690112d` |
| `mammals.phylogram.svg`, `mammals.cladogram.svg` | `Tree#to_svg`, coordinates checked by hand | `c75468afc4bd001e539fb343ce9c64c737b3a163cd4d7df5ad214ec07621ed6e`, `0cccf9fa853db09117ccd3641e4cbba24976fff88984166676c7c791c9dc2995` |
| `mammals.phyloxml` | hand-written to the documented reading rules | `6bac49ccd348500f7858035c0c911344da5db719a8ae5321b1d149972c2e3feb` |
| `mammals.nexml` | hand-written to the documented reading rules | `720b570434e974775e0b0b73d15a40e78a5a0f0e87516bb6fc17525eb0a3835c` |
| `mammals.cdao.xml` | hand-written in the documented CDAO profile | `6831430af153bede644fe5aa32cafb4aa5e1f53c51d039a2519bf7f0f00aad14` |

Algorithms and formulas, from published descriptions only:

- UPGMA: Sokal and Michener (1958), *Univ. Kansas Sci. Bull.* 38, 1409. Neighbor joining: Saitou and
  Nei (1987), *Mol. Biol. Evol.* 4, 406, with the Studier and Keppler (1988) form of the criterion.
  The two five-taxon examples in the specs are the small textbook ones, **typed from memory**; their
  expected trees were then confirmed by hand arithmetic (UPGMA heights, and NJ reproducing every
  entry of the additive matrix), not compared with another program's output.
- Distances: Jukes and Cantor (1969); Kimura (1980) two-parameter; the Poisson correction; Kimura
  (1983) protein `−ln(1 − p − 0.2p²)`. Reference values in the specs are closed forms evaluated by
  hand.
- Parsimony: Fitch (1971), Hartigan (1973) for polytomies, Sankoff (1975); stepwise addition and
  nearest-neighbor interchange as described in Felsenstein (2004), *Inferring Phylogenies*.
- Consensus: strict and majority-rule (Margush and McMorris 1981), greedy (extended majority), and
  Adam (Adams 1972). Bootstrap: Felsenstein (1985), *Evolution* 39, 783.
- Formats: PhyloXML (Han and Zmasek 2009, *BMC Bioinformatics* 10, 356), NeXML (Vos et al. 2012,
  *Syst. Biol.* 61, 675), CDAO (Prosdocimi et al. 2009). **Element, attribute, class, and property
  names were written from memory of these specifications and were not checked against the schemas or
  the CDAO ontology file**; no schema was fetched and no file from another tool was read. The
  `cdao:has_Support_Value` property used for NeXML support is likewise from memory.

## Biological assemblies, DSSP, and crystallography (issue #50)

`src/bio/structure/{symmetry,crystal,assembly,dssp}.cr` and the specs
`spec/bio/structure/{symmetry,cell,assembly,crystal,spacegroup_table,dssp}_spec.cr` are
independently written. **No upstream source or test was imported, read, or translated, and none of
BioJava was copied, translated, or consulted.** No row is added to the "Imported files" manifest
because no upstream *test* data is imported; the data below are public-domain or openly licensed
**reference outputs and inputs** fetched from the wwPDB and the DSSP databank, kept unchanged, each
pinned by SHA-256 here and re-verified by `crystal_spec.cr`.

Licenses of the fixture data:

- Files from `files.rcsb.org` (structures, assemblies, header excerpts): the PDB archive's data are
  under the CC0 1.0 Universal Public Domain Dedication (wwPDB usage policy,
  <https://www.wwpdb.org/about/usage-policies>, read 2026-11-21). The original authors are credited
  by the entry IDs above.
- DSSP files from the DSSP databank (<https://pdb-redo.eu/dssp>): its usage policy
  (<https://pdb-redo.eu/dssp/license>, read 2026-11-21) says the databank files "are free of all
  copyright restrictions", may be "redistributed in original form without restriction", and asks
  that users "attribute DSSP, the Protein Data Bank and the original authors". The files are the
  output of `mkdssp` 4.6.1 (BSD-2-Clause, NKI/AVL; <https://github.com/PDB-REDO/dssp>), by
  Hekkelman, Salmoral, Perrakis, and Joosten (2025), *Protein Science* 34, e70208. They are
  redistributed here unchanged and used only as expected values; no `mkdssp` source was read.
- No upstream commit is pinned because these are archive downloads, not repository files: the
  checksums pin the bytes, and RCSB may revise the live files.

Algorithms and data, from published descriptions:

- Secondary structure: Kabsch and Sander (1983), *Biopolymers* 22, 2577. Everything that goes
  beyond the 1983 text was **fitted to the five reference outputs above, not read from DSSP's
  source**: the rule that a 3-10 or pi run is marked only where all its residues are still loops;
  `T` for the interior of any turn even where the same stride's flag was overwritten; ladders
  numbered sheet by sheet; one partner slot per strand of a ladder; the polyproline-II mark of DSSP 4
  (three consecutive residues within 29° of φ = −75°, ψ = 145°) and its column 18; lowercase letters
  for disulfide-bonded cysteines; and all alternate locations counting as atoms in the accessible
  surface. See the module docs of `Bio::Structure::DSSP`.
- DSSP atom radii for accessibility (N 1.65, Cα 1.87, C 1.76, O 1.40, others 1.80 Å) and the 200-point
  count: **typed from memory**; the accessibilities reproduce the references to within a few Å²,
  which is the only check.
- Space groups: Hall and Hermann–Mauguin conventions as in *International Tables for
  Crystallography* vol. A. The 71 generator sets in `SpaceGroup` were typed from memory and then
  **corrected against the `REMARK 290` operator lists of 69 real entries (one per group)**; five
  groups (Nos. 98, 152, 154, 212, 213) differed in origin and were changed to the wwPDB's. Groups
  No. 12 (`C 1 2/m 1`) and No. 62 (`P n m a`) have **no entry among the roughly 81,000 X-ray entries of 150 to 3,000
  atoms that this check examined** and are verified only for closure, order, and chirality.
- Cell metrics: the PDB convention (`a` along x, `b` in the xy plane), as in the existing `Cell`;
  reciprocal cell and metric tensor from the standard formulas.
- Assemblies: the `REMARK 350` `BIOMT` convention and the `_pdbx_struct_assembly_gen` operator
  expressions of the PDBx/mmCIF dictionary, written from memory of the dictionary text; **the
  `(a)(b)` product order (first factor applied last) is verified only on the files above, none of
  which has a product expression**.

| Source | Content | Destination | SHA-256 |
| --- | --- | --- | --- |
| [1UBQ](https://doi.org/10.2210/pdb1UBQ/pdb) mmCIF from `https://files.rcsb.org/download/1UBQ.cif` (2026-11-21) | Ubiquitin, X-ray 1.8 Å, P 21 21 21 | `spec/fixtures/structure/crystal/1UBQ.cif` | `056f98710cb2b36f633c45e41902a02eb446e82871da21ff2dd44f74a56ca0f6` |
| [1PGA](https://doi.org/10.2210/pdb1PGA/pdb) mmCIF from `https://files.rcsb.org/download/1PGA.cif` (2026-11-21) | Protein G B1 domain, X-ray 2.07 Å, P 21 21 21 | `spec/fixtures/structure/crystal/1PGA.cif` | `e8d9e171a9ca2b7e66b10568bf6d0122da8450e57ad632a7b4c13c6a71f7edf2` |
| [3SSI](https://doi.org/10.2210/pdb3SSI/pdb) mmCIF from `https://files.rcsb.org/download/3SSI.cif` (2026-11-21) | Streptomyces subtilisin inhibitor dimer, X-ray, P 31 2 1 (hexagonal cell), two-fold dimer | `spec/fixtures/structure/crystal/3SSI.cif` | `fa326cebf4bdd22a25ca2d9140847ec7c75a9e708780f69b97a9066325f5dd3b` |
| [1AIE](https://doi.org/10.2210/pdb1AIE/pdb) mmCIF from `https://files.rcsb.org/download/1AIE.cif` (2026-11-21) | p53 tetramerization domain, X-ray, P 4 2 2, tetramer from crystal symmetry with alternate locations | `spec/fixtures/structure/crystal/1AIE.cif` | `dc60563f0b162753ff6bf5f6cae7cc21b819f867058cff363197c11d37c64800` |
| [1AIE](https://doi.org/10.2210/pdb1AIE/pdb) PDB from `https://files.rcsb.org/download/1AIE.pdb` (2026-11-21) | Same entry in PDB format: `REMARK 350` with four `BIOMT` operators, `CRYST1` | `spec/fixtures/structure/crystal/1AIE.pdb` | `1730b7364b107ad75e14e03d9b1d30df1d30a4e2f2dedf4b832109c69549c056` |
| 1AIE assembly 1 from `https://files.rcsb.org/download/1AIE.pdb1` (2026-11-21) | RCSB's own generated tetramer coordinates, PDB format (independent assembly output) | `spec/fixtures/structure/crystal/1AIE-assembly1.pdb` | `7b0579b7728b407def345a51c206dd590254a94716c0b2edf6d46460f99c3de1` |
| 1AIE assembly 1 from `https://files.rcsb.org/download/1AIE-assembly1.cif` (2026-11-21) | RCSB's own generated tetramer coordinates, mmCIF (independent assembly output) | `spec/fixtures/structure/crystal/1AIE-assembly1.cif` | `79770d45ad02961839d3b7c49f930052f48b36319dc2c8a05c3b94dba706fcf3` |
| 3SSI assembly 1 from `https://files.rcsb.org/download/3SSI-assembly1.cif` (2026-11-21) | RCSB's own generated dimer coordinates, mmCIF (independent assembly output) | `spec/fixtures/structure/crystal/3SSI-assembly1.cif` | `709f5420c2a5ece6018035f9fbaedbf042baa93d58d9f9829909922e5feff64a` |
| DSSP databank `https://pdb-redo.eu/dssp/db/1crn/legacy` (2026-11-21) | Output of mkdssp 4.6.1 (file dated 2026-04-21) for 1CRN, classic format (independent secondary-structure output) | `spec/fixtures/structure/crystal/1crn.dssp` | `139263369f4ce7cae5f7621b446cd14feb9a533d1655eab955da46c9941dca01` |
| DSSP databank `https://pdb-redo.eu/dssp/db/1ubq/legacy` (2026-11-21) | Output of mkdssp 4.6.1 (file dated 2026-04-21) for 1UBQ, classic format (independent secondary-structure output) | `spec/fixtures/structure/crystal/1ubq.dssp` | `56e349f5b0390ddb4f20bc7a48a71944c1138c8478919bc66990fdabd6fae525` |
| DSSP databank `https://pdb-redo.eu/dssp/db/1pga/legacy` (2026-11-21) | Output of mkdssp 4.6.1 (file dated 2026-04-21) for 1PGA, classic format (independent secondary-structure output) | `spec/fixtures/structure/crystal/1pga.dssp` | `5df1c0ba15a5a858b95377c8eb93e96624eb2c32f1521e246cea68d7ac7fe7e1` |
| DSSP databank `https://pdb-redo.eu/dssp/db/3ssi/legacy` (2026-11-21) | Output of mkdssp 4.6.1 (file dated 2026-04-21) for 3SSI, classic format (independent secondary-structure output) | `spec/fixtures/structure/crystal/3ssi.dssp` | `658acee8d423d2286f257f45c8d3eda8dec83e3d9683a03d271c5cabd1648a3f` |
| DSSP databank `https://pdb-redo.eu/dssp/db/1aie/legacy` (2026-11-21) | Output of mkdssp 4.6.1 (file dated 2026-04-21) for 1AIE, classic format (independent secondary-structure output) | `spec/fixtures/structure/crystal/1aie.dssp` | `37b007ef0f53ac23d9b95177e1cc1ca2a643ccc97667348dd5a38317d38ca651` |
| [2ONA](https://doi.org/10.2210/pdb2ONA/pdb) header `https://files.rcsb.org/header/2ONA.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 1 | `spec/fixtures/structure/crystal/symops/001-2ONA.txt` | `d4a2f91018b5c9fbc29cfbcf7e5b9de9f1140edb0d0c8a0dfa01cef0e9152e8c` |
| [6NIV](https://doi.org/10.2210/pdb6NIV/pdb) header `https://files.rcsb.org/header/6NIV.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 2 | `spec/fixtures/structure/crystal/symops/002-6NIV.txt` | `a164ef00595ee7c91f06418a789dcb33c4a6b3e4b1f56b6b84fe77459c336f26` |
| [1D14](https://doi.org/10.2210/pdb1D14/pdb) header `https://files.rcsb.org/header/1D14.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 3 | `spec/fixtures/structure/crystal/symops/003-1D14.txt` | `7478d380648f4071f7ab24e3d6826c9e4eef9aea190d363ab770d229bb7b4682` |
| [1XY1](https://doi.org/10.2210/pdb1XY1/pdb) header `https://files.rcsb.org/header/1XY1.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 4 | `spec/fixtures/structure/crystal/symops/004-1XY1.txt` | `bd7e419bba2e88912fe3663146f3f47021fc70eb3878851ed15169f46a127433` |
| [10GZ](https://doi.org/10.2210/pdb10GZ/pdb) header `https://files.rcsb.org/header/10GZ.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 5 | `spec/fixtures/structure/crystal/symops/005-10GZ.txt` | `7fa381441e626524ba32b9c62e6efd8af45410c0a9d7f25da0e1ba07e07c5a7f` |
| [4LFS](https://doi.org/10.2210/pdb4LFS/pdb) header `https://files.rcsb.org/header/4LFS.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 14 | `spec/fixtures/structure/crystal/symops/014-4LFS.txt` | `f6eea2b8d0adac3250b1c0e61aed94c57364280ff3da685eef4d44eca7b3b86e` |
| [7QDJ](https://doi.org/10.2210/pdb7QDJ/pdb) header `https://files.rcsb.org/header/7QDJ.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 15 | `spec/fixtures/structure/crystal/symops/015-7QDJ.txt` | `017ce5ff63a855fa8bfe146e23b27a2b8b645770bbe95c55c689721029ca04df` |
| [1JMT](https://doi.org/10.2210/pdb1JMT/pdb) header `https://files.rcsb.org/header/1JMT.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 16 | `spec/fixtures/structure/crystal/symops/016-1JMT.txt` | `66f7506fc41ee2246b02d2fe6e3270820c51e5d95a5ec7e5623dff0fd780dbcd` |
| [6JJI](https://doi.org/10.2210/pdb6JJI/pdb) header `https://files.rcsb.org/header/6JJI.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 17 | `spec/fixtures/structure/crystal/symops/017-6JJI.txt` | `e2a11420b729bcc718659aeed329ebb97b892ac227ff00735be729852e3fb5cb` |
| [1OB4](https://doi.org/10.2210/pdb1OB4/pdb) header `https://files.rcsb.org/header/1OB4.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 18 | `spec/fixtures/structure/crystal/symops/018-1OB4.txt` | `cecd07038c79b225e884b96d1c14001c84e301387dd6a02eb3bda2f5a4d65fc3` |
| [8CUF](https://doi.org/10.2210/pdb8CUF/pdb) header `https://files.rcsb.org/header/8CUF.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 19 | `spec/fixtures/structure/crystal/symops/019-8CUF.txt` | `bf9b8f2e507f12730696725c57e9028073b57efa7f66d15c3cb203232a04763c` |
| [3HGA](https://doi.org/10.2210/pdb3HGA/pdb) header `https://files.rcsb.org/header/3HGA.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 20 | `spec/fixtures/structure/crystal/symops/020-3HGA.txt` | `0df4944f7f3f1f7a208bcfbfcf022c811ead40f4fbbd6a3f268cbfbf51ffe588` |
| [3T86](https://doi.org/10.2210/pdb3T86/pdb) header `https://files.rcsb.org/header/3T86.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 21 | `spec/fixtures/structure/crystal/symops/021-3T86.txt` | `81ded319cf80e2a3b24b954037bc4f1f6d5a44e29bc116805db80493d44b5bc1` |
| [1VTG](https://doi.org/10.2210/pdb1VTG/pdb) header `https://files.rcsb.org/header/1VTG.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 22 | `spec/fixtures/structure/crystal/symops/022-1VTG.txt` | `5e3fb7bdd2a737bfbf4e179f74ea499ff59e224418cbf5df7d656a2bf62d244c` |
| [4OZ7](https://doi.org/10.2210/pdb4OZ7/pdb) header `https://files.rcsb.org/header/4OZ7.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 23 | `spec/fixtures/structure/crystal/symops/023-4OZ7.txt` | `5e84cffae010336783b8bbb99eb7b0cee87315207ee961a46e347369e15cdf50` |
| [1POS](https://doi.org/10.2210/pdb1POS/pdb) header `https://files.rcsb.org/header/1POS.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 24 | `spec/fixtures/structure/crystal/symops/024-1POS.txt` | `7bdee26719ccad8d1680b34af2efb35ee7ef0a7510675a59f6794052f964af7d` |
| [4TTL](https://doi.org/10.2210/pdb4TTL/pdb) header `https://files.rcsb.org/header/4TTL.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 61 | `spec/fixtures/structure/crystal/symops/061-4TTL.txt` | `38afdd6a9970e723e3cbd204c5606299323c3cbd2e5535eb4e529fb0d7732756` |
| [4U92](https://doi.org/10.2210/pdb4U92/pdb) header `https://files.rcsb.org/header/4U92.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 75 | `spec/fixtures/structure/crystal/symops/075-4U92.txt` | `b642799e477f5ddc9681e196e4fff71048ad074f6a85b537dca88c14a9b87da3` |
| [7KND](https://doi.org/10.2210/pdb7KND/pdb) header `https://files.rcsb.org/header/7KND.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 76 | `spec/fixtures/structure/crystal/symops/076-7KND.txt` | `fa57cd92e1176afa1e05a913c3377950c1b440f44f5180c79e0cbc029ece6873` |
| [8D05](https://doi.org/10.2210/pdb8D05/pdb) header `https://files.rcsb.org/header/8D05.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 77 | `spec/fixtures/structure/crystal/symops/077-8D05.txt` | `cdb55e2b22f610a47f9797c1e5818c4afcbea869e447a97586b55dec0c1b4b96` |
| [9TB1](https://doi.org/10.2210/pdb9TB1/pdb) header `https://files.rcsb.org/header/9TB1.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 78 | `spec/fixtures/structure/crystal/symops/078-9TB1.txt` | `513f5e722c0a927b054b089b2a990d27250b29af5f42e81d210ccef5ed0dcdf8` |
| [5UM1](https://doi.org/10.2210/pdb5UM1/pdb) header `https://files.rcsb.org/header/5UM1.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 79 | `spec/fixtures/structure/crystal/symops/079-5UM1.txt` | `48af374d6b9b0d23b7f63f2bcb58d58f2f070813f0e45afa60cc45fd171089d9` |
| [6PHP](https://doi.org/10.2210/pdb6PHP/pdb) header `https://files.rcsb.org/header/6PHP.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 80 | `spec/fixtures/structure/crystal/symops/080-6PHP.txt` | `9fda73795b9bcea448f1e96d76dbdf99125a68c1c836bbb6a7c74558ce58ded4` |
| [1HRB](https://doi.org/10.2210/pdb1HRB/pdb) header `https://files.rcsb.org/header/1HRB.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 89 | `spec/fixtures/structure/crystal/symops/089-1HRB.txt` | `95fa3afa38f3ccd8189afd6a2a1433a6a73206546ae3f989d0073ec0ea9dff44` |
| [2AG3](https://doi.org/10.2210/pdb2AG3/pdb) header `https://files.rcsb.org/header/2AG3.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 90 | `spec/fixtures/structure/crystal/symops/090-2AG3.txt` | `880297b567dd7141a5792eb8185a6314023f1a03dd3292394106ea2aa6a5dbbb` |
| [305D](https://doi.org/10.2210/pdb305D/pdb) header `https://files.rcsb.org/header/305D.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 91 | `spec/fixtures/structure/crystal/symops/091-305D.txt` | `4e5e51b198c41efc1320bae1cef0f31816c3f28ff6ad049b8953dfcc9502543d` |
| [1DA0](https://doi.org/10.2210/pdb1DA0/pdb) header `https://files.rcsb.org/header/1DA0.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 92 | `spec/fixtures/structure/crystal/symops/092-1DA0.txt` | `07dae94463bd83ffb86ad91b99ae55a15f75279ba8077c9b4ed444d3f34367d0` |
| [2DPQ](https://doi.org/10.2210/pdb2DPQ/pdb) header `https://files.rcsb.org/header/2DPQ.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 93 | `spec/fixtures/structure/crystal/symops/093-2DPQ.txt` | `a587e83da2c6ac61cfecfd7e9096487ee87d1cf3b2840597c93a73f1ab3ebbf7` |
| [6QIV](https://doi.org/10.2210/pdb6QIV/pdb) header `https://files.rcsb.org/header/6QIV.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 94 | `spec/fixtures/structure/crystal/symops/094-6QIV.txt` | `68b0f954ffc1552f4b87321d3e492b416fd594b55e068240a5bcf85e768f7fba` |
| [4XW1](https://doi.org/10.2210/pdb4XW1/pdb) header `https://files.rcsb.org/header/4XW1.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 95 | `spec/fixtures/structure/crystal/symops/095-4XW1.txt` | `a36f655336013910217ca70d0d6ebd37fcdd0e26bea399aa6a09a5b712ac2eac` |
| [8VW8](https://doi.org/10.2210/pdb8VW8/pdb) header `https://files.rcsb.org/header/8VW8.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 96 | `spec/fixtures/structure/crystal/symops/096-8VW8.txt` | `025c354c45cd7c47f5d5f61b65bbb2e8ce07f51091a61f715eea9d96317b4a38` |
| [1MDG](https://doi.org/10.2210/pdb1MDG/pdb) header `https://files.rcsb.org/header/1MDG.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 97 | `spec/fixtures/structure/crystal/symops/097-1MDG.txt` | `278f814b1ba6d468d2b5aa9a2d22aa6913bf04432499bf00c6a41f3a382f58ed` |
| [2XC6](https://doi.org/10.2210/pdb2XC6/pdb) header `https://files.rcsb.org/header/2XC6.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 98 | `spec/fixtures/structure/crystal/symops/098-2XC6.txt` | `d2e96598965693d7129691027a06e072d6e6084cfed3f7d52093e3405d4a37b9` |
| [3TQ2](https://doi.org/10.2210/pdb3TQ2/pdb) header `https://files.rcsb.org/header/3TQ2.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 143 | `spec/fixtures/structure/crystal/symops/143-3TQ2.txt` | `0ad3ecf80300894820fbb71d4c3f09a73e2bd70814eb34ede6f446426c1209b7` |
| [1RDH](https://doi.org/10.2210/pdb1RDH/pdb) header `https://files.rcsb.org/header/1RDH.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 144 | `spec/fixtures/structure/crystal/symops/144-1RDH.txt` | `73eab342c179804c0aad975fce74ba31bc7443b0415a9aec242a214373c2a780` |
| [3ULN](https://doi.org/10.2210/pdb3ULN/pdb) header `https://files.rcsb.org/header/3ULN.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 145 | `spec/fixtures/structure/crystal/symops/145-3ULN.txt` | `7ac7cebe7fd63dca03e15465024e59a36833fe1864c0d3b90b5da7c3c4d88d22` |
| [6OLO](https://doi.org/10.2210/pdb6OLO/pdb) header `https://files.rcsb.org/header/6OLO.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 146 | `spec/fixtures/structure/crystal/symops/146-6OLO.txt` | `50ae32f32d67be87e1e2e6472293f7659f2cf178f598f1a93274d19e67627e33` |
| [6CNU](https://doi.org/10.2210/pdb6CNU/pdb) header `https://files.rcsb.org/header/6CNU.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 149 | `spec/fixtures/structure/crystal/symops/149-6CNU.txt` | `8f6f17a855c110db8b9b2070aa7cbb4582cb028bcbac37dda2fc2f9377a4a7ec` |
| [3V86](https://doi.org/10.2210/pdb3V86/pdb) header `https://files.rcsb.org/header/3V86.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 150 | `spec/fixtures/structure/crystal/symops/150-3V86.txt` | `1cd88f15d5cd7cdff166fe18e84383b1d271038e74e865573da7c30f3b7793ce` |
| [4BY8](https://doi.org/10.2210/pdb4BY8/pdb) header `https://files.rcsb.org/header/4BY8.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 151 | `spec/fixtures/structure/crystal/symops/151-4BY8.txt` | `3f696c45ec3b6a10011063f4bd625a31de0949590cdfefaadd253f71b3107737` |
| [1D3L](https://doi.org/10.2210/pdb1D3L/pdb) header `https://files.rcsb.org/header/1D3L.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 152 | `spec/fixtures/structure/crystal/symops/152-1D3L.txt` | `0f2e6abd25d207bbcf38e413e0299284d97d52fc92deaa2e3bfa80adae23b52a` |
| [481D](https://doi.org/10.2210/pdb481D/pdb) header `https://files.rcsb.org/header/481D.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 153 | `spec/fixtures/structure/crystal/symops/153-481D.txt` | `6d194893c5dcf0662110add02eb097a54e059d4b5bf69f9efb80a520e075f0b9` |
| [210D](https://doi.org/10.2210/pdb210D/pdb) header `https://files.rcsb.org/header/210D.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 154 | `spec/fixtures/structure/crystal/symops/154-210D.txt` | `9263cef8f8a9ae8b7d1f2996764754fe39e15e0827beed66bcbb1e00c25fc719` |
| [1KYC](https://doi.org/10.2210/pdb1KYC/pdb) header `https://files.rcsb.org/header/1KYC.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 155 | `spec/fixtures/structure/crystal/symops/155-1KYC.txt` | `d56bf800aa7f55e4e1bffe4356b64be6371bc356d93008e267a4ef516143f5b8` |
| [9SOM](https://doi.org/10.2210/pdb9SOM/pdb) header `https://files.rcsb.org/header/9SOM.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 168 | `spec/fixtures/structure/crystal/symops/168-9SOM.txt` | `8b3e33f3e7f5e12fcc083a72ff4a5068d294e9978814ce3419cb6d6405e1e571` |
| [7Q5G](https://doi.org/10.2210/pdb7Q5G/pdb) header `https://files.rcsb.org/header/7Q5G.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 169 | `spec/fixtures/structure/crystal/symops/169-7Q5G.txt` | `4b2999108787fbef1b57158cf2d54106ab8392b5096339dc132f6584cc08b69a` |
| [1IFA](https://doi.org/10.2210/pdb1IFA/pdb) header `https://files.rcsb.org/header/1IFA.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 170 | `spec/fixtures/structure/crystal/symops/170-1IFA.txt` | `ee4ac5a3f9347904ef2ab97024098456de1c54cf7491f71b2fa30c7e174a7f22` |
| [8DPY](https://doi.org/10.2210/pdb8DPY/pdb) header `https://files.rcsb.org/header/8DPY.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 171 | `spec/fixtures/structure/crystal/symops/171-8DPY.txt` | `8f092b4ed6d690faf29dbb59555fcf918929a0e8c524eae8fe78f0d2b8128135` |
| [7ROL](https://doi.org/10.2210/pdb7ROL/pdb) header `https://files.rcsb.org/header/7ROL.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 172 | `spec/fixtures/structure/crystal/symops/172-7ROL.txt` | `805db1799e44338aa8dd4c3f09a6ece862a90257eb944b0899208df4aae3722a` |
| [1S9Z](https://doi.org/10.2210/pdb1S9Z/pdb) header `https://files.rcsb.org/header/1S9Z.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 173 | `spec/fixtures/structure/crystal/symops/173-1S9Z.txt` | `187a40478b57d9aeb0f6d7edcda2e130cb6d6f4dbbad835154106b3c702bfc68` |
| [7AG5](https://doi.org/10.2210/pdb7AG5/pdb) header `https://files.rcsb.org/header/7AG5.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 177 | `spec/fixtures/structure/crystal/symops/177-7AG5.txt` | `8ddf817d94e20f30662248ecb867ae4442494cbb681dddbf115970f345ed89f8` |
| [1RXA](https://doi.org/10.2210/pdb1RXA/pdb) header `https://files.rcsb.org/header/1RXA.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 178 | `spec/fixtures/structure/crystal/symops/178-1RXA.txt` | `4222f798de8109bfb8ca21bac0263e960fbf88fbc46cf48a51beb5fd098c09ad` |
| [386D](https://doi.org/10.2210/pdb386D/pdb) header `https://files.rcsb.org/header/386D.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 179 | `spec/fixtures/structure/crystal/symops/179-386D.txt` | `a420eabeadfcaafccbc72e2c6b68cada9be29b1526ff187de54e1abc7ec8bb20` |
| [251D](https://doi.org/10.2210/pdb251D/pdb) header `https://files.rcsb.org/header/251D.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 180 | `spec/fixtures/structure/crystal/symops/180-251D.txt` | `9bdbf5bfcddab617ad960fef3a1e65ea161c3f6055a0a9778889baa0770c24bb` |
| [7YVX](https://doi.org/10.2210/pdb7YVX/pdb) header `https://files.rcsb.org/header/7YVX.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 181 | `spec/fixtures/structure/crystal/symops/181-7YVX.txt` | `e8014ec2de3c36827bc3aad9b0b413118ae5425081ff1f47169216252abb84a1` |
| [9HVN](https://doi.org/10.2210/pdb9HVN/pdb) header `https://files.rcsb.org/header/9HVN.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 182 | `spec/fixtures/structure/crystal/symops/182-9HVN.txt` | `f4a82d6341b79bbb2034f0671b9bfe5388766f9a2d0b427277688ad9d7db9eb0` |
| [3T4G](https://doi.org/10.2210/pdb3T4G/pdb) header `https://files.rcsb.org/header/3T4G.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 195 | `spec/fixtures/structure/crystal/symops/195-3T4G.txt` | `906cb30c7d23ee898249f0893f472fe441d58823bc5a3457fbf679406b4b2e40` |
| [1VCR](https://doi.org/10.2210/pdb1VCR/pdb) header `https://files.rcsb.org/header/1VCR.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 196 | `spec/fixtures/structure/crystal/symops/196-1VCR.txt` | `49c6e8208d9e8a9cfcc6b6c97a1aad90b6ada5293f98cfb0912d8da881a2fe96` |
| [1S9B](https://doi.org/10.2210/pdb1S9B/pdb) header `https://files.rcsb.org/header/1S9B.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 197 | `spec/fixtures/structure/crystal/symops/197-1S9B.txt` | `5556610fbced5557f1dc967a3fe3f4fd3dec375a5e499af5954a7f91a8eef523` |
| [1KGA](https://doi.org/10.2210/pdb1KGA/pdb) header `https://files.rcsb.org/header/1KGA.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 198 | `spec/fixtures/structure/crystal/symops/198-1KGA.txt` | `ce2ecc6d6662e7a634c095d83d579d9175f9bcb458e3542f3b61f930b22b0230` |
| [3SGN](https://doi.org/10.2210/pdb3SGN/pdb) header `https://files.rcsb.org/header/3SGN.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 199 | `spec/fixtures/structure/crystal/symops/199-3SGN.txt` | `695efb06832fd9c04176190a96b640b4485d89f371f2ebfee8e72bf465b77c9d` |
| [5JYQ](https://doi.org/10.2210/pdb5JYQ/pdb) header `https://files.rcsb.org/header/5JYQ.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 207 | `spec/fixtures/structure/crystal/symops/207-5JYQ.txt` | `8f715497a6ff3138ff88a92996a0eddb90df740d179a849f2fec6561b0ecb4ac` |
| [4HP9](https://doi.org/10.2210/pdb4HP9/pdb) header `https://files.rcsb.org/header/4HP9.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 208 | `spec/fixtures/structure/crystal/symops/208-4HP9.txt` | `e5abea0b71203b1d4614878076897363e554e7fa6d4cebd3a3b04564b0f8488b` |
| [6VU4](https://doi.org/10.2210/pdb6VU4/pdb) header `https://files.rcsb.org/header/6VU4.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 209 | `spec/fixtures/structure/crystal/symops/209-6VU4.txt` | `6e64f885def6b7f074d2999a7857b8831befabf35ebe7631f5a0fe1a1cd3671c` |
| [2CIF](https://doi.org/10.2210/pdb2CIF/pdb) header `https://files.rcsb.org/header/2CIF.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 210 | `spec/fixtures/structure/crystal/symops/210-2CIF.txt` | `4e7170f22c2dc286ac201035dd2a74b6577b0c797b377be7736d00c979bcbe97` |
| [5E4X](https://doi.org/10.2210/pdb5E4X/pdb) header `https://files.rcsb.org/header/5E4X.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 211 | `spec/fixtures/structure/crystal/symops/211-5E4X.txt` | `724c14624540afde6b5bbc74533a77672150906f23ee00c527cc5d5ec726010c` |
| [5EFM](https://doi.org/10.2210/pdb5EFM/pdb) header `https://files.rcsb.org/header/5EFM.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 212 | `spec/fixtures/structure/crystal/symops/212-5EFM.txt` | `ebedd715ca94f11c6643461841b0e4664300ac0005230baed1b1deedd723b88e` |
| [9HPP](https://doi.org/10.2210/pdb9HPP/pdb) header `https://files.rcsb.org/header/9HPP.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 213 | `spec/fixtures/structure/crystal/symops/213-9HPP.txt` | `f6a33cf66c84e521c66b3794fa1641ebac0ad2c1965f8feb1ff5b594b4669ce7` |
| [9U9M](https://doi.org/10.2210/pdb9U9M/pdb) header `https://files.rcsb.org/header/9U9M.pdb` (2026-11-21) | Excerpt: the `CRYST1` and `REMARK 290   SMTRY` lines only, unchanged; space group No. 214 | `spec/fixtures/structure/crystal/symops/214-9U9M.txt` | `3313e8c3932b5bf30c706364de87bc8c37c788e6be93115d667fc72d95b6867c` |


## Structure contacts, chemistry, mappings, and density maps (issue #51)

`src/bio/structure/{contacts,chemistry,ccd,seqres,sifts,base_pair,density,archive_metadata,pdb_mirror,remote_services}.cr`
and the specs `spec/bio/structure/{contacts,chemistry,ccd,seqres,sifts,base_pair,density,archive,remote_services}_spec.cr`
are independently written. **No upstream source or test was imported, read, or translated, and none
of BioJava was copied, translated, or consulted.** No row is added to the "Imported files" manifest.
The fixtures in `spec/fixtures/structure/chemistry/` are data files downloaded from public services
on 2026-11-21 and kept unchanged (the two excerpts are `head` of the original); each is pinned by
SHA-256 below. No upstream commit is pinned because these are service downloads, not repository
files: the checksums pin the bytes, and the services may revise their live data.

Licenses, **and what was not verified**:

- wwPDB files (`1BNA.cif`, `obsolete-excerpt.dat`, the Chemical Component Dictionary files): the
  wwPDB usage policy (<https://www.wwpdb.org/about/usage-policies>, read 2026-11-21 for the
  structure files in issue #50) puts the archive's data under CC0 1.0. **That reading covered the
  structure archive; it was not repeated for the Chemical Component Dictionary download or
  `obsolete.dat`, which are served by the same organisation and assumed to be under the same
  terms.** Confirm before a release.
- PDBe files (`1ubq-uniprot.json`, `1ubq-summary.json`, `1ubq.ccp4`) and the SIFTS excerpt
  (`pdb_chain_uniprot-excerpt.tsv`): EMBL-EBI services. **Their terms of use were not read for this
  work**; the content is derived from the public archive (the map is calculated by PDBe from the
  entry's structure factors, and its header says it was written by GEMMI). Confirm the terms
  (EMBL-EBI's terms of use, and SIFTS's own statement) before a release; remove the files if rights
  are unclear.
- EMDB metadata (`emd-2500.json`): an EMBL-EBI/EMDB service. **EMDB's terms were not read for this
  work.** Only the metadata of one entry is stored; the 2.7 MB map is not stored and is read only
  by the example tagged `network`.

Algorithms and data, from published descriptions or memory:

- Covalent radii: the single-bond radii of Cordero et al., *Dalton Trans.* 2008, 2832, **typed from
  memory** (low-spin values for the transition metals). Used for bond perception; the check is that
  all 533 intra-residue heavy-atom bonds of the 76 residues of 1UBQ equal the dictionary's.
- Side-chain and terminal pKa values (`Chemistry::PKA`): a conventional textbook set **typed from
  memory**, not computed for any environment. The spec also runs the calculation with a second set
  (ExPASy-style) recalled from memory and compares the pI of ubiquitin with the value ExPASy gives
  (6.56), also from memory.
- Monatomic ion charges (`ION_CHARGES`) and the saccharide names (`SUGAR_NAMES`): common
  oxidation states and residue names, **typed from memory**; incomplete.
- Mapping to UniProt: the PDBe API document layout and the `pdb_chain_uniprot` columns as read in the
  two recorded responses above.
- CCP4/MRC2014 header layout: the word offsets are those of the map format as I recall it; each is
  checked on a real file (the PDBe map, whose values were also read with Python's `struct`) and on
  an EMDB map by the `network` example, whose statistics are compared with the ones EMDB reports.
- Base-pair frames and parameters: the *definition* follows Olson et al., *J. Mol. Biol.* 313, 229
  (2001) in outline (mid-frame, flipped second base, six parameters) but the frames come from ring
  atoms, not a fit to standard bases, and the rotations are the rotation vector. See the module
  docs of `Bio::Structure::BasePairs` for the consequences. **No other program's output was
  available to compare; the twist of 1BNA was checked against an independent estimate from C1′–C1′
  vectors, and signs of buckle, opening, shear, and stagger are unverified.**
- Chain-pair and interface buried area: standard Shrake–Rupley burial (`SASA`); the analytic check
  is the spherical-cap area of two overlapping spheres.
- Mirror layout: the `data/structures/{divided,all}/{mmCIF,pdb,XML}` tree of the wwPDB FTP area as
  seen from the URLs in the table (1UBQ's mmCIF was downloaded from it); the `XML` and `pdb`
  directory names were **not** each fetched, and the `obsolete.dat` format was read from the file below.

| Source | Content | Destination | SHA-256 |
| --- | --- | --- | --- |
| [1BNA](https://doi.org/10.2210/pdb1BNA/pdb) mmCIF from `https://files.rcsb.org/download/1BNA.cif` (2026-11-21) | Dickerson dodecamer, B-DNA, X-ray | `spec/fixtures/structure/chemistry/1BNA.cif` | `76d550f32963de46f4f3c63caacb530f91a24f333fbc4312766d240b14e8cf30` |
| CCD ATP from `https://files.rcsb.org/ligands/download/ATP.cif` (2026-11-21) | Chemical Component Dictionary entry, one component | `spec/fixtures/structure/chemistry/ATP.cif` | `06d876e9fe28b6981725288cd03943818ef6faf4839782c2a0a8929d65c85336` |
| CCD, the 20 amino acids and HOH, each from `https://files.rcsb.org/ligands/download/<ID>.cif` (2026-11-21), concatenated in the order ALA ARG ASN ASP CYS GLN GLU GLY HIS HOH ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL | 21 data blocks | `spec/fixtures/structure/chemistry/amino-acids-and-water.cif` | `6f7941c7569c1545ec93b78027fb7529b29e74079a65265e646ef7b4cc63805f` |
| PDBe `https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/1ubq` (2026-11-21) | SIFTS UniProt mapping of 1UBQ | `spec/fixtures/structure/chemistry/1ubq-uniprot.json` | `e28ef30233009ce2357f4c95b952d83bd7be9c968319558535867d20e3b51b8f` |
| PDBe `https://www.ebi.ac.uk/pdbe/api/pdb/entry/summary/1ubq` (2026-11-21) | Entry summary of 1UBQ | `spec/fixtures/structure/chemistry/1ubq-summary.json` | `d19cc78542799db85f1e7acefe91d341bc74115505d9b22ae87e701ad623a691` |
| PDBe `https://www.ebi.ac.uk/pdbe/entry-files/1ubq.ccp4` (2026-11-21) | CCP4 map of 1UBQ, 60 × 48 × 36 floats, four symmetry records, written by GEMMI | `spec/fixtures/structure/chemistry/1ubq.ccp4` | `ffa129de6ba72a0980b7724abfec132ee952334c92e1b57023876e38f24c4153` |
| EMDB `https://www.ebi.ac.uk/emdb/api/entry/EMD-2500` (2026-11-21) | Metadata of EMD-2500 (JSON) | `spec/fixtures/structure/chemistry/emd-2500.json` | `acd287978a9e47a3bdba0b881c7ffc7a46358fedfb2502ad4929c427fd6e7539` |
| wwPDB `https://files.wwpdb.org/pub/pdb/data/status/obsolete.dat` (2026-11-21) | First 12 lines, and line 94 (a lower-case successor ID) | `spec/fixtures/structure/chemistry/obsolete-excerpt.dat` | `229e7c1c28e35cd3b3f3bbc50e6b8b853749fdfa34c5c647b36b2ea1ef8a21ba` |
| SIFTS `https://ftp.ebi.ac.uk/pub/databases/msd/sifts/flatfiles/tsv/pdb_chain_uniprot.tsv.gz` (2026-11-21, release `2026/11/15`) | First 8 lines of the table | `spec/fixtures/structure/chemistry/pdb_chain_uniprot-excerpt.tsv` | `3b8619e84caf6732ae5faa54e6f857c9b6e1435c39eaa783d55a70682fbafef9` |

Files that the specs use from earlier work (`spec/fixtures/structure/crystal/*.cif|pdb`) are listed
in the section for issue #50.

## Pairwise, multiple, and quaternary structure alignment (issue #52)

`src/bio/structure/{alignment,ce_align,fatcat,multiple_alignment,qs_align}.cr` and their specs under
`spec/bio/structure/` are independently written from the published algorithm descriptions:
Shindyalov & Bourne (*Protein Eng.* 11, 739–747, 1998) for CE, Bliven et al. (*Bioinformatics* 31,
1316–1318, 2015) for CE-CP, Ye & Godzik (*Bioinformatics* 19(Suppl 2), ii246–ii255, 2003; *Nucleic
Acids Res.* 32, W582–W585, 2004) for rigid and flexible FATCAT, Zhang & Skolnick (*Proteins* 57,
702–710, 2004) for TM-score, Bertoni et al. (*Sci. Rep.* 7, 10480, 2017) for QS-score, and the
published scalable quaternary alignment approach of Lafita et al. (2018). **No BioJava source, test,
or fixture was imported, read, or translated.** No row is added to the "Imported files" manifest.

The eight mmCIF benchmark files below were downloaded unchanged from the wwPDB archive via RCSB PDB
(`https://files.rcsb.org/download/<ID>.cif`) on 2026-11-28. Under the wwPDB
[usage policy](https://www.wwpdb.org/about/usage-policies), archive coordinate files are made
available under the [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) public domain
dedication; original structure citations remain in each mmCIF header. Independent external pairwise
alignment metrics (RMSD, aligned residue count, TM-score, sequence identity) were queried on
2026-11-28 from the public RCSB Structure Alignment API (`https://alignment.rcsb.org/api/v1/structures/submit`,
methods `ce`, `ce-cp`, `fatcat-rigid`, `fatcat-flexible`) for comparison only; no code or output
template was copied from BioJava.

| Source | Content | Destination | SHA-256 |
| --- | --- | --- | --- |
| [1NDD](https://doi.org/10.2210/pdb1NDD/pdb) mmCIF from `https://files.rcsb.org/download/1NDD.cif` (2026-11-28) | Human NEDD8 (ubiquitin homolog), X-ray | `spec/fixtures/structure/alignment/1NDD.cif` | `5f38790eb4b31af615b05862565f307043374c72e8b0b29d2962aeecccce0f41` |
| [1CLL](https://doi.org/10.2210/pdb1CLL/pdb) mmCIF from `https://files.rcsb.org/download/1CLL.cif` (2026-11-28) | Human calmodulin (extended conformation), X-ray | `spec/fixtures/structure/alignment/1CLL.cif` | `a8be375d00d2d5d47ffacae491f775167d1c0488ab8485cabd269410e596d3aa` |
| [1PRW](https://doi.org/10.2210/pdb1PRW/pdb) mmCIF from `https://files.rcsb.org/download/1PRW.cif` (2026-11-28) | Calmodulin (compact bent conformation), X-ray | `spec/fixtures/structure/alignment/1PRW.cif` | `5f963f7682dc5a5a942da0e6c85df1d6dc0f9e454799392b6a41b9155354881e` |
| [1RSY](https://doi.org/10.2210/pdb1RSY/pdb) mmCIF from `https://files.rcsb.org/download/1RSY.cif` (2026-11-28) | Synaptotagmin I C2A domain (Type I C2 topology), X-ray | `spec/fixtures/structure/alignment/1RSY.cif` | `496cbe4ac567c7729eaac7261480de8048028592da23b5f715ee15372490886a` |
| [1RLW](https://doi.org/10.2210/pdb1RLW/pdb) mmCIF from `https://files.rcsb.org/download/1RLW.cif` (2026-11-28) | cPLA2 C2 domain (Type II circularly permuted C2 topology), X-ray | `spec/fixtures/structure/alignment/1RLW.cif` | `54c4a52e2969fed187d22355ca13fa0af7b716bf5705b0768d90f081563aa2c4` |
| [1C26](https://doi.org/10.2210/pdb1C26/pdb) mmCIF from `https://files.rcsb.org/download/1C26.cif` (2026-11-28) | Human p53 tetramerization domain (biological assembly 1: homotetramer), X-ray | `spec/fixtures/structure/alignment/1C26.cif` | `40f0d0f0461fc015ccdfee48490030ab16a9eaea900b54387715a84c4b1c34dd` |
| [1HHO](https://doi.org/10.2210/pdb1HHO/pdb) mmCIF from `https://files.rcsb.org/download/1HHO.cif` (2026-11-28) | Human oxyhemoglobin (biological assembly 1: α2β2 heterotetramer), X-ray | `spec/fixtures/structure/alignment/1HHO.cif` | `4d7b3ff09044c5d0a55f7adbfcfac71b0e33cbedd6c63896ecac5d865a05c434` |
| [2HHB](https://doi.org/10.2210/pdb2HHB/pdb) mmCIF from `https://files.rcsb.org/download/2HHB.cif` (2026-11-28) | Human deoxyhemoglobin (biological assembly 1: α2β2 heterotetramer), X-ray | `spec/fixtures/structure/alignment/2HHB.cif` | `d41ec279c2fb8e9b53e6ab4c1e6ecca52e20346a3f3808a6d31d9e8307dd3810` |

Files that the alignment specs also use (`1UBQ.cif`, `1PGA.cif`, `1AIE-assembly1.cif`,
`3SSI-assembly1.cif`) are listed in the section for issue #50.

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
   spec/fixtures/fasta/* spec/fixtures/ncbi/* spec/fixtures/fastq/* spec/fixtures/genbank/* spec/fixtures/embl/* spec/fixtures/uniprot/*
   spec/fixtures/blast/bioruby/* spec/fixtures/paml/bioruby/* spec/fixtures/meme/bioruby/* spec/fixtures/litdb/*
   spec/fixtures/sanger_chromatogram/* spec/fixtures/pdb/* spec/fixtures/hmmer/bioruby/*
   spec/fixtures/clustalw/bioruby/* spec/fixtures/gcg/bioruby/* spec/fixtures/sim4/bioruby/*` for the current set). Add the upstream test case to
   the [coverage table](coverage.md) with `passed`, `adapted`,
   `unsupported`, or `deferred` and a reason. Add Crystal boundary specs as the
   relevant parser or writer is implemented. Keep network specs tagged
   `network` and excluded in the default offline run.
6. Before publishing a release, review all manifest rows, data origins,
   preserved notices, dependency licenses, and proposed distribution terms.
   Resolve ambiguous rights or remove the file before release.
