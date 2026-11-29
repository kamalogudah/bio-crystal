# Upstream test coverage

## Domains, stoichiometry, and symmetry (issue #53)

| Scope | Upstream inventory | Crystal coverage | Status | Reason |
| --- | --- | --- | --- | --- |
| PDP-style domain boundaries; CATH and ECOD identifiers, missing mappings; prediction versus source annotation | Upstream test files have not been inventoried or pinned. | [`domains_spec.cr`](../spec/bio/structure/domains_spec.cr) | partial | Classic, classified, and versioned CATH/ECOD identifiers, ECOD X/H/T/F levels, AlphaFold IDs, missing mappings, invalid ranges, and prediction/source distinction are covered. PDP is a documented geometric heuristic without validated benchmark comparison. |
| Stoichiometry inference and subunit clustering | Upstream test files have not been inventoried or pinned. | [`quaternary_symmetry_spec.cr`](../spec/bio/structure/quaternary_symmetry_spec.cr), plus existing [`qs_align_spec.cr`](../spec/bio/structure/qs_align_spec.cr) | covered | Synthetic homomer grouping, gapped identity, the 1AIE homotetramer (`4×A`), and the 2HHB α2β2 heterotetramer (`2×A 2×B`) are covered. Inference is still a sequence-similarity prediction, not a source annotation. |
| Cyclic/dihedral/helical quaternary symmetry and internal structural repeats | Upstream test files have not been inventoried or pinned. | [`quaternary_symmetry_spec.cr`](../spec/bio/structure/quaternary_symmetry_spec.cr) | covered | Synthetic C3, D2, ordered helix, asymmetric centroid arrangement, and translated repeat cases, plus reference 1AIE (`D2`), 3SSI (`C2`), 2HHB (`C2`), 1HHO (`C1`), and 1UBQ (`C1`) assemblies. Polyhedral (T/O/I) groups and external benchmark validation remain deferred. |

Applicable upstream test disposition: **deferred** pending a pinned, reviewed
upstream test inventory. No BioJava source, test, or fixture was used. These
algorithms return predictions; the API labels CATH/ECOD results as source
annotations and PDP/symmetry/repeat results as predictions. PDP and symmetry
outputs have not been benchmarked on an external validated reference set.

## SeqUtils calculations (issue #41)

| Scope | Upstream inventory | Crystal coverage | Status | Reason |
| --- | --- | --- | --- | --- |
| GC fraction, six-frame translation, checksums, molecular mass, Tm, ProtParam properties, pI, local complexity, CAI | BioRuby sequence/NA/AA tests cover translation and base sequence operations; ProtParam and CAI reference cases are checked against published ExPASy and Sharp–Li definitions. No upstream implementation or test source was imported. | [`spec/bio/seq_utils_spec.cr`](../spec/bio/seq_utils_spec.cr) | partial | Crystal specs cover every implemented calculation with checksum vectors, hand-computed CAI/composition cases, and edge checks. Instability index, estimated half-life, and divalent-ion Tm correction remain deferred because their reference data/models are not included. |

Applicable upstream test disposition:

| Upstream test / reference | Applicable cases | Status | Local evidence or reason |
| --- | --- | --- | --- |
| BioRuby `test/unit/bio/sequence/test_na.rb`; `test/unit/bio/test_sequence.rb` NA cases | NA molecular weight, GC content, translation frames | adapted | Existing [`na_spec.cr`](../spec/bio/sequence/na_spec.cr) covers base operations; new SeqUtils specs cover ambiguity GC and all six frames. |
| BioRuby `test/unit/bio/sequence/test_aa.rb`; `test/unit/bio/test_sequence.rb` AA cases | AA molecular weight and amino-acid calculations | adapted | Existing [`aa_spec.cr`](../spec/bio/sequence/aa_spec.cr) covers average mass; new specs cover mono mass, composition-derived properties, and pI. |
| Biopython 1.88 `Bio.SeqUtils.CheckSum` published examples | CRC32, CRC64, GCG, SEGUID | adapted | Same algorithm outputs are asserted as independent vectors in the new SeqUtils specs; no source or fixture was imported (see [`provenance.md`](provenance.md#sequtils-calculations-issue-41)). |
| ExPASy ProtParam definitions; Sharp–Li CAI definition | Composition properties, pI formula, CAI relative adaptiveness | adapted | Equations and small hand-computed checks are documented in [`SEQUTILS.md`](../SEQUTILS.md). Instability index and half-life are not implementable from these definitions alone without additional validated tables, so deferred. |
| Divided-ion Tm correction | Alternative primer thermodynamic model | deferred | This implementation bounds monovalent sodium and documents that Mg²⁺/divalent correction is not modeled. |

Status is against the current Crystal implementation, not against upstream.
`adapted` means the upstream behavior is checked by a Crystal spec restated
with original test data; `partial` means only some test cases in the file
apply yet, with the rest listed below. Update this table as tests are adapted;
link each Crystal spec and give a reason for any unsupported behavior. The pinned BioRuby snapshot is recorded
in [`provenance.md`](provenance.md). No upstream test
source has been copied.

The deliberate API differences behind these statuses, and the modules and
subformats that are not ported, are collected in
[`MIGRATION.md`](../MIGRATION.md).

## Packed sequence storage and zero-copy views (issue #44)

Acceptance criteria and where each is checked. No upstream source, test, or
fixture was imported (see [`provenance.md`](provenance.md#packed-sequence-storage-and-zero-copy-views-issue-44)).

| Criterion | Crystal coverage | Status |
| --- | --- | --- |
| Random access and slicing agree with ordinary sequences for ambiguity and boundary cases | [`packed_sequence_spec.cr`](../spec/bio/packed_sequence_spec.cr) and [`residues_spec.cr`](../spec/bio/residues_spec.cr) compare two-bit, four-bit, and text sources with `String#byte_slice`, `String#byte_at?`, and `Bio::Sequence::NA` for every `(start, count)` from `-size-2` to `size+2` (negative starts, a count past the end, an empty result, a start equal to and past the end, including `IndexError` cases) around the 4- and 8-residue byte boundaries, with IUPAC codes, gaps, other bytes, mixed case, N runs, and runs that cross every boundary. Reverse, complement, reverse-complement, RNA, and view-of-view chains are compared with `NA` for every window of a 22-residue sequence. [`file_sequence_spec.cr`](../spec/bio/file_sequence_spec.cr) and [`remote_sequence_spec.cr`](../spec/bio/remote_sequence_spec.cr) repeat the slice comparison across line and block boundaries. | covered |
| Benchmarks show memory usage on chromosome-scale data and document view allocation behavior | [`bench/packed.cr`](../bench/packed.cr), results and method in [`bench/README.md`](../bench/README.md#packed-sequences), the entry in [`optimization.md`](../optimization.md), and the "Views" section of `Bio::Residues`. An example in `residues_spec.cr` asserts that making views of views allocates 0 bytes. | covered for a 250 Mbp synthetic chromosome; no real assembly was measured |
| File and remote proxies fetch lazily and report stale or unavailable sources clearly | `file_sequence_spec.cr`: no read at construction, no file handle held, a 100-residue read allocates under 4 KB from a 200 kb file, file changed, truncated, deleted, replaced by a directory, edited with size and time kept (layout check), index stale. `remote_sequence_spec.cr`: no request at construction, one request per block, LRU eviction, unreachable service (cause kept), wrong-length answer, revised record (versioned and unversioned accession), several fibers; the NCBI fetcher runs on `Bio::NCBI::REST` through a stub transport. One live example tagged `network`, pending unless `BIO_NETWORK=1`. | covered offline; the live example has not been run |
| Immutable view lifetime and buffer ownership rules | Written in `Bio::Residues` and [`CONTRACTS.md`](../CONTRACTS.md#packed-sequences-and-views); `PackedSequence#data` is a read-only `Slice` (spec); views are values (equality, hash, struct flattening specs). | covered |

Applicable upstream test disposition (**deferred**): the issue asks for the
applicable upstream tests to be listed with a status. That needs the upstream
repositories pinned at a commit and their test directories read, which has
not been done, and nothing in this table is claimed from them. The
candidates are Biopython's `Tests/test_seq.py` and `Tests/test_SeqIO_TwoBitIO.py`
(slicing and `.2bit` ambiguity and masking cases) and BioRuby's
`test/unit/bio/sequence/test_na.rb` (the latter's reverse-complement cases
are already in the NA row above); each needs a status (`passed`, `adapted`,
`unsupported`, `deferred`) and a reason once pinned. BioJava tests are not
consulted, as BioJava source must not be copied or translated.

Not implemented, recorded rather than hidden: the UCSC `.2bit` file format
(reading or writing; the storage is in memory), protein packing, memory-mapped
sources, and amino-acid views. `FileSequence` needs a plain, uniformly wrapped
FASTA file; BGZF-compressed FASTA (`.fa.gz` with a `.gzi`) is refused, and so
are records whose lines are not all one width.

## Gene models, coordinate mapping, and genomic parsers (issue #45)

Acceptance criteria and where each is checked. No upstream source, test, or
fixture was imported (see [`provenance.md`](provenance.md#gene-models-coordinate-mapping-and-genomic-parsers-issue-45)).

| Criterion | Crystal coverage | Status |
| --- | --- | --- |
| Mapping tests cover both strands, exon junctions, UTRs, partial CDS, and out-of-range positions | [`gene_model_spec.cr`](../spec/bio/gene_model_spec.cr): a 60 bp gene on the forward strand and the same gene on the reverse complement. Every position `-2..62` is mapped on both strands and the two must agree (`59 - p`); mRNA↔genomic round trip for every exon base; region classification of every boundary (`9, 10, 12, 13, 19, 20, 29, 30, 43, 44, 49, 50`); the junction codon (`19`, `30`, `31`) maps to two spans, a codon over three one-base exons to three; 5' UTR and 3' UTR positions return `nil` for CDS/protein and raise with the region; phase 1 and 2 (5'-partial), a CDS without stop (3'-partial), a CDS shorter than one codon; negative, past-the-end, and intron positions; a single-exon transcript; touching exons; noncoding transcripts. | covered |
| Parsers have provenance and malformed-row specs | [`provenance.md`](provenance.md#gene-models-coordinate-mapping-and-genomic-parsers-issue-45) (layouts, sources, interpretations, and that no real sample is bundled). [`genomic_parsers_spec.cr`](../spec/bio/genomic_parsers_spec.cr): a table of malformed rows for each of refFlat (14), cytoBand (6 plus unknown stain and overlap), HGNC (5 plus bad headers), GeneID (5 plus score, frame, overlap, strands), and GeneMark (6 plus frame, overlap, strands), each asserting the strict `ParseError` (format, line, byte offset) and the lenient skip with its log line. | covered; the parsers have not been run on real files |
| Gene products are consistent with v1 locations/features/translation | `gene_model_spec.cr` "agrees with the v1 feature locations and translation": `Bio::Feature` `join(...)` and `complement(join(...))` spliced with `NA#splice(Locations)` equal `Transcript#cds_sequence`, translation equals `#protein(stop: true)`, and the CDS spans equal `Locations#spans`; every mRNA base equals the chromosome base (complemented on `-`). `gene_model_gff3_spec.cr` splices the CDS `Bio::Feature` of a GFF3 `##FASTA` record and compares it with the transcript. | covered |
| Feature GC statistics | [`feature_gc_spec.cr`](../spec/bio/feature_gc_spec.cr): span, `join`, `complement`, remote and past-the-end spans, IUPAC/`n`/gaps, empty, per-transcript parts, GC3 with phase, reverse-strand equality. | covered |
| FASTA splitting | [`fasta_splitter_spec.cr`](../spec/bio/fasta_splitter_spec.cr): by records, by bases, wrapping, empty input, IO closing, limits, malformed input, files, windows with overlap. | covered |
| BLAST UniProt hit → GFF3 | [`blast_gff3_spec.cr`](../spec/bio/blast_gff3_spec.cr) and [`gff3_writer_spec.cr`](../spec/bio/gff3_writer_spec.cr): parent/part records, strands, `Target`, filters, ID recognition, reading the output back with `Bio::GFF3::Reader`, BLAST tabular input through `SearchIO`. | covered |

Applicable upstream test disposition (**deferred**): the issue asks for the
applicable upstream tests to be listed with a status. That needs the upstream
repositories pinned at a commit and their test directories read, which has not
been done, and nothing in this table is claimed from them. The likely candidates
(by name, not yet looked at) are BioRuby's GFF and feature tests,
Biopython's `Tests/test_SeqFeature.py` (location mapping, `extract`,
`translate` with `cds=True`), and the sample rows in the UCSC table schemas.
Each needs a status
(`passed`, `adapted`, `unsupported`, `deferred`) and a reason once pinned.
BioJava tests are not consulted, as BioJava source must not be copied or
translated.

Not implemented, recorded rather than hidden: selenocysteine and
`transl_except`, alternative start codons and `codon_start` in translation
(the table's start codons are not consulted), trans-splicing and circular
transcripts (an exon crossing the origin must be given as two exons),
`genePred` with a `bin` column, GTF writing, writing gene models back to
GFF3, a `Bio::GeneModel` index for large annotations (lookups scan linearly),
and the poly(A) tail (mRNA and cDNA positions are the same numbers).

## Progressive MSA and generic OBO ontologies (issue #46)

Acceptance criteria and where each is checked. No upstream source, test, or
fixture was imported (see [`provenance.md`](provenance.md#progressive-msa-and-generic-obo-ontologies-issue-46)).

| Criterion | Crystal coverage | Status |
| --- | --- | --- |
| MSA output is deterministic on small published examples | [`aligner_spec.cr`](../spec/bio/msa/aligner_spec.cr): the Needleman–Wunsch example `GCATGCU`/`GATTACA` scores 0 in full, linear, and anchored modes, and the alignments returned are among the published optimal ones. [`msa_spec.cr`](../spec/bio/msa_spec.cr): a three-sequence DNA example with a hand-computed sum-of-pairs score (158), the same rows on repeated runs and in every mode, random families aligned twice. | covered; only one example is published (recalled, not re-fetched), the rest are hand-computed |
| Reports score and identity rules | The rules are in the docs of `Bio::MSA` (score: sum of pairs with affine gaps over projected row pairs, end gaps charged; identity over aligned columns, alignment columns, or the shorter row). `msa_spec.cr` "`.sp_score`" and "`.identity`": hand-added examples, gap runs split by both-gap columns, opposite-side gaps, end gaps, case, `.` gaps, undefined (`nil`) divisors. | covered |
| Linear-memory and anchored pairwise modes | `aligner_spec.cr`: full and linear scores equal an exhaustive enumeration of every alignment of 750 random pairs up to length 6 (five gap models, including open = extend and extend = 0) and a memoized recursion on 160 pairs up to length 40; empty inputs; reported score equals the score recomputed from the returned columns; anchored never exceeds the unanchored optimum and agrees between memory modes; invalid anchors; anchor finding (unique k-mers, merging, chain order, case). A bounded-memory example (3,000 × 3,000, heap growth under 2 MB where the traceback would take 9 MB). | covered |
| AAindex-derived and scaled matrices | `substitution_matrix_spec.cr`: `from_aaindex2` (lower triangle completed, mismatched labels rejected), `from_aaindex1` (property distance, missing values dropped), the NCBI text layout with malformed-input errors, scale, `scaled_to`, shift, negate, unknown score, asymmetric or non-finite input. | covered on invented AAindex fixtures; no real AAindex entry or BLOSUM matrix has been loaded |
| Guide tree, progressive alignment, refinement | `msa_spec.cr`: UPGMA by hand (ties, averaging), k-mer distance, a supplied `Bio::Tree` (polytomy, missing/extra/duplicate leaves), refinement never lowers the score and strictly raises it for seeds 1, 2, and 4, protein with an AAindex2 matrix, one/two/empty sequences, input validation. | covered |
| OBO parser handles typedefs, obsolete terms, cycles, and relationship traversal | [`ontology_spec.cr`](../spec/bio/ontology_spec.cr): typedef properties and sub-relations, `alt_id`, obsolete terms (not reached, `replaced_by`, `consider`, a `replaced_by` loop), cycles (traversal ends, `cycles` lists them, self-loop, 20,000-term chain and ring without stack growth), dangling references, strict and lenient duplicate or missing IDs, `via`, `max_depth`, ancestors, descendants, roots, leaves, distance, common ancestors, synonyms by scope; GO-, SO-, ChEBI-, and HPO-style term layouts. | covered on invented ontologies |
| Independent specs avoid translating BioJava source | No BioJava source or test was read. | n/a |

Applicable upstream test disposition (**deferred**): the issue asks for the
applicable upstream tests to be listed with a status. That needs the upstream
repositories pinned at a commit and their test directories read, which has not
been done, and nothing in this table is claimed from them. Candidates, by name
only: Biopython's `Tests/test_pairwise_aligner.py` and `Tests/test_Align_*` (not
inventoried), BioRuby's `test/unit/bio/appl/` alignment runners, and the OBO
Foundry's own parser test suites. Each needs a status (`passed`, `adapted`,
`unsupported`, `deferred`) and a reason once pinned. BioJava tests are not
consulted, as BioJava source must not be copied or translated. No network spec
was added.

Not implemented, recorded rather than hidden: local or semi-global pairwise
alignment; position-specific gap penalties; sequence weights; a bundled BLOSUM
or PAM matrix; protein defaults (a protein run needs `scoring:`); Neighbor
Joining; iterating the guide tree after refinement; the profile objective is
the average pair score while refinement accepts on the sum-of-pairs score, so
the two can disagree for large groups; OBO `inverse_of`, `transitive_over`,
`holds_over_chain`, `domain`/`range`, and `property_value` are read but not used
to infer edges; `intersection_of`/`union_of`/`disjoint_from` are not edges;
`[Instance]` stanzas are ignored.

## Structure model, I/O, geometry, and spatial analysis (issue #47)

Acceptance criteria and where each is checked. No upstream source, test, or fixture was imported
(see [`provenance.md`](provenance.md#structure-model-io-geometry-and-spatial-analysis-issue-47)).
Specs live in `spec/bio/structure/`; fixtures in `spec/fixtures/structure/`, one per capability.

| Criterion | Crystal coverage | Status |
| --- | --- | --- |
| Structural IDs round-trip | [`entities_spec.cr`](../spec/bio/structure/entities_spec.cr): `full_id` at every level, parent links, duplicate and missing IDs. [`roundtrip_spec.cr`](../spec/bio/structure/roundtrip_spec.cr): PDB, mmCIF, PDB→mmCIF→PDB; chains, residue IDs (including insertion codes and hetero fields), atom names (primes quoted), serials (renumbered or preserved), 1CRN and 1UBQ. mmCIF `auth_asym_id`, `label_asym_id`, and `label_seq_id` are kept per residue for writing back. | covered; multi-character chain IDs round-trip in mmCIF only (PDB raises) |
| Disorder and alternate locations round-trip | [`formats_spec.cr`](../spec/bio/structure/formats_spec.cr) and `roundtrip_spec.cr`: `DisorderedAtom` (selection by occupancy, switching, writes to the selected member), `DisorderedResidue` (a serine/proline pair sharing an ID), all altlocs written and read in PDB and mmCIF, the same atoms from PDB, mmCIF, BinaryCIF, and PDBML. | covered on one invented structure; no real disordered entry was read (the supplied 1CRN, 1UBQ, and 2MAG have no altlocs) |
| Coordinate systems round-trip | `entities_spec.cr` "`Cell`": fractional ↔ Cartesian for a monoclinic and a hexagonal cell, volume against the closed form, `CRYST1`/`_cell` read and written. PDB and mmCIF models, `MODEL` serials. | partial: the cell is kept; `SCALEn`, `ORIGXn`, and `MTRIXn` are neither read nor written. `BIOMT` assemblies and symmetry operators are read since issue #50 (below) |
| Geometry and superposition match reference outputs within a stated tolerance | [`geometry_spec.cr`](../spec/bio/structure/geometry_spec.cr): dihedral signs (±90°, 0, ±180°, exactly 60°); SVD reconstructs rank-2, rank-1, zero, and wide-range matrices to 1e-9 and reproduces the eigenvalues 2±√2 and 2; Kabsch and QCP recover an exact motion to 1e-9 (rotation) and 1e-6 Å (RMSD), the analytic one-dimensional RMSD √0.02 to 1e-9, collinear and coplanar sets, mirror images (a proper rotation is always returned), noisy data where the two methods agree to 1e-9 and no perturbed rotation does better. [`polypeptide_spec.cr`](../spec/bio/structure/polypeptide_spec.cr): φ, ψ, ω, τ of an independently built ideal backbone to 1e-6°. [`spatial_spec.cr`](../spec/bio/structure/spatial_spec.cr): SASA of one sphere exactly, of two overlapping spheres within 0.3% (20,000 points). | covered against closed forms. **Not compared with another program's output** (Biopython, ProDy, DSSP, NACCESS are not installed and no reference output was fetched), so the claim "matches published outputs" is not made |
| Core needs no external binary or linear-algebra shard | `shard.yml` has no dependency; the SVD, Jacobi eigensolver, QCP, k-d tree, SASA, and CE are in `src/bio/structure/`. DSSP, NACCESS, and P-SEA are wrappers that run only when called and have parsers testable on saved output; the specs run the wrappers through `sh -c` stand-ins and need none of the programs. PDBList and AlphaFold use `HTTP::Client` and are not loaded by `require "bio-crystal"` (use `bio-crystal/bio/structure/remote`). | covered; PDBML reading uses the standard library's libxml2 binding, as the existing BLAST XML reader does |

Per capability (the issue asks for subcapabilities with separate fixtures):

| Capability | Spec | Fixture | Status |
| --- | --- | --- | --- |
| SMCRA with disorder | `entities_spec.cr`, `formats_spec.cr` | `disorder.pdb` | covered |
| PDB reader and writer | `formats_spec.cr`, `roundtrip_spec.cr` (malformed lines with line numbers, hybrid-36, blank occupancy, no `MODEL`, empty file, 2MAG with ten models) | `disorder.pdb`, v1 `pdb/*` | covered |
| mmCIF reader and writer, CIF tokenizer | [`cif_spec.cr`](../spec/bio/structure/cif_spec.cr) (quotes, text fields, loops, case, errors with line numbers, `auth`/`label` chains, missing columns, bad numbers) | `disorder.cif` | covered |
| BinaryCIF reader | [`binary_cif_spec.cr`](../spec/bio/structure/binary_cif_spec.cr): every `ByteArray` type, `IntegerPacking` (signed and unsigned, both widths), `Delta`, `RunLength`, `FixedPoint`, `IntervalQuantization`, `StringArray` with missing indices, masks, truncated and hostile input | `disorder.bcif` | covered against `generate.py`, **not against a real `.bcif`**; a BinaryCIF writer is not implemented |
| PDBML reader | `binary_cif_spec.cr` ("`PDBMLFile`"): `xsi:nil`, malformed XML, no external entities | `disorder.xml` | covered against `generate.py`, **not against a real PDBML file**; no writer |
| Vectors, matrices, SVD | `geometry_spec.cr` | none | covered |
| Superposition (Kabsch, QCP), `Superimposer` | `geometry_spec.cr` | `disorder.pdb`, none | covered |
| k-d tree and `NeighborSearch` | `spatial_spec.cr` (brute-force equality, exact-radius points, ties, empty, duplicates, collinear; every level on 1UBQ) | `pdb/1UBQ.pdb` | covered |
| SASA | `spatial_spec.cr` | `pdb/1CRN.pdb` | covered; the crambin total (2967 Å²) is range-checked only (2500–4200), not a reference value |
| Half-sphere exposure, contact number | `spatial_spec.cr` (exact counts on a constructed set, the radius boundary, the pseudo-CB, equality with brute force on 1UBQ) | `pdb/1UBQ.pdb` | covered; the CA direction is a simplified definition, not the published one |
| Residue depth | `spatial_spec.cr` | none | covered against closed forms; **not the MSMS molecular-surface depth** (documented) |
| Polypeptide builders, φ/ψ/ω/τ | `polypeptide_spec.cr` | `pdb/1UBQ.pdb`, built backbones | covered; ubiquitin's sequence and helix/strand angle ranges as checks |
| χ angles, internal coordinates | `polypeptide_spec.cr` (Z-matrix rebuilds 1CRN, all atoms, to 1e-6 Å; collinear and repeated points) | `pdb/1CRN.pdb` | covered; the Z-matrix is generic (nearest-bonded references), not a residue template |
| CE alignment | [`ce_align_spec.cr`](../spec/bio/structure/ce_align_spec.cr): a rotated copy residue for residue, a copy with a six-residue deletion, noise, unrelated structures | `pdb/1UBQ.pdb`, `1CRN.pdb` | covered for self-consistency; **not compared with published CE alignments**; no Z-score, no circular permutation |
| DSSP, NACCESS, P-SEA wrappers | [`tools_spec.cr`](../spec/bio/structure/tools_spec.cr) | `tools/example.*` (invented, to the documented layouts) | parsers covered; **the real programs were never run**, so commands and layouts are unverified |
| AlphaFold and PDBList | [`remote_spec.cr`](../spec/bio/structure/remote_spec.cr): URLs, ID validation (path and query injection), gzip, caching, no partial file on failure, JSON errors, every format through a recorded-bytes `Fetcher` | recorded in the spec | covered offline; the two live specs are tagged `network` and were **not run** |

Applicable upstream test disposition (**deferred**): the issue asks for the applicable upstream
tests to be listed with a status. That needs the upstream repositories pinned at a commit and their
test directories read, which has not been done, and nothing in this table is claimed from them.
Candidates, by name only: Biopython's `Tests/test_PDB*.py`, `test_Superimposer`, `test_KDTree`,
`test_ShrakeRupley`, `test_DSSP`, `test_CEAligner`, and `test_mmCIF*`; BioRuby's
`test/unit/bio/db/pdb/`. Each needs a status (`passed`, `adapted`, `unsupported`, `deferred`) and a
reason once pinned. BioJava tests are not consulted, as BioJava source must not be copied or
translated.

Not implemented, recorded rather than hidden (assemblies, symmetry mates, and a native DSSP were
added in issue #50, below): `SCALEn`/`ORIGXn`; MMTF; BinaryCIF and PDBML writers; mmCIF dictionary validation and categories
other than `_atom_site`, `_atom_site_anisotrop`, `_cell`, `_symmetry`, and the header items listed in
`MMCIFFile`; the CE Z-score; a converter between `Bio::PDB` (v1) and
`Bio::Structure::Structure`; `Bio::Sequence` features for secondary structure; internal coordinates
from residue templates (the Z-matrix is generic); the published HSE-CA pseudo-CB; MSMS-style
molecular-surface depth.

## Native DSSP, biological assemblies, and crystallography (issue #50)

Acceptance criteria and where each is checked. No upstream source, test, or fixture was imported; the
fixtures are public-domain or openly licensed reference outputs, pinned by checksum (see
[`provenance.md`](provenance.md#biological-assemblies-dssp-and-crystallography-issue-50)). Specs live
in `spec/bio/structure/`; fixtures in `spec/fixtures/structure/crystal/`.

| Criterion | Crystal coverage | Status |
| --- | --- | --- |
| Published structures compare secondary structure to independent outputs within tolerance | [`dssp_spec.cr`](../spec/bio/structure/dssp_spec.cr) against the DSSP 4.6.1 output of the DSSP databank for 1CRN, 1UBQ, 1PGA, 3SSI, and 1AIE (317 residues): the structure letter, 3/4/5-turn marks, polyproline mark, bend, chirality, bridge partners and ladder letters, sheet letter, and the four hydrogen-bond partners agree for **every** residue; energies to the 0.1 kcal/mol DSSP prints, TCO to 0.011, κ/α/φ/ψ to 0.3°, Cα to the printed 0.1 Å; accessibility within 8 Å² per residue, mean error under 2 Å², total within 0.5%. The header statistics (total hydrogen bonds, bonds by offset, in parallel and antiparallel bridges, the four histograms, disulfides) agree. | covered for these five; the rules that go beyond the 1983 text were fitted to them (see provenance). **Accessibility is not identical** to DSSP's |
| DSSP file IO | The same spec reads each reference file and writes the residue table back byte for byte; `read` errors name the line; chain breaks are written and re-read | covered; the break line (`!`) was not compared with a real file |
| Published structures compare assembly coordinates to independent outputs within tolerance | [`assembly_spec.cr`](../spec/bio/structure/assembly_spec.cr): the assemblies built from 1AIE (PDB `BIOMT` and mmCIF routes) and 3SSI (mmCIF) equal the coordinate files RCSB generated for them (atom for atom, in order, names and residue names included) to 1e-3 Å, which is the 3-decimal precision of the PDB-format file; the mmCIF files agree to 1e-3 as well | covered; PDB `.pdb1` merges the copies in one chain, so only coordinates and atom order are compared there |
| Crystal operators have boundary tests | [`symmetry_spec.cr`](../spec/bio/structure/symmetry_spec.cr) (parsing every written form and twelve malformed ones, composition, inverse, order, a singular rotation, Cartesian conversion for oblique cells), [`spacegroup_table_spec.cr`](../spec/bio/structure/spacegroup_table_spec.cr) (69 groups against the `REMARK 290` list of a real entry each), [`crystal_spec.cr`](../spec/bio/structure/crystal_spec.cr) (the published `_pdbx_struct_oper_list` Cartesian operators of four entries are reproduced from the cell and the xyz text to 1e-6; mates agree with a brute-force search of every operator and translation) | covered; Nos. 12 and 62 have no real-entry check |
| Unit-cell conversions have boundary tests | [`cell_spec.cr`](../spec/bio/structure/cell_spec.cr): closed forms for cubic, hexagonal, monoclinic, rhombohedral; the orthogonalization convention; round trips far outside the cell and for a needle-like cell; reciprocal-of-reciprocal; metric tensor; eleven invalid cells (zero, negative, NaN, infinite lengths; 0°, 180°, negative, 181°; three coplanar vectors; face angles no solid angle has); valid boundary cases; tolerance edges of every crystal system; `wrap` at `-1e-17` | covered; the specs found two real bugs (`wrap` returned 1.0 for a tiny negative value; a trailing sign was accepted in an operator) |
| Data tables/fixtures have explicit provenance; no BioJava code is translated | [`provenance.md`](provenance.md#biological-assemblies-dssp-and-crystallography-issue-50): 82 fixture rows with source URL, date, license, and SHA-256, re-verified by `crystal_spec.cr`; the space-group table, DSSP constants, and fitted rules are listed with how each was checked. No BioJava source was copied, translated, or consulted | covered |
| Core stays free of runtime dependencies | `shard.yml` is unchanged; the new code uses only the standard library and the existing k-d tree | covered |

Per capability:

| Capability | Spec | Fixture | Status |
| --- | --- | --- | --- |
| Hydrogen bonds, turns, helices (G, H, I), bridges, ladders, sheets, bends, polyproline, accessibility | `dssp_spec.cr` | five DSSP 4.6.1 outputs | covered; ideal α, 3-10, π, strand, and PPII backbones give H, G, I, none, P |
| Chain breaks, missing atoms, models, tiny inputs | `dssp_spec.cr` | built backbones, `pdb/2MAG.pdb` | covered |
| `REMARK 350` reader | `assembly_spec.cr` (continuation lines, several biomolecules, several `APPLY` blocks, incomplete and non-numeric `BIOMT` rows with line numbers) | `1AIE.pdb`, `pdb/1CRN.pdb`, inline | covered |
| mmCIF assembly reader, operator expressions | `assembly_spec.cr` (lists, ranges, products, three-factor products, fourteen malformed expressions, unknown operator, missing list, bad matrix cells) | `1AIE.cif`, `3SSI.cif`, inline | covered; product order unverified against a real file |
| Assembly building and chain naming | `assembly_spec.cr` (suffix and pool naming, no ID reuse, a pool of 62 running out, serial renumbering, model choice, missing chain, alternate locations and disordered residues kept) | as above, `pdb/2MAG.pdb`, `disorder.pdb` | covered |
| Space groups, operations, Bravais lattices | `symmetry_spec.cr`, `spacegroup_table_spec.cr` | 69 `REMARK 290` excerpts | covered |
| Cells, reciprocal cells, system compatibility | `cell_spec.cr` | none (closed forms) | covered |
| Symmetry mates, unit-cell contents, lattice points, supercells | `crystal_spec.cr`, `cell_spec.cr` | `1AIE.cif`, `3SSI.cif`, `1UBQ.cif`, `1PGA.cif` | covered |

Applicable upstream test disposition (**deferred**): as for the earlier structure work, the issue's
applicable upstream tests have not been listed because no upstream repository was pinned at a commit
and read, and nothing in the tables above is claimed from them. By name only, the candidates are
Biopython's `Tests/test_DSSP.py` and its `test_mmCIF*` and `test_PDB*` modules for assemblies and
`CRYST1`. Each needs a status (`passed`, `adapted`, `unsupported`, `deferred`) and a reason once
pinned. BioJava tests are not consulted, as BioJava source must not be copied or translated.

Not supported, recorded rather than hidden: `MTRIX` (non-crystallographic) operators, `SCALEn`,
`ORIGXn`; space groups outside the 71 tabulated (give explicit operators instead); rhombohedral-axes
and non-standard settings; Niggli reduction; writing assemblies back as `REMARK 350` or mmCIF
categories; DSSP `SOURCE`/`AUTHOR` header lines; nucleic acids and non-standard residues other
than `MSE`, `SEC`, `PYL` in DSSP.

## Structure contacts, chemistry, mappings, and density maps (issue #51)

Acceptance criteria and where each is checked. No upstream source, test, or fixture was imported; the
fixtures are downloads from public services, pinned by checksum (see
[`provenance.md`](provenance.md#structure-contacts-chemistry-mappings-and-density-maps-issue-51),
which also lists the licenses that were **not** verified). Specs live in `spec/bio/structure/`;
fixtures in `spec/fixtures/structure/chemistry/`.

| Criterion | Crystal coverage | Status |
| --- | --- | --- |
| Each submodule has documented units and identifiers and independent reference examples | Units (Å, Å², degrees, elementary charges) and identifier rules are in each module's docs. References: spherical-cap area of two overlapping spheres (`contacts_spec.cr`); the dictionary's own bonds for all 76 residues of 1UBQ, its entity table, and the pI of ubiquitin (`chemistry_spec.cr`); the poly-seq scheme's unobserved residues for four entries (`seqres_spec.cr`); the dictionary's formulas and masses for 21 components (`ccd_spec.cr`); Python-read values of a real CCP4 map and the symmetry records in its header, and the EMDB-reported statistics of a real EM map (`density_spec.cr`, `remote_services_spec.cr`); the twist of 1BNA from C1′–C1′ vectors (`base_pair_spec.cr`) | covered, except as listed under "Not verified" below |
| File formats reject malformed or truncated data with typed errors | `Bio::ParseError` with `format` and, where a position exists, `byte_offset` or `line_number`: CCP4/MRC (short header, short data, short extended header, magic, mode, dimensions, axis order, cell, byte order, gzip, a header claiming a huge box on a short file), CCD (no ID, bad bond, order, duplicate, number), SIFTS JSON and table, EMDB and PDBe JSON, `obsolete.dat`, mirror downloads (truncated gzip, empty, plain text) | covered |
| Remote features have offline fixtures and tagged network tests | `FakeFetcher` replays recorded bytes for the CCD cache, PDBe, EMDB, and the mirror; four examples use `network_it` and run only with `BIO_NETWORK=1` (run once on 2026-11-21: all pass) | covered |
| Core shard stays free of runtime dependencies | `shard.yml` is unchanged; everything uses the standard library. HTTP is only in `bio-crystal/bio/structure/remote` | covered |

Per capability:

| Capability | Spec | Fixture | Status |
| --- | --- | --- | --- |
| Grid contacts, residue contacts, interface and buried area | `contacts_spec.cr` (grid against all pairs for four cutoffs, exact-on-cutoff, cell boundaries, negative coordinates, empty sets, bad cutoffs; analytic caps for equal and different elements; waters and hydrogens; the 3SSI dimer is symmetric) | `crystal/1UBQ.cif`, `1PGA.cif`, `3SSI-assembly1.cif` | covered |
| Bond perception, bond orders, charges, entity perception | `chemistry_spec.cr` | `crystal/*.cif`, `chemistry/1BNA.cif`, `amino-acids-and-water.cif` | covered for the standard residues; bond *orders* only through a Chemical Component Dictionary entry; charges are a pKa model, not a calculation |
| SEQRES ↔ ATOM alignment | `seqres_spec.cr` (identical, internal and terminal gaps, tags, substitutions, selenomethionine, unknown residues, nucleic acids, empty inputs, a 1,500-residue chain, a too-large product) | `crystal/*.cif`, `1AIE.pdb` | covered; found and fixed a traceback error between the two gap states |
| Chemical Component Dictionary parse, fetch and cache | `ccd_spec.cr`, `remote_services_spec.cr` | `ATP.cif`, `amino-acids-and-water.cif` | covered |
| SIFTS residue mappings | `sifts_spec.cr` | `1ubq-uniprot.json`, `pdb_chain_uniprot-excerpt.tsv` | covered for the PDBe JSON and the per-chain table; the per-residue XML is not read |
| Base-pair and step geometry | `base_pair_spec.cr` | `chemistry/1BNA.cif` | partly: see below |
| CCP4/MRC density reader | `density_spec.cr` | `chemistry/1ubq.ccp4`, built files | covered |
| EMDB and PDBe fetching | `archive_spec.cr`, `remote_services_spec.cr` | `emd-2500.json`, `1ubq-*.json`, `1ubq.ccp4` | covered |
| Local PDB mirror layout and download | `archive_spec.cr`, `remote_services_spec.cr` | `obsolete-excerpt.dat` | covered for the three layouts in the docs |

Not verified, recorded rather than hidden:

- **Base-pair parameters.** The twist and rise of the steps of 1BNA agree with an independent
  estimate (twist within 3° at every step); the base-pair parameters are checked for plausibility
  against B-DNA (propeller about −12°, stretch about −0.2 Å, rise 3.4 Å). They are not compared with
  3DNA, Curves+, or any other program's output, none being available, and the frames and rotation
  decomposition differ from theirs by design (module docs). The signs of buckle, opening, shear,
  and stagger are unchecked.
- Covalent radii, the pKa sets, ion charges, and saccharide names are typed from memory (provenance).
- Fixture licenses for the EMBL-EBI services were not read.
- The live `network` examples were run once; they depend on the services' current data.

Applicable upstream test disposition (**deferred**): as for the earlier structure work, the issue's
applicable upstream tests have not been listed because no upstream repository was pinned at a commit
and read, and nothing in the tables above is claimed from them. By name only, the candidates are
Biopython's `Tests/test_PDB_*`, `test_mmCIF*`, `test_NACCESS*`, and `test_ccp4*` modules. Each needs a
status (`passed`, `adapted`, `unsupported`, `deferred`) and a reason once pinned. BioJava tests are not
consulted, as BioJava source must not be copied or translated.

Not supported: SIFTS per-residue XML, non-orthogonal axis stacking of EM maps (only the axis
permutation), complex and packed map modes (3, 4, 101), writing maps in modes other than 2,
bond orders without a dictionary entry, Hoogsteen and other non-Watson–Crick base pairs, `.bcif`
files in the local mirror layout.

## Pairwise, multiple, and quaternary structure alignment (issue #52)

Acceptance criteria and where each is checked. No upstream source, test, or fixture was imported;
the eight benchmark mmCIF files are wwPDB CC0 1.0 downloads pinned by SHA-256 (see
[`provenance.md`](provenance.md#pairwise-multiple-and-quaternary-structure-alignment-issue-52)).
Specs live in `spec/bio/structure/`; fixtures in `spec/fixtures/structure/alignment/`.

| Criterion | Crystal coverage | Status |
| --- | --- | --- |
| Fixed PDB benchmark set validates RMSD, aligned length, transformations, and circular permutation cases | [`ce_align_spec.cr`](../spec/bio/structure/ce_align_spec.cr): `1UBQ:A` vs `1NDD:A` (74 pairs, 0.79 Å RMSD, 0.92 TM-score, 0.57 identity, transform checked directly against RMSD), synthetic circular permutation of `1UBQ` (exact 76 pairs, 2 blocks, RMSD < 1e-5 Å), biological C2-domain circular permutation `1RSY:A` vs `1RLW:A` (2 blocks, 117 pairs, 1.76 Å RMSD, 0.82 TM-score vs 101 sequential pairs), no false CP on non-permuted homolog. [`fatcat_spec.cr`](../spec/bio/structure/fatcat_spec.cr): rigid and flexible `1UBQ:A` vs `1NDD:A` (0 twists, 74 pairs, 0.79 Å), calmodulin hinge `1CLL:A` vs `1PRW:A` (rigid 0 twists vs flexible 1 twist, 2 blocks, 135 pairs, 1.72 Å opt-RMSD vs 15.31 Å chain-RMSD, per-block transforms verified), synthetic 2-domain 90° hinge (exact 1 twist, RMSD < 1e-4 Å). [`qs_align_spec.cr`](../spec/bio/structure/qs_align_spec.cr) re-verifies all eight fixture SHA-256 checksums. | covered |
| Multiple/assembly alignments are deterministic under a stated seed or tie rule | [`multiple_alignment_spec.cr`](../spec/bio/structure/multiple_alignment_spec.cr): identical columns, blocks, RMSD, TM-score, FASTA, and XML across repeated runs under the default lexicographic UPGMA tie rule and under seeded MC (`mc_steps: 4, seed: 12345`); exact recovery on rotated/translated copies of `1UBQ`; beta-grasp family (`1UBQ`, `1NDD`, `1PGA`) conserved core blocks. [`qs_align_spec.cr`](../spec/bio/structure/qs_align_spec.cr): identical chain map, RMSD, TM-score, QS-score, XML, and text across repeated runs under deterministic Hungarian assignment and lexicographic tie-breaking; exact recovery on rotated/chain-permuted `1AIE` tetramer; homologous `1AIE` vs `1C26` homotetramers and `1HHO` vs `2HHB` α2β2 heterotetramers; `PartialComplete`, `PartialIncomplete`, and `Different` relations. | covered |
| External output comparison is used without copying BioJava source | Pairwise benchmark numbers on `1UBQ:A`/`1NDD:A`, `1CLL:A`/`1PRW:A`, and `1RSY:A`/`1RLW:A` were compared against independent live outputs from the public RCSB Structure Alignment API (`ce`, `ce-cp`, `fatcat-rigid`, `fatcat-flexible`); one live comparison example is tagged `network` (`network_it` in `qs_align_spec.cr`) and skipped unless `BIO_NETWORK=1`. AFPChain-style XML, CE text, and FATCAT text exports are parsed and verified in `ce_align_spec.cr`, `fatcat_spec.cr`, `multiple_alignment_spec.cr`, and `qs_align_spec.cr`. No BioJava source, test, or fixture was read, copied, or translated. | covered |
| Core shard stays free of runtime dependencies; network specs tagged and offline by default | `shard.yml` is unchanged; all new modules use only Crystal's standard library and existing `Bio::Structure` geometry. `selective_require_spec.cr` compiles `bio-crystal/bio/structure` standalone with all new alignment APIs. Network check uses `network_it` (`tags: "network"`). | covered |

Per capability:

| Capability | Spec | Fixture | Status |
| --- | --- | --- | --- |
| CE pairwise alignment, Z-score, TM-score | `ce_align_spec.cr` | `crystal/1UBQ.cif`, `alignment/1NDD.cif`, `pdb/1UBQ.pdb`, `pdb/1CRN.pdb` | covered |
| CE-CP circular permutation alignment | `ce_align_spec.cr` | `alignment/1RSY.cif`, `alignment/1RLW.cif`, permuted `1UBQ` | covered |
| FATCAT rigid and flexible alignment | `fatcat_spec.cr` | `alignment/1CLL.cif`, `alignment/1PRW.cif`, `1UBQ`/`1NDD`, synthetic hinge | covered |
| AFPChain XML, CE text, FATCAT text export | `ce_align_spec.cr`, `fatcat_spec.cr` | benchmark pairs | covered (export only; XML reader not implemented) |
| Block-based multiple structure alignment | `multiple_alignment_spec.cr` | `crystal/1UBQ.cif`, `alignment/1NDD.cif`, `crystal/1PGA.cif` | covered |
| Assembly-level QsAlign and QS-score | `qs_align_spec.cr` | `crystal/1AIE-assembly1.cif`, `crystal/3SSI-assembly1.cif`, `alignment/1C26.cif`, `alignment/1HHO.cif`, `alignment/2HHB.cif` | covered |

Applicable upstream test disposition (**deferred**): no upstream repository was pinned and read for
structure alignment (BioJava's `biojava-structure` alignment tests must not be consulted or copied
under the clean-room rule). Candidates from permissive repositories, by name only, are Biopython's
`Tests/test_CEAligner.py` (already listed under issue #47) and any future permissive structure
alignment test suites; each needs a status (`passed`, `adapted`, `unsupported`, `deferred`) and a
reason once pinned.

Not implemented, recorded rather than hidden: parsing AFPChain XML back into an `AFPChain` object,
flexible or circularly permuted multiple structure alignment, nucleic-acid backbone alignment
(C4′/P atoms), and point-group symmetry classification inside `QsAlign`.

## Phylogenetic construction, consensus, formats, and drawing (issue #48)

Acceptance criteria and where each is checked. No upstream source, test, or fixture was imported
(see [`provenance.md`](provenance.md#phylogenetic-construction-consensus-formats-and-drawing-issue-48)).
Specs live in `spec/bio/phylo/`; fixtures in `spec/fixtures/phylo/`.

| Criterion | Crystal coverage | Status |
| --- | --- | --- |
| Published small-tree examples verify topology and branch lengths | [`construct_spec.cr`](../spec/bio/phylo/construct_spec.cr): the five-taxon UPGMA example `(((a:8.5,b:8.5):2.5,e:11):5.5,(c:14,d:14):2.5)` (ultrametric at 16.5) and the five-taxon neighbor-joining example (`a:2 b:3`, `c:4`, `d:2 e:1`), where the NJ tree also reproduces all ten entries of the additive matrix. [`distance_spec.cr`](../spec/bio/phylo/distance_spec.cr): Jukes–Cantor p=0.1 → 0.1073, Kimura 2P P=0.10 Q=0.05 → 0.170181, Poisson and Kimura protein at p=0.5. [`parsimony_spec.cr`](../spec/bio/phylo/parsimony_spec.cr) and [`consensus_spec.cr`](../spec/bio/phylo/consensus_spec.cr): hand-counted scores, consensus trees, and the Adam definition's examples. | covered by closed forms and hand arithmetic. The textbook examples were typed from memory; **no value was compared with Biopython, BioRuby, PHYLIP, or PAUP output** (none installed, none fetched), so "matches published output" is claimed only for the textbook numbers |
| New formats parse/write documented semantics | [`xml_spec.cr`](../spec/bio/phylo/xml_spec.cr): reading rules and writer order for PhyloXML (attribute and element lengths, confidence choice, `S` tag, rooted flag, empty vs missing names, escaping), NeXML (otu labels, root marker, support meta, several trees), and CDAO; round trips; malformed input, networks, repeated ids, two parents, two roots, bad numbers, external entities, nesting past libxml2's 256. The rules are in the doc comments of `PhyloXML`, `NeXML`, and `CDAO`. | covered against the documented rules and hand-written fixtures. **Not read against another tool's files, and the schema names are from memory** (see provenance); CDAO is a round-trip profile only |
| Bootstrap and rooting edge cases are specified | [`bootstrap_spec.cr`](../spec/bio/phylo/bootstrap_spec.cr): clade vs split comparison and the default by `Tree#rooted`, a clade in no replicate (0), the two halves of a two-child root, no replicates, mismatched leaves, seeded determinism, padding, empty alignment. [`edit_spec.cr`](../spec/bio/phylo/edit_spec.cr): support moving with its branch, a cut branch keeping support on both halves, a two-child root as one branch, the old root removed, `fraction` 0 and 1, midpoint on a node / in a branch / for two leaves / all-zero lengths / unknown lengths, outgroup errors, tree left unchanged. | covered; the rules are in the doc comments of `Tree#root_on_branch`, `Bootstrap`, and `Consensus` |
| SVG and ASCII output have deterministic fixture-based tests | [`draw_spec.cr`](../spec/bio/phylo/draw_spec.cr) against `mammals.phylogram.{txt,svg}` and `mammals.cladogram.{txt,svg}`, plus reproducibility, escaping, width limits, one and two leaves, unknown and negative lengths, all-zero lengths, no trailing spaces. | covered; the fixtures were produced by the code and checked by eye and by hand, so they pin the format rather than compare with another drawer |
| Core stays free of runtime dependencies | `shard.yml` is unchanged. `bio-crystal/bio/phylo` needs nothing outside the standard library and does not load libxml2; the three XML formats are in `bio-crystal/bio/phylo/xml`, opt-in like the BLAST XML reader. Both paths are in `selective_require_spec.cr`. | covered |

Per capability:

| Capability | Spec | Status |
| --- | --- | --- |
| Distance calculators (identity, JC, K2P, Poisson, Kimura protein), pairwise deletion, `DistanceMatrix` | `distance_spec.cr` | covered; saturation and no shared column raise `DistanceError` rather than return infinity |
| UPGMA, neighbor joining | `construct_spec.cr` | covered; NJ keeps negative lengths and returns an unrooted tree |
| Parsimony score (Fitch/Hartigan, Sankoff), stepwise addition, NNI neighbors and search | `parsimony_spec.cr` | covered; **no branch lengths are estimated**, the search is a local optimum, polytomies get one swap per child |
| Strict, majority-rule, greedy, Adam consensus | `consensus_spec.cr` | covered; rooted clades by default, splits with `rooted: false`; Adam is rooted only |
| Bootstrap resampling and support | `bootstrap_spec.cr` | covered |
| Rooting (branch, node, outgroup, midpoint), ladderize, prune, collapse, trace | `edit_spec.cr` | covered |
| ASCII and SVG drawing | `draw_spec.cr` | covered; rectangular only, no scale bar, no internal-name text in ASCII beyond branch labels |
| PhyloXML, NeXML, CDAO | `xml_spec.cr` | covered for the subset a `Bio::Tree` holds (see above) |

Applicable upstream test disposition (**deferred**): as for the structure work, the upstream
repositories were not pinned and their test directories were not read, so nothing here is claimed
from them. Candidates, by name only: Biopython's `Tests/test_Phylo*.py`, `test_TreeConstruction`,
`test_Consensus`, `test_PhyloXML`, `test_NeXML`, `test_CDAO`, and `test_Phylo_NeXML`; BioRuby's
`test/unit/bio/tree/` and `test/unit/bio/db/test_newick.rb`. Each needs a status (`passed`,
`adapted`, `unsupported`, `deferred`) and a reason once pinned. BioJava tests are not consulted, as
BioJava source must not be copied or translated.

Not implemented, recorded rather than hidden: maximum-likelihood and minimum-evolution search,
branch lengths for parsimony trees, SPR/TBR rearrangements, tree distances (Robinson–Foulds),
Nexus `TREES` blocks, `rootedge` in NeXML, annotations beyond name, length, support, and species
in the XML formats (`color`, `events`, `sequence`, properties, the `phylogeny` name), CDAO as an
exchange format, networks, and a polar or unrooted-layout drawing.

## Motif models, PSSM scanning, and motif formats (issue #49)

Acceptance criteria and where each is checked. No upstream source, test, or fixture was imported
(see [`provenance.md`](provenance.md#motif-models-pssm-scanning-and-motif-formats-issue-49)).
Specs live in `spec/bio/motif/`; fixtures in `spec/fixtures/motif/`.

| Criterion | Crystal coverage | Status |
| --- | --- | --- |
| Score and threshold calculations match worked examples | [`pssm_spec.cr`](../spec/bio/motif/pssm_spec.cr): site scores worked by hand (`2 log2 3 + 1`, with a pseudocount `2 log2 2.6 + log2 1.8`, a non-uniform background), mean and standard deviation in closed form, and a two-position matrix whose scores are the whole numbers 1, 0, -1, -1 so that both score distributions are binary fractions (`1/16, 3/16, 8/16, 12/16, 1` for the background and `4/16, 8/16, 13/16, 15/16, 1` for the motif): `threshold_fpr`, `threshold_fnr`, and `threshold_balanced` are checked at every step and at the limits (`Infinity` when even the best site is too likely). [`pfm_spec.cr`](../spec/bio/motif/pfm_spec.cr): pseudocounts and information content by hand. | covered by hand arithmetic. **No value was compared with Biopython, MOODS, FIMO, or JASPAR output** (none installed, none fetched), so "matches published output" is not claimed |
| Reverse-strand coordinates are tested | [`scan_spec.cr`](../spec/bio/motif/scan_spec.cr): a forward and a reverse hit with their zero-based spans, one-based coordinates, the text of the sequence at the span, and the reverse-complemented site; reverse hits agree with forward hits on the reverse-complemented sequence for every window (`start`, score, site); the reverse table equals the forward scan with the reverse-complemented matrix; palindromes give two hits at one span; hit order; the first, last, and only window; sequences shorter than the motif. | covered |
| Ambiguous symbols are tested | `scan_spec.cr`: `N`, `R`, `Y`, `B`, `-`, and non-alphabet letters skipped by default; `Min`, `Max`, and `Mean` scores of a code worked by hand; the complement of a code on the reverse strand; `U` and lower case; protein codes `X` and `B`; `NaN` for a window that cannot be scored. | covered |
| Per-format read/write capability and fixture licensing are documented | the table below, and [`provenance.md`](provenance.md#motif-models-pssm-scanning-and-motif-formats-issue-49): every fixture is original, so no third-party license applies. | covered; **format layouts are from memory and unchecked against the tools** (see provenance) |
| Core stays free of runtime dependencies; network specs tagged and offline by default | `shard.yml` is unchanged. `bio-crystal/bio/motif` needs only the standard library and existing core files; XMS (libxml2) and the JASPAR REST client (`HTTP::Client`, `JSON`) are opt-in, with `selective_require_spec.cr` compiling each path alone. The REST specs use a `Fetcher` serving hand-written responses; the one live example uses `network_it` and is pending unless `BIO_NETWORK=1`. | covered; the live example has never been run |

Per-format capability:

| Format | Read | Write | Spec | Notes |
| --- | --- | --- | --- | --- |
| JASPAR (lettered `A [ ... ]` and headerless four-row) | yes | lettered layout | `formats_spec.cr` | id and name only; the sites layout is not supported |
| TRANSFAC `matrix.dat` entries | yes | yes | `formats_spec.cr` | `AC`, `ID`, and other two-letter codes kept as attributes; no TRANSFAC data was read |
| MEME minimal motif format and MEME reports (`Bio::Meme::MotifFile`) | yes | yes (minimal) | `formats_spec.cr`, `meme_spec.cr` | MAST hit lists are read by `Bio::Meme::Mast` (existing); custom alphabets not read |
| AlignACE | sites into a PFM | no | `formats_spec.cr` | layout from memory; hand-written fixture only |
| Cluster-Buster | yes | yes | `formats_spec.cr` | ACGT only |
| XMS (`bio-crystal/bio/motif/xms`) | yes | yes | `xms_spec.cr` | DNA only; libxml2; element names from memory |
| JASPAR REST (`bio-crystal/bio/motif/jaspar_rest`) | `matrix`, `search` | n/a | `jaspar_rest_spec.cr` | recorded-style responses are hand-written; live check tagged `network`, not run |

Applicable upstream test disposition (**deferred**): as for the structure and phylogeny work, the
upstream repositories were not pinned and their test directories were not read, so nothing here is
claimed from them. Candidates, by name only: Biopython's `Tests/test_motifs.py` and its `Tests/motifs/`
files, and BioPerl's `t/Matrix/` (`InstanceSite`, `ProtMatrix`, `SimpleMatrix`). Each needs a status
(`passed`, `adapted`, `unsupported`, `deferred`) and a reason once pinned. BioJava tests are not
consulted, as BioJava source must not be copied or translated.

Not implemented, recorded rather than hidden: the JASPAR sites layout and other JASPAR fields in
text files (the REST client reads collection, species, class, family, UniProt IDs), the Patser
threshold, p-values for hits, motif comparison and clustering, de novo discovery, a MAST/FIMO/TOMTOM
runner, and non-ACGT reverse strands. A hit's `-Infinity` and `NaN` scores are documented, not
hidden.

## Module coverage summary (Phase 1–6)

This table is the audit entry point. `Crystal examples` is the number of
examples each module's spec files contribute to `crystal spec --tag '~network'`
(2,670 in total). Reproduce the counts with:

```sh
crystal spec --tag '~network' --junit_output=./junit   # one XML per run
```

Status vocabulary (see `plan.md` §4):

- **adapted** — the upstream behavior is checked by a Crystal spec restated
  with original test data; `(partial)` marks cases still deferred or unsupported.
- **ported** — a new implementation with no applicable upstream test (the
  format or service is checked against original fixtures and its specification).
- **deferred** — planned, not implemented yet; not represented as ported.
- **replaced** — a new public API stands in for the BioRuby one.
- **skipped** — deliberately not ported.

| Phase | Module | Upstream BioRuby tests | Local API | Crystal examples | Status | Reason |
| --- | --- | --- | --- | --- | --- | --- |
| 1 (0.2.0) | Data tables | `test/unit/bio/data/test_na.rb`, `test_aa.rb`, `test_codontable.rb` | `Bio::NucleicAcid`, `Bio::AminoAcid`, `Bio::CodonTable` | 61 | adapted | Immutable lookup modules, not mutable `NAMES`/`WEIGHT`/`TABLES` hashes; tables follow NCBI `gc.prt` 4.6. [below](#data-tables) |
| 1 (0.2.0) | Sequence records and operations | `test/unit/bio/test_sequence.rb`, `sequence/test_na.rb`, `test_aa.rb`, `test_common.rb`, `test_compat.rb`, `test_ruby3.rb` | `Bio::Sequence`, `Bio::Sequence::NA`, `::AA`, `::Common` | 115 | adapted | `NA`/`AA` are immutable values, not `String` subclasses; no `!` methods or element assignment. [below](#sequence-operations) |
| 1 (0.2.0) | Quality scores and masking | `test/unit/bio/sequence/test_quality_score.rb`, `test_sequence_masker.rb` | `Bio::Sequence::QualityScore`, `QualityScoreType`, `SequenceMasker` | 46 | adapted | Scale modules convert single values; the scale is a record field, not a mixin. [below](#test_quality_scorerb) |
| 1 (0.2.0) | Output formats and adapters | (no upstream test) | `Bio::Sequence::Format`, `Bio::Sequence::Adapter` | 25 | ported | Explicit registration replaces `method_missing` formatter lookup; typed options. [below](#sequence-output-formats-and-adapters) |
| 1 (0.2.0) | Locations and coordinates | `test/unit/bio/test_location.rb` | `Bio::Locations`, `Bio::Location`, `Bio::Span`, `Bio::Strand`, `Bio::LocationError` | 78 | adapted | Zero-based half-open spans; `Locations` is a tree, not a flattened one-based list. [below](#test_locationrb) |
| 1 (0.2.0) | Features, links, and references | `test/unit/bio/test_feature.rb`, `sequence/test_dblink.rb`, `test_reference.rb` | `Bio::Feature`, `Feature::Qualifier`, `Bio::Sequence::DBLink`, `Bio::Reference`, `Reference::Style` | 73 | adapted (partial) | Immutable features (`with_qualifier`); `Bio::Features` not ported; citation formats escape their output; RD is unsupported. [below](#features-and-database-links), [references](#references-and-citation-formats) |
| 1 (0.2.0) | Genetic maps | `test/unit/bio/test_map.rb` | `Bio::Map::SimpleMap`, `::Marker`, `::Mapping`, `::ActsLikeMap`, `::ActsLikeMarker` | 20 | adapted | Typed mixins (wrong types fail to compile); positions are checked `Bio::Locations`; `Mapping#==` is identity. [below](#genetic-maps) |
| 2 (0.3.0) | FlatFile framework and detection | `test_flatfile.rb`, `io/flatfile/test_splitter.rb`, `test_buffer.rb`, `test_autodetection.rb` | `Bio::FlatFile`, `FlatFile::Reader`, `Splitter`, `Delimited`, `AutoDetect`, `Bio::FormatDetector`, `Bio::DB`, `Bio::NCBIDB`, `Bio::EMBLDB`, `Bio::KEGGDB` | 108 | adapted (partial) | No seeking; bounded-memory streaming; typed detection errors; `BufferedInputStream` deferred. [below](#flatfile-framework) |
| 2 (0.3.0) | FASTA | `test/unit/bio/db/test_fasta.rb`, `fasta/test_fasta_to_biosequence.rb`, `test_defline.rb`, `test_defline_misc.rb`, `test_qual.rb`, `test_format_qual.rb` | `Bio::Fasta::Reader`, `::Writer`, `::Formatter`, `Bio::FastaFormat`, `Bio::FastaDefline`, `Bio::FastaNumericFormat`, `Bio::Fasta::QualWriter` | 194 | adapted | Entries keep their raw header instead of rewriting it as BioRuby does. [below](#fasta) |
| 2 (0.3.0) | FASTQ | `test/unit/bio/db/test_fastq.rb` | `Bio::Fastq`, `Bio::Fastq::Reader`, `::Writer`, `::Splitter`, `::Encoding`, `::Formatter` | 137 | adapted | The encoding is an explicit reader option, never guessed or defaulted. [below](#fastq) |
| 2 (0.3.0) | GenBank and GenPept | `test/unit/bio/db/genbank/test_genbank.rb`, `test_genpept.rb`, `test_common.rb` | `Bio::GenBank`, `Bio::GenPept`, `Bio::GenBank::Locus`, `Bio::GenBank::Writer`, `Bio::RefSeq`, `Bio::DDBJ` | 122 | adapted | Eager parsing; missing fields are `nil`; qualifiers keep their text. [below](#genbank) |
| 2 (0.3.0) | EMBL and UniProtKB | `test/unit/bio/db/embl/test_embl.rb`, `test_embl_rel89.rb`, `test_embl_new_part.rb`, `test_embl_to_bioseq.rb`, `test_common.rb`, `test_uniprotkb*.rb`, `test_uniprot.rb` | `Bio::EMBL`, `Bio::EMBL::Writer`, `Bio::UniProtKB`, `Bio::SPTR`, `Bio::SwissProt`, `Bio::TrEMBL`, `Bio::UniProt` | 138 | adapted (partial) | UniProtKB is read-only; structured `CC` topic readers and evidence tags are deferred. [below](#embl-and-uniprotkb) |
| 3 (0.4.0) | GFF3 | `test/unit/bio/db/test_gff.rb` (GFF3 cases) | `Bio::GFF3::Reader`, `::Record`, `::Block`, `::Feature`, `::Attribute`, `::Target`, `::SequenceRegion`, `::Directive` | 83 | adapted (partial) | GFF1, GFF2, GTF, and the GFF3 writer are deferred. [below](#gff3) |
| 3 (0.4.0) | PDB | `test/unit/bio/db/pdb/test_pdb.rb` | `Bio::PDB`, `PDB::Record` and its record types, `::Model`, `::Chain`, `::Residue`, `::Heterogen`, `::Utils`, `::Coordinate`, `::ChemicalComponent` | 108 | adapted (partial) | Typed, immutable records and hierarchy; format 3.3 text columns; lazy parsing, fixed-width string types, and `finder` unsupported. [below](#pdb) |
| 3 (0.4.0) | Sanger chromatograms | `test/unit/bio/db/sanger_chromatogram/test_abif.rb`, `test_scf.rb` | `Bio::SangerChromatogram`, `Bio::Abif`, `Abif::Entry`, `Bio::Scf` | 46 | adapted | Immutable; read from bytes, a path, or an `IO`; bounds-checked with typed errors. [below](#sanger-chromatograms) |
| 3 (0.4.0) | LITDB | `test/unit/bio/db/test_litdb.rb` | `Bio::LITDB` | 13 | adapted | Missing fields are `nil`; the reference year is an `Int32`. [below](#litdb) |
| 3 (0.4.0) | KEGG flat-file framework | (no upstream test; `TestKEGGDB` is commented out) | `Bio::KEGG`, `KEGG::Entry`, `KEGG::Common` and its `*AsHash`/`References` mixins | 12 | ported | Explicit Crystal mixins checked at compile time; `///` streaming, detection by the `ENTRY` line, contextual errors. [below](#kegg-flat-file-framework) |
| 3 (0.4.0) | KEGG GENES | `test/unit/bio/db/kegg/test_genes.rb` | `Bio::KEGG::GENES` | 14 | adapted | `ENTRY` split at whitespace; missing lengths are `nil`. [below](#test_genesrb) |
| 3 (0.4.0) | KEGG GENOME | `test/unit/bio/db/kegg/test_genome.rb` | `Bio::KEGG::GENOME` | 7 | adapted | Statistics are `Int64`s, `nil` when absent. [below](#test_genomerb) |
| 3 (0.4.0) | KEGG ENZYME | `test/unit/bio/db/kegg/test_enzyme.rb` | `Bio::KEGG::ENZYME` | 6 | adapted | Lists of missing fields are empty. [below](#test_enzymerb) |
| 3 (0.4.0) | KEGG COMPOUND | `test/unit/bio/db/kegg/test_compound.rb` | `Bio::KEGG::COMPOUND` | 4 | adapted | `mass` is `nil` when absent; `EXACT_MASS` read too. [below](#test_compoundrb-and-test_drugrb) |
| 3 (0.4.0) | KEGG DRUG | `test/unit/bio/db/kegg/test_drug.rb` | `Bio::KEGG::DRUG` | 2 | adapted | As COMPOUND. [below](#test_compoundrb-and-test_drugrb) |
| 3 (0.4.0) | KEGG GLYCAN | `test/unit/bio/db/kegg/test_glycan.rb` | `Bio::KEGG::GLYCAN` | 3 | adapted | `mass` and `kcf` are `nil` when absent. [below](#test_glycanrb-and-test_reactionrb) |
| 3 (0.4.0) | KEGG REACTION | `test/unit/bio/db/kegg/test_reaction.rb` | `Bio::KEGG::REACTION` | 2 | adapted | `rpairs` values are tuples. [below](#test_glycanrb-and-test_reactionrb) |
| 3 (0.4.0) | KEGG ORTHOLOGY | `test/unit/bio/db/kegg/test_orthology.rb` | `Bio::KEGG::ORTHOLOGY` | 3 | adapted | References are `Bio::Reference`s with an `Int32` year. [below](#test_orthologyrb-test_pathwayrb-and-test_modulerb) |
| 3 (0.4.0) | KEGG PATHWAY | `test/unit/bio/db/kegg/test_pathway.rb` | `Bio::KEGG::PATHWAY` | 2 | adapted | Reference and organism maps restated on two original maps. [below](#test_orthologyrb-test_pathwayrb-and-test_modulerb) |
| 3 (0.4.0) | KEGG MODULE | `test/unit/bio/db/kegg/test_module.rb` | `Bio::KEGG::MODULE` | 1 | adapted | Same values and types. [below](#test_orthologyrb-test_pathwayrb-and-test_modulerb) |
| 3 (0.4.0) | KEGG BRITE | (no upstream test) | `Bio::KEGG::BRITE` | 1 | ported | Tagged fields only, as BioRuby's stub; BRITE htext hierarchies deferred. [below](#kegg-brite-and-expression) |
| 3 (0.4.0) | KEGG EXPRESSION | (no upstream test) | `Bio::KEGG::EXPRESSION` | 6 | ported | Immutable table; thresholds return exactly the ORFs beyond them; typed row errors. [below](#kegg-brite-and-expression) |
| 3 (0.4.0) | KEGG keggtab | (no upstream test) | — | 0 | deferred | `keggtab.rb` reads the retired DBGET `~/.kegg` table; not ported yet. |
| 3 (0.4.0) | KGML | `test/unit/bio/db/kegg/test_kgml.rb` | `Bio::KEGG::KGML` (separate require; libxml2 `XML::Reader`) | 14 | adapted (partial) | Immutable records: the `*Setter` cases do not apply; absent integers are `nil`. [below](#test_kgmlrb) |
| 3 (0.4.0) | GO legacy ontology | `test/unit/bio/db/test_go.rb` (`TestBioGOOntology`) | `Bio::GO::Ontology` | 5 | adapted | Relations are records, not a `Bio::Pathway`; further parents on a line are read. [below](#test_gorb) |
| 3 (0.4.0) | GO OBO 1.2/1.4 | (no upstream test; BioRuby has no OBO reader) | `Bio::GO::OBO`, `OBO::Reader`, `::Document`, `::Header`, `::Stanza`, `::Synonym`, `::TagValue` | 13 | ported | Streaming stanza reader per the OBO 1.4 syntax specification. [below](#go-obo) |
| 3 (0.4.0) | GO annotations (GAF) | `test/unit/bio/db/test_go.rb` (`TestGeneAssociation`) | `Bio::GO::GeneAssociation`, `::Reader` | 6 | adapted | GAF 2.x columns added; malformed lines raise. [below](#test_gorb) |
| 3 (0.4.0) | GO external2go | `test/unit/bio/db/test_go.rb` (`External2go`) | `Bio::GO::External2go`, `::Mapping` | 6 | adapted | Immutable list of records; invalid lines raise `Bio::ParseError`. [below](#test_gorb) |
| 3 (0.4.0) | PROSITE | `test/unit/bio/db/test_prosite.rb` | `Bio::PROSITE`, `PROSITE::PatternError`, `PROSITE::Splitter` | 15 | adapted | Statistics are tuples; `pa2re` validates patterns with column-precise errors. [below](#test_prositerb) |
| 3 (0.4.0) | AAindex (shared) | `test/unit/bio/db/test_aaindex.rb` (`TestAAindexConstant`, `TestAAindex`) | `Bio::AAindex` | 4 | adapted | `auto` raises `Bio::ParseError` for neither format. [below](#test_aaindexrb) |
| 3 (0.4.0) | AAindex1 | `test/unit/bio/db/test_aaindex.rb` (`TestAAindex1`) | `Bio::AAindex1` | 5 | adapted | `Char` keys, `Float64?` values (`NA` is `nil`); typed variants replace `index(type)`. [below](#test_aaindexrb) |
| 3 (0.4.0) | AAindex2 | `test/unit/bio/db/test_aaindex.rb` (`TestAAindex2`) | `Bio::AAindex2` | 4 | adapted (partial) | Matrix is rows of `Float64?`; Ruby `Matrix` algebra unsupported; `old_matrix` deferred. [below](#test_aaindexrb) |
| 3 (0.4.0) | REBASE | `test/unit/bio/db/test_rebase.rb` | `Bio::REBASE`, `REBASE::Enzyme` | 21 | adapted (partial) | Immutable typed records read from local EMBOSS files only; the YAML cache is unsupported. [below](#test_rebaserb) |
| 3 (0.4.0) | GEO SOFT | `test/unit/bio/db/test_soft.rb` | `Bio::SOFT`, `SOFT::Entity`, `::Table`, `::Row` | 22 | adapted | Entities instead of symbol-keyed hashes; explicit table boundaries; streaming; several platforms. [below](#test_softrb) |
| 3 (0.4.0) | NBRF/PIR | `test/unit/bio/db/test_nbrf.rb` | `Bio::NBRF` | 15 | adapted | `seq` is a `String`; wrong-kind conversions raise `ArgumentError`; detected ahead of FASTA. [below](#test_nbrfrb) |
| 3 (0.4.0) | DNAStar Lasergene | `test/unit/bio/db/test_lasergene.rb` | `Bio::Lasergene` | 9 | adapted | `naseq`/`aaseq` instead of a guessed sequence class; header line breaks kept; not detected. [below](#test_lasergenerb) |
| 3 (0.4.0) | TRANSFAC | (no upstream test; `test_autodetection.rb` `test_transfac`) | `Bio::TRANSFAC` and `::MATRIX`, `::SITE`, `::FACTOR`, `::CELL`, `::CLASS`, `::GENE` | 11 | ported | Parser only, on invented entries (TRANSFAC data is licensed); typed matrix; `.auto` picks the class. [below](#transfac) |
| 3 (0.4.0) | FANTOM | `test/unit/bio/db/test_fantom.rb` | — | 0 | skipped | Planned skip: the FANTOM DB web service it queries is gone. [below](#fantom) |
| 3 (0.4.0) | Trees and Newick | `test/unit/bio/test_tree.rb`, `test/unit/bio/db/test_newick.rb` | `Bio::Tree`, `Tree::Node`, `Tree::Edge`, `Bio::Newick::Reader/Writer`, `Bio::Newick.parse` | 145 | adapted (partial) | Immutable rooted tree; reshaping returns a new tree; Nexus is deferred. [below](#trees-and-newick) |
| 4 (0.5.0) | Multiple alignments | `test/unit/bio/test_alignment.rb` | `Bio::Alignment`, `Alignment::Row`, `::Site`, `::Names`, `::Format` | 157 | adapted (partial) | Immutable alignment; `!` mutators become new values; readers are Phase 5 (below). [below](#alignments) |
| 4 (0.5.0) | Pathways | `test/unit/bio/test_pathway.rb` | `Bio::Pathway`, `Bio::Relation` | 40 | adapted (partial) | Immutable typed graph; deterministic orders; `label` subgraphs unsupported; maximal cliques new. [below](#pathways-and-restriction-enzymes) |
| 4 (0.5.0) | Restriction enzymes | `test/unit/bio/util/test_restriction_enzyme.rb`, `test/unit/bio/util/restriction_enzyme/**/test_*.rb` | `Bio::RestrictionEnzyme`, `::DoubleStranded`, `::SingleStrand`, `::Analysis`, `::SequenceRange`, `::CalculatedCuts`, `::Fragments` | 98 | adapted (partial) | Enzymes from a local `Bio::REBASE`; reverse-strand sites cut; global cut symbol unsupported; internal integer lists replaced. [below](#pathways-and-restriction-enzymes) |
| 5 (0.6.0) | External programs | `test/unit/bio/test_command.rb`, `test/functional/bio/test_command.rb`, `test/network/bio/test_command.rb` | `Bio::Command`, `Command::Result`, `Command::Input`, `Bio::CommandError` | 43 | adapted (partial) | Argument arrays, never a shell; no shell-escaping, temp-dir, or HTTP helpers. [below](#external-programs) |
| 5 (0.6.0) | BLAST | `test/unit/bio/appl/blast/test_report.rb`, `test_blast.rb`, `test_ncbioptions.rb`, network tests | `Bio::Blast`, `Blast::Report`, `::Iteration`, `::Hit`, `::Hsp`, `::Reader`, `::TextReader`, `::TabularReader`, `::XMLReader`, `::Runner` | 110 | adapted (partial) | One model per layout; BLAST+ `Runner` replaces `blastall`; remote deferred. [below](#blast) |
| 5 (0.6.0) | RPS-BLAST, bl2seq, WU-BLAST | `test/unit/bio/appl/blast/test_rpsblast.rb`, `bl2seq/test_report.rb` (WU-BLAST: no upstream test) | `Bio::Blast::RPSBlast`, `::Bl2seq`, `::WUBlastReader`, `Format::WUBlast`, `Hsp#pvalue`/`#sum_n` | 19 | adapted (partial) | Extensions of the BLAST model; splitter internals replaced; WU-BLAST parser-only. [below](#secondary-search-and-alignment-reports) |
| 5 (0.6.0) | HMMER 2 | `test/unit/bio/appl/hmmer/test_report.rb` | `Bio::HMMER`, `HMMER::Report`, `::Hit`, `::Hsp`, `::TopHits`, `::Runner` | 26 | adapted (partial) | Typed fields replace hashes; `target_def`, `append_hsp`, constant frames not kept. [below](#secondary-search-and-alignment-reports) |
| 5 (0.6.0) | FASTA `-m 10` | `test/unit/bio/appl/test_fasta.rb` | `Bio::Fasta::Report`, `::Report::Hit`, `::Report::Side`, `Bio::Fasta::Runner` | 12 | adapted (partial) | Original `-m 10` fixture; option strings and GenomeNet unsupported. [below](#secondary-search-and-alignment-reports) |
| 5 (0.6.0) | Alignment readers and factories | `test/unit/bio/appl/clustalw/test_report.rb`, `mafft/test_report.rb` | `Bio::ClustalW::Report`, `Bio::Alignment::MultiFastaFormat`, `Bio::Alignment::Factory`, `Bio::ClustalW`, `Bio::MAFFT`, `::Report`, `Bio::Muscle`, `Bio::Probcons`, `Bio::Tcoffee` | 23 | adapted | Strict readers; factories on `Bio::Command` with reserved options. [below](#secondary-search-and-alignment-reports) |
| 5 (0.6.0) | GCG MSF and sequences | `test/unit/bio/appl/gcg/test_msf.rb` (GCG sequences: no upstream test) | `Bio::GCG::Msf`, `Bio::GCG::Seq`, `Bio::GCG.checksum` | 11 | adapted | Strict readers; checksums reported, not enforced; `to_gcg` byte-identical to BioRuby. [below](#secondary-search-and-alignment-reports) |
| 5 (0.6.0) | BLAT (PSL) | (no upstream test) | `Bio::Blat::Report`, `::Hit`, `::Block`, `::SeqDesc` | 9 | ported | Original PSL fixtures; zero-based block spans; UCSC scoring. [below](#secondary-search-and-alignment-reports) |
| 5 (0.6.0) | sim4 | `test/unit/bio/appl/sim4/test_report.rb` | `Bio::Sim4::Report`, `::Hit`, `::SegmentPair`, `::Segment`, `::SeqDesc`, `::Runner` | 14 | adapted | `nil` for missing positions (BioRuby `0`); `Float64` identities. [below](#secondary-search-and-alignment-reports) |
| 5 (0.6.0) | Spidey | (no upstream test) | `Bio::Spidey::Report`, `::Hit`, `::SegmentPair`, `::Segment`, `::SeqDesc` | 7 | ported | Original fixture; parser-only (Spidey is retired). [below](#secondary-search-and-alignment-reports) |
| 5 (0.7.0) | PAML | `test_codeml.rb`, `codeml/test_rates.rb`, `codeml/test_report.rb`, `test_report_single.rb` | `Bio::PAML::Control`, `::Codeml`, `::Baseml`, `::Yn00`, `::Rates`, `::Report`, `::Model`, sites | 63 | adapted | Typed values and checked control files; baseml and yn00 reports are new. [below](#paml) |
| 5 (0.7.0) | PHYLIP | (no upstream test) | `Bio::Phylip::PhylipFormat`, `::AlignmentReader`, `::DistanceMatrix`, `::DistanceMatrixReader` | 23 | ported | No upstream tests; checked against PHYLIP 3.697 output. [below](#phylip) |
| 5 (0.7.0) | MEME and MAST | `meme/test_motif.rb`, `mast/test_report.rb`, `test_mast.rb` | `Bio::Meme::MotifFile`, `::Motif`, `::Site`, `::Mast`, `::Mast::Report`, `::Mast::Hit` | 26 | adapted | `Bio::Meme::Motif` is a MEME motif (BioRuby's was a MAST hit); MEME reader is new. [below](#meme-and-mast) |
| 5 (0.7.0) | EMBOSS | (no upstream test) | `Bio::EMBOSS`, `EMBOSS::PairwiseReport` | 20 | ported | No upstream tests; argument arrays and typed errors; pairwise parser is new. [below](#emboss) |
| 6 (0.8.0) | NCBI E-utilities | (no upstream test) | `Bio::NCBI::REST`, `::SearchResult`, `::DbInfo`, `::DocSum`, `::LinkSet`, `::History`, `::RateLimiter`, `::Transport` | 55 | ported | Typed results replace regexp scanning; shortcut modules not ported. [below](#ncbi-e-utilities-pubmed-and-medline) |
| 6 (0.8.0) | PubMed and MEDLINE | `test/network/bio/io/test_pubmed.rb`, `test/unit/bio/db/test_medline.rb` | `Bio::PubMed`, `Bio::MEDLINE`, `Bio::MEDLINE::Reader` | 32 | adapted (partial) | Deprecated `search`/`query`/`pmfetch` and class-method forms are unsupported. [below](#ncbi-e-utilities-pubmed-and-medline) |
| 6 (0.8.0) | Flat-file index | (no upstream test) | `Bio::FlatFileIndex` | 37 | ported | OBDA `flat/1` read/write; Berkeley DB backend skipped. [below](#flat-file-index) |
| 6 (0.8.0) | EBI Dbfetch and TogoWS | `test/network/bio/io/test_biofetch.rb`, `test/network/bio/io/test_togows.rb` | `Bio::Fetch::REST`, `Bio::TogoWS::REST` | 6 | adapted (partial) | Entry retrieval only; dynamic metadata/OBDA registry and retired endpoints are omitted. Recorded fixtures and live checks in [`services_spec.cr`](../spec/bio/services_spec.cr). |
| 6 (0.8.0) | blastdbcmd | `test/unit/bio/appl/blast/test_fastacmd.rb` | `Bio::BlastDB::Cmd` | 2 | replaced | Uses argument arrays via `Bio::Command`; no legacy fastacmd emulation. |
| All | Benchmarks and provenance | (no upstream benchmark or test) | `bench/`, `spec/fixture_provenance_spec.cr` | 20 | ported | Original corpus generators and provenance checks. [below](#benchmarks) |
| All | Selective requires | (no upstream test) | `bio-crystal/<module>` entry points | 77 | ported | Each module compiles with only its own `require`. |
| All | Package and spec helpers | (no upstream test) | `Bio`, `Bio::VERSION`, `spec/spec_helper.cr` | 12 | ported | Version/re-exports and the helper suite. |
| | **Total** | | | **2,670** | 0 failures, 1 pending | Pending: local-BLAST+ example, off by default. |

## FASTA

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| `test/unit/bio/db/test_fasta.rb` | FASTA record parsing, IDs, definitions, sequence extraction, record boundaries | adapted (partial) | [`reader_spec.cr`](../spec/bio/db/fasta/reader_spec.cr) "BioRuby header and sequence semantics"; per-case status [below](#testfastarb). |
| `test/unit/bio/db/fasta/test_fasta_to_biosequence.rb` | Conversion to sequence model | adapted (partial) | [`format_spec.cr`](../spec/bio/db/fasta/format_spec.cr) "#to_biosequence"; per-case status [below](#test_fasta_to_biosequencerb). |
| `test/unit/bio/test_sequence.rb` | `Bio::Sequence::NA`/`AA` construction, slicing, composition, complement, translation | adapted | See [Sequence operations](#sequence-operations). |
| `test/unit/bio/db/fasta/test_defline.rb` | Rich FASTA definition parsing | adapted | [`defline_spec.cr`](../spec/bio/db/fasta/defline_spec.cr); per-case status [below](#test_deflinerb-and-test_defline_miscrb). |
| `test/unit/bio/db/fasta/test_defline_misc.rb` | Additional definition variants (GI, multiple GI, Swiss-Prot, TrEMBL, KEGG, EMBL, plain) | adapted | As `test_defline.rb`. |
| `test/unit/bio/db/test_qual.rb` | `Bio::FastaNumericFormat` | adapted | [`qual_spec.cr`](../spec/bio/db/fasta/qual_spec.cr) "BioRuby QUAL semantics"; per-case status [below](#test_qualrb). |
| `test/unit/bio/io/test_flatfile.rb` | Generic flat-file streaming, including FASTA | adapted (partial) | [`flat_file_spec.cr`](../spec/bio/io/flat_file_spec.cr); per-case status [below](#test_flatfilerb). |
| `test/unit/bio/io/flatfile/test_splitter.rb` | Delimiter-based record splitting | adapted (partial) | [`splitter_spec.cr`](../spec/bio/io/flat_file/splitter_spec.cr); per-case status [below](#test_splitterrb). |
| `test/unit/bio/io/flatfile/test_buffer.rb` | Internal buffer behavior | adapted (partial) | [`buffer_spec.cr`](../spec/bio/io/flat_file/buffer_spec.cr); per-case status [below](#test_bufferrb). |
| `test/unit/bio/io/flatfile/test_autodetection.rb` | Format autodetection | adapted (partial) | FASTA and QUAL cases adapted in [`format_detector_spec.cr`](../spec/bio/format_detector_spec.cr); per-case status [below](#shared-contracts). |
| `test/unit/bio/db/fasta/test_format_qual.rb` | QUAL writer | adapted (partial) | [`qual_writer_spec.cr`](../spec/bio/db/fasta/qual_writer_spec.cr) "BioRuby layout"; per-case status [below](#test_format_qualrb). |
| `test/unit/bio/appl/test_fasta.rb` | External FASTA application | unsupported | External application integration belongs in an optional shard. |
| `test/functional/bio/appl/test_fasta.rb` | External FASTA application | unsupported | Requires external tools; core shard remains dependency-free. |
| `test/unit/bio/io/test_fastacmd.rb` | `fastacmd` process client | unsupported | Requires an external tool; an optional integration can track this later. |

### `test_fasta.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestFastaFirstName` (all six) | adapted | `first_name` is `Bio::Sequence#entry_id`. An empty header gives `nil`, not `""`. |
| `test_entry_id`, `test_definition` (KEGG locus header) | adapted | Entry ID is the first word; definition is the whole header. |
| `test_seq`, `test_length`, `test_naseq`, `test_nalen` sequence values | adapted | Wrapped lines are joined; residue case is preserved. |
| `test_entry_id` (`gi\|…` header) | adapted | `Bio::FastaFormat#entry_id` stays the first word, as in `Bio::Fasta::Reader`; BioRuby's value (`gi\|55416189`) is `#identifiers.entry_id` ([`format_spec.cr`](../spec/bio/db/fasta/format_spec.cr) "header identifiers"). |
| `test_identifiers`, `test_gi`, `test_accession(s)`, `test_acc_version`, `test_locus` (GI, Swiss-Prot, KEGG headers) | adapted | `Bio::FastaFormat#identifiers` is a `Bio::FastaDefline`; `#gi`, `#accession`, `#accessions`, `#acc_version`, `#locus` read from it ([`format_spec.cr`](../spec/bio/db/fasta/format_spec.cr) "header identifiers", [`defline_spec.cr`](../spec/bio/db/fasta/defline_spec.cr)). |
| `test_first_name` | adapted | `first_name` is `entry_id` (see `TestFastaFirstName`). |
| `test_naseq_class`, `test_aaseq`, `test_aalen` | adapted | [`reader_spec.cr`](../spec/bio/db/fasta/reader_spec.cr) "gives the residues as NA or AA": the reader yields `Bio::Sequence`, and `#na`/`#aa` give the typed residues. |
| `test_entry`, `test_data`, `test_entry_overrun` | unsupported | Entries do not keep their raw text; `Bio::FlatFile::Reader#entry_raw` gives the text of the entry read last. Overrun is a BioRuby splitter detail. |
| `test_query` | unsupported | Runs an external search through a factory; external applications belong in an optional shard. |
| `test_delimiter` (`DELIMITER`, `RS`) | adapted | `Bio::FastaFormat.flat_file_splitter` cuts at lines starting with `>` instead of a delimiter constant; [`format_spec.cr`](../spec/bio/db/fasta/format_spec.cr) reads the fixtures and long wrapped records through it. |

### `test_fasta_to_biosequence.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_seq` | adapted | The reader yields the sequence directly. |
| No-accession `test_entry_id`, `test_definition` | adapted | Same first-word and whole-header rules. |
| Locus `test_entry_id`, `test_definition` | adapted | Same rules; double spaces in the definition are kept. |
| GI and multi-accession `test_entry_id`, `test_definition` | unsupported (by design) | BioRuby replaces `entry_id` with the first accession and `definition` with the text after the IDs, so writing the record drops the rest of the header. Here both stay as read, so FASTA round trips keep the header; the accessions go to `primary_accession` and `secondary_accessions`, and the stripped text is `#identifiers.description`. |
| GI and multi-accession `primary_accession`, `secondary_accessions`, `other_seqids` | adapted | [`format_spec.cr`](../spec/bio/db/fasta/format_spec.cr) "#to_biosequence"; the results match BioRuby's for 18 original headers. |
| No-accession and locus `primary_accession`, no-accession `secondary_accessions`/`other_seqids` | adapted, with a difference | Without an accession, `primary_accession` stays `nil` (BioRuby: the entry ID), so such records equal `Bio::Fasta::Reader`'s; lists are empty, not `nil`. |

### `test_defline.rb` and `test_defline_misc.rb`

The specs use original headers for each variant the upstream tests cover (GI with EMBL,
multiple Ctrl-A deflines with Swiss-Prot/PIR/GenBank, GI with Swiss-Prot, KEGG colon IDs with
EC numbers, EMBL colon IDs, plain words, Swiss-Prot, TrEMBL) plus PDB, `lcl`, `gnl`, RefSeq,
uncontrolled IDs, and a locus. Their expected values were produced by running BioRuby's
`Bio::FastaDefline` at the pinned commit on those headers.

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_entry_id`, `test_to_s`, `test_description`, `test_descriptions`, `test_list_ids` | adapted | Same results ("agrees with BioRuby"). An empty header gives a `nil` entry ID. |
| `test_id_strings`, `test_words` (including `words(true)`) | adapted | Same results, duplicates included. |
| `test_get`, `test_get_by_type`, `test_get_all_by_type` (with types) | adapted | Same results ("BioRuby lookups"). |
| `test_get_all_by_type` with no types (misc tests, `[]`) | unsupported | `get_all_by_type` takes at least one type; a call without one does not compile. |
| `test_gi`, `test_acc_version`, `test_locus`, `test_accession`, `test_accessions` | adapted | Same results for these headers. `accessions` has no duplicates and also reads ENA headers and a versioned accession given as the first word ("beyond BioRuby"). |
| `test_method_missing`, `test_sp`, `test_tr`, `test_emb` (`defline.sp`, ...) | adapted | `get("sp")`; Crystal has no `method_missing`. |
| `assert_raise(RuntimeError) { @sce.accesions }` (misspelled methods) | unsupported | Unknown methods fail to compile. |

### `test_qual.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_entry_id`, `test_definition`, `test_data`, `test_length`, `test_each`, `test_arg` | adapted | `entry_id`, `definition`, `data` (a read-only `Slice(Int32)`), `size`, `each`, `[]`, `[]?`. |
| `test_to_biosequence` | adapted | A scores-only `Bio::Sequence`: `seq` `""`, the scores, and no `quality_score_type`. |
| `test_entry` | unsupported | As for `test_fasta.rb`: entries do not keep raw text. |

### `test_format_qual.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `Fasta_numeric#test_output`, `_width_35`, `_width_nil` | adapted | Lines of at most *width* characters; `nil` writes one line. `width: 0` raises (BioRuby: one score per line). |
| `Qual#test_output`, `_width45`, `_with_converting_score_solexa2phred`, `_phred2solexa` | adapted | `:qual` converts to Phred; `QualWriter.new(io, quality_score_type: :solexa)` converts to Solexa. Scores with no `quality_score_type` are written unchanged instead of being taken as Phred. |
| `test_output_after_truncating_sequence`, `_after_adding_sequence`, `_with_default_score` | unsupported | A record holds one score per residue, so scores never need truncating or padding. |
| `test_output_from_error_probabilities` and the probability cases | unsupported | Records hold scores, not settable error probabilities. |
| "Modifying the sequence does not affect the output" | adapted | Records are immutable. |

## FASTQ

Read at the pinned BioRuby commit; no test source copied. The 51 example files of Cock et al.
(2010) that the upstream test reads are imported byte for byte (see
[`provenance.md`](provenance.md)); expected scores are computed from the published offsets, not
copied from the test.

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| `test/unit/bio/db/test_fastq.rb` | `Bio::Fastq` parsing, variants, validation, conversion, output, masking | adapted | [`reference_files_spec.cr`](../spec/bio/db/fastq/reference_files_spec.cr) reads every file; per-case status below. |
| `test/unit/bio/db/fastq/test_fastq_to_biosequence.rb`, `test_format_fastq.rb` | — | no upstream test | Not present at the pinned commit; the adapter and writer are exercised through `test_fastq.rb` and [`writer_spec.cr`](../spec/bio/db/fastq/writer_spec.cr). |

### `test_fastq.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestFastq_longreads_original_sanger#test_definition`, `test_entry_id`, `test_sequence_string`, `test_seq`, `test_quality_string` | adapted | `Bio::Fastq#definition`, `#entry_id`, `#seq`, `#quality_string`; the reader gives the same fields as `Bio::Sequence`. Wrapped lines are joined; titles over 80 characters and mixed case are kept. |
| `test_naseq`, `test_nalen` | adapted | `to_biosequence.na` and `#size`; residues are never typed by guessing. |
| `test_quality_scores`, `test_error_probabilities` | adapted | Decoded with the encoding passed to the reader, checked against `char - 33` for every record of `longreads_as_sanger` and against `Bio::Sequence::QualityScore.error_probabilities`. |
| `test_to_s` | adapted | `Bio::Fastq#to_s` writes the four-line form with a bare `+` and the quality characters as read. |
| `test_to_biosequence` | adapted | `entry_id`, `definition`, `seq`, `quality_scores`, and `quality_score_type` (`Phred`). Entries read without an encoding raise `ArgumentError` instead of defaulting to Sanger. |
| `test_to_biosequence_and_output` | adapted | Writing each original in each variant gives the matching `*_as_*.fastq` file byte for byte (21 conversions, unwrapped, bare `+`). |
| `test_roundtrip` | adapted | `to_fastq(:sanger, width: 80, repeat_title: true)` reproduces each raw `longreads` entry byte for byte and parses back to an equal entry. |
| `test_validate_format`, `test_validate_format_with_array` (valid files) | adapted | There is no separate validation pass: parsing validates, so every valid file reads without error in its own variant. |
| `TestFastq_{sanger,solexa,illumina}_full_range#test_validate_format`, `test_quality_scores_as_*`, `test_error_probabilities_as_*` | adapted | Each `*_as_*` file reads in its variant to the original's scores converted and clamped; the full ranges (0–93, -5–62, 0–62, both orders) decode exactly. Files that a variant cannot hold raise `Bio::ParseError` naming the range. |
| `TestFastq_error_*#test_validate_format` (all 18 upstream classes) | adapted | Each file raises `Bio::ParseError` in every variant after its valid records, with the line, byte offset, and entry ID, through `Reader` and `Bio::FlatFile`. BioRuby collects every problem of an entry into an array; parsing raises at the first. Its error classes map to messages: `Seq_char`/`Qual_char` to "Invalid sequence/quality character", `Long_qual`/`Short_qual` to "N quality characters for M residues" or "Record ends with ...", `Diff_ids` to "'+' line ... does not repeat the title", `No_qual` to "Record ends before its '+' line". |
| `error_trunc_in_title`, `error_trunc_in_seq`, `error_trunc_in_plus`, `error_trunc_in_qual` | adapted | Files without an upstream test class; checked like the others. |
| `TestFastq_error_no_qual` | adapted | BioRuby reports `Long_qual` twice then `Short_qual`. Here the first record already fails: its quality field runs into the next title, so the quality is longer than the sequence. |
| `TestFastq_mask` (all five) | adapted | `Bio::Sequence#mask_with_quality_score` on the first `wrapping` read with `'n'`, `'x'`, `""`, and `"-*-"`, against masks computed from its scores, and `Bio::Fastq#mask(20)` (default `'n'`), which is `to_biosequence.mask_with_quality_score` as in BioRuby. |
| `Bio::Fastq#format=`, `nil` format defaulting to Sanger | unsupported | The variant is a required reader option (`encoding:`) or set with `#with_encoding`; it is never defaulted or guessed. |

### FASTQ boundary specs

[`reader_spec.cr`](../spec/bio/db/fastq/reader_spec.cr) covers empty and blank input, records
without residues, a bare `@`, repeated titles, wrapped lines and quality lines starting with `@`
or `+`, CRLF, a last line without a newline, every input chunk size, lines longer than the
buffer, each encoding's full range and the character just below it, the same characters in
each encoding, no encoding carried between records, each malformed boundary (missing `+`,
truncation at every field, quality longer or shorter, a new record before `+`) with its line,
offset, and entry ID, invalid bytes on wrapped lines, and each lenient recovery and the cases
that still raise. [`writer_spec.cr`](../spec/bio/db/fastq/writer_spec.cr) covers titles,
wrapping, repeated titles, empty records, scale conversion, clamping at both ends, and records
that raise before any byte is written. [`fastq_spec.cr`](../spec/bio/db/fastq/fastq_spec.cr)
covers entries with and without an encoding, `#with_encoding` errors, the splitter's
structural and size limits, positions in the whole input, gzip, and `.auto`.
[`round_trip_spec.cr`](../spec/bio/db/fastq/round_trip_spec.cr) covers parse → write → parse
at every width with and without repeated titles, layout normalization, byte stability, a
read/filter/write workflow, and bounded heap growth over a 64 MiB stream through `Reader` and
through `Bio::FlatFile`.

## GenBank

Read at the pinned BioRuby commit; no test source copied. The two records the upstream tests
read (`SCU49845.gb`, `CAA35997.gp`) are imported byte for byte (see
[`provenance.md`](provenance.md)); expected values are restated from the records themselves, and
the `/translation` values are checked by translating the parsed CDS rather than copied.

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| `test/unit/bio/db/genbank/test_genbank.rb` | `Bio::GenBank` LOCUS, features, sequence, conversion | adapted | [`genbank_spec.cr`](../spec/bio/db/genbank/genbank_spec.cr) "BioRuby test_genbank.rb"; per-case status below. |
| `test/unit/bio/db/genbank/test_genpept.rb` | `Bio::GenPept` LOCUS, sequence, `DBSOURCE` | adapted | [`genbank_spec.cr`](../spec/bio/db/genbank/genbank_spec.cr) "BioRuby test_genpept.rb"; per-case status below. |
| `test/unit/bio/db/genbank/test_common.rb` | `Bio::NCBIDB::Common` fields | adapted | [`genbank_spec.cr`](../spec/bio/db/genbank/genbank_spec.cr) "BioRuby test_common.rb"; per-case status [below](#genbanktest_commonrb). |
| `lib/bio/db/genbank/genbank_to_biosequence.rb`, `format_genbank.rb` | Conversion and writer | no upstream test | Exercised through `test_genbank.rb#test_to_biosequence`; the writer has [`writer_spec.cr`](../spec/bio/db/genbank/writer_spec.cr) and [`round_trip_spec.cr`](../spec/bio/db/genbank/round_trip_spec.cr). |
| `lib/bio/db/genbank/refseq.rb`, `ddbj.rb` | Deprecated subclasses | adapted | `Bio::RefSeq` and `Bio::DDBJ` are aliases of `Bio::GenBank`; no upstream tests. |
| `test/unit/bio/io/test_flatfile.rb` `Bio::FlatFile.open(Bio::GenBank)` without a file | Argument errors | unsupported | A missing argument is a compile error in Crystal, not `ArgumentError`. |
| `test/network/bio/io/test_togows.rb` (GenBank via TogoWS) | Remote fetch | deferred | TogoWS client is Phase 6; network specs stay tagged `network`. |
| `test/data/refseq/nm_126355.entret` | RefSeq sample data | not imported | No upstream test reads it; the RefSeq namespace is checked with original text. |

### `test_genbank.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_locus_class`, `test_locus_circular`, `test_locus_date`, `test_locus_division`, `test_locus_entry_id`, `test_locus_length`, `test_locus_natype`, `test_locus_strand` (both LOCUS layouts) | adapted | `Bio::GenBank::Locus` is read word by word, so the release-126 layout reads the same. A missing strandedness is `nil` (BioRuby: `""`). |
| `test_entry_id`, `test_length`, `test_circular`, `test_division`, `test_date`, `test_strand`, `test_natype` | adapted | Same forwarding methods. |
| `test_each_cds_feature`, `test_each_cds_qualifiers` | adapted | Qualifier names and values in order. Values are all `String`s: `/codon_start` is `"3"`, not `3`, and `quoted?` records that it was bare. |
| `test_each_gene` | adapted | Positions and qualifiers. |
| `test_basecount` | adapted | Empty `Hash` for a record without `BASE COUNT`. |
| `test_seq`, `test_seq_len` | adapted | Compared with the fixture's ORIGIN lines read without the parser; `#seq` is a `String` and `#naseq` the `Bio::Sequence::NA`. |
| `test_date_modified` | adapted | The date stays text (`"23-MAR-2010"`), as `Bio::Sequence` keeps dates; BioRuby returns a `Date`. |
| `test_classification`, `test_strandedness` | adapted | `strandedness` is `nil` or a `Bio::Sequence::Strandedness`. |
| `test_to_biosequence` | adapted | Every field, including both references and all nine features. Differences: `comments` is `nil` (BioRuby `""`); missing reference fields are `nil` (BioRuby `""`), `year` is an `Int32`, and `comments` an empty list. |

### `test_genpept.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_locus`, `test_entry_id`, `test_length`, `test_circular`, `test_division`, `test_date` | adapted | `Bio::GenPept` uses `Bio::GenBank::Locus`; `unit` is `"aa"`. |
| `test_seq`, `test_seq_len` | adapted | `#seq` keeps the record's lower case; `#aaseq` gives BioRuby's upper-case `Bio::Sequence::AA`. |
| `test_dbsource` | adapted | `"embl accession X51700.1"`: the tag column is removed, as for other fields (BioRuby returns the raw line). |

### `genbank/test_common.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_definition`, `test_accessions`, `test_accession`, `test_versions`, `test_version`, `test_acc_version`, `test_gi`, `test_gi_without_gi_number` | adapted | Same values; `#gi` is `nil` without a GI number. |
| `test_nid`, `test_segment`, `test_keywords`, `test_comment`, `test_origin`, `test_contig` (absent) | adapted | Absent fields are `nil` (BioRuby: `""`); `#keywords` is empty. |
| `test_dblink` | adapted | `#dblink` groups identifiers by database as BioRuby does; `#dblinks` gives one `DBLink` each. |
| `test_source`, `test_common_name`, `test_organism`, `test_taxonomy` | adapted | All three source patterns; a missing taxonomy is `nil`. |
| `test_references` | adapted | All fields of the restated reference and a JOURNAL-only reference. BioRuby's block form is `references.each`. |
| `test_features` | adapted | The wrapped `/translation` is joined without spaces. |
| `test_contig` | adapted | Wrapped `CONTIG` lines are joined without whitespace. |
| `test_locus` | no upstream assertions | Empty upstream. |

### GenBank boundary specs

[`reader_spec.cr`](../spec/bio/db/genbank/reader_spec.cr) covers every field wrapped over
several lines (DEFINITION, ACCESSION, DBLINK items, KEYWORDS, a long ORGANISM, every REFERENCE
subfield, COMMENT with indentation, locations, quoted values with `""`, `/` at the start of a
continuation line, empty values, unquoted values, flags, `/translation`); LOCUS variants
(optional fields, long names, lengths past `Int32`, `rc`) and malformed ones; each malformed
feature-table case (bad indentation, qualifier before a key, missing location, bad names,
unclosed quote at a key or the end, text after a quote, stray lines) with its line, byte offset,
and entry ID; missing or repeated LOCUS, bad REFERENCE and DBLINK lines, wrong or missing
sequence positions, invalid residues, a LOCUS length mismatch, and CONTIG records; CRLF
offsets; every lenient recovery; boundary coordinates (first and last residue, origin-crossing
site, complement with fuzzy ends, a position past the end); multi-record streaming with
positions in the whole input, every chunk size, gzip, a missing terminator, and detection.
[`writer_spec.cr`](../spec/bio/db/genbank/writer_spec.cr) covers the full layout byte for byte,
GenPept output, 79-column wrapping, each qualifier wrapping rule, molecule-type mapping, DBLINK
grouping, and every record that raises before writing.
[`round_trip_spec.cr`](../spec/bio/db/genbank/round_trip_spec.cr) covers a record holding every
preserved field, both fixtures (stable bytes on rewriting), feature tables element by element,
locations after a round trip, multi-record files, rewrapped input, and bounded heap growth over
a 32 MiB stream read through `Bio::FlatFile` and written back.

## EMBL and UniProtKB

Read at the pinned BioRuby commit; no test source copied. The two EMBL records and the three CC
BY 4.0 UniProtKB records the upstream tests read are imported byte for byte (see
[`provenance.md`](provenance.md)); expected values are restated from the records themselves.
`p53_human.uniprot` is not imported (its notice forbids modification), so the cases that read it
are restated with an original entry in the same layout.

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| `test/unit/bio/db/embl/test_embl.rb` | `Bio::EMBL`, layout before release 87 | adapted | [`embl_spec.cr`](../spec/bio/db/embl/embl_spec.cr) "BioRuby test_embl.rb"; per-case status below. |
| `test/unit/bio/db/embl/test_embl_rel89.rb` | `Bio::EMBL`, current layout | adapted | [`embl_spec.cr`](../spec/bio/db/embl/embl_spec.cr) "BioRuby test_embl_rel89.rb"; as `test_embl.rb`. |
| `test/unit/bio/db/embl/test_embl_new_part.rb` | `PR`, `CO`, `RG` lines | adapted | [`embl_spec.cr`](../spec/bio/db/embl/embl_spec.cr) "BioRuby test_embl_new_part.rb", restated with original text. An absent `CO` is `nil` (BioRuby `""`). |
| `test/unit/bio/db/embl/test_embl_to_bioseq.rb` | Conversion and `output(:embl)` round trip | adapted | [`embl_spec.cr`](../spec/bio/db/embl/embl_spec.cr) "BioRuby test_embl_to_bioseq.rb"; per-case status below. |
| `test/unit/bio/db/embl/test_common.rb` | `Bio::EMBLDB::Common` methods | adapted | `TestEMBLCommon` checks that methods exist, which compilation does; `TestEMBLAPI#test_ac`/`test_accessions` in "BioRuby test_common.rb", restated. |
| `test/unit/bio/db/embl/test_uniprotkb_P03589.rb`, `test_uniprotkb_P28907.rb`, `test_uniprotkb_P49144.rb` | `Bio::UniProtKB` on current records | adapted (partial) | [`uniprotkb_spec.cr`](../spec/bio/db/embl/uniprotkb_spec.cr); per-case status below. |
| `test/unit/bio/db/embl/test_uniprotkb.rb` | `Bio::UniProtKB` on `p53_human.uniprot` (old layout), comment topics, release-specific line formats | adapted (partial) | Restated with an original old-layout entry ("BioRuby test_uniprotkb.rb and test_uniprot.rb (old layout, restated)"); per-case status below. |
| `test/unit/bio/db/embl/test_uniprotkb_new_part.rb` | `ID` since release 9.0, `DE` since release 14.0, `WEB RESOURCE` | adapted (partial) | Restated with original text; `cc_web_resource` is unsupported (below). |
| `test/unit/bio/db/embl/test_uniprotkb_2023_format.rb` | Evidence tags, multi-token `RC`, new comment topics | adapted (partial) | Restated: evidence tags are removed from `GN`, `OX`, `RN`, and `DE` values; the tags as separate values and the parsed `RC` tokens are unsupported (below). Renamed topics read by name. |
| `test/unit/bio/db/embl/test_uniprot.rb` | `Bio::UniProt#gene_name` on `p53_human.uniprot` | adapted | Restated with the original old-layout entry; `Bio::UniProt` is an alias. |
| `lib/bio/db/embl/sptr.rb`, `swissprot.rb`, `trembl.rb`, `uniprot.rb` | Deprecated classes and aliases | adapted | `Bio::SPTR`, `Bio::SwissProt`, `Bio::TrEMBL`, and `Bio::UniProt` are aliases of `Bio::UniProtKB` ("aliases"); no deprecation warnings. |
| `lib/bio/db/embl/format_embl.rb` | EMBL writer | no upstream test | Exercised through `test_embl_to_bioseq.rb`; [`writer_spec.cr`](../spec/bio/db/embl/writer_spec.cr) and [`round_trip_spec.cr`](../spec/bio/db/embl/round_trip_spec.cr). |
| `test/network/bio/io/test_togows.rb` (EMBL and UniProt via TogoWS) | Remote fetch | deferred | TogoWS client is Phase 6; network specs stay tagged `network`. |

### `test_embl.rb` and `test_embl_rel89.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_id_line`, `test_id_line_*` | adapted | `#id_line` is a `Bio::EMBL::IdLine` struct, so the key form (`id_line('DIVISION')`) and its iterator are getters. `sequence_version` is an `Int32` (BioRuby `"1"`). |
| `test_entry`, `test_molecule`, `test_division`, `test_sequence_length` | adapted | Same aliases (`entry`, `entry_name`, `molecule`, `seqlen`). |
| `test_ac`, `test_accession`, `test_sv`, `test_version` | adapted | |
| `test_dt`, `test_dt_iterator`, `test_dt_created`, `test_dt_updated` | adapted | `#dt` is a `Hash`; dates and releases are also parsed (`date_created`, `release_modified`, `entry_version`). |
| `test_de`, `test_kw`, `test_oc` | adapted | |
| `test_os` | adapted | `#os` is one `Organism` (name and parenthesized names) instead of a list of hashes; an `OS` without parentheses has no common names. |
| `test_og` | adapted | `#organelle` is `nil` for no `OG` line (BioRuby `og` gives `[]`). |
| `test_ref`, `test_references` | adapted | References are `Bio::Reference`s, checked field by field. The raw `ref` hashes are not ported. |
| `test_dr` | adapted | `#dr` is an empty `Hash`. |
| `test_fh`, `test_ft`, `test_ft_iterator`, `test_ft_accessor`, `test_each_cds`, `test_each_gene` | adapted | Features are `Bio::Feature`s with every qualifier; `/translation` is joined and checked by translating the CDS. |
| `test_cc` | adapted | `#cc` is `nil` without `CC` lines (BioRuby `""`). |
| `test_sq`, `test_sq_get`, `test_seq` | adapted | `#sq` counts are `Int64`; `#seq` is a `String` and `#naseq`/`#ntseq` the `Bio::Sequence::NA`. |

### `test_embl_to_bioseq.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestEMBLToBioSequence` (all) | adapted | Every field, plus `data_class` and `id_namespace`. The upstream setup overwrites `@data['OS']`; here the record is read as is. `topology` is `Bio::Topology::Linear` (BioRuby `"linear"`); dates stay text (BioRuby `Date`); `entry_version` is an `Int32`. |
| `TestEMBLToBioSequenceRoundTrip` (all) | adapted | The converted record written with `output(:embl)` reads back equal in every field, and both fixtures write stably byte for byte ([`round_trip_spec.cr`](../spec/bio/db/embl/round_trip_spec.cr)). |

### UniProtKB records

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_id_line`, `test_id_line_*`, `test_entry`, `test_molecule`, `test_sequence_length` | adapted | `#id_line` is a `Bio::UniProtKB::IdLine`; the molecule type is `nil` after release 9.0. |
| `test_ac`, `test_accession` | adapted | |
| `test_dt`, `test_dt_created`, `test_dt_sequence`, `test_dt_annotation` | adapted | Same keys and text; the dates, versions, and (old layout) releases are also parsed. |
| `test_de`, `test_protein_name`, `test_synonyms`, `*_after_calling_de` | adapted | `#de` gives `ProteinName`s (category, `name=value` pairs, section) instead of nested arrays, and is empty for the old layout, whose `#definition` is the text. `protein_name` and `synonyms` give BioRuby's values. |
| `test_gn`, `test_gene_names`, `test_gene_name` | adapted | `#gn` gives `Gene` records. Old-layout `GN` (`A OR B AND C`) gives one gene per `AND` part, named by its first alternative (BioRuby: nested arrays). |
| `test_gn_uniprot_parser`, `test_gn_old_parser` | unsupported | Private upstream methods; `#gn` chooses the layout. |
| `test_os`, `test_os_access`, `test_os_access2` | adapted | `#os` is one `Organism`; names lose their parentheses (`"Human"`, BioRuby `"(Human)"`). `#species` is the whole text. |
| `test_og_1` ... `test_og_6` | adapted (partial) | `#organelle` keeps the `OG` text without its final `.`; BioRuby's split into a list of organelles and plasmids is not ported. |
| `test_oc`, `test_ox`, `test_kw` | adapted | |
| `test_oh` | adapted | `#oh` gives `Host` records (taxonomy ID, name). |
| `test_ref` | adapted | References are `Bio::Reference`s; `RP` is the `sequence_position` and `RC` the single comment. The raw `ref` hashes are not ported. |
| `test_dr`, `test_dr_with_key`, `test_dr_with_key_empty` | adapted | `#dr` groups `[id, secondary, ...]` by database; the keyed hashes (`'Accession'`, `'Version'`, ...) are not ported. |
| `test_cc` | adapted | `#cc` gives each topic's blocks, without the copyright notice. |
| `test_cc_database`, `test_cc_alternative_products`, `test_cc_mass_spectrometry`, `TestUniProtKB_CC` (all topics), `test_cc_web_resource`, `test_cc_catalytic_activity`, `test_cc_sequence_caution_*`, `test_CC_*` | unsupported | Structured readers of individual topics are not ported; `#cc(topic)` gives each block's text. Documented in `Bio::UniProtKB` "Not supported". |
| `test_ft` | adapted | Both `FT` layouts give `Bio::Feature`s; `ft(key)` hashes and `diff` are not ported. |
| `test_sq`, `test_sq_crc64`, `test_sq_mw`, `test_sq_len`, `test_seq` | adapted | `#sq_length`, `#molecular_weight`, `#crc64`; `#seq` is a `String` and `#aaseq` the `Bio::Sequence::AA`. |
| `TestUniProtKB_Ref` (`test_RN` ... `test_RL`), `test_multiple_RP_lines`, `test_RC_lines`, `test_RL_lines`, `test_DOI_in_RX_line`, `test_RG_line`, `test_RP_line`, `test_RL_line` | adapted (partial) | Restated in "old layout, restated": numbers, multi-line `RP`, `RX` with `MEDLINE`, `PubMed`, and `DOI`, two-line `RT`, `RG`. `RC` tokens as hashes are unsupported. |
| `test_GN_line`, `test_DR_PDB` | adapted | Restated with original text, including genes separated by `GN   and` and several `RG` lines. |
| `test_entry_name_format` | no upstream assertions | Empty upstream. |
| `test_alternative_products_with_ft`, `test_CC_interaction*`, `test_CC_rna_editing`, `test_CC_allergen`, `test_CC_biophysiochemical_properties` | unsupported | Structured topic readers (above). |
| Evidence tags as separate values (`RN_Evidence`, `NCBI_TaxID_Evidence`, `:evidence`, third `DE` item) | unsupported | Tags are removed from values; the text accessors keep them. |
| `hi` | unsupported | The `HI` line has no upstream test and is kept as text. |

### EMBL and UniProtKB boundary specs

[`reader_spec.cr`](../spec/bio/db/embl/reader_spec.cr) covers every field wrapped over several
lines (AC, DE, KW, OS, OC, RC, RT, RA, RL, locations, quoted values, `/translation`), `CC` empty
and indented lines, `DR` secondary text, `DT` releases and versions, both `ID` layouts with
`circular`, `XXX` placeholders, and lengths past `Int32`; each malformed `ID`, `DT`, reference,
`DR`, feature, `SQ`, and sequence line with its line, byte offset, and entry ID; wrong and
missing residue counts, invalid residues, both length mismatches, `CON` entries without `SQ`;
CRLF offsets; every lenient recovery; boundary coordinates; multi-record streaming with
positions in the whole input, every chunk size, gzip, a missing terminator, `max_entry_size`, and
detection. [`uniprotkb_spec.cr`](../spec/bio/db/embl/uniprotkb_spec.cr) covers both `ID`, `DT`,
`DE`, and `FT` layouts, `Includes`/`Contains`/`Flags`, evidence tags, multi-line `GN`, `OH`,
`RP`, and `RT`, repeated topics and the copyright notice, each malformed line in strict and
lenient mode, `ID`/`SQ` length mismatches, numbered sequence lines, and multi-record streaming.
[`writer_spec.cr`](../spec/bio/db/embl/writer_spec.cr) covers the full layout byte for byte,
`XXX` placeholders, base counts, `DT` variants, 80-column wrapping, `RG` consortia, and every
record that raises before writing. [`round_trip_spec.cr`](../spec/bio/db/embl/round_trip_spec.cr)
covers a record holding every preserved field, both fixtures (stable bytes on rewriting),
feature tables element by element, the documented lossy joins, GenBank → EMBL → GenBank,
multi-record files, rewrapped input, and bounded heap growth over a 32 MiB stream read through
`Bio::FlatFile` and written back.

## GFF3

Read at the pinned BioRuby commit; no test source or data copied. `test_gff.rb` builds its
records from inline text rather than fixture files; the GFF3 cases are restated in
[`bioruby_spec.cr`](../spec/bio/db/gff3/bioruby_spec.cr) with original records of the same shape
(escaped tags and values, multi-valued `Parent`, `Target`, `Gap`, an embedded FASTA tail), and
no fixture is imported. GFF2 and GTF are deferred, as is a GFF3 writer, so the cases that read
GFF2 or check `to_s`, escaping for output, or setters are not adapted.

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| `test/unit/bio/db/test_gff.rb` (`TestGFF3*`) | `Bio::GFF::GFF3` file, records, escaping, `Target`, sequence regions, directives | adapted (partial) | [`bioruby_spec.cr`](../spec/bio/db/gff3/bioruby_spec.cr); per-case status below. |
| `test/unit/bio/db/test_gff.rb` (`TestGFF`, `TestGFFRecord`, `TestGFFRecordConstruct`) | GFF version 1 | deferred | GFF1 and GFF2 are not read; `##gff-version 2` raises. |
| `test/unit/bio/db/test_gff.rb` (`TestGFF2`, `TestGFF2Record`, `TestGFF2RecordEmpty`, `TestGFF2ComplexAttributes`, `TestGFF2MetaData`) | GFF2 and GTF | deferred | As GFF1; kept for later coverage. |
| `lib/bio/db/gff.rb` (GFF3 writer, `Record#to_s`) | Writing GFF3 | deferred | No writer yet; records convert to `Bio::Feature` for the GenBank and EMBL writers instead. |

### `test_gff.rb` GFF3 cases

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestGFF3#test_const_version`, `test_gff_version` | adapted | `Bio::GFF3::VERSION` is `3`; `Reader#version` is the text of the line (`"3"`, `"3.1.26"`). |
| `TestGFF3#test_sequence_regions` | adapted | `Reader#sequence_regions`; coordinates are a zero-based `Bio::Span`. |
| `TestGFF3#test_records` | adapted | Records compared field by field; `.` source, score, and phase are `nil`, the strand a `Bio::Strand` (`.` is `Unstranded`, BioRuby `nil`), and `Parent=a,b` one `Attribute` with two values (BioRuby: two pairs). `Target` is also parsed into `#targets`; `Gap` stays text. |
| `TestGFF3#test_sequences` | adapted | `Reader#sequences` reads the `##FASTA` tail; the residues are compared directly instead of by SHA-1. |
| `TestGFF3#test_to_s` | deferred | GFF3 writer. |
| `TestGFF3Record#test_seqname` ... `test_frame`, `test_id` | adapted | `seqid`, `source`, `type`, `span` (zero-based; BioRuby one-based `start` and `end`), `score`, `strand`, `phase`. |
| `TestGFF3Record#test_attributes` | adapted | Escaped tags (`memo%3D...`) and values (`%3B`, `%25`, `%09`, `%2C`) unescape as upstream; the two `Target` values are also parsed, ids with escaped spaces and commas read whole. |
| `TestGFF3Record#test_to_s`, `test_to_s_attr_order_changed` | deferred | GFF3 writer; `sort_attributes_by_tag!` is a setter (records are immutable). |
| `TestGFF3RecordMisc#test_attributes_none` | adapted | An empty ninth column has no attributes. A line of eight columns raises in strict mode (GFF3 requires nine) and reads without attributes in lenient mode. |
| `TestGFF3RecordMisc#test_attributes_one`, `test_attributes_with_escaping`, `test_score`, `test_phase`, `test_id_set` (reading) | adapted | Values read as upstream; the setter halves are unsupported (records are immutable). |
| `TestGFF3RecordMisc#test_id_replace` | unsupported | `id=` setter; records are immutable. |
| `TestGFF3RecordMisc#test_id_multiple`, `test_id_multiple2` | adapted | Upstream notes two IDs are illegal; strict mode raises, lenient mode keeps both values and `id` is the first. Setting and writing are unsupported. |
| `TestGFF3RecordMisc#test_initialize_9` | adapted | `Record.new(seqid, type, span, source:, attributes:)`. |
| `TestGFF3RecordMisc#test_to_s_void` | unsupported | A record needs a seqid, type, and span; there is no empty record to write. |
| `TestGFF3RecordEscape#test_unescape` | adapted | `Bio::GFF3.unescape`; invalid escapes and non-UTF-8 results raise. |
| `TestGFF3RecordEscape#test_escape`, `test_escape_attribute`, `test_escape_seqid` | deferred | Escaping for output belongs to the writer. |
| `TestGFF3RecordTarget#test_parse`, `test_target_id`, `test_start`, `test_end`, `test_strand` | adapted | `Bio::GFF3::Target.parse` takes the unescaped value and reads fields from the end; a target without a strand is `Unstranded` (BioRuby `nil`). The all-`nil` target is unsupported: a `Target` needs an id and a span. |
| `TestGFF3RecordTarget#test_to_s` | deferred | GFF3 writer. |
| `TestGFF3RecordGap` (all) | deferred | `Gap` alignment processing (`process_sequences_*`, `new_from_sequences_*`) is not ported; the value is kept as text. |
| `TestGFF3SequenceRegion#test_parse`, `test_seqid`, `test_start`, `test_end` | adapted | `Bio::GFF3::SequenceRegion.parse`, seqid unescaped. The all-`nil` region raises (`##sequence-region` without fields is malformed). |
| `TestGFF3SequenceRegion#test_to_s` | deferred | GFF3 writer. |
| `TestGFF3MetaData#test_parse`, `test_directive`, `test_data` | adapted | `Bio::GFF3::Directive` (`name`, `data`). |

### GFF3 boundary specs

[`reader_spec.cr`](../spec/bio/db/gff3/reader_spec.cr) covers every column, `.` fields,
each strand symbol and phase, a `CDS` without a phase, score notations, coordinates past
`Int32`, one-base features, repeated tags and comma-separated values, empty values and extra
`;`, escapes in every column (tags, values, separators, UTF-8), reserved attributes
(`Derives_from`, `Is_circular`, `Dbxref`, `Gap`), `Target` ids with escaped spaces, every
directive and comment form, directives kept while streaming, empty input, CRLF and a last line
without a line break, every input chunk size, gzip and paths, closing, `max_line_size`, each
malformed column with its line, byte offset, and entry ID, unsupported versions in both modes,
every lenient recovery with its warning, detection, and bounded heap growth over a 24 MiB
stream. [`feature_spec.cr`](../spec/bio/db/gff3/feature_spec.cr) covers multi-line features
(phases kept per line, reverse-strand joins in biological order, mixed strands), several
parents, forward references, `Derives_from`, roots and children, `###` ending a block and its
references, lines sharing an `ID` across seqids or types, unresolved `Parent` and
`Derives_from` in strict and lenient mode, and conversion to `Bio::Feature`.
[`fasta_spec.cr`](../spec/bio/db/gff3/fasta_spec.cr) covers `##FASTA` and an implicit `>` start,
skipping unread feature lines (still checked), no FASTA section, features attached by seqid
and `Is_circular`, spliced and translated CDSs, FASTA errors with whole-file positions in
strict and lenient mode, every chunk size, and gzip.

## PDB

Read at the pinned BioRuby commit; no test source or data copied. `test_pdb.rb` builds its
records from inline lines taken from wwPDB entry 3INJ; the cases are restated in
[`structure_spec.cr`](../spec/bio/db/pdb/structure_spec.cr) and
[`record_spec.cr`](../spec/bio/db/pdb/record_spec.cr) on wwPDB entries 1CRN, 1UBQ, and 2MAG
(imported; see [`provenance.md`](provenance.md#wwpdb-entries)) and on original lines built
column by column. The expected geometry (centre, centre of gravity, distances, dihedrals) is
BioRuby 2.0.6's output on those entries, and every `ATOM`/`HETATM` line of the three entries is
checked to be written back byte for byte.

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| `test/unit/bio/db/pdb/test_pdb.rb` (`TestPDB`) | Entry fields, record queries, models | adapted | Per-case status [below](#test_pdbrb). |
| `test/unit/bio/db/pdb/test_pdb.rb` (`TestPDBRecord::Test*`) | Every record type's fields | adapted (partial) | One spec per record type; lazy parsing and BioRuby's `" "`/`""` blank values are unsupported. |
| `test/unit/bio/db/pdb/test_pdb.rb` (`TestDataType`) | Field type conversions | adapted (partial) | Integers, reals, lists, and specifications adapted; fixed-width padded strings unsupported. |
| `test/unit/bio/db/pdb/test_pdb.rb` (`TestResidue`, `TestHeterogen`, `TestChain`, `TestModel`) | Hierarchy | adapted | Built with constructors instead of `add*`; per-case status below. |
| `test/unit/bio/db/pdb/test_pdb.rb` (`TestUtils`, `Test*Finder`) | Geometry and iteration | adapted | Per-case status below. |
| (none) | `Bio::PDB::ChemicalComponent` | ported | No upstream test. BioRuby 2.0.6's class reads every line as a default record (its definitions are keyed by symbols but looked up by strings), so `entry_id` raises; [`chemical_component_spec.cr`](../spec/bio/db/pdb/chemical_component_spec.cr) checks the ported definitions on original entries. |
| `lib/bio/io/flatfile/indexer.rb` (`PDBChemicalComponentParser`), `Bio::FlatFile` PDB detection | Indexing and detection | deferred | `Bio::PDB` reads a whole file; it is not a `Bio::DB` entry. |

### `test_pdb.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestPDB#test_accession`, `test_entry_id`, `test_classification`, `test_definition`, `test_version`, `test_keywords`, `test_authors`, `test_inspect` | adapted | "reads the header fields" on 1CRN. `definition` is the whole two-line title: BioRuby reads text only to column 70 and gives `"...AT ATOMIC RESOLUTIO PENTAGON..."`. |
| `TestPDB#test_addModel`, `test_each`, `test_each_model`, `test_bracket` | adapted | `.new(models:)` builds a structure (no `addModel`); 2MAG's ten models; a file without coordinates has one empty model with a `nil` serial, as upstream. `#[]` raises `KeyError` for a missing model (`#[]?` gives `nil`). |
| `TestPDB#test_dbref`, `test_helix`, `test_ssbond`, `test_turn`, `test_sheet` | adapted | Typed record arrays; `helix(id)` and `turn(id)` take the ID as text (upstream's `helix(1)` is `nil` because the ID is a string). Sheets are groups of consecutive `SHEET` records, restated on original lines. |
| `TestPDB#test_jrnl`, `test_record` | adapted | `jrnl` and `record` give hashes by name; `jrnl(sub_record)` and `record(name)` one list. `#reference`, the citation as a `Bio::Reference`, is new. |
| `TestPDB#test_remark` | adapted | Restated with the same lines. `remark(1)` keeps the `REFERENCE` line: only a blank first line is dropped (BioRuby drops the first line whatever it is). Every number gives records; `remark_text` gives the text. |
| `TestPDB#test_seqres` | adapted | Protein and RNA chains as upstream; `seqres(chain_id)` takes text, so upstream's `seqres(7)` has no counterpart. Two-letter deoxynucleotide names (`DA`) read as bases (BioRuby gives a protein of `X`). |
| `TestPDB#test_to_s` | adapted | `to_s` writes each model's atoms, `TER`, heterogens, then `END`, as upstream; checked on 1CRN and 2MAG instead of 3INJ's lines. |
| `TestATOM`, `TestHETATM` (fields, `test_xyz`, `test_to_a`, `test_comparable`, `test_to_s`, `test_original_data`, `test_residue`, `test_sigatm`, `test_anisou`, `test_ter`) | adapted | "reads ATOM", "reads HETATM", "aligns atom names by element when writing". Blank fields are `nil` (BioRuby `" "` or `""`); `siguij` belongs to the atom. Atoms sort by serial but are equal only to themselves. |
| `TestATOM#test_do_parse`, `TestHETATM#test_do_parse` | unsupported | Records are parsed when read; there is no lazy parse. |
| `TestHEADER`, `TestOBSLTE`, `TestTITLE`, `TestCAVEAT`, `TestCOMPND`, `TestSOURCE`, `TestKEYWDS`, `TestEXPDTA`, `TestAUTHOR`, `TestREVDAT`, `TestSPRSDE` | adapted | "title section". Text runs to the format 3.3 columns (79 or 80); `OBSLTE` and `SPRSDE` read a ninth ID code. |
| `TestDBREF`, `TestSEQADV`, `TestSEQRES`, `TestMODRES`, `TestHET` (and `HETNAM`, `HETSYN`, `FORMUL`) | adapted | "primary structure section", "heterogen section". |
| `TestSHEET`, `TestLINK`, `TestHYDBND`, `TestSLTBRG`, `TestCISPEP`, `TestSITE` (and `HELIX`, `TURN`, `SSBOND`) | adapted | "secondary structure and connectivity sections". |
| `TestCRYST1`, `TestORIGX1`, `TestSCALE1`, `TestSCALE2`, `TestSCALE3`, `TestMTRIX1`, `TestMTRIX2`, `TestMTRIX3`, `TestTVECT` | adapted | "crystallographic and coordinate transformation section"; `ORIGX2`, `SCALE2`, `MTRIX2` and the others are types of their own with the first's fields. |
| `TestMODEL`, `TestSIGATM`, `TestANISOU`, `TestSIGUIJ`, `TestTER`, `TestENDMDL`, `TestCONECT`, `TestMASTER` | adapted | "coordinate section", "connectivity and bookkeeping sections". |
| `TestRemarkN`, `TestDefault`, `TestEnd` | adapted | Plus `REMARK 1` sub-records and `REMARK 2` in both the format 2.3 and 3.3 layouts, and `JRNL` sub-records (BioRuby reads the 3.3 `REMARK 2` line as `Remark2::Default`). |
| `TestDataType#test_pdb_integer`, `test_pdb_slist`, `test_pdb_list`, `test_specification_list`, `test_pdb_real`, `test_pdb_stringrj` | adapted | "field types". A specification without a colon is `{token, nil}`. |
| `TestDataType#test_pdb_string`, `test_pdb_lstring`, `test_pdb_date`, `test_pdb_idcode`, `test_pdb_resudue_name`, `test_pdb_symop`, `test_pdb_atom`, `test_pdb_achar`, `test_pdb_character`, `test_const_like_method` | unsupported | Text is stripped and `nil` when blank; the fixed-width padded forms (`Pdb_String[10]`) and the type modules are not ported. |
| `TestResidue#test_get_residue_id_from_atom`, `test_addAtom`, `test_square_bracket`, `test_each_atom`, `test_each`, `test_het_atom`, `test_to_s`, `test_inspect`, `test_sort`, `test_update_resudue_id` | adapted | Residues are built with their atoms (no `addAtom`; an atom of another residue raises). `#[]` raises `KeyError` for a missing atom. Insertion codes are text, not upstream's integers. The residue number is required, so a `nil` residue ID cannot arise. |
| `TestResidue#test_iCode`, `test_resSeq` | unsupported | Setters; residues are immutable. |
| `TestHeterogen` (all reading cases) | adapted | As `TestResidue`, with `HETATM` records; `iCode=` and `resSeq=` unsupported. |
| `TestChain#test_square_brace`, `test_comp`, `test_addResidue`, `test_addLigand`, `test_aaseq`, `test_atom_seq`, `test_each`, `test_each_residue`, `test_each_heterogen`, `test_get_heterogen_by_id`, `test_get_residue_by_id`, `test_inspect`, `test_to_s` | adapted | Chains are built with their residues and heterogens; the first of two residues with one ID is found, as upstream. |
| `TestChain#test_rehash`, `test_rehash_residues`, `test_rehash_heterogens`, `TestModel#test_rehash` | unsupported | Nothing changes after construction, so there is nothing to re-index. |
| `TestModel#test_square_brace`, `test_comp`, `test_addChain`, `test_each`, `test_each_chain`, `test_inspect`, `test_to_s` | adapted | Models are built with their chains; a model without a serial sorts first. `solvents` is the `HOH` heterogens, not a chain. |
| `TestUtils#test_geometricCentre`, `test_centreOfGravity`, `test_distance`, `test_dihedral_angle`, `test_rad2deg` | adapted | `geometric_centre` and `centre_of_gravity` on residues, models, and whole entries, matched to BioRuby's output; `distance` and `dihedral_angle` take atoms, coordinates, arrays, and tuples. The dihedral is also checked against the IUPAC `atan2` formula on random points and on cis, trans, and gauche geometry. |
| `TestModelFinder`, `TestChainFinder`, `TestResidueFinder`, `TestAtomFinder`, `TestHetatmFinder`, `TestHeterogenFinder` | adapted | "finders": the `find_*`, `each_*`, and list methods of every level. Upstream's cases extend plain `Array`s with the modules, which Crystal modules are not designed for; the specs use real structures. |
| `Utils#finder` | unsupported | Dispatch on a class argument; use `find_atom`, `find_residue`, `find_chain`, or `find_model`. |

### PDB boundary specs

[`structure_spec.cr`](../spec/bio/db/pdb/structure_spec.cr) covers model boundaries (coordinates
before the first `MODEL`, an empty model, coordinates after `ENDMDL`, no empty model after the
last, no coordinates at all), grouping by chain and residue ID with insertion codes, blank chain
IDs, residues revisited out of order, heterogens with the same ID as a residue, waters as
solvents, the attachment of `SIGATM`, `ANISOU`, `SIGUIJ` (only after an `ANISOU`), and `TER`,
hybrid-36 serial and residue numbers read and written, CRLF and CR line ends and skipped empty
lines with line numbers kept, parent links at every level, an object given to two parents,
centre-of-gravity elements without a mass, empty selections, collinear dihedral points, and
malformed or missing numbers with the line and entry ID.
[`record_spec.cr`](../spec/bio/db/pdb/record_spec.cr) covers continuation lines (a leading blank
kept, `JRNL TITL` joined with a space or none after a hyphen, a `HETNAM` ID not repeated, lists
split after joining, continuation number 1 starting a new record), short lines, record type
selection, and record equality.

## Sanger chromatograms

Read at the pinned BioRuby commit; no test source copied. BioRuby's three chromatograms are
imported (see [`provenance.md`](provenance.md#imported-files)), and
[`sanger_chromatogram_spec.cr`](../spec/bio/db/sanger_chromatogram_spec.cr) restates every case
on them. Values beyond BioRuby's test constants (qualities, trace sums, comments, the reverse
complement's start) are BioRuby 2.0.6's output on the same files; both readers match it on every
base, peak, quality, and trace sample, except that BioRuby gives the ABIF sample title, chemistry,
and dye mobility as one-element arrays and the version as a `Float`.

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| `test/unit/bio/db/sanger_chromatogram/test_abif.rb` | `Bio::Abif` | adapted | "BioRuby's test_chromatogram_abif.ab1"; per-case status below. |
| `test/unit/bio/db/sanger_chromatogram/test_scf.rb` | `Bio::Scf` versions 2 and 3 | adapted | "BioRuby's test_chromatogram_scf_v2.scf" and "..._v3.scf"; per-case status below. |

### `test_abif.rb` and `test_scf.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestAbif#test_seq`, `test_to_biosequence` | adapted | The whole sequence (by MD5, length, and its first 40 bases); `#to_biosequence` also carries the qualities as Phred scores. |
| `TestAbif#test_complement` | adapted | Sequence, first and last ten peak indices, the four exchanged traces, and qualities, as upstream; complementing twice gives the original back. `complement!` is unsupported (chromatograms are immutable). |
| `TestScf_version_2#test_seq`, `test_to_biosequence`, `test_complement`; `TestScf_version_3#...` | adapted | As for ABIF, for each version, with the exchanged per-base probabilities (`aqual` ... `tqual`). |

### Chromatogram boundary specs

The specs build small ABIF and SCF files to cover big-endian values (a trace sample of `0x012C`
read as 300), ABIF data stored in the directory entry (4 bytes or fewer) and at an offset,
`FWO_` trace order, entry number fallbacks and optional entries, every element type `Entry#value`
decodes (signed `char`, `short`, and `long`, unsigned `byte` and `word`, `float`, `double`,
`date`, `time`, `pString`, `cString`, user data), SCF versions 1.x, 2.x, and 3.x with 1- and
2-byte samples, version 3 differences that wrap at 8 and 16 bits, qualities of `n` bases, comment
parsing, a file with no bases, and from BioRuby's files truncated at points throughout each file
(header, directory, data blocks, comments). Errors are checked for the magic, unsupported SCF
versions and sample sizes, counts read in the wrong byte order, missing required ABIF entries,
an invalid `FWO_`, an entry holding fewer bytes than its elements need, and short directory
entries, each with the format and byte offset.

## LITDB

Read at the pinned BioRuby commit; no test source copied. The one fixture,
`test/data/litdb/1717226.litdb`, is imported (see [`provenance.md`](provenance.md#imported-files)),
and [`litdb_spec.cr`](../spec/bio/db/litdb_spec.cr) restates every case on it.

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| `test/unit/bio/db/test_litdb.rb` | `Bio::LITDB` fields and `reference` | adapted | Per-case status below. |

### `test_litdb.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestBioLITDB#test_entry_id`, `test_title`, `test_field`, `test_journal`, `test_volume`, `test_keyword`, `test_author` | adapted | "reads each field" and "splits keywords at ;;"; the same values. |
| `TestBioLITDB#test_reference` | adapted | "converts to a Bio::Reference": the year is `1991` (BioRuby `"(1991)"`) and the last author `"Selvaraj, G."` (BioRuby keeps the space after the line break). |

### LITDB boundary specs

[`litdb_spec.cr`](../spec/bio/db/litdb_spec.cr) covers `VOLUME` without an issue, without a
comma, and without a year; missing fields; text after the `END` line; an indented first line;
reading entries from a flat file with their line numbers; and detection.

## KEGG flat-file framework

Read at the pinned BioRuby commit; no test source or data copied. KEGG's records are not
redistributable and BioRuby's `test/data/KEGG` files are KEGG records, so every case below is
restated on original, invented entries in `spec/fixtures/kegg/` with the same layout (see
[`provenance.md`](provenance.md)). The parser was also run, outside the test suite, on
BioRuby's 17 KEGG fixtures beside BioRuby 2.0.6 (the pinned commit, under Ruby 4.0): every
field accessor of every class agreed except `kcf` (BioRuby drops the last field's line break),
GENES `motifs` (BioRuby returns the lines instead of the hash when `motifs_as_strings` is called
first, as both cache under one key), and nucleotide case.

[`common_spec.cr`](../spec/bio/db/kegg/common_spec.cr) covers detection of each database from
its `ENTRY` line (and rejection of other first lines), streaming entries separated by `///` with
their line numbers and byte offsets, `Bio::FlatFile.auto`, an entry without `///` (strict raises,
lenient keeps it), text after `///`, an indented first line, invalid UTF-8 (strict and lenient),
merged `DBLINKS` databases, IDs without names, and missing fields.

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| `test/unit/bio/db/kegg/test_genes.rb` | `Bio::KEGG::GENES` | adapted | [`genes_spec.cr`](../spec/bio/db/kegg/genes_spec.cr); per case below. |
| `test/unit/bio/db/kegg/test_genome.rb` | `Bio::KEGG::GENOME` | adapted | [`genome_spec.cr`](../spec/bio/db/kegg/genome_spec.cr). |
| `test/unit/bio/db/kegg/test_enzyme.rb` | `Bio::KEGG::ENZYME` | adapted | [`enzyme_spec.cr`](../spec/bio/db/kegg/enzyme_spec.cr). |
| `test/unit/bio/db/kegg/test_compound.rb`, `test_drug.rb` | `Bio::KEGG::COMPOUND`, `::DRUG` | adapted | [`compound_drug_spec.cr`](../spec/bio/db/kegg/compound_drug_spec.cr). |
| `test/unit/bio/db/kegg/test_glycan.rb`, `test_reaction.rb` | `Bio::KEGG::GLYCAN`, `::REACTION` | adapted | [`glycan_reaction_spec.cr`](../spec/bio/db/kegg/glycan_reaction_spec.cr). |
| `test/unit/bio/db/kegg/test_orthology.rb`, `test_pathway.rb`, `test_module.rb` | `Bio::KEGG::ORTHOLOGY`, `::PATHWAY`, `::MODULE` | adapted | [`orthology_pathway_module_spec.cr`](../spec/bio/db/kegg/orthology_pathway_module_spec.cr). |
| `test/unit/bio/db/kegg/test_kgml.rb` | `Bio::KEGG::KGML` | adapted (partial) | [`kgml_spec.cr`](../spec/bio/db/kegg/kgml_spec.cr); setters do not apply. |

### `test_genes.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestKeggGenesStructure#test_data`, `test_ids_in_array`, `test_ids` | adapted | "reads the PDB IDs of a STRUCTURE line": `get` keeps the line with its break (BioRuby strips it). |
| `TestKeggGenesDblinks#test_data`, `test_dblinks_0..2` | adapted | "reads DBLINKS as a hash". |
| `TestBioKEGGGENES_b0529#test_new`, `test_entry`, `test_entry_id`, `test_division`, `test_organism` | adapted | "reads ENTRY": `#entry_hash` is BioRuby's `entry` hash; `#entry` is the field text. |
| `test_name`, `test_names_as_array`, `test_genes`, `test_gene`, `test_definition`, `test_eclinks` | adapted | "reads names and the definition". |
| `test_orthologs_as_strings`, `test_orthologs_as_hash`, `test_pathway`, `test_pathways_as_strings`, `test_pathways_as_hash`, `test_keggclass`, `test_keggclasses`, `test_dblinks_as_hash` | adapted | "reads orthologs, pathways, and classes", "reads motifs, links, and structures". |
| `test_position`, `test_chromosome`, `test_gbposition`, `test_locations` | adapted | "reads the position": `locations` is a `Bio::Locations`. |
| `test_motifs_as_strings`, `test_motifs_as_hash`, `test_dblinks_as_strings`, `test_structure` | adapted | "reads motifs, links, and structures". |
| `test_codon_usage`, `test_cu_list` | adapted | "reads codon usage in tcag order": the b0529 record has no `CODON_USAGE`, so BioRuby's assertions are on empty data; the spec reads a 64-count field. |
| `test_aaseq`, `test_aalen`, `test_ntseq`, `test_ntlen` | adapted | "reads the sequences": `Bio::Sequence::AA`/`NA` values (nucleotides lowercase, as `Sequence::NA` normalizes). |
| `test_pathway_after_pathways_as_strings`, `test_pathway_before_pathways_as_strings` | adapted | "reads PATHWAY as one line before or after its lines": nothing is cached, so order cannot matter. |

### `test_genome.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestBioKEGGGENOME_T00005` and `_T00070`: `test_new`, `test_entry_id`, `test_name`, `test_definition` | adapted | "reads the identifiers and names", on one genome combining both records' features. |
| `test_taxonomy`, `test_taxid`, `test_lineage` | adapted | "reads the taxonomy". |
| `test_data_source`, `test_original_db`, `test_original_databases`, `test_disease`, `test_comment` | adapted | "reads the sources, disease, and comment"; missing ones are `nil` ("gives nil and empty values for a bare entry"). |
| `test_chromosomes`, `test_plasmids` | adapted | "reads chromosomes and plasmids", including the short `PLASMID` tag column. |
| `test_statistics`, `test_nalen`, `test_num_gene`, `test_num_rna` | adapted | "reads the statistics": `Int64` counts (BioRuby's hash default is `0.0`). |
| `test_references` | adapted | "reads references": `Bio::Reference`s with `pubmed`, comments, and an `Int32` year. |

### `test_enzyme.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_entry`, `test_entry_id`, `test_obsolete?` | adapted | "reads ENTRY". |
| `test_names`, `test_name`, `test_classes`, `test_sysname` | adapted | "reads names and classes". |
| `test_reaction`, `test_all_reac`, `test_iubmb_reactions`, `test_kegg_reactions` | adapted | "reads reactions". |
| `test_substrates`, `test_products`, `test_inhibitors`, `test_cofactors`, `test_comment` | adapted | "reads substrates, products, inhibitors, cofactors, and the comment". |
| `test_pathways_as_strings`, `test_pathways_as_hash`, `test_orthologs_as_strings`, `test_orthologs_as_hash`, `test_genes_as_strings`, `test_genes_as_hash`, `test_genes` | adapted | "reads pathways, orthologs, and genes". |
| `test_diseases`, `test_motifs`, `test_structures`, `test_dblinks_as_strings`, `test_dblinks_as_hash` | adapted | "reads diseases, motifs, structures, and links". |

### `test_compound.rb` and `test_drug.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestKeggCompound#test_entry_id`, `test_name`, `test_names`, `test_formula`, `test_mass`, `test_remark`, `test_comment` | adapted | "reads names, formula, mass, remark, and comment". |
| `test_reactions`, `test_rpairs`, `test_pathways_as_strings`, `test_pathways_as_hash`, `test_enzymes` | adapted | "reads glycans, reactions, rpairs, pathways, and enzymes"; old-style enzymes with names in a boundary case. |
| `test_dblinks_as_strings`, `test_dblinks_as_hash`, `test_kcf` | adapted | "reads links and the KCF structure": `kcf` keeps every field's final line break (BioRuby drops it on the entry's last field). |
| `TestBioKeggDRUG` (all 14 cases) | adapted | "reads each field" and "joins folded PRODUCTS lines without a space after a hyphen". |

### `test_glycan.rb` and `test_reaction.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestBioKeggGLYCAN` (all 18 cases) | adapted | "reads each field" and "joins each reference into one line". |
| `TestBioKeggGLYCAN_G01366` (all 18 cases) | adapted | "gives empty values for an entry with few fields": a glycan without `NAME`, references, or links to reactions. |
| `TestKeggReaction` (all 12 cases) | adapted | "reads each field" and "reads reactant pairs"; a pair without type has `nil` there. |

### `test_orthology.rb`, `test_pathway.rb`, and `test_module.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestKeggOrthology` (all 17 cases) | adapted | "reads names, definition, and classes", "reads pathways, modules, links, and genes", and "reads references, including the UI form and one without a PMID". |
| `TestKeggPathway_map00052`, `TestBioKEGGPATHWAY_map00030`, `TestBioKeggPathway_rn00250`, `TestBioKEGGPATHWAY_ec00072`, `_ko00312` (every field accessor) | adapted | "reads a reference map": one original reference map with every field these maps have. |
| `TestBioKEGGPATHWAY_hsa00790` (every field accessor) | adapted | "reads an organism's map": `ORGANISM` and `GENE`. |
| `TestKeggModule` (all 18 cases) | adapted | "reads each field": hashes keyed by the ID column, including `"K99002,K99003"` and `orthologs_as_array`. |

### `test_kgml.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestKGMLPathway#test_name`, `test_org`, `test_number`, `test_title`, `test_image`, `test_link`, `test_*__size` | adapted | "reads the pathway's attributes and counts", and from an `IO`. |
| `TestKGMLPathway#test_entries=`, `test_relations=`, `test_reactions=`; `TestKGMLEntrySetter`, `TestKGMLGraphicsSetter`, `TestKGMLRelationSetter`, `TestKGMLReactionSetter`, `TestKGMLProduct#test_initialize_*`, `test_id=`, `test_name=`, the `Substrate`/`Product` setter classes | unsupported | Records are immutable; constructors with keyword arguments replace setters. |
| `TestKGMLEntry1234`, `TestKGMLEntry1`, `TestKGMLEntry567` | adapted | "reads a gene entry and its graphics", "reads a compound and a map link", "reads line graphics...", "reads a group's components". |
| `TestKGMLEntrySetterDeprecated`, `TestKGMLEntry1Deprecated` (readers) | adapted | `entry_id`, `category`, `label`, `shape`, `x`, `y`, `width`, `height`, `fgcolor`, `bgcolor` read the last graphics; the setters do not apply. |
| `TestKGMLGraphics1234`, `TestKGMLGraphics1_0` | adapted | Graphics records compared whole; `coords` are `{x, y}` tuples, and absent integers are `nil` (BioRuby `0`). |
| `TestKGMLRelation`, `TestKGMLRelationDeprecated#test_edge` | adapted | "reads entries, type, and subtypes": every subtype is kept; `name`, `value`, and `edge` are the last one's. |
| `TestKGMLReaction`, `TestKGMLReactionSetterDeprecated` (readers), `TestKGMLSubstrate`, `TestKGMLProduct#test_id`, `test_name` | adapted | "reads substrates, products, and alternatives", "reads a reaction and a substrate without IDs". |

KGML boundary specs cover malformed XML with its line, a non-`<pathway>` root, an empty
document, each missing required attribute with the entry ID and line, non-integer attributes,
odd `coords`, and refusing external entities.

### KEGG BRITE and EXPRESSION

BioRuby has no tests for either. [`brite_expression_spec.cr`](../spec/bio/db/kegg/brite_expression_spec.cr)
specifies `BRITE` as a tagged entry, and `EXPRESSION`'s signals, averages and spreads, log2
ratios, ranking with and without thresholds, colors (including saturation), an empty table, and
errors for a short row or a non-numeric signal with the line and ORF.

## GO, PROSITE, and AAindex

Read at the pinned BioRuby commit; no test source or data copied. The fixtures in
`spec/fixtures/go/`, `spec/fixtures/prosite/`, and `spec/fixtures/aaindex/` are original
(invented identifiers and values in each format's layout): PROSITE is distributed under
CC BY-NC-ND, which an MIT shard cannot carry, and the GO and AAindex files are not needed once the
cases are restated.

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| `test/unit/bio/db/test_go.rb` | `Bio::GO::Ontology`, `::GeneAssociation`, `::External2go` | adapted | Per case below. |
| `test/unit/bio/db/test_prosite.rb` | `Bio::PROSITE` | adapted | [`prosite_spec.cr`](../spec/bio/db/prosite_spec.cr). |
| `test/unit/bio/db/test_aaindex.rb` | `Bio::AAindex`, `::AAindex1`, `::AAindex2` | adapted (partial) | [`aaindex_spec.cr`](../spec/bio/db/aaindex_spec.cr); `Matrix` algebra unsupported. |

### `test_go.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestBioGOOntology#test_dag_edit_format_parser`, `test_goid2term`, `test_parse_goids` | adapted | [`ontology_spec.cr`](../spec/bio/db/go/ontology_spec.cr): "parses the file", "finds terms by primary and secondary ID", "reads the GO IDs of a line"; relations are checked as records, including a further parent on a line that BioRuby skips. |
| `TestGeneAssociation#test_parser` | adapted | [`gene_association_spec.cr`](../spec/bio/db/go/gene_association_spec.cr) "parses every annotation of a file", with and without a block. |
| `TestGeneAssociation#test_goid`, `test_to_str`, `test_db` ... `test_assigned_by` (15 columns) | adapted | "reads each column", "gives the GO ID with or without its prefix", "writes the line back without empty GAF 2 columns". |
| `External2go#test_parser` | adapted | [`external2go_spec.cr`](../spec/bio/db/go/external2go_spec.cr) "parses the mappings" and "raises with the line on an invalid line" (BioRuby `RuntimeError`, here `Bio::ParseError`). |
| `External2go#test_set_date`, `test_set_desc` | adapted | "builds a mapping list with a date and description": constructor arguments replace the setters. |
| `External2go#test_to_str`, `test_dbs`, `test_db_ids`, `test_go_terms`, `test_go_ids` | adapted | "writes the file back" (`to_s`), "lists each value once". |

GAF boundary specs cover the GAF 2.2 header version, qualifiers with `NOT`, two taxa, columns
16 and 17, short lines, and a non-GO ID, each with the line and object ID.

### GO OBO

BioRuby has no OBO reader. [`obo_spec.cr`](../spec/bio/db/go/obo_spec.cr) follows the OBO 1.4
syntax specification: header tags and `subsetdef`s; `[Term]`, `[Typedef]`, and `[Instance]`
stanzas with their lines; lookup by `alt_id`; escapes (`\n`, `\t`, `\W`, `\!`); trailing
`! comments` and `{modifiers}`; quoted `def` text with cross-references containing quoted commas;
synonyms with scope, type, and cross-references; `is_a`, `relationship`, and `intersection_of`;
obsolete terms; streaming; and errors for a line without a colon, an unclosed stanza line, an
unclosed quote, and an unclosed cross-reference list, each with the line and stanza ID.

### `test_prosite.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestPROSITEConst#test_delimiter`, `test_tagsize` | adapted | `TERMINATOR` is `"//"` and `TAG_SIZE` 5. |
| `test_name`, `test_division`, `test_ac`, `test_dt`, `test_de`, `test_pa`, `test_ma`, `test_ru` | adapted | "reads the identification lines"; `MA` and `RU` on a profile entry ("reads a profile with a rule"). |
| `test_nr`, `test_release`, `test_swissprot_release_*`, `test_total*`, `test_positive*`, `test_unknown*`, `test_false_pos`, `test_false_positive_sequences`, `test_false_neg`, `test_partial` | adapted | "reads the NR statistics": `nr` is the hash of values as written, and the typed readers give tuples. |
| `test_cc`, `test_taxon_range`, `test_max_repeat`, `test_site`, `test_skip_flag` | adapted | "reads the CC comments": `taxon_range_expanded` replaces `taxon_range(true)`; `site` is `nil` without one (BioRuby `[0, nil]`); `skip_flag?` is a `Bool`. |
| `test_dr`, `test_list_xref`, `test_list_truepositive`, `test_list_falsenegative`, `test_list_falsepositive`, `test_list_potentialhit`, `test_list_unknown` | adapted | "reads the Swiss-Prot cross-references"; `by_name` is a named `Bool`. |
| `test_pdb_xref`, `test_pdoc_xref` | adapted | "reads the PDB and PDOC references". |
| `test_pa2re`, `test_self_pa2re` | adapted | "converts its pattern to a Regex": the same `/[AC].V.{4}[^ED]/i`. |

PROSITE boundary specs cover each pattern element, anchors, `[G>]` and `[>]`, lowercase
residues and whitespace, thirteen kinds of invalid pattern with their columns, an invalid
pattern in an entry (with its accession), `RU` as a rule, the release notes skipped by the
splitter, and detection.

### `test_aaindex.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestAAindexConstant#test_delimiter`, `test_tagsize` | adapted | `TERMINATOR` and `TAG_SIZE`. |
| `TestAAindex#test_api` | adapted | The accessors are methods of the abstract base class, checked at compile time. |
| `TestAAindex#test_auto_aax1`, `test_auto_aax2` | adapted | "chooses the class from the I or M field"; neither raises `Bio::ParseError`. |
| `TestAAindex1#test_entry_id` ... `test_comment` | adapted | "reads the text fields": `comment` is `nil` when absent (BioRuby `""`). |
| `TestAAindex1#test_correlation_coefficient`, `test_index` | adapted | "reads correlation coefficients", "reads the index": `Char` keys, and `index_integers`/`zscores` for the other `index` types. |
| `TestAAindex2#test_entry_id` ... `test_comment`, `test_rows`, `test_cols` | adapted | "reads the text fields", "reads the labels and the symmetric matrix". |
| `TestAAindex2#test_matrix`, `test_matrix_2_2`, `test_matrix_1_2`, `test_access_*`, `test_matrix_A_R`, `test_matrix_R_A` | adapted | `matrix` is `Array(Array(Float64?))`, completed by symmetry from the lower triangle. |
| `TestAAindex2#test_matrix_determinant`, `test_matrix_rank`, `test_matrix_transpose` | unsupported | Crystal has no standard `Matrix` type; the shard does not provide linear algebra. |

AAindex boundary specs cover `NA` and `-` values, a full non-square matrix with a gap column,
unknown residues, a wrong number of index values or matrix rows, a ragged row, a bad `M` label
line, and a non-numeric value, each with the line and accession; flat-file positions; and
detection of each kind.

## REBASE, GEO SOFT, and legacy sequence formats

Read at the pinned BioRuby commit; no test source or data copied. Every fixture is original:
invented enzymes, organisms, suppliers, and references in the REBASE EMBOSS layout
(`spec/fixtures/rebase/`); invented GEO accessions (`GSE99001`, `GPL99001`, `GSM9900x`,
`GDS99001`) and values in the SOFT layout (`spec/fixtures/soft/`); invented NBRF/PIR, Lasergene,
and TRANSFAC entries (`spec/fixtures/nbrf/`, `lasergene/`, `transfac/`). BioRuby's SOFT fixtures
are GEO submissions, whose submitters may hold rights in them, its PIR fixture is a UniProt
record (a `LEGAL` exception), and TRANSFAC records are licensed, so none is imported; see
[`provenance.md`](provenance.md).

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| `test/unit/bio/db/test_rebase.rb` | `Bio::REBASE` | adapted | [`rebase_spec.cr`](../spec/bio/db/rebase_spec.cr); per case below. |
| `test/unit/bio/db/test_soft.rb` | `Bio::SOFT` | adapted | [`soft_spec.cr`](../spec/bio/db/soft_spec.cr). |
| `test/unit/bio/db/test_nbrf.rb` | `Bio::NBRF` | adapted | [`nbrf_spec.cr`](../spec/bio/db/nbrf_spec.cr). |
| `test/unit/bio/db/test_lasergene.rb` | `Bio::Lasergene` | adapted | [`lasergene_spec.cr`](../spec/bio/db/lasergene_spec.cr). |
| (none) | `Bio::TRANSFAC` | ported | [`transfac_spec.cr`](../spec/bio/db/transfac_spec.cr). |
| `test/unit/bio/db/test_fantom.rb` | `Bio::FANTOM` | skipped | See [FANTOM](#fantom). |

### `test_rebase.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_methods` (organism, references, `supplier_names`, `pattern`, `suppliers`) | adapted | "reads the organism, references, suppliers, and pattern"; suppliers are `Char`s. |
| `test_methods` (`enzyme_name?`) | adapted | "looks up enzyme names ignoring case". |
| `save_yaml`, `load_yaml` (no upstream test) | unsupported | The EMBOSS files are the offline cache; YAML would add a libyaml dependency to the core shard. |

The data that `Bio::RestrictionEnzyme` (`DoubleStranded.new(entry)`, BioRuby's
`initialize_with_rebase`) reads from an entry is the pattern and the four cut columns.
"enzyme data for restriction analysis, read offline" checks them from local files, in
BioRuby's column order, including negative cuts, enzymes cutting twice on each strand, and
enzymes with unknown cuts (`ncuts` 0). `Bio::REBASE` opens only the paths or `IO`s it is given
and has no network code, so no spec needs the `network` tag. No REBASE data is bundled: the
user downloads `emboss_e`, `emboss_r`, and `emboss_s` for a release once.

Boundary specs cover published references with and without pages, unpublished observations,
journal names containing `, `, unparseable reference text, isoschizomers, methylation, an
`emboss_r` entry with no references (which BioRuby merges into the next entry), a supplier
code missing from `emboss_s`, enzymes without an `emboss_r` entry or without the file, reading
from `IO`s, and errors with their file, line, and enzyme: an enzyme line without nine columns,
a non-integer column, an invalid blunt flag, a duplicate enzyme, a reference count that does
not match, a short or unterminated `emboss_r` entry, references to an unknown enzyme, and a
supplier line without a name.

### `test_soft.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_series` (platform attributes, repeated keys, `keys`, `contact_zip/postal_code`) | adapted | "reads platform attributes, with repeated keys as several values": `values(key)` for every value, `[key]` for the first. |
| `test_series` (platform table: `header`, `header_description`, `rows`, row access by index, symbol, and string) | adapted | "reads the platform table"; column names are `String`s, matched ignoring case. |
| `test_series` (series, database, samples and their tables) | adapted | "reads the series", "reads the database", "reads samples by ID, with their tables". |
| `test_dataset` (database, subsets) | adapted | "reads the database and subsets". |
| `test_dataset` (dataset attributes and table) | adapted | "merges the repeated ^DATASET section that holds the table": BioRuby wrote both sections into one hash; `SOFT.new` merges them explicitly. |

Section and line boundaries checked in [`soft_spec.cr`](../spec/bio/db/soft_spec.cr): CRLF
input; empty, trailing, and `null` cells (BioRuby strips lines, losing leading and trailing
empty cells); rows starting with `#` inside a table; short rows and unknown columns; a table
started by column descriptions without `_table_begin`; a table ended by the next entity without
`_table_end`; values containing `=` and empty values; a UTF-8 byte-order mark; several platforms
and an `^ANNOTATION` entity; streaming with each entity's line number; gzip input; and errors,
with their line and entity, for text before the first entity, an invalid indicator, a line
without `=`, a series matrix file, a data row outside a table, a second table (in one section
or across merged sections), a table end without a table, and an attribute line inside a table.
The unsupported variants (MINiML, series matrix files, typed values) are listed in the
`Bio::SOFT` API documentation.

### `test_nbrf.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_entry` | adapted | "writes the entry back as read". |
| `test_seq_class`, `test_seq`, `test_length`, `test_aaseq`, `test_aalen` | adapted | "gives the sequence class, residues, and lengths"; `seq` is a `String`. |
| `test_naseq`, `test_nalen` | adapted | "raises for nucleotides of a protein": `ArgumentError` (BioRuby: `RuntimeError`). |
| `test_to_nbrf` | adapted | "formats an entry with .to_nbrf", with keyword arguments instead of a hash. |

The upstream test notes that it lacks a nucleic acid entry; "reads DNA and RNA, dropping digits
and spaces" adds them. Boundary specs cover conversion to `Bio::Sequence` (molecule type and
circular topology), the type chosen by `.to_nbrf` and line wrapping, a round trip, detection
(and FASTA not claiming NBRF headers, as in BioRuby's autodetection rules), `.auto`, errors at
their line in a whole file, a header that is not `>XX;ID`, two entries in one string, a missing
`*` (strict and lenient), and an unknown type.

### `test_lasergene.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_methods` (sequences of the three layouts) | adapted | "reads the sequence of each layout": `naseq.seq` gives BioRuby's lower-case `seq.seq`. |
| `test_methods` (`entry_id`, `name`) | adapted | "reads the name, keeping quotes". |
| `test_methods` (`total_sequences`, `standard_comment?`) | adapted | "reads the sequence count and whether the header is standard". |

Boundary specs cover every statistic, the dropped `^^:` line, the header's line breaks,
conversion to `Bio::Sequence`, CRLF input, a protein sequence, and errors for no `^^` line, two
`^^` lines, and two `^^:` lines, with their line.

### TRANSFAC

BioRuby has no `test_transfac.rb`; the issue scopes TRANSFAC as parser-only because its records
are licensed. [`transfac_spec.cr`](../spec/bio/db/transfac_spec.cr) reads an invented file with
a release header and one entry of each class: the class picked from the accession, the common
fields, matrices with counts and frequencies and their consensus, `P0` and `PO` headers,
references with a PubMed ID, the site, factor, gene, class, and cell fields, `RE` kept apart from
references, malformed matrix rows with their line, detection, and `Bio::FlatFile.auto`.
`test_autodetection.rb`'s `test_transfac` text is detected as `"TRANSFAC"`.

### FANTOM

`lib/bio/db/fantom.rb` reads MaXML records from the FANTOM DB web service, which no longer
exists; `test_fantom.rb` is all network tests against it. It is a planned skip (see
[`MIGRATION.md`](../MIGRATION.md)).

## Trees and Newick

Read at the pinned BioRuby commit; no test source or data copied. `test_newick.rb` and
`test_tree.rb` build their trees from inline text and code; the cases that apply are restated
in [`bioruby_spec.cr`](../spec/bio/db/newick/bioruby_spec.cr) and
[`tree_spec.cr`](../spec/bio/tree_spec.cr) with original trees of the same shape (three clades
of six leaves with a root support; quoted labels with spaces, parentheses, commas, and quotes;
a two-clade mammal tree, and in Phase 4 a two-clade placental tree with binary-fraction
lengths). `Bio::Tree` is immutable, so the cases that edit a tree in place are unsupported;
Phase 4 algorithms that reshape a tree are adapted to return a new one. BioRuby's
`output_phylip_distance_matrix` (in `tree/output.rb`, untested upstream) is deferred to the
PHYLIP distance-matrix module (`appl/phylip/distance_matrix.rb`, Phase 5); `distance_matrix`
gives the values.

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| `test/unit/bio/db/test_newick.rb` | `Bio::Newick` parsing, its private tokenizer, and `Bio::Tree` Newick output | adapted (partial) | [`bioruby_spec.cr`](../spec/bio/db/newick/bioruby_spec.cr); per-case status below. |
| `test/unit/bio/test_tree.rb` | `Bio::Tree`, `Tree::Node`, `Tree::Edge` | adapted (partial) | [`tree_spec.cr`](../spec/bio/tree_spec.cr) (Phase 4 cases under "BioRuby test_tree.rb"); per-case status below. |
| `test/unit/bio/db/test_nexus.rb` | `Bio::Nexus` blocks (taxa, characters, data, distances, trees) | deferred | Nexus is read only once its `TREES` block can use this model; the other blocks need the alignment model of Phase 4. |

### `test_newick.rb` cases

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestNewick#test_string_tree` | adapted | Children, descendants, leaves, ancestors, the path through the root, and a leaf's branch length, on a tree of the same shape; the root's `[0.25]` is also read as its support. |
| `TestNewick#test_reparse` | adapted | Writing a read tree and reading it again gives the same output, for both test trees. |
| `TestNewick#test_reparse_before_lazy_parsing` | unsupported | `Bio::Newick.parse` is not lazy, so there is nothing to reparse. |
| `TestNewick2#test_string_tree` | adapted | Quoted labels (`''` for a quote, kept `_`), `_` as a space in unquoted labels, labelled internal nodes with spaced `:` lengths, a `[87]` support, and the path distance. BioRuby names unlabelled nodes `""`; here they are `nil`. |
| `TestNewickPrivate#test_parse_newick_leaf` | adapted | Through the public reader: a quoted label with `:`, `_`, parentheses, quotes, and brackets, then a length and NHX `S` and `E` tags. BioRuby also records the input as NHX (`options[:original_format]`); no such option exists here. |
| `TestNewickPrivate#test_parse_newick_get_tokens_for_leaf`, `test_parse_newick_tokenize` (normal parser) | adapted | The token streams are private; the spec reads the same text and checks that leaves end at the `,` after an NHX comment and that `c_d_e` reads as `c d e`. |
| `TestNewickPrivate#test_parse_newick_tokenize` (`parser: :naive`) | unsupported | The naive tokenizer ignores quotes, which misreads valid Newick; it is not offered. |
| `TestBioTreeOutputPrivate#test_to_newick_format_label` (normal formatter) | adapted | Through the public writer: unquoted, spaces as `_`, quoted when `_` or a delimiter is present. The writer also quotes `;`, tabs, and line breaks, which BioRuby leaves bare. |
| `TestBioTreeOutputPrivate#test_to_newick_format_label` (`parser: :naive`) | unsupported | No naive formatter, as there is no naive parser. |
| `TestBioTreeOutputPrivate#test_to_newick_format_leaf` (default, `:molphy`, `:disabled`, `branch_length_style: :disabled`) | adapted | `support: :molphy` (default) and `:none`, and `branch_lengths: false`. |
| `TestBioTreeOutputPrivate#test_to_newick_format_leaf` (`:traditional`) | adapted (differs) | `support: :label` writes support as the label of a node with children, read back with `internal_labels: :support`. BioRuby appends it to the name (`ABC98`), which reads back as one name; here a named internal node with support raises `ArgumentError`, and a leaf's support stays Molphy style. |
| `TestBioTreeOutputPrivate#test_to_newick_format_leaf_NHX` | adapted (differs) | `to_nhx` writes `B` from support, then the node's NHX tags in their order (BioRuby sorts every key). `D`, `E`, `L`, `S`, `T`, and `W` are plain tags, not typed fields: see the `Bio::Newick` docs. |

### `test_tree.rb` cases

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestTreeEdge#test_initialize`, `test_distance` | adapted | `Tree::Edge.new(parent, child, distance)`; the edge names its nodes, unlike BioRuby's, whose nodes are given to `add_edge`. |
| `TestTreeEdge#test_distance_string`, `test_distance_string=`, `test_distance=` | unsupported | Edges are immutable and keep the number, not its text. |
| `TestTreeEdge#test_inspect`, `test_to_s` | unsupported | No textual form is defined for an edge on its own; Newick output writes its length. |
| `TestTreeNode#test_initialize`, `test_name`, `test_bootstrap` | adapted | `Tree::Node.new(name, support:)`; BioRuby's `bootstrap` is `support`. |
| `TestTreeNode#test_bootstrap_string`, `test_bootstrap=`, `test_bootstrap_string=` | unsupported | Nodes are immutable and keep the number, not its text. |
| `TestTreeNode#test_inspect`, `test_to_s` | adapted | `to_s` writes the name; `inspect` shows the name and support. |
| `TestTree#test_get_edge_distance`, `test_get_edge_distance_string`, `test_get_node_name` | adapted (partial) | `Edge#distance` and `Node#name` directly; the string forms are unsupported as above. |
| `TestTree#test_initialize`, `test_root` | adapted | `Tree.new(root, edges)`; a tree always has a root. |
| `TestTree#test_root=`, `test_options`, `test_clear` | unsupported | Trees are immutable; output options are given to `Newick::Writer`, not stored in the tree. |
| `TestTree2#test_nodes`, `test_number_of_nodes`, `test_each_node`, `test_each_edge`, `test_edges`, `test_number_of_edges` | adapted | `nodes`, `size`, `each`, `edges` (in preorder rather than BioRuby's hash order). |
| `TestTree2#test_out_edges*`, `test_each_out_edge*` | adapted | `child_edges`. BioRuby's edges are undirected, so its out-edges include the parent; here `parent_edge` gives that one. |
| `TestTree2#test_adjacent_nodes*`, `test_out_degree*` | adapted | `adjacent_nodes` (parent first, then children in order) and `degree`. |
| `TestTree2#test_get_edge`, `test_get_edge_indirect`, `test_get_edge_nonexistent` | adapted | `edge(a, b)` in either direction, `nil` for nodes that are not adjacent. |
| `TestTree2#test_get_node_by_name*` | adapted | `node_named`, the first match in preorder, `nil` for none. |
| `TestTree2#test_include?`, `test_include_nonexistent` | adapted | `includes?`. |
| `TestTree2#test_add_edge`, `test_add_node`, `test_clear_node*`, `test_remove_node*`, `test_remove_edge*`, `test_collect_node!`, `test_collect_edge!`, `test_insert_node` | unsupported | Trees are immutable; Phase 4 operations that reshape a tree return a new one. |
| `TestTree2#test_path`, `test_parent`, `test_children`, `test_descendents`, `test_leaves_noargs`, `test_ancestors` | adapted | `path`, `parent`, `children`, `descendants`, `leaves`, `ancestors`, on a two-clade tree of the same shape, plus `depth` and `postorder`. |
| `TestTree2#test_leaves` (with a root argument) | adapted | `leaves(node)`. For a leaf it gives the leaf itself (BioRuby gives none); the root argument is not needed, as a tree has one root. |
| `TestTree2#test_get_edge_merged` | adapted (differs) | Through `remove_nonsense_nodes`; joined lengths are summed. If either is unknown the result is `nil`, where BioRuby keeps the known one. |
| `TestTree2#test_get_node_bootstrap`, `test_get_node_bootstrap_string=` | unsupported | Nodes are immutable and keep the number, not its text; `Node#support` gives it. |
| `TestTree2#test_subtree` | adapted (differs) | `subtree(nodes)` for a connected set. BioRuby's case gives a disconnected forest, which a `Bio::Tree` cannot hold, so it raises `ArgumentError` here. `subtree(node)` also extracts a clade. |
| `TestTree2#test_subtree_with_all_paths` | adapted | `subtree_with_all_paths`, rooted at the nodes' lowest common ancestor. |
| `TestTree2#test_concat` | unsupported | Joining two unconnected trees gives a forest, which a `Bio::Tree` cannot hold. |
| `TestTree2#test_lowest_common_ancestor`, `test_total_distance`, `test_distance_matrix` | adapted | `lowest_common_ancestor` (also for a list), `total_distance`, `distance_matrix` as an `Array(Array(Float64?))` rather than a `Matrix`. Lengths are binary fractions, so values are compared exactly. |
| `TestTree2#test_adjacency_matrix`, `test_adjacency_matrix_with_block` | adapted | `adjacency_matrix` as an `Array(Array(Edge?))`, or of the block's values. Non-adjacent cells and the diagonal are `nil`; BioRuby's `default_value` and `diagonal_value` arguments are not offered (map the result instead). A node not in the tree raises `KeyError` rather than being ignored. |
| `TestTree2#test_remove_nonsense_nodes` | adapted (differs) | Returns a new tree, not the removed nodes. A rooted tree keeps its two-child root; `unroot.remove_nonsense_nodes` removes the node BioRuby removes. |

### Tree and Newick boundary specs

[`tree_spec.cr`](../spec/bio/tree_spec.cr) covers node identity and read-only lists, nodes and
edges without data, negative and non-finite lengths, loops, nodes with two parents, edges into
the root, disconnected edges and cycles, edges given in any order, single-node trees,
single-child nodes, nodes shared between trees, `nil` versus zero lengths in distances, nodes
from another tree, and a tree 20 000 levels deep. For Phase 4 it covers lowest common ancestors
of a node with itself, with its ancestor, and of lists (empty, one node, nodes from another
tree); clades of the root and of a leaf; root distances and rooting carried into subtrees;
connected, disconnected, repeated, and empty node sets; missing lengths in totals, matrices,
and joined branches; single-child roots and chains; unrooting two-child roots with an inner
child, two leaves, or a polytomy; repeated nodes in an adjacency matrix; and lowest common
ancestors, paths, subtrees, and node removal on a chain 20 000 deep.
[`writer_spec.cr`](../spec/bio/db/newick/writer_spec.cr) covers round trips of polytomies,
single-child nodes, missing and zero lengths, negative and extreme numbers (`5e-324`, the
largest `Float64`), every quoted label character, empty labels, support, NHX, comments, and
`[&R]`/`[&U]`; the canonical form of read text; each support style and option; indentation;
every rejected comment, NHX tag, and `B` value (including a `B` tag without matching node
support), with nothing written; one-node trees; several
trees, files, `Tree#output`; and a tree 20 000 levels deep. [`reader_spec.cr`](../spec/bio/db/newick/reader_spec.cr)
covers leaves and labelled internal nodes, unlabelled nodes, single-leaf trees, polytomies,
single-child nodes, `()`, duplicate labels, lengths on every kind of node including the root,
number syntax and every rejected form (`inf`, `nan`, hexadecimal, `1_000`, overflow, ...), `_` in
unquoted labels, quoted labels with every delimiter, `''`, empty and multi-line labels, UTF-8
and invalid UTF-8, control characters, numeric internal labels as names or as support,
Molphy, NHX, and other comments, comments before `(` and before a leaf, nested comments,
conflicting support values, malformed NHX, unterminated quotes and comments, whitespace and
CRLF between tokens, several trees per stream, empty input, unbalanced parentheses, a missing
`;`, siblings outside parentheses, empty trees, line numbers and byte offsets of each error, a
tree nested 20 000 levels deep, every input chunk size, gzip and paths, closing,
`max_tree_size`, trees that stay valid after the reader moves on, and `[&R]`/`[&U]` before a
tree (in any case, among other comments, repeated, conflicting, or elsewhere as comments).

## Alignments

Read at the pinned BioRuby commit; no test source or data copied. `test_alignment.rb` builds its
alignments from inline strings; the cases that apply are restated in
[`bioruby_spec.cr`](../spec/bio/alignment/bioruby_spec.cr) with original sequences of the same
shape (ties, gaps, ragged rows, and conservation groups where the case has them).
`Bio::Alignment` is immutable, so cases that change an alignment in place check the returned
alignment instead, and BioRuby's `nil` for "nothing changed" becomes an equal alignment.

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| `test/unit/bio/test_alignment.rb` | `PropertyMethods`, `Site`, `EnumerableExtension`, `Output` name helpers, `OriginalAlignment` | adapted (partial) | [`bioruby_spec.cr`](../spec/bio/alignment/bioruby_spec.cr); per-case status below. |
| `test/unit/bio/appl/mafft/test_report.rb` | `Bio::Alignment::MultiFastaFormat` via MAFFT reports | adapted | See [below](#secondary-search-and-alignment-reports). |

### `test_alignment.rb` cases

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestAlignmentPropertyMethods#test_is_gap_default_*`, `test_gap_char_default`, `test_missing_char_default`, `test_gap_regexp` | adapted | `gap?`, `gap_char`, `missing_char`: every non-letter is a gap, `-` and `?` by default. |
| `TestAlignmentPropertyMethods#test_gap_regexp=`, `test_gap_char=`, `test_missing_char=`, `test_is_gap_nodefault_*` | adapted | Set through `gap_symbols:`, `gap_char:`, and `missing_char:` when building; a gap set is a list of symbols, not a `Regexp`. |
| `TestAlignmentPropertyMethods#test_*_never_nil` | unsupported | Settings are non-`nil` typed values; there is nothing to reset to `nil`. |
| `TestAlignmentPropertyMethods#test_get_all_property_*`, `test_set_all_property` | adapted | No property hash; the spec checks that every derived alignment keeps the settings. |
| `TestAlignmentPropertyMethods#test_seqclass*` | unsupported | Ruby classes are not values here; `alphabet` records nucleotide or protein instead (see the `TestAlignment#test_seqclass_*` row). |
| `TestAlignmentSite` (all 13) | adapted | `Site#has_gap?`, `#remove_gaps`, `#consensus_string`, `#consensus_iupac` (every code), `#match_line_amino` (identity, strong, weak, none), `#match_line_nuc`. `remove_gaps` returns the site, never `nil`. |
| `TestAlignmentEnumerableExtension#test_each_seq`, `test_alignment_length`, `test_alignment_site`, `test_private_alignment_site`, `test_each_site`, `test_each_site_step`, `test_collect_each_site` | adapted | `Indexable(Row)`, `length`, `site`, `each_site`, `each_site_step`, `collect_each_site`; short rows read as `gap_char`. |
| `TestAlignmentEnumerableExtension#test_seqclass*` | unsupported | As for `PropertyMethods`. |
| `TestAlignmentEnumerableExtension#test_alignment_collect`, `test_alignment_window`, `test_alignment_slice`, `test_alignment_subseq`, `test_each_window` | adapted | `map_sequences`, `slice` (which is BioRuby's `window`: rows past their end give `""`, never `nil`), `subseq`, `each_window` with a positive step. |
| `TestAlignmentEnumerableExtension#test_consensus_each_site_*`, `test_consensus_string_*`, `test_consensus_iupac`, `test_match_line*` | adapted | `GapMode::Count`, `Propagate`, and `Ignore` are BioRuby's `0`, `1`, and `-1`. |
| `TestAlignmentEnumerableExtension#test_convert_match`, `test_convert_unmatch`, `test_alignment_normalize!`, `test_alignment_*strip!`, `test_alignment_*strip_nil`, `test_remove_all_gaps!`, `test_alignment_concat` | adapted | Non-mutating `convert_match`, `convert_unmatch`, `normalize`, `lstrip`, `rstrip`, `strip`, `remove_all_gaps`, `concat` (by name for alignments, by position for lists). |
| `TestAlignmentOutput` (all 4) | adapted | Public `Names.duplicates` and `Names.avoid_same_name` (BioRuby's private `__clustal_have_same_name?` and `__clustal_avoid_same_name`); `duplicates` returns `nil` rather than `false`. |
| `TestAlignment#test_equals`, `test_store_*`, `test_seq_length_*`, `test_each_site_*`, `test_default_gap_*`, `test_set_and_get_gap_char`, `test_default_missing_char` | adapted | Names are strings, so serial keys are `"0"`, `"1"`, ...; a taken or missing name gets the next free one when the alignment is built. |
| `TestAlignment#test_seqclass_*` | adapted | `alphabet` is `Nucleotide` for `Bio::Sequence::NA` rows, `Protein` for `AA` rows, and `nil` otherwise or for no rows; an explicit `alphabet:` wins. |
| `TestAlignment#test_add_seq_*` | adapted | Built from `Bio::Sequence`, `NA`, `AA`, or `String` values, named by `definition`, then `entry_id`, then the serial number. Duck-typed objects with `seq`/`naseq`/`aaseq` methods are unsupported: rows must be one of those four types. |
| `TestAlignment#test_consensus_*`, `test_consensus_iupac_*` (all 79 `yields_correct_ambiguous_bases` assertions; the repeated `h` case once) | adapted | As restated; the four-sequence threshold case also pins the tie rule (earliest first occurrence wins). |
| `TestAlignment#test_convert_match`, `test_convert_unmatch`, `test_convert_unmatch_multiple_sequences`, `test_convert_unmatch_different_match_char`, `test_match_line_protein`, `test_normalizebang_extends_sequences_with_gaps` | adapted | As restated. |
| `TestAlignment#test_convert_unmatch_different_length_sequences_truncates_seq_if_last_matched` | adapted (differs) | BioRuby removes a match mark one past the end of the first row (the test itself has a `TODO` doubting this) and keeps marks further out. Here every mark past the end of the first row is kept, so no residue is lost. |

BioRuby's `OriginalAlignment` mutators (`store`, `<<`, `shift`, `unshift`, `delete`, `merge`,
`purge`, `compact`, `isolate`, `rehash`, `replace_slice`), its readers (`readfiles`,
`do_align`, `FactoryTemplate`), and `to_fasta_array`/`to_fastaformat_array` have no tests at
the pinned commit. The mutators are unsupported (build a new alignment with `copy_with`);
readers and factories are in [Phase 5](#secondary-search-and-alignment-reports).

### Writer coverage

BioRuby has no tests for its writers. [`writers_spec.cr`](../spec/bio/alignment/writers_spec.cr)
compares ClustalW (with and without `seqnos` and case conversion), FASTA (default and wrapped,
with `avoid_same_name`), PHYLIP interleaved (default and a width rounded to tens) and sequential,
MOLPHY (default and with raw names), and MSF output for a protein and a nucleotide alignment with
the files in `spec/fixtures/alignment/`, which match BioRuby 2.0.6 byte for byte except for
two deliberate differences: MSF starts with `!!NA_MULTIPLE_ALIGNMENT` or
`!!AA_MULTIPLE_ALIGNMENT`, as GCG requires (BioRuby omits `!!`, and Biopython rejects its
files), and the MSF type of an alignment without an alphabet comes from `guess_alphabet`
(BioRuby's own guess reads nearly every alignment as protein). The spec reads every format
back with strict readers written from the format descriptions, including 200 random ragged
alignments with every gap symbol, random widths, and MSF checksums. As a one-off check,
Biopython 1.88 `Bio.AlignIO` read every ClustalW, PHYLIP (`phylip`, `phylip-sequential`), and
MSF output above, and every FASTA output with rows of equal length, back to the same
sequences; it has no MOLPHY reader.

### Alignment boundary specs

[`alignment_spec.cr`](../spec/bio/alignment_spec.cr) and
[`site_spec.cr`](../spec/bio/alignment/site_spec.cr) cover empty alignments, empty and all-gap
rows, rows of unequal length in every operation, interior and edge all-gap columns, every gap
mode on all-gap columns, consensus ties and thresholds 0 and 1 (and rejected values outside
them and NaN), case in consensus and match lines, custom gap symbols, residues outside printable
ASCII, duplicate, missing, and clashing names, mixed sequence types, negative and out-of-range
positions and slices, windows that do not fit, and caller lists changed after building. The
writer spec covers alignments with no rows or no columns (rejected before writing, except in
FASTA), all-gap columns and rows, names with spaces, line breaks, punctuation, leading
whitespace, and collisions within each format's width, the ClustalW name-width switch at 11
characters, invalid options, and gap symbols a strict FASTA reader rejects.
[`selective_require_spec.cr`](../spec/selective_require_spec.cr) compiles the model and each
writer on its own and checks that requiring the model registers no writer.

## Pathways and restriction enzymes

Read at the pinned BioRuby commit; no test source or data copied. The graphs, sequences, and
patterns are original; enzymes come from the invented `spec/fixtures/rebase/` files, since the
names in the upstream tests (`EcoRII`, `HincII`, `AarI`) are looked up in BioRuby's bundled
REBASE copy. The cut layouts of the three `analysis/` tests are bare positions on a digit ruler
and are restated as they are (see [`provenance.md`](provenance.md)). Expected values were
compared with BioRuby 2.0.6 on the same inputs, and the digest on 1,900 random cases.

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| `test/unit/bio/test_pathway.rb` | `Bio::Pathway`, `Bio::Relation` | adapted (partial) | [`pathway_spec.cr`](../spec/bio/pathway_spec.cr); `label` subgraphs unsupported. |
| `test/unit/bio/util/test_restriction_enzyme.rb` | `Bio::RestrictionEnzyme` | adapted (partial) | [`analysis_spec.cr`](../spec/bio/restriction_enzyme/analysis_spec.cr); no bundled REBASE. |
| `test/unit/bio/util/restriction_enzyme/test_single_strand.rb`, `test_single_strand_complement.rb`, `single_strand/test_cut_locations_in_enzyme_notation.rb`, `test_string_formatting.rb` | `SingleStrand`, `SingleStrandComplement`, `StringFormatting` | adapted | [`single_strand_spec.cr`](../spec/bio/restriction_enzyme/single_strand_spec.cr). |
| `test_double_stranded.rb`, `double_stranded/test_aligned_strands.rb`, `test_cut_location_pair.rb`, `test_cut_location_pair_in_enzyme_notation.rb`, `test_cut_locations.rb`, `test_cut_locations_in_enzyme_notation.rb` | `DoubleStranded` and its cut and alignment types | adapted | [`double_stranded_spec.cr`](../spec/bio/restriction_enzyme/double_stranded_spec.cr). |
| `test_analysis.rb` | `Analysis` | adapted | [`analysis_spec.cr`](../spec/bio/restriction_enzyme/analysis_spec.cr). |
| `analysis/test_calculated_cuts.rb`, `test_cut_ranges.rb`, `test_sequence_range.rb` | `CalculatedCuts`, `CutRanges`, `SequenceRange` | adapted | [`sequence_range_spec.cr`](../spec/bio/restriction_enzyme/sequence_range_spec.cr). |
| `test_cut_symbol.rb` | `CutSymbol` | unsupported | `set_cut_symbol` changes a global; the symbol is the constant `CUT_SYMBOL` (`^`). |
| `test_sorted_num_array.rb`, `test_dense_int_array.rb` | internal integer lists | replaced | Internal to BioRuby (its docs say not to use them); `Array` and `Set` replace them. |

### `test_pathway.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestMyGraph#test_cliquishness` | adapted | "gives each node's clustering coefficient"; the case upstream leaves out (one neighbor) is `nil`: "is nil for a node with one neighbor". |
| `TestRelation#test_comparison_operator`, `test_uniq` | adapted | "compares nodes in either direction and the value", "keeps one of each pair with uniq": `==` and `hash` stand for `===`/`eql?`. |
| `TestSampleGraph#test_to_matrix`, `test_to_matrix_fixed_index` | adapted | Rows instead of a `Matrix`; `order:` replaces writing to `index`. |
| `test_dump_matrix`, `test_dump_list` | adapted | Same layouts; node order comes from the relations. |
| `test_extract_subgraph_by_label` | unsupported | There is no mutable `label` hash; pass the labelled nodes to `subgraph`. |
| `test_extract_subgraph_by_list`, `test_extract_subgraph_retains_disconnected_nodes` | adapted | "extracts a subgraph by a list of nodes", "keeps disconnected nodes in a subgraph". |
| `test_undirected_cliquishness`, `test_small_world_aka_node_degree_histogram` | adapted | On `to_undirected`; the histogram is sorted by degree. |
| `test_breadth_first_search`, `test_bfs_shortest_path` | adapted | Same distances, predecessors, and path. |
| `test_depth_first_search` | adapted | Same timestamps and tree edges; back, cross, and forward edges are `{from, to}` pairs, all of them. |
| `test_dijkstra`, `test_bellman_ford` | adapted | Unreachable nodes are left out instead of `Infinity`. |
| `TestTopologicalSort#test_dfs_topological_sort` | adapted | An original DAG with a self-loop. |
| `TestWeightedGraph#test_dijkstra_on_weighted_graph`, `test_bellman_ford_on_negative_weighted_graph` | adapted | `with_relation` instead of `append`. |
| (no upstream test) `floyd_warshall`, `kruskal`, `to_undirected`/`to_directed`, `delete` | ported | Boundary specs below. |
| (no upstream test) `clique`, `common_subgraph` | ported / unsupported | Both raise `NotImplementedError` upstream; `cliques` lists maximal cliques, `common_subgraph` is not ported. |

Boundary specs cover inferred types, counts, neighbors, and `edge?`; `KeyError` for unknown
nodes in every method that takes one; extra nodes without edges; a repeated edge replacing the
value; `with_relation`/`without_relation` leaving the graph unchanged; converting between
directed and undirected; undirected relations given once and symmetric matrices; diagonal
values beside a self-loop; unreachable targets; Dijkstra rejecting negative values; negative
cycles that can and cannot be reached; Floyd–Warshall in given orders and through a negative
cycle; Kruskal on undirected, directed, and disconnected graphs with ties; maximal cliques with
self-loops, isolated nodes, a complete graph, and an empty graph; directed cliquishness; a cross
edge; a 200,000-node chain searched without recursion; and `Float64` and `Symbol` graphs.
The BFS path spec also checks a `false` node, so path reconstruction distinguishes it from
the root's `nil` predecessor.

### Restriction enzyme tests

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_restriction_enzyme.rb` `test_rebase`, `test_enzyme_name` | adapted | On a `Bio::REBASE` read from the fixtures: "looks enzymes up in a REBASE read from local files", "tells enzyme names apart, ignoring case". `RestrictionEnzyme.rebase` (bundled YAML) is unsupported. |
| `test_single_strand.rb`, `test_single_strand_complement.rb` (all cases) | adapted | Run for both classes; `assert_equal(String, strand)` becomes `strand.to_s`. The commented-out `x` and `nil` cases are a validation error and a compile error. `test_to_re` is empty upstream; "accepts upper case and ambiguity codes, and matches them". |
| `single_strand/test_cut_locations_in_enzyme_notation.rb` (all cases) | adapted | `nil` cuts fail to compile. |
| `test_string_formatting.rb` (all cases) | adapted | Module functions instead of a mixin. |
| `test_double_stranded.rb` `test_primary`, `test_complement`, `*_with_cut_symbols`, `test_cut_locations*` | adapted | The REBASE enzyme (`@obj_13`..`@obj_15`, `EcoRII`) is `DemCI` from the fixtures. |
| `test_double_stranded.rb` `test_argument_error` | adapted | A four-cut pair raises `ArgumentError`; an unknown name raises `KeyError` (BioRuby: `ArgumentError`). |
| `double_stranded/test_aligned_strands.rb` (all cases) | adapted | `AlignedStrands` is a module; its argument errors are on `align`. |
| `double_stranded/test_cut_location_pair*.rb`, `test_cut_locations*.rb` (all cases) | adapted | Pairs are structs (`to_a` gives the array); a `String` argument fails to compile. |
| `test_analysis.rb` `test_cut`, `test_cut_without_permutations` | adapted | Original sequences; the `EcoRII`/`HincII` cases use fixture enzymes and a `ccwgg` enzyme cutting at -1/5. |
| `test_analysis.rb` `test_cut_from_bio_sequence_na`, `test_view_ranges` | adapted | `cut_with_enzyme(s)`; `:no_cuts_found` is `Status::NoCutsFound`. |
| `test_analysis.rb` `@obj_98`, `@obj_99` (empty sequence) | adapted | `Status::SequenceEmpty` and empty `Fragments`. |
| `analysis/test_calculated_cuts.rb` (all cases) | adapted | `test_strands_for_display_current` is empty upstream; drawings are not cached. |
| `analysis/test_cut_ranges.rb`, `test_sequence_range.rb` (all cases) | adapted | `include?` is `includes?`. |

Boundary specs cover overlapping sites in every order with their positions; sites on the
complementary strand of a non-palindromic enzyme (which BioRuby misses), cut in mirror image;
a palindromic site searched once; single-strand nicks leaving one fragment; blunt, staggered,
and excising double-strand cuts; an enzyme cutting twice on each strand (`DemEI`); an enzyme
without cuts (`DemFI`); interrupted palindromes; cuts outside the site and negative cuts;
padding that needs flanking bases; `max_permutations`; BioRuby's permutation order; sequence
normalization; errors for names without `rebase:`, unknown names, invalid patterns, pairs
without a cut on each strand, repeated cuts, and REBASE entries with unequal cuts; and
`SequenceRange` and `CalculatedCuts` bounds. The digest makes no network calls, so no spec
needs the `network` tag.
Additional digest regressions cover three sites whose competition forms a chain and asymmetric
competition in either enzyme order. Every competing site is included in permutation limits and
the partial digest.

## External programs

Read at the pinned BioRuby commit; no test source or data copied. The functional tests run
`test/data/command/echoarg2.sh`, `sort`, and `ls`; the specs restate their cases with original
argument strings and run only the scripts in [`spec/support/command/`](../spec/support/command),
written for this shard, so the default suite needs no external bioinformatics binary.

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| `test/functional/bio/test_command.rb` | Running programs: arguments, standard input, working directory; temporary directories | adapted (partial) | [`command_spec.cr`](../spec/bio/command_spec.cr); per-case status below. |
| `test/unit/bio/test_command.rb` | Shell escaping, command-line strings, CGI parameters | unsupported | No command is passed through a shell, so there is nothing to escape; per-case status below. |
| `test/network/bio/test_command.rb` | `read_uri`, `start_http`, `new_http`, `post_form`, `post` | unsupported | Crystal's `HTTP::Client` covers these; the network clients post through `Bio::NCBI::Transport` (see [NCBI E-utilities](#ncbi-e-utilities-pubmed-and-medline)), not the process runner. |

### `test_command.rb` cases

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `FuncTestCommandCallSimple`, `FuncTestCommandCallWithSpace`, `FuncTestCommandCallMisc1` (`test_call_command`, `test_call_command_popen`) | adapted | "literal arguments": the program receives every argument unchanged, checked for all arguments (NUL-separated), not only the second one. The block form of `run` yields standard output; input is passed as `input:` instead of through a two-way `IO`. |
| The same classes, `test_call_command_open3` | adapted | `run` returns a `Result` with `stdout` and `stderr`, read concurrently. |
| `test_call_command_fork` (all three classes), `test_query_command_fork`, `test_call_command_fork_chdir`, `test_query_command_fork_chdir` | unsupported | Ruby 1.8 `fork` fallbacks; there is one implementation, on `Process.new`. |
| `FuncTestCommandQuery#test_query_command`, `test_query_command_popen` | adapted | `.query` with no input gives `""`, and with input returns the program's output; `echo_stdin.sh` replaces `sort`. |
| `FuncTestCommandQuery#test_query_command_open3` | adapted | `run(cmd, input:)` returns both outputs. |
| `FuncTestCommandChdir` (`call_command`, `call_command_popen`, `query_command`, `query_command_popen` with `:chdir`) | adapted | `chdir:` on `run`, the block form, and `query`; `env.sh` prints `pwd -P` instead of listing a temporary file with `ls`. |
| `FuncTestCommandBackports#test_remove_entry_secure`, `test_mktmpdir_with_block`, `test_mktmpdir_without_block`, `FuncTestCommandTmpdir` (all 4) | deferred | Temporary directories are not part of the runner. `Bio::PAML::Runner`, the first wrapper that needs one, makes and removes its own ([`paml/runner_spec.cr`](../spec/bio/paml/runner_spec.cr) "leaves no temporary directory behind"); a public helper waits for a second user. |
| `TestCommand#test_command_constants`, `test_escape_shell*`, `test_make_command_line*` | unsupported | No shell strings are built. `Bio::CommandError#message` shows the command with `Process.quote` for display only. |
| `TestCommand#test_safe_command_line_array*` | unsupported | `Process.new` takes the program and arguments separately, so a one-element command needs no rewriting; `argv[0]` cannot be set. |
| `TestCommand#test_make_cgi_params_*` | unsupported | `URI::Params` encodes form bodies; `Bio::NCBI::REST` builds its requests with it. |

### External program boundary specs

[`command_spec.cr`](../spec/bio/command_spec.cr) covers arguments with spaces, quotes,
backslashes, tabs, newlines, `;`, `|`, `&&`, redirections, `$VAR`, `${VAR}`, backticks, `$(...)`,
globs, `~`, `#`, leading dashes, `--`, empty and blank arguments, and non-ASCII text, with a
marker file showing that no substitution or redirection ran; a program path containing spaces,
quotes, `;`, and `$(...)`; a whole command line given as the program name; an empty command;
missing, non-executable, and not-on-`PATH` programs (`CommandError` with the `File::Error` as
`cause`); a missing working directory; nonzero exits with stdout and stderr kept, `check: false`
and `Result#check!`; a program killed by `SIGTERM`; shell-quoted commands in error messages; empty
default input; `String`, `Bytes` (including invalid UTF-8), and `IO` input; a read error on the
input `IO`; 1 MiB on stderr, then stdout, then 1 MiB of input echoed back without deadlock; a
program that exits without reading 4 MiB of input; merged and cleared environments; output
streamed while the program waits on its input; 2 MiB read in chunks; unread output discarded with
the status still checked; a block that raises, which kills the program; an input `IO` that never
ends, with the program exiting before, after, or without reading it, and with a nonzero exit;
and timeouts: `SIGTERM` within the limit with stderr kept, `check: false`, `SIGKILL` for a program
that ignores `SIGTERM`, a child process holding the output pipes open (capturing and streaming),
a streaming block reading the output, a program that finishes in time, and non-positive
`timeout`/`kill_after`.
[`selective_require_spec.cr`](../spec/selective_require_spec.cr) compiles
`bio-crystal/bio/command` on its own.

## BLAST

Read at the pinned BioRuby commit; no test source copied. The specs restate the cases on the
four BioRuby reports imported into `spec/fixtures/blast/bioruby/` (see
[`provenance.md`](provenance.md)) and add original BLAST+ 2.16.0 reports of invented sequences.
No spec needs BLAST+: the runner's specs run [`fake_blast.sh`](../spec/support/command/fake_blast.sh),
and one example tagged `blast` searches with a local BLAST+ when `blastp` is on `PATH`.

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| `test/unit/bio/appl/blast/test_report.rb` | `Bio::Blast::Report` (XML, tabular), `Bio::Blast::Default::Report` (text): report, iteration, hit, HSP | adapted | [`bioruby_spec.cr`](../spec/bio/blast/bioruby_spec.cr); per-case status [below](#test_reportrb). |
| `test/unit/bio/appl/test_blast.rb` | `Bio::Blast.reports`, `reports_xml`; the `blastall` factory | adapted (partial) | `reports` in [`bioruby_spec.cr`](../spec/bio/blast/bioruby_spec.cr); the factory as `Bio::Blast::Runner`; per-case status [below](#test_blastrb). |
| `test/unit/bio/appl/blast/test_ncbioptions.rb` | `Bio::Blast::NCBIOptions`: parsing and normalizing legacy option strings | unsupported | The runner takes an argument array and never splits a string; options it sets itself are rejected ([`runner_spec.cr`](../spec/bio/blast/runner_spec.cr) "arguments"). |
| `test/unit/bio/appl/blast/test_rpsblast.rb` | RPS-BLAST text reports | adapted (partial) | `Bio::Blast::RPSBlast`; see [below](#secondary-search-and-alignment-reports). `Runner` also runs `rpsblast` and `rpstblastn`. |
| `test/unit/bio/appl/bl2seq/test_report.rb` | Legacy `bl2seq` reports | adapted | `Bio::Blast::Bl2seq`; see [below](#secondary-search-and-alignment-reports). BLAST+ replaced `bl2seq` with `-subject`, which `Runner.new(program, subject: path)` passes. |
| `test/network/bio/appl/test_blast.rb` | Searches through GenomeNet | unsupported | Needs the GenomeNet BLAST service (`appl/blast/genomenet.rb`), planned only if it is still live. |
| `test/network/bio/appl/blast/test_remote.rb` | Remote database lists (`Bio::Blast::Remote`) | deferred | Remote BLAST (NCBI URL API) is its own `plan.md` 0.6.0 item; local BLAST+ already searches remotely with `options: ["-remote"]`. |
| `test/unit/bio/io/flatfile/test_autodetection.rb` (`test_blast`, `test_blastxml`) | Detecting BLAST text and XML | adapted | `Bio::Blast.detect` ([`blast_spec.cr`](../spec/bio/blast_spec.cr) ".detect"); `2.2.15.blastp.m7` is not imported, so `b0002.faa.m7`, `blastp-multi.m7`, and original XML stand in. BLAST is not registered with `Bio::FormatDetector`, since its reports are not `Bio::DB` entries. |

### `test_report.rb`

BioRuby runs one set of cases on XML (REXML and XMLParser back ends), text, tabular, and a
multi-query XML report. Here one model and reader per layout serve them all; differences are
listed per case.

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestBlastReport`, `TestBlastReportREXML` (`b0002.faa.m7`): `program`, `version`, `reference`, `db`, `query_*`, `parameters`, `matrix`, `expect`, `gap_*`, `filter`, `pattern`, `entrez_query`, `inclusion`, `sc_*`, `statistics`, `db_*`, `hsp_len`, `eff_space`, `kappa`, `lambda`, `entropy`, `message` | adapted | "XML" in [`bioruby_spec.cr`](../spec/bio/blast/bioruby_spec.cr). `parameters` and `statistics` are structs, not hashes; `expect`, `eff_space`, and gap costs are `Float64`. |
| The same, `test_iterations`, `test_each_iteration`, `test_each_hit`, `test_hits` | adapted | `iterations`, `each_iteration`, `hits`, `each_hit`, read-only `Slice`s ([`blast_spec.cr`](../spec/bio/blast_spec.cr) "Bio::Blast::Report"). |
| `TestBlastReportIteration*` (`hits`, `statistics`, `num`, `message`) | adapted | Every layout; `num` is the number BLAST writes (XML `Iteration_iter-num`, text round). |
| `TestBlastReportHit*` (`hsps`, `num`, `hit_id`, `len`, `target_*`, `definition`, `accession`, `evalue`, `bit_score`, `identity`, `overlap`, sequences, `midline`, starts and ends, `lap_at`) | adapted | `lap_at` is a tuple. |
| `TestBlastReportHit*#test_Hit_query_id`, `query_def`, `query_len` | adapted | On `Report` and `Iteration`, which hold the query; hits do not repeat it. |
| `TestBlastReportHsp*` | adapted | `percent_identity` is computed from `identity`/`align_len` when the layout does not give it; `mismatch_count` and `gap_opens` come only from tabular columns; `density` and `pattern_*` from legacy XML. |
| `TestBlastReport*XMLParser` (all) | unsupported | One XML back end (libxml2's `XML::Reader`). |
| `TestBlastReportDefault` (`b0002.faa.m0`) | adapted, with differences | "text" in [`bioruby_spec.cr`](../spec/bio/blast/bioruby_spec.cr). `reference` drops its `Reference:` label. `kappa`, `lambda`, `entropy` are the gapped values, as in XML (BioRuby: ungapped); BioRuby's are `Statistics#ungapped_*`, and its `gapped_*` are `kappa`, `lambda`, `entropy`. `statistics` and `hsp_len`, which BioRuby leaves out for text, are read. |
| `TestBlastReportHitDefault`, `TestBlastReportHspDefault` | adapted | Masked residues stay `X` in `qseq` and spaces in `midline`; frames are `nil` for BLASTP; `hit_id` is the definition's first word (BioRuby leaves it out). |
| `TestBlastReportTabular`, `...IterationTabular`, `...HitTabular`, `...HspTabular` (`b0002.faa.m8`) | adapted, with a difference | "tabular" in [`bioruby_spec.cr`](../spec/bio/blast/bioruby_spec.cr): every field the twelve columns lack is `nil` and `parameters`/`statistics` are empty. `query_def` is `nil` (BioRuby repeats the identifier). |
| `TestBlastReportMulti*` (`blastp-multi.m7`): `reports`, per-report header, query, hits, statistics | adapted | "several queries in one XML document" in [`bioruby_spec.cr`](../spec/bio/blast/bioruby_spec.cr). Every reader gives one report per query, so `reports` is the reader's list; the iterations `blastall` 2.2.18 left out become empty reports, as in BioRuby. The overall report's own fields (BioRuby: the first query's) have no equivalent. |
| `TestBlastReport*Multi` hit, iteration, and HSP cases | adapted | As above; `target_id` is the accession. |

### `test_blast.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_blast_reports_format0`, `_format7`, `_format8`, `..._with_block`, `..._with_parser`, `test_blast_reports_xml*`, `test_parse_result` | adapted | `Bio::Blast.reports` and `.open` detect each layout, or use the one given ([`bioruby_spec.cr`](../spec/bio/blast/bioruby_spec.cr) "test_blast.rb", [`blast_spec.cr`](../spec/bio/blast_spec.cr)). |
| `test_new`, `test_program`, `test_db`, `test_options`, `test_blastll`, `test_self_local`, `test_make_command_line*` | adapted | `Bio::Blast::Runner.new(program, db:, options:)` and `#command`, which runs the BLAST+ program instead of `blastall -p` ([`runner_spec.cr`](../spec/bio/blast/runner_spec.cr) "arguments"). |
| `test_new_opt_string`, `test_option`, `test_option_set*` | unsupported | Options are an array, never a string to split. |
| `test_server`, `test_self_remote` | deferred | Remote BLAST (see `test_remote.rb`). |
| `test_matrix`, `test_filter`, `test_parser`, `test_output`, `test_format` | unsupported | Accessors of BioRuby's factory state; the runner passes these as options and returns parsed reports. |
| `test_query`, `test_exec_local`, `test_exec_genomenet`, `test_exec_ncbi` | no upstream assertions | Empty upstream. [`runner_spec.cr`](../spec/bio/blast/runner_spec.cr) "queries" and "failures" run a recorded report through the runner. |

### BLAST boundary specs

The readers' specs cover, on real BLAST+ output: several queries; a query without hits (text
`***** No hits found *****`, XML `Iteration_message`, an `-outfmt 7` block with `0 hits found`,
nothing at all in `-outfmt 6`); several hits and several HSPs per hit; bit scores, raw scores,
E-values, identities, positives, and gaps; reverse-strand and negative-frame coordinates and
their spans; BLASTX and TBLASTN frames; gapped alignments and wrapped definitions; PSI-BLAST
rounds and convergence; hits listed in a text summary without alignments, and legacy `e-110`
E-values. [`blast_spec.cr`](../spec/bio/blast_spec.cr) checks that the blastp, blastn, and
blastx searches give the same queries, hits, coordinates, spans, scores, and aligned sequences
in text, XML, and tabular form, and that each reader returns its first report having read only
the start of an input of a megabyte or more. Malformed reports raise `Bio::ParseError` with
the line, byte (text, tabular), and query: text before the program line, a hit before
`Query=`, missing query or hit lengths, malformed `Score`, `Identities`, `Strand`, `Frame`, and
`Lambda` lines, summary lines without scores, HSPs without alignment rows, malformed, unpaired,
or unequal `Query`/`Sbjct` rows, and input that ends inside an alignment
([`text_spec.cr`](../spec/bio/blast/text_spec.cr)); rows with the wrong column count, invalid
numbers, frames, or strands, `# Fields:` lines without required columns, rows of another query
in a block, and blocks whose rows differ from their `# N hits found`
([`tabular_spec.cr`](../spec/bio/blast/tabular_spec.cr)); malformed and truncated XML, other
roots such as BLAST XML2, invalid numbers, HSPs without required fields, and an empty document,
with external entities never loaded ([`xml_spec.cr`](../spec/bio/blast/xml_spec.cr)). The
runner's specs check argument arrays (shell metacharacters stay literal), reserved options,
unknown programs, `db:`/`subject:`, standard input from text, `IO`, and sequences, and failures:
a nonzero exit with BLAST's message, a failed exit winning over a parse error, unparsable output
after success, a missing program, and a timeout
([`runner_spec.cr`](../spec/bio/blast/runner_spec.cr)).
[`selective_require_spec.cr`](../spec/selective_require_spec.cr) compiles `bio-crystal/bio/blast`
and `bio-crystal/bio/blast/xml` on their own and checks that `require "bio-crystal"` leaves the
XML reader, and libxml2, out.

## Secondary search and alignment reports

Issue #36 (`plan.md` Phase 5, optional 0.6.0 coverage). Read at the pinned BioRuby commit; no test
source copied. The cases are restated on BioRuby's fixtures where it has them (HMMER, ClustalW,
MSF, sim4, bl2seq, RPS-BLAST; imported as recorded in [`provenance.md`](provenance.md)) and on
original fixtures otherwise (FASTA `-m 10`, BLAT, Spidey, WU-BLAST, aligned FASTA, MUSCLE and
T-Coffee `.aln`). Every parser reads saved text and needs no program installed. Runners use
`Bio::Command` argument arrays and are checked against
[`fake_report.sh`](../spec/support/command/fake_report.sh) and
[`fake_aligner.sh`](../spec/support/command/fake_aligner.sh); WU-BLAST and Spidey, which are
discontinued, are parser-only. Each model documents its coordinate convention (one-based closed
as the program prints it, plus zero-based `Bio::Span`s), and fields a report does not give are
`nil`.

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| `test/unit/bio/appl/hmmer/test_report.rb` | `Bio::HMMER::Report` (hmmpfam, hmmsearch), `Hit`, `Hsp` | adapted (partial) | [`hmmer_spec.cr`](../spec/bio/hmmer_spec.cr); per-case status below. |
| `test/unit/bio/appl/test_fasta.rb` | `Bio::Fasta` factory | adapted (partial) | `Bio::Fasta::Runner` in [`fasta_search_spec.cr`](../spec/bio/fasta_search_spec.cr); the `-m 10` report has no upstream test. |
| `test/unit/bio/appl/clustalw/test_report.rb` | `Bio::ClustalW::Report` | adapted | [`readers_spec.cr`](../spec/bio/alignment/readers_spec.cr). |
| `test/unit/bio/appl/mafft/test_report.rb` | `Bio::Alignment::MultiFastaFormat` | adapted | [`readers_spec.cr`](../spec/bio/alignment/readers_spec.cr), restated with original sequences. |
| `test/unit/bio/appl/gcg/test_msf.rb` | `Bio::GCG::Msf` | adapted | [`gcg_spec.cr`](../spec/bio/gcg_spec.cr). |
| `test/unit/bio/appl/sim4/test_report.rb` | `Bio::Sim4::Report` and its parts | adapted | [`sim4_spec.cr`](../spec/bio/sim4_spec.cr). |
| `test/unit/bio/appl/blast/test_rpsblast.rb` | RPS-BLAST reports and splitter | adapted (partial) | [`extensions_spec.cr`](../spec/bio/blast/extensions_spec.cr). |
| `test/unit/bio/appl/bl2seq/test_report.rb` | Legacy bl2seq reports | adapted | [`extensions_spec.cr`](../spec/bio/blast/extensions_spec.cr). |
| (none) | WU-BLAST, BLAT, Spidey, GCG sequences, MUSCLE/ProbCons/T-Coffee factories | ported | No upstream tests; original fixtures and boundary specs below. |

### Per-case status

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestHMMERReportClassMethods`, `TestHMMERReportConstants` | adapted / unsupported | `Bio::HMMER.reports` returns one report per query. `RS`/`DELIMITER` are FlatFile splitter constants with no equivalent. |
| `TestHMMERReportHmmpfam` (`program`, `parameter`, `query_info`, hits, `each*`, the nil hmmsearch sections) | adapted | Typed fields: `program_name`, `version`, `copyright`, `license`, `parameters`, `query_name`, `accession`, `description` (`[none]` is `nil`). |
| `TestHMMERReportHit` (accession, ids, description, scores, `num`, `each*`) | adapted | `name` serves `accession`/`hit_id`/`target_id`/`entry_id`; `num` is `domain_count`. |
| `TestHMMERReportHit#test_target_def`, `#test_append_hsp` | unsupported | `"<4> ..."` is not kept; hits are immutable. |
| `TestHMMERReportHsp` (domain, positions, ends, scores, sequences, `csline`, `rfline`) | adapted | `seq_from`/`hmm_to`… plus spans; `query_*`/`target_*` aliases are not kept (they swap between hmmpfam and hmmsearch; see `Report#query_is_model?`). |
| `TestHMMERReportHsp#test_query_frame`, `#test_target_frame` | unsupported | Always `1` in BioRuby; HMMER 2 does not search translated sequences. |
| `TestHMMERReportHmmsearch` (histogram, statistical detail, totals, top hits) | adapted | `statistical_detail` values are `Float64`; summaries are `TopHits` records. |
| `TestFastaInitialize`, `TestFasta#test_program`, `test_db`, `test_options`, `test_option` | adapted | `Runner.new(program, library, options:)` and `#command`; options are arrays. |
| `TestFastaInitialize#test_option_backward_compatibility`, `TestFasta#test_server`, `test_ktup`, `test_matrix`, `test_output`, `test_format*`, setters | unsupported | No option strings, mutable factory state, or GenomeNet server; the runner always asks for `-m 10`. |
| `TestFastaQuery` | no upstream assertions | Empty upstream; the runner spec runs a recorded report. |
| `TestClustalWReport*` (header, sequences, consensus, match line; with alphabet; `-seqnos`) | adapted | `alphabet:` replaces the `"PROTEIN"` argument; residue counts are checked. |
| `TestAlignmentMultiFastaFormat` | adapted | `entries` are `{name, residues}`; the alphabet replaces `@seq_method`. |
| `TestGCGMsf` (all) | adapted | `description` keeps its line breaks as BioRuby does. |
| `TestSim4Report*`, `TestSim4ReportHit*`, `SegmentPair*_exon`, `_intron*`, `SeqDesc`, `Segment` | adapted, with differences | Missing positions are `nil` (BioRuby `0`); `percent_identity` is `Float64` (BioRuby `"94"`); `Segment` is a record. |
| `TestRPSBlastSplitter` | unsupported | Byte offsets and SHA-1s of BioRuby's splitter chunks; the streaming reader keeps the header per report instead. |
| `TestRPSBlastReport`, `...Hit`, `...HSP` | adapted | Same values; `version_number` and `version_date` are new `Report` methods. |
| `TestBl2seqReport*` | adapted, with a difference | Header methods return `nil` instead of being undefined. |

### Boundary specs

Each module has original boundary specs: several queries per file and queries without hits
(HMMER `[no hits above thresholds]`, FASTA `!! No sequences`, WU-BLAST `*** NONE ***`, Spidey
`No alignment found.`, sim4 headers without exons); HMMER `CS`/`RF` rows, blank match rows, and
domains without alignments; ClustalW blocks without conservation lines and T-Coffee/MUSCLE headers;
MSF written by `MsfFormatter` read back; `to_gcg` output read back; PSL minus strands, translated
`pslx` (three bases per residue on both target strands), and headerless files; sim4 complement
hits and `A=0` exon lists; Spidey minus strands and intron flanks; FASTA reverse-complement
matches; WU-BLAST `Sum P(N)`, summary rows without alignments, strand groups, and frames. Each
malformed input raises `Bio::ParseError` with format and line: wrong column counts, bad numbers,
out-of-order or out-of-range positions, block lists of the wrong length, names that differ
between blocks, counts that disagree with the residues, and truncated sections. Runner specs check
argument arrays (spaces and `;` stay literal), reserved options, the temporary input file and its
removal, output read from standard output or the program's file, a failed exit with its standard
error, and missing or unparsable output. [`selective_require_spec.cr`](../spec/selective_require_spec.cr)
compiles each new module on its own.

## PAML

Read at the pinned BioRuby commit; no test source copied. The specs restate the cases on the
five BioRuby files imported into `spec/fixtures/paml/bioruby/` (see
[`provenance.md`](provenance.md)) and add original PAML 4.10.10 reports of an invented codon
alignment. No spec needs PAML: the runners' specs run
[`fake_paml.sh`](../spec/support/command/fake_paml.sh), which writes a recorded report to the
control file's `outfile`. BioRuby has no tests for baseml or yn00, whose report classes are
empty there.

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| `test/unit/bio/appl/paml/test_codeml.rb` | `Bio::PAML::Codeml` construction, parameters, control files, errors | adapted | [`paml/bioruby_spec.cr`](../spec/bio/paml/bioruby_spec.cr) "test_codeml.rb"; per-case status [below](#test_codemlrb). |
| `test/unit/bio/appl/paml/codeml/test_rates.rb` | `Bio::PAML::Codeml::Rates` | adapted | [`paml/bioruby_spec.cr`](../spec/bio/paml/bioruby_spec.cr) "test_rates.rb". |
| `test/unit/bio/appl/paml/codeml/test_report.rb` | `Bio::PAML::Codeml::Report` with two site models (M0/M3, M7/M8), `Model`, `PositiveSite(s)` | adapted | [`paml/bioruby_spec.cr`](../spec/bio/paml/bioruby_spec.cr) "codeml/test_report.rb"; per-case status [below](#codemltest_reportrb). |
| `test/unit/bio/appl/paml/codeml/test_report_single.rb` | Single-model report (`ReportSingle`) | adapted | [`paml/bioruby_spec.cr`](../spec/bio/paml/bioruby_spec.cr) "codeml/test_report_single.rb", through the same `Model` as multi-model reports. |

### `test_codeml.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestCodemlInitialize#test_new_with_one_argument`, `test_new_without_argument` | adapted | `Codeml.new(executable:)` and `#executable`; BioRuby's program is a positional argument. |
| `TestCodemlInitialize#test_new_with_two_argument`, `test_new_with_parameters` | adapted | Parameters are set over `Codeml::DEFAULTS`. |
| `TestCodeml#test_parameters` | adapted | `#parameters` is a `Control`; setting a key replaces its value. |
| `TestCodeml#test_load_parameters` | adapted | `Control.parse`; values are strings, as in BioRuby. |
| `TestCodeml#test_set_default_parameters` | adapted | Each runner starts from a copy of `DEFAULTS`, which changes to it leave alone. |
| `TestCodeml#test_dump_parameters` | adapted | `Control#to_s`, byte for byte. |
| `TestCodemlControlGeneration` (`create_control_file`) | adapted | `Control#write`; the obsolete class method is left out. |
| `TestControlFileUsage` | adapted | `Control.parse` of `control_file.txt`. |
| `TestExpectedErrorsThrown#test_error_thrown_if_seqfile_does_not_specified` | adapted | `ArgumentError` (BioRuby: `RuntimeError`). |

### `codeml/test_report.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestCodemlReportM0M3` (`models`, `num_sequences`, `num_codons`, `descr`, `significant`, `nb_sites`) | adapted | As BioRuby. |
| `TestCodemlReportM0M3#test_header`, `test_footer` | adapted | `header` keeps the leading blank line, so `=~ /seed/` is 1 as upstream; `footer` starts at "Naive Empirical Bayes". |
| `TestCodemlModelM0M3` (`tree_length`, `lnL`, `omega`, `dN_dS`, `kappa`, `alpha`, `classes`, M3 values) | adapted | `Model#tree_newick` is BioRuby's `tree` string; `Model#tree` parses it. `classes` are `RateClass` records with `p` and `w`. |
| `TestCodemlModelM0M3#test_to_s`, `test_m3_to_s` | adapted, with a difference | `Model#to_s` includes the `Model N:` heading, so the specs check that it contains the model's name rather than its offset. |
| `TestCodemlPositiveSiteM0M3`, `TestCodemlPositiveSitesM0M3` (`position`, `probability`, `dN_dS`, `p`, `w`, `to_a`, `graph`, `graph_omega`) | adapted | `to_a` is a tuple. |
| `TestCodemlReportM7M8` (`models`, `significant`, `nb_sites`, `sites`, graphs) | adapted | As BioRuby. |

### PAML boundary specs

[`paml_spec.cr`](../spec/bio/paml_spec.cr) checks, on PAML 4.10.10 output: control files in
order, from named options or a hash, with lists, booleans, floats, removal, merging, and
round trips; values that would add an option or a comment (spaces, `*`, `=`, newlines, control
characters), bad names, and non-finite floats raising `ArgumentError`; parsing comments,
spacing, and repeated keys; codeml site models M0, M1a, M2a, M3, M7, and M8 and a single model
without a heading, with header, likelihood, tree, kappa, omega, every site class, `Parameters
in M7`/`M8`, the branch table, NEB and BEB tables with standard errors and significance stars,
graphs, likelihood ratio tests, and unsupported pairs; aaml with gamma categories; baseml's
rate matrix and gamma; yn00's Nei-Gojobori matrix, Yang-Nielsen table, and LWL85, LWL85m, and
LPB93 estimates, with `nan` and `-1` kept; and aaml and baseml rates files. Malformed input
raises `Bio::ParseError` with the format and line: control lines without `=`, bad keys, empty
values; reports without a model, models without `lnL`, bad numbers, site, branch, and class
rows; yn00 without its tables, malformed rows, unknown sequence numbers; rates without a site
table or with short rows; input that is not UTF-8.
[`paml/runner_spec.cr`](../spec/bio/paml/runner_spec.cr) checks the files a run writes (control
file, PAML sequential alignment, tree file with branch marks kept and support dropped,
`aaRatefile`), absolute paths for existing relative files, the program's other files (`rates`),
names and rows PAML cannot read, failures (nonzero exit with standard error, no `outfile`, a
missing program), an `outfile` that is not a report, and that the temporary directory is
removed.

## PHYLIP

BioRuby has no tests for `lib/bio/appl/phylip/alignment.rb` or `distance_matrix.rb`, read at
the pinned commit only to list the behaviours to cover; no upstream data is imported. The specs
use invented alignments and PHYLIP 3.697 output for them. PHYLIP programs are interactive, so
there is no runner.

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| (none) | `Bio::Phylip::PhylipFormat`, `Bio::Phylip::DistanceMatrix` | no upstream tests | [`phylip_spec.cr`](../spec/bio/phylip_spec.cr) covers both, below. |

### PHYLIP boundary specs

[`phylip_spec.cr`](../spec/bio/phylip_spec.cr) checks interleaved and sequential alignments
with strict names that contain spaces, protein gaps, what `Bio::Alignment`'s PHYLIP writers
write, sequential rows whose continuation lines are not indented, a forced layout, relaxed
names, ignored digits and spaces and kept `.` and `?`, and seqboot's bootstrap replicates; and
square, lower-triangular, and upper-triangular distance matrices with continuation lines,
protdist's columns, relaxed names, dnadist's matrices for several replicates, and writing square
and lower-triangular matrices byte for byte as dnadist does. Malformed input raises
`Bio::ParseError` with the line and byte: bad headers, rows of the wrong length, too few rows,
non-ASCII residues, a second data set or matrix where one is expected, bad distances, rows that
fit no shape, and overlong lines.

## MEME and MAST

Read at the pinned BioRuby commit; no test source copied. The specs restate the cases on the
MAST hit list imported into `spec/fixtures/meme/bioruby/` (see [`provenance.md`](provenance.md))
and add original MEME suite 5.5.9 output of invented sequences with planted motifs. No spec needs
the MEME suite: the MAST runner's specs run
[`fake_report.sh`](../spec/support/command/fake_report.sh).

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| `test/unit/bio/appl/meme/test_motif.rb` | `Bio::Meme::Motif` (a MAST hit) | adapted, with a difference | `Bio::Meme::Mast::Hit` in [`meme_spec.cr`](../spec/bio/meme_spec.cr) "test_motif.rb". `strand` is a `Bio::Strand`; `length` counts both ends (21, BioRuby 20). |
| `test/unit/bio/appl/meme/mast/test_report.rb` | `Bio::Meme::Mast::Report` hit lists | adapted | [`meme_spec.cr`](../spec/bio/meme_spec.cr) "mast/test_report.rb"; bad data raises `Bio::ParseError` (BioRuby: `RuntimeError`). |
| `test/unit/bio/appl/meme/test_mast.rb` | `Bio::Meme::Mast` options and command | adapted (partial) | Per-case status [below](#test_mastrb). |

### `test_mast.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_config_defaults`, `test_command_to_be_run` | adapted | `#command` always has `-hit_list` and `-nostatus`, then the files. |
| `test_minimal_config`, `test_more_config` | adapted | The files are arguments and options an array (`options: ["-dna"]`). |
| `test_check_options_with_valid_opts`, `test_check_options_with_invalid_opts`, `test_check_options_with_empty_opts` | adapted, with a difference | Options are passed through as arguments; reserved ones, empty file names, and names starting with `-` raise `ArgumentError` when the runner is built. Files are not checked for existence (MAST reports a missing file as a `Bio::CommandError`). |
| `test_run` | no upstream assertions | Empty upstream. [`meme_spec.cr`](../spec/bio/meme_spec.cr) "runs MAST and parses its hit list" runs a recorded hit list through the runner. |

### MEME and MAST boundary specs

[`meme_spec.cr`](../spec/bio/meme_spec.cr) checks MEME text reports for DNA (both strands) and
protein, and MEME's minimal motif format: version, alphabet, strands, background, identifiers,
width, sites, llr, E-value, probability matrices, regular expressions, sites with flanks
(including one at a sequence start), MEME 4 headings without an alternative name, and that
every planted site comes back with its strand and one-based coordinates and its sequence at
`Site#span`; and MAST 5 hit lists on both strands, one strand, and proteins, MAST 4 and
BioRuby's six-field lists, and that MAST finds every planted site. Malformed input raises
`Bio::ParseError` with the line: a motif without a matrix, short or missing matrix rows, bad
numbers, malformed site rows and strands, sites of the wrong width, wrong field counts, and
hits that end before they start. The runner's specs check the argument array, reserved
options, file names that look like options, and failures.

## EMBOSS

BioRuby has no tests for `lib/bio/appl/emboss.rb`, read at the pinned commit only to list the
behaviours to cover. The specs use EMBOSS 6.6.0 output of invented sequences, and the runner's
specs run [`fake_report.sh`](../spec/support/command/fake_report.sh); no spec needs EMBOSS.

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| (none) | `Bio::EMBOSS.run`, `seqret`, `entret` | no upstream tests | [`emboss_spec.cr`](../spec/bio/emboss_spec.cr). `Bio::EMBOSS.new(command_line)` and `#exec`, which ran a shell string, are unsupported. |

### EMBOSS boundary specs

[`emboss_spec.cr`](../spec/bio/emboss_spec.cr) checks needle reports in the `srspair` and
`pair` formats and water reports: header, command line, names, matrix, penalties, identity,
similarity, gaps, score, sequences and markup column for column, one-based positions and
zero-based spans, local alignments, and lines of gaps only at the start and end. Malformed
reports raise `Bio::ParseError` with the line: no alignment, positions that do not match the
residues, malformed sequence lines, lines of different lengths, missing names, and bad numbers.
The runner's specs check argument arrays (shell metacharacters stay literal), program names,
reserved options, addresses that look like options, standard input for seqret, revseq, and
transeq, that EMBOSS's recorded revseq and transeq output matches bio-crystal's own reverse
complement and translation, needle and water defaults, and failures.

## NCBI E-utilities, PubMed, and MEDLINE

Read at the pinned BioRuby commit; no test source or data copied. BioRuby has no tests for
`lib/bio/io/ncbirest.rb`; its PubMed tests are network tests. The specs restate every case on
responses recorded from NCBI for this shard ([`spec/fixtures/eutils/`](../spec/fixtures/eutils);
see [`provenance.md`](provenance.md)) through a replaying transport, and repeat the PubMed
cases live in examples tagged `network`.

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| (none) | `Bio::NCBI::REST`: `einfo`, `esearch`, `esearch_count`, `efetch`, the `ESearch` and `EFetch` shortcut modules | no upstream tests | [`ncbi/rest_spec.cr`](../spec/bio/ncbi/rest_spec.cr). The shortcut modules (`ESearch.nucest`, `EFetch.protein`, ...) are unsupported: pass the database and `rettype`. |
| `test/network/bio/io/test_pubmed.rb` | `Bio::PubMed`: `esearch`, `efetch`, `search`, `query`, `pmfetch` as instance and class methods | adapted (partial) | [`pubmed_spec.cr`](../spec/bio/pubmed_spec.cr), offline and `network`; per-case status [below](#test_pubmedrb). |
| `test/unit/bio/db/test_medline.rb` | `Bio::MEDLINE` fields, authors, `reference` | adapted | [`db/medline_spec.cr`](../spec/bio/db/medline_spec.cr); per-case status [below](#test_medlinerb). |

### `test_pubmed.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_esearch` | adapted | "returns PMIDs as strings" and the live "searches, counts, and pages": PMIDs are integer strings. |
| `test_esearch_count` | adapted | `#count`, which sends `rettype=count`. |
| `test_esearch_retmax_retstart` | adapted | Live: `search(retstart:, retmax:)` pages are disjoint and cover 35 PMIDs. Offline, `REST#esearch_ids` pages are checked request by request ([`ncbi/rest_spec.cr`](../spec/bio/ncbi/rest_spec.cr) "#esearch_ids"). |
| `test_efetch`, `test_efetch_str`, `test_efetch_multiple` | adapted | "parses one MEDLINE record per PMID, given as strings or integers": `efetch` returns `Bio::MEDLINE` records rather than their text (`efetch_text` gives the text). |
| `test_efetch_single_xml`, `test_efetch_multiple_xml` | adapted | `efetch_xml` asks for `retmode=xml` and returns one `PubmedArticleSet` per batch. |
| `test_search` | adapted | `search` returns a `Bio::NCBI::SearchResult` page of 20 PMIDs by default, as BioRuby's 20-ID `search` did. |
| `test_query`, `test_query_single_str`, `test_query_multiple`, `test_pmfetch`, `test_pmfetch_str` | unsupported | Deprecated in BioRuby in favour of `efetch`; `efetch_text(pmids).join("\n")` gives the same text. |
| `FuncTestPubmedClassMethod` (all of the above as class methods) | unsupported | No class-method forms: a `Bio::PubMed` holds its client, whose email, key, and rate limiter it uses. |

### `test_medline.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestMEDLINE_20146148#test_self_new`, `test_pmid`, `test_ta`, `test_vi`, `test_ip`, `test_pg`, `test_pages`, `test_dp`, `test_year`, `test_ti`, `test_ab`, `test_so`, `test_mh`, `test_ad`, `test_doi`, `test_pii`, `test_pt` | adapted | "a PubMed record (20739307)": the same fields on a recorded record instead of BioRuby's modified 20146148 record; `pages` also checks the expansion `2617-9` to `2617-2619`. `year` is an `Int32`. |
| `test_ui` | adapted | A missing `UI` is `nil`, not `""`. |
| `test_au`, `test_authors` | adapted | `au` is an array (BioRuby joins it with newlines); `authors` as BioRuby formats them. |
| `test_reference` | adapted | `#reference` equals a `Bio::Reference` built field by field. |
| `TestMEDLINE#test_authors` | adapted | "the AGILE record (16734914)", recorded from PubMed today (which spells one author `Kuhlmman`). |
| `test_authors_with_suffix`, `test_authors_with_last_name_all_caps` | adapted | "#authors", with the same one-line records. |

### E-utilities and MEDLINE boundary specs

[`ncbi/rest_spec.cr`](../spec/bio/ncbi/rest_spec.cr) checks each request's endpoint and form
(`tool`, `email`, `api_key`, custom tool and base URL, extra parameters, and parameters the
client sets itself, which raise); invalid IDs, ranges, batch sizes, and utility names, which
send nothing; EInfo lists and database descriptions; ESearch pages, counts, translations,
phrases not found, history sessions (new and existing, and a history of another database);
`esearch_ids` paging to the end, to a limit, a partial last page, and `limit: 0`; EFetch
batches of mixed string and integer IDs, the block form, an empty list, history paging, a
slice, and a set of unknown size; ESummary items, lists, nested items, missing items, partial
errors logged as warnings, and all-error responses; ELink link sets, per-ID requests, and
history links; EPost counts and sessions; `<ERROR>` responses (status 200) and HTTP 400 with
NCBI's message; malformed XML, missing elements, and bad numbers as `Bio::ParseError`; the
redacted API key and shortened ID lists in error URLs; retries after 502, 503, and 429 with
`Retry-After`, exponential backoff capped by `max_retry_delay`, exhausted retries with the
attempt count, HTML error pages, connection failures with the cause, `max_retries: 0`, and
404 not retried; the rate limit at 3 requests per second on a fake clock, no wait after an
idle period, retries spaced too, 10 per second with a key, limiters shared per key,
concurrent fibers on the system clock, and invalid rates. `HTTPTransport` is checked against a
local `HTTP::Server` (form body, content type, status and headers kept), a refused
connection, and a non-HTTP URL.
[`db/medline_spec.cr`](../spec/bio/db/medline_spec.cr) checks continuation lines, repeated
fields, CRLF, surrounding blank lines, empty values, malformed lines with their line number and
PMID, two records in one string, `pages` on single and multiple ranges, `doi` from `LID`,
author names without initials and with multi-word surnames, and the reader across tiny reads,
several blank lines, empty input, and line numbers over the whole input.
[`pubmed_spec.cr`](../spec/bio/pubmed_spec.cr) checks a PMID PubMed does not have and a
response that is not MEDLINE.
[`selective_require_spec.cr`](../spec/selective_require_spec.cr) compiles
`bio-crystal/bio/ncbi`, `bio-crystal/bio/pubmed`, and `bio-crystal/bio/db/medline` on their
own.

## Flat-file index

Read at the pinned BioRuby commit; no test source or data copied. BioRuby has no tests for
`lib/bio/io/flatfile/index.rb`, `indexer.rb`, or `bdb.rb`, so this table lists their behaviours
instead, checked by [`flat_file_index_spec.cr`](../spec/bio/io/flat_file_index_spec.cr).

| Upstream BioRuby path | Behaviour | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| (none) | Tests for any of the files below | no upstream tests | Crystal specs below. |
| `lib/bio/io/flatfile/index.rb` | `FlatFileIndex.open`, `search`, `search_namespaces`, `search_primary`, `include?`, `get_by_id`, `namespaces`, `primary_namespace`, `secondary_namespaces`, `close` | adapted | `Bio::FlatFileIndex.open`, `#locate` (with or without a namespace), `#[]`, `#[]?`, `#fetch_all`, `#raw?`, `#includes?`, `#get_by_id`, `#namespaces`, `#close`. Lookups return locations or parsed entries instead of a `Results` hash of strings. |
| `lib/bio/io/flatfile/index.rb` (`Flat_1`, `DataBank`, `FileID`) | Reading and writing the `flat/1` layout | adapted | Indexes written here open in OBDA readers (extra settings use `bio_crystal_` keys); hand-written OBDA indexes, `\0` padding, and bare format names open here ("opens indexes written by other OBDA implementations", "writes an OBDA flat/1 directory and reopens it", "pads records to a fixed width"). |
| `lib/bio/io/flatfile/index.rb` (`check_consistency`, `always_check_consistency`) | Rejecting changed sources by file size | adapted | Always on; the modification time is checked too, and every fetched record is split and parsed again to confirm its ID ("stale and truncated sources"). `#stale_sources` lists changed sources. |
| `lib/bio/io/flatfile/indexer.rb` (`makeindex`, `makeindexFlat`) | Building an index | adapted | `Bio::FlatFileIndex.build`, with the format given as a name, class, or detected. Sorting is in memory, so no external `sort` program or `sort_program` option. |
| `lib/bio/io/flatfile/indexer.rb` (`update_index`) | Adding sources and re-indexing changed ones | adapted | `Bio::FlatFileIndex.update`. BioRuby appends the new records of a changed file and keeps its old ones; here they are replaced, and stale secondary IDs are dropped ("re-reads changed sources ...", "drops the accessions of an entry another source takes its ID from"). A missing source raises instead of switching to `renew`; build again for that. |
| `lib/bio/io/flatfile/indexer.rb` (`GenBankParser`, `GenPeptParser`) | GenBank and GenPept namespaces | adapted | Primary `LOCUS` instead of `VERSION`, so entries without a `VERSION` can be indexed; secondary `ACCESSION` and `VERSION`. `GI` is not indexed (NCBI stopped assigning GI numbers in 2016). |
| `lib/bio/io/flatfile/indexer.rb` (`EMBLParser`, `SPTRParser`) | EMBL and UniProtKB namespaces | adapted | `ID` primary; `AC` and `SV` (EMBL), `AC` (UniProtKB). `DR` is not indexed. |
| `lib/bio/io/flatfile/indexer.rb` (`FastaFormatParser`) | FASTA namespaces | adapted | Primary `ID` (the first word) instead of a generated `UNIQUE` file:count key, so entries are fetched by ID; duplicate IDs follow `Bio::FlatFileIndex::Duplicates` ("duplicate IDs"). `ACC` holds header accessions; `id_string` and `word` are not indexed. |
| (none) | FASTQ | new | `ID` primary ("matches the positions FlatFile reports for the same source"). |
| `lib/bio/io/flatfile/indexer.rb` (`MaXMLSequenceParser`, `MaXMLClusterParser`, `BlastDefaultParser`, `PDBChemicalComponentParser`) | Other formats | unsupported | FANTOM is a planned skip ([FANTOM](#fantom)); BLAST reports are not `Bio::DB` entries; `Bio::PDB::ChemicalComponent` is not a `Bio::DB` entry and has no flat-file splitter. `Scheme.register` adds a `Bio::DB` format. |
| `lib/bio/io/flatfile/bdb.rb`, `MAGIC_BDB` | Berkeley DB indexes | skipped | Planned skip: no runtime dependencies in the core shard. Opening one raises `InvalidIndexError` naming it. An SQLite-backed index is planned as a separate optional shard. |
| `lib/bio/io/flatfile/index.rb` (`DEBUG`) | Debug output | unsupported | Warnings go to the `bio.flat_file_index` `Log`. |

Crystal boundary specs in [`flat_file_index_spec.cr`](../spec/bio/io/flat_file_index_spec.cr)
check offsets and lengths against the source bytes (leading blank lines, blank lines kept with a
header-only entry, wrapped FASTQ quality lines) and against `Bio::FlatFile`'s positions; 1,500
keys with shared prefixes found by binary search; duplicates within and across sources under
each policy, with nothing written when building fails; reopening an index; replacing an index
in place; a source that grew, shrank, was deleted, or was rewritten with the same size and time
(entries swapped, or an offset inside an entry); records past the end of a source; damaged,
truncated, foreign, and Berkeley DB indexes; updates that add, change, or keep sources, and
failed updates that leave the index byte-for-byte unchanged; FIFOs (rejected without opening),
directories, character devices, gzip files, pipes, and non-seekable `IO` wrappers; entries
without an ID; and malformed sources in strict and lenient mode.
[`selective_require_spec.cr`](../spec/selective_require_spec.cr) compiles
`bio-crystal/bio/io/flat_file_index` on its own.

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

## Sequence operations

Upstream tests for `Bio::Sequence`, `Bio::Sequence::NA`, `Bio::Sequence::AA`, and
`Bio::Sequence::DBLink`, read at the pinned BioRuby commit; no test source copied. Specs restate
the upstream inputs and expected values in Crystal.

BioRuby's `NA` and `AA` are mutable `String` subclasses, and `Bio::Sequence` forwards unknown
methods to them. Here `NA` and `AA` are immutable structs wrapping a `String` (not `String`s),
`Bio::Sequence` has explicit fields set through its constructor or `copy_with`, and every
operation returns a new value. So every `!` method (`complement!`, `dna!`, `rna!`,
`forward_complement!`, `reverse_complement!`, `normalize!`), element assignment (`seq[0, 1] =
'g'`), and the inherited `String` API are absent: the specs build the mutated input directly.
Other deliberate differences are listed per case.

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| `test/unit/bio/sequence/test_na.rb` | NA construction, complement, translation, metrics | adapted | [`na_spec.cr`](../spec/bio/sequence/na_spec.cr) "BioRuby test_na.rb and test_sequence.rb" and "translation frames"; per-case status below. |
| `test/unit/bio/sequence/test_aa.rb` | AA construction, weight, regex, codes, names | adapted | [`aa_spec.cr`](../spec/bio/sequence/aa_spec.cr) "BioRuby test_aa.rb and test_sequence.rb". |
| `test/unit/bio/test_sequence.rb` | NA/AA behavior through `Bio::Sequence` | adapted | Same specs; per-case status below. |
| `test/unit/bio/sequence/test_dblink.rb` | `DBLink` fields and EMBL/UniProt `DR` line parsing | adapted (partial) | [`annotations_spec.cr`](../spec/bio/annotations_spec.cr). `secondary_ids` is a read-only `Slice`. `parse_embl_DR_line`/`parse_uniprot_DR_line` are adapted in [`dblink_spec.cr`](../spec/bio/sequence/dblink_spec.cr), and `Bio::EMBL`/`Bio::UniProtKB` read `DR` lines with them ([EMBL and UniProtKB](#embl-and-uniprotkb)). |
| `test/unit/bio/sequence/test_compat.rb` | `to_s`, obsolete `to_fasta` | adapted (partial) | `to_s` returns the residues. `to_fasta` is obsolete in BioRuby; use `Bio::Fasta::Writer`. |
| `test/unit/bio/sequence/test_ruby3.rb` | `String` methods returning the subclass on Ruby 3 | unsupported | `NA`/`AA` are not `String` subclasses; call `String` methods on `#seq` and construct a new value. |
| `test/unit/bio/test_feature.rb` | `Bio::Feature`, qualifiers, `Bio::Features` | deferred | `Bio::Feature` holds its key, location text, and qualifiers ([`annotations_spec.cr`](../spec/bio/annotations_spec.cr)); locations, qualifier conversion, and the rest of the API come with #9 and #10. |
| `test/unit/bio/test_reference.rb` | `Bio::Reference` fields and citation formats | adapted (partial) | [`reference_spec.cr`](../spec/bio/reference_spec.cr); per-case status under [References and citation formats](#references-and-citation-formats). |
| `test/unit/bio/sequence/test_quality_score.rb` | Phred/Solexa conversion, score/probability conversion | adapted | [`quality_score_spec.cr`](../spec/bio/sequence/quality_score_spec.cr) "BioRuby test_quality_score.rb"; per-case status [below](#test_quality_scorerb). |
| `test/unit/bio/sequence/test_sequence_masker.rb` | Masking by enumerator, quality score, error probability | adapted | [`masker_spec.cr`](../spec/bio/sequence/masker_spec.cr) "BioRuby test_sequence_masker.rb"; per-case status [below](#test_sequence_maskerrb). |

### `test_na.rb` and the NA cases of `test_sequence.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestSequenceNANew` (all), `test_DNA_new_*`, `test_RNA_new_sequence` | adapted | The constructor removes spaces, tabs, and line breaks and lower-cases. |
| `test_forward_complement`, `test_reverse_complement`, `test_complement`, `test_*_sequence_complement` | adapted | Same results; `complement` is the reverse complement, as in BioRuby. The receiver is unchanged and there is no `!` form. Gaps and other symbols are kept, as BioRuby's `tr` does. |
| `test_splicing` (`join(1..5,8..15)`), `TestSequenceNACommon` | adapted | `splice` takes spans; a reverse-strand span is reverse-complemented. |
| `test_codon_usage` | adapted | `Hash(String, Int32)` of frame-1 codons. |
| `test_gc_percent`, `test_gc_content`, `test_at_content`, `test_gc_skew`, `test_at_skew` | adapted | `gc_percent` is an `Int32` rounded down, as in BioRuby; the ratios are `Float64`, not `Rational`. |
| `test_iliegal_bases`, `test_*_illegal_bases*` | adapted | `Array(Char)`, sorted and unique. |
| `test_molecular_weight`, `test_*_molecular_weight` | adapted | Same values for DNA and RNA. Ambiguity codes raise `ArgumentError`. |
| `test_to_re`, `test_dna_to_re`, `test_rna_to_re` | adapted | Same regex source; the regex ignores case. |
| `test_names`, `test_nucleic_acid_names` | adapted | `names` gives `"Adenine"`, ...; symbols that are not codes raise. |
| `test_dna`, `test_rna` | adapted | `dna`/`rna` return new values. `test_dna!`, `test_rna!` are unsupported (no mutation). |
| `TestSequenceNATranslation` frames 1-6 and -1 to -3, `TestNATranslate` | adapted | Same results. |
| `test_translate_7`, `test_translate_0` | adapted | Frames outside 1-6 and -1 to -3 raise `ArgumentError` instead of falling back to frame 1. |
| `test_translate_unknown_x`, `test_translate_unknown_o` | adapted | Same results. Unlike BioRuby, an ambiguous codon whose bases all give one residue translates to it (`ctn` is `L`). |
| `test_translate_given_codon_table` | adapted | `CodonTable[1].with("tga", 'U')` replaces `CodonTable.copy(1)` and assignment. |
| `test_dna_pikachu`, `test_rna_pikachu` | unsupported | A joke method in BioRuby's `compat.rb`. |
| `test_randomize_*` (NA), `test_NA_randomize_with_counts*` | adapted | As for `test_common.rb`. Inequality of two unseeded shuffles is checked with seeds. |
| `test_to_s`, `test_to_str`, `test_seq`, `test_push`, `test_concat`, `test_sum` | adapted / unsupported | As for `test_common.rb`. |
| `test_element_reference_operator_*` | adapted | `[start, count]` and ranges are zero-based, as in [`sequence_spec.cr`](../spec/bio/sequence_spec.cr). A single index (`seq[1]`) is not provided; use `seq.seq[1]` for the `Char`. |

### `test_aa.rb` and the AA cases of `test_sequence.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestSequenceAANew` (all), `test_AA_new_*` | adapted | The constructor removes whitespace and upper-cases. |
| `test_molecular_weight`, `test_amino_acid_molecular_weight` | adapted | Same values. |
| `test_to_re` | adapted | Same regex source. |
| `test_codes`, `test_names`, `test_amino_acid_codes`, `test_amino_acid_names` | adapted | Same lists. Symbols outside the table, including `*`, raise `ArgumentError`; BioRuby gives `nil`. |
| `test_amino_acid_randomize_*`, `test_aa_self_randomize` | adapted | As for `test_common.rb`. |

### `test_quality_score.rb`

BioRuby mixes its `Phred` and `Solexa` modules into FASTQ classes and converts arrays
(`q2p`, `p2q`, `convert_scores_to_solexa`, ...). Here `QualityScore::Phred` and
`QualityScore::Solexa` convert single `Int32`/`Float64` values (`error_probability`,
`from_error_probability`, `to_solexa`, `to_phred`), and `QualityScore.convert`,
`error_probabilities`, and `from_error_probabilities` convert lists between named
`QualityScoreType`s. The record's scale is the `Bio::Sequence#quality_score_type` field, not a
mixed-in `quality_score_type` method.

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestConverter`, `test_convert_scores_from_phred_to_solexa`, `test_convert_scores_to_solexa` (Phred) | adapted | Phred 1 to 100 give the same Solexa scores. Phred -20 to -1 raise `ArgumentError` (a Phred score cannot be negative); BioRuby returns scores below -6. Phred 0 gives -3077, as in BioRuby. |
| `test_convert_scores_from_solexa_to_phred`, `test_convert_scores_to_phred` (Solexa) | adapted | Same scores for Solexa -20 to 100. |
| `test_convert_nothing`, `test_convert_scores_from_phred`/`_to_phred` (Phred), `_from_solexa`/`_to_solexa` (Solexa) | adapted | `QualityScore.convert` with the same scale on both sides. |
| `test_quality_score_type` (Phred, Solexa) | adapted | `Bio::Sequence::QualityScoreType` is an enum; there is no mixin to ask. |
| `test_phred_q2p`, `test_q2p`, `test_self_q2p` (Phred) | adapted | Same probabilities, within the upstream relative tolerance, for Phred 0 to 100. Negative scores raise instead of giving 1.0. |
| `test_phred_p2q`, `test_p2q`, `test_self_p2q` (Phred) | adapted | The probabilities of Phred 0 to 100 read back to 0 to 100. |
| `test_solexa_q2p`, `test_q2p`, `test_self_q2p` (Solexa) | adapted | Same probabilities for Solexa -200 to 100, checked at ten upstream values and by reading every value back. |
| `test_solexa_p2q`, `test_p2q`, `test_self_p2q` (Solexa) | adapted | The same scores, -150 to 100, from both computed and upstream probabilities. Probability 1 gives -3077 where BioRuby gives `-Infinity` (`Int32` has none); still below -150, as upstream checks. |

### `test_sequence_masker.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_mask_with_enumerator`, `_longer_mask_char`, `_empty_mask_char`, `_shorter`, `_excess` | adapted | Same results. The mask is a `Char` or an ASCII `String`. A mask that changes the length drops quality scores and features, which would no longer line up (BioRuby keeps them misaligned). Values past the last residue are not read, so an endless enumerator works. |
| `test_mask_with_quality_score`, `test_mask` | adapted | Same result. A record without quality scores raises `ArgumentError`; BioRuby masks nothing. |
| `test_mask_with_error_probability` | adapted | Same result. Probabilities come from the scores and `quality_score_type` (BioRuby's settable `error_probabilities` field is not ported), so a record without a scale raises `ArgumentError`. |

## Shared contracts

Upstream tests for the contracts in [`CONTRACTS.md`](../CONTRACTS.md): coordinates, ownership,
detection, and record conversion. Read at the pinned BioRuby commit; no test source copied.

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| `test/unit/bio/test_location.rb` | INSDC location strings to `Bio::Location(s)` | adapted | [`location_spec.cr`](../spec/bio/location_spec.cr) "BioRuby test_location.rb"; per-case status below. |
| `test/unit/bio/test_db.rb` | `Bio::DB` base and tag/field access | adapted (partial) | Abstract entry contract adapted; tag tokenizers are Phase 2. Per-case status below. |
| `test/unit/bio/io/flatfile/test_autodetection.rb` | Format autodetection | adapted (partial) | Per-case status below. |
| `test/unit/bio/sequence/test_common.rb` | `Bio::Sequence::Common` methods | adapted (partial) | Per-case status below. String-subclass cases are unsupported. |
| `test/unit/bio/io/flatfile/test_buffer.rb` | `BufferedInputStream` (gets, ungets, prefetch, file-open arguments) | deferred | Ruby `IO` wrapper with no Crystal counterpart yet; Phase 2 FlatFile decides. The reader's own buffer reuse is checked in [`reader_spec.cr`](../spec/bio/db/fasta/reader_spec.cr) "buffer reuse and ownership". |

### `test_location.rb`

BioRuby flattens a location into a list of one-based `Location`s with a `join`/`order`
operator. Here `Bio::Locations` is a tree that keeps nested `join`, `order`, and `complement`
as written, its leaves hold zero-based `Bio::Span`s, and iterating it gives BioRuby's flattened
list. BioRuby's `carat` flag is `Location::Kind::Site`, `lt`/`gt` are span fuzziness, `xref_id` is
the span `accession`, and `sequence` is `Location#replacement`.

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_should_not_modify_argument` | adapted | Surrounding spaces are ignored; the argument is unchanged (Crystal strings are immutable). |
| `test_normal` (`123..456`, strand 1) | adapted | `bounds.to_one_based` is `{123, 456}` (BioRuby's `span`); the span is `122...456`, forward strand. BioRuby's `range` (`123..456`, one-based) is not provided; use `bounds.to_range` (zero-based). |
| `test_hat` (`754^755`) | adapted | A site is the empty span `754...754` with `site?` true. BioRuby's span of a site (`[754, 755]`) counts the two flanking bases; here the site covers no residues. |
| `test_complement` (`complement(53^54)`) | adapted | Reverse-strand empty span `53...53`. |
| `test_replace_single_base` | adapted | `replacement` is `"a"`. |
| `test_locations_roundtrip` (every `TestData` string) | adapted | All 40 strings parse and write back unchanged. |
| `test_locations_to_s` | adapted | Representative cases (`order` of complements with fuzzy and remote ends, `complement(order(...))`, `replace` of a site and a base) are built from fields and written. BioRuby builds `complement(order(...))` by reversing and complementing the leaves; here the tree holds a complemented `order`, and iterating it gives BioRuby's reversed list. |
| Cases BioRuby comments out as unsupported: within-positions (`(800.806)`), `one-of(...)`, `replace(1..1554,"L01572")` | adapted | Raise `Bio::LocationError` naming the unsupported syntax and its column. |
| `order(join(S72388.1:757..911,...),1..>139)` (unsupported upstream) | adapted | Nested operators parse and round-trip here. |
| `Locations#relative`, `#absolute`, `Location#range`, `<=>`, `==` with a range | deferred | Not exercised by upstream tests. Feature extraction is `Bio::Sequence#splice(feature)`; mapping coordinates between a sequence and a spliced feature, and features through slices and reverse complements, waits for a caller (likely the GenBank/EMBL readers in Phase 2). |

## Features and database links

Read at the pinned BioRuby commit; no test source copied. Features and links are immutable
here, so BioRuby's setters and in-place `append` become copies. Contract:
[`CONTRACTS.md`](../CONTRACTS.md#features-qualifiers-and-database-links).

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| `test/unit/bio/test_feature.rb` | `Bio::Feature`, `Feature::Qualifier`, `Bio::Features` | adapted (partial) | [`feature_spec.cr`](../spec/bio/feature_spec.cr) "BioRuby test_feature.rb"; per-case status below. |
| `test/unit/bio/sequence/test_dblink.rb` | `Bio::Sequence::DBLink` and `DR` line parsing | adapted | [`dblink_spec.cr`](../spec/bio/sequence/dblink_spec.cr) "BioRuby test_dblink.rb"; per-case status below. |
| `test/unit/bio/sequence/test_compat.rb` | Deprecated `Bio::Sequence` compatibility methods | unsupported | Deprecated in BioRuby; not ported. |
| `test/unit/bio/db/genbank/*`, `test/unit/bio/db/embl/*` feature and `DR` cases | Features and links read from records | adapted | See [GenBank](#genbank) and [EMBL and UniProtKB](#embl-and-uniprotkb); both writers meet the requirements in [`CONTRACTS.md`](../CONTRACTS.md#requirements-for-the-genbank-and-embl-writers-030). |

### `test_feature.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestQualifier#test_qualifier`, `#test_value` | adapted | Same fields. `Qualifier` also has `quoted?`, so `/codon_start=1` and `/note="1"` stay distinct. |
| `TestFeature#test_feature`, `#test_position`, `#test_qualifiers`, `#test_each` | adapted | Same results. |
| `TestFeature#test_locations` | adapted | `locations.first.to_one_based` is `{1, 615}`; BioRuby's `from`/`to` are one-based. |
| `TestFeature#test_append` | adapted | `with_qualifier` returns a copy with the qualifier last; the original is unchanged. |
| `TestFeature#test_append_nil` | unsupported | `with_qualifier` takes a `Qualifier` or a name, never `nil`; the compiler rejects the call. |
| `TestFeature#test_assoc` | adapted | `assoc` is deprecated upstream and keeps only the last value. `to_h` gives every value (BioRuby's `to_hash`) and `values` one name's. |
| `TestFeature#test_new` (no arguments) | unsupported | A key and a position are required; an empty feature cannot be written. |
| `TestFeatures` (all) | unsupported | `Bio::Features` is deprecated upstream; `Bio::Sequence#features` is a read-only `Slice(Feature)`, which already has `size`, `each`, and `[]`. |

### `test_dblink.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_database`, `test_id`, `test_secondary_ids` | adapted | Secondary identifiers are passed as a list, not as extra arguments. |
| `test_parse_embl_DR_line` | adapted | `parse_embl_dr_line` (snake case). Keeps everything after the second `;` as one identifier, as BioRuby does. |
| `test_parse_uniprot_DR_line` | adapted | `parse_uniprot_dr_line`. |

## Feature and database link boundary specs

[`feature_spec.cr`](../spec/bio/feature_spec.cr) covers repeated qualifiers in file order,
flags (`/pseudo`) against empty values (`/note=""`), `[]` and `[]?` on missing names and
flags, quoting defaults for every bare INSDC qualifier and overrides, doubled quotes, fuzzy
and remote locations, unsupported location text kept until parsed, features built from
`Bio::Locations`, circular and sized parsing, copies that leave the original and the caller's
list unchanged, and splicing a record's local, origin-crossing, and remote features.
[`dblink_spec.cr`](../spec/bio/sequence/dblink_spec.cr) covers empty database or id, `db_xref`
values with extra colons or missing parts, writing a link with secondary ids as a `db_xref`,
`DR` lines with and without the tag and period, two-field lines, and lines missing fields.

## References and citation formats

Read at the pinned BioRuby commit; no test source or data copied. `test_reference.rb` builds
its reference from inline values; [`reference_spec.cr`](../spec/bio/reference_spec.cr)
restates each case with an original reference of the same shape, and the expected strings are
BioRuby 2.0.6's output for that reference, except where a difference is listed. Field values
are typed: `volume`, `issue`, and `pubmed` are `String`s and `year` an `Int32`, where the
upstream test passes Ruby integers. Contract:
[`CONTRACTS.md`](../CONTRACTS.md#references-and-citation-formats).

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_authors`, `test_journal`, `test_volume`, `test_issue`, `test_pages`, `test_year`, `test_pubmed`, `test_abstract`, `test_url`, `test_mesh`, `test_affiliations` | adapted | Same values; lists are read-only `Slice`s. |
| `test_pubmed_url` | adapted (differs) | `https://pubmed.ncbi.nlm.nih.gov/<id>/`, the current PubMed address (BioRuby: `http://www.ncbi.nlm.nih.gov/pubmed/<id>`, which redirects there). `nil` without a PubMed ID (BioRuby `""`). |
| `test_format_general` | adapted | `format`, `format(:general)`, and `general`. |
| `test_format_endnote`, `TestReference_noURL#test_url`, `#test_format_endnote` | adapted | Same lines; without a `url`, `%U` is the PubMed URL above. A DOI is written as `%R`, which BioRuby leaves out. |
| `test_format_bibitem` | adapted | `bibitem(key = nil)`. |
| `test_format_bibtex` | adapted | Same entry. A missing field is left out (BioRuby writes `journal = {}`, `year = {}`, `volume = {}` for missing ones), and a DOI is written as `doi`. |
| `test_format_bibtex_with_arguments` | adapted | `bibtex(entry_type, key, fields:, omit:)`: a field BioRuby removes with `false` is named in `omit`. `format` takes only a style, so `format('bibtex', ...)` with options is the method call. |
| `test_format_nature`, `test_format_science`, `test_format_genome_biol`, `test_format_genome_res`, `test_format_nar`, `test_format_current`, `test_format_trends`, `test_format_cell` | adapted | `format(:nature)` and so on, and each method. BioRuby's case-insensitive style strings (`'Nature'`, `'genome biol'`, `'current biology'`) are `Reference::Style` members; `Style.parse("genome_biol")` reads a name. An unknown style does not compile, where BioRuby falls back to `general`. |
| `test_format_rd` | unsupported | RD (Ruby Document) is a Ruby documentation format with no escape syntax, so a field could not be written safely. |
| `TestReferences` (`test_append`, `test_each`) | unsupported | `Bio::References` is BioRuby's deprecated `compat/references.rb`; `Bio::Sequence#references` is a read-only `Slice(Reference)`. |

BioRuby's `embl` style has no test; it is not offered, as `Bio::EMBL::Writer` writes the
reference lines of a record.

### Reference boundary specs

[`reference_spec.cr`](../spec/bio/reference_spec.cr) also covers: the author-count thresholds
of `nature(short: true)` and `science` (four and five) and `trends` (two and three) with one,
three, four, and five authors; blank authors (left out, where BioRuby keeps them) and names
without a comma or space (`Otieno,W.K.` is `W.K. Otieno` in `science`, where BioRuby writes
` Otieno,W.K.`); a reference with no fields in every style, matching BioRuby's empty-string
output; line breaks, tabs, NUL, and U+2028 inside fields, which become one space so no EndNote
tag or BibTeX field can be injected; every LaTeX special character in BibTeX and bibitem
values, with balanced braces checked; authors containing the word `and`; URLs and DOIs with
spaces, braces, backslashes, and SICI punctuation; added and replaced fields, case-insensitive
names, `omit` winning over `fields`, sorting, and names longer than the column; invalid keys,
entry types, and field names, including a key made from a PubMed ID with a space; page ranges
written with `-`, `--`, or an en dash, and single pages (BioRuby turns `211--219` into
`211---219`); and PubMed IDs that are blank, padded, or need percent-encoding.

## Genetic maps

Read at the pinned BioRuby commit; no test source copied. `test_map.rb` builds its maps and
markers from inline names; [`map_spec.cr`](../spec/bio/map_spec.cr) restates each case with
original names and positions. Contract: [`CONTRACTS.md`](../CONTRACTS.md#genetic-maps).

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestMapSimple#test_attributes` | adapted | `name`, `type`, `length`, and `units` are getters set by the constructor; `length` is an `Int64?` checked against positions. The mapping lists are read-only copies. |
| `TestMapping#test_add_mapping_as_map`, `test_add_mapping_as_marker` | adapted | Both return the receiver. A position is a `Bio::Locations`, given as one or as INSDC text. BioRuby's `add_mapping_as_marker` without a location raises `NameError` (it names `Mappings`); here it adds an unplaced mapping. |
| `TestMapping#test_mapped_to?`, `test_contains_marker?` | adapted | Same results. |
| `TestMapping#test_mappings_as_map_each`, `test_mappings_as_marker_each` | adapted | `mappings_as_map` and `mappings_as_marker` are read-only `Slice`s. |
| `TestMapping#test_multiple_mappings_between_same_marker_and_map` | adapted | A mapping is added once per map, marker, and equal location, from either side. |
| `TestMapping#test_positions_on`, `test_mappings_on` | adapted | Positions are checked through `Locations#bounds` (zero-based), not BioRuby's `first.from`, which its own `FIXME` comments doubt. |
| `TestMapping#test_mapping_location_comparison` | adapted (differs) | `<=>` orders by the start, then the end, of the location's bounds (BioRuby compares the first part only), and raises `ArgumentError` for different maps (BioRuby `RuntimeError`). Two mappings at one position give `0`, but `==` is identity, so they stay distinct in hashes and `includes?` (BioRuby's `==` is `true`). |
| `TestMapping#test_raise_error_kind_of` | adapted | Passing something that is not a map or marker fails to compile, as does comparing a mapping with anything else; the spec compiles each call. |
| `TestActsLikeMap#test_mixin`, `TestActsLikeMarker#test_mixin`, `TestActsLikeMapAndMarker#test_mixin` | adapted | The modules keep the mapping lists themselves, so an including class declares nothing; a class can include both. Including them in a struct fails to compile. |

### Genetic map boundary specs

[`map_spec.cr`](../spec/bio/map_spec.cr) also covers: positions at the first and last unit of
a map, past its end (including one part of a `join`), on a map of length 0, a negative length,
and `Int64::MAX` on a map without a length; a `map_length` given by a custom map class; remote
positions and malformed text, which add nothing; `join`, `complement`, and fuzzy positions;
`ordered_mappings` with ties, unplaced mappings, joins, and complements, leaving the insertion
order of `mappings_as_map` unchanged; comparing unplaced mappings; identity equality and
hashing; one unplaced mapping per map beside placed ones; and lists that cannot be written to
and do not change after later additions.

## Location boundary specs

[`location_spec.cr`](../spec/bio/location_spec.cr) also covers: one-based to zero-based
conversion of ranges, bases, and sites (`1..1`, `1`, `1^2`, positions past `Int32::MAX`);
fuzzy ends on either end and on single bases; remote positions inside `complement`; nested
complement parity; circular origin crossing (`join(9..10,1..2)`, split `9..2`, `n^1`) and its
errors on linear or unsized molecules; positions past `sequence_length`; and malformed input,
each with the column it reports: empty text, position 0, reversed ranges, overflowing
positions, non-adjacent sites, missing or stray delimiters, unterminated strings, invalid
accessions, unsupported operators, non-ASCII text, long-text excerpts, and nesting beyond
`Locations::MAX_DEPTH`.

### `test_db.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestDB#test_entry_id` (`NotImplementedError`) | adapted | `entry_id`, `definition`, and `to_biosequence` are `abstract def`s, so a subclass that omits one fails to compile; no runtime spec is possible. [`db_spec.cr`](../spec/bio/db_spec.cr) checks a complete subclass. |
| `TestDB#test_open` | adapted | `Bio::DB.open(path) { \|reader\| }` opens a file as entries of the receiving class ([`flat_file_spec.cr`](../spec/bio/io/flat_file_spec.cr) "is available as Bio::DB.open"). |
| `TestDB#test_tags`, `test_exists`, `test_get`, `test_fetch` | adapted | On the tagged bases rather than `Bio::DB`, which holds no fields: `tags`, `exists?`, `get`, `fetch` in [`tagged_spec.cr`](../spec/bio/db/tagged_spec.cr). Missing tags give `nil` (BioRuby: `""`). |
| `TestNCBIDB#test_fetch`, `TestEMBLDB#test_fetch` | adapted | "BioRuby test_db.rb fetch cases" in [`tagged_spec.cr`](../spec/bio/db/tagged_spec.cr), restated with original text. |
| `test_p_toptag2array`, `test_p_subtag2array`, `test_p_entry2hash` | no upstream assertions | Empty upstream; field splitting, `subfields`, and grouping are specified in [`tagged_spec.cr`](../spec/bio/db/tagged_spec.cr). |
| `TestKEGGDB` | no upstream test | Commented out upstream; [`tagged_spec.cr`](../spec/bio/db/tagged_spec.cr) checks the 12-column default. |

### `test_autodetection.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_fastaformat` | adapted | Both BioRuby fixtures detect as `"FASTA"` ([`format_detector_spec.cr`](../spec/bio/format_detector_spec.cr)). |
| `test_fastanumericformat` | adapted | Numeric text is detected as `"QUAL"`, not FASTA, and `.auto` reads it with `Bio::FastaNumericFormat` ([`format_detector_spec.cr`](../spec/bio/format_detector_spec.cr), [`qual_spec.cr`](../spec/bio/db/fasta/qual_spec.cr)). |
| `test_fastq` | adapted | Every Cock et al. FASTQ file, valid or not, is detected as `"FASTQ"`; SAM headers and lines not followed by residues or `+` are not ([`format_detector_spec.cr`](../spec/bio/format_detector_spec.cr) "FASTQ"). No encoding is detected. |
| `test_genbank`, `test_genpept` | adapted | Original `LOCUS` text and both fixtures detect as `"GenBank"` (unit `bp` or `rc`) or `"GenPept"` (`aa`), and `.auto` reads them with `Bio::GenBank` or `Bio::GenPept` ([`reader_spec.cr`](../spec/bio/db/genbank/reader_spec.cr) "detection"). BioRuby's rule also requires a molecule type for GenBank; here the unit alone decides, so a `LOCUS` line without one is still detected. |
| `test_embl_oldrelease`, `test_embl` | adapted | Both EMBL fixtures detect as `"EMBL"` (an `ID` line ending in `BP.`) and `.auto` reads them with `Bio::EMBL` ([`reader_spec.cr`](../spec/bio/db/embl/reader_spec.cr) "detection"). |
| `test_sptr` | adapted | Reads `p53_human.uniprot`, which is not imported (see [`provenance.md`](provenance.md)); an original entry in the same old layout and the three imported UniProtKB records detect as `"UniProtKB"` (`AA.`), and `.auto` gives a `Bio::SPTR` (= `Bio::UniProtKB`) ([`uniprotkb_spec.cr`](../spec/bio/db/embl/uniprotkb_spec.cr) "streaming and detection"). |
| `test_blast`, `test_blastxml` | adapted | `Bio::Blast.detect` (see [BLAST](#blast)). |
| `test_prosite`, `test_aaindex1`, `test_aaindex2` | adapted | Original PROSITE and AAindex files detect as `"PROSITE"` (after the `CC` release notes), `"AAindex1"`, and `"AAindex2"`, and `.auto` reads them ([`prosite_spec.cr`](../spec/bio/db/prosite_spec.cr), [`aaindex_spec.cr`](../spec/bio/db/aaindex_spec.cr) "flat files"). KEGG entries, which BioRuby's test does not cover, detect by their `ENTRY` line ([`common_spec.cr`](../spec/bio/db/kegg/common_spec.cr)). |
| `test_transfac` | adapted | The same text detects as `"TRANSFAC"` and `.auto` reads it as `Bio::TRANSFAC::MATRIX` ([`transfac_spec.cr`](../spec/bio/db/transfac_spec.cr)). NBRF headers (`>P1;`, ...), which BioRuby's rule checks before FASTA, detect as `"NBRF"`, and the FASTA matcher rejects them ([`nbrf_spec.cr`](../spec/bio/db/nbrf_spec.cr) "detection"). |
| All other formats | deferred | Each is added with its format, which registers a matcher and its entry class (`Bio::FlatFile::AutoDetect.register`); ambiguity between matchers raises instead of choosing. |
| `FlatFile.autodetect_file`, `autodetect_io`, `autodetect` | adapted | `Bio::FlatFile.detect(path_or_io)` and `.auto`, which read the head from their own buffer, so pipes and gzip input need no `peek`; unknown, ambiguous, and class-less formats raise `Bio::FormatDetectionError` ([`flat_file_spec.cr`](../spec/bio/io/flat_file_spec.cr) "detection errors"). |

### `test_common.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_to_s`, `test_seq`, `TestSequenceCommonSubseq#test_to_s_returns_self_as_string` | adapted | [`sequence_spec.cr`](../spec/bio/sequence_spec.cr): `seq` and `to_s` return the stored `String` itself. |
| `test_subseq_returns_subsequence`, `test_subseq_returns_RuntimeError_*` | adapted | [`common_spec.cr`](../spec/bio/sequence/common_spec.cr): `subseq` keeps BioRuby's one-based, closed arguments and converts with `Bio::Span.from_one_based`. Positions below 1 raise `ArgumentError`, not `RuntimeError`; a *last* past the end raises `IndexError` instead of truncating. |
| `test_window_search`, `TestSequenceCommonWindowSearch` (both) | adapted | Same windows and remainder. If no window fits, the whole sequence is returned (BioRuby: `nil`). |
| `test_total`, `test_composition` | adapted | `composition` is a `Hash(Char, Int32)` defaulting to 0; `total` takes `Hash(Char, Number)`. |
| `test_splicing` (`join(1..4, 13..16)`) | adapted | `splice` takes `Bio::Span`s: `[Span.from_one_based(1, 4), Span.from_one_based(13, 16)]`. Parsing the location string comes with `Bio::Location`. |
| `test_randomize`, `test_randomize_with_hash`, `test_randomize_with_block`, `test_randomize_with_hash_block` | adapted | `randomize(random)` returns a value of the same type; the block form yields `Char`s and returns `nil` (BioRuby yields one-residue sequences and returns an empty one). From counts is the class method `NA.randomize(counts)`. Specs use seeded `Random`s. |
| `TestSequenceCommonRandomizeChi2` | adapted | Replaced by a deterministic check that each position receives the `a` about equally often over 5000 seeded shuffles, instead of a retried chi-square test. |
| `TestSequenceCommonNormalize` (`normalize!`) | unsupported | Values are normalized once, at construction, and never mutated, so there is no `normalize!`/`seq!`. |
| `test_to_str`, `test_push`, `test_concat`, `test_sum` | unsupported | `to_str` has no Crystal equivalent (no implicit conversion), `<<`/`concat` mutate, and `+` would need a rule for joining two records' metadata. Join `seq` strings and construct a new value. |

## FlatFile framework

Read at the pinned BioRuby commit; no test source or data copied. Contract:
[`CONTRACTS.md`](../CONTRACTS.md#streaming-flat-files).

### `test_flatfile.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_open_1arg_class`, `test_open_2arg_class*`, `test_open_1arg_filename`, `test_open_*_with_block` | adapted | `Bio::FlatFile.open(Klass, path_or_io)` with and without a block; the block form closes what it opened. |
| `test_open_0arg`, `test_open_1arg_nil`, `test_open_2arg_autodetect*` (`open(nil, ...)`) | adapted | Detection is the separate `.auto`; `open` always takes a class, so a missing class is a compile error, not `ArgumentError`. |
| `test_open_2arg_filename_mode*`, `test_open_3arg*`, `test_open_4arg` | unsupported | Files are always opened `"rb"`; there are no mode or permission arguments. Pass an opened `IO` for anything else. |
| `test_auto_*` | adapted | `.auto(path)` and `.auto(io)`, with and without a block (mode arguments as above). |
| `test_to_a`, `test_foreach` | adapted | `reader.to_a` (`Iterator`), `.foreach(path)`, `.foreach(Klass, path)`. |
| `test_new_2arg_nil`, `test_new_2arg_class` | adapted | `Bio::FlatFile::Reader(T).new(io, splitter) { ... }` for custom types; `open(Klass, io)` for entry classes. |
| `test_next_entry`, `test_each_entry`, `test_each` | adapted | `next`, `each`; [`flat_file_spec.cr`](../spec/bio/io/flat_file_spec.cr) and [`format_spec.cr`](../spec/bio/db/fasta/format_spec.cr) read the BioRuby FASTA fixtures. |
| `test_entry_raw`, `test_raw` | adapted | `entry_raw` (a copy) and `next_raw` (borrowed `RawEntry`) replace the `raw=` mode switch. |
| `test_entry_pos_flag`, `test_start_pos_ended_pos_not_recorded`, `test_start_pos`, `test_ended_pos`, `test_pos` | adapted | Positions are always recorded (no flag): `entry_start_pos`, `entry_ended_pos`, `entry_line_number`, `pos`, in decompressed bytes. |
| `test_eof?`, `test_close`, `test_path`, `test_to_io` | adapted | `eof?`, `close`/`closed?`, `path`; the `IO` is not exposed because a decompressing wrapper may sit in front of it. |
| `test_rewind` | unsupported | Readers never seek, so pipes, sockets, and gzip streams behave like files. Open the path again instead. |
| `test_dbclass`, `test_dbclass_eq`, `test_dbclass_nil`, `test_autodetect` | adapted | The entry type is the static `T` of `Reader(T)` and cannot change mid-stream; `format` names it; `.detect(path_or_io)` detects without reading. |
| `TestFlatFileWithCustomClass#test_simpleformat2` | adapted | "reads //-terminated entries of a custom class" with a `Delimited` terminator splitter. |
| `TestFlatFileWithCustomClass#test_simpleformat` (whole file as one entry) | unsupported | A delimiter of `nil` reads the whole input into memory, against the bounded-memory rule; a custom `Splitter` can still do it. |
| `open_uri`, `open_file` | unsupported in core | No URL handling in the core shard; pass `HTTP::Client` response `body_io` (checked over loopback in [`flat_file_spec.cr`](../spec/bio/io/flat_file_spec.cr)). |

### `test_splitter.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `TestDefault#test_delimiter`, `test_header`, `test_get_entry`, `test_entry`, `test_skip_leader*` | adapted | `Delimited` with `header:`, `terminator:`, or both; leading blank lines skipped; non-blank leader raises (strict) or is skipped (lenient). [`splitter_spec.cr`](../spec/bio/io/flat_file/splitter_spec.cr). |
| `TestDefault#test_delimiter_overrun` | adapted | No overrun arithmetic: a header-only splitter ends an entry before the next header line. |
| `test_get_parsed_entry` | adapted | Parsing is the reader's parser block or `from_flat_file`, not the splitter's. |
| `test_entry_start_pos*`, `test_entry_ended_pos*`, `test_stream_pos` | adapted | `RawEntry#line_number`, `#byte_offset`, `#end_offset`, always recorded. |
| `TestTemplate#test_rewind`, `TestLineOriented#test_rewind` | unsupported | No seeking (see `test_rewind` above). |
| `TestLineOriented` (`get_parsed_entry`, `flag_to_fetch_header`) | deferred | Line-oriented grouping is for BLAT/Sim4-style tabular output; added as a `Splitter` subclass with those formats. The spec's "format-specific splitters" example covers the extension point. |

### `test_buffer.rb`

| Test case(s) | Status | Reason / Crystal coverage |
| --- | --- | --- |
| `test_gets*`, `test_prefetch_gets*`, `test_eof_*`, `test_pos` | adapted | `Buffer#read_line`, `#peek`, `#line_starts_with?`, `#eof?`, `#byte_offset`, `#line_number`, including lines longer than the buffer and one-byte reads. |
| `test_ungets`, `test_ungetc`, `test_getc`, `test_prefetch_buffer`, `test_skip_spaces` | adapted | Lookahead is `peek` without consuming, so nothing is pushed back; blank-line skipping lives in the splitter. |
| `test_gets_rs*`, `test_gets_paragraph_mode*` | unsupported | Splitters work line by line with header/terminator prefixes instead of arbitrary record separators. |
| `TestBufferedInputStreamParseFileOpenArg` (all), `test_self_open_file*`, `test_self_for_io` | unsupported | No mode/permission parsing; files open `"rb"`, and any `IO` is accepted. |
| `test_rewind`, `test_pos=` | unsupported | No seeking. |
| `test_to_io`, `test_close` | adapted | `Reader#close` closes what it owns; see `test_close` above. |

## Sequence output formats and adapters

Read at the pinned BioRuby commit; no test source copied. BioRuby has no unit test of its own
for `lib/bio/sequence/format.rb`, `format_raw.rb`, or `adapter.rb`; they are exercised only
through format-specific tests, listed here so each is picked up when its format lands.
Contract: [`CONTRACTS.md`](../CONTRACTS.md#output-formats-and-entry-adapters).

| Upstream BioRuby test path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| None for `sequence/format.rb`, `format_raw.rb` | `output(:name)` dispatch, `list_output_formats`, `:raw` | no upstream test | [`format_spec.cr`](../spec/bio/sequence/format_spec.cr): `output(:fasta)` matches the direct `Bio::Fasta::Writer` byte for byte and reads back as the same record; unknown names raise `Bio::UnknownFormatError`; case-insensitive names; registration and replacement; `:raw`. |
| None for `sequence/adapter.rb` | `def_biosequence_adapter` field mapping | no upstream test | [`adapter_spec.cr`](../spec/bio/sequence/adapter_spec.cr): metadata, feature, and link mapping; `nil` to `nil` fields, empty lists, and linear topology; unmapped defaults; inherited use; owned lists; compile errors for unknown, duplicate, wrongly typed, or missing fields. |
| `test/unit/bio/db/fasta/test_fasta_to_biosequence.rb` | FASTA adapter | adapted (partial) | See [above](#test_fasta_to_biosequencerb). `Bio::FastaFormat#to_biosequence` adds header accessions to the reader's record. |
| `test/unit/bio/db/fasta/test_format_qual.rb` (`output(:fasta_numeric)`, `output(:qual)`) | QUAL output formats | adapted (partial) | Registered by `bio/db/fasta`; see [above](#test_format_qualrb). |
| `test/unit/bio/db/test_fastq.rb` (`test_to_biosequence`, `test_to_biosequence_and_output`, `test_roundtrip`) | FASTQ adapter and `output(:fastq_*)` | adapted | See [FASTQ](#fastq). `output(:fastq)`, `:fastq_sanger`, `:fastq_solexa`, `:fastq_illumina`; `repeat_title` and `width` are typed `Bio::Fastq::Formatter` arguments. |
| `test/unit/bio/db/genbank/test_genbank.rb` (`test_to_biosequence`) | GenBank adapter | adapted | See [GenBank](#genbank); `Bio::GenBank` maps fields with `def_to_biosequence`. |
| `test/unit/bio/db/embl/test_embl_to_bioseq.rb` | EMBL adapter and `output(:embl)` round trip | adapted | See [EMBL and UniProtKB](#embl-and-uniprotkb); `Bio::EMBL` maps fields with `def_to_biosequence`, and `output(:embl)` is `Bio::EMBL::Writer`. |
| `test/unit/bio/db/sanger_chromatogram/test_abif.rb`, `test_scf.rb` (`test_to_biosequence`) | Chromatogram adapters | adapted | See [Sanger chromatograms](#sanger-chromatograms); `#to_biosequence` also carries the qualities as Phred scores. |
| BioRuby `NucFormatter`/`AminoFormatter` molecule-type lookup | Format choice by guessed molecule type | unsupported | The molecule type is never guessed (see [`sequence.cr`](../src/bio/sequence.cr) "Differences from BioRuby"); a formatter that cannot hold a record raises `ArgumentError`. |
| `output_fasta(header, width)`, `Fasta_ncbi` formatter | FASTA header override and NCBI `lcl\|` headers | unsupported | A free header could not be read back unchanged; use `to_fasta(width)` or `Bio::Fasta::Formatter`. The `lcl\|` writer has no upstream test; headers written as read keep their NCBI IDs. |

## Benchmarks

Read at the pinned BioRuby commit and in the installed `bio` 2.0.6 gem and Biopython 1.88; no
source copied. Neither project has a benchmark or performance test for FASTA, FASTQ, or GenBank,
so nothing is adapted; [`bench/`](../bench/README.md) is original. The baselines run each
library's public API ([`bioruby.rb`](../bench/bioruby.rb), [`biopython.py`](../bench/biopython.py)).

| Upstream path | Scope | Status | Reason / Crystal coverage |
| --- | --- | --- | --- |
| BioRuby `sample/benchmark_clustalw_report.rb` | ClustalW report parsing speed | unsupported | ClustalW reports are not ported yet (Phase 5); not a FASTA/FASTQ/GenBank benchmark. |
| BioRuby `test/`, Biopython `Tests/` | Unit tests only | no upstream test | [`corpus_spec.cr`](../spec/bench/corpus_spec.cr) regenerates the small FASTA, FASTQ, and GenBank corpora and checks them against [`bench/corpora.sha256`](../bench/corpora.sha256); checks that the GenBank corpus reads back strictly, with each CDS inside its gene and a `/translation` of one residue per codon less the stop; and checks that every corpus in `bench/corpora.sh` has a pinned checksum. |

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
compiles each data and sequence module's documented calls with only its own `require`.
[`format_spec.cr`](../spec/bio/sequence/format_spec.cr) covers empty records, invalid records
raising before any byte is written, widths `nil` and 0, empty and mixed-case format names, and
replacing a registered format. [`adapter_spec.cr`](../spec/bio/sequence/adapter_spec.cr) covers
entries with every mapped field `nil` and lists the caller changes after conversion.
The sequence specs cover empty sequences, ambiguity codes, gaps and other symbols, all six
reading frames and invalid frames, sequences too short for a codon, out-of-range and remote
spans, reverse-strand and origin-crossing splices, windows on circular sequences,
`revcomp(revcomp(s)) == s` for every IUPAC code and for random sequences, case and RNA in
record-level complements, quality scores through every transformation, and read-only lists.
[`quality_score_spec.cr`](../spec/bio/sequence/quality_score_spec.cr) covers rounding on both
sides of a half, negative Phred scores, probabilities outside 0 to 1 and NaN, probabilities 0
and 1, `Int32::MIN`/`MAX` without overflow, monotonic conversions, and round trips over the
FASTQ score ranges. [`masker_spec.cr`](../spec/bio/sequence/masker_spec.cr) covers masks at
the first and last residue, thresholds equal to a score or probability, every or no residue
masked, case, which fields each mask length keeps, empty records, endless enumerators, and
records without scores or a scale.
[`buffer_spec.cr`](../spec/bio/io/flat_file/buffer_spec.cr) and
[`splitter_spec.cr`](../spec/bio/io/flat_file/splitter_spec.cr) cover every read size from one
byte, lines longer than the buffer, CRLF, a final line without a newline, empty and blank input,
leaders, missing and stray terminators, headers inside unterminated entries (strict and
lenient), `max_entry_size` inside one long line, entry positions, and a single reused scratch
buffer with read-only borrowed bytes. [`flat_file_spec.cr`](../spec/bio/io/flat_file_spec.cr)
covers typed and detected opening by path and `IO`, gzip by magic bytes (renamed files,
non-peekable and one-byte `IO`s, concatenated members, truncation, forcing on and off), pipes,
an HTTP body over loopback, typed detection errors and what they close, lenient mode through
the splitter and parser, and bounded heap growth over a 64 MiB gzip stream from a pipe.
[`tagged_spec.cr`](../spec/bio/db/tagged_spec.cr) covers repeated tags, subfields,
continuations, CRLF, blank lines, EMBL sequence lines and `XX` runs, and error positions.
[`defline_spec.cr`](../spec/bio/db/fasta/defline_spec.cr) covers empty and bare headers,
headers with and without `>`, a leading `|`, uncontrolled IDs, ENA and versioned accessions,
duplicate accessions, and UniProtKB isoform and name-only headers.
[`qual_spec.cr`](../spec/bio/db/fasta/qual_spec.cr) covers negative and `Int32::MIN`/`MAX`
scores, every invalid token shape and overflow (strict and lenient, with positions in the whole
input), records without scores, 50,000-score records wrapped at 1 to 50,000 per line, CRLF and
tabs, invalid UTF-8 headers, gzip and one-byte input through `.auto`, and pairing by entry ID
and length. [`qual_writer_spec.cr`](../spec/bio/db/fasta/qual_writer_spec.cr) covers widths
`nil`, 1, and narrower than a score, scale conversion both ways, unknown scales, empty
records, and QUAL and FASTA+QUAL round trips. [`sequence_spec.cr`](../spec/bio/sequence_spec.cr)
covers scores-only records through every transformation.
No spec uses the network; the HTTP spec uses a server on `127.0.0.1`.

## Modern alignment formats (issue #40, in progress)

No upstream source, fixture, or test file was imported for this work; the
format list is used as a checklist and current Crystal examples use original
inline records. [`modern_formats_spec.cr`](../spec/bio/alignment/modern_formats_spec.cr)
covers Stockholm interleaving and annotations, A2M lowercase insertions, and
NEXUS dimensions and round trips. [`sam_spec.cr`](../spec/bio/sam_spec.cr)
covers streaming SAM rows, CIGAR spans, unmapped rows, and malformed CIGARs.
[`bed_spec.cr`](../spec/bio/bed_spec.cr) covers BED12 coordinate and block
round trips; [`maf_spec.cr`](../spec/bio/maf_spec.cr) covers MAF streaming and
reverse-strand coordinates. HHR, Exonerate, Mauve, large-format stress cases,
and optional binary big* integrations are deferred; the implementation scope
is tracked in [`plan.md`](../plan.md#phase-7-modern-alignment-formats-and-analysis-issue-40-5-tier-1).

## Unified SearchIO results and HMMER 3 (issue #43)

Acceptance criteria and where each is checked. No upstream source, test, or
fixture was imported (see [`provenance.md`](provenance.md#unified-searchio-results-and-hmmer-3-issue-43)).

| Criterion | Crystal coverage | Status |
| --- | --- | --- |
| Existing v1 report parsers adapt without losing documented fields | [`adapters_spec.cr`](../spec/bio/search_io/adapters_spec.cr) compares every documented field of every report in the BLAST text/tabular/XML/WU-BLAST/bl2seq/RPS-BLAST fixtures (including BioRuby's), the HMMER 2, FASTA `-m 10`, and PSL/PSLX fixtures, against the v1 object. | covered; the BLAST check fails if an adapted field is dropped (verified by removing one) |
| Cross-format fixtures produce comparable coordinates, scores, and fragments | [`cross_format_spec.cr`](../spec/bio/search_io/cross_format_spec.cr): one alignment in six layouts, two strand cases; spans, fragments, sequences, identity, lengths, and scores agree, and `Fragment#query_forward` makes strand marking comparable. | covered for the six layouts with a nucleotide pairwise alignment; HMMER 3, HH-suite, and InterProScan are protein/model layouts and have their own specs |
| Remote search has recorded-response offline tests and tagged live tests | [`qblast_spec.cr`](../spec/bio/ncbi/qblast_spec.cr): replayed pages through `ReplayTransport` and a fake clock (request parameters, status states, RTOE and poll timing, timeout, retries, backoff, `Retry-After`, error pages); one example tagged `network`, pending unless `BIO_NETWORK=1`. | covered offline. Only a real Put page and a real WAITING page are recorded from NCBI (2026-11-20); the READY, FAILED, UNKNOWN pages and the report are hand-written or reused, and the live example has not completed (NCBI left the search WAITING for 30 minutes). |

Per-format specs:

| Layout | Spec | Notes |
| --- | --- | --- |
| HMMER 3 text, `--tblout`, `--domtblout` (`hmmsearch`, `hmmscan`, `phmmer` layout) | [`hmmer3_spec.cr`](../spec/bio/search_io/hmmer3_spec.cr) | Multi-block alignments, gaps in both rows, `--noali` domains, CS/RF/PP rows, inclusion thresholds, empty reports, several queries, hmmscan side swap, malformed rows. |
| Exonerate `vulgar:`, `cigar:`, C4 header | [`exonerate_spec.cr`](../spec/bio/search_io/exonerate_spec.cr) | Introns, gaps, reverse ranges, header-only alignments, malformed lines. The text alignment display is not read. |
| HH-suite HHR | [`hhsuite_spec.cr`](../spec/bio/search_io/hhsuite_spec.cr) | One file, one query. |
| BLAST XML2, BLAST XML, InterProScan XML | [`xml_spec.cr`](../spec/bio/search_io/xml_spec.cr) | Frames and strands, several descriptions per hit, iterations, discontinuous locations, entities, malformed documents. |
| Model, detection, entry points | [`model_spec.cr`](../spec/bio/search_io/model_spec.cr), [`search_io_spec.cr`](../spec/bio/search_io/search_io_spec.cr), [`selective_require_spec.cr`](../spec/selective_require_spec.cr) | Detection of every layout, gzip, pipes, one-byte reads, and the XML layouts failing with the name of the file to require when it is not required. |

Upstream test inventory (**deferred**): the issue asks for the applicable
upstream tests to be listed with a status. That needs the upstream
repositories pinned at a commit and their test directories read, which has
not been done, and nothing in this table is claimed from them. Until it is,
the candidates are Biopython's `Tests/test_SearchIO_*` modules for these
layouts and BioRuby's `test/unit/bio/appl/hmmer/` and `.../blast/` (the
latter already in the BLAST and HMMER rows above); each needs a status
(`passed`, `adapted`, `unsupported`, `deferred`) and a reason once pinned.

Not supported, by design or yet: `nhmmer` layouts, `jackhmmer` rounds,
BLAST JSON/ASN.1/SAM, and InterProScan JSON/TSV (outside the issue's list).
`nhmmer` and `jackhmmer` text are detected as HMMER 3 text and then rejected
with a `Bio::ParseError`, not read in part.
