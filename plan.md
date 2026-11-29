# Phase 4: optional utilities

## Issue #41: SeqUtils biochemical calculations (partial)

`Bio::SeqUtils` provides expected IUPAC GC fraction, six-frame translation,
mono/average nucleic acid and protein molecular weights, complementary DNA
double-strand mass, Wallace and SantaLucia melting estimates, selected
composition-based ProtParam properties, pI, CRC-32/CRC-64/GCG/SEGUID
checksums, local complexity, and CAI. Formula and input conventions are in
`SEQUTILS.md`; inline reference and edge specs are in
`spec/bio/seq_utils_spec.cr`. Provenance and the test coverage status are
recorded in `LICENSES/provenance.md` and `LICENSES/coverage.md`.

Still deferred: ProtParam instability index (the 400 dipeptide instability
weight table) and estimated half-life. The salt correction is monovalent only;
divalent-ion correction is deferred. See the coverage table for the adapted
cases and limitations.

Issue #34's graph algorithms, restriction models, offline REBASE lookup, and upstream test
inventory are implemented. Reviewable change sets for this port are:

1. `Bio::Relation`/`Bio::Pathway`: deterministic BFS/DFS, shortest paths, spanning forest,
   subgraphs, and maximal cliques, with `spec/bio/pathway_spec.cr`.
2. Restriction cut models and fragments, with the single-strand, double-stranded, and
   sequence-range specs in `spec/bio/restriction_enzyme/`.
3. `Bio::RestrictionEnzyme::Analysis` and local `Bio::REBASE` lookup, with digest and REBASE
   specs. The integration reads local data and introduces no runtime dependency.

The upstream test inventory and per-case outcomes are in `LICENSES/coverage.md`; source and
fixture boundaries, pinned versions, notices, checksums, and destinations are in
`LICENSES/provenance.md`. Network specs remain opt-in.

# Phase 5: optional 0.6.0 coverage

Issue #36's secondary search and alignment report parsers are implemented. Reviewable change sets:

1. BLAST extensions: `Bio::Blast::RPSBlast`, `Bio::Blast::Bl2seq` (headerless text), and the
   parser-only `Bio::Blast::WUBlastReader` (`Format::WUBlast`, `Hsp#pvalue`/`#sum_n`), with
   `spec/bio/blast/extensions_spec.cr`.
2. `Bio::HMMER` (HMMER 2 `hmmpfam`/`hmmsearch`) and `Bio::Fasta::Report` (`-m 10`) with runners,
   `spec/bio/hmmer_spec.cr` and `spec/bio/fasta_search_spec.cr`.
3. Alignment readers (`Bio::ClustalW::Report`, `Bio::Alignment::MultiFastaFormat`, `Bio::GCG::Msf`)
   and `Bio::Alignment::Factory` with ClustalW, MAFFT, MUSCLE, ProbCons, and T-Coffee, plus
   `Bio::GCG::Seq`; `spec/bio/alignment/readers_spec.cr`, `factory_spec.cr`, `spec/bio/gcg_spec.cr`.
4. cDNA/genome alignments: `Bio::Blat` (PSL), `Bio::Sim4` (with runner), and `Bio::Spidey`
   (parser-only), with their specs.

Every parser is fixture-backed and runs without the programs installed; runners use
`Bio::Command`. The upstream inventory is in `LICENSES/coverage.md` ("Secondary search and
alignment reports") and the imported and original fixtures in `LICENSES/provenance.md`.
Deferred: HMMER 3 text reports and remote BLAST through the reporter.

# Phase 17: pairwise, multiple, and quaternary structure alignment (issue #52, §5.1 Tier 2b)

## Issue #53: domains, stoichiometry, and symmetry (partial)

`Bio::Structure::PDP.assign` provides a dependency-free contiguous domain
partition heuristic. `DomainAssignment` distinguishes predictions from source
annotations, and CATH/ECOD identifiers produce explicit source-annotation
assignments. `CATH` parses classic, classified, and versioned identifiers;
`ECOD` parses experimental (`e1a0aA1`), AlphaFold (`A0A..._F1_nD2`), and
versioned identifiers plus the X/H/T/F classification hierarchy, tolerating
missing mappings. `Stoichiometry.infer` clusters sequence-similar chains by a
gapped (longest-common-subsequence) identity. `QuaternarySymmetry.detect`
recovers `C`*n* and `D`*n* point groups from rigid subunit transforms when Cα
traces are available and falls back to centroid geometry for sparse chains; it
also identifies operator-ordered helices. `InternalRepeats.find` searches
non-overlapping CA windows.

Specs cover synthetic homomers, C3, D2, helices, asymmetry, repeats, malformed
identifiers, missing mappings, and provenance labels, plus reference
assemblies: the 1AIE p53 tetramer (`D2`), the 3SSI dimer (`C2`), the 2HHB
hemoglobin tetramer (`C2`), the 1HHO heterodimer (`C1`), and single-chain 1UBQ
(`C1`). The implementation remains partial: PDP and symmetry have not been
benchmarked against an external curated set, and polyhedral (T/O/I) groups are
not classified. The applicable upstream test inventory is deferred; see
`LICENSES/coverage.md`.

`Bio::Structure::AFPChain` and `AlignmentBlock`/`AlignmentMetrics` provide the shared multi-block
pairwise structural alignment representation, Zhang–Skolnick TM-score, CE Z-score, FATCAT Gumbel
P-value, sequence identity/similarity, and exporters to AFPChain-style XML (`#to_xml`), CE text
(`#to_ce_text`), and FATCAT text (`#to_fatcat_text`). `Bio::Structure::CEAlign` gains CE Z-score,
TM-score, semi-global distance-DP refinement, and circular-permutation alignment (`CEAlign.align_cp`
and `circular_permutation: true`) via duplicated-target path search with seam exclusion and span
clamping so no residue is reused. `Bio::Structure::FATCAT` implements rigid (`align_rigid`) and
flexible (`align_flexible`) AFP chaining DP allowing up to `max_twists` hinges, block-anchor
compatibility checking, hinge-boundary optimization, per-block residue refinement, and spurious-twist
merging. `Bio::Structure::MultipleAlignment` performs deterministic UPGMA-guided progressive
consensus-profile alignment with leave-one-out Procrustes refinement, optional seeded Monte Carlo
refinement (`seed`, `mc_steps`), contiguous ungapped block extraction (`blocks`, `core_blocks`), and
FASTA/text/XML export. `Bio::Structure::QsAlign` aligns biological assemblies via subunit sequence
clustering, cached representative CE alignments, seeded global Kabsch superposition, exact
deterministic Hungarian 1-to-1 chain assignment, `Relation` classification (`Equivalent`,
`PartialComplete`, `PartialIncomplete`, `Different`), and Bertoni et al. (2017) interface QS-score.

Checks against independent output (`LICENSES/coverage.md`, `LICENSES/provenance.md`): on the fixed
wwPDB benchmark set (eight new CC0 1.0 mmCIF entries plus existing `1UBQ`, `1PGA`, `1AIE`, `3SSI`),
`1UBQ:A` vs `1NDD:A` matches the live RCSB Structure Alignment API (`ce` and `fatcat-rigid`: 74
aligned pairs, 0.79 Å RMSD, 0.57 identity, 0.92 TM-score); `1CLL:A` vs `1PRW:A` calmodulin detects
the 1-twist hinge in `FATCAT.align_flexible` (135 pairs, 1.72 Å opt-RMSD vs 15.31 Å rigid chain
RMSD; RCSB `fatcat-flexible` reports 143 pairs, 2.12 Å); `1RSY:A` vs `1RLW:A` C2 domains detect the
circular permutation in `CEAlign.align_cp` (2 blocks of 16 and 101 residues, 117 pairs, 1.76 Å RMSD,
0.82 TM-score; RCSB `ce-cp` reports 118 pairs, 1.97 Å, 0.82 TM-score); `MultipleAlignment` aligns the
beta-grasp family (`1UBQ`, `1NDD`, `1PGA`) into conserved core blocks deterministically; and
`QsAlign` recovers exact 4/4 chain correspondence on homologous p53 homotetramers (`1AIE` vs `1C26`,
0.63 Å, QS 0.91) and oxy/deoxy hemoglobin α2β2 heterotetramers (`1HHO` vs `2HHB`, 574 pairs, 2.35 Å
R-to-T shift, QS 0.84, 100% subunit identity). No BioJava source, test, or fixture was copied,
translated, or consulted; the core shard remains free of runtime dependencies.

Open items, recorded rather than hidden:

- The upstream test inventory has not been taken (no commit pinned); see the deferred row in
  `LICENSES/coverage.md`.
- The CE Z-score and FATCAT Gumbel P-value parameters are clean-room calibrations to the published
  functional forms (Shindyalov & Bourne 1998; Ye & Godzik 2004), not copied lookup tables, so their
  numerical values correlate monotonically with significance rather than matching jCE/FATCAT 2.0 to
  the last decimal place.
- Not done: AFPChain XML reader (`from_xml`), non-sequential / flexible multiple structure alignment
  (e.g. Matt/CE-CP-MC), nucleic-acid structural alignment (C4′/P atoms), and symmetry-group
  detection in `QsAlign`.

# Phase 16: structure contacts, chemistry, mappings, and density maps (issue #51, §5.1 Tier 2)

`Bio::Structure::Contacts` (a uniform grid; atom and residue contacts) and `Interface` (chain pairs
with buried area by Shrake–Rupley, per-residue burial, interface residues; `SASA.areas` is the
non-mutating form of `SASA.compute`). `Chemistry` perceives bonds from covalent radii (and takes bond
orders from a `CCD::Component`), charges at a pH from a pKa table, and the entities of a model (polypeptide,
DNA, RNA, hybrid, branched, non-polymer, water; chains with the same sequence are one entity).
`Structure#seqres` is filled by both readers and `SeqresAlignment` aligns it with the residues that
have coordinates (affine gaps: missing residues are cheap, extra residues expensive). `CCD` reads
Chemical Component Dictionary files; `CCD::Cache` fetches and keeps them. `SIFTS` reads the PDBe
mapping JSON and the per-chain ranges table and maps residues to UniProt positions both ways.
`BasePairs` finds Watson–Crick and wobble pairs from heavy-atom distances and gives the six pair and six
step parameters. `Density::Map` reads CCP4 and MRC2014 maps (modes 0, 1, 2, 6, 12, both byte orders,
any axis order, symmetry records), interpolates, and writes mode 2. `EMDB`, `PDBe`, `PDBeClient`,
`EMDBClient`, `MirrorLayout`, `PDBMirror`, and `Obsolete` cover the EMDB and PDBe services and a local copy of
the archive. Network code is in `bio-crystal/bio/structure/remote`; everything else is in the core.

Checks against independent output (`LICENSES/coverage.md`, `LICENSES/provenance.md`): every
intra-residue bond of the 76 residues of 1UBQ perceived from coordinates equals the Chemical
Component Dictionary's; the residues the poly-seq scheme marks unobserved equal the alignment's missing
residues for four entries; the values of a real CCP4 map and the symmetry records in its header agree
with Python's `struct`, and a real EM map's statistics agree with the ones EMDB reports (network
example); buried area of two spheres equals the analytic cap area; the twist of each step of 1BNA
agrees within 3° with an estimate from C1′–C1′ vectors. Writing the alignment spec found a
traceback error between the two gap states, fixed in the same change. No optimization was made or
measured, so `optimization.md` is unchanged. Nothing was imported from upstream source; no BioJava
material was used.

Open items, recorded rather than hidden:

- The upstream test inventory has not been taken (no commit pinned); see the deferred row in
  `LICENSES/coverage.md`.
- **Base-pair and step parameters are not compared with 3DNA or Curves+**; the frames are built from
  ring atoms and the rotations are the rotation vector, so values differ from theirs (module docs),
  and the signs of buckle, opening, shear, and stagger are unchecked. The pair frame's long axis comes
  from the C8–C6 line, which was found by testing candidates against 1BNA (twelve pairs).
- The pKa table, covalent radii, ion charges, and saccharide names are typed from memory.
- Licenses of the EMBL-EBI-served fixtures were not read (`LICENSES/provenance.md`).
- Not done: SIFTS per-residue XML, Hoogsteen and other non-canonical pairs, bond orders without a
  dictionary entry, geometry-based hydrogen-bond detection, `.bcif` in the mirror layout, rsync-style
  mirroring and file-list downloads, a persistent CCD index (each file is read on demand), contact
  lists between symmetry mates.

# Phase 15: native DSSP, biological assemblies, and crystallography (issue #50, §5.1 Tier 2)

`Bio::Structure::DSSP.compute` assigns secondary structure natively (hydrogen-bond energies, turns,
bridges, ladders, sheets, helices G/H/I, polyproline P, bends, accessibility) and writes and reads the
classic DSSP file (`DSSP::Result`, `DSSP.read`, `Result#to_s`). `Bio::Structure::Assembly` builds
biological assemblies from `REMARK 350` (`BIOMT`) and from `_pdbx_struct_assembly*` with operator
expressions such as `(1-60)` and `(1,2)(3-5)`; chain copies are named `A`, `A-2`, ... as RCSB does, or
from a single-character pool so the result can be written as PDB. `SymmetryOperation` (xyz notation),
`SpaceGroup` (71 groups: all 65 chiral ones plus six others, generated and closed; any other group
from explicit operators), `CrystalSystem`, `Bravais` (the 14 lattices), `Cell` additions (validity,
reciprocal cell, metric tensor, system compatibility), `Symmetry.mates`/`unit_cell`/`build`, and
`Lattice.points`/`supercell` model the crystal. mmCIF `_space_group_symop` is read into
`Structure#symmetry_operations`; `Structure#assemblies` is filled by both readers.

Checks against independent output (`LICENSES/coverage.md`, `LICENSES/provenance.md`): the assembly
coordinates of 1AIE (tetramer from `P 4 2 2`) and 3SSI (dimer from `P 3(1) 2 1`) agree with the files
RCSB generated to 1e-3 Å, the DSSP result for five entries agrees with DSSP 4.6.1's output in every
discrete column (structure letter, turns, bridges, partners, ladders, sheet, polyproline mark),
H-bond partners and the header statistics, and the generated operator list of every one of 69 space
groups equals the `REMARK 290` list of a real entry. That last check found five groups whose
generators had a valid but non-standard origin (Nos. 98, 152, 154, 212, 213) and the 3SSI operator
check found one of them first. No optimization was made or measured, so `optimization.md` is
unchanged. Nothing was imported from upstream source; no BioJava material was used.

Open items, recorded rather than hidden:

- The upstream test inventory has not been taken (no commit pinned); see the deferred row in
  `LICENSES/coverage.md`.
- Several DSSP rules were **fitted to the five reference outputs** rather than read from DSSP's
  source or paper (listed in `LICENSES/provenance.md`); structures with unusual features (many
  chain breaks, `P` runs of four or more, modified residues, nucleic acids) are not covered by a
  reference. Accessibility agrees to a few Å², not exactly: the surface point set differs from
  DSSP's. Chain-break lines were written as DSSP does from memory and not compared.
- Space groups No. 12 and 62 were not found in any entry and are checked only for closure, order, and
  chirality. The other non-chiral groups (the 165 not in the table) are not tabulated; use
  `SpaceGroup.from_operations` with the operators from the file.
- The `(a)(b)` order of a product operator expression is the dictionary's as recalled; no real file
  with a product expression was read.
- Not done: non-crystallographic `MTRIX` operators, `SCALEn`/`ORIGXn`, rhombohedral-axes settings of
  `R` groups, non-standard settings and origin choices (`P 21 21 2 A`), Niggli cell reduction,
  writing `REMARK 350`/assembly categories, DSSP's `SOURCE`/`AUTHOR` header lines, a DSSP runner
  change (the `mkdssp` wrapper is untouched), contact lists between mates beyond closest approach.

# Phase 14: motif models, PSSM scanning, and motif formats (issue #49, §5 Tier 2)

`Bio::Motif` has `PFM` (counts, from sites or an alignment, consensus, degenerate IUPAC consensus,
information content, reverse complement), `Background` (uniform, GC, from a sequence), `PWM`, and
`PSSM` (log-odds, pseudocounts as a total per position shared by the background). `PSSM` scores sites,
scans one or both strands into `Hit`s (zero-based `Bio::Span` with strand, reverse hits scored on the
reverse complement and reported on the sequence's own coordinates), applies an `Ambiguity` policy
(skip, min, max, mean) to IUPAC codes, and takes thresholds from the exact score distribution
(`threshold_fpr`, `threshold_fnr`, `threshold_balanced`, `relative_score`). Formats: JASPAR, TRANSFAC,
MEME minimal (through the existing `Bio::Meme::MotifFile`), AlignACE (read), Cluster-Buster in core;
XMS (`bio-crystal/bio/motif/xms`, libxml2) and a JASPAR REST client (`bio-crystal/bio/motif/jaspar_rest`,
HTTP) opt-in. No upstream material was imported (`LICENSES/provenance.md`); no optimization was made
or measured, so `optimization.md` is unchanged.

Open items, recorded rather than hidden:

- The upstream test inventory has not been taken (no commit pinned); see the deferred row in
  `LICENSES/coverage.md`.
- Worked examples are hand arithmetic (including binary-fraction distributions); nothing was compared
  with Biopython, MOODS, FIMO, or JASPAR output.
- Every format layout, and the JASPAR REST field names, were written from memory and checked only
  against hand-written fixtures; the live REST example has never been run.
- Not done: JASPAR sites layout, Patser threshold, hit p-values, motif comparison, a MAST/FIMO
  runner, non-ACGT reverse strands.

# Phase 13: phylogenetic construction, consensus, formats, and drawing (issue #48, §5 Tier 2)

`Bio::Phylo` works over the immutable v1 `Bio::Tree`. Distances: `IdentityDistance`, `JukesCantor`,
`Kimura2P`, `PoissonDistance`, `KimuraProtein` (pairwise deletion; saturation raises) into a
`DistanceMatrix`; `Construct.upgma` and `Construct.neighbor_joining` (negative lengths kept, NJ
unrooted). `Parsimony` scores by Fitch/Hartigan and Sankoff, builds trees by stepwise addition, and
`NNI` lists neighbors and hill-climbs. `Consensus` has strict, majority-rule, greedy, and Adam, as
rooted clades or unrooted splits, with percentage support and mean lengths. `Bootstrap` resamples
columns and annotates a reference tree's support. `Bio::Tree` gains `root_on_branch`, `root_at`,
`root_with_outgroup`, `root_at_midpoint`, `ladderize`, `prune`, `collapse*`, and `trace`; support
moves with its branch when rerooting. `ASCII.draw` and `SVG.render` (also `Tree#to_ascii`/`#to_svg`)
are deterministic. PhyloXML, NeXML, and a CDAO profile are in `bio-crystal/bio/phylo/xml` (libxml2,
opt-in). No upstream material was imported (`LICENSES/provenance.md`); no optimization was made, so
`optimization.md` is unchanged.

Open items, recorded rather than hidden:

- The upstream test inventory has not been taken (no commit pinned); see the deferred row in
  `LICENSES/coverage.md`.
- The published examples are the two small textbook ones typed from memory and confirmed by hand;
  nothing was compared with Biopython, BioRuby, or PHYLIP output.
- The PhyloXML, NeXML, and CDAO element and property names were written from memory and checked only
  against hand-written fixtures; CDAO is a round-trip profile, not yet an exchange format.
- Not done: ML/ME search, parsimony branch lengths, SPR/TBR, Robinson–Foulds, Nexus tree blocks,
  NeXML `rootedge`, richer PhyloXML annotations, and a circular layout. `crystal tool format` is
  clean for the new files; ameba findings in them are listed with the rest of the tree's.

# Phase 12: PDB structure model, I/O, geometry, and spatial analysis (issue #47, §5 Tier 2)

`Bio::Structure` is the mutable SMCRA model next to the immutable v1 `Bio::PDB`: `Structure` →
`Model` → `Chain` → `Residue` → `Atom`, with `DisorderedAtom` (altlocs) and `DisorderedResidue`
(point mutations), IDs and `full_id` tuples as in the published model, and a `Cell` for the
crystal coordinate system. Readers: PDB, mmCIF (over a CIF tokenizer), BinaryCIF (own MessagePack
decoder), and PDBML; writers: PDB and mmCIF. Core maths with no linear-algebra shard: `Vec3`,
`Mat3` with a Jacobi SVD, `Transform`, Kabsch and QCP superposition (`Superimposer`). Spatial:
`KDTree`, `NeighborSearch`, Shrake–Rupley `SASA`, half-sphere `Exposure`, `ResidueDepth`.
Chains: `PolypeptideBuilder`, φ/ψ/ω/τ, `Chi`, a generic `InternalCoordinates` Z-matrix, and
`CEAlign`. Wrappers for DSSP, NACCESS, and P-SEA (parsers work on saved output), and `PDBList` and
`AlphaFold` in `bio-crystal/bio/structure/remote` (not loaded by `require "bio-crystal"`).
Nothing was imported from upstream (see `LICENSES/provenance.md`); one optimization is in
`optimization.md` (CE) and one measured non-gain below a few hundred atoms (SASA neighbours).

Open items, recorded rather than hidden:

- The upstream test inventory has not been taken (no commit pinned); see the deferred row in
  `LICENSES/coverage.md`.
- References are closed forms (analytic sphere areas, ideal backbones, a hand-computed RMSD), not
  outputs of Biopython, DSSP, or NACCESS, none of which is installed here.
- The BinaryCIF and PDBML layouts, the DSSP/NACCESS/P-SEA layouts and command lines, and the RCSB
  and AlphaFold endpoints were written from memory and checked only against invented fixtures;
  the two `network` specs have not been run.
- Not done (assemblies and a native DSSP were done in Phase 15): `SCALEn`/`ORIGXn`, MMTF, BinaryCIF and PDBML writers, the CE
  Z-score, a `Bio::PDB` ↔ `Bio::Structure` converter, residue-template internal
  coordinates, MSMS-style depth. Ameba still reports short block-parameter names and `not_nil!`
  in the new files (the rest of the tree has findings too); `crystal tool format` is clean for
  them.

# Phase 11: progressive MSA and generic OBO ontologies (issue #46, §5.1 Tier 1)

Two independent capabilities. `Bio::MSA` is the native aligner: `Aligner` (global
affine-gap alignment of two profiles, in full memory, in linear memory by
Hirschberg with the Myers–Miller corrections, and anchored on exact k-mer
matches), `SubstitutionMatrix` (identity, AAindex2, AAindex1 property, NCBI
text; scaled, shifted, negated), UPGMA `GuideTree` (or a `Bio::Tree` you give),
progressive profile alignment, and refinement by tree-edge re-alignment accepted
on the sum-of-pairs score. `Bio::Ontology::Graph` builds terms, typedefs,
synonyms, and `is_a`/`relationship` triples from `Bio::GO::OBO` and answers
ancestor/descendant/cycle/obsolete questions for GO, SO, ChEBI, and HPO. The
rules for score, identity, ties, and traversal are in the module docs. Nothing
was imported from upstream (see `LICENSES/provenance.md`).

Open items, recorded rather than hidden:

- The upstream test inventory has not been taken (no commit pinned); see the
  deferred row in `LICENSES/coverage.md`.
- The pairwise engine the issue lists as a prerequisite did not exist (the
  `pairwise_alignment.cr` files only require each other), so it is part of this
  change.
- No real BLOSUM/AAindex matrix and no real OBO file has been read; every input
  in the specs is invented, except one published pairwise example recalled from
  memory.
- Not done: local alignment, sequence weights, position-specific gaps, Neighbor
  Joining, inferring edges from `inverse_of`/`transitive_over`.

# Phase 10: gene models, coordinate mapping, and genomic parsers (issue #45, §5.1 Tier 1)

`Bio::GeneModel` holds `Chromosome` → `Gene` → `Transcript` (exons, introns,
CDS, UTRs, `phase`, codon table) and maps positions between genomic, mRNA
(cDNA), CDS, and protein coordinates on both strands, with `nil`/`raise`
variants and `Region` classification; `Transcript#mrna`, `#cds_sequence`, and
`#protein` splice with the v1 `Span`/`Locations` code. `GeneModel.from_gff3`
builds a model from GFF3 blocks. Readers: `Bio::UCSC::RefFlat`,
`Bio::UCSC::CytoBand`, `Bio::HGNC`, `Bio::GeneID` (GFF2), `Bio::GeneMark`
(GTF). Also `Bio::FeatureGC`, `Bio::Fasta::Splitter`, `Bio::GFF3::Writer`, and
`Bio::GFF3::UniProtConverter`. No upstream source, test, or fixture was
imported (see `LICENSES/provenance.md`).

Open items, recorded rather than hidden:

- The upstream test inventory has not been taken (no commit pinned); see the
  deferred row in `LICENSES/coverage.md`.
- Every parser's specs use invented data written to the documented layout; no
  real refFlat, cytoBand, HGNC, GeneID, or GeneMark output has been read.
  Frame-as-phase for GeneID and GeneMark, and the GeneMark stop-codon rule,
  are interpretations to verify against real output.
- Not done: selenocysteine and `transl_except`, start-codon checks,
  circular and trans-spliced transcripts, writing GTF or gene models to GFF3,
  and an interval index for large annotations (lookups scan linearly).

# Phase 9: packed sequence storage and zero-copy views (issue #44, §5.1 Tier 1)

`Bio::Residues` is the read-only random-access interface to nucleotide
residues that need not be a `String`: `Bio::PackedSequence` (two- or four-bit,
lossless, with run lists for non-ACGT bytes and soft-masking),
`Bio::FileSequence` (lazy reads from a FASTA file by `.fai` or `OffsetIndex`),
`Bio::RemoteSequence` (lazy blocks through a `Fetcher`; the NCBI one is on
`Bio::NCBI::REST` in `bio-crystal/bio/remote_sequence/ncbi`), and
`Residues::Text`. Windows, reversals, complements, and RNA/DNA rewrites are
`Residues::View` structs that flatten and allocate nothing. Ownership and
lifetime rules are in `CONTRACTS.md`; numbers in `bench/README.md` and
`optimization.md`. Nothing was imported from upstream (see
`LICENSES/provenance.md`).

Open items, recorded rather than hidden:

- The upstream test inventory has not been taken (no commit pinned); see the
  deferred row in `LICENSES/coverage.md`.
- Not done: UCSC `.2bit` files, BGZF FASTA sources, protein packing,
  memory-mapped sources, mapping `Feature` locations through views.
- The live NCBI example has not been run.

# Phase 8: unified SearchIO results, HMMER 3, and remote BLAST (issue #43, §5 Tier 1)

`Bio::SearchIO` is a shared `QueryResult` → `Hit` → `HSP` → `Fragment` model
over BLAST text, tabular, XML, and XML2, HMMER 2 and 3 (text, `--tblout`,
`--domtblout`), FASTA `-m 10`, Exonerate, PSL, InterProScan XML, and HH-suite.
The v1 report parsers are unchanged and adapt through `BlastAdapter`,
`Hmmer2Adapter`, `FastaAdapter`, and `BlatAdapter`. The XML layouts are in
`bio-crystal/bio/search_io/xml`, as v1's BLAST XML reader is.
`Bio::NCBI::QBlast` is the remote search, on the v1 transport, rate limiter,
and clock. Nothing was imported from upstream; fixtures are original (see
`LICENSES/provenance.md`).

Open items, recorded rather than hidden:

- The upstream test inventory has not been taken (no commit pinned); see the
  deferred row in `LICENSES/coverage.md`.
- The HMMER 3, Exonerate, HH-suite, InterProScan, and qblast fixtures are
  hand-written to documented layouts. Re-record them from the real programs
  and NCBI (`spec/fixtures/search_io/qblast/record.sh`) and pin the versions.
- The live qblast example has not been run.
- Not read: `nhmmer`, `jackhmmer` rounds, BLAST JSON/ASN.1/SAM.

# Phase 7: modern alignment formats and analysis (issue #40, §5 Tier 1)

The core has independent text modules for Stockholm, A2M, NEXUS, BED, MAF,
SAM, and UCSC chain, plus `Bio::Alignment::AlignInfo`. Existing modules cover
PSL (`Bio::Blat`), BLAST tabular (`Bio::Blast::TabularReader`), and EMBOSS
pairwise reports (`Bio::EMBOSS::PairwiseReport`). New text readers and writers
are dependency free and their inline specs use invented records; no upstream
source or fixture was imported.

This phase is in progress. Still to implement or extend: HHR, Exonerate, and
Mauve modules; BED12/BED optional fields and full UCSC chain block semantics;
SAM header round trips; and binary bigBed, bigPsl, and bigMaf access through
optional integrations. The BLAST tabular reader and PSL reader currently
expose their existing APIs rather than `Bio::Alignment` format adapters.
Do not count these as complete until the missing modules, boundary specs, and
coverage inventory are added.

# Phase 6: live data services and local BLAST database queries

Issue #38 adds `Bio::Fetch::REST` for EMBL-EBI Dbfetch and `Bio::TogoWS::REST`
for TogoWS entry retrieval, plus `Bio::BlastDB::Cmd` as a thin `blastdbcmd`
wrapper on `Bio::Command`. Service response fixtures and their live tagged
checks are in `spec/bio/services_spec.cr`; command argument and missing-binary
boundaries are checked there too. Recorded responses, endpoints, checksums,
retry/timeout/rate behavior, and the BioRuby test inventory are documented in
`LICENSES/provenance.md` and `LICENSES/coverage.md`. Retired DAS, H-Inv, and
GenomeNet endpoints are skipped. OBDA registry parsing is deferred.
