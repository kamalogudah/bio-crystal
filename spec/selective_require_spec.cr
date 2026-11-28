require "./spec_helper"

# Each program requires one data module by its shard path and calls the lookups
# its API docs show, so a missing `require` between modules fails to compile.
private SELECTIVE_PROGRAMS = {
  "bio-crystal/bio/data/na" => <<-CRYSTAL,
    Bio::NucleicAcid.name('r')
    Bio::NucleicAcid.bases('N')
    Bio::NucleicAcid.ambiguity_code("ct")
    Bio::NucleicAcid.complement('R')
    Bio::NucleicAcid.to_re("tgyca") =~ "TGCCA"
    Bio::NucleicAcid.weight('a') + Bio::NucleicAcid.weight("acgu", rna: true)
    CRYSTAL
  "bio-crystal/bio/data/aa" => <<-CRYSTAL,
    Bio::AminoAcid.to_3('W')
    Bio::AminoAcid.to_1("tryptophan")
    Bio::AminoAcid.name("Trp")
    Bio::AminoAcid.weight('W') + Bio::AminoAcid.weight("MKV")
    Bio::AminoAcid.to_re("BX") =~ "NK"
    CRYSTAL
  "bio-crystal/bio/structure" => <<-CRYSTAL,
    s = Bio::Structure::PDBFile.read("ATOM      1  N   GLY A   1       0.000   0.000   0.000  1.00 10.00           N  \n")
    s[0]["A"][1]["N"].coord
    Bio::Structure::MMCIFFile.to_s(s)
    Bio::Structure::Superposition.kabsch([Bio::Structure::Vec3.new(0, 0, 0)] * 3, [Bio::Structure::Vec3.new(0, 0, 0)] * 3).rmsd
    Bio::Structure::KDTree.new(s.atoms.map(&.coord)).radius(Bio::Structure::Vec3::ZERO, 2.0)
    Bio::Structure::SASA.compute(s.atoms)
    Bio::Structure::PolypeptideBuilder.new.build(s)
    Bio::Structure::DSSP.parse("")
    Bio::Structure::Contacts.within(s.atoms, 4.0)
    Bio::Structure::Chemistry.bonds(s.atoms)
    Bio::Structure::Chemistry.entities(s[0])
    Bio::Structure::SeqresAlignment.align(%w[GLY], s[0]["A"].residues)
    Bio::Structure::CCD.parse("")
    Bio::Structure::SIFTS.parse_chain_ranges("")
    Bio::Structure::BasePairs.find(s[0])
    Bio::Structure::Density::Map.new([0_f32], {1, 1, 1}, {0, 0, 0}, {1, 1, 1}, Bio::Structure::Cell.new(10.0, 10.0, 10.0)).stats
    Bio::Structure::EMDB.check_id("2500")
    Bio::Structure::PDBe.check_id("1UBQ")
    Bio::Structure::MirrorLayout.new("pdb").path("1UBQ")
    Bio::Structure::Obsolete.parse("")
    ca = Bio::Structure::Atom.new("CA", Bio::Structure::Vec3.new(0, 0, 0), element: "C")
    Bio::Structure::AFPChain.new("CE", "a", "b", [ca], [ca], [] of Bio::Structure::AlignmentBlock).to_xml
    Bio::Structure::CEAlign::Result.new([] of {Int32, Int32}, 0.0, Bio::Structure::Transform.identity).circular_permutation?
    Bio::Structure::FATCAT::Result.new([] of Bio::Structure::AlignmentBlock, 0, 0.0, 0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0).twists
    Bio::Structure::MultipleAlignment::PairwiseMethod::CE
    Bio::Structure::QsAlign.align(s, s).relation
    CRYSTAL
  "bio-crystal/bio/structure/remote" => <<-CRYSTAL,
    Bio::Structure::PDBList.new("pdb").url("1CRN")
    Bio::Structure::AlphaFold.check_accession("P69905")
    Bio::Structure::CCD::Cache.new("ccd").url("ATP")
    Bio::Structure::PDBeClient.new.summary_url("1UBQ")
    Bio::Structure::EMDBClient.new.entry_url("2500")
    Bio::Structure::PDBMirror.new("pdb").url("1UBQ")
    CRYSTAL
  "bio-crystal/bio/phylo" => <<-CRYSTAL,
    aln = Bio::Alignment.new({"a" => "ACGTAC", "b" => "ACGTAA", "c" => "ACATAA", "d" => "TCATAA"})
    matrix = Bio::Phylo::JukesCantor.new.matrix(aln)
    nj = Bio::Phylo::Construct.neighbor_joining(matrix)
    upgma = Bio::Phylo::Construct.upgma(matrix)
    Bio::Phylo::Parsimony.search(aln)[1]
    Bio::Phylo::Consensus.majority([nj, upgma], rooted: false).to_newick
    Bio::Phylo::Consensus.adam([upgma, upgma]).to_ascii(width: 20)
    Bio::Phylo::Bootstrap.tree(aln, 3, Random.new(1)) { |x| Bio::Phylo::Construct.upgma(Bio::Phylo::IdentityDistance.new.matrix(x)) }.to_svg
    edited = nj.root_at_midpoint.ladderize.prune([nj.leaves.first]).collapse_short(0.1)
    edited.trace(edited.root, edited.leaves.first)
    CRYSTAL
  "bio-crystal/bio/phylo/xml" => <<-CRYSTAL,
    tree = Bio::Newick.parse("((a:1,b:2)90:1,c:3);", internal_labels: :support)
    Bio::Phylo::PhyloXML.read(Bio::Phylo::PhyloXML.write(tree))
    Bio::Phylo::NeXML.read(Bio::Phylo::NeXML.write(tree))
    Bio::Phylo::CDAO.read(Bio::Phylo::CDAO.write(tree))
    CRYSTAL
  "bio-crystal/bio/motif" => <<-CRYSTAL,
    pfm = Bio::Motif::PFM.from_sites(["ACG", "ACG", "AGT", "CCT"])
    pssm = pfm.to_pssm(1.0, Bio::Motif::Background.gc(0.4))
    pssm.scan("TTACGTT", pssm.threshold_fpr(0.05)).map(&.span)
    pssm.threshold_balanced
    pfm.degenerate_consensus
    Bio::Motif::JASPAR.read(Bio::Motif::JASPAR.to_s([pfm]))
    Bio::Motif::TRANSFAC.read(Bio::Motif::TRANSFAC.to_s([pfm]))
    Bio::Motif::MEME.read(Bio::Motif::MEME.to_s([pfm]))
    Bio::Motif::ClusterBuster.read(Bio::Motif::ClusterBuster.to_s([pfm]))
    Bio::Motif::AlignACE.read("Motif 1\nACG\n")
    CRYSTAL
  "bio-crystal/bio/motif/xms" => <<-CRYSTAL,
    Bio::Motif::XMS.read(Bio::Motif::XMS.to_s([Bio::Motif::PFM.from_sites(["ACG"])]))
    CRYSTAL
  "bio-crystal/bio/motif/jaspar_rest" => <<-CRYSTAL,
    Bio::Motif::JasparREST.parse_matrix(%({"pfm":{"A":[1],"C":[0],"G":[0],"T":[0]}}))
    Bio::Motif::JasparREST.new.base_url
    CRYSTAL
  "bio-crystal/bio/data/codon_table" => <<-CRYSTAL,
    standard = Bio::CodonTable[1]
    standard.translate("ATG")
    standard["tar"]?
    standard.stop_codons
    standard.reverse_translate('W')
    Bio::CodonTable[2].stop_codon?("aga")
    standard.with("tga", 'U').translate("tga")
    Bio::CodonTable.from_codons(standard.to_h, starts: ["atg"])
    CRYSTAL
  "bio-crystal/bio/location" => <<-CRYSTAL,
    cds = Bio::Locations.parse("complement(join(AB1.1:<1..3,7^8))")
    cds.spans.map(&.to_range)
    cds.strand
    cds.bounds
    Bio::Locations.parse("9..2", topology: :circular, sequence_length: 10).to_s
    CRYSTAL
  "bio-crystal/bio/reference" => <<-CRYSTAL,
    ref = Bio::Reference.new(authors: ["Hoge, J.P."], title: "T.", pubmed: "1", year: 2001)
    ref.format(:nar) + ref.bibtex("misc", fields: {"note" => "x"}, omit: {"url"}) + ref.endnote
    ref.pubmed_url
    CRYSTAL
  "bio-crystal/bio/map" => <<-CRYSTAL,
    map = Bio::Map::SimpleMap.new("chr7", "linkage", 150, "cM")
    marker = Bio::Map::Marker.new("D7S2465")
    map.add_mapping_as_map(marker, "37")
    marker.add_mapping_as_marker(map, "5").positions_on(map).map(&.to_s)
    map.ordered_mappings.first < map.ordered_mappings.last
    CRYSTAL
  "bio-crystal/bio/feature" => <<-CRYSTAL,
    cds = Bio::Feature.new("CDS", "complement(join(<1..3,7..9))",
      [Bio::Feature::Qualifier.new("db_xref", "taxon:9606"), Bio::Feature::Qualifier.new("pseudo")])
    cds.locations.spans.map(&.to_range)
    cds.with_qualifier("note", "x").values("note")
    cds.db_xrefs.first.to_db_xref
    cds.to_h
    cds.qualifiers.first.to_s
    CRYSTAL
  "bio-crystal/bio/sequence/dblink" => <<-CRYSTAL,
    Bio::Sequence::DBLink.parse_embl_dr_line("DR   EPD; EP07077; HS_HBG1.").secondary_ids
    Bio::Sequence::DBLink.parse_uniprot_dr_line("DR   EMBL; Z14088; CAA78466.1; -; mRNA.").id
    Bio::Sequence::DBLink.from_db_xref("taxon:3702").to_db_xref
    CRYSTAL
  "bio-crystal/bio/sequence/na" => <<-CRYSTAL,
    na = Bio::Sequence::NA.new("ATGCAT GCAAAA")
    na.reverse_complement.translate(4, 11).codes
    na.gc_percent + na.gc_skew + na.molecular_weight
    na.splice([Bio::Span.from_one_based(1, 4)]).rna.to_re
    na.window_search(3, 3) { |codon| codon.names }
    Bio::Sequence::NA.randomize({'a' => 2, 'u' => 1}, Random.new(1)).composition
    CRYSTAL
  "bio-crystal/bio/sequence/aa" => <<-'CRYSTAL',
    aa = Bio::Sequence::AA.new("mkv\nlaa")
    aa.codes + aa.names
    aa.molecular_weight + aa.total({'M' => 1})
    aa.subseq(2, 4).to_re
    CRYSTAL
  "bio-crystal/bio/sequence" => <<-CRYSTAL,
    seq = Bio::Sequence.new("ATGAAATGA", entry_id: "g1", quality_scores: [30] * 9,
      dblinks: [Bio::Sequence::DBLink.new("PDB", "1ABC")],
      features: [Bio::Feature.new("CDS", "1..9")], references: [Bio::Reference.new(year: 2001)])
    seq.reverse_complement.translate.seq
    seq.na.gc_percent
    seq.subseq(1, 3).quality_scores
    seq.splice(seq.features.first).translate.seq
    seq.locations_of(seq.features.first).length
    CRYSTAL
  "bio-crystal/bio/sequence/quality_score" => <<-CRYSTAL,
    Bio::Sequence::QualityScore::Phred.error_probability(20)
    Bio::Sequence::QualityScore::Phred.from_error_probability(0.01)
    Bio::Sequence::QualityScore::Phred.to_solexa(10) + Bio::Sequence::QualityScore::Solexa.to_phred(-5)
    Bio::Sequence::QualityScore.convert([0, 10, 40], from: :phred, to: :solexa)
    Bio::Sequence::QualityScore.error_probabilities([10], Bio::Sequence::QualityScoreType::Solexa)
    CRYSTAL
  "bio-crystal/bio/sequence/masker" => <<-CRYSTAL,
    read = Bio::Sequence.new("ACGTACGT", quality_scores: [10, 30, 40, 5, 30, 30, 20, 40],
      quality_score_type: :phred)
    read.mask_with_quality_score(20, 'N').seq
    read.mask_with_error_probability(0.01, 'N').seq
    read.mask_with_enumerator(0...read.size, '-', &.even?).seq
    read.convert_quality_scores(:solexa).error_probabilities
    CRYSTAL
  "bio-crystal/bio/sequence/format" => <<-CRYSTAL,
    seq = Bio::Sequence.new("ACGT", entry_id: "s1")
    seq.output(:raw) + Bio::Sequence::Format.names.join
    Bio::Sequence::Format[:raw]?.try(&.format(seq))
    begin
      seq.output(:fasta)
    rescue error : Bio::UnknownFormatError
      error.known
    end
    CRYSTAL
  "bio-crystal/bio/sequence/adapter" => <<-CRYSTAL,
    class Entry
      include Bio::Sequence::Adapter

      def entry_id : String?
        "e1"
      end

      def_to_biosequence :entry_id, seq: "acgt", features: nil, topology: Bio::Topology::Circular
    end
    Entry.new.to_biosequence.output(:raw)
    CRYSTAL
  "bio-crystal/bio/db/fasta" => <<-CRYSTAL,
    seq = Bio::Sequence.new("ACGT", entry_id: "s1")
    seq.output(:fasta) == seq.output(Bio::Fasta::Formatter.new(width: 2))
    Bio::Fasta::Reader.new(IO::Memory.new(seq.output(:fasta))).first
    Bio::FlatFile.open(Bio::FastaFormat, IO::Memory.new(">a\nAC\n"), &.first.to_biosequence)
    Bio::FlatFile.auto(IO::Memory.new(">a\nAC\n"), &.first.entry_id)
    Bio::FastaFormat.new(">gi|1|gb|AB000001.1| x\nAC\n").to_biosequence.primary_accession
    Bio::FastaNumericFormat.new(">a\n10 20\n").apply_to(seq[0, 2], :phred).to_qual
    seq.copy_with(quality_scores: [1, 2, 3, 4]).output(:qual)
    CRYSTAL
  "bio-crystal/bio/db/fastq" => <<-CRYSTAL,
    read = Bio::Fastq::Reader.new(IO::Memory.new("@r1\nACGT\n+\nII5#\n"), encoding: :sanger).first
    read.output(:fastq_solexa) + read.to_fastq(:illumina13, width: 2, repeat_title: true)
    Bio::Fastq.open(IO::Memory.new("@r\nA\n+\nI\n"), encoding: :sanger, &.first.quality_scores)
    Bio::FlatFile.auto(IO::Memory.new("@r\nA\n+\nI\n"), &.first.as(Bio::Fastq).with_encoding(:sanger).to_biosequence)
    String.build { |io| Bio::Fastq::Writer.new(io, encoding: :sanger) << Bio::Fastq.new("@r\nA\n+\nI\n", encoding: :sanger) }
    CRYSTAL
  "bio-crystal/bio/db/genbank" => <<-'CRYSTAL',
    text = "LOCUS       X1                         4 bp    DNA     linear   SYN 01-OCT-2026\n" \
           "FEATURES             Location/Qualifiers\n     gene            1..4\n                     /gene=\"x\"\n" \
           "ORIGIN\n        1 acgt\n//\n"
    entry = Bio::GenBank.new(text)
    entry.features.first["gene"] + entry.locus.natype.to_s + entry.to_biosequence.output(:genbank)
    Bio::FlatFile.auto(IO::Memory.new(text), &.first.as(Bio::GenBank).each_cds { })
    Bio::FlatFile.open(Bio::GenPept, IO::Memory.new(text.sub(" bp ", " aa ")), &.first.dbsource)
    String.build { |io| Bio::GenBank::Writer.new(io) << entry }
    Bio::RefSeq.new(text).to_biosequence.to_genbank
    CRYSTAL
  "bio-crystal/bio/db/embl" => <<-'CRYSTAL',
    text = "ID   X1; SV 1; linear; mRNA; STD; SYN; 4 BP.\nXX\nFH   Key             Location/Qualifiers\nFH\n" \
           "FT   gene            1..4\nFT                   /gene=\"x\"\nXX\n" \
           "SQ   Sequence 4 BP; 1 A; 1 C; 1 G; 1 T; 0 other;\n     acgt                                                                       4\n//\n"
    entry = Bio::EMBL.new(text)
    entry.features.first["gene"] + entry.id_line.molecule_type.to_s + entry.to_biosequence.output(:embl)
    Bio::FlatFile.auto(IO::Memory.new(text), &.first.as(Bio::EMBL).each_cds { })
    String.build { |io| Bio::EMBL::Writer.new(io) << entry }
    entry.to_biosequence.to_embl
    CRYSTAL
  "bio-crystal/bio/db/uniprotkb" => <<-'CRYSTAL',
    text = "ID   X_HUMAN   Reviewed;   4 AA.\nDE   RecName: Full=X;\nGN   Name=X1;\nSQ   SEQUENCE   4 AA;  1 MW;  0 CRC64;\n     MKVL\n//\n"
    entry = Bio::UniProtKB.new(text)
    entry.protein_name.to_s + entry.gene_name.to_s + entry.to_biosequence.output(:fasta)
    Bio::FlatFile.auto(IO::Memory.new(text), &.first.as(Bio::UniProtKB).aaseq)
    Bio::SwissProt.new(text).synonyms + Bio::TrEMBL.new(text).synonyms + Bio::SPTR.new(text).synonyms
    CRYSTAL
  "bio-crystal/bio/db/gff3" => <<-'CRYSTAL',
    text = "##gff-version 3\nc\t.\tCDS\t1\t3\t.\t+\t0\tID=x;Parent=m\nc\t.\tmRNA\t1\t3\t.\t+\t.\tID=m\n##FASTA\n>c\nATG\n"
    reader = Bio::GFF3::Reader.new(IO::Memory.new(text))
    reader.first.span.to_one_based
    reader.sequence_regions + [Bio::GFF3::SequenceRegion.parse("##sequence-region c 1 3")]
    Bio::GFF3::Reader.new(IO::Memory.new(text)).blocks.first.children(Bio::GFF3::Feature.new([Bio::GFF3::Record.new("c", "mRNA", Bio::Span.new(0, 3), attributes: [Bio::GFF3::Attribute.new("ID", "m")])]))
    Bio::GFF3::Reader.new(IO::Memory.new(text)).annotated_sequences.first.features.first.locations
    Bio::GFF3.unescape("a%3Bb") + Bio::GFF3::Target.parse("t 1 3 +").target_id + Bio::FormatDetector.default.detect(text)
    CRYSTAL
  "bio-crystal/bio/tree" => <<-CRYSTAL,
    root = Bio::Tree::Node.new
    leaf = Bio::Tree::Node.new("a", support: 90.0, nhx: [{"S", "human"}])
    tree = Bio::Tree.new(root, [Bio::Tree::Edge.new(root, leaf, 0.5)])
    tree.distance(root, leaf)
    tree.lowest_common_ancestor(root, leaf).name
    tree.subtree(leaf).remove_nonsense_nodes.unroot.distance_matrix
    tree.adjacency_matrix(&.distance)
    tree.leaves.map(&.name) + tree.path(leaf, root).map(&.name)
    CRYSTAL
  "bio-crystal/bio/db/newick" => <<-CRYSTAL,
    tree = Bio::Newick.parse("((a:1,b:2)95,'c d'[&&NHX:S=x]);", internal_labels: :support)
    tree.distance(tree.node_named("a").not_nil!, tree.node_named("b").not_nil!)
    Bio::Newick::Reader.new(IO::Memory.new("(a,b);(c);")).map(&.size).to_a
    tree.to_newick(indent: "  ", support: :label) + tree.to_nhx + tree.output(:newick)
    Bio::Newick::Writer.new(IO::Memory.new) << tree
    CRYSTAL
  "bio-crystal/bio/alignment" => <<-CRYSTAL,
    aln = Bio::Alignment.new({"a" => "AC-G", "b" => Bio::Sequence::NA.new("acg")})
    aln.consensus_string(0.5, gap_mode: :ignore) + aln.consensus_iupac + aln.match_line
    aln.site(1).consensus_iupac
    aln.normalize.strip.slice(1, 2).subseq(1).remove_all_gaps.convert_match.convert_unmatch.concat("t").sequences
    aln.each_window(2) { }
    CRYSTAL
  "bio-crystal/bio/alignment/clustal" => <<-CRYSTAL,
    aln = Bio::Alignment.new(["MKV", "MKI"])
    aln.output(:clustal) + aln.output(Bio::Alignment::ClustalFormatter.new(seqnos: true, letter_case: :lower))
    CRYSTAL
  "bio-crystal/bio/alignment/fasta" => <<-CRYSTAL,
    Bio::Alignment.new(["MKV"]).output(Bio::Alignment::FastaFormatter.new(width: 2, gap_char: '-'))
    CRYSTAL
  "bio-crystal/bio/alignment/phylip" => <<-CRYSTAL,
    aln = Bio::Alignment.new(["MKV", "MKI"])
    aln.output(:phylip) + aln.output(:phylipnon) + aln.output(Bio::Alignment::PhylipFormatter.new(width: 20))
    CRYSTAL
  "bio-crystal/bio/alignment/msf" => <<-CRYSTAL,
    aln = Bio::Alignment.new(["MKV", "MKI"])
    aln.output(Bio::Alignment::MsfFormatter.new(entry_id: "x.msf", time: Time.utc(2026, 1, 1)))
    Bio::Alignment::MsfFormatter.checksum("MKV")
    CRYSTAL
  "bio-crystal/bio/alignment/molphy" => <<-CRYSTAL,
    Bio::Alignment.new(["MKV", "MKI"]).output(Bio::Alignment::MolphyFormatter.new(width: 2))
    CRYSTAL
  "bio-crystal/bio/command" => <<-CRYSTAL,
    result = Bio::Command.run(["true"], input: "x", env: {"A" => "b"}, chdir: ".", check: false)
    result.success? || result.exit_code || result.signal
    Bio::Command.run(["true"]) { |stdout| stdout.gets_to_end }.size
    Bio::Command.query(["true"], Bytes.empty) + result.stderr
    Bio::CommandError.new("x", command: ["a"], signal: Signal::TERM).signal
    CRYSTAL
  "bio-crystal/bio/blast" => <<-CRYSTAL,
    reports = Bio::Blast.reports("q1\ts1\t90.0\t10\t1\t0\t1\t10\t1\t10\t1e-5\t20.0\n")
    hsp = reports.first.hits.first.hsps.first
    hsp.query_span.to_range.size + hsp.hit_span.to_one_based[0]
    Bio::Blast::TextReader.new(IO::Memory.new("")).to_a + Bio::Blast::TabularReader.new(IO::Memory.new("")).to_a
    Bio::Blast.detect(Bytes.empty).try(&.error_name)
    Bio::Blast::Runner.new("blastp", db: "nr", options: ["-evalue", "1e-5"], format: :text).command
    Bio::Blast::RPSBlast.reports("").map(&.version_date) + Bio::Blast::Bl2seq.reports("").map(&.version_number)
    Bio::Blast::WUBlastReader.new(IO::Memory.new("")).to_a.map { |report| report.hits.map(&.hsps.map(&.pvalue)) }
    CRYSTAL
  "bio-crystal/bio/blast/xml" => <<-CRYSTAL,
    Bio::Blast::XMLReader.new(IO::Memory.new("<BlastOutput></BlastOutput>")).to_a
    Bio::Blast.reports("<BlastOutput></BlastOutput>").size
    CRYSTAL
  "bio-crystal/bio/search_io" => <<-CRYSTAL,
    result = Bio::SearchIO.parse("psLayout version 3\n\nmatch\n------\n", Bio::SearchIO::Format::BlatPsl)
    Bio::SearchIO.detect("# hmmsearch :: x\n# HMMER 3.4\n")
    Bio::SearchIO::HMMER3.parse_tblout("")
    Bio::SearchIO::Exonerate.parse("vulgar: a 0 5 + t 0 5 + 5 M 5 5\n").first.hsps.first.fragments.first.query_span
    Bio::SearchIO::HHsuite.parse("Query q\n").first.id
    Bio::SearchIO.parse("qx\ttx\t100.0\t60\t0\t0\t11\t70\t101\t160\t3e-27\t111\n").first.hsps.first.query_span
    CRYSTAL
  "bio-crystal/bio/search_io/xml" => <<-CRYSTAL,
    Bio::SearchIO.parse("<BlastXML2><BlastOutput2/></BlastXML2>", Bio::SearchIO::Format::BlastXML2) rescue nil
    Bio::SearchIO.parse("<protein-matches/>").size
    CRYSTAL
  "bio-crystal/bio/ncbi/qblast" => <<-CRYSTAL,
    Bio::NCBI::QBlast.new(email: "me@example.org").rate_limiter
    Bio::NCBI::QBlast::PROGRAMS
    CRYSTAL
  "bio-crystal/bio/paml" => <<-CRYSTAL,
    Bio::PAML::Control.new(seqfile: "codons.phy", NSsites: [0, 3]).to_s
    Bio::PAML::Codeml::Report.new("").models.first.lnl rescue nil
    Bio::PAML::Baseml::Report.new("").kappa rescue nil
    Bio::PAML::Yn00::Report.new("").yang_nielsen rescue nil
    Bio::PAML::Rates.new("").size rescue nil
    Bio::PAML::Codeml.new({"model" => 0}).command
    Bio::PAML::Runner.sequential(Bio::Alignment.new([{"a", "ATG"}]))
    CRYSTAL
  "bio-crystal/bio/db/medline" => <<-CRYSTAL,
    record = Bio::MEDLINE.new("PMID- 1\nAU  - Goto N\nPG  - 2617-9")
    record.authors.first + record.pages.to_s + record.reference.pubmed.to_s
    Bio::MEDLINE::Reader.new("").to_a
    CRYSTAL
  "bio-crystal/bio/db/kegg" => <<-CRYSTAL,
    gene = Bio::KEGG::GENES.new("ENTRY       b1  CDS  T1\nDBLINKS     X: 1\n///\n")
    gene.dblinks["X"].first + gene.locations.to_s + Bio::KEGG.entry_kind("ENTRY       C1   Compound".to_slice).to_s
    Bio::KEGG::EXPRESSION.new("o\t0\t0\t2\t1\t3\t1\n").up_regulated.size
    Bio::FlatFile.open(Bio::KEGG::PATHWAY, IO::Memory.new(""), &.to_a)
    CRYSTAL
  "bio-crystal/bio/db/kegg/compound" => <<-CRYSTAL,
    Bio::KEGG::COMPOUND.new("ENTRY       C1   Compound\nMASS        1.5\n").mass
    CRYSTAL
  "bio-crystal/bio/db/kegg/kgml" => <<-CRYSTAL,
    kgml = Bio::KEGG::KGML.new(%(<pathway name="p"><entry id="1" name="a" type="b"/></pathway>))
    kgml.entries.first.names.size + kgml.relations.size
    CRYSTAL
  "bio-crystal/bio/db/go" => <<-CRYSTAL,
    Bio::GO::OBO.parse("[Term]\nid: GO:1\n").terms.first.id
    Bio::GO::Ontology.new("$root ; GO:0000001\n").goid2term("0000001")
    Bio::GO::External2go.parse("A:1 > GO:x ; GO:0000001\n").go_ids
    Bio::GO::GeneAssociation::Reader.new(IO::Memory.new("")).to_a
    CRYSTAL
  "bio-crystal/bio/ontology" => <<-CRYSTAL,
    graph = Bio::Ontology::Graph.parse("[Term]\nid: A:1\nis_a: A:2\n\n[Term]\nid: A:2\n")
    graph.ancestors("A:1").size + graph.cycles.size
    CRYSTAL
  "bio-crystal/bio/msa" => <<-CRYSTAL,
    Bio::MSA.align({"a" => "ACGT", "b" => "ACGA"}).alignment.length
    Bio::MSA::SubstitutionMatrix.identity("ACGT").scaled(2.0)['A', 'A']
    Bio::MSA.align_pair("ACGT", "AGT", Bio::MSA::Scoring.nucleotide, mode: :linear).score
    CRYSTAL
  "bio-crystal/bio/db/go/obo" => <<-CRYSTAL,
    Bio::GO::OBO::Reader.new(IO::Memory.new("format-version: 1.4\n")).header.format_version
    CRYSTAL
  "bio-crystal/bio/db/prosite" => <<-CRYSTAL,
    Bio::PROSITE.pa2re("[AC]-x-V-x(4)-{ED}.").source
    Bio::PROSITE.new("ID   X; PATTERN.\nPA   C-x.\n//\n").re
    CRYSTAL
  "bio-crystal/bio/db/aaindex" => <<-CRYSTAL,
    Bio::AAindex.auto("H X\nM rows = A, cols = A\n  1.0\n//\n").class
    Bio::FlatFile.open(Bio::AAindex1, IO::Memory.new(""), &.to_a)
    CRYSTAL
  "bio-crystal/bio/db/rebase" => <<-CRYSTAL,
    rebase = Bio::REBASE.new("DemAI CACCTGC 7 2 0 11 15 0 0\n")
    rebase["DemAI"].primary_strand_cuts.size + rebase.enzymes.size
    rebase.enzyme_name?("demai") && Bio::REBASE.raw_to_reference("A, B., Unpublished observations.").title
    CRYSTAL
  "bio-crystal/bio/pathway" => <<-CRYSTAL,
    graph = Bio::Pathway.new([Bio::Relation.new("a", "b", 2), Bio::Relation.new("b", "c", 1)], nodes: ["z"])
    graph.bfs("a")[0].size + graph.dfs[:tree_edges].size + graph.dijkstra("a")[0]["c"]
    graph.bellman_ford("a").try(&.[0].size)
    graph.floyd_warshall[1][3].to_s + graph.kruskal.dump_list + graph.dump_matrix(0)
    graph.to_undirected.cliques.size + graph.subgraph(["a", "b"]).edge_count
    graph.to_undirected.cliquishness("b").to_s + graph.dfs_topological_sort.first
    CRYSTAL
  "bio-crystal/bio/restriction_enzyme" => <<-CRYSTAL,
    rebase = Bio::REBASE.new("DemCI AGGCCT 6 2 1 3 3 0 0\n")
    enzyme = Bio::RestrictionEnzyme.new(rebase, "demci")
    enzyme.primary.with_cut_symbols + enzyme.aligned_strands_with_cuts.complement
    result = Bio::RestrictionEnzyme.cut("ttaggcctt", enzyme, "g^aattc", view_ranges: true)
    result.as(Bio::RestrictionEnzyme::Fragments).primary.size
    Bio::Sequence::NA.new("cagagag").cut_with_enzyme("ag^ag").as(Bio::RestrictionEnzyme::Fragments).complement
    Bio::RestrictionEnzyme::Analysis.cut_without_permutations("ttaggcctt", "agg^cct").size
    range = Bio::RestrictionEnzyme::SequenceRange.new(0, 5)
    range.add_cut_range(0, nil, nil, 3)
    range.fragments.for_display.size
    CRYSTAL
  "bio-crystal/bio/db/soft" => <<-CRYSTAL,
    soft = Bio::SOFT.new("^SAMPLE = S\n!Sample_title = t\n")
    soft.samples["S"]["title"] + soft.samples["S"].values("title").size.to_s
    soft.platform?.try(&.table?).try(&.rows.first?.try(&.["ID"]?))
    Bio::SOFT.each_entity(IO::Memory.new("")) { |entity| entity.id }
    CRYSTAL
  "bio-crystal/bio/db/nbrf" => <<-CRYSTAL,
    entry = Bio::NBRF.new(">P1;X\nd\nMKV*\n")
    entry.aaseq.seq + entry.to_biosequence.seq + Bio::NBRF.to_nbrf(seq: "acgt")
    Bio::FlatFile.open(Bio::NBRF, IO::Memory.new(""), &.to_a)
    CRYSTAL
  "bio-crystal/bio/db/lasergene" => <<-CRYSTAL,
    entry = Bio::Lasergene.new("X (1,2)\n^^\nAC\n")
    entry.naseq.seq + entry.name.to_s + entry.total_sequences.to_s
    CRYSTAL
  "bio-crystal/bio/db/transfac" => <<-CRYSTAL,
    entry = Bio::TRANSFAC.auto("AC  M1\nP0  A C G T\n01  1 2 3 4 N\n//\n")
    entry.as(Bio::TRANSFAC::MATRIX).ma.size + entry.references.size
    Bio::FlatFile.open(Bio::TRANSFAC, IO::Memory.new(""), &.to_a)
    CRYSTAL
  "bio-crystal/bio/db/litdb" => <<-CRYSTAL,
    entry = Bio::LITDB.new("CODE        1\nAUTHOR      Boyd,L.A.\nVOLUME      Vol.1, 2-3 (1991)\nEND\n")
    entry.reference.authors.first + entry.keyword.size.to_s + entry.to_biosequence.seq
    Bio::FlatFile.open(Bio::LITDB, IO::Memory.new(""), &.to_a)
    CRYSTAL
  "bio-crystal/bio/db/sanger_chromatogram" => <<-CRYSTAL,
    Bio::Abif.new(Bytes.empty) rescue Bio::Abif.detect?(Bytes.empty)
    Bio::Scf.new(Bytes.empty).complement.atrace rescue Bio::Scf.detect?(Bytes.empty)
    Bio::Abif.read("x.ab1").entry("PBAS").try(&.value) rescue nil
    Bio::Scf.read("x.scf").to_biosequence.quality_scores rescue nil
    CRYSTAL
  "bio-crystal/bio/db/pdb" => <<-CRYSTAL,
    structure = Bio::PDB.new("ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 20.00           C")
    structure.models.first["A"].aaseq.to_s + structure.seqres.size.to_s + structure.reference.inspect
    Bio::PDB::Utils.dihedral_angle({0, 0, 1}, {0, 0, 0}, {1, 0, 0}, {1, 1, 0}) + structure.geometric_centre.r
    Bio::PDB::Record.parse_line("HEADER    X").record_name
    Bio::PDB::ChemicalComponent.parse_all("").size
    CRYSTAL
  "bio-crystal/bio/ncbi" => <<-CRYSTAL,
    client = Bio::NCBI::REST.new(email: "me@example.org", requests_per_second: 1.0, max_retries: 0)
    client.rate_limiter.interval + client.retry_delay
    Bio::NCBI::History.new("pubmed", "MCID_x", 1, 8).count
    Bio::NetworkError.new("x", status_code: 429, attempts: 2).server_message
    CRYSTAL
  "bio-crystal/bio/pubmed" => <<-CRYSTAL,
    Bio::PubMed.new(Bio::NCBI::REST.new(api_key: "k")).rest.api_key
    CRYSTAL
  "bio-crystal/bio/phylip" => <<-CRYSTAL,
    Bio::Phylip::PhylipFormat.new("1 3\na         ACG\n").alignment.size
    Bio::Phylip::AlignmentReader.new("").to_a
    Bio::Phylip::DistanceMatrix.new("1\na         0.0\n").to_s(:lower)
    Bio::Phylip::DistanceMatrixReader.new("").to_a
    CRYSTAL
  "bio-crystal/bio/meme" => <<-CRYSTAL,
    Bio::Meme::MotifFile.new("").motifs.map(&.sites.map(&.span))
    Bio::Meme::Mast::Report.new("").hits.map(&.span)
    Bio::Meme::Mast.new("meme.txt", "db.fa").command
    CRYSTAL
  "bio-crystal/bio/emboss" => <<-CRYSTAL,
    Bio::EMBOSS.command("seqret", ["-sequence", "a.fa"])
    Bio::EMBOSS::PairwiseReport.new("").alignments.map(&.span1) rescue nil
    CRYSTAL
  "bio-crystal/bio/hmmer" => <<-CRYSTAL,
    Bio::HMMER.reports("").first.hits.map(&.hsps.map(&.seq_span)) rescue nil
    Bio::HMMER::Runner.new("hmmpfam", "Pfam", "q.fa").command
    CRYSTAL
  "bio-crystal/bio/fasta_search" => <<-CRYSTAL,
    Bio::Fasta::Report.parse("").first.hits.map(&.target.span) rescue nil
    Bio::Fasta::Runner.new("fasta36", "db.fa").command("q.fa")
    CRYSTAL
  "bio-crystal/bio/alignment/multi_fasta" => <<-CRYSTAL,
    Bio::Alignment::MultiFastaFormat.new(">a\nAC\n").alignment.consensus_string
    CRYSTAL
  "bio-crystal/bio/alignment/factory" => <<-CRYSTAL,
    Bio::ClustalW::Report.new("CLUSTAL\n\na AC\n").match_line
    Bio::ClustalW.new.command("in.fa", "out.aln")
    CRYSTAL
  "bio-crystal/bio/clustalw" => <<-CRYSTAL,
    Bio::ClustalW::Report.new("CLUSTAL\n\na AC\n").alignment.names
    Bio::ClustalW.new(["-type=protein"]).query(">a\nAC\n") rescue nil
    CRYSTAL
  "bio-crystal/bio/mafft" => <<-CRYSTAL,
    Bio::MAFFT::Report.new(">a\nAC\n").alignment.size
    Bio::MAFFT.new(["--auto"]).command("in.fa", "out.fa")
    CRYSTAL
  "bio-crystal/bio/muscle" => <<-CRYSTAL,
    Bio::Muscle.new(legacy: true).command("in.fa", "out.fa")
    CRYSTAL
  "bio-crystal/bio/probcons" => <<-CRYSTAL,
    Bio::Probcons.new.command("in.fa", "out.fa")
    CRYSTAL
  "bio-crystal/bio/tcoffee" => <<-CRYSTAL,
    Bio::Tcoffee.new.align(">a\nAC\n") rescue nil
    CRYSTAL
  "bio-crystal/bio/gcg" => <<-CRYSTAL,
    Bio::GCG::Msf.new("").alignment rescue nil
    Bio::GCG::Seq.new(Bio::GCG::Seq.to_gcg(entry_id: "x", seq: "AC", seq_type: "N", date: "d")).naseq
    CRYSTAL
  "bio-crystal/bio/blat" => <<-CRYSTAL,
    Bio::Blat::Report.new("").queries.map { |name, hits| {name, hits.map(&.blocks.map(&.target_span))} }
    CRYSTAL
  "bio-crystal/bio/sim4" => <<-CRYSTAL,
    Bio::Sim4::Report.new("").hits.map(&.exons.map(&.hit_span)) rescue nil
    Bio::Sim4::Runner.new("g.fa").command("m.fa")
    CRYSTAL
  "bio-crystal/bio/spidey" => <<-CRYSTAL,
    Bio::Spidey::Report.parse("").map(&.hits.map(&.exons.map(&.genomic.span))) rescue nil
    CRYSTAL
  "bio-crystal/bio/db/fasta/defline" => <<-CRYSTAL,
    defline = Bio::FastaDefline.new(">gi|671595|emb|CAA85678.1| rubisco [Perovskia abrotanoides]")
    defline.get("emb")
    defline.accessions + defline.id_strings + defline.words
    Bio::FastaDefline.new("sp|P1|X_HUMAN name OS=Homo sapiens").uniprot.try(&.organism)
    CRYSTAL
  "bio-crystal/bio/io/flat_file" => <<-CRYSTAL,
    splitter = Bio::FlatFile::Delimited.new("demo", header: ">", terminator: "//", max_entry_size: 1024)
    reader = Bio::FlatFile::Reader(String).new(IO::Memory.new(">a\n//\n"), splitter) { |raw, _| raw.to_s }
    reader.to_a
    Bio::FlatFile.uncompressed(IO::Memory.new("x")).gets_to_end
    Bio::FlatFile::AutoDetect.default.names
    CRYSTAL
  "bio-crystal/bio/io/flat_file_index" => <<-'CRYSTAL',
    Bio::FlatFileIndex::Scheme.for(Bio::GenBank).secondary.map(&.name)
    Bio::FlatFileIndex.scan(IO::Memory.new(">a\nAC\n"), "FASTA") { |entry, offset, length| {entry.entry_id, offset, length} }
    Bio::FlatFileIndex.open("idx") { |index| index["x"]?.try(&.entry_id) } rescue nil
    CRYSTAL
  "bio-crystal/bio/residues" => <<-CRYSTAL,
    text = Bio::Residues::Text.new("ACGTNacgt")
    text[2, 5].reverse_complement.rna.to_s
    text.to_na.seq + text[1..3].to_sequence.seq
    CRYSTAL
  "bio-crystal/bio/gene_model" => <<-CRYSTAL,
    tx = Bio::GeneModel::Transcript.new("t", "c", Bio::Strand::Reverse, [Bio::Span.new(0, 12)], cds: Bio::Span.new(0, 12))
    tx.genomic_to_protein?(5) || tx.protein("atgaaacccgga").seq
    CRYSTAL
  "bio-crystal/bio/gene_model_gff3" => <<-CRYSTAL,
    Bio::GeneModel.from_gff3(Bio::GFF3::Reader.new(IO::Memory.new("##gff-version 3\n"))).genes
    CRYSTAL
  "bio-crystal/bio/refflat" => <<-CRYSTAL,
    Bio::UCSC::RefFlat.parse("").size + Bio::UCSC::RefFlat.gene_models("").genes.size
    CRYSTAL
  "bio-crystal/bio/cytoband" => <<-CRYSTAL,
    Bio::UCSC::CytoBand.parse("chr1\t0\t5\tp1\tgneg\n").locus("chr1", Bio::Span.new(0, 1))
    CRYSTAL
  "bio-crystal/bio/hgnc" => <<-CRYSTAL,
    Bio::HGNC.parse("symbol\thgnc_id\nA\t1\n")["A"].hgnc_id
    CRYSTAL
  "bio-crystal/bio/geneid" => <<-CRYSTAL,
    Bio::GeneID.parse("").genes.size
    CRYSTAL
  "bio-crystal/bio/genemark" => <<-CRYSTAL,
    Bio::GeneMark.parse("").gene_models.genes.size
    CRYSTAL
  "bio-crystal/bio/feature_gc" => <<-CRYSTAL,
    Bio::FeatureGC.of("acgt", Bio::Span.new(0, 4)).gc_fraction
    CRYSTAL
  "bio-crystal/bio/fasta_splitter" => <<-CRYSTAL,
    Bio::Fasta::Splitter.split(IO::Memory.new(">a\nAC\n"), records: 1) { |_| IO::Memory.new }
    CRYSTAL
  "bio-crystal/bio/blast_gff3" => <<-CRYSTAL,
    Bio::GFF3::UniProtConverter.new.to_gff3([] of Bio::SearchIO::QueryResult)
    CRYSTAL
  "bio-crystal/bio/packed_sequence" => <<-CRYSTAL,
    packed = Bio::PackedSequence.new("ACGTNNacgt", Bio::PackedSequence::Encoding::TwoBit)
    packed[2, 5].reverse_complement.to_s + packed.byte_at(3).to_s
    Bio::PackedSequence::Builder.new(capacity: 10).<<("ACGT").build.size
    CRYSTAL
  "bio-crystal/bio/file_sequence" => <<-CRYSTAL,
    Bio::FileSequence.fai("genome.fa", "chr1")[0, 10].to_s
    Bio::FileSequence.new("genome.fa", offset: 6_i64, size: 10_i64, line_bases: 60, line_width: 61)
    CRYSTAL
  "bio-crystal/bio/remote_sequence" => <<-CRYSTAL,
    class Fetch < Bio::RemoteSequence::Fetcher
      def origin : String
        "x"
      end

      def fetch(start : Int64, count : Int32) : Bytes
        Bytes.new(count)
      end
    end
    Bio::RemoteSequence.new(Fetch.new, size: 10_i64)[2, 3].to_s
    CRYSTAL
  "bio-crystal/bio/remote_sequence/ncbi" => <<-CRYSTAL,
    Bio::RemoteSequence.ncbi(Bio::NCBI::REST.new, "NC_000001.11", size: 100)[0, 10].to_s
    CRYSTAL
  "bio-crystal/bio/db/tagged" => <<-CRYSTAL,
    class Demo < Bio::EMBLDB
      def initialize(text : String)
        super(text, 5)
      end

      def entry_id : String?
        fetch("ID")
      end

      def definition : String?
        get("DE")
      end

      def to_biosequence : Bio::Sequence
        Bio::Sequence.new("")
      end
    end

    class Locus < Bio::KEGGDB
      def entry_id : String?
        field_lines("ENTRY").first?
      end

      def definition : String?
        subfields(fields("NAME").first).first?
      end

      def to_biosequence : Bio::Sequence
        Bio::Sequence.new("")
      end
    end
    Demo.new("ID   X\n//\n").tags
    Locus.new("ENTRY       X\n").exists?("ENTRY")
    CRYSTAL
}

describe "selective requires" do
  src = File.expand_path("../src", __DIR__)
  crystal = ENV["CRYSTAL"]? || "crystal"

  it "registers only the alignment writers that are required" do
    default_path = `#{crystal} env CRYSTAL_PATH`.strip
    File.tempfile("selective", ".cr") do |file|
      file.puts %(require "bio-crystal/bio/alignment/format")
      file.puts %(print Bio::Alignment::Format.names.inspect, ' ')
      file.puts %(require "bio-crystal/bio/alignment/phylip")
      file.puts %(print Bio::Alignment::Format.names.inspect)
      file.flush
      output = IO::Memory.new
      error = IO::Memory.new
      status = Process.run(crystal, ["run", "--no-color", file.path],
        env: {"CRYSTAL_PATH" => "#{src}#{Process::PATH_DELIMITER}#{default_path}"}, output: output, error: error)
      fail "program failed:\n#{error}" unless status.success?
      output.to_s.should eq(%([] ["phylip", "phylipnon"]))
    end
  end

  it "keeps the BLAST XML reader, and libxml2, out of bio-crystal" do
    default_path = `#{crystal} env CRYSTAL_PATH`.strip
    File.tempfile("selective", ".cr") do |file|
      file.puts %(require "bio-crystal")
      file.puts %(print {{ Bio::Blast.has_constant?("XMLReader") }}, ' ', {{ @top_level.has_constant?("XML") }}, ' ')
      file.puts %(begin; Bio::Blast.reports("<BlastOutput>"); rescue ex : ArgumentError; print ex.message; end)
      file.flush
      output = IO::Memory.new
      error = IO::Memory.new
      status = Process.run(crystal, ["run", "--no-color", file.path],
        env: {"CRYSTAL_PATH" => "#{src}#{Process::PATH_DELIMITER}#{default_path}"}, output: output, error: error)
      fail "program failed:\n#{error}" unless status.success?
      output.to_s.should eq(%(false false No reader for BLAST XML; require "bio-crystal/bio/blast/xml"))
    end
  end

  it "keeps the SearchIO XML layouts out of bio-crystal" do
    default_path = `#{crystal} env CRYSTAL_PATH`.strip
    File.tempfile("selective", ".cr") do |file|
      file.puts %(require "bio-crystal")
      file.puts %(print {{ Bio::SearchIO.has_constant?("XMLFormats") }}, ' ')
      file.puts %(begin; Bio::SearchIO.parse("<BlastXML2><BlastOutput2/></BlastXML2>"); rescue ex : ArgumentError; print ex.message; end)
      file.flush
      output = IO::Memory.new
      error = IO::Memory.new
      status = Process.run(crystal, ["run", "--no-color", file.path],
        env: {"CRYSTAL_PATH" => "#{src}#{Process::PATH_DELIMITER}#{default_path}"}, output: output, error: error)
      fail "program failed:\n#{error}" unless status.success?
      output.to_s.should eq(%(false No reader for BLAST XML2; require "bio-crystal/bio/search_io/xml"))
    end
  end

  it "keeps the KGML reader, and libxml2, out of bio-crystal" do
    default_path = `#{crystal} env CRYSTAL_PATH`.strip
    File.tempfile("selective", ".cr") do |file|
      file.puts %(require "bio-crystal")
      file.puts %(print {{ Bio::KEGG.has_constant?("KGML") }}, ' ', {{ @top_level.has_constant?("XML") }}, ' ')
      file.puts %(print Bio::KEGG::GENES.new("ENTRY       b1  CDS  T1\\n").entry_id)
      file.flush
      output = IO::Memory.new
      error = IO::Memory.new
      status = Process.run(crystal, ["run", "--no-color", file.path],
        env: {"CRYSTAL_PATH" => "#{src}#{Process::PATH_DELIMITER}#{default_path}"}, output: output, error: error)
      fail "program failed:\n#{error}" unless status.success?
      output.to_s.should eq("false false b1")
    end
  end

  it "keeps the NCBI clients, and OpenSSL, out of bio-crystal" do
    default_path = `#{crystal} env CRYSTAL_PATH`.strip
    File.tempfile("selective", ".cr") do |file|
      file.puts %(require "bio-crystal")
      file.puts %(print {{ Bio.has_constant?("NCBI") }}, ' ', {{ Bio.has_constant?("PubMed") }}, ' ')
      file.puts %(print {{ @top_level.has_constant?("HTTP") }}, ' ', {{ @top_level.has_constant?("OpenSSL") }}, ' ')
      file.puts %(print Bio::MEDLINE.new("PMID- 1").pmid)
      file.flush
      output = IO::Memory.new
      error = IO::Memory.new
      status = Process.run(crystal, ["run", "--no-color", file.path],
        env: {"CRYSTAL_PATH" => "#{src}#{Process::PATH_DELIMITER}#{default_path}"}, output: output, error: error)
      fail "program failed:\n#{error}" unless status.success?
      output.to_s.should eq("false false false false 1")
    end
  end

  SELECTIVE_PROGRAMS.each do |path, body|
    it "compiles the documented #{path} lookups on their own" do
      default_path = `#{crystal} env CRYSTAL_PATH`.strip
      File.tempfile("selective", ".cr") do |file|
        file.puts %(require "#{path}")
        file.puts body
        file.flush
        error = IO::Memory.new
        status = Process.run(crystal, ["build", "--no-codegen", "--no-color", file.path],
          env: {"CRYSTAL_PATH" => "#{src}#{Process::PATH_DELIMITER}#{default_path}"}, error: error)
        fail "#{path} did not compile alone:\n#{error}" unless status.success?
      end
    end
  end
end
