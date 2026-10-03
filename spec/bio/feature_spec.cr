require "../spec_helper"

private alias Q = Bio::Feature::Qualifier

describe Bio::Feature do
  describe "BioRuby test_feature.rb" do
    qualifier = Q.new("organism", "Arabidopsis thaliana")
    feature = Bio::Feature.new("source", "1..615", [qualifier])

    it "holds a qualifier name and value (TestQualifier)" do
      gene = Q.new("gene", "CDS")
      gene.qualifier.should eq("gene")
      gene.value.should eq("CDS")
    end

    it "holds key, position, and qualifiers" do
      feature.feature.should eq("source")
      feature.position.should eq("1..615")
      feature.qualifiers.to_a.should eq([qualifier])
    end

    it "parses its location" do
      feature.locations.first.to_one_based.should eq({1, 615})
    end

    it "appends a qualifier to a copy" do
      appended = feature.with_qualifier(Q.new("db_xref", "taxon:3702"))
      appended.qualifiers.last.qualifier.should eq("db_xref")
      appended.qualifiers.size.should eq(2)
      feature.qualifiers.size.should eq(1)
    end

    it "yields each qualifier" do
      values = [] of String?
      feature.each { |each| values << each.value }
      values.should eq(["Arabidopsis thaliana"])
    end

    it "groups values by name (to_hash, [])" do
      repeated = feature.with_qualifier(Q.new("organism", "Arabidopsis thaliana"))
      repeated.to_h.should eq({"organism" => ["Arabidopsis thaliana", "Arabidopsis thaliana"]})
      repeated.values("organism").should eq(["Arabidopsis thaliana", "Arabidopsis thaliana"])
    end
  end

  describe "qualifiers" do
    feature = Bio::Feature.new("CDS", "join(12..78,134..202)", [
      Q.new("note", "first"),
      Q.new("pseudo"),
      Q.new("db_xref", "GeneID:944771"),
      Q.new("note", ""),
      Q.new("note", "second"),
      Q.new("db_xref", "UniProtKB/Swiss-Prot:P15876"),
    ])

    it "keeps repeated and empty qualifiers in file order" do
      feature.qualifiers.map(&.qualifier).to_a.should eq(%w[note pseudo db_xref note note db_xref])
      feature.qualifiers.map(&.value).to_a.should eq(["first", nil, "GeneID:944771", "", "second",
                                                      "UniProtKB/Swiss-Prot:P15876"])
    end

    it "gives the first value, or nil without one" do
      feature["note"]?.should eq("first")
      feature["note"].should eq("first")
      feature["pseudo"]?.should be_nil
      feature["gene"]?.should be_nil
    end

    it "raises KeyError from [] for a missing qualifier or one without a value" do
      expect_raises(KeyError, "Feature CDS has no value for qualifier /gene") { feature["gene"] }
      expect_raises(KeyError, /pseudo/) { feature["pseudo"] }
    end

    it "tells a flag qualifier from a missing one" do
      feature.has_qualifier?("pseudo").should be_true
      feature.has_qualifier?("gene").should be_false
      feature.qualifiers[1].flag?.should be_true
      feature.qualifiers[3].flag?.should be_false
    end

    it "lists every value of a name, keeping empty ones" do
      feature.values("note").should eq(["first", "", "second"])
      feature.values("pseudo").should be_empty
      feature.values("gene").should be_empty
    end

    it "yields the qualifiers of one name" do
      names = [] of String?
      feature.each("db_xref") { |qualifier| names << qualifier.value }
      names.should eq(["GeneID:944771", "UniProtKB/Swiss-Prot:P15876"])
    end

    it "groups values in first-appearance order, nil for flags" do
      hash = feature.to_h
      hash.keys.should eq(%w[note pseudo db_xref])
      hash["note"].should eq(["first", "", "second"])
      hash["pseudo"].should eq([nil])
    end

    it "converts /db_xref qualifiers to database links" do
      feature.db_xrefs.should eq([
        Bio::Sequence::DBLink.new("GeneID", "944771"),
        Bio::Sequence::DBLink.new("UniProtKB/Swiss-Prot", "P15876"),
      ])
      Bio::Feature.new("gene", "1..2").db_xrefs.should be_empty
    end

    it "raises for a malformed /db_xref" do
      expect_raises(ArgumentError, /without a value/) do
        Bio::Feature.new("gene", "1..2", [Q.new("db_xref")]).db_xrefs
      end
      expect_raises(ArgumentError, /database:identifier/) do
        Bio::Feature.new("gene", "1..2", [Q.new("db_xref", "944771")]).db_xrefs
      end
    end
  end

  describe Bio::Feature::Qualifier do
    it "quotes values as INSDC does unless told otherwise" do
      Q.new("gene", "mraY").quoted?.should be_true
      Q.new("note", "").quoted?.should be_true
      %w[codon_start transl_table number citation anticodon transl_except rpt_type
        rpt_unit_range direction mod_base compare estimated_length tag_peptide codon].each do |name|
        Q.new(name, "1").quoted?.should be_false
      end
      Q.new("note", "x", quoted: false).quoted?.should be_false
      Q.new("codon_start", "1", quoted: true).quoted?.should be_true
    end

    it "is never quoted without a value" do
      Q.new("pseudo").quoted?.should be_false
      Q.new("pseudo", quoted: true).quoted?.should be_false
    end

    it "writes INSDC text, doubling quotes in quoted values" do
      Q.new("gene", "mraY").to_s.should eq(%(/gene="mraY"))
      Q.new("note", "").to_s.should eq(%(/note=""))
      Q.new("note", %(a "b" c)).to_s.should eq(%(/note="a ""b"" c"))
      Q.new("codon_start", "1").to_s.should eq("/codon_start=1")
      Q.new("anticodon", "(pos:34..36,aa:Phe)").to_s.should eq("/anticodon=(pos:34..36,aa:Phe)")
      Q.new("citation", "[1]").to_s.should eq("/citation=[1]")
      Q.new("pseudo").to_s.should eq("/pseudo")
    end

    it "compares name, value, and quoting" do
      Q.new("note", "a").should eq(Q.new("note", "a"))
      Q.new("note", "a").should_not eq(Q.new("note", "a", quoted: false))
      Q.new("note", "").should_not eq(Q.new("note"))
      Q.new("note", "a").name.should eq("note")
    end
  end

  describe "locations" do
    it "parses fuzzy ends" do
      locations = Bio::Feature.new("gene", "complement(<1..>300)").locations
      location = locations.first
      location.span.to_range.should eq(0...300)
      location.strand.should eq(Bio::Strand::Reverse)
      location.start_fuzziness.should eq(Bio::Span::Fuzziness::Before)
      location.stop_fuzziness.should eq(Bio::Span::Fuzziness::After)
      locations.fuzzy?.should be_true
    end

    it "parses remote accessions" do
      locations = Bio::Feature.new("CDS", "join(J00194.1:100..202,1..245)").locations
      locations.remote?.should be_true
      locations.first.accession.should eq("J00194.1")
      locations[1].remote?.should be_false
    end

    it "keeps text the parser does not support, raising only when parsed" do
      feature = Bio::Feature.new("misc_feature", "one-of(1..2,3..4)")
      feature.position.should eq("one-of(1..2,3..4)")
      expect_raises(Bio::LocationError, /one-of/) { feature.locations }
    end

    it "is built from a location expression" do
      cds = Bio::Locations.parse("complement(join(<1..3,J00194.1:7..9))")
      feature = Bio::Feature.new("CDS", cds, [Q.new("gene", "x")])
      feature.position.should eq("complement(join(<1..3,J00194.1:7..9))")
      feature.locations.should eq(cds)
      feature.should eq(Bio::Feature.new("CDS", cds.to_s, [Q.new("gene", "x")]))
    end

    it "checks against a circular, sized molecule" do
      feature = Bio::Feature.new("gene", "9..2")
      expect_raises(Bio::LocationError) { feature.locations }
      feature.locations(topology: :circular, sequence_length: 10).to_s.should eq("join(9..10,1..2)")
    end
  end

  describe "copying" do
    it "keeps its own copy of the qualifier list" do
      qualifiers = [Q.new("gene", "a")]
      feature = Bio::Feature.new("gene", "1..3", qualifiers)
      qualifiers << Q.new("note", "b")
      feature.qualifiers.size.should eq(1)
      expect_raises(Exception, /read-only/) { feature.qualifiers[0] = Q.new("gene", "c") }
    end

    it "replaces fields in a copy" do
      feature = Bio::Feature.new("gene", "1..3", [Q.new("gene", "a")])
      copy = feature.copy_with(position: Bio::Locations.parse("complement(1..3)"))
      copy.position.should eq("complement(1..3)")
      copy.qualifiers.should eq(feature.qualifiers)
      feature.copy_with(feature: "CDS").feature.should eq("CDS")
      feature.copy_with(qualifiers: [] of Q).qualifiers.should be_empty
      feature.position.should eq("1..3")
    end

    it "appends a flag or a named value" do
      feature = Bio::Feature.new("gene", "1..3").with_qualifier("pseudo").with_qualifier("note", "x")
      feature.qualifiers.to_a.should eq([Q.new("pseudo"), Q.new("note", "x")])
    end

    it "compares by value and hashes equal features alike" do
      a = Bio::Feature.new("gene", "1..3", [Q.new("note", "a")])
      b = Bio::Feature.new("gene", "1..3", [Q.new("note", "a")])
      a.should eq(b)
      a.hash.should eq(b.hash)
      a.should_not eq(Bio::Feature.new("gene", "1..4", [Q.new("note", "a")]))
      a.should_not eq(Bio::Feature.new("gene", "1..3", [Q.new("note", "a"), Q.new("note", "a")]))
    end
  end
end

describe Bio::Sequence do
  describe "features" do
    record = Bio::Sequence.new("atgcccttt", entry_id: "r1", topology: :circular,
      quality_scores: [30] * 9, quality_score_type: :phred,
      features: [
        Bio::Feature.new("CDS", "complement(join(1..3,7..9))"),
        Bio::Feature.new("gene", "8..2"),
        Bio::Feature.new("gene", "1..10"),
        Bio::Feature.new("gene", "J00194.1:1..3"),
      ])

    it "parses a feature's location against the record" do
      record.locations_of(record.features[1]).to_s.should eq("join(8..9,1..2)")
      expect_raises(Bio::LocationError, /past/) { record.locations_of(record.features[2]) }
    end

    it "splices a feature's residues" do
      spliced = record.splice(record.features[0])
      spliced.seq.should eq("aaacat")
      spliced.entry_id.should eq("r1")
      spliced.features.should be_empty
      spliced.quality_scores.should be_nil
      record.splice(record.features[1]).seq.should eq("ttat")
    end

    it "raises for a remote feature" do
      expect_raises(ArgumentError, /remote record J00194.1/) { record.splice(record.features[3]) }
    end

    it "keeps features through copies and drops them when residues move" do
      record.copy_with(entry_id: "r2").features.should eq(record.features)
      record.upcase.features.should eq(record.features)
      record.reverse_complement.features.should be_empty
      record[0, 3].features.should be_empty
    end
  end
end
