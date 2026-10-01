require "../spec_helper"

describe Bio::Sequence::DBLink do
  describe "BioRuby test_dblink.rb" do
    xref = Bio::Sequence::DBLink.new("EMBL", "Z14088", ["CAA78466.1", "-", "mRNA"])

    it "holds database, id, and secondary ids" do
      xref.database.should eq("EMBL")
      xref.id.should eq("Z14088")
      xref.secondary_ids.to_a.should eq(["CAA78466.1", "-", "mRNA"])
    end
  end

  it "defaults to no secondary ids and compares by value" do
    link = Bio::Sequence::DBLink.new("PDB", "1ABC")
    link.secondary_ids.should be_empty
    link.should eq(Bio::Sequence::DBLink.new("PDB", "1ABC", [] of String))
    link.should_not eq(Bio::Sequence::DBLink.new("PDB", "1ABD"))
  end

  it "keeps its own copy of secondary ids" do
    ids = ["a"]
    link = Bio::Sequence::DBLink.new("X", "1", ids)
    ids << "b"
    link.secondary_ids.to_a.should eq(["a"])
    expect_raises(Exception, /read-only/) { link.secondary_ids[0] = "c" }
  end
end

describe Bio::Feature do
  it "keeps repeated and empty qualifiers in order" do
    feature = Bio::Feature.new("CDS", "join(12..78,134..202)", [
      Bio::Feature::Qualifier.new("note", "first"),
      Bio::Feature::Qualifier.new("pseudo"),
      Bio::Feature::Qualifier.new("note", "second"),
    ])

    feature.feature.should eq("CDS")
    feature.position.should eq("join(12..78,134..202)")
    feature.qualifiers.to_a.map(&.value).should eq(["first", nil, "second"])
    feature["note"]?.should eq("first")
    feature["pseudo"]?.should be_nil
    feature["gene"]?.should be_nil
  end

  it "compares by value" do
    Bio::Feature.new("gene", "1..3").should eq(Bio::Feature.new("gene", "1..3"))
    Bio::Feature.new("gene", "1..3").should_not eq(Bio::Feature.new("gene", "1..4"))
  end
end

describe Bio::Reference do
  it "defaults every field to nil or an empty list" do
    ref = Bio::Reference.new
    ref.authors.should be_empty
    ref.title.should be_nil
    ref.year.should be_nil
    ref.mesh.should be_empty
    ref.comments.should be_empty
  end

  it "holds bibliographic fields and compares by value" do
    ref = Bio::Reference.new(authors: ["Hoge, J.P.", "Fuga, F.B."], title: "Title of the study.",
      journal: "Theor. J. Hoge", volume: "12", issue: "3", pages: "123-145", year: 2001,
      pubmed: "12345678", doi: "10.0000/hoge", embl_gb_record_number: 1,
      sequence_position: "1-1500", comments: ["Erratum"])

    ref.authors.to_a.should eq(["Hoge, J.P.", "Fuga, F.B."])
    ref.pages.should eq("123-145")
    ref.embl_gb_record_number.should eq(1)
    ref.should eq(Bio::Reference.new(authors: ["Hoge, J.P.", "Fuga, F.B."],
      title: "Title of the study.", journal: "Theor. J. Hoge", volume: "12", issue: "3",
      pages: "123-145", year: 2001, pubmed: "12345678", doi: "10.0000/hoge",
      embl_gb_record_number: 1, sequence_position: "1-1500", comments: ["Erratum"]))
    ref.should_not eq(Bio::Reference.new(title: "Title of the study."))
  end
end
