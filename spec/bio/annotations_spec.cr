require "../spec_helper"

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
