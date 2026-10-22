require "../spec_helper"

# An original reference restating the shape of BioRuby's test_reference.rb
# setup. The expected strings are BioRuby 2.0.6's output for the same fields,
# except the PubMed URL (see "pubmed_url").
private def full_reference(**changes)
  fields = {authors: ["Otieno, W.K.", "Njeri, M."], title: "Seed coat colour maps to a single dominant locus.",
            journal: "Plant Genet. Rep.", volume: "47", issue: "2", pages: "211-219", year: 2019,
            pubmed: "31234567", medline: "20190001", abstract: "We crossed two lines. Colour segregated 3:1.",
            url: "https://example.org/a47", mesh: ["Seeds", "Genetic Linkage"],
            affiliations: ["Dept. of Botany", "Seed Unit"]}.merge(changes)
  Bio::Reference.new(**fields)
end

private def with_authors(*authors : String)
  full_reference(authors: authors.to_a)
end

# The value of BibTeX *field* in *entry*, and whether its braces balance.
private def bibtex_value(entry : String, field : String) : String
  line = entry.lines.find!(&.starts_with?("  #{field.ljust(12)} = {"))
  value = line[18..-3]
  depth = 0
  value.each_char do |char|
    depth += 1 if char == '{'
    depth -= 1 if char == '}'
    depth.should be >= 0
  end
  depth.should eq(0)
  value
end

describe Bio::Reference do
  describe "BioRuby test_reference.rb" do
    ref = full_reference

    it "holds the fields (test_authors through test_affiliations)" do
      ref.authors.to_a.should eq(["Otieno, W.K.", "Njeri, M."])
      ref.journal.should eq("Plant Genet. Rep.")
      ref.volume.should eq("47")
      ref.issue.should eq("2")
      ref.pages.should eq("211-219")
      ref.year.should eq(2019)
      ref.pubmed.should eq("31234567")
      ref.abstract.should eq("We crossed two lines. Colour segregated 3:1.")
      ref.url.should eq("https://example.org/a47")
      ref.mesh.to_a.should eq(["Seeds", "Genetic Linkage"])
      ref.affiliations.to_a.should eq(["Dept. of Botany", "Seed Unit"])
    end

    it "links to PubMed (test_pubmed_url)" do
      ref.pubmed_url.should eq("https://pubmed.ncbi.nlm.nih.gov/31234567/")
    end

    it "formats the general style by default (test_format_general)" do
      expected = %(Otieno, W.K., Njeri, M. (2019). "Seed coat colour maps to a single dominant locus." Plant Genet. Rep. 47:211-219.)
      ref.format.should eq(expected)
      ref.format(:general).should eq(expected)
      ref.general.should eq(expected)
    end

    it "formats EndNote (test_format_endnote)" do
      expected = "%0 Journal Article\n%A Otieno, W.K.\n%A Njeri, M.\n%D 2019\n" \
                 "%T Seed coat colour maps to a single dominant locus.\n%J Plant Genet. Rep.\n%V 47\n%N 2\n" \
                 "%P 211-219\n%M 31234567\n%U https://example.org/a47\n" \
                 "%X We crossed two lines. Colour segregated 3:1.\n%K Seeds\n%K Genetic Linkage\n" \
                 "%+ Dept. of Botany Seed Unit"
      ref.format(:endnote).should eq(expected)
      ref.endnote.should eq(expected)
    end

    it "formats EndNote with the PubMed URL when there is no URL (TestReference_noURL)" do
      no_url = full_reference(url: nil)
      no_url.url.should be_nil
      no_url.endnote.should contain("\n%M 31234567\n%U https://pubmed.ncbi.nlm.nih.gov/31234567/\n%X ")
    end

    it "formats a bibitem (test_format_bibitem)" do
      expected = "\\bibitem{PMID:31234567}\nOtieno, W.K., Njeri, M.\n" \
                 "Seed coat colour maps to a single dominant locus.,\n{\\em Plant Genet. Rep.}, 47(2):211--219, 2019."
      ref.format(:bibitem).should eq(expected)
      ref.bibitem.should eq(expected)
    end

    it "formats BibTeX (test_format_bibtex)" do
      expected = <<-BIBTEX
        @article{PMID:31234567,
          author       = {Otieno, W.K. and Njeri, M.},
          title        = {Seed coat colour maps to a single dominant locus.},
          journal      = {Plant Genet. Rep.},
          year         = {2019},
          volume       = {47},
          number       = {2},
          pages        = {211--219},
          url          = {https://example.org/a47},
        }

        BIBTEX
      ref.format(:bibtex).should eq(expected)
      ref.bibtex.should eq(expected)
    end

    it "formats BibTeX with an entry type, key, and fields (test_format_bibtex_with_arguments)" do
      expected = <<-BIBTEX
        @incollection{Otieno2019,
          author       = {Otieno, W.K. and Njeri, M.},
          title        = {Seed coat colour maps to a single dominant locus.},
          year         = {2019},
          volume       = {47},
          number       = {2},
          pages        = {211--219},
          booktitle    = {Plant Genet. Rep.},
          editor       = {Kamau, P.},
        }

        BIBTEX
      ref.bibtex("incollection", "Otieno2019", fields: {"booktitle" => "Plant Genet. Rep.", "editor" => "Kamau, P."},
        omit: {"journal", "url"}).should eq(expected)
    end

    it "formats the journal styles (test_format_nature through test_format_cell)" do
      ref.format(:nature).should eq("Otieno, W.K. & Njeri, M. Seed coat colour maps to a single dominant locus. " \
                                    "Plant Genet. Rep. 47, 211-219 (2019).")
      ref.nature(short: true).should eq("Otieno, W.K. & Njeri, M. Plant Genet. Rep. 47, 211-219 (2019).")
      ref.format(:science).should eq("W.K. Otieno, M. Njeri, Plant Genet. Rep. 47 211 (2019).")
      genome_biol = "Otieno WK, Njeri M: Seed coat colour maps to a single dominant locus. Plant Genet Rep 2019, 47:211-219."
      ref.format(:genome_biol).should eq(genome_biol)
      ref.format(:current).should eq(genome_biol)
      ref.format(:genome_res).should eq("Otieno, W.K. and Njeri, M. 2019.\n" \
                                        "  Seed coat colour maps to a single dominant locus. Plant Genet. Rep. 47: 211-219.")
      ref.format(:nar).should eq("Otieno, W.K. and Njeri, M. (2019) Seed coat colour maps to a single dominant locus. " \
                                 "Plant Genet. Rep., 47, 211-219.")
      ref.format(:trends).should eq("Otieno, W.K. and Njeri, M. (2019) Seed coat colour maps to a single dominant locus. " \
                                    "Plant Genet. Rep. 47, 211-219")
      ref.format(:cell).should eq("Otieno, W.K. and Njeri, M. (2019). Seed coat colour maps to a single dominant locus. " \
                                  "Plant Genet. Rep. 47, 211-219.")
    end

    it "gives each style's method from #format" do
      Bio::Reference::Style.each do |style|
        expected = {% begin %}
          case style
          {% for name in Bio::Reference::Style.constants %}
            when .{{ name.underscore }}? then ref.{{ name.underscore }}
          {% end %}
          end
        {% end %}
        ref.format(style).should eq(expected)
      end
    end
  end

  describe "author lists" do
    it "shortens long lists as BioRuby does in nature, science, and trends" do
      five = with_authors("Otieno, W.K.", "Njeri, M.", "Wafula, J.", "Chebet, A.L.", "Mutua, S.")
      five.nature(short: true).should eq("Otieno, W.K. et al. Plant Genet. Rep. 47, 211-219 (2019).")
      five.science.should eq("W.K. Otieno et al., Plant Genet. Rep. 47 211 (2019).")
      five.trends.should start_with("Otieno, W.K. et al. (2019) ")
      five.nar.should start_with("Otieno, W.K., Njeri, M., Wafula, J., Chebet, A.L. and Mutua, S. (2019) ")

      four = with_authors("Otieno, W.K.", "Njeri, M.", "Wafula, J.", "Chebet, A.L.")
      four.nature(short: true).should eq("Otieno, W.K., Njeri, M., Wafula, J. & Chebet, A.L. Plant Genet. Rep. 47, 211-219 (2019).")
      four.science.should eq("W.K. Otieno, M. Njeri, J. Wafula, A.L. Chebet, Plant Genet. Rep. 47 211 (2019).")

      three = with_authors("Otieno, W.K.", "Njeri, M.", "Wafula, J.")
      three.trends.should start_with("Otieno, W.K. et al. (2019) ")
      three.nature(short: true).should eq("Otieno, W.K., Njeri, M. & Wafula, J. Plant Genet. Rep. 47, 211-219 (2019).")

      one = with_authors("Otieno, W.K.")
      one.nature(short: true).should eq("Otieno, W.K. Plant Genet. Rep. 47, 211-219 (2019).")
      one.science.should eq("W.K. Otieno, Plant Genet. Rep. 47 211 (2019).")
      one.trends.should start_with("Otieno, W.K. (2019) ")
      one.nar.should start_with("Otieno, W.K. (2019) ")
    end

    it "leaves blank authors out and writes names without a comma as they are" do
      ref = with_authors(" ", "Seed Genomics Consortium", "", "Otieno,W.K.")
      ref.nar.should start_with("Seed Genomics Consortium and Otieno,W.K. (2019) ")
      ref.science.should start_with("Seed Genomics Consortium, W.K. Otieno, ")
      ref.endnote.lines.select(&.starts_with?("%A")).should eq(["%A Seed Genomics Consortium", "%A Otieno,W.K."])
    end
  end

  describe "a reference without fields" do
    empty = Bio::Reference.new

    it "writes empty fields as BioRuby writes its empty-string defaults" do
      empty.general.should eq(%( (). ""  :.))
      empty.nar.should eq(" ()  , , .")
      empty.science.should eq(",    ().")
      empty.genome_res.should eq(" .\n    : .")
      empty.trends.should eq(" ()   , ")
    end

    it "writes only the tags and fields it has" do
      empty.endnote.should eq("%0 Journal Article")
      empty.pubmed_url.should be_nil
      empty.bibtex.should eq("@article{PMID:,\n}\n")
      empty.bibitem.should eq("\\bibitem{PMID:}\n\n,\n{\\em }, ():, .")
    end
  end

  describe "escaping" do
    it "writes every field on one line" do
      ref = full_reference(title: "Seed coat\ncolour\r\n\tmaps\u{0}\u{2028}here ", journal: " Plant\nGenet. ",
        authors: ["Otieno,\nW.K."], abstract: "Line one.\n%T Injected title", mesh: ["Seeds\n%K x"])
      ref.endnote.lines.should eq([
        "%0 Journal Article", "%A Otieno, W.K.", "%D 2019", "%T Seed coat colour maps here", "%J Plant Genet.",
        "%V 47", "%N 2", "%P 211-219", "%M 31234567", "%U https://example.org/a47",
        "%X Line one. %T Injected title", "%K Seeds %K x", "%+ Dept. of Botany Seed Unit",
      ])
      ref.nar.should eq("Otieno, W.K. (2019) Seed coat colour maps here Plant Genet., 47, 211-219.")
      ref.genome_res.lines.size.should eq(2)
    end

    it "escapes LaTeX in BibTeX values with balanced braces" do
      ref = full_reference(title: %q(50% of {GC} & $x_1^2$ #3 ~ \emph), journal: "J. {Seeds")
      entry = ref.bibtex
      bibtex_value(entry, "title").should eq(
        %q(50\% of \textbraceleft{}GC\textbraceright{} \& \$x\_1\textasciicircum{}2\$ \#3 \textasciitilde{} \textbackslash{}emph))
      bibtex_value(entry, "journal").should eq(%q(J. \textbraceleft{}Seeds))
    end

    it "escapes LaTeX in a bibitem" do
      ref = full_reference(title: "A_b & {c}", journal: "J%")
      ref.bibitem.lines[2..].should eq([%q(A\_b \& \textbraceleft{}c\textbraceright{},), %q({\em J\%}, 47(2):211--219, 2019.)])
    end

    it "keeps an author whose name has the word 'and' whole in BibTeX" do
      ref = with_authors("Otieno, W.K.", "Seeds and Soils Consortium", "Anderson, B.", "AND Group")
      bibtex_value(ref.bibtex, "author").should eq("Otieno, W.K. and {Seeds and Soils Consortium} and Anderson, B. and {AND Group}")
    end

    it "writes the URL and DOI verbatim, percent-encoding what would break the entry" do
      ref = full_reference(url: " https://example.org/a b?q={x}\\y_%7E#z ", doi: "10.1002/(SICI)1097-4636(199802)39:2<190::AID-JBM4>3.0.CO;2-K")
      entry = ref.bibtex
      bibtex_value(entry, "url").should eq("https://example.org/a%20b?q=%7Bx%7D%5Cy_%7E#z")
      bibtex_value(entry, "doi").should eq("10.1002/(SICI)1097-4636(199802)39:2<190::AID-JBM4>3.0.CO;2-K")
      entry.lines[-3..].map(&.split(" = ")[0]).should eq(["  url         ", "  doi         ", "}"])
      full_reference(doi: "10.1/x").endnote.should contain("\n%M 31234567\n%R 10.1/x\n%U https://example.org/a47\n")
    end

    it "escapes added fields and treats an added url or doi as verbatim" do
      entry = full_reference.bibtex(fields: {"Note" => "50% {done}", "URL" => "https://x.org/{a}"})
      bibtex_value(entry, "note").should eq(%q(50\% \textbraceleft{}done\textbraceright{}))
      bibtex_value(entry, "url").should eq("https://x.org/%7Ba%7D")
    end

    it "rejects keys, entry types, and field names BibTeX cannot read" do
      ref = full_reference
      ["", "a b", "a,b", "a{b", "a}b", "a%b", "a#b", "a\\b", "a~b", "a\nb", "a=b", "a\"b", "a'b", "a(b"].each do |key|
        expect_raises(ArgumentError, /Invalid citation key/) { ref.bibtex(key: key) }
        expect_raises(ArgumentError, /Invalid citation key/) { ref.bibitem(key) }
      end
      ["", "in proceedings", "1article", "art{icle"].each do |type|
        expect_raises(ArgumentError, /Invalid BibTeX entry type/) { ref.bibtex(type) }
      end
      expect_raises(ArgumentError, /Invalid BibTeX field name "bad name"/) { ref.bibtex(fields: {"bad name" => "x"}) }
      expect_raises(ArgumentError, /Invalid citation key "PMID:1 2"/) { full_reference(pubmed: "1 2").bibtex }
      ref.bibtex("misc", "Otieno-2019:a_b.c").should start_with("@misc{Otieno-2019:a_b.c,\n")
    end
  end

  describe "#bibtex fields" do
    it "replaces standard fields, lowers names, and lets omit win" do
      entry = full_reference.bibtex(fields: {"Title" => "Other.", "MONTH" => "jun"}, omit: {"Pages", "month", "abstract"})
      bibtex_value(entry, "title").should eq("Other.")
      entry.should_not contain("pages")
      entry.should_not contain("month")
    end

    it "sorts added fields after the standard ones" do
      entry = full_reference.bibtex(fields: {"publisher" => "P", "editor" => "E", "address" => "A", "doi" => "10.1/x"})
      entry.lines[1...-1].map(&.split(" = ")[0].strip).should eq(
        ["author", "title", "journal", "year", "volume", "number", "pages", "url", "doi", "address", "editor", "publisher"])
    end

    it "writes a field name longer than the column without padding" do
      full_reference.bibtex(fields: {"internationalseries" => "S"}).should contain("\n  internationalseries = {S},\n")
    end
  end

  describe "page ranges" do
    it "joins a range by -- in BibTeX and bibitem, and keeps the text elsewhere" do
      {"211-219" => "211--219", "211--219" => "211--219", "211 – 219" => "211--219", "e1002" => "e1002",
       "S1-S9" => "S1--S9"}.each do |pages, range|
        ref = full_reference(pages: pages)
        bibtex_value(ref.bibtex, "pages").should eq(range)
        ref.bibitem.should contain("47(2):#{range}, 2019.")
      end
      full_reference(pages: "211 – 219").nar.should end_with(", 211 – 219.")
      full_reference(pages: "e1002").science.should contain(" 47 e1002 (2019).")
    end
  end

  describe "#pubmed_url" do
    it "percent-encodes the ID and ignores a blank one" do
      Bio::Reference.new(pubmed: " 31234567 ").pubmed_url.should eq("https://pubmed.ncbi.nlm.nih.gov/31234567/")
      Bio::Reference.new(pubmed: "1/2").pubmed_url.should eq("https://pubmed.ncbi.nlm.nih.gov/1%2F2/")
      Bio::Reference.new(pubmed: " ").pubmed_url.should be_nil
      full_reference(url: " ").bibtex.should contain("{https://pubmed.ncbi.nlm.nih.gov/31234567/}")
    end
  end
end
