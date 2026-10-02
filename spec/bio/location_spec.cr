require "../spec_helper"

private def parse(text : String, **options) : Bio::Locations
  Bio::Locations.parse(text, **options)
end

private def ranges(text : String, **options) : Array(Range(Int64, Int64))
  parse(text, **options).spans.map(&.to_range)
end

private def location_error(text : String, **options) : Bio::LocationError
  expect_raises(Bio::LocationError) { Bio::Locations.parse(text, **options) }
end

describe Bio::Locations do
  describe "one-based, closed positions to zero-based, half-open spans" do
    it "shifts the first position of a range and keeps the last" do
      ranges("1..1").should eq([0_i64...1_i64])
      ranges("1..10").should eq([0_i64...10_i64])
      ranges("123..456").should eq([122_i64...456_i64])
      parse("123..456").first.span.to_one_based.should eq({123, 456})
    end

    it "reads a single base as a one-residue span" do
      location = parse("467").first

      location.kind.should eq(Bio::Location::Kind::Base)
      location.to_range.should eq(466_i64...467_i64)
      ranges("1").should eq([0_i64...1_i64])
    end

    it "reads a site between two bases as the empty span between them" do
      site = parse("123^124").first

      site.kind.should eq(Bio::Location::Kind::Site)
      site.site?.should be_true
      site.empty?.should be_true
      site.to_range.should eq(123_i64...123_i64)
      ranges("1^2").should eq([1_i64...1_i64])
      parse("123^124").length.should eq(0)
    end

    it "keeps Int64 positions beyond Int32::MAX" do
      ranges("2147483648..2147483657").should eq([2_147_483_647_i64...2_147_483_657_i64])
    end

    it "writes the same one-based text back" do
      %w[1..1 1 1^2 123..456 467 2147483648..2147483657].each do |text|
        parse(text).to_s.should eq(text)
      end
    end
  end

  describe "fuzzy ends" do
    it "maps < and > to span fuzziness on the bound written" do
      span = parse("<1..>318").first.span

      span.to_range.should eq(0_i64...318_i64)
      span.start_fuzziness.should eq(Bio::Span::Fuzziness::Before)
      span.stop_fuzziness.should eq(Bio::Span::Fuzziness::After)
    end

    it "accepts either symbol on either end of a range" do
      span = parse(">5..<10").first.span

      span.start_fuzziness.should eq(Bio::Span::Fuzziness::After)
      span.stop_fuzziness.should eq(Bio::Span::Fuzziness::Before)
      parse(">5..<10").to_s.should eq(">5..<10")
    end

    it "puts < on the start and > on the end of a single base" do
      before = parse("<1").first.span
      after = parse(">7").first.span

      before.start_fuzziness.should eq(Bio::Span::Fuzziness::Before)
      before.stop_fuzziness.should eq(Bio::Span::Fuzziness::Exact)
      after.start_fuzziness.should eq(Bio::Span::Fuzziness::Exact)
      after.stop_fuzziness.should eq(Bio::Span::Fuzziness::After)
      parse("<1").to_s.should eq("<1")
      parse(">7").to_s.should eq(">7")
    end

    it "reports fuzziness of the whole expression" do
      parse("join(1..2,3..>4)").fuzzy?.should be_true
      parse("join(1..2,3..4)").fuzzy?.should be_false
    end

    it "rejects a fuzzy site" do
      location_error("<5^6").message.to_s.should contain("A site cannot have a fuzzy end")
      location_error("5^>6").column.should eq(3)
    end
  end

  describe "remote accessions" do
    it "puts the accession on the span" do
      location = parse("J00194.1:100..202").first

      location.accession.should eq("J00194.1")
      location.remote?.should be_true
      location.to_range.should eq(99_i64...202_i64)
      parse("J00194.1:100..202").to_s.should eq("J00194.1:100..202")
    end

    it "accepts an accession without a version, and remote bases and sites" do
      parse("AB000001:5").first.accession.should eq("AB000001")
      parse("X1.2:5^6").first.kind.should eq(Bio::Location::Kind::Site)
      parse("NC_000913.3:<1..>5").to_s.should eq("NC_000913.3:<1..>5")
    end

    it "keeps complement outside the accession" do
      locations = parse("complement(AP000007.1:252907..253505)")

      locations.first.strand.should eq(Bio::Strand::Reverse)
      locations.first.accession.should eq("AP000007.1")
      locations.to_s.should eq("complement(AP000007.1:252907..253505)")
    end

    it "excludes remote leaves from bounds and includes them in length" do
      locations = parse("join(AF1.1:1..100,5..10)")

      locations.remote?.should be_true
      locations.bounds.should eq(Bio::Span.new(4, 10))
      locations.length.should eq(106)
      parse("AF1.1:1..100").bounds.should be_nil
    end

    it "rejects malformed accessions" do
      location_error("AB..1:1..2").message.to_s.should contain("Invalid accession 'AB..1'")
      location_error("AB.x:1..2").column.should eq(1)
      location_error("1AB:1..2").message.to_s.should contain("Unexpected 'AB'")
      location_error("AB1:").message.to_s.should contain("Expected a position, found end of text")
    end
  end

  describe "strand and nesting" do
    it "complements a single location through its span strand" do
      locations = parse("complement(53^54)")

      locations.operator.should be_nil
      locations.complement?.should be_false
      locations.first.strand.should eq(Bio::Strand::Reverse)
      locations.strand.should eq(Bio::Strand::Reverse)
      locations.to_s.should eq("complement(53^54)")
    end

    it "yields complement(join(a,b)) as complement(b), complement(a)" do
      locations = parse("complement(join(1..3,7..9))")

      locations.join?.should be_true
      locations.complement?.should be_true
      locations.elements.map(&.to_s).to_a.should eq(["1..3", "7..9"])
      locations.map(&.to_s).should eq(["complement(7..9)", "complement(1..3)"])
      locations.spans.should eq([
        Bio::Span.new(6, 9, strand: Bio::Strand::Reverse),
        Bio::Span.new(0, 3, strand: Bio::Strand::Reverse),
      ])
    end

    it "applies nested complements by parity" do
      locations = parse("complement(join(1..2,complement(join(4..5,7..8))))")

      locations.map(&.to_s).should eq(["4..5", "7..8", "complement(1..2)"])
      locations.strand.should be_nil
      locations.to_s.should eq("complement(join(1..2,complement(join(4..5,7..8))))")
    end

    it "cancels a double complement" do
      parse("complement(complement(1..2))").to_s.should eq("1..2")
      parse("complement(complement(join(1..2,4..5)))").to_s.should eq("join(1..2,4..5)")
      parse("complement(complement(1..2))").strand.should eq(Bio::Strand::Forward)
    end

    it "nests join and order to any depth" do
      text = "order(join(S72388.1:757..911,S72388.1:609..1542),1..>139)"
      locations = parse(text)

      locations.order?.should be_true
      locations.elements.first.should be_a(Bio::Locations)
      locations.size.should eq(3)
      locations.to_s.should eq(text)
      parse("join(join(join(1..2)))").to_s.should eq("join(join(join(1..2)))")
    end

    it "indexes leaves in biological order" do
      locations = parse("complement(join(1..3,7..9))")

      locations[0].to_range.should eq(6_i64...9_i64)
      locations[-1].to_range.should eq(0_i64...3_i64)
      expect_raises(IndexError) { locations[2] }
    end

    it "gives bounds on the shared strand, or Unknown when strands differ" do
      parse("complement(join(1..3,7..9))").bounds.should eq(Bio::Span.new(0, 9, strand: Bio::Strand::Reverse))
      parse("order(1..3,complement(7..9))").bounds.should eq(Bio::Span.new(0, 9, strand: Bio::Strand::Unknown))
    end

    it "splices residues in biological order" do
      na = Bio::Sequence::NA.new("atgcccttt")

      na.splice(parse("complement(join(1..3,7..9))")).seq.should eq("aaacat")
      na.splice(parse("join(7..9,1..3)")).seq.should eq("tttatg")
    end

    it "round-trips through to_s and equality" do
      ["join(1..2,complement(order(3..4,X1.1:<5..6)),7^8)",
       "complement(order(13965..14892,18919..19224))",
       "replace(complement(36..37),\"ttc\")"].each do |text|
        locations = parse(text)
        parse(locations.to_s).should eq(locations)
        parse(locations.to_s).hash.should eq(locations.hash)
      end
      parse("join(1..2,3..4)").should_not eq(parse("order(1..2,3..4)"))
      parse("join(1..2,3..4)").should_not eq(parse("complement(join(1..2,3..4))"))
    end

    it "ignores whitespace and line breaks between tokens" do
      parse(" join(1..2,\n                     3..4) ").to_s.should eq("join(1..2,3..4)")
    end

    it "builds expressions directly" do
      exon1 = Bio::Location.new(Bio::Span.from_one_based(1, 3))
      exon2 = Bio::Location.new(Bio::Span.from_one_based(7, 9, accession: "X1.1"))
      Bio::Locations.new(:join, [exon1, exon2], complement: true).to_s
        .should eq("complement(join(1..3,X1.1:7..9))")
      Bio::Locations.new(exon1).to_s.should eq("1..3")
      expect_raises(ArgumentError, /at least one element/) do
        Bio::Locations.new(:order, [] of Bio::Locations::Element)
      end
    end

    it "keeps elements read-only" do
      expect_raises(Exception) { parse("join(1..2,3..4)").elements[0] = parse("5..6") }
    end
  end

  describe "replace" do
    it "holds the replacement sequence on its location" do
      parse("replace(4792^4793,\"a\")").first.replacement.should eq("a")
      parse("replace(1..468,\"\")").first.replacement.should eq("")
      parse("5..6").first.replacement.should be_nil
    end

    it "rejects a compound location, non-letters, and a nested replace" do
      location_error("replace(join(1..2,4..5),\"a\")").message.to_s.should contain("single position or range")
      location_error("replace(1..1554,\"L01572\")").message.to_s.should contain("only letters")
      location_error("replace(replace(1..2,\"a\"),\"c\")").message.to_s.should contain("Nested replace")
      location_error("replace(1..2)").message.to_s.should contain("Expected ',' after the location in replace(...)")
      location_error("replace(1..2,3)").message.to_s.should contain("Expected a quoted sequence")
    end
  end

  describe "circular topology" do
    it "reads an origin-crossing join as two spans in feature order" do
      ranges("join(9..10,1..2)").should eq([8_i64...10_i64, 0_i64...2_i64])
      Bio::Sequence::NA.new("acgtacgtca").splice(parse("join(9..10,1..2)")).seq.should eq("caac")
    end

    it "splits a range that crosses the origin" do
      locations = parse("9..2", topology: Bio::Topology::Circular, sequence_length: 10)

      locations.to_s.should eq("join(9..10,1..2)")
      locations.spans.map(&.to_range).should eq([8_i64...10_i64, 0_i64...2_i64])
      parse("<9..>2", topology: Bio::Topology::Circular, sequence_length: 10).to_s.should eq("join(<9..10,1..>2)")
      parse("10..1", topology: Bio::Topology::Circular, sequence_length: 10).to_s.should eq("join(10..10,1..1)")
    end

    it "inlines a split range into its join and keeps it whole elsewhere" do
      parse("join(9..2,4..5)", topology: Bio::Topology::Circular, sequence_length: 10).to_s
        .should eq("join(9..10,1..2,4..5)")
      parse("order(9..2,4..5)", topology: Bio::Topology::Circular, sequence_length: 10).to_s
        .should eq("order(join(9..10,1..2),4..5)")
      parse("complement(9..2)", topology: Bio::Topology::Circular, sequence_length: 10).map(&.to_s)
        .should eq(["complement(1..2)", "complement(9..10)"])
    end

    it "rejects origin-crossing ranges without a circular molecule and its length" do
      location_error("9..2").message.to_s.should contain("ends before it starts")
      location_error("9..2", topology: Bio::Topology::Circular).message.to_s.should contain("pass sequence_length")
      location_error("X1.1:9..2", topology: Bio::Topology::Circular, sequence_length: 10).message.to_s
        .should contain("remote record")
      location_error("replace(9..2,\"a\")", topology: Bio::Topology::Circular, sequence_length: 10).message.to_s
        .should contain("single position or range")
    end

    it "reads the origin site n^1 as the empty span after the last residue" do
      site = parse("10^1", topology: Bio::Topology::Circular, sequence_length: 10).first

      site.kind.should eq(Bio::Location::Kind::OriginSite)
      site.to_range.should eq(10_i64...10_i64)
      parse("10^1", topology: Bio::Topology::Circular).to_s.should eq("10^1")
      parse("complement(10^1)", topology: Bio::Topology::Circular).to_s.should eq("complement(10^1)")
    end

    it "rejects an origin site that is linear, remote, or not at the last residue" do
      location_error("10^1").message.to_s.should contain("only a circular molecule has")
      location_error("9^1", topology: Bio::Topology::Circular, sequence_length: 10).message.to_s
        .should contain("must start at the last residue (10)")
      location_error("X1.1:10^1", topology: Bio::Topology::Circular).message.to_s.should contain("adjacent residues")
    end

    it "checks local positions against the sequence length" do
      parse("1..10", sequence_length: 10).to_s.should eq("1..10")
      parse("X1.1:1..50", sequence_length: 10).to_s.should eq("X1.1:1..50")
      error = location_error("join(1..5,8..11)", sequence_length: 10)
      error.message.to_s.should contain("Position 11 is past the end of the sequence (10)")
      error.column.should eq(14)
      location_error("11", sequence_length: 10).column.should eq(1)
      location_error("10^11", sequence_length: 10).column.should eq(4)
    end
  end

  describe "malformed input" do
    it "reports the column and the text" do
      error = location_error("join(1..2 3..4)")

      error.location.should eq("join(1..2 3..4)")
      error.column.should eq(11)
      error.format.should eq("INSDC location")
      error.message.to_s.should eq(
        "Expected ',' or ')' after a location, found number 3 at column 11 of \"join(1..2 3..4)\" (format INSDC location)")
    end

    it "names what was expected at the end of the text" do
      location_error("join(1..2").message.to_s.should eq(
        "Expected ',' or ')' after a location at column 10 of \"join(1..2\" (format INSDC location)")
      location_error("1..").message.to_s.should contain("Expected a position, found end of text at column 4")
      location_error("complement(1..2").message.to_s.should contain("Expected ')' after complement(...)")
    end

    it "rejects empty and blank text" do
      location_error("").message.to_s.should contain("Empty location at column 1")
      location_error("   ").message.to_s.should contain("Empty location")
      location_error("join()").column.should eq(6)
    end

    it "rejects position 0, reversed ranges, and positions that overflow" do
      location_error("0..3").message.to_s.should contain("Positions start at 1, found 0")
      location_error("1..0").column.should eq(4)
      location_error("5..4").column.should eq(1)
      location_error("1..99999999999999999999").message.to_s.should contain("is too large")
    end

    it "rejects sites that are not between adjacent residues" do
      location_error("1^3").message.to_s.should contain("must be between adjacent residues (1^2)")
      location_error("2^1").message.to_s.should contain("only a circular molecule has")
      location_error("5^5").column.should eq(2)
    end

    it "rejects unsupported operators and within-positions" do
      location_error("one-of(898,900)..983").message.to_s.should contain("Unsupported location operator 'one-of'")
      location_error("gap(100)").message.to_s.should contain("'gap'")
      location_error("bond(1,2)").message.to_s.should contain("'bond'")
      location_error("group(598..606,611..619)").message.to_s.should contain("'group'")
      location_error("157..(800.806)").message.to_s.should contain("Within-positions like (102.110)")
      location_error("102.110").message.to_s.should contain("Within-positions like 102.110")
    end

    it "rejects stray tokens and characters" do
      location_error("1..2)").message.to_s.should contain("Unexpected ')' after the location at column 5")
      location_error("1..2,3..4").message.to_s.should contain("Unexpected ','")
      location_error("join(1..2;3..4)").message.to_s.should contain("Unexpected character ';' at column 10")
      location_error("1..\"ac").message.to_s.should contain("Unterminated quoted sequence")
      location_error("join").message.to_s.should contain("Expected a position, found 'join'")
      location_error("join 1..2").message.to_s.should contain("Expected a position, found 'join'")
    end

    it "counts columns in characters, not bytes" do
      location_error("join(1..2,é)").column.should eq(11)
    end

    it "quotes an excerpt of a long location" do
      text = "join(#{(1..40).map { |i| "#{i * 10}..#{i * 10 + 5}" }.join(',')},x)"
      error = location_error(text)

      error.column.should eq(text.index!(",x") + 2)
      error.location.should eq(text)
      error.message.to_s.should match(/at column \d+ of \.\.\."[^"]{60}"\)? \(format/)
    end

    it "limits nesting depth instead of exhausting the stack" do
      deep = "#{"join(" * 300}1..2#{")" * 300}"
      location_error(deep).message.to_s.should contain("nested too deeply (more than 256 levels)")
      ok = "#{"join(" * 200}1..2#{")" * 200}"
      parse(ok).to_s.should eq(ok)
    end
  end

  # Restates the inputs and expected values of BioRuby's
  # test/unit/bio/test_location.rb at the commit pinned in LICENSES/provenance.md.
  # BioRuby keeps one-based positions; bio-crystal converts them at this boundary.
  describe "BioRuby test_location.rb" do
    it "test_should_not_modify_argument: parses frozen text with surrounding spaces" do
      text = " 123..456 "
      parse(text).to_s.should eq("123..456")
      text.should eq(" 123..456 ")
    end

    it "test_normal: 123..456 is forward strand" do
      locations = parse("123..456")

      locations.bounds.try(&.to_one_based).should eq({123, 456})
      locations[0].strand.should eq(Bio::Strand::Forward)
    end

    it "test_hat: 754^755 is a forward site" do
      locations = parse("754^755")

      locations[0].site?.should be_true
      locations[0].to_range.should eq(754_i64...754_i64)
      locations[0].strand.should eq(Bio::Strand::Forward)
    end

    it "test_complement: complement(53^54) is a reverse site" do
      locations = parse("complement(53^54)")

      locations[0].site?.should be_true
      locations[0].to_range.should eq(53_i64...53_i64)
      locations[0].strand.should eq(Bio::Strand::Reverse)
    end

    it "test_replace_single_base" do
      parse("replace(4792^4793,\"a\")")[0].replacement.should eq("a")
    end

    # TestLocationsRoundTrip::TestData strings with their GenBank entry names.
    round_trip = {
      "AB015179"   => "754^755",
      "AB037374S2" => "join(AB037374.1:1..177,1..807)",
      "ASNOS11"    => "join(AF130124.1:<2563..2964,AF130125.1:21..157,AF130126.1:12..174," \
                   "AF130127.1:21..112,AF130128.1:21..162,AF130128.1:281..595,AF130128.1:661..842," \
                   "AF130128.1:916..1030,AF130129.1:21..115,AF130130.1:21..165,AF130131.1:21..125," \
                   "AF130132.1:21..428,AF130132.1:492..746,AF130133.1:21..168,AF130133.1:232..401," \
                   "AF130133.1:475..906,AF130133.1:970..1107,AF130133.1:1176..1367,21..>128)",
      "AF006691"  => "order(912..1918,20410..21416)",
      "AF024666"  => "complement(order(13965..14892,18919..19224))",
      "AF264948"  => "order(27066..27076,27089..27099,27283..27314,27330..27352)",
      "ECOCURLI2" => "order(complement(1009..>1260),complement(AF081827.1:<1..177))",
      "HEYRRE07"  => "order(complement(1..38),complement(M82666.1:1..140),complement(M82665.1:1..176)," \
                    "complement(M82664.1:1..215),complement(M82663.1:1..185),complement(M82662.1:1..49)," \
                    "complement(M82661.1:1..133))",
      "COL11A1G34" => "order(AF101079.1:558..1307,AF101080.1:1..749,AF101081.1:1..898,AF101082.1:1..486," \
                      "AF101083.1:1..942,AF101084.1:1..1734,AF101085.1:1..2385,AF101086.1:1..1813," \
                      "AF101087.1:1..2287,AF101088.1:1..1073,AF101089.1:1..989,AF101090.1:1..5017," \
                      "AF101091.1:1..3401,AF101092.1:1..1225,AF101093.1:1..1072,AF101094.1:1..989," \
                      "AF101095.1:1..1669,AF101096.1:1..918,AF101097.1:1..1114,AF101098.1:1..1074," \
                      "AF101099.1:1..1709,AF101100.1:1..986,AF101101.1:1..1934,AF101102.1:1..1699," \
                      "AF101103.1:1..940,AF101104.1:1..2330,AF101105.1:1..4467,AF101106.1:1..1876," \
                      "AF101107.1:1..2465,AF101108.1:1..1150,AF101109.1:1..1170,AF101110.1:1..1158," \
                      "AF101111.1:1..1193,1..611)",
      "AARPOB2"    => "order(AF194507.1:<1..510,1..>871)",
      "AF178221S4" => "join(AF178221.1:<1..60,AF178222.1:1..63,AF178223.1:1..42,1..>90)",
      "SL16SRRN1"  => "order(<1..>267,X67092.1:<1..>249,X67093.1:<1..>233)",
      "A5U48871"   => "<1..>318",
      "AA23SRRNP"  => "<1..388",
      "AA23SRRNP2" => "503..>1010",
      "AAM5961"    => "complement(<1..229)",
      "AAM59612"   => "complement(5231..>5598)",
      "AF043934"   => "join(<1,60..99,161..241,302..370,436..594,676..887,993..1141,1209..1329,1387..1559," \
                    "1626..1646,1708..>1843)",
      "AF179299"   => "complement(53^54)",
      "AP000001"   => "join(complement(1..61),complement(AP000007.1:252907..253505))",
      "AF209868S2" => "order(complement(1..>308),complement(AF209868.1:75..336))",
      "D63363"     => "order(3..26,complement(964..987))",
      "ECOUXW"     => "complement(order(1636..1641,1658..1663))",
      "AF129075"   => "complement(join(71606..71829,75327..75446,76039..76203,76282..76353,76914..77029," \
                    "77114..77201,77276..77342,78138..78316,79755..79892,81501..81562,81676..81856," \
                    "82341..82490,84208..84287,85032..85122,88316..88403))",
      "ZFDYST2"    => "join(AF137145.1:<1..18,complement(<1..99))",
      "CSU27710"   => "replace(64,\"a\")",
      "CELXOL1ES"  => "replace(5256,\"t\")",
      "ANICPC"     => "replace(1..468,\"\")",
      "CSU277102"  => "replace(67..68,\"gc\")",
      "CELXOL1ES2" => "replace(4480^4481,\"\")",
      "ECOUW87"    => "replace(4792^4793,\"a\")",
      "CEU34893"   => "replace(1..22,\"ggttttaacccagttactcaag\")",
      "APLPCII"    => "replace(1905^1906,\"acaaagacaccgccctacgcc\")",
      "MBDR3S1"    => "replace(1400..>9281,\"\")",
      "HUMMHDPB1F" => "replace(complement(36..37),\"ttc\")",
      "TRBND3"     => "replace(376..395,\"atttgtgtgtggtaatta\")",
      "MSU09460"   => "replace(193,\"t\")",
      "HUMMAGE12X" => "replace(3002..3003,\"gc\")",
      "ADR40FIB"   => "replace(510..520,\"taatcctaccg\")",
      "RATDYIIAAB" => "replace(1306..1443,\"aagaacatccacggagtcagaactgggctcttcacgccggatttggcgttcgaggccattgtg" \
                      "aaaaagcaggcaatgcaccagcaagctcagttcctacccctgcgtggacctggttatccaggagctaatcagtacagttaggtgg" \
                      "tcaagctgaaagagccctgtctgaaa\")",
    }

    it "test_locations_roundtrip: parses and writes each GenBank location unchanged" do
      round_trip.each do |entry, text|
        {entry, parse(text).to_s}.should eq({entry, text})
      end
    end

    it "test_locations_to_s: writes locations built from fields" do
      # ECOCURLI2
      Bio::Locations.new(:order, [
        Bio::Location.new(Bio::Span.from_one_based(1009, 1260, strand: Bio::Strand::Reverse,
          stop_fuzziness: Bio::Span::Fuzziness::After)),
        Bio::Location.new(Bio::Span.from_one_based(1, 177, strand: Bio::Strand::Reverse,
          start_fuzziness: Bio::Span::Fuzziness::Before, accession: "AF081827.1")),
      ]).to_s.should eq("order(complement(1009..>1260),complement(AF081827.1:<1..177))")

      # ECOUXW: BioRuby reverses and complements the leaves; here the tree
      # keeps them as written under a complemented order.
      Bio::Locations.new(:order, [
        Bio::Location.new(Bio::Span.from_one_based(1636, 1641)),
        Bio::Location.new(Bio::Span.from_one_based(1658, 1663)),
      ], complement: true).to_s.should eq("complement(order(1636..1641,1658..1663))")

      # CELXOL1ES, APLPCII
      Bio::Locations.new(Bio::Location.new(Bio::Span.from_one_based(4481, 4480),
        Bio::Location::Kind::Site, "")).to_s.should eq("replace(4480^4481,\"\")")
      Bio::Locations.new(Bio::Location.new(Bio::Span.from_one_based(64, 64),
        Bio::Location::Kind::Base, "a")).to_s.should eq("replace(64,\"a\")")
    end

    it "evaluates complement(order(...)) as BioRuby's reversed, complemented list" do
      parse("complement(order(13965..14892,18919..19224))").map(&.to_s)
        .should eq(["complement(18919..19224)", "complement(13965..14892)"])
    end

    it "rejects the cases BioRuby does not support either" do
      ["157..(800.806)", "(67.68)..(699.703)", "complement((1700.1708)..(1715.1721))",
       "join((8298.8300)..10206,1..855)", "one-of(898,900)..983", "8050..one-of(10731,10758,10905,11242)",
       "replace((651.655)..(651.655),\"\")", "replace(1..1554,\"L01572\")"].each do |text|
        expect_raises(Bio::LocationError) { parse(text) }
      end
    end
  end
end

describe Bio::Location do
  it "validates the span against the kind" do
    expect_raises(ArgumentError, /non-empty/) { Bio::Location.new(Bio::Span.new(3, 3)) }
    expect_raises(ArgumentError, /one-residue/) { Bio::Location.new(Bio::Span.new(3, 5), :base) }
    expect_raises(ArgumentError, /empty span/) { Bio::Location.new(Bio::Span.new(3, 4), :site) }
    expect_raises(ArgumentError, /cannot be fuzzy/) do
      Bio::Location.new(Bio::Span.new(3, 3, start_fuzziness: :before), :site)
    end
    expect_raises(ArgumentError, /only one fuzzy end/) do
      Bio::Location.new(Bio::Span.new(3, 4, start_fuzziness: :before, stop_fuzziness: :after), :base)
    end
    expect_raises(ArgumentError, /at least one residue/) { Bio::Location.new(Bio::Span.new(0, 0), :origin_site) }
  end

  it "writes Unstranded and Unknown spans without complement" do
    Bio::Location.new(Bio::Span.new(0, 2, strand: Bio::Strand::Unstranded)).to_s.should eq("1..2")
    Bio::Location.new(Bio::Span.new(0, 2, strand: Bio::Strand::Unknown)).to_s.should eq("1..2")
  end

  it "delegates coordinates to its span" do
    location = Bio::Location.new(Bio::Span.from_one_based(5, 9, strand: Bio::Strand::Reverse, accession: "X1.1"))

    location.start.should eq(4)
    location.stop.should eq(9)
    location.size.should eq(5)
    location.to_one_based.should eq({5, 9})
    location.strand.should eq(Bio::Strand::Reverse)
    location.accession.should eq("X1.1")
  end
end
