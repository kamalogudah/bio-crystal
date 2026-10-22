require "../spec_helper"

private class LinkageGroup
  include Bio::Map::ActsLikeMap
end

private class BoundedGroup
  include Bio::Map::ActsLikeMap

  def map_length : Int64?
    10_i64
  end
end

private class Probe
  include Bio::Map::ActsLikeMarker
end

# Both a map and a marker, as a contig placed on a chromosome that has
# markers of its own.
private class Contig
  include Bio::Map::ActsLikeMap
  include Bio::Map::ActsLikeMarker
end

private def compile_error(body : String) : String
  src = File.expand_path("../../src", __DIR__)
  crystal = ENV["CRYSTAL"]? || "crystal"
  default_path = `#{crystal} env CRYSTAL_PATH`.strip
  File.tempfile("map", ".cr") do |file|
    file.puts %(require "bio-crystal/bio/map")
    file.puts body
    file.flush
    error = IO::Memory.new
    status = Process.run(crystal, ["build", "--no-codegen", "--no-color", file.path],
      env: {"CRYSTAL_PATH" => "#{src}#{Process::PATH_DELIMITER}#{default_path}"}, error: error)
    fail "expected a compile error for:\n#{body}" if status.success?
    return error.to_s
  end
  raise "unreachable"
end

private def starts(mappings) : Array(Int64?)
  mappings.map { |mapping| mapping.location.try(&.bounds.try(&.start)) }
end

describe Bio::Map do
  # Original markers and maps restating the cases of BioRuby's test_map.rb.
  describe "BioRuby test_map.rb" do
    it "holds marker and map attributes (TestMapSimple#test_attributes)" do
      marker = Bio::Map::Marker.new("D7S2465")
      map = Bio::Map::SimpleMap.new("chr7", "linkage", 180, "cM")
      marker.name.should eq("D7S2465")
      marker.mappings_as_marker.should be_empty
      map.name.should eq("chr7")
      map.type.should eq("linkage")
      map.length.should eq(180)
      map.units.should eq("cM")
      map.mappings_as_map.should be_empty
    end

    it "maps from the map side (test_add_mapping_as_map)" do
      map = Bio::Map::SimpleMap.new("chr7")
      placed = Bio::Map::Marker.new("D7S1830")
      other = Bio::Map::Marker.new("D7S2465")
      map.add_mapping_as_map(placed, "12").should be(map)
      map.mappings_as_map.size.should eq(1)
      placed.mappings_as_marker.size.should eq(1)
      other.mappings_as_marker.size.should eq(0)
      map.mappings_as_map[0].location.should be_a(Bio::Locations)
      placed.mappings_as_marker[0].should be(map.mappings_as_map[0])
    end

    it "maps from the marker side (test_add_mapping_as_marker)" do
      map = Bio::Map::SimpleMap.new("chr7")
      marker = Bio::Map::Marker.new("D7S2465")
      marker.add_mapping_as_marker(map, "12").should be(marker)
      map.mappings_as_map.size.should eq(1)
      marker.mappings_as_marker.size.should eq(1)
      marker.mappings_as_marker[0].location.to_s.should eq("12")
    end

    it "answers mapped_to? and contains_marker? (test_mapped_to?, test_contains_marker?)" do
      map = Bio::Map::SimpleMap.new("chr7")
      marker = Bio::Map::Marker.new("D7S2465")
      absent = Bio::Map::Marker.new("D7S630")
      marker.add_mapping_as_marker(map, "12")
      marker.mapped_to?(map).should be_true
      absent.mapped_to?(map).should be_false
      map.contains_marker?(marker).should be_true
      map.contains_marker?(absent).should be_false
    end

    it "lists mappings from both sides (test_mappings_as_map_each, test_mappings_as_marker_each)" do
      map = Bio::Map::SimpleMap.new("chr7")
      first = Bio::Map::Marker.new("D7S2465")
      second = Bio::Map::Marker.new("D7S1830")
      map.add_mapping_as_map(first, "12")
      second.add_mapping_as_marker(map, "40")
      map.mappings_as_map.size.should eq(2)
      first.add_mapping_as_marker(map, "61")
      first.mappings_as_marker.size.should eq(2)
    end

    it "adds a mapping at a location only once (test_multiple_mappings_between_same_marker_and_map)" do
      map = Bio::Map::SimpleMap.new("chr7")
      marker = Bio::Map::Marker.new("D7S2465")
      map.add_mapping_as_map(marker, "12")
      map.add_mapping_as_map(marker, "40")
      marker.add_mapping_as_marker(map, "61")
      marker.mappings_as_marker.size.should eq(3)
      marker.add_mapping_as_marker(map, "61")
      map.add_mapping_as_map(marker, "61")
      map.add_mapping_as_map(marker, Bio::Locations.parse("61"))
      marker.mappings_as_marker.size.should eq(3)
      map.mappings_as_map.size.should eq(3)
    end

    it "gives the positions and mappings of a marker on a map (test_positions_on, test_mappings_on)" do
      map = Bio::Map::SimpleMap.new("chr7")
      other_map = Bio::Map::SimpleMap.new("chr8")
      marker = Bio::Map::Marker.new("D7S2465")
      map.add_mapping_as_map(marker, "40")
      marker.positions_on(map).map(&.to_s).should eq(["40"])
      other_map.add_mapping_as_map(marker, "3")
      map.add_mapping_as_map(marker, "12")
      marker.positions_on(map).map(&.to_s).should eq(["40", "12"])
      starts(marker.mappings_on(map)).should eq([39, 11])
      marker.mappings_on(other_map).map(&.map).should eq([other_map])
      marker.positions_on(Bio::Map::SimpleMap.new).should be_empty
    end

    it "orders mappings on one map by position (test_mapping_location_comparison)" do
      map = Bio::Map::SimpleMap.new("chr7")
      other_map = Bio::Map::SimpleMap.new("chr8")
      m1, m2, m3 = Bio::Map::Marker.new("a"), Bio::Map::Marker.new("b"), Bio::Map::Marker.new("c")
      map.add_mapping_as_map(m1, "12")
      map.add_mapping_as_map(m2, "12")
      map.add_mapping_as_map(m3, "40")
      mapping1, mapping2, mapping3 = m1.mappings_on(map)[0], m2.mappings_on(map)[0], m3.mappings_on(map)[0]

      (mapping1 <=> mapping2).should eq(0)
      (mapping1 < mapping2).should be_false
      (mapping1 > mapping2).should be_false
      (mapping1 <=> mapping3).should eq(-1)
      (mapping1 < mapping3).should be_true
      (mapping1 > mapping3).should be_false
      [mapping3, mapping1].sort.should eq([mapping1, mapping3])

      other_map.add_mapping_as_map(m1, "5")
      mapping4 = m1.mappings_on(other_map)[0]
      expect_raises(ArgumentError, "Mappings on different maps cannot be compared") { mapping2 < mapping4 }
    end

    it "rejects objects that are not maps or markers at compile time (test_raise_error_kind_of)" do
      compile_error(%(Bio::Map::SimpleMap.new.add_mapping_as_map("D7S2465", "5")))
        .should contain("expected argument #1 to 'Bio::Map::SimpleMap#add_mapping_as_map' to be Bio::Map::ActsLikeMarker")
      compile_error(%(Bio::Map::SimpleMap.new.contains_marker?("D7S2465")))
        .should contain("Bio::Map::ActsLikeMarker")
      %w[add_mapping_as_marker mapped_to? positions_on mappings_on].each do |method|
        compile_error(%(Bio::Map::Marker.new("D7S2465").#{method}("chr7"))).should contain("Bio::Map::ActsLikeMap")
      end
      compile_error(%(m = Bio::Map::Marker.new("x"); s = Bio::Map::SimpleMap.new.add_mapping_as_map(m, "1"); m.mappings_as_marker[0] > "x"))
        .should contain("Bio::Map::Mapping")
    end

    it "lets any class act as a map, a marker, or both (TestActsLikeMap, TestActsLikeMarker, TestActsLikeMapAndMarker)" do
      group = LinkageGroup.new
      probe = Probe.new
      group.mappings_as_map.should be_empty
      group.add_mapping_as_map(probe, "3")
      group.contains_marker?(probe).should be_true
      probe.mapped_to?(group).should be_true

      a = Contig.new
      b = Contig.new
      a.add_mapping_as_map(b, nil)
      a.mappings_as_map.size.should eq(1)
      a.mappings_as_marker.size.should eq(0)
      b.mappings_as_map.size.should eq(0)
      b.mappings_as_marker.size.should eq(1)
      b.add_mapping_as_marker(a)
      b.mappings_as_marker.size.should eq(1)
    end
  end

  describe "positions and map length" do
    it "accepts positions up to the length and rejects ones past it" do
      map = Bio::Map::SimpleMap.new("chr7", length: 100)
      marker = Bio::Map::Marker.new("a")
      map.add_mapping_as_map(marker, "100")
      map.add_mapping_as_map(marker, "1")
      map.add_mapping_as_map(marker, "join(1..5,90..100)")
      map.add_mapping_as_map(marker, "<1..>100")
      map.add_mapping_as_map(marker, "complement(10..20)")
      expect_raises(ArgumentError, "Position 101 is past the end of the map (100)") { map.add_mapping_as_map(marker, "101") }
      expect_raises(ArgumentError, "past the end of the map") { map.add_mapping_as_map(marker, "join(1..5,99..101)") }
      expect_raises(ArgumentError, "past the end of the map") { marker.add_mapping_as_marker(map, Bio::Locations.parse("200")) }
      marker.mappings_as_marker.size.should eq(5)
    end

    it "accepts any position on a map without a length and none past an empty one" do
      Bio::Map::SimpleMap.new.add_mapping_as_map(Bio::Map::Marker.new("a"), "9223372036854775807")
        .mappings_as_map[0].location.try(&.bounds).try(&.stop).should eq(Int64::MAX)
      empty = Bio::Map::SimpleMap.new(length: 0)
      expect_raises(ArgumentError, "past the end of the map (0)") { empty.add_mapping_as_map(Bio::Map::Marker.new("a"), "1") }
      empty.add_mapping_as_map(Bio::Map::Marker.new("a")).mappings_as_map.size.should eq(1)
    end

    it "rejects a negative length, remote positions, and malformed text" do
      expect_raises(ArgumentError, "Map length must not be negative, got -1") { Bio::Map::SimpleMap.new(length: -1) }
      map = Bio::Map::SimpleMap.new
      marker = Bio::Map::Marker.new("a")
      expect_raises(ArgumentError, "A map position cannot be remote, got X12345.1:5") { map.add_mapping_as_map(marker, "X12345.1:5") }
      expect_raises(ArgumentError, "cannot be remote") { map.add_mapping_as_map(marker, "join(1..2,X12345.1:5)") }
      expect_raises(Bio::LocationError) { map.add_mapping_as_map(marker, "") }
      expect_raises(Bio::LocationError) { map.add_mapping_as_map(marker, "0") }
      expect_raises(Bio::LocationError) { map.add_mapping_as_map(marker, "five") }
      marker.mappings_as_marker.should be_empty
      map.mappings_as_map.should be_empty
    end

    it "uses map_length from any map class" do
      map = LinkageGroup.new
      map.map_length.should be_nil
      map.add_mapping_as_map(Probe.new, "1000000")
      map.mappings_as_map.size.should eq(1)
      bounded = BoundedGroup.new
      bounded.add_mapping_as_map(Probe.new, "10")
      expect_raises(ArgumentError, "Position 11 is past the end of the map (10)") { bounded.add_mapping_as_map(Probe.new, "11") }
    end
  end

  describe "ordering" do
    it "orders by the start of the bounds, then the end, keeping ties and unplaced mappings in order" do
      map = Bio::Map::SimpleMap.new("chr7")
      names = %w[tie1 late unplaced1 wide tie2 joined unplaced2 reversed]
      markers = names.map { |name| Bio::Map::Marker.new(name) }
      ["30", "90", nil, "30..60", "30", "join(70..75,5..8)", nil, "complement(join(40..41,10..12))"].each_with_index do |location, i|
        map.add_mapping_as_map(markers[i], location)
      end
      map.ordered_mappings.map(&.marker.as(Bio::Map::Marker).name).should eq(
        %w[joined reversed tie1 tie2 wide late unplaced1 unplaced2])
      map.mappings_as_map.map(&.marker.as(Bio::Map::Marker).name).to_a.should eq(names)
    end

    it "refuses to compare an unplaced mapping" do
      map = Bio::Map::SimpleMap.new
      a, b = Bio::Map::Marker.new("a"), Bio::Map::Marker.new("b")
      map.add_mapping_as_map(a, "5").add_mapping_as_map(b)
      placed, unplaced = map.mappings_as_map
      expect_raises(ArgumentError, "An unplaced mapping has no position to compare") { placed < unplaced }
      expect_raises(ArgumentError, "An unplaced mapping has no position to compare") { unplaced <=> placed }
    end

    it "uses identity for equality" do
      map = Bio::Map::SimpleMap.new
      marker = Bio::Map::Marker.new("a")
      map.add_mapping_as_map(marker, "5").add_mapping_as_map(Bio::Map::Marker.new("b"), "5")
      first, second = map.mappings_as_map
      (first <=> second).should eq(0)
      (first == second).should be_false
      (first == map.mappings_as_map[0]).should be_true
      {first => 1, second => 2}.size.should eq(2)
    end
  end

  describe "unplaced mappings" do
    it "adds one unplaced mapping per map and keeps it beside placed ones" do
      map = Bio::Map::SimpleMap.new
      marker = Bio::Map::Marker.new("a")
      marker.add_mapping_as_marker(map)
      map.add_mapping_as_map(marker, nil)
      map.add_mapping_as_map(marker, "5")
      marker.positions_on(map).map(&.try(&.to_s)).should eq([nil, "5"])
      map.mappings_as_map[0].inspect.should eq("#<Bio::Map::Mapping unplaced>")
    end
  end

  describe "lists" do
    it "hands out read-only copies" do
      map = Bio::Map::SimpleMap.new("chr7")
      marker = Bio::Map::Marker.new("a")
      map.add_mapping_as_map(marker, "5")
      snapshot = map.mappings_as_map
      expect_raises(Exception, /read-only/) { snapshot[0] = snapshot[0] }
      expect_raises(Exception, /read-only/) { marker.mappings_as_marker[0] = snapshot[0] }
      map.add_mapping_as_map(marker, "6")
      snapshot.size.should eq(1)
      map.inspect.should eq(%(#<Bio::Map::SimpleMap "chr7", 2 mappings>))
      marker.inspect.should eq(%(#<Bio::Map::Marker "a">))
    end
  end

  it "only lets classes act as maps and markers" do
    compile_error("struct S\n  include Bio::Map::ActsLikeMap\nend\nS.new")
      .should contain("S includes Bio::Map::ActsLikeMap but is not a class")
    compile_error("struct S\n  include Bio::Map::ActsLikeMarker\nend\nS.new")
      .should contain("S includes Bio::Map::ActsLikeMarker but is not a class")
  end
end
