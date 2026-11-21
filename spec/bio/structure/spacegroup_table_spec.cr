require "../../support/structure"

# Each file under spec/fixtures/structure/crystal/symops is the CRYST1 and REMARK 290 SMTRY lines of
# one PDB entry's header, copied unchanged. REMARK 290 lists every operator of the entry's space
# group in Cartesian form, so it is an independent statement of the group, made by the wwPDB and
# not derived from this library's table.
private def published_group(path : String)
  lines = File.read_lines(path)
  cell = BS::PDBFile.read(lines.select(&.starts_with?("CRYST1")).join("\n")).cell.not_nil!
  rows = {} of Int32 => Array(Array(Float64))
  lines.each do |l|
    next unless m = l.match(/\AREMARK 290   SMTRY([123])\s+(\d+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)/)
    (rows[m[2].to_i] ||= [] of Array(Float64)) << [m[3].to_f, m[4].to_f, m[5].to_f, m[6].to_f]
  end
  m = cell.orthogonalization
  f = cell.fractionalization
  ops = rows.values.map do |r|
    r.size.should eq 3
    cart = BS::Mat3.new(r[0][0], r[0][1], r[0][2], r[1][0], r[1][1], r[1][2], r[2][0], r[2][1], r[2][2])
    t = BS::Vec3.new(r[0][3], r[1][3], r[2][3])
    BS::SymmetryOperation.new(f * cart * m, f * t) # back to fractional coordinates
  end
  {cell, ops}
end

describe BS::SpaceGroup do
  files = Dir.glob(File.join(FIXTURES_ROOT, "structure", "crystal", "symops", "*.txt")).sort

  it "has a published operator list for every group in its table except the two (No. 12 and 62) that no entry was found for" do
    numbers = files.map { |p| File.basename(p)[0, 3].to_i }
    (BS::SpaceGroup.known_numbers - numbers).sort.should eq [12, 62]
  end

  files.each do |path|
    number = File.basename(path)[0, 3].to_i
    entry = File.basename(path, ".txt")[4..]
    it "matches the wwPDB operator list of #{entry} for space group No. #{number}" do
      cell, published = published_group(path)
      group = BS::SpaceGroup.find?(cell.space_group) || fail("#{cell.space_group.inspect} not found")
      group.number.should eq number
      cell.compatible_with?(group.system).should be_true
      published.size.should eq group.multiplicity
      # Every published operator is one of ours, and the other way round, up to whole lattice vectors
      # and the 1e-5 rounding of the printed 6-decimal matrices.
      published.each do |p|
        group.operations.count(&.equivalent?(p, 1e-4)).should eq 1
      end
      group.operations.each do |o|
        published.count(&.equivalent?(o, 1e-4)).should eq 1
      end
    end
  end
end
