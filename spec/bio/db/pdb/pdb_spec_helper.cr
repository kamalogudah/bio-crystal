require "../../../spec_helper"

# Original PDB lines for the PDB specs. `pdb_line` places each text at its
# 1-based column, the way the format documents its fields.
def pdb_line(name : String, fields : Hash(Int32, String) = {} of Int32 => String) : String
  chars = name.ljust(80).chars
  fields.each do |column, text|
    text.each_char_with_index { |char, i| chars[column - 1 + i] = char }
  end
  chars.join.rstrip
end

# An `ATOM` (or `HETATM`) line in the column layout of the format.
def atom_line(serial : Int32, name : String, res_name : String, chain : String, res_seq : Int32,
              x : Float64, y : Float64, z : Float64, element : String, *, record : String = "ATOM",
              i_code : String = " ", alt_loc : String = " ", occupancy : Float64 = 1.0, b : Float64 = 20.0) : String
  name = name.size < 4 && element.size == 1 ? " #{name}" : name
  sprintf("%-6s%5d %-4s%1s%3s %1s%4d%1s   %8.3f%8.3f%8.3f%6.2f%6.2f          %2s",
    record, serial, name, alt_loc, res_name, chain, res_seq, i_code, x, y, z, occupancy, b, element)
end

def pdb_fixture(name : String) : Bio::PDB
  Bio::PDB.read(fixture_path("pdb", name))
end

# The standard (IUPAC) dihedral angle, computed independently of
# `Bio::PDB::Utils`.
def iupac_dihedral(p1 : Bio::PDB::Coordinate, p2 : Bio::PDB::Coordinate, p3 : Bio::PDB::Coordinate,
                   p4 : Bio::PDB::Coordinate) : Float64
  b1, b2, b3 = p2 - p1, p3 - p2, p4 - p3
  Math.atan2(b2.r * b1.dot(b2.cross(b3)), b1.cross(b2).dot(b2.cross(b3)))
end
