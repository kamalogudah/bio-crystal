require "../spec_helper"

alias BS = Bio::Structure

module StructureSpec
  # The structure in spec/fixtures/structure/disorder.* read from each format.
  def self.fixture(name : String) : String
    File.read(fixture_path("structure", name))
  end

  def self.read_all : Hash(String, BS::Structure)
    {
      "pdb"   => BS::PDBFile.read(fixture("disorder.pdb")),
      "cif"   => BS::MMCIFFile.read(fixture("disorder.cif")),
      "bcif"  => BS::BinaryCIFFile.read(File.read(fixture_path("structure", "disorder.bcif")).to_slice),
      "pdbml" => BS::PDBMLFile.read(fixture("disorder.xml")),
    }
  end

  # A compact description of everything that must be the same across formats.
  def self.signature(s : BS::Structure) : Array(String)
    lines = [] of String
    s.models.each do |m|
      m.chains.each do |c|
        c.residues.each do |r|
          kids = r.is_a?(BS::DisorderedResidue) ? r.children.values : [r.as(BS::Residue)]
          kids.each do |rr|
            rr.atoms.each do |a|
              (a.is_a?(BS::DisorderedAtom) ? a.children.values : [a]).each do |x|
                lines << [m.serial, c.id, r.id.inspect, rr.resname, x.name, x.altloc, x.coord.x, x.coord.y, x.coord.z,
                          x.occupancy, x.bfactor, x.element, x.charge.inspect, x.hetero].join("|")
              end
            end
          end
        end
      end
    end
    lines
  end
end

# Builds a chain with an ideal backbone with the given (phi, psi) in degrees,
# omega 180°, from standard bond lengths and angles. Independent of the shard's
# internal-coordinate code.
def build_backbone(angles : Array({Float64, Float64}), resname : String = "ALA", chain_id : String = "A") : BS::Chain
  deg = Math::PI / 180
  n_ca = 1.458
  ca_c = 1.525
  c_n = 1.329
  a_n_ca_c = 111.2 * deg
  a_ca_c_n = 116.2 * deg
  a_c_n_ca = 121.7 * deg
  place = ->(a : BS::Vec3, b : BS::Vec3, c : BS::Vec3, r : Float64, theta : Float64, phi : Float64) {
    bc = (c - b).normalize
    nrm = (b - a).cross(bc).normalize
    m = nrm.cross(bc)
    d = BS::Vec3.new(-r * Math.cos(theta), r * Math.sin(theta) * Math.cos(phi), r * Math.sin(theta) * Math.sin(phi))
    c + bc * d.x + m * d.y + nrm * d.z
  }
  chain = BS::Chain.new(chain_id)
  n = BS::Vec3.new(0, 0, 0)
  ca = BS::Vec3.new(n_ca, 0, 0)
  c = ca + BS::Vec3.new(Math.cos(Math::PI - a_n_ca_c), Math.sin(Math::PI - a_n_ca_c), 0) * ca_c
  prev_n, prev_ca, prev_c = n, ca, c
  angles.each_with_index do |(phi, psi), i|
    if i > 0
      # N(i): dihedral N(i-1), CA(i-1), C(i-1), N(i) is psi(i-1)
      n = place.call(prev_n, prev_ca, prev_c, c_n, a_ca_c_n, angles[i - 1][1] * deg)
      # CA(i): omega = 180
      ca = place.call(prev_ca, prev_c, n, n_ca, a_c_n_ca, Math::PI)
      # C(i): phi(i)
      c = place.call(prev_c, n, ca, ca_c, a_n_ca_c, phi * deg)
    end
    res = BS::Residue.new({" ", i + 1, ' '}, resname)
    res.add(BS::Atom.new("N", n, element: "N", serial: 4 * i + 1))
    res.add(BS::Atom.new("CA", ca, element: "C", serial: 4 * i + 2))
    res.add(BS::Atom.new("C", c, element: "C", serial: 4 * i + 3))
    o = place.call(n, ca, c, 1.231, 120.8 * deg, (psi + 180.0) * deg)
    res.add(BS::Atom.new("O", o, element: "O", serial: 4 * i + 4))
    chain.add(res)
    prev_n, prev_ca, prev_c = n, ca, c
  end
  chain
end
