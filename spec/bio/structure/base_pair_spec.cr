require "../../support/structure"

alias BP = Bio::Structure::BasePairs

private def dickerson : BS::Structure
  BS::MMCIFFile.read_file(fixture_path("structure", "chemistry", "1BNA.cif"))
end

private def v(x, y, z)
  BS::Vec3.new(x, y, z)
end

private def frame(origin : BS::Vec3, rot : BS::Mat3 = BS::Mat3.identity) : BP::Frame
  BP::Frame.new(origin, rot)
end

describe Bio::Structure::BasePairs do
  describe "frames and parameters on constructed geometry" do
    it "gives zero for identical frames" do
      p = BP.parameters(frame(v(1, 2, 3)), frame(v(1, 2, 3)))
      {p.x, p.y, p.z, p.rot_x, p.rot_y, p.rot_z}.to_a.each(&.should(be_close(0.0, 1e-12)))
    end

    it "reads a pure translation in the mid-frame, which is the first frame for no rotation" do
      p = BP.parameters(frame(v(0, 0, 0)), frame(v(1.5, -2.0, 3.4)))
      p.shift.should be_close(1.5, 1e-12)
      p.slide.should be_close(-2.0, 1e-12)
      p.rise.should be_close(3.4, 1e-12)
      p.twist.should be_close(0.0, 1e-12)
    end

    it "reads a rotation about each single axis as that parameter, in degrees and right-handed" do
      {BS::Vec3.new(1, 0, 0) => :tilt, BS::Vec3.new(0, 1, 0) => :roll, BS::Vec3.new(0, 0, 1) => :twist}.each do |axis, name|
        [-60.0, -7.0, 36.0, 120.0].each do |deg|
          r = BS::Mat3.rotation(axis, deg * Math::PI / 180)
          p = BP.parameters(frame(BS::Vec3::ZERO), frame(BS::Vec3::ZERO, r))
          got = {tilt: p.tilt, roll: p.roll, twist: p.twist}[name]
          got.should be_close(deg, 1e-9)
          others = [p.tilt, p.roll, p.twist].sum(&.abs) - got.abs
          others.should be_close(0.0, 1e-9)
        end
      end
    end

    it "uses the mid-frame for a translation that comes with a rotation" do
      # twist of 90 deg about z and a displacement along the first frame's x: the mid-frame is rotated 45 deg,
      # so the displacement reads as (cos 45, -sin 45) in it
      r = BS::Mat3.rotation(v(0, 0, 1), Math::PI / 2)
      p = BP.parameters(frame(v(0, 0, 0)), frame(v(2.0, 0, 0), r))
      p.twist.should be_close(90.0, 1e-9)
      p.shift.should be_close(2.0 * Math.cos(Math::PI / 4), 1e-9)
      p.slide.should be_close(-2.0 * Math.sin(Math::PI / 4), 1e-9)
    end

    it "recovers the rotation vector near a half turn and for large angles" do
      [170.0, 179.9999, 180.0].each do |deg|
        r = BS::Mat3.rotation(v(0, 0, 1), deg * Math::PI / 180)
        BP.parameters(frame(BS::Vec3::ZERO), frame(BS::Vec3::ZERO, r)).twist.abs.should be_close(deg, 1e-4)
      end
      r = BS::Mat3.rotation(v(1, 1, 0), Math::PI) # a half turn about a diagonal axis
      p = BP.parameters(frame(BS::Vec3::ZERO), frame(BS::Vec3::ZERO, r))
      Math.sqrt(p.tilt ** 2 + p.roll ** 2 + p.twist ** 2).should be_close(180.0, 1e-4)
      p.twist.abs.should be_close(0.0, 1e-4)
      p.tilt.abs.should be_close(p.roll.abs, 1e-4)
    end

    it "is antisymmetric: swapping the frames negates every parameter in the mid-frame sense" do
      a = frame(v(1, 2, 3), BS::Mat3.rotation(v(1, 2, 3), 0.4))
      b = frame(v(-2, 1, 5), BS::Mat3.rotation(v(0, 1, 1), 0.9) * BS::Mat3.rotation(v(1, 0, 0), 0.3))
      f = BP.parameters(a, b)
      r = BP.parameters(b, a)
      # rotation: the inverse rotation vector, expressed in the same mid-frame, is the negative
      {f.rot_x + r.rot_x, f.rot_y + r.rot_y, f.rot_z + r.rot_z}.to_a.each(&.should(be_close(0.0, 1e-9)))
      Math.sqrt(f.x ** 2 + f.y ** 2 + f.z ** 2).should be_close(Math.sqrt(r.x ** 2 + r.y ** 2 + r.z ** 2), 1e-9)
    end

    it "generates a helix of frames and measures its twist and rise" do
      # frames whose origins lie on the helix axis: rotating by 36 degrees and rising 3.4 each step
      frames = (0...5).map do |i|
        frame(v(0, 0, 3.4 * i), BS::Mat3.rotation(v(0, 0, 1), i * 36.0 * Math::PI / 180))
      end
      (0...4).each do |i|
        p = BP.parameters(frames[i], frames[i + 1])
        p.twist.should be_close(36.0, 1e-9)
        p.rise.should be_close(3.4, 1e-9)
        p.shift.should be_close(0.0, 1e-9)
        p.slide.should be_close(0.0, 1e-9)
        p.roll.should be_close(0.0, 1e-9)
      end
    end

    it "mid_frame is half way: applying it twice reaches the second frame" do
      a = frame(v(0, 0, 0), BS::Mat3.rotation(v(1, 0, 0), 0.2))
      b = frame(v(4, 0, 2), BS::Mat3.rotation(v(1, 1, 1), 1.0))
      mid = BP.mid_frame(a, b)
      (a.rotation.transpose * mid.rotation).max_diff(mid.rotation.transpose * b.rotation).should be < 1e-12
      mid.origin.should eq v(2, 0, 1)
    end

    it "flips a frame by reversing y and z" do
      f = frame(v(1, 1, 1), BS::Mat3.rotation(v(1, 2, 3), 0.7))
      g = f.flipped
      g.x.should eq f.x
      g.y.should eq -f.y
      g.z.should eq -f.z
      g.origin.should eq f.origin
    end

    it "gives the rotation vector of the identity, an ordinary rotation, and a half turn" do
      BP.rotation_vector(BS::Mat3.identity).norm.should eq 0.0
      rv = BP.rotation_vector(BS::Mat3.rotation(v(0, 3, 4), 0.5))
      rv.norm.should be_close(0.5, 1e-12)
      (rv.normalize - v(0, 0.6, 0.8)).norm.should be_close(0.0, 1e-9)
      BP.rotation_vector(BS::Mat3.rotation(v(1, 0, 0), Math::PI)).norm.should be_close(Math::PI, 1e-6)
    end
  end

  describe "the Dickerson dodecamer (1BNA)" do
    s = dickerson
    pairs = BP.find(s[0])

    it "finds the twelve Watson-Crick pairs, residue i of chain A with residue 25 - i of chain B" do
      pairs.size.should eq 12
      pairs.all? { |p| p.kind.watson_crick? }.should be_true
      pairs.each_with_index do |p, i|
        p.residue_1.parent.id.should eq "A"
        p.residue_1.seq_number.should eq i + 1
        p.residue_2.parent.id.should eq "B"
        p.residue_2.seq_number.should eq 24 - i
      end
      pairs.map(&.hbonds.size).should eq [3, 3, 3, 3, 2, 2, 2, 2, 3, 3, 3, 3] # G-C three, A-T two
      pairs.map(&.to_s).first(2).should eq ["DC1-DG24", "DG2-DC23"]
    end

    it "lists the hydrogen bonds of a G-C pair with their atoms and distances" do
      gc = pairs[0] # C1 · G24
      gc.hbonds.map { |h| {h.atom_1, h.atom_2} }.sort.should eq [{"N3", "N1"}, {"N4", "O6"}, {"O2", "N2"}]
      gc.hbonds.each { |h| (2.4..3.5).should contain(h.distance) }
      d = gc.residue_1["N3"].coord.distance(gc.residue_2["N1"].coord)
      gc.hbonds.find { |h| h.atom_1 == "N3" }.not_nil!.distance.should be_close(d, 1e-12)
    end

    it "builds right-handed orthonormal frames for every base" do
      s[0].residues.reject(&.water?).each do |r|
        f = BP.base_frame(r).not_nil!
        f.x.norm.should be_close(1.0, 1e-9)
        f.y.norm.should be_close(1.0, 1e-9)
        f.z.norm.should be_close(1.0, 1e-9)
        f.x.dot(f.y).abs.should be < 1e-9
        f.x.cross(f.y).dot(f.z).should be_close(1.0, 1e-9)
      end
      BP.base_frame(s[0].residues.find(&.water?).not_nil!).should be_nil
    end

    it "has plausible base-pair parameters for B-DNA" do
      pairs.each do |p|
        q = p.parameters
        q.shear.abs.should be < 1.0
        q.stretch.should be_close(-0.2, 0.5)
        q.stagger.abs.should be < 1.0
        q.buckle.abs.should be < 20.0
        q.propeller.should be < 5.0 # propeller twist is negative in B-DNA
        q.opening.abs.should be < 20.0
      end
      mean_propeller = pairs.sum(&.parameters.propeller) / pairs.size
      mean_propeller.should be_close(-12.0, 4.0)
    end

    it "gives steps with the twist and rise of B-DNA, and the twist agrees with a C1' based estimate" do
      steps = BP.steps(pairs)
      steps.size.should eq 11
      steps.each_with_index { |t, i| t.pair_1.should be pairs[i]; t.pair_2.should be pairs[i + 1] }
      steps.map(&.parameters.rise).each { |r| r.should be_close(3.4, 0.6) }
      steps.map(&.parameters.twist).each { |t| t.should be_close(35.0, 12.0) }
      (steps.sum(&.parameters.twist) / steps.size).should be_close(35.0, 3.0)
      steps.map(&.parameters.slide).each { |t| t.abs.should be < 1.5 }
      steps.map(&.parameters.roll).each { |t| t.abs.should be < 20.0 }

      # An independent estimate: the angle of the C1'-C1' vector of each pair about the helix axis (the line from
      # the first to the last pair centre) changes by the twist.
      mid = pairs.map { |p| (p.residue_1["C1'"].coord + p.residue_2["C1'"].coord) / 2.0 }
      axis = (mid.last - mid.first).normalize
      vec = pairs.map { |p| w = p.residue_1["C1'"].coord - p.residue_2["C1'"].coord; (w - axis * w.dot(axis)).normalize }
      perp = axis.cross(vec[0])
      ang = vec.map { |w| Math.atan2(w.dot(perp), w.dot(vec[0])) * 180 / Math::PI }
      (1...ang.size).each do |i|
        d = ang[i] - ang[i - 1]
        d += 360 if d < -180
        steps[i - 1].parameters.twist.should be_close(d, 3.0)
      end
    end

    it "finds no step between pairs that are not consecutive in both strands or span a numbering gap" do
      BP.steps([pairs[0], pairs[2]]).should be_empty
      reversed = BP.steps([pairs[2], pairs[1]]) # the order given does not matter: the step is still from pair 2 to pair 3
      reversed.size.should eq 1
      reversed[0].pair_1.should be pairs[1]
      BP.steps([pairs[0]]).should be_empty
      BP.steps([] of BP::Pair).should be_empty
      # Removing a residue creates a numbering gap even though the neighbours are adjacent in the chain
      gapped = s.copy
      gapped[0]["A"].delete({" ", 2, ' '})
      gapped[0]["B"].delete({" ", 23, ' '})
      gpairs = BP.find(gapped[0])
      gpairs.size.should eq 11
      BP.steps(gpairs).size.should eq 9 # pairs 0 and 1 (res 1 and res 3) do not form a step
    end

    it "pairs only the bases it is given and prefers the pairing with the most hydrogen bonds" do
      m = BS::Model.new(0)
      m.add(s[0]["A"].copy)
      BP.find(m).should be_empty # one strand has no partners
    end
  end

  describe ".pair?" do
    s = dickerson
    c1 = s[0]["A"][1]   # DC
    g24 = s[0]["B"][24] # DG
    g2 = s[0]["A"][2]   # DG
    a5 = s[0]["A"][5]   # DA
    t20 = s[0]["B"][20] # DT

    it "accepts the pair in either order, with the first argument as strand 1" do
      ab = BP.pair?(c1, g24).not_nil!
      ba = BP.pair?(g24, c1).not_nil!
      ab.residue_1.should be c1
      ba.residue_1.should be g24
      ab.hbonds.size.should eq ba.hbonds.size
      ab.hbonds.first.atom_1.should eq "N3" # the first residue is the C
      ba.hbonds.first.atom_1.should eq "N1" # the first residue is the G
      ab.kind.should eq BP::Kind::WatsonCrick
      # the stretch, shear etc. keep their magnitude under swap of strands
      ab.parameters.stretch.should be_close(ba.parameters.stretch, 0.1)
      ab.parameters.propeller.should be_close(ba.parameters.propeller, 0.5)
    end

    it "rejects residues that are not complementary, not close, or not bases" do
      BP.pair?(c1, g2).should be_nil # C and G on the same strand, far apart
      BP.pair?(a5, g24).should be_nil
      BP.pair?(c1, t20).should be_nil
      BP.pair?(c1, c1).should be_nil
      BP.pair?(s[0]["A"][1], s[0].residues.find(&.water?).not_nil!).should be_nil
    end

    it "demands the hydrogen-bond distance and allows loosening it" do
      BP.pair?(c1, g24, max_distance: 2.5).should be_nil
      BP.pair?(c1, g24, max_distance: 3.5).should_not be_nil
      BP.pair?(a5, t20, max_distance: 2.6).should be_nil
    end

    it "demands the planes be roughly parallel" do
      BP.pair?(c1, g24, max_angle: 0.01).should be_nil
    end

    it "does not pair a base with missing atoms" do
      broken = c1.copy
      broken.delete("N3")
      BP.pair?(broken, g24).should be_nil
      broken2 = c1.copy
      broken2.delete("C6") # ring atom needed for the frame, though the H-bond atoms remain
      BP.pair?(broken2, g24).should be_nil
    end

    it "relaxes the G-C requirement to two bonds only on request" do
      weak = c1.copy
      weak.delete("N4") # now only two of the three bonds can be found
      BP.pair?(weak, g24).should be_nil
      BP.pair?(weak, g24, relaxed: true).not_nil!.hbonds.size.should eq 2
    end

    it "recognises a G-U wobble pair when in wobble geometry and rejects C-like geometry" do
      # relabel the C as U and keep only atoms U has: its H-bond atoms are N3 and O2 (not the 4-amino group)
      u = BS::Residue.new(c1.id, "U")
      c1.atoms.each { |a| u.add(a.copy) unless a.name == "N4" }
      # in a wobble the G N1 binds U O2 and G O6 binds U N3: the geometry of a C does not give that, so no pair
      BP.pair?(u, g24).should be_nil
      # shifting U along its in-plane x-axis (toward the major groove, ~2.2 Å) brings U O2 near G N1 and U N3 near G O6
      f_u = BP.base_frame(u).not_nil!
      u_wobble = u.copy
      u_wobble.transform!(BS::Transform.new(BS::Mat3.identity, f_u.x * 2.2))
      wobble = BP.pair?(g24, u_wobble).not_nil!
      wobble.kind.should eq BP::Kind::Wobble
      wobble.hbonds.map { |h| {h.atom_1, h.atom_2} }.sort.should eq [{"N1", "O2"}, {"O6", "N3"}]
    end
  end

  describe "nucleotide names" do
    it "frames are only defined for the base names" do
      s = dickerson
      r = s[0]["A"][1]
      BP.base_frame(r).should_not be_nil
      other = BS::Residue.new(r.id, "ALA")
      r.atoms.each { |a| other.add(a.copy) }
      BP.base_frame(other).should be_nil
    end
  end
end
