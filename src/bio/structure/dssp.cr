require "./entities"
require "./neighbor"
require "./tools"

module Bio::Structure
  # A native implementation of the Kabsch–Sander secondary-structure
  # assignment (*Biopolymers* 22, 2577–2637, 1983), written from the
  # published definition, with the classic DSSP file format for output and
  # input. No external program is run.
  #
  # ```
  # s = Bio::Structure::MMCIFFile.read(File.read("1ubq.cif"))
  # r = Bio::Structure::DSSP.compute(s)
  # r.ss_string # "-EEEEETTEEEEE---HHHHHHHHHHHHH..."
  # File.write("1ubq.dssp", r.to_s)
  # r2 = Bio::Structure::DSSP.read(File.read("1ubq.dssp"))
  # ```
  #
  # ## Definition used
  #
  # * Backbone hydrogens are placed 1.0 Å from N along the direction C→O of
  #   the previous residue (none for a first residue or a proline).
  # * The electrostatic energy of an N–H···O=C pair is
  #   `27.888 (1/r(ON) + 1/r(CH) − 1/r(OH) − 1/r(CN))` kcal/mol, clamped to
  #   −9.9; a hydrogen bond has an energy below −0.5. Pairs are considered
  #   when their Cα atoms are within 9 Å. Each N–H and each C=O keeps its two
  #   best partners.
  # * Chain breaks: a new chain, or a C(i)–N(i+1) distance above 2.5 Å.
  # * *n*-turns (n = 3, 4, 5): `CO(i)···NH(i+n)`. Minimal helices (G, H, I)
  #   are two consecutive turns of the same *n*; `T` marks the interior of a
  #   turn.
  # * Bridges: parallel and antiparallel as in the original paper. Ladders
  #   are runs of bridges, joined across bulges (at most one extra residue
  #   on one strand and four on the other); a ladder of two or more bridges
  #   is `E`, a lone bridge `B`. Ladders sharing a residue form a sheet.
  # * Precedence: `H` > `B` > `E` > `G` > `I` > `T` > `S`; `S` (bend) is a Cα
  #   virtual angle (κ) above 70°.
  # * Accessibility is a Shrake–Rupley surface (200 points, 1.4 Å probe) with
  #   the radii DSSP uses (N 1.65, Cα 1.87, C 1.76, O 1.40, side chain
  #   atoms 1.80 Å), in Å² rounded to an integer. The point set differs
  #   from DSSP's own, so values differ by a few Å².
  #
  # Residues are the amino acids (`Residue#amino_acid?`) of the chosen model
  # that have N, Cα, C, and O.
  #
  # ## Not reproduced
  #
  # The `SOURCE`, `AUTHOR`, and `COMPND` header lines of DSSP files; only
  # `HEADER` and the counts are written. Chain-break lines (`!`) are written
  # as DSSP does but were not compared with a real file with breaks.
  module DSSP
    # Hydrogen-bond energy below which a bond is counted (cal/mol).
    HBOND_CUTOFF = -500

    # One line of the residue table: a residue, or a chain break.
    class Row
      property index : Int32 = 0
      property chain_break : Bool = false
      # For a break line: `true` when a new chain starts, `false` for a gap.
      property new_chain : Bool = false
      property number : Int32 = 0
      property insertion_code : Char = ' '
      property chain : String = ""
      property aa : Char = ' '
      property ss : Char = ' '
      # The polyproline-II mark of column 18 (`>`, `<`, `X`, `P`, or blank),
      # a DSSP 4 addition.
      property pp : Char = ' '
      # The 3-, 4-, and 5-turn marks (`>`, `<`, `X`, a digit, or blank).
      property turns : Array(Char) = [' ', ' ', ' ']
      property bend : Char = ' '
      property chirality : Char = ' '
      property ladders : Array(Char) = [' ', ' ']
      property bp1 : Int32 = 0
      property bp2 : Int32 = 0
      property sheet : Char = ' '
      property acc : Int32 = 0
      # `{offset, energy in kcal/mol}` for N-H→O, O→H-N, N-H→O, O→H-N.
      property hbonds : Array({Int32, Float64}) = Array.new(4) { {0, 0.0} }
      property tco : Float64 = 0.0
      property kappa : Float64 = 360.0
      property alpha : Float64 = 360.0
      property phi : Float64 = 360.0
      property psi : Float64 = 360.0
      property ca : Vec3 = Vec3::ZERO

      # The structure letter with `-` for none, as Biopython and the DSSP
      # wrapper report it.
      def ss_char : Char
        @ss == ' ' ? '-' : @ss
      end

      # The relative accessibility, as for `Entry#relative_acc`.
      def relative_acc : Float64?
        name = Bio::Structure.aa_three(@aa) || return
        max = MAX_ASA[name]? || return
        @acc / max
      end

      # The `Entry` the wrapper's parser reports for this row.
      def to_entry : Entry
        Entry.new(@index, @aa, ss_char, @bp1, @bp2, @acc, @phi == 360.0 ? nil : @phi, @psi == 360.0 ? nil : @psi)
      end
    end

    # A run of one structure letter along a chain.
    record Segment, chain : String, first : Int32, last : Int32, ss : Char, length : Int32

    # The result of an assignment or of reading a file.
    class Result
      getter rows : Array(Row)
      getter header : Hash(String, String)
      # Surface area of the protein (Å²) and the disulfide counts
      # `{total, intrachain, interchain}`.
      property area : Float64 = 0.0
      property ss_bridges : {Int32, Int32, Int32} = {0, 0, 0}
      property chains : Int32 = 0
      # Counts of ladders and helices by size, 30 bins, as in DSSP's
      # histograms: helix residues, parallel and antiparallel bridges per
      # ladder, ladders per sheet.
      property helix_histogram : Array(Int32) = Array.new(30, 0)
      property parallel_histogram : Array(Int32) = Array.new(30, 0)
      property antiparallel_histogram : Array(Int32) = Array.new(30, 0)
      property sheet_histogram : Array(Int32) = Array.new(30, 0)
      # Hydrogen bonds `O(i)→H-N(i+k)` for k = -5..5, and in bridges.
      property hbond_offsets : Array(Int32) = Array.new(11, 0)
      property hbonds_total : Int32 = 0
      property hbonds_parallel : Int32 = 0
      property hbonds_antiparallel : Int32 = 0

      def initialize(@rows : Array(Row), @header : Hash(String, String) = {} of String => String)
      end

      # The residue rows, without chain-break lines.
      def residues : Array(Row)
        @rows.reject(&.chain_break)
      end

      # One letter per residue (`-` for none), breaks omitted; of one chain
      # when *chain* is given.
      def ss_string(chain : String? = nil) : String
        String.build do |io|
          @rows.each do |r|
            next if r.chain_break || (chain && r.chain != chain)
            io << r.ss_char
          end
        end
      end

      def aa_string(chain : String? = nil) : String
        String.build do |io|
          @rows.each do |r|
            next if r.chain_break || (chain && r.chain != chain)
            io << r.aa
          end
        end
      end

      # The row of residue *number* with insertion code *icode* in *chain*.
      def []?(chain : String, number : Int32, icode : Char = ' ') : Row?
        @rows.find { |r| !r.chain_break && r.chain == chain && r.number == number && r.insertion_code == icode }
      end

      # Like `[]?`, raising `KeyError` for an absent residue.
      def [](chain : String, number : Int32, icode : Char = ' ') : Row
        self[chain, number, icode]? || raise KeyError.new("No residue #{chain}#{number}#{icode == ' ' ? "" : icode} in the DSSP result")
      end

      # Runs of equal structure letters (not blank) within a chain, in file
      # order. With *letters* only those letters.
      def segments(letters : String? = nil) : Array(Segment)
        result = [] of Segment
        start : Row? = nil
        count = 0
        last : Row? = nil
        flush = -> {
          if (s = start) && (l = last)
            result << Segment.new(s.chain, s.number, l.number, s.ss, count) if letters.nil? || letters.includes?(s.ss)
          end
          start = nil
          count = 0
        }
        @rows.each do |r|
          if r.chain_break || r.ss == ' ' || (s = start) && (s.ss != r.ss || s.chain != r.chain)
            flush.call
          end
          next if r.chain_break || r.ss == ' '
          start ||= r
          count += 1
          last = r
        end
        flush.call
        result
      end

      # The per-residue entries keyed like `DSSP.parse`.
      def to_entries : Hash(Key, Entry)
        h = {} of Key => Entry
        @rows.each do |r|
          next if r.chain_break
          h[{r.chain, {" ", r.number, r.insertion_code}}] = r.to_entry
        end
        h
      end

      # Stores each residue's structure letter and accessibility in
      # `Residue#xtra` (`"dssp_ss"`, `"dssp_acc"`) for *model*; residues
      # absent from the result are left alone.
      def annotate!(structure : Structure, model : Int32 = 0) : Nil
        m = structure.models[model]? || raise IndexError.new("Structure #{structure.id} has no model #{model}")
        m.each_chain do |chain|
          chain.each_residue do |res|
            row = self[res.auth_asym_id || chain.id, res.seq_number, res.insertion_code]? || self[chain.id, res.seq_number, res.insertion_code]? || next
            res.xtra["dssp_ss"] = row.ss_char.to_s
            res.xtra["dssp_acc"] = row.acc
          end
        end
      end

      # The classic DSSP file.
      def to_s(io : IO) : Nil
        Writer.new(self).write(io)
      end
    end

    # --- writing ---

    private class Writer
      def initialize(@r : Result)
      end

      def write(io : IO) : Nil
        n = @r.residues.size
        line(io, "==== Secondary Structure Definition by the program DSSP, Bio::Structure native implementation  ==== DATE=#{Time.utc.to_s("%Y-%m-%d")}")
        line(io, "REFERENCE W. KABSCH AND C.SANDER, BIOPOLYMERS 22 (1983) 2577-2637")
        cls = @r.header["classification"]? || ""
        date = @r.header["date"]? || ""
        id = (@r.header["id"]? || "").downcase
        line(io, "HEADER    #{cls[0, 40].ljust(40)}#{date[0, 9].ljust(9)}   0000#{id}")
        if t = @r.header["title"]?
          line(io, "COMPND    #{t}")
        end
        b = @r.ss_bridges
        line(io, "#{n.to_s.rjust(5)}#{@r.chains.to_s.rjust(3)}#{b[0].to_s.rjust(3)}#{b[1].to_s.rjust(3)}#{b[2].to_s.rjust(3)} TOTAL NUMBER OF RESIDUES, NUMBER OF CHAINS, NUMBER OF SS-BRIDGES(TOTAL,INTRACHAIN,INTERCHAIN)")
        line(io, "#{"%.1f" % @r.area}".rjust(8) + "   ACCESSIBLE SURFACE OF PROTEIN (ANGSTROM**2)")
        count(io, @r.hbonds_total, n, "TOTAL NUMBER OF HYDROGEN BONDS OF TYPE O(I)-->H-N(J)  ")
        count(io, @r.hbonds_parallel, n, "TOTAL NUMBER OF HYDROGEN BONDS IN     PARALLEL BRIDGES")
        count(io, @r.hbonds_antiparallel, n, "TOTAL NUMBER OF HYDROGEN BONDS IN ANTIPARALLEL BRIDGES")
        (-5..5).each do |k|
          count(io, @r.hbond_offsets[k + 5], n, "TOTAL NUMBER OF HYDROGEN BONDS OF TYPE O(I)-->H-N(I#{k < 0 ? "-" : "+"}#{k.abs})")
        end
        line(io, (1..30).map { |k| k.to_s.rjust(3) }.join + "    *** HISTOGRAMS OF ***")
        hist(io, @r.helix_histogram, "RESIDUES PER ALPHA HELIX")
        hist(io, @r.parallel_histogram, "PARALLEL BRIDGES PER LADDER")
        hist(io, @r.antiparallel_histogram, "ANTIPARALLEL BRIDGES PER LADDER")
        hist(io, @r.sheet_histogram, "LADDERS PER SHEET")
        io << "  #  RESIDUE AA STRUCTURE BP1 BP2  ACC     N-H-->O    O-->H-N    N-H-->O    O-->H-N    TCO  KAPPA ALPHA  PHI   PSI    X-CA   Y-CA   Z-CA\n"
        @r.rows.each { |row| io << format(row) << '\n' }
      end

      private def line(io : IO, text : String) : Nil
        io << text.ljust(127)[0, 127] << ".\n"
      end

      private def count(io : IO, k : Int32, n : Int32, label : String) : Nil
        per = n == 0 ? 0.0 : 100.0 * k / n
        line(io, "#{k.to_s.rjust(5)}#{("%.1f" % per).rjust(5)}   #{label}, SAME NUMBER PER 100 RESIDUES")
      end

      private def hist(io : IO, h : Array(Int32), label : String) : Nil
        line(io, h.map { |v| v.to_s.rjust(3) }.join + "    " + label)
      end

      private def format(r : Row) : String
        String.build do |io|
          io << r.index.to_s.rjust(5)
          if r.chain_break
            io << "        !" << (r.new_chain ? '*' : ' ') << "          " << "   0   0 " << "   0 "
            4.times { io << "0, 0.0".rjust(11) }
            io << "0.000".rjust(8) << " 360.0 360.0 360.0 360.0    0.0    0.0    0.0"
            next
          end
          io << r.number.to_s.rjust(5) << r.insertion_code << (r.chain.empty? ? ' ' : r.chain[0]) << ' ' << r.aa
          io << "  " << r.ss << r.pp << r.turns[0] << r.turns[1] << r.turns[2] << r.bend << r.chirality << r.ladders[0] << r.ladders[1]
          io << r.bp1.to_s.rjust(4) << r.bp2.to_s.rjust(4) << r.sheet << r.acc.to_s.rjust(4) << ' '
          r.hbonds.each { |(off, e)| io << ("#{off},#{"%4.1f" % e}").rjust(11) }
          io << ("%.3f" % r.tco).rjust(8)
          {r.kappa, r.alpha, r.phi, r.psi}.each { |v| io << ("%.1f" % v).rjust(6) }
          {r.ca.x, r.ca.y, r.ca.z}.each { |v| io << ("%.1f" % v).rjust(7) }
        end
      end
    end

    # --- reading ---

    # Reads a classic DSSP file (any version that keeps the fixed
    # columns). Raises `Bio::ParseError` with the line number for a missing
    # table or a row with a bad number.
    def self.read(text : String) : Result
      rows = [] of Row
      header = {} of String => String
      in_table = false
      stats = {} of String => String
      text.each_line.with_index(1) do |raw, n|
        line = raw.rstrip('\r')
        unless in_table
          in_table = line.starts_with?("  #  RESIDUE AA STRUCTURE")
          if line.starts_with?("HEADER")
            header["classification"] = line[10, 40]?.to_s.strip
            header["date"] = line[50, 9]?.to_s.strip
            header["id"] = line[66, 4]?.to_s.strip
          elsif line.starts_with?("COMPND")
            header["title"] = line[10..]?.to_s.sub(/\s*\.\z/, "").strip
          elsif line.includes?("TOTAL NUMBER OF RESIDUES")
            stats["counts"] = line[0, 14]
          elsif line.includes?("ACCESSIBLE SURFACE")
            stats["area"] = line[0, 8].strip
          end
          next
        end
        next if line.size < 38
        fail = ->(m : String) { raise Bio::ParseError.new(m, format: "DSSP", line_number: n.to_i64) }
        r = Row.new
        r.index = line[0, 5].strip.to_i? || fail.call("Invalid residue index")
        if line[13] == '!'
          r.chain_break = true
          r.new_chain = line[14]? == '*'
          rows << r
          next
        end
        r.number = line[5, 5].strip.to_i? || fail.call("Invalid residue number")
        r.insertion_code = line[10]
        r.chain = line[11].to_s.strip
        r.aa = line[13]
        r.ss = line[16]
        r.pp = line[17]? || ' '
        3.times { |k| r.turns[k] = line[18 + k]? || ' ' }
        r.bend = line[21]? || ' '
        r.chirality = line[22]? || ' '
        2.times { |k| r.ladders[k] = line[23 + k]? || ' ' }
        r.bp1 = line[25, 4].strip.to_i? || fail.call("Invalid BP1")
        r.bp2 = line[29, 4].strip.to_i? || fail.call("Invalid BP2")
        r.sheet = line[33]? || ' '
        r.acc = line[34, 4].strip.to_i? || fail.call("Invalid accessibility")
        if line.size >= 136
          4.times do |k|
            f = line[39 + 11 * k, 11].strip
            off, _, e = f.partition(',')
            r.hbonds[k] = {off.to_i? || fail.call("Invalid hydrogen bond #{f.inspect}"), e.strip.to_f? || fail.call("Invalid hydrogen bond #{f.inspect}")}
          end
          r.tco = line[83, 8].strip.to_f? || fail.call("Invalid TCO")
          r.kappa = line[91, 6].strip.to_f? || fail.call("Invalid KAPPA")
          r.alpha = line[97, 6].strip.to_f? || fail.call("Invalid ALPHA")
          r.phi = line[103, 6].strip.to_f? || fail.call("Invalid PHI")
          r.psi = line[109, 6].strip.to_f? || fail.call("Invalid PSI")
          r.ca = Vec3.new(line[115, 7].strip.to_f? || fail.call("Invalid X-CA"), line[122, 7].strip.to_f? || fail.call("Invalid Y-CA"),
            line[129, 7].strip.to_f? || fail.call("Invalid Z-CA"))
        end
        rows << r
      end
      raise Bio::ParseError.new("No DSSP residue table found", format: "DSSP") unless in_table
      result = Result.new(rows, header)
      result.area = stats["area"]?.try(&.to_f?) || 0.0
      result.chains = result.residues.map(&.chain).uniq.size
      result
    end

    # --- assignment ---

    # Assigns secondary structure to *model* of *structure*. Raises
    # `IndexError` for a missing model and `ArgumentError` if the model has
    # no residue with a complete backbone.
    def self.compute(structure : Structure, *, model : Int32 = 0) : Result
      m = structure.models[model]? || raise IndexError.new("Structure #{structure.id} has no model #{model}")
      residues = [] of Residue
      chains = [] of String
      m.each_chain do |chain|
        chain.each_residue do |r|
          next unless r.amino_acid?
          next unless {"N", "CA", "C", "O"}.all? { |a| r.has_atom?(a) }
          residues << r
          chains << chain.id
        end
      end
      raise ArgumentError.new("Model #{model} of #{structure.id} has no amino acid with N, CA, C, and O") if residues.empty?
      result = Engine.new(residues, chains).run
      result.header["id"] = structure.id
      structure.header.each { |k, v| result.header[k] = v if {"classification", "date", "title"}.includes?(k) }
      result
    end

    private enum Flag
      None
      Start
      End
      StartAndEnd
      Middle
    end

    private class Bridge
      property parallel : Bool
      property pairs : Array({Int32, Int32})
      property sheet : Int32 = 0

      def initialize(@parallel : Bool, i : Int32, j : Int32)
        @pairs = [{i, j}]
      end

      def i_first : Int32
        @pairs.first[0]
      end

      def i_last : Int32
        @pairs.last[0]
      end

      def j_min : Int32
        @pairs.min_of(&.[1])
      end

      def j_max : Int32
        @pairs.max_of(&.[1])
      end
    end

    private class Engine
      N_ATOM = 0
      CA     = 1
      C      = 2
      O      = 3

      @n : Int32
      @pos : Array(Array(Vec3))
      @h : Array(Vec3)
      @pro : Array(Bool)
      # 0 none, 1 new chain, 2 gap, before each residue.
      @brk : Array(Int8)
      @nh : Array(Array({Int32, Int32}))
      @co : Array(Array({Int32, Int32}))
      @ss : Array(Char)
      @flags : Array(Array(Flag))
      @partner : Array(Array({Int32, Int32, Bool, Int32}))
      @sheet : Array(Int32)
      @pp : Array(Flag)
      # Residues strictly inside some n-turn.
      @interior : Array(Bool)

      def initialize(@residues : Array(Residue), @chains : Array(String))
        @n = @residues.size
        @pos = @residues.map { |r| [r["N"].coord, r["CA"].coord, r["C"].coord, r["O"].coord] }
        @pro = @residues.map { |r| r.resname == "PRO" }
        @brk = Array(Int8).new(@n, 0_i8)
        @n.times do |i|
          next if i == 0
          @brk[i] = if @chains[i] != @chains[i - 1]
                      1_i8
                    elsif @pos[i - 1][C].distance(@pos[i][N_ATOM]) > 2.5
                      2_i8
                    else
                      0_i8
                    end
        end
        @h = Array.new(@n) do |i|
          if i > 0 && @brk[i] == 0 && !@pro[i]
            d = @pos[i - 1][C] - @pos[i - 1][O]
            @pos[i][N_ATOM] + d.normalize
          else
            @pos[i][N_ATOM]
          end
        end
        @nh = Array.new(@n) { [{-1, 0}, {-1, 0}] }
        @co = Array.new(@n) { [{-1, 0}, {-1, 0}] }
        @ss = Array.new(@n, ' ')
        @flags = Array.new(3) { Array.new(@n, Flag::None) }
        @partner = Array.new(@n) { [] of {Int32, Int32, Bool, Int32} }
        @sheet = Array.new(@n, 0)
        @pp = Array.new(@n, Flag::None)
        @interior = Array.new(@n, false)
      end

      def run : Result
        hbond_energies
        helices_flags
        bridges = ladders
        assign_helices
        bends
        build(bridges)
      end

      # No break between residue *a* and residue *b* (a ≤ b).
      private def no_break(a : Int32, b : Int32) : Bool
        ((a + 1)..b).all? { |k| @brk[k] == 0 }
      end

      private def energy(d : Int32, a : Int32) : Nil
        return if @pro[d]
        h = @h[d]
        nn = @pos[d][N_ATOM]
        c = @pos[a][C]
        o = @pos[a][O]
        ho = h.distance(o)
        hc = h.distance(c)
        nc = nn.distance(c)
        no = nn.distance(o)
        e = if ho < 0.5 || hc < 0.5 || nc < 0.5 || no < 0.5
              -9900
            else
              {(-27888.0 * (1.0 / ho - 1.0 / hc + 1.0 / nc - 1.0 / no)).round.to_i, -9900}.max
            end
        update(@nh[d], a, e)
        update(@co[a], d, e)
      end

      private def update(slots : Array({Int32, Int32}), partner : Int32, e : Int32) : Nil
        if e < slots[0][1]
          slots[1] = slots[0]
          slots[0] = {partner, e}
        elsif e < slots[1][1]
          slots[1] = {partner, e}
        end
      end

      private def hbond_energies : Nil
        tree = KDTree.new(@pos.map { |p| p[CA] })
        tree.pairs(9.0).each do |(i, j)|
          energy(i, j)
          energy(j, i) unless j == i + 1
        end
      end

      # NH(a) donates to CO(b) with an energy under the cutoff.
      private def test_bond(a : Int32, b : Int32) : Bool
        @nh[a].any? { |(p, e)| p == b && e < HBOND_CUTOFF }
      end

      private def helices_flags : Nil
        {3, 4, 5}.each do |stride|
          f = @flags[stride - 3]
          (@n - stride).times do |i|
            next unless no_break(i, i + stride) && test_bond(i + stride, i)
            f[i + stride] = Flag::End
            (i + 1).upto(i + stride - 1) do |j|
              f[j] = Flag::Middle if f[j] == Flag::None
              @interior[j] = true
            end
            f[i] = f[i] == Flag::End ? Flag::StartAndEnd : Flag::Start
          end
        end
      end

      private def helix_start?(stride : Int32, i : Int32) : Bool
        f = @flags[stride - 3][i]
        f.start? || f.start_and_end?
      end

      # Bridges and ladders; sets E and B.
      private def ladders : Array(Bridge)
        bridges = [] of Bridge
        1.upto(@n - 2) do |i|
          next unless no_break(i - 1, i + 1)
          (i + 3).upto(@n - 2) do |j|
            next unless no_break(j - 1, j + 1)
            a, b, c, d, e, f = i - 1, i, i + 1, j - 1, j, j + 1
            parallel = if (test_bond(c, e) && test_bond(e, a)) || (test_bond(f, b) && test_bond(b, d))
                         true
                       elsif (test_bond(c, d) && test_bond(f, a)) || (test_bond(e, b) && test_bond(b, e))
                         false
                       else
                         next
                       end
            extended = bridges.any? do |br|
              li, lj = br.pairs.last
              next false unless br.parallel == parallel && i == li + 1 && no_break(li, i)
              ok = parallel ? j == lj + 1 : j == lj - 1
              next false unless ok && no_break({br.j_min, j}.min, {br.j_max, j}.max)
              br.pairs << {i, j}
              true
            end
            bridges << Bridge.new(parallel, i, j) unless extended
          end
        end
        bridges.sort_by! { |br| {br.i_first, br.pairs.first[1]} }
        merge_bulges(bridges)
        bridges.each do |br|
          if br.pairs.size > 1
            br.i_first.upto(br.i_last) { |k| @ss[k] = 'E' }
            br.j_min.upto(br.j_max) { |k| @ss[k] = 'E' }
          else
            i, j = br.pairs[0]
            @ss[i] = 'B' unless @ss[i] == 'E'
            @ss[j] = 'B' unless @ss[j] == 'E'
          end
        end
        link_sheets(bridges)
        bridges
      end

      private def small(diff : Int32, limit : Int32) : Bool
        diff >= 0 && diff < limit
      end

      private def merge_bulges(bridges : Array(Bridge)) : Nil
        a = 0
        while a < bridges.size
          b = a + 1
          while b < bridges.size
            x = bridges[a]
            y = bridges[b]
            ibi, iei, jbi, jei = x.i_first, x.i_last, x.j_min, x.j_max
            ibj, iej, jbj, jej = y.i_first, y.i_last, y.j_min, y.j_max
            if x.parallel != y.parallel || !no_break({ibi, ibj}.min, {iei, iej}.max) || !no_break({jbi, jbj}.min, {jei, jej}.max) ||
               ibj - iei >= 6 || (iei >= ibj && ibi <= iej)
              b += 1
              next
            end
            bulge = if x.parallel
                      (small(jbj - jei, 6) && ibj - iei < 3) || small(jbj - jei, 3)
                    else
                      (small(jbi - jej, 6) && ibj - iei < 3) || small(jbi - jej, 3)
                    end
            if bulge
              x.pairs.concat(y.pairs)
              bridges.delete_at(b)
            else
              b += 1
            end
          end
          a += 1
        end
      end

      private def overlap?(a1 : Int32, a2 : Int32, b1 : Int32, b2 : Int32) : Bool
        a1 <= b2 && b1 <= a2
      end

      # Groups ladders into sheets (ladders sharing a residue), numbers
      # sheets by their first ladder and ladders sheet by sheet, and gives
      # each residue up to two partners.
      private def link_sheets(bridges : Array(Bridge)) : Nil
        sheet = 0
        bridges.each_with_index do |br, k|
          next unless br.sheet == 0
          sheet += 1
          br.sheet = sheet
          queue = [k]
          until queue.empty?
            x = bridges[queue.shift]
            bridges.each_with_index do |y, yk|
              next if y.sheet != 0
              if overlap?(x.i_first, x.i_last, y.i_first, y.i_last) || overlap?(x.i_first, x.i_last, y.j_min, y.j_max) ||
                 overlap?(x.j_min, x.j_max, y.i_first, y.i_last) || overlap?(x.j_min, x.j_max, y.j_min, y.j_max)
                y.sheet = sheet
                queue << yk
              end
            end
          end
        end
        bridges.each do |br|
          br.i_first.upto(br.i_last) { |k| @sheet[k] = br.sheet }
          br.j_min.upto(br.j_max) { |k| @sheet[k] = br.sheet }
        end
        ladder = 0
        1.upto(sheet) do |sh|
          bridges.each do |br|
            next unless br.sheet == sh
            # Each strand of a ladder takes one slot for all its residues:
            # the second if any of them already has a first partner.
            [br.pairs.map(&.[0]), br.pairs.map(&.[1])].each_with_index do |side, which|
              slot = side.any? { |r| !@partner[r].empty? } ? 1 : 0
              br.pairs.each do |pair|
                r = pair[which]
                other = pair[1 - which]
                @partner[r] << {other, ladder, br.parallel, slot} if @partner[r].none? { |x| x[3] == slot }
              end
            end
            ladder += 1
          end
        end
      end

      private def assign_helices : Nil
        # H overrides everything; G and I only where nothing else is set.
        {4, 3, 5}.each do |stride|
          letter = {3 => 'G', 4 => 'H', 5 => 'I'}[stride]
          1.upto(@n - stride - 1) do |i|
            next unless helix_start?(stride, i) && helix_start?(stride, i - 1)
            run = i...(i + stride)
            # A 3-10 or pi run is marked only where every residue is still a
            # loop (not, for instance, the end of an alpha helix).
            next unless stride == 4 || run.all? { |k| @ss[k] == ' ' }
            run.each { |k| @ss[k] = letter }
          end
        end
        # B and E give way to H only through the loop above; T next.
        @n.times do |i|
          next unless @ss[i] == ' '
          @ss[i] = 'T' if @interior[i]
        end
        polyproline
      end

      PP_PHI    = -75.0
      PP_PSI    = 145.0
      PP_WINDOW =  29.0

      # DSSP 4's polyproline II helix: three consecutive residues with
      # phi and psi within 29 degrees of (-75, 145). Marks the residues
      # that are still loops after the turns.
      private def polyproline : Nil
        inside = Array.new(@n) do |i|
          next false unless i > 0 && i + 1 < @n && @brk[i] == 0 && @brk[i + 1] == 0
          phi = dihedral(@pos[i - 1][C], @pos[i][N_ATOM], @pos[i][CA], @pos[i][C])
          psi = dihedral(@pos[i][N_ATOM], @pos[i][CA], @pos[i][C], @pos[i + 1][N_ATOM])
          (phi - PP_PHI).abs < PP_WINDOW && (psi - PP_PSI).abs < PP_WINDOW
        end
        @pp = Array.new(@n, Flag::None)
        (@n - 2).times do |i|
          next unless inside[i] && inside[i + 1] && inside[i + 2] && no_break(i, i + 2)
          @pp[i + 2] = Flag::End
          @pp[i + 1] = Flag::Middle if @pp[i + 1] == Flag::None
          @pp[i] = @pp[i] == Flag::End ? Flag::StartAndEnd : Flag::Start
        end
        @n.times { |i| @ss[i] = 'P' if @pp[i] != Flag::None && @ss[i] == ' ' }
      end

      private def cos_angle(p1 : Vec3, p2 : Vec3, p3 : Vec3, p4 : Vec3) : Float64
        u = p1 - p2
        v = p3 - p4
        d = u.norm * v.norm
        d == 0 ? 0.0 : u.dot(v) / d
      end

      @kappa = [] of Float64

      private def bends : Nil
        @kappa = Array.new(@n, 360.0)
        2.upto(@n - 3) do |i|
          next unless no_break(i - 2, i + 2)
          ck = cos_angle(@pos[i][CA], @pos[i - 2][CA], @pos[i + 2][CA], @pos[i][CA]).clamp(-1.0, 1.0)
          @kappa[i] = Math.atan2(Math.sqrt(1 - ck * ck), ck) * 180 / Math::PI
          @ss[i] = 'S' if @kappa[i] > 70 && @ss[i] == ' '
        end
      end

      private def deg(f : Float64) : Float64
        f * 180.0 / Math::PI
      end

      private def dihedral(a : Vec3, b : Vec3, c : Vec3, d : Vec3) : Float64
        deg(Vec3.dihedral(a, b, c, d))
      rescue ArgumentError
        360.0
      end

      # Radii DSSP uses for accessibility.
      private def radius(atom : Atom, backbone : Bool) : Float64
        case atom.name
        when "N"  then 1.65
        when "CA" then 1.87
        when "C"  then 1.76
        when "O"  then 1.40
        else           1.80
        end
      end

      private def accessibility : Array(Float64)
        probe = 1.4
        centers = [] of Vec3
        radii = [] of Float64
        owner = [] of Int32
        @residues.each_with_index do |res, i|
          res.atoms.each do |atom|
            # Every alternate location counts as an atom, as DSSP does.
            (atom.is_a?(DisorderedAtom) ? atom.children.values : [atom]).each do |a|
              next if a.element == "H" || a.element == "D"
              centers << a.coord
              radii << radius(a, true) + probe
              owner << i
            end
          end
        end
        tree = KDTree.new(centers)
        unit = SASA.sphere_points(200)
        area = Array.new(@n, 0.0)
        centers.each_with_index do |c, k|
          r = radii[k]
          near = [] of Int32
          tree.each_within(c, r + 1.87 + 1.8 + 2 * probe) do |o|
            near << o if o != k && c.distance(centers[o]) < r + radii[o]
          end
          open = 0
          unit.each do |u|
            p = c + u * r
            open += 1 unless near.any? { |o| p.distance2(centers[o]) < radii[o] * radii[o] }
          end
          area[owner[k]] += open.to_f / unit.size * 4 * Math::PI * r * r
        end
        area
      end

      private def build(bridges : Array(Bridge)) : Result
        acc = accessibility
        cys_label = disulfide_labels
        rows = [] of Row
        line_index = Array.new(@n, 0)
        k = 0
        @n.times do |i|
          if i > 0 && @brk[i] != 0
            k += 1
            br = Row.new
            br.index = k
            br.chain_break = true
            br.new_chain = @brk[i] == 1
            rows << br
          end
          k += 1
          line_index[i] = k
        end
        @n.times do |i|
          res = @residues[i]
          row = Row.new
          row.index = line_index[i]
          row.number = res.seq_number
          row.insertion_code = res.insertion_code
          row.chain = @chains[i]
          row.aa = res.resname == "CYS" ? (cys_label[i]? || 'C') : res.one_letter
          row.ss = @ss[i]
          row.pp = case @pp[i]
                   in .start?         then '>'
                   in .end?           then '<'
                   in .start_and_end? then 'X'
                   in .middle?        then 'P'
                   in .none?          then ' '
                   end
          3.times do |s|
            row.turns[s] = case @flags[s][i]
                           in .start?         then '>'
                           in .end?           then '<'
                           in .start_and_end? then 'X'
                           in .middle?        then ('3'.ord + s).chr
                           in .none?          then ' '
                           end
          end
          row.bend = @kappa[i] > 70 && @kappa[i] != 360.0 ? 'S' : ' '
          if i >= 1 && i + 2 < @n && no_break(i - 1, i + 2)
            row.alpha = dihedral(@pos[i - 1][CA], @pos[i][CA], @pos[i + 1][CA], @pos[i + 2][CA])
            row.chirality = row.alpha < 0 ? '-' : '+'
          end
          row.kappa = @kappa[i]
          if i > 0 && @brk[i] == 0
            row.tco = cos_angle(@pos[i][C], @pos[i][O], @pos[i - 1][C], @pos[i - 1][O])
            row.phi = dihedral(@pos[i - 1][C], @pos[i][N_ATOM], @pos[i][CA], @pos[i][C])
          end
          if i + 1 < @n && @brk[i + 1] == 0
            row.psi = dihedral(@pos[i][N_ATOM], @pos[i][CA], @pos[i][C], @pos[i + 1][N_ATOM])
          end
          @partner[i].each do |(p, ladder, parallel, slot)|
            letter = ('A'.ord + ladder % 26).chr
            row.ladders[slot] = parallel ? letter.downcase : letter
            slot == 0 ? (row.bp1 = line_index[p]) : (row.bp2 = line_index[p])
          end
          row.sheet = @sheet[i] == 0 ? ' ' : ('A'.ord + (@sheet[i] - 1) % 26).chr
          row.acc = acc[i].round.to_i
          [{@nh[i][0], 0}, {@co[i][0], 1}, {@nh[i][1], 2}, {@co[i][1], 3}].each do |((p, e), slot)|
            row.hbonds[slot] = p < 0 ? {0, 0.0} : {line_index[p] - line_index[i], e / 1000.0}
          end
          row.ca = @pos[i][CA]
          rows << row
        end
        rows.sort_by!(&.index)
        result = Result.new(rows)
        result.area = acc.sum
        result.chains = @chains.uniq.size
        result.ss_bridges = disulfides
        statistics(result, bridges)
        result
      end

      private def sulfur(i : Int32) : Vec3?
        r = @residues[i]
        return unless r.resname == "CYS"
        r["SG"]?.try(&.coord)
      end

      private def disulfide_pairs : Array({Int32, Int32})
        pairs = [] of {Int32, Int32}
        @n.times do |i|
          (i + 1).upto(@n - 1) do |j|
            a = sulfur(i) || next
            b = sulfur(j) || next
            pairs << {i, j} if a.distance(b) < 3.0
          end
        end
        pairs
      end

      # DSSP writes bonded cysteines as lowercase letters, one letter per
      # bonded pair, in order of the first residue of the pair.
      private def disulfide_labels : Hash(Int32, Char)
        labels = {} of Int32 => Char
        disulfide_pairs.sort_by { |(i, _)| i }.each_with_index do |(i, j), k|
          c = ('a'.ord + k % 26).chr
          labels[i] = c
          labels[j] = c
        end
        labels
      end

      private def disulfides : {Int32, Int32, Int32}
        pairs = disulfide_pairs
        intra = pairs.count { |(i, j)| @chains[i] == @chains[j] }
        {pairs.size, intra, pairs.size - intra}
      end

      private def statistics(result : Result, bridges : Array(Bridge)) : Nil
        @n.times do |i|
          @co[i].each do |(p, e)|
            next unless p >= 0 && e < HBOND_CUTOFF
            result.hbonds_total += 1
            k = p - i
            result.hbond_offsets[k + 5] += 1 if k.abs <= 5
          end
        end
        sheets = Hash(Int32, Int32).new(0)
        strands = Set(Int32).new
        bridges.each do |br|
          bin = {br.pairs.size, 30}.min - 1
          if br.parallel
            result.hbonds_parallel += br.pairs.size + 1
            result.parallel_histogram[bin] += 1
          else
            result.hbonds_antiparallel += br.pairs.size + 1
            result.antiparallel_histogram[bin] += 1
          end
          sheets[br.sheet] += 1
          strands.add(br.sheet) if br.pairs.size > 1
        end
        # A sheet made only of isolated bridges is not a sheet.
        sheets.each { |sheet, c| result.sheet_histogram[{c, 30}.min - 1] += 1 if strands.includes?(sheet) }
        run = 0
        (@n + 1).times do |i|
          if i < @n && @ss[i] == 'H'
            run += 1
          else
            result.helix_histogram[{run, 30}.min - 1] += 1 if run > 0
            run = 0
          end
        end
      end
    end
  end
end
