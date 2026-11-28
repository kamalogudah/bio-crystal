require "./entities"
require "../errors"
require "../db/pdb"

module Bio::Structure
  # Reads and writes the PDB flat-file format as an SMCRA `Structure`.
  #
  # ```
  # s = Bio::Structure::PDBFile.read(File.read("1crn.pdb"))
  # s[0]["A"][1]["CA"].coord
  # Bio::Structure::PDBFile.write(s, io)
  # ```
  #
  # ## What is read
  #
  # `HEADER` (ID, classification, date), `TITLE`, `EXPDTA`, `REMARK 2`
  # resolution, `REMARK 350` biological assemblies (`Structure#assemblies`),
  # `SEQRES` (`Structure#seqres`), `CRYST1`, `MODEL`/`ENDMDL`, `ATOM`, `HETATM`, and
  # `ANISOU`.
  # Serial and residue numbers may be hybrid-36. Other records are ignored.
  #
  # Alternate locations become `DisorderedAtom`s; residues sharing an ID but
  # not a name become `DisorderedResidue`s. HETATM residues get hetero field
  # `"W"` (water: `HOH`, `WAT`, `H2O`, `DOD`) or `"H_NAME"`. Without `MODEL`
  # records there is one model with id 0.
  #
  # A malformed `ATOM`/`HETATM`/`MODEL`/`CRYST1` line, or an atom that repeats
  # an atom of its residue without alternate locations, raises
  # `Bio::ParseError` with the line number.
  #
  # ## What is written
  #
  # Records in the same columns, `TER` after each chain's last polymer
  # residue, `ANISOU` for atoms that have it, and `CRYST1` when the structure
  # has a cell. All alternate locations are written. Chain IDs must be one
  # character (`ArgumentError` otherwise: write mmCIF). Serial numbers are
  # renumbered from 1 unless `preserve_serials`; numbers beyond the fixed
  # columns are written hybrid-36.
  module PDBFile
    WATER_NAMES = %w[HOH WAT H2O DOD]

    def self.read(text : String, *, id : String? = nil) : Structure
      read(IO::Memory.new(text), id: id)
    end

    def self.read(io : ::IO, *, id : String? = nil) : Structure
      Reader.new(id).run(io)
    end

    def self.read_file(path : Path | String, *, id : String? = nil) : Structure
      File.open(path) { |f| read(f, id: id || File.basename(path.to_s).sub(/\.[^.]*\z/, "")) }
    end

    def self.write(structure : Structure, io : ::IO, *, preserve_serials : Bool = false, model_numbers : Bool? = nil) : Nil
      Writer.new(io, preserve_serials).run(structure, model_numbers)
    end

    def self.to_s(structure : Structure, **options) : String
      String.build { |io| write(structure, io, **options) }
    end

    private class Reader
      def initialize(@given_id : String?)
        @structure_id = @given_id || ""
        @header = {} of String => String
        @title = ""
        @method = ""
      end

      def run(io : ::IO) : Structure
        models = [] of Model
        model : Model? = nil
        chains = {} of String => Chain
        last_atom : Atom? = nil
        implicit = false
        cell : Cell? = nil
        remark350 = [] of {Int64, String}
        seqres = {} of String => Array(String)
        line_number = 0_i64
        io.each_line do |raw|
          line_number += 1
          line = raw.rstrip('\r')
          next if line.size < 6
          case line[0, 6]
          when "HEADER"
            header(line)
          when "TITLE "
            @title += (@title.empty? ? "" : " ") + line[10..]?.to_s.strip
          when "EXPDTA"
            @method += (@method.empty? ? "" : " ") + line[10..]?.to_s.strip
          when "REMARK"
            if line[7, 3]? == "  2" && (m = line.match(/RESOLUTION\.\s+([\d.]+)\s+ANGSTROM/))
              @header["resolution"] = m[1]
            elsif line[7, 3]? == "350"
              remark350 << {line_number, line}
            end
          when "SEQRES"
            field = line.size > 19 ? line[19, {51, line.size - 19}.min] : ""
            (seqres[line[11, 1]? || " "] ||= [] of String).concat(field.split)
          when "CRYST1"
            cell = parse_cell(line, line_number)
          when "MODEL "
            serial = Bio::PDB::Hybrid36.decode?(line[10, 4]? || "", 4) || fail(line_number, "Invalid MODEL serial number")
            fail(line_number, "MODEL inside a model") if model && !implicit
            model = Model.new(models.size, serial)
            models << model
            chains = {} of String => Chain
            implicit = false
          when "ENDMDL"
            model = nil
            chains = {} of String => Chain
          when "ATOM  ", "HETATM"
            unless model
              model = Model.new(models.size)
              models << model
              chains = {} of String => Chain
              implicit = true
            end
            last_atom = atom_line(line, line_number, model, chains)
          when "ANISOU"
            if a = last_atom
              anisou_line(line, line_number, a)
            end
          end
        end
        # A file with ATOM records after ENDMDL of an implicit model is
        # not a concern; an empty file yields an empty structure.
        s = Structure.new(@structure_id)
        s.cell = cell
        s.assemblies = Assembly.parse_pdb(remark350)
        s.seqres = seqres
        @header["title"] = @title unless @title.empty?
        @header["method"] = @method unless @method.empty?
        s.header = @header
        models.each { |m| s.add(m) }
        s
      end

      private def fail(line_number : Int64, message : String) : NoReturn
        raise Bio::ParseError.new(message, format: "PDB", line_number: line_number)
      end

      private def header(line : String) : Nil
        class_text = line[10, 40]?.to_s.strip
        @header["classification"] = class_text unless class_text.empty?
        date = line[50, 9]?.to_s.strip
        @header["date"] = date unless date.empty?
        code = line[62, 4]?.to_s.strip
        unless code.empty?
          @header["id"] = code
          @structure_id = code if @given_id.nil?
        end
      end

      private def parse_cell(line : String, ln : Int64) : Cell
        f = ->(from : Int32, to : Int32) {
          (line[from, to - from]? || "").strip.to_f? || fail(ln, "Invalid CRYST1 field at columns #{from + 1}-#{to}")
        }
        sg = (line[55, 11]? || "").strip
        z = (line[66, 4]? || "").strip.to_i? || 1
        Cell.new(f.call(6, 15), f.call(15, 24), f.call(24, 33), f.call(33, 40), f.call(40, 47), f.call(47, 54),
          sg.empty? ? "P 1" : sg, z)
      end

      private def atom_line(line : String, ln : Int64, model : Model, chains : Hash(String, Chain)) : Atom
        fail(ln, "ATOM record shorter than 54 columns") if line.size < 54
        hetero = line[0] == 'H'
        serial = Bio::PDB::Hybrid36.decode?(line[6, 5], 5) || fail(ln, "Invalid atom serial number")
        raw_name = line[12, 4]
        altloc = line[16]
        resname = line[17, 3].strip
        chain_id = line[21, 1].strip
        resseq = Bio::PDB::Hybrid36.decode?(line[22, 4], 4) || fail(ln, "Invalid residue sequence number")
        icode = line[26]? || ' '
        x = line[30, 8].strip.to_f? || fail(ln, "Invalid x coordinate")
        y = line[38, 8].strip.to_f? || fail(ln, "Invalid y coordinate")
        z = line[46, 8].strip.to_f? || fail(ln, "Invalid z coordinate")
        occ = line.size >= 60 ? (line[54, 6].strip.empty? ? 1.0 : (line[54, 6].strip.to_f? || fail(ln, "Invalid occupancy"))) : 1.0
        bf = line.size >= 66 ? (line[60, 6].strip.empty? ? 0.0 : (line[60, 6].strip.to_f? || fail(ln, "Invalid temperature factor"))) : 0.0
        segid = (line[72, 4]? || "").strip
        element = (line[76, 2]? || "").strip
        element = Atom.guess_element(raw_name) if element.empty?
        charge = (line[78, 2]? || "").strip.presence
        het_field = if !hetero
                      " "
                    elsif WATER_NAMES.includes?(resname)
                      "W"
                    else
                      "H_#{resname}"
                    end
        atom = Atom.new(raw_name.strip, Vec3.new(x, y, z), bfactor: bf, occupancy: occ, altloc: altloc,
          serial: serial, element: element.capitalize, charge: charge)
        atom.hetero = hetero
        chain = chains[chain_id]? || begin
          c = Chain.new(chain_id)
          model.add(c)
          chains[chain_id] = c
          c
        end
        rid = {het_field, resseq, icode}
        residue = residue_for(chain, rid, resname, segid)
        begin
          residue.add(atom)
        rescue ex : ArgumentError
          fail(ln, ex.message || "Duplicate atom")
        end
        atom
      end

      private def residue_for(chain : Chain, rid : ResidueId, resname : String, segid : String) : Residue
        existing = chain[rid]?
        if existing.nil?
          return chain.add(Residue.new(rid, resname, segid))
        end
        if existing.is_a?(DisorderedResidue)
          return existing.children[resname]? || begin
            r = Residue.new(rid, resname, segid)
            existing.add(r)
            r
          end
        end
        return existing if existing.resname == resname
        r = Residue.new(rid, resname, segid)
        chain.add(r)
        r
      end

      private def anisou_line(line : String, ln : Int64, atom : Atom) : Nil
        return if line.size < 70
        serial = Bio::PDB::Hybrid36.decode?(line[6, 5], 5)
        return unless serial == atom.serial
        values = [28, 35, 42, 49, 56, 63].map do |c|
          (line[c, 7]? || "").strip.to_i?.try { |v| v / 10000.0 } || fail(ln, "Invalid ANISOU value at column #{c + 1}")
        end
        # Applies to the alternate location the line names.
        target = atom
        if atom.is_a?(DisorderedAtom)
          target = atom.children[line[16]]? || atom.selected
        end
        target.anisou = values
      end
    end

    private class Writer
      def initialize(@io : ::IO, @preserve : Bool)
        @serial = 0
      end

      def run(s : Structure, model_numbers : Bool?) : Nil
        if id = s.id.presence
          cls = s.header["classification"]? || ""
          date = s.header["date"]? || ""
          @io << "HEADER    " << cls.ljust(40)[0, 40] << date.ljust(12)[0, 12] << id[0, 4].ljust(4) << '\n' if id.size <= 4
        end
        if t = s.header["title"]?
          lines = wrap(t, 60)
          lines.each_with_index do |l, i|
            @io << "TITLE   " << (i == 0 ? "  " : (i + 1).to_s.rjust(2)) << ' ' << l << '\n'
          end
        end
        if m = s.header["method"]?
          @io << "EXPDTA    " << m << '\n'
        end
        if c = s.cell
          @io << "CRYST1" << f(c.a, 9, 3) << f(c.b, 9, 3) << f(c.c, 9, 3) << f(c.alpha, 7, 2) << f(c.beta, 7, 2) << f(c.gamma, 7, 2)
          @io << ' ' << c.space_group.ljust(11)[0, 11] << c.z.to_s.rjust(4) << '\n'
        end
        number = model_numbers.nil? ? s.models.size > 1 : model_numbers
        s.models.each do |model|
          @serial = 0
          @io << "MODEL     " << model.serial.to_s.rjust(4) << '\n' if number
          model.chains.each { |ch| write_chain(ch) }
          @io << "ENDMDL\n" if number
        end
        @io << "END\n"
      end

      private def wrap(text : String, width : Int32) : Array(String)
        lines = [] of String
        cur = ""
        text.split(' ').each do |w|
          if cur.empty?
            cur = w
          elsif cur.size + 1 + w.size <= width
            cur += " " + w
          else
            lines << cur
            cur = w
          end
        end
        lines << cur unless cur.empty?
        lines
      end

      private def f(v : Float64, width : Int32, places : Int32) : String
        sprintf("%#{width}.#{places}f", v)
      end

      private def write_chain(chain : Chain) : Nil
        if chain.id.size > 1
          raise ArgumentError.new("Chain ID #{chain.id.inspect} does not fit the PDB format's single column; write mmCIF")
        end
        last_polymer = chain.residues.rindex { |r| !r.hetero? }
        chain.residues.each_with_index do |r, index|
          children = r.is_a?(DisorderedResidue) ? r.children.values : [r.as(Residue)]
          children.each do |rr|
            rr.atoms.each do |a|
              if a.is_a?(DisorderedAtom)
                a.children.each_value { |x| write_atom(x, rr, chain.id) }
              else
                write_atom(a, rr, chain.id)
              end
            end
          end
          write_ter(chain, r) if index == last_polymer
        end
      end

      private def write_ter(chain : Chain, l : Residue) : Nil
        @serial = (@preserve ? chain.atoms(true).select { |a| !a.hetero }.last?.try(&.serial) || @serial : @serial) + 1
        sel = l.is_a?(DisorderedResidue) ? l.selected : l
        @io << "TER   " << Bio::PDB::Hybrid36.encode(@serial, 5) << "      " << sel.resname.rjust(3) << ' '
        @io << chain.id << Bio::PDB::Hybrid36.encode(sel.seq_number, 4) << l.insertion_code << '\n'
      end

      private def write_atom(a : Atom, r : Residue, chain_id : String) : Nil
        serial = @preserve ? a.serial : (@serial += 1)
        @serial = serial if @preserve
        @io << (a.hetero || r.hetero? ? "HETATM" : "ATOM  ")
        @io << Bio::PDB::Hybrid36.encode(serial, 5) << ' ' << a.fullname << a.altloc << r.resname.rjust(3) << ' ' << chain_id
        @io << Bio::PDB::Hybrid36.encode(r.seq_number, 4) << r.insertion_code << "   "
        c = a.coord
        @io << f(c.x, 8, 3) << f(c.y, 8, 3) << f(c.z, 8, 3) << f(a.occupancy, 6, 2) << f(a.bfactor, 6, 2)
        @io << "      " << r.segid.ljust(4)[0, 4] << a.element.upcase.rjust(2)
        ch = a.charge
        @io << (ch ? ch.rjust(2) : "  ")
        @io << '\n'
        if u = a.anisou
          @io << "ANISOU" << Bio::PDB::Hybrid36.encode(serial, 5) << ' ' << a.fullname << a.altloc << r.resname.rjust(3) << ' ' << chain_id
          @io << Bio::PDB::Hybrid36.encode(r.seq_number, 4) << r.insertion_code << ' '
          u.each { |v| @io << (v * 10000).round.to_i.to_s.rjust(7) }
          @io << "      " << r.segid.ljust(4)[0, 4] << a.element.upcase.rjust(2) << (ch ? ch.rjust(2) : "  ") << '\n'
        end
      end
    end
  end
end
