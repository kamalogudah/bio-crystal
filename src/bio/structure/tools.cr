require "file_utils"
require "./entities"
require "./pdb_file"
require "../command"

module Bio::Structure
  # Wrappers for external secondary-structure and accessibility programs.
  # The core never needs them: each wrapper has a pure parser for the
  # program's output (usable on saved output) and a `run` that writes the
  # structure to a temporary directory, calls the program through
  # `Bio::Command`, and parses the result. A missing program raises
  # `Bio::CommandError`.
  module Tools
    # Writes *structure* (first model only, one-character chain IDs) as PDB
    # into a fresh temporary directory and yields `{dir, path}`; the
    # directory is removed afterwards.
    def self.with_pdb_file(structure : Structure, & : String, String -> T) : T forall T
      dir = File.join(Dir.tempdir, "bio-crystal-#{Random::Secure.hex(8)}")
      Dir.mkdir(dir, 0o700)
      begin
        path = File.join(dir, "input.pdb")
        File.open(path, "w") do |io|
          model = structure.models.first? || raise ArgumentError.new("The structure has no model")
          sub = Structure.new(structure.id)
          sub.cell = structure.cell
          sub.add(model.copy)
          PDBFile.write(sub, io, preserve_serials: false, model_numbers: false)
        end
        yield dir, path
      ensure
        FileUtils.rm_rf(dir) if Dir.exists?(dir)
      end
    end
  end

  # DSSP secondary structure and accessibility.
  #
  # ```
  # table = Bio::Structure::DSSP.run(structure)             # needs `mkdssp`
  # table = Bio::Structure::DSSP.parse(File.read("x.dssp")) # saved output
  # e = table[{"A", {" ", 5, ' '}}]
  # e.ss # => 'H'    e.acc  # => 74    e.relative_acc # => 0.41
  # ```
  #
  # `ss` is the DSSP code (`H G I E B T S`, `-` for none). A lower-case amino
  # acid letter in DSSP output marks a disulphide-bonded cysteine and reads
  # as `C`. Chain-break lines (`!`) are skipped. `phi`/`psi` of 360.0 (the
  # undefined value) are `nil`.
  #
  # `run` calls `command` with `{in}` and `{out}` replaced by a temporary PDB
  # input and an output path; the default `["mkdssp", "{in}", "{out}"]` suits
  # mkdssp's two-argument form. Installations needing other options pass
  # their own `command`.
  module DSSP
    # Maximum solvent accessibility per residue type (Å²), the theoretical
    # values of Tien et al. (2013), for `Entry#relative_acc`.
    MAX_ASA = {
      "ALA" => 129.0, "ARG" => 274.0, "ASN" => 195.0, "ASP" => 193.0, "CYS" => 167.0, "GLN" => 225.0,
      "GLU" => 223.0, "GLY" => 104.0, "HIS" => 224.0, "ILE" => 197.0, "LEU" => 201.0, "LYS" => 236.0,
      "MET" => 224.0, "PHE" => 240.0, "PRO" => 159.0, "SER" => 155.0, "THR" => 172.0, "TRP" => 285.0,
      "TYR" => 263.0, "VAL" => 174.0,
    }

    record Entry, index : Int32, aa : Char, ss : Char, bp1 : Int32, bp2 : Int32, acc : Int32,
      phi : Float64?, psi : Float64? do
      # The accessibility as a fraction of the residue type's maximum, or
      # `nil` for an unknown residue letter.
      def relative_acc : Float64?
        name = Bio::Structure.aa_three(aa) || return
        max = MAX_ASA[name]? || return
        acc / max
      end
    end

    alias Key = {String, ResidueId}

    def self.run(structure : Structure, *, command : Array(String) = ["mkdssp", "{in}", "{out}"], timeout : Time::Span = 5.minutes) : Hash(Key, Entry)
      Tools.with_pdb_file(structure) do |dir, input|
        output = File.join(dir, "output.dssp")
        args = command.map(&.gsub("{in}", input).gsub("{out}", output))
        Bio::Command.run(args, chdir: dir, timeout: timeout)
        raise Bio::ParseError.new("DSSP wrote no output file", format: "DSSP") unless File.file?(output)
        parse(File.read(output))
      end
    end

    # Parses classic DSSP output. Raises `Bio::ParseError` if the table header
    # is missing or a data line is malformed.
    def self.parse(text : String) : Hash(Key, Entry)
      result = {} of Key => Entry
      in_table = false
      text.each_line.with_index(1) do |line, n|
        if !in_table
          in_table = line.starts_with?("  #  RESIDUE AA STRUCTURE")
          next
        end
        next if line.size < 38 || line[13] == '!'
        fail = ->(m : String) { raise Bio::ParseError.new(m, format: "DSSP", line_number: n.to_i64) }
        index = line[0, 5].strip.to_i? || fail.call("Invalid residue index")
        seq = line[5, 5].strip.to_i? || fail.call("Invalid residue number")
        icode = line[10]
        chain = line[11].to_s.strip
        aa = line[13]
        aa = 'C' if aa.lowercase?
        ss = line[16] == ' ' ? '-' : line[16]
        bp1 = line[25, 4].strip.to_i? || 0
        bp2 = line[29, 4].strip.to_i? || 0
        acc = line[34, 4].strip.to_i? || fail.call("Invalid accessibility")
        phi = line.size >= 109 ? line[103, 6].strip.to_f? : nil
        psi = line.size >= 115 ? line[109, 6].strip.to_f? : nil
        phi = nil if phi == 360.0
        psi = nil if psi == 360.0
        result[{chain, {" ", seq, icode}}] = Entry.new(index, aa, ss, bp1, bp2, acc, phi, psi)
      end
      raise Bio::ParseError.new("No DSSP residue table found", format: "DSSP") unless in_table
      result
    end
  end

  # NACCESS accessible surface (`.rsa`) results.
  #
  # `run` calls `naccess input.pdb` (override with `command`, `{in}` for the
  # input path) in a temporary directory and reads the `.rsa` file it writes.
  # `parse` reads the per-residue `RES` lines: absolute and relative
  # accessibility for all atoms, total side chain, main chain, non-polar
  # and polar atoms.
  module NACCESS
    record Entry, resname : String, all_abs : Float64, all_rel : Float64, side_abs : Float64, side_rel : Float64,
      main_abs : Float64, main_rel : Float64, nonpolar_abs : Float64, nonpolar_rel : Float64,
      polar_abs : Float64, polar_rel : Float64

    alias Key = {String, ResidueId}

    def self.run(structure : Structure, *, command : Array(String) = ["naccess", "{in}"], timeout : Time::Span = 5.minutes) : Hash(Key, Entry)
      Tools.with_pdb_file(structure) do |dir, input|
        Bio::Command.run(command.map(&.gsub("{in}", input)), chdir: dir, timeout: timeout)
        rsa = File.join(dir, "input.rsa")
        raise Bio::ParseError.new("NACCESS wrote no .rsa file", format: "NACCESS") unless File.file?(rsa)
        parse(File.read(rsa))
      end
    end

    def self.parse(text : String) : Hash(Key, Entry)
      result = {} of Key => Entry
      text.each_line.with_index(1) do |line, n|
        next unless line.starts_with?("RES ")
        fail = ->(m : String) { raise Bio::ParseError.new(m, format: "NACCESS", line_number: n.to_i64) }
        fail.call("RES line too short") if line.size < 20
        resname = line[4, 3].strip
        chain = line[8, 1].strip
        seq_field = line[9, 5].strip
        m = seq_field.match(/\A(-?\d+)([A-Za-z]?)\z/) || fail.call("Invalid residue number #{seq_field.inspect}")
        values = line[14..].split.map { |v| v.to_f? || fail.call("Invalid value #{v.inspect}") }
        fail.call("Expected 10 values, found #{values.size}") if values.size < 10
        icode = m[2].empty? ? ' ' : m[2][0]
        result[{chain, {" ", m[1].to_i, icode}}] = Entry.new(resname, *{values[0], values[1], values[2], values[3], values[4],
                                                                        values[5], values[6], values[7], values[8], values[9]})
      end
      raise Bio::ParseError.new("No NACCESS RES lines found", format: "NACCESS") if result.empty?
      result
    end
  end

  # P-SEA secondary structure assignment from CA positions.
  #
  # `run` calls `psea input.pdb` (override with `command`) and reads the
  # `.sea` file; `parse` reads its FASTA-like block: a header starting with
  # `>p-sea`, then the assignment letters `a` (α-helix), `b` (β-strand), `c`
  # (coil), one per residue. Whitespace in the block is ignored. The result is
  # one letter per residue in file order; unexpected letters raise
  # `Bio::ParseError`.
  module PSEA
    def self.run(structure : Structure, *, command : Array(String) = ["psea", "{in}"], timeout : Time::Span = 5.minutes) : String
      Tools.with_pdb_file(structure) do |dir, input|
        Bio::Command.run(command.map(&.gsub("{in}", input)), chdir: dir, timeout: timeout)
        sea = File.join(dir, "input.sea")
        raise Bio::ParseError.new("PSEA wrote no .sea file", format: "PSEA") unless File.file?(sea)
        parse(File.read(sea))
      end
    end

    def self.parse(text : String) : String
      started = false
      ss = String::Builder.new
      text.each_line.with_index(1) do |line, n|
        if line.starts_with?('>')
          break if started
          started = line.downcase.starts_with?(">p-sea")
          next
        end
        next unless started
        line.each_char do |c|
          next if c.ascii_whitespace?
          unless c == 'a' || c == 'b' || c == 'c'
            raise Bio::ParseError.new("Unexpected assignment #{c.inspect}", format: "PSEA", line_number: n.to_i64)
          end
          ss << c
        end
      end
      raise Bio::ParseError.new("No >p-sea block found", format: "PSEA") unless started
      ss.to_s
    end
  end

  # :nodoc:
  def self.aa_three(code : Char) : String?
    AMINO_ACIDS.each { |name, c| return name if c == code && name.size == 3 && name != "MSE" && name != "UNK" && name != "ASX" && name != "GLX" }
    nil
  end
end
