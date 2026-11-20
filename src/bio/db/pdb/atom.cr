require "./record"
require "./coordinate"

module Bio
  class PDB
    # Hybrid-36 numbers: the PDB convention for atom serial numbers above
    # 99999 and residue numbers above 9999 in fixed-width columns. Decimal
    # up to the width's limit, then base 36 with an uppercase first digit
    # (`A0000` is 100000 in five columns), then with a lowercase one.
    module Hybrid36
      DIGITS_UPPER = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
      DIGITS_LOWER = "0123456789abcdefghijklmnopqrstuvwxyz"

      # The number *text* writes in *width* columns, or `nil` if it is not
      # a decimal or hybrid-36 number.
      def self.decode?(text : String, width : Int32) : Int32?
        stripped = text.strip
        return nil if stripped.empty?
        return stripped.to_i? if stripped[0] == '-' || stripped[0].ascii_number?
        return nil unless text.size == width
        value = text.to_i64?(36) || return nil
        if text.each_char.all? { |char| DIGITS_UPPER.includes?(char) }
          value += 10_i64**width - 10 * 36_i64**(width - 1)
        elsif text.each_char.all? { |char| DIGITS_LOWER.includes?(char) }
          value += 10_i64**width + 16 * 36_i64**(width - 1)
        else
          return nil
        end
        value.to_i32 if value <= Int32::MAX
      end

      # *value* in *width* columns: decimal when it fits, hybrid-36 above.
      # Raises `ArgumentError` for a value hybrid-36 cannot write.
      def self.encode(value : Int, width : Int32) : String
        decimal_limit = 10_i64**width
        return value.to_s.rjust(width) if value < decimal_limit
        block = 26 * 36_i64**(width - 1)
        offset = value.to_i64 - decimal_limit
        if offset < block
          (offset + 10 * 36_i64**(width - 1)).to_s(36, upcase: true)
        elsif offset < 2 * block
          (offset - block + 10 * 36_i64**(width - 1)).to_s(36)
        else
          raise ArgumentError.new("#{value} does not fit in #{width} hybrid-36 columns")
        end
      end
    end

    abstract class Record
      # An `ATOM` record: one atom's name, residue, and coordinates, with the
      # `SIGATM`, `ANISOU`, `SIGUIJ`, and `TER` records that follow it.
      #
      # ```
      # atom = Bio::PDB::Record::ATOM.from_line(
      #   "ATOM      2  CA  ALA A   7      23.849 -34.509  44.904  1.00 27.89           C")
      # {atom.serial, atom.name, atom.res_name, atom.chain_id, atom.res_seq} # => {2, "CA", "ALA", "A", 7}
      # atom.xyz                                                             # => Coordinate[23.849, -34.509, 44.904]
      # atom.occupancy                                                       # => 1.0
      # atom.to_s                                                            # the record written back, with a line break
      # ```
      #
      # The serial number (columns 7-11), residue number (23-26), and
      # coordinates (31-54) are required. The serial and residue numbers may
      # be hybrid-36. Text fields are stripped and `nil` when blank;
      # `occupancy` and `temp_factor` are `nil` when blank. A malformed or
      # missing required field raises `Bio::ParseError`.
      #
      # An atom belongs to at most one `Residue`, which sets `#residue`.
      #
      # ## Differences from BioRuby
      #
      # Fields are typed and `nil` when blank (BioRuby gives `" "` and `""`),
      # and parsed when the record is read. `siguij` belongs to the atom
      # (BioRuby's `atom.anisou.siguij`). Atoms are immutable and compare by
      # serial number with `<=>`, but are equal only to themselves.
      class ATOM < Record
        include Comparable(ATOM)

        getter serial : Int32
        getter name : String
        getter alt_loc : String?
        getter res_name : String
        getter chain_id : String?
        getter res_seq : Int32
        getter i_code : String?
        getter x : Float64
        getter y : Float64
        getter z : Float64
        getter occupancy : Float64?
        getter temp_factor : Float64?
        getter seg_id : String?
        getter element : String?
        getter charge : String?

        getter sigatm : SIGATM?
        getter anisou : ANISOU?
        getter siguij : SIGUIJ?
        getter ter : TER?

        # The residue holding this atom, once one does.
        getter residue : Residue?

        def initialize(record_name : String, lines : Array(String), line_numbers : Array(Int64), entry_id : String?, *,
                       @sigatm : SIGATM? = nil, @anisou : ANISOU? = nil, @siguij : SIGUIJ? = nil, @ter : TER? = nil)
          super(record_name, lines, line_numbers)
          line = lines[0]
          line_number = line_numbers[0]
          @serial = ATOM.required_int(line, 7, 11, line_number, entry_id)
          @name = Fields.column(line, 13, 16).to_s.strip
          @alt_loc = ATOM.text(line, 17, 17)
          @res_name = Fields.column(line, 18, 20).to_s.strip
          @chain_id = ATOM.text(line, 22, 22)
          @res_seq = ATOM.required_int(line, 23, 26, line_number, entry_id)
          @i_code = ATOM.text(line, 27, 27)
          @x = ATOM.required_real(line, 31, 38, line_number, entry_id)
          @y = ATOM.required_real(line, 39, 46, line_number, entry_id)
          @z = ATOM.required_real(line, 47, 54, line_number, entry_id)
          @occupancy = Fields.number(Fields.column(line, 55, 60), 55, 60, line_number, entry_id, &.to_f?)
          @temp_factor = Fields.number(Fields.column(line, 61, 66), 61, 66, line_number, entry_id, &.to_f?)
          @seg_id = ATOM.text(line, 73, 76)
          @element = ATOM.text(line, 77, 78)
          @charge = ATOM.text(line, 79, 80)
        end

        def self.parse(record_name : String, lines : Array(String), line_numbers : Array(Int64), entry_id : String?) : Record
          new(record_name, lines, line_numbers, entry_id)
        end

        # Reads *line* as a record of this type.
        def self.from_line(line : String, line_number : Int64 = 1_i64, entry_id : String? = nil) : self
          new(Record.record_name_of(line), [line], [line_number], entry_id)
        end

        # :nodoc:
        def self.text(line : String, from : Int32, to : Int32) : String?
          Fields.column(line, from, to).try(&.strip).presence
        end

        # :nodoc:
        def self.required_int(line : String, from : Int32, to : Int32, line_number : Int64, entry_id : String?) : Int32
          text = Fields.column(line, from, to).to_s
          Hybrid36.decode?(text, to - from + 1) ||
            raise ParseError.new("Expected a number in columns #{from}-#{to}, found #{text.strip.inspect}",
              format: FORMAT_NAME, line_number: line_number, entry_id: entry_id)
        end

        # :nodoc:
        def self.required_real(line : String, from : Int32, to : Int32, line_number : Int64, entry_id : String?) : Float64
          text = Fields.column(line, from, to).to_s
          Fields.number(text, from, to, line_number, entry_id, &.to_f?) ||
            raise ParseError.new("Missing coordinate in columns #{from}-#{to}", format: FORMAT_NAME,
              line_number: line_number, entry_id: entry_id)
        end

        # The same as `#occupancy`.
        def occ : Float64?
          @occupancy
        end

        # The same as `#temp_factor`.
        def bfac : Float64?
          @temp_factor
        end

        def xyz : Coordinate
          Coordinate.new(@x, @y, @z)
        end

        def to_a : Array(Float64)
          [@x, @y, @z]
        end

        # Returns `true` for a `HETATM` record.
        def hetatm? : Bool
          false
        end

        def <=>(other : ATOM) : Int32
          @serial <=> other.serial
        end

        def ==(other : ATOM) : Bool
          same?(other)
        end

        def ==(other : Record) : Bool
          same?(other)
        end

        def hash(hasher)
          object_id.hash(hasher)
        end

        # :nodoc:
        #
        # Records *residue* as the residue holding this atom. Raises
        # `ArgumentError` if another residue already holds it.
        def attach(residue : Residue) : Nil
          if (current = @residue) && !current.same?(residue)
            raise ArgumentError.new("Atom #{@serial} already belongs to residue #{current.id}")
          end
          @residue = residue
        end

        # The record as one line of a PDB file, with a line break, laid out
        # as BioRuby writes it (the atom name aligned by its element). A
        # serial number above 99999 or residue number above 9999 is written
        # in hybrid-36.
        def to_s(io : IO) : Nil
          io.printf("%-6s%5s %-4s%-1s%3s %-1s%4s%-1s   %8.3f%8.3f%8.3f%6.2f%6.2f      %-4s%2s%-2s\n",
            record_name, Hybrid36.encode(@serial, 5), justified_name, @alt_loc, @res_name, @chain_id,
            Hybrid36.encode(@res_seq, 4), @i_code, @x, @y, @z, @occupancy || 0.0, @temp_factor || 0.0,
            @seg_id, @element, @charge)
        end

        def inspect(io : IO) : Nil
          io << "#<" << self.class << " serial=" << @serial << " name=" << @name.inspect << " res_name="
          @res_name.inspect(io)
          io << " chain_id=" << @chain_id.inspect << " res_seq=" << @res_seq << " xyz=" << xyz << '>'
        end

        # The four-column atom name: a one-letter element in column 14, a
        # two-letter element from column 13, BioRuby's rules for the rest.
        private def justified_name : String
          name = @name
          return name[0, 4] if name.size >= 4
          case name.size
          when 0 then return "    "
          when 1 then return " #{name}  "
          when 2
            return name.ljust(4) if name[0].ascii_number?
            return " #{name.ljust(3)}" if name[-1].ascii_number?
          when 3
            return name.ljust(4) if name[0].ascii_number?
          end
          element = @element.to_s.strip
          if !element.empty? && (index = name.index(element))
            return index == 0 && element.size == 1 ? " #{name.ljust(3)}" : name.ljust(4)
          end
          if hetatm?
            two_letter = /\A(B[^AEHIKR]|C[^ADEFLMORSU]|F[^EMR]|H[^EFGOS]|I[^NR]|K[^R]|N[^ABDEIOP]|O[^S]|P[^ABDMORTU]|S[^BCEGIMNR]|V|W|Y[^B])/
            name.matches?(two_letter) ? " #{name.ljust(3)}" : name.ljust(4)
          else
            name.matches?(/\A[CHONSP]/) ? " #{name.ljust(3)}" : name.ljust(4)
          end
        end
      end

      # A `HETATM` record: an atom of a heterogen (a ligand, ion, or water),
      # with the fields of `ATOM`.
      class HETATM < ATOM
        def self.parse(record_name : String, lines : Array(String), line_numbers : Array(Int64), entry_id : String?) : Record
          new(record_name, lines, line_numbers, entry_id)
        end

        def hetatm? : Bool
          true
        end
      end
    end
  end
end
