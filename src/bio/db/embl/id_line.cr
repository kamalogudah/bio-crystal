module Bio
  class EMBL < EMBLDB
    # The fields of an EMBL `ID` line, in either of its layouts.
    #
    # ```
    # id = Bio::EMBL::IdLine.parse("ID   AB090716; SV 1; linear; genomic DNA; STD; VRT; 166 BP.")
    # id.entry_id         # => "AB090716"
    # id.sequence_version # => 1
    # id.topology         # => Bio::Topology::Linear
    # id.molecule_type    # => "genomic DNA"
    # id.data_class       # => "STD"
    # id.division         # => "VRT"
    # id.length           # => 166
    # ```
    #
    # Since EMBL release 87 (2006) the line has seven `;`-separated fields:
    #
    # ```text
    # ID   accession; SV version; topology; molecule type; data class; division; length BP.
    # ```
    #
    # Earlier releases wrote `ID   name  data class; [circular] molecule
    # type; division; length BP.`, with the sequence version on its own `SV`
    # line. Both are read. `XXX`, which ENA writes for a field it does not
    # know, reads as `nil`, except as the topology, which must be `linear` or
    # `circular`.
    struct IdLine
      # :nodoc:
      PLACEHOLDER = "XXX"

      # The entry name: the primary accession in the current layout.
      getter entry_id : String?

      # The `SV` number, or `nil` in the earlier layout.
      getter sequence_version : Int32?

      # `"linear"` or `"circular"` as written, or `nil` if absent.
      getter circular : String?

      # The molecule type, for example `"genomic DNA"` or `"mRNA"`.
      getter molecule_type : String?

      # The data class: `"STD"`, `"CON"`, ... (`"standard"` in the earlier
      # layout).
      getter data_class : String?

      # The taxonomic division, for example `"VRT"`.
      getter division : String?

      # The sequence length in bases.
      getter length : Int64?

      def initialize(@entry_id : String? = nil, *, @sequence_version : Int32? = nil, @circular : String? = nil,
                     @molecule_type : String? = nil, @data_class : String? = nil, @division : String? = nil,
                     @length : Int64? = nil)
      end

      def_equals_and_hash @entry_id, @sequence_version, @circular, @molecule_type, @data_class, @division, @length

      # Parses an `ID` line. Raises `ArgumentError` at the first field that
      # does not fit; see `.parse(line, &)` to keep going instead.
      def self.parse(line : String) : IdLine
        parse(line) { |message| raise ArgumentError.new(message) }
      end

      # Parses an `ID` line, yielding a message for each field that does not
      # fit and leaving that field `nil`.
      def self.parse(line : String, & : String ->) : IdLine
        unless line.starts_with?("ID ")
          yield "Expected an ID line"
          return new
        end

        parts = line[2..].split(';').map(&.strip)
        length = parse_length(parts.pop? || "") { |message| yield message }
        case parts.size
        when 6
          version = parts[1].lchop("SV").strip
          number = version.to_i32?
          yield "Expected 'SV' and a version number, found #{parts[1].inspect}" unless number || placeholder?(parts[1])
          topology = parts[2]
          unless topology == "linear" || topology == "circular"
            yield "Expected the topology 'linear' or 'circular', found #{topology.inspect}"
            topology = nil
          end
          new(value(parts[0]), sequence_version: number, circular: topology, molecule_type: value(parts[3]),
            data_class: value(parts[4]), division: value(parts[5]), length: length)
        when 3
          words = parts[0].split
          yield "Expected the entry name and data class, found #{parts[0].inspect}" unless words.size == 2
          molecule = parts[1]
          topology = nil
          if molecule.starts_with?("circular ")
            topology = "circular"
            molecule = molecule.lchop("circular ").strip
          end
          new(words[0]?.try { |word| value(word) }, circular: topology, molecule_type: value(molecule),
            data_class: words[1]?.try { |word| value(word) }, division: value(parts[2]), length: length)
        else
          yield "Expected 'ID   accession; SV version; topology; molecule; class; division; length BP.'"
          new(parts.first?.try(&.split.first?).try { |word| value(word) }, length: length)
        end
      end

      private def self.parse_length(text : String, & : String ->) : Int64?
        if match = /\A(\d+) BP\.\z/.match(text)
          match[1].to_i64?
        else
          yield "Expected the sequence length as 'n BP.', found #{text.inspect}"
          nil
        end
      end

      private def self.placeholder?(text : String) : Bool
        text == PLACEHOLDER
      end

      private def self.value(text : String) : String?
        text unless text.empty? || placeholder?(text)
      end

      # `Topology::Circular` for `circular`, otherwise `Topology::Linear`.
      def topology : Topology
        @circular == "circular" ? Topology::Circular : Topology::Linear
      end
    end
  end
end
