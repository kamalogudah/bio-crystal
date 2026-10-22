require "../../read_only"
require "./record"

module Bio
  class PDB
    # One entry of the PDB chemical component dictionary in its former
    # flat-file layout (`het_dictionary.txt`): a `RESIDUE` line, a `CONECT`
    # line per atom, and the `HET`, `HETNAM`, `HETSYN`, and `FORMUL` records
    # of the component. Entries are separated by blank lines.
    #
    # ```
    # component = Bio::PDB::ChemicalComponent.new(text)
    # component.entry_id      # => "ALA"
    # component.hetnam        # => "ALANINE"
    # component.formul        # => "C3 H7 N1 O2"
    # component.conect["CA"]  # => ["N", "C", "CB", "HA"]
    #
    # Bio::PDB::ChemicalComponent::Reader.open("het_dictionary.txt") do |reader|
    #   reader.each { |entry| puts entry.entry_id }
    # end
    # ```
    #
    # The record names are columns 1-7. `RESIDUE`, `CONECT`, and `HETSYN`
    # have this dictionary's layouts (`ChemicalComponent::Record::RESIDUE`,
    # ...); `HET`, `HETNAM`, and `FORMUL` are read as in a PDB file, and any
    # other record as `Bio::PDB::Record::Default`. Numeric fields that are
    # not numbers raise `Bio::ParseError` (see `Bio::PDB::Record`).
    #
    # ## Differences from BioRuby
    #
    # `#hetnam` and `#formul` are `nil` for a missing record (BioRuby
    # raises `NoMethodError`), `#conect` is empty without `CONECT` records,
    # and a `CONECT` line's bonded atoms leave out blank columns.
    class ChemicalComponent
      # The record types of the dictionary layout.
      module Record
        ::Bio::PDB::Record.define RESIDUE,
          {11, 13, :text, :het_id},
          {16, 20, :int, :num_het_atoms}

        ::Bio::PDB::Record.define CONECT,
          {12, 15, :text, :name},
          {19, 20, :int, :num},
          {21, 24, :text, :other_atoms}, {26, 29, :text, :other_atoms}, {31, 34, :text, :other_atoms},
          {36, 39, :text, :other_atoms}, {41, 44, :text, :other_atoms}, {46, 49, :text, :other_atoms},
          {51, 54, :text, :other_atoms}, {56, 59, :text, :other_atoms}, {61, 64, :text, :other_atoms},
          {66, 69, :text, :other_atoms}, {71, 74, :text, :other_atoms}, {76, 79, :text, :other_atoms}

        ::Bio::PDB::Record.define HETSYN,
          {12, 14, :text, :het_id},
          {16, 70, :text, :het_synonyms},
          continuation: 8..9

        DEFINITIONS = {"RESIDUE" => RESIDUE, "CONECT" => CONECT, "HETSYN" => HETSYN,
                       "HET" => ::Bio::PDB::Record::HET, "HETNAM" => ::Bio::PDB::Record::HETNAM,
                       "FORMUL" => ::Bio::PDB::Record::FORMUL, "END" => ::Bio::PDB::Record::End} of String => ::Bio::PDB::Record.class

        # The record name of *line*: columns 1-7, stripped.
        def self.record_name_of(line : String) : String
          line[0, Math.min(7, line.size)].strip
        end

        # The record type of *line*.
        def self.record_class(line : String) : ::Bio::PDB::Record.class
          DEFINITIONS[record_name_of(line)]? || ::Bio::PDB::Record::Default
        end
      end

      # Every record, in order.
      getter data : Slice(::Bio::PDB::Record)

      @records : Hash(String, Slice(::Bio::PDB::Record))

      # Reads one entry. *line_number* is the line of its first line in a
      # larger input, for errors.
      def initialize(text : String, line_number : Int64 = 1_i64)
        groups = [] of {::Bio::PDB::Record.class, String, Array(String), Array(Int64)}
        text.split(/\r\n?|\n/).each_with_index do |line, index|
          next if line.empty?
          name = Record.record_name_of(line)
          klass = Record.record_class(line)
          number = line_number + index
          if (last = groups.last?) && (columns = last[0].continuation) && last[0] == klass && last[1] == name &&
             ::Bio::PDB::Record::Fields.lenient_int(line[columns]?) >= 2
            last[2] << line
            last[3] << number
          else
            groups << {klass, name, [line], [number]}
          end
        end
        entry_id = groups.first?.try { |group| ::Bio::PDB::Record::Fields.column(group[2][0], 11, 13).try(&.strip) }
        records = groups.map { |(klass, name, lines, numbers)| klass.parse(name, lines, numbers, entry_id) }
        @data = Bio.read_only(records)
        @records = records.group_by(&.record_name).transform_values { |list| Bio.read_only(list) }
      end

      # Every entry in *text*.
      def self.parse_all(text : String) : Array(ChemicalComponent)
        Reader.new(text).to_a
      end

      # The component ID: the `het_id` of the first record.
      def entry_id : String?
        case first = @data.first?
        when Record::RESIDUE                 then first.het_id
        when ::Bio::PDB::Record::HET         then first.het_id
        when Record::HETSYN                  then first.het_id
        when ::Bio::PDB::Record::HETNAM      then first.het_id
        when ::Bio::PDB::Record::FORMUL      then first.het_id
        else                                      nil
        end
      end

      # The synonyms in the first `HETSYN` record, split at semicolons.
      def hetsyn : Array(String)
        typed("HETSYN", Record::HETSYN).first?.try(&.het_synonyms.try(&.split(/;\s*/, remove_empty: true))) || [] of String
      end

      # The name in the first `HETNAM` record.
      def hetnam : String?
        typed("HETNAM", ::Bio::PDB::Record::HETNAM).first?.try(&.text)
      end

      # The formula in the first `FORMUL` record.
      def formul : String?
        typed("FORMUL", ::Bio::PDB::Record::FORMUL).first?.try(&.text)
      end

      # The atoms bonded to each atom, from the `CONECT` records.
      def conect : Hash(String, Array(String))
        typed("CONECT", Record::CONECT).each_with_object({} of String => Array(String)) do |conect, bonds|
          name = conect.name || next
          bonds[name] = conect.other_atoms
        end
      end

      # The records named *name*.
      def record(name : String) : Slice(::Bio::PDB::Record)
        @records[name]? || Slice(::Bio::PDB::Record).empty
      end

      # Every record by name.
      def record : Hash(String, Slice(::Bio::PDB::Record))
        @records.dup
      end

      def inspect(io : IO) : Nil
        io << "#<" << self.class << " entry_id=" << entry_id.inspect << '>'
      end

      private def typed(name : String, klass : T.class) : Array(T) forall T
        record(name).compact_map(&.as?(T)).to_a
      end

      # Reads the blank-line separated entries of a dictionary file in
      # turn, without holding more than one in memory.
      class Reader
        include Iterator(ChemicalComponent)

        @line_number = 0_i64
        @io : IO

        def initialize(input : String | IO)
          @io = input.is_a?(String) ? IO::Memory.new(input) : input
        end

        # Opens *path*, yields a reader, and closes the file afterwards.
        def self.open(path : Path | String, & : self -> T) : T forall T
          File.open(path, "rb") { |file| yield new(file) }
        end

        def next : ChemicalComponent | Iterator::Stop
          lines = [] of String
          start = 0_i64
          while line = @io.gets(chomp: true)
            @line_number += 1
            if line.rchop('\r').blank?
              break unless lines.empty?
            else
              start = @line_number if lines.empty?
              lines << line
            end
          end
          return stop if lines.empty?
          ChemicalComponent.new(lines.join('\n'), start)
        end
      end
    end
  end
end
