require "json"
require "./entities"
require "../errors"

module Bio::Structure
  # SIFTS residue-level mappings between PDB entries and sequence databases
  # (UniProt, Pfam, CATH, SCOP, InterPro, ...), as the PDBe serves them.
  #
  # ```
  # m = Bio::Structure::SIFTS.parse_mappings(File.read("1ubq-uniprot.json"))
  # m.uniprot_position("A", 10)         # => {"P0CG48", 618}: UniProt position of residue 10 of asym A
  # m.structure_position("P0CG48", 618) # => {"A", 10}
  # m.annotate(structure)               # => each residue with a mapping, to its accession and position
  # ```
  #
  # Two inputs are read: the JSON of the PDBe API
  # `https://www.ebi.ac.uk/pdbe/api/mappings/<database>/<id>` (`parse_mappings`)
  # and the tab- or comma-separated per-chain ranges file
  # `pdb_chain_uniprot` (`parse_chain_ranges`). The per-residue SIFTS XML
  # (`<id>.xml.gz`) is not read here.
  #
  # ## Numbering
  #
  # `residue_number` is the position in the declared sequence (mmCIF
  # `label_seq_id`, 1-based, the numbering of the `SEQRES` list), and the
  # database position is that of the sequence database (UniProt: 1-based
  # in the canonical entry). The *author* numbering is the one in the
  # coordinate file (`auth_seq_id` and insertion code). A segment maps its
  # residue range onto a database range of the same length one to one:
  # `db = db_start + (residue_number - start)`. A segment whose two ranges
  # differ in length cannot be mapped linearly and is skipped by lookups
  # (`Segment#linear?` is `false`); it is kept so the data is not lost.
  #
  # Malformed JSON, or a mapping without a chain, a residue range, or a
  # database accession, raises `Bio::ParseError` (`format` `"SIFTS"`).
  module SIFTS
    FORMAT = "SIFTS"

    record Endpoint, number : Int32?, author_number : Int32?, author_insertion_code : String?

    # One mapped stretch of a chain: residues `start` to `end` (declared
    # numbering) onto `db_start` to `db_end` of the database entry.
    record Segment, database : String, accession : String, identifier : String?, entity_id : Int32?, chain_id : String,
      struct_asym_id : String?, start : Endpoint, end : Endpoint, db_start : Int32?, db_end : Int32?, identity : Float64?,
      coverage : Float64? do
      # Whether residue and database ranges have the same length, so that
      # positions map one to one.
      def linear? : Bool
        s = start.number
        e = self.end.number
        ds = db_start
        de = db_end
        !!(s && e && ds && de && e >= s && de - ds == e - s)
      end

      def size : Int32
        (self.end.number.not_nil! - start.number.not_nil! + 1) rescue 0
      end

      def includes_residue?(number : Int32) : Bool
        s = start.number
        e = self.end.number
        !!(s && e && s <= number <= e)
      end

      def includes_db?(position : Int32) : Bool
        ds = db_start
        de = db_end
        !!(ds && de && ds <= position <= de)
      end
    end

    # The mapping of one PDB entry.
    class Mapping
      getter pdb_id : String
      getter segments : Array(Segment)

      def initialize(@pdb_id : String, @segments : Array(Segment))
      end

      def databases : Array(String)
        @segments.map(&.database).uniq!
      end

      def segments(database : String) : Array(Segment)
        @segments.select { |s| s.database == database }
      end

      # The `{accession, position}` of declared residue *number* of the asym
      # (or author chain, when no asym has this ID) *chain*, in *database*
      # (UniProt by default), or `nil` when no linear segment covers it.
      def position(chain : String, number : Int32, database : String = "UniProt") : {String, Int32}?
        @segments.each do |s|
          next unless s.database == database && s.linear? && s.includes_residue?(number)
          next unless s.struct_asym_id == chain || s.chain_id == chain
          return {s.accession, s.db_start.not_nil! + (number - s.start.number.not_nil!)}
        end
        nil
      end

      def uniprot_position(chain : String, number : Int32) : {String, Int32}?
        position(chain, number, "UniProt")
      end

      # The `{chain, residue number}` of database position *position* of
      # *accession*, the first chain that has it (`struct_asym_id`, or the
      # author chain when none), or `nil`.
      def structure_position(accession : String, position : Int32, database : String = "UniProt") : {String, Int32}?
        @segments.each do |s|
          next unless s.database == database && s.accession == accession && s.linear? && s.includes_db?(position)
          return {s.struct_asym_id || s.chain_id, s.start.number.not_nil! + (position - s.db_start.not_nil!)}
        end
        nil
      end

      # The mapping of each residue of *structure*'s first model that falls
      # in a linear segment, to the `{accession, position}`. A residue is
      # matched by its mmCIF `label_seq_id` and `label_asym_id` when it has
      # them (a structure read from mmCIF), and otherwise by author number:
      # segments are then used by their author range and the same offset, valid
      # only where the author numbering has no gaps or insertion codes
      # inside the segment, which is checked residue by residue against the
      # range and its insertion code.
      def annotate(structure : Structure, database : String = "UniProt") : Hash(::Bio::Structure::Residue, {String, Int32})
        result = {} of ::Bio::Structure::Residue => {String, Int32}
        model = structure.models.first? || return result
        model.chains.each do |chain|
          chain.residues.each do |r|
            next if r.water?
            if asym = r.label_asym_id
              if (label = r.label_seq_id) && (hit = position(asym, label, database))
                result[r] = hit
              end
            elsif !r.hetero? || r.amino_acid?
              @segments.each do |s|
                next unless s.database == database && s.linear? && s.chain_id == chain.id
                a = s.start.author_number || next
                z = s.end.author_number || next
                next unless a <= r.seq_number <= z && z - a == s.end.number.not_nil! - s.start.number.not_nil!
                next if r.insertion_code != ' ' || ((c = s.start.author_insertion_code) && !c.empty?) || ((c = s.end.author_insertion_code) && !c.empty?)
                result[r] = {s.accession, s.db_start.not_nil! + (r.seq_number - a)}
                break
              end
            end
          end
        end
        result
      end
    end

    # Parses the PDBe `mappings/<database>/<id>` JSON. The top-level key is the
    # PDB ID; under it, each database name, then each accession with its
    # `mappings`. Several databases in one document are all read.
    def self.parse_mappings(json : String) : Mapping
      doc = begin
        JSON.parse(json)
      rescue ex : JSON::ParseException
        raise Bio::ParseError.new("Invalid SIFTS JSON: #{ex.message}", format: FORMAT)
      end
      top = doc.as_h? || fail("The SIFTS response is not an object")
      fail("The SIFTS response is empty") if top.empty?
      pdb_id, body = top.first
      entry = body.as_h? || fail("Entry #{pdb_id} is not an object")
      segments = [] of Segment
      entry.each do |database, accessions|
        accs = accessions.as_h? || fail("Database #{database} of #{pdb_id} is not an object")
        accs.each do |accession, info|
          h = info.as_h? || fail("Accession #{accession} of #{pdb_id} is not an object")
          identifier = h["identifier"]?.try(&.as_s?)
          maps = h["mappings"]?.try(&.as_a?) || fail("Accession #{accession} of #{pdb_id} has no mappings list")
          maps.each do |m|
            segments << segment(m, database, accession, identifier, pdb_id)
          end
        end
      end
      Mapping.new(pdb_id.upcase, segments)
    end

    private def self.segment(m : JSON::Any, database : String, accession : String, identifier : String?, pdb_id : String) : Segment
      h = m.as_h? || fail("A mapping of #{accession} in #{pdb_id} is not an object")
      chain = h["chain_id"]?.try(&.as_s?) || fail("A mapping of #{accession} in #{pdb_id} has no chain_id")
      s = residue(h["start"]?, accession, pdb_id)
      e = residue(h["end"]?, accession, pdb_id)
      if (a = s.number) && (b = e.number) && b < a
        fail("A mapping of #{accession} in #{pdb_id} ends (#{b}) before it starts (#{a})")
      end
      Segment.new(database, accession, identifier, int(h["entity_id"]?), chain, h["struct_asym_id"]?.try(&.as_s?), s, e,
        int(h["unp_start"]?), int(h["unp_end"]?), h["identity"]?.try(&.as_f?), h["coverage"]?.try(&.as_f?))
    end

    private def self.int(v : JSON::Any?) : Int32?
      v.try { |x| x.as_i?.try(&.to_i32) }
    end

    private def self.residue(v : JSON::Any?, accession : String, pdb_id : String) : Endpoint
      h = v.try(&.as_h?) || fail("A mapping of #{accession} in #{pdb_id} has no residue range")
      number = int(h["residue_number"]?)
      fail("A mapping of #{accession} in #{pdb_id} has a range end without residue_number") unless number
      Endpoint.new(number, int(h["author_residue_number"]?), h["author_insertion_code"]?.try(&.as_s?).try { |c| c.empty? ? nil : c })
    end

    # One row of the per-chain ranges file: `PDB CHAIN SP_PRIMARY RES_BEG
    # RES_END PDB_BEG PDB_END SP_BEG SP_END`. `pdb_begin` and `pdb_end` are
    # the author residue numbers with an insertion code, as written (`"12A"`);
    # they are `nil` when the file says `None`.
    record ChainRange, pdb_id : String, chain : String, accession : String, res_begin : Int32, res_end : Int32,
      pdb_begin : String?, pdb_end : String?, db_begin : Int32, db_end : Int32

    # Reads the ranges file: lines starting `#` and the header line (starting
    # `PDB`) are skipped; fields are separated by tabs, or by commas when the
    # line has no tab. A short line or a field that is not an integer where
    # one is required raises `Bio::ParseError` with the line number.
    def self.parse_chain_ranges(text : String) : Array(ChainRange)
      rows = [] of ChainRange
      text.each_line.with_index(1) do |raw, ln|
        line = raw.rstrip('\r')
        next if line.blank? || line.starts_with?('#') || line.starts_with?("PDB")
        f = line.includes?('\t') ? line.split('\t') : line.split(',')
        fail_line("Expected 9 fields, found #{f.size}", ln) unless f.size >= 9
        n = ->(i : Int32) { f[i].strip.to_i? || fail_line("Field #{i + 1} (#{f[i].inspect}) is not an integer", ln) }
        none = ->(i : Int32) { (v = f[i].strip) == "None" || v.empty? ? nil : v }
        rows << ChainRange.new(f[0].strip.upcase, f[1].strip, f[2].strip, n.call(3), n.call(4), none.call(5), none.call(6), n.call(7), n.call(8))
      end
      rows
    end

    private def self.fail(message : String) : NoReturn
      raise Bio::ParseError.new(message, format: FORMAT)
    end

    private def self.fail_line(message : String, line : Int32) : NoReturn
      raise Bio::ParseError.new(message, format: FORMAT, line_number: line.to_i64)
    end
  end
end
