require "../../errors"
require "../../read_only"
require "../../reference"
require "../../sequence"
require "./record"
require "./atom"
require "./utils"
require "./finders"
require "./residue"
require "./chain"
require "./model"

module Bio
  # A macromolecular structure in the PDB flat-file format: its records, and
  # the model, chain, residue, and atom hierarchy of its coordinates.
  #
  # ```
  # structure = Bio::PDB.read("1CRN.pdb")
  # structure.entry_id    # => "1CRN"
  # structure.definition  # => "WATER STRUCTURE OF A HYDROPHOBIC PROTEIN AT ATOMIC RESOLUTION. PENTAGON RINGS ..."
  # structure.seqres["A"] # => Bio::Sequence::AA "TTCCPSIVARSNFNVCRLPGTPEAICATYTGCIIIPGATCPGDYAN"
  # structure.helix.size  # => 2
  #
  # chain = structure.models.first["A"]
  # ca = chain.find_atom(&.name.==("CA"))
  # Bio::PDB::Utils.distance(ca[0], ca[1])                     # => 3.8
  # Bio::PDB::Utils.dihedral_angle(ca[0], ca[1], ca[2], ca[3]) # radians
  # chain.geometric_centre                                     # => a Bio::PDB::Coordinate
  # ```
  #
  # Every line is read as a `Record` of its type (see `Record`), joined
  # with its continuation lines; `#data` lists them in file order and
  # `#record` by name. Empty lines are skipped.
  #
  # ## Hierarchy
  #
  # `ATOM` and `HETATM` records build `Model`s of `Chain`s of `Residue`s
  # and `Heterogen`s, as BioRuby builds them:
  #
  # * A `MODEL` record starts a new model. Coordinates before the first
  #   `MODEL`, or in a file without one, form a model with a `nil` serial
  #   number. Every structure has at least one model, empty for a file
  #   without coordinates. `ENDMDL` ends nothing on its own: coordinates
  #   after it and before the next `MODEL` join the model it ended.
  # * Within a model, atoms are grouped into chains by chain ID, and within
  #   a chain into residues (from `ATOM`) or heterogens (from `HETATM`) by
  #   residue ID, each in order of first appearance. An atom whose residue ID
  #   appeared earlier in its chain joins that residue.
  # * The `SIGATM`, `ANISOU`, `SIGUIJ`, and `TER` records directly after an
  #   atom are attached to it (a `SIGUIJ` only after an `ANISOU`).
  #
  # `Model#solvents` gives the waters, `HOH` heterogens. The hierarchy is
  # immutable: each object knows its parent (`Record::ATOM#residue`,
  # `Residue#chain`, `Chain#model`, `Model#structure`).
  #
  # ## Errors
  #
  # A malformed numeric field, or an atom without its serial number,
  # residue number, or coordinates, raises `Bio::ParseError` with format
  # `PDB`, the line number, and the `HEADER` ID code once read.
  #
  # ## Differences from BioRuby
  #
  # Records are typed (see `Record`), parsed as they are read, and
  # immutable. The hierarchy is built once, so there are no `add*` or
  # `rehash` methods; `.new(models:)` builds a structure from models. `#[]`
  # raises `KeyError` where BioRuby returns `nil` (`#[]?` returns it).
  # `#remark` drops a blank first line only (BioRuby drops the first line
  # whatever it holds), and gives records for every number (`#remark_text`
  # gives the text). `#seqres` reads two-letter deoxynucleotide names
  # (`DA`, `DC`, ...) as bases (BioRuby reads such a chain as a protein of
  # `X`). `#reference` is new. `finder` is not ported; use the `find_*`
  # methods.
  class PDB
    include Enumerable(Model)
    include Utils
    include ModelFinder
    include ChainFinder
    include ResidueFinder
    include AtomFinder
    include HeterogenFinder
    include HetatmFinder

    # Records attached to the atom they follow.
    ATTACHED_RECORDS = {"SIGATM", "ANISOU", "SIGUIJ", "TER"}

    # Every record, in file order.
    getter data : Slice(Record)

    getter models : Slice(Model)

    @records : Hash(String, Slice(Record))

    # Reads *text*, the contents of a PDB file.
    def initialize(text : String)
      records = PDB.read_records(text)
      @data = Bio.read_only(records)
      @records = PDB.index(records)
      @models = Bio.read_only(PDB.build_models(records))
      @models.each(&.attach(self))
    end

    # A structure of *models*, with *data* as its records. Raises
    # `ArgumentError` if one of the models belongs to another structure.
    def initialize(*, models : Enumerable(Model), data : Enumerable(Record) = Slice(Record).empty)
      @data = Bio.read_only(data)
      @records = PDB.index(@data)
      @models = Bio.read_only(models)
      @models.each(&.attach(self))
    end

    # Reads the rest of *io*.
    def self.new(io : IO) : self
      new(io.gets_to_end)
    end

    # Reads the PDB file at *path*.
    def self.read(path : Path | String) : self
      new(File.read(path))
    end

    def format_name : String
      FORMAT_NAME
    end

    # :nodoc:
    #
    # The records of *text*: continuation lines joined to their records,
    # then the records after each atom attached to it.
    def self.read_records(text : String) : Array(Record)
      groups = [] of {Record.class, String, Array(String), Array(Int64)}
      text.split(/\r\n?|\n/).each_with_index do |line, index|
        next if line.empty?
        name = Record.record_name_of(line)
        klass = Record.record_class(line)
        if (last = groups.last?) && (columns = last[0].continuation) && last[0] == klass && last[1] == name &&
           Record::Fields.lenient_int(line[columns]?) >= 2
          last[2] << line
          last[3] << index.to_i64 + 1
        else
          groups << {klass, name, [line], [index.to_i64 + 1]}
        end
      end

      records = [] of Record
      entry_id = nil
      i = 0
      while i < groups.size
        klass, name, lines, numbers = groups[i]
        i += 1
        unless klass == Record::ATOM || klass == Record::HETATM
          record = klass.parse(name, lines, numbers, entry_id)
          entry_id ||= record.id_code if record.is_a?(Record::HEADER)
          records << record
          next
        end
        sigatm = anisou = siguij = ter = nil
        attached = [] of Record
        while i < groups.size && ATTACHED_RECORDS.includes?(groups[i][1])
          other_class, other_name, other_lines, other_numbers = groups[i]
          record = other_class.parse(other_name, other_lines, other_numbers, entry_id)
          case record
          when Record::SIGATM then sigatm = record
          when Record::ANISOU then anisou = record
          when Record::SIGUIJ then siguij = record if anisou
          when Record::TER    then ter = record
          end
          attached << record
          i += 1
        end
        atom_class = klass == Record::HETATM ? Record::HETATM : Record::ATOM
        records << atom_class.new(name, lines, numbers, entry_id, sigatm: sigatm, anisou: anisou, siguij: siguij, ter: ter)
        records.concat(attached)
      end
      records
    end

    # :nodoc:
    def self.index(records : Enumerable(Record)) : Hash(String, Slice(Record))
      records.group_by(&.record_name).transform_values { |list| Bio.read_only(list) }
    end

    # Atoms of one residue or heterogen while a model is read.
    private record ResidueParts, atom : Record::ATOM, atoms : Array(Record::ATOM)

    # Residues and heterogens of one chain while a model is read.
    private class ChainParts
      getter residues = {} of String => ResidueParts
      getter heterogens = {} of String => ResidueParts
    end

    # :nodoc:
    def self.build_models(records : Enumerable(Record)) : Array(Model)
      models = [] of Model
      serial = nil
      chains = {} of String? => ChainParts
      records.each do |record|
        case record
        when Record::ATOM
          chain = chains[record.chain_id] ||= ChainParts.new
          group = record.hetatm? ? chain.heterogens : chain.residues
          id = Residue.residue_id(record)
          if parts = group[id]?
            parts.atoms << record
          else
            group[id] = ResidueParts.new(record, [record] of Record::ATOM)
          end
        when Record::MODEL
          models << model(serial, chains) if serial || !chains.empty?
          serial = record.serial
          chains = {} of String? => ChainParts
        end
      end
      models << model(serial, chains)
    end

    private def self.model(serial : Int32?, chains : Hash(String?, ChainParts)) : Model
      Model.new(serial, chains.map do |id, parts|
        residues = parts.residues.each_value.map do |residue|
          Residue.new(residue.atom.res_name, residue.atom.res_seq, residue.atom.i_code, residue.atoms)
        end
        heterogens = parts.heterogens.each_value.map do |heterogen|
          Heterogen.new(heterogen.atom.res_name, heterogen.atom.res_seq, heterogen.atom.i_code, heterogen.atoms)
        end
        Chain.new(id, residues.to_a, heterogens.to_a)
      end)
    end

    def each(& : Model ->) : Nil
      @models.each { |model| yield model }
    end

    def each_model(& : Model ->) : Nil
      each { |model| yield model }
    end

    # The model with serial number *serial* (`nil` for a model without
    # one), or `nil`.
    def []?(serial : Int32?) : Model?
      @models.find(&.serial.==(serial))
    end

    # The model with serial number *serial*. Raises `KeyError` if there is
    # none.
    def [](serial : Int32?) : Model
      self[serial]? || raise KeyError.new("No model #{serial.inspect}")
    end

    # The records named *name* (`"HELIX"`, `"REMARK"`, ...), in file order.
    def record(name : String) : Slice(Record)
      @records[name]? || Slice(Record).empty
    end

    # Every record by name.
    def record : Hash(String, Slice(Record))
      @records.dup
    end

    # The `HEADER` ID code.
    def entry_id : String?
      header.try(&.id_code)
    end

    # The same as `#entry_id`.
    def accession : String?
      entry_id
    end

    # The `HEADER` classification.
    def classification : String?
      header.try(&.classification)
    end

    # The `TITLE`.
    def definition : String?
      typed("TITLE", Record::TITLE).first?.try(&.title)
    end

    # The modification number of the first `REVDAT`.
    def version : Int32?
      typed("REVDAT", Record::REVDAT).first?.try(&.mod_num)
    end

    # The `KEYWDS` list.
    def keywords : Array(String)
      typed("KEYWDS", Record::KEYWDS).flat_map(&.keywds)
    end

    # The `AUTHOR` list.
    def authors : Array(String)
      typed("AUTHOR", Record::AUTHOR).flat_map(&.author_list)
    end

    # The `HELIX` records.
    def helix : Array(Record::HELIX)
      typed("HELIX", Record::HELIX)
    end

    # The first `HELIX` record with helix ID *id*, or `nil`.
    def helix(id : String) : Record::HELIX?
      helix.find(&.helix_id.==(id))
    end

    # The `TURN` records.
    def turn : Array(Record::TURN)
      typed("TURN", Record::TURN)
    end

    # The first `TURN` record with turn ID *id*, or `nil`.
    def turn(id : String) : Record::TURN?
      turn.find(&.turn_id.==(id))
    end

    # The `SHEET` records, in groups of consecutive records with the same
    # sheet ID: one group per sheet.
    def sheet : Array(Array(Record::SHEET))
      typed("SHEET", Record::SHEET).chunk_while { |a, b| a.sheet_id == b.sheet_id }.to_a
    end

    # The sheets (groups of `SHEET` records) with sheet ID *id*.
    def sheet(id : String) : Array(Array(Record::SHEET))
      sheet.select(&.first.sheet_id.==(id))
    end

    # The `SSBOND` records.
    def ssbond : Array(Record::SSBOND)
      typed("SSBOND", Record::SSBOND)
    end

    # The `DBREF` records.
    def dbref : Array(Record::DBREF)
      typed("DBREF", Record::DBREF)
    end

    # The `DBREF` records of chain *chain_id*.
    def dbref(chain_id : String?) : Array(Record::DBREF)
      dbref.select(&.chain_id.==(chain_id))
    end

    # The `SEQRES` sequence of each chain, by chain ID (`nil` for a blank
    # one). A chain whose first 13 residue names are mostly three letters
    # long is a protein (`Bio::Sequence::AA`, `X` for an unknown name);
    # otherwise it is a nucleic acid (`Bio::Sequence::NA`, lowercase, with
    # `D` removed from deoxynucleotide names and `n` for any other name).
    def seqres : Hash(String?, Sequence::AA | Sequence::NA)
      names = {} of String? => Array(String)
      typed("SEQRES", Record::SEQRES).each { |record| (names[record.chain_id] ||= [] of String).concat(record.res_name) }
      names.transform_values do |list|
        sizes = list.first(13).map(&.size)
        if sizes.count(3) >= sizes.count { |size| size < 3 }
          Sequence::AA.new(list.join { |name| PDB.one_letter(name) }).as(Sequence::AA | Sequence::NA)
        else
          Sequence::NA.new(list.join do |name|
            letters = name.delete("^a-zA-Z")
            letters = letters[1..] if letters.size == 2 && letters[0].upcase == 'D'
            letters.size == 1 ? letters.downcase : "n"
          end)
        end
      end
    end

    # The `SEQRES` sequence of chain *chain_id*, or `nil`.
    def seqres(chain_id : String?) : Sequence::AA | Sequence::NA | Nil
      seqres[chain_id]?
    end

    # Every `REMARK` record, by remark number.
    def remark : Hash(Int32, Array(Record))
      record("REMARK").to_a.group_by { |remark| Record::Fields.lenient_int(Record::Fields.column(remark.lines[0], 8, 10)) }
    end

    # The `REMARK` records numbered *number*, without the blank line that
    # usually opens a remark.
    def remark(number : Int32) : Array(Record)
      remarks = remark[number]? || return [] of Record
      first = remarks.first.lines[0]
      first.size <= 10 || first[10..].blank? ? remarks[1..] : remarks
    end

    # The text of each line of `#remark(number)`: columns 12-80, with
    # trailing blanks removed and indentation kept.
    def remark_text(number : Int32) : Array(String)
      remark(number).map { |remark| (Record::Fields.column(remark.lines[0], 12, 80) || "").rstrip }
    end

    # Every `JRNL` record by sub-record name (`"AUTH"`, `"TITL"`, ...).
    def jrnl : Hash(String, Array(Record))
      record("JRNL").to_a.group_by { |jrnl| Record::Fields.column(jrnl.lines[0], 13, 16).to_s.strip }
    end

    # The `JRNL` records with sub-record name *sub_record*.
    def jrnl(sub_record : String) : Array(Record)
      jrnl[sub_record]? || [] of Record
    end

    # The primary citation (`JRNL`) as a `Bio::Reference`, or `nil` if the
    # file has none: the `AUTH` authors as written, the `TITL` title, and
    # from `REF` the journal, volume, first page (`pages`), and year, with
    # the `PMID` and `DOI` sub-records.
    def reference : Reference?
      return nil if record("JRNL").empty?
      ref = typed("JRNL", Record::Jrnl::REF).first?
      ids = typed("JRNL", Record::Jrnl::Default).to_h { |jrnl| {jrnl.sub_record, jrnl.text} }
      Reference.new(authors: typed("JRNL", Record::Jrnl::AUTH).flat_map(&.author_list),
        title: typed("JRNL", Record::Jrnl::TITL).first?.try(&.title),
        journal: ref.try(&.pub_name), volume: ref.try(&.volume), pages: ref.try(&.page), year: ref.try(&.year),
        pubmed: ids["PMID"]?, doi: ids["DOI"]?)
    end

    # The models as PDB coordinate records, then `END`.
    def to_s(io : IO) : Nil
      @models.each(&.to_s(io))
      io << "END\n"
    end

    def inspect(io : IO) : Nil
      io << "#<" << self.class << " entry_id=" << entry_id.inspect << '>'
    end

    private def header : Record::HEADER?
      typed("HEADER", Record::HEADER).first?
    end

    private def typed(name : String, klass : T.class) : Array(T) forall T
      record(name).compact_map(&.as?(T)).to_a
    end
  end
end
