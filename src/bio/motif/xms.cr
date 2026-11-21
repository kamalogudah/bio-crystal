require "xml"
require "../errors"
require "./pfm"

module Bio::Motif
  # XMS motif files (the XML format of NestedMICA and related tools).
  #
  # ```xml
  # <motifset>
  #   <motif>
  #     <name>MA0004.1 Arnt</name>
  #     <weightmatrix alphabet="DNA" columns="2">
  #       <column pos="0">
  #         <weight symbol="adenine">0.2</weight>
  #         <weight symbol="cytosine">0.8</weight>
  #         <weight symbol="guanine">0.0</weight>
  #         <weight symbol="thymine">0.0</weight>
  #       </column>
  #     </weightmatrix>
  #   </motif>
  # </motifset>
  # ```
  #
  # Only DNA matrices are read and written. A column's weights are probabilities, so the
  # PFM read has columns summing to what the file gives (normally 1) and
  # `.write` writes frequencies (`PFM#frequencies`). Weights are matched by
  # symbol, `adenine`, `cytosine`, `guanine`, `thymine` or `A`, `C`, `G`,
  # `T` in any case, and a letter left out is 0. Columns are placed by
  # `pos` (zero-based), or in order when `pos` is absent. Other elements
  # (thresholds, annotations) are ignored; a bare `<motif>` root is accepted
  # as a set of one. External entities are not loaded.
  #
  # Raises `Bio::ParseError` (format `XMS`) for malformed XML, a root that
  # is neither `motifset` nor `motif`, a motif without a weight matrix or
  # without columns, a weight that is not a number, an unknown symbol, a
  # repeated or missing column position, or an alphabet other than DNA.
  #
  # **Not verified against NestedMICA or another XMS tool:** the element
  # names are those of the format as described by libraries that read it,
  # recalled rather than checked against a specification, and the specs
  # use hand-written files.
  #
  # Needs libxml2: `require "bio-crystal/bio/motif/xms"`.
  module XMS
    FORMAT = "XMS"

    SYMBOLS = {"adenine" => 0, "cytosine" => 1, "guanine" => 2, "thymine" => 3, "a" => 0, "c" => 1, "g" => 2, "t" => 3}
    NAMES   = {"adenine", "cytosine", "guanine", "thymine"}

    # Reads every motif of *input* (text or an `IO`).
    def self.read(input : String | IO) : Array(PFM)
      text = input.is_a?(IO) ? input.gets_to_end : input
      document = begin
        ::XML.parse(text, ::XML::ParserOptions::NONET | ::XML::ParserOptions::NOBLANKS)
      rescue ex : ::XML::Error
        raise Bio::ParseError.new("Malformed XML: #{ex.message}", format: FORMAT)
      end
      root = document.root || raise Bio::ParseError.new("No root element", format: FORMAT)
      case root.name
      when "motifset" then root.children.select(&.element?).select { |node| node.name == "motif" }.map { |node| motif(node) }
      when "motif"    then [motif(root)]
      else
        raise Bio::ParseError.new("Root element is #{root.name}, not motifset or motif", format: FORMAT)
      end
    end

    # Reads the file at *path*.
    def self.open(path : Path | String) : Array(PFM)
      File.open(path, "rb") { |file| read(file) }
    end

    # Writes *motifs* as a `motifset`. Raises `ArgumentError` for a motif
    # that is not ACGT, or for a position with no counts.
    def self.write(motifs : Enumerable(PFM), io : IO) : Nil
      builder = ::XML::Builder.new(io)
      builder.indent = "  "
      builder.start_document("1.0")
      builder.element("motifset") do
        motifs.each do |motif|
          raise ArgumentError.new("XMS motifs are DNA, not #{motif.alphabet.inspect}") unless motif.nucleotide?
          builder.element("motif") do
            builder.element("name") { builder.text(motif.name.presence || motif.id || "motif") }
            builder.element("weightmatrix", alphabet: "DNA", columns: motif.width.to_s) do
              motif.width.times do |position|
                builder.element("column", pos: position.to_s) do
                  motif.frequencies(position).each_with_index do |value, index|
                    builder.element("weight", symbol: NAMES[index]) { builder.text(value.to_s) }
                  end
                end
              end
            end
          end
        end
      end
      builder.end_document
      builder.flush
    end

    # *motifs* as a string; see `.write`.
    def self.to_s(motifs : Enumerable(PFM)) : String
      String.build { |io| write(motifs, io) }
    end

    private def self.elements(node : ::XML::Node, name : String) : Array(::XML::Node)
      node.children.select { |child| child.element? && child.name == name }
    end

    private def self.motif(node : ::XML::Node) : PFM
      name = elements(node, "name").first?.try(&.content.strip) || ""
      matrix = elements(node, "weightmatrix").first? || raise Bio::ParseError.new("Motif #{name.inspect} has no weightmatrix", format: FORMAT, entry_id: name.presence)
      alphabet = matrix["alphabet"]?
      if alphabet && alphabet.upcase != "DNA"
        raise Bio::ParseError.new("Alphabet #{alphabet.inspect} is not supported, only DNA", format: FORMAT, entry_id: name.presence)
      end
      columns = elements(matrix, "column")
      raise Bio::ParseError.new("Motif #{name.inspect} has no columns", format: FORMAT, entry_id: name.presence) if columns.empty?
      rows = Array(Array(Float64)?).new(columns.size, nil)
      columns.each_with_index do |column, order|
        position = if (text = column["pos"]?)
                     text.to_i? || raise Bio::ParseError.new("Invalid column position #{text.inspect}", format: FORMAT, entry_id: name.presence)
                   else
                     order
                   end
        unless 0 <= position < columns.size
          raise Bio::ParseError.new("Column position #{position} is outside 0..#{columns.size - 1}", format: FORMAT, entry_id: name.presence)
        end
        raise Bio::ParseError.new("Column position #{position} is repeated", format: FORMAT, entry_id: name.presence) if rows[position]
        rows[position] = weights(column, name)
      end
      counts = rows.map { |row| row || raise Bio::ParseError.new("A column position is missing", format: FORMAT, entry_id: name.presence) }
      begin
        PFM.new(counts, "ACGT", name: name)
      rescue ex : ArgumentError
        raise Bio::ParseError.new(ex.message || "Invalid motif", format: FORMAT, entry_id: name.presence)
      end
    end

    private def self.weights(column : ::XML::Node, name : String) : Array(Float64)
      row = Array.new(4, 0.0)
      elements(column, "weight").each do |weight|
        symbol = weight["symbol"]?.try(&.downcase) || raise Bio::ParseError.new("A weight has no symbol", format: FORMAT, entry_id: name.presence)
        index = SYMBOLS[symbol]? || raise Bio::ParseError.new("Unknown symbol #{symbol.inspect}", format: FORMAT, entry_id: name.presence)
        value = weight.content.strip.to_f? || raise Bio::ParseError.new("Invalid weight #{weight.content.strip.inspect}", format: FORMAT, entry_id: name.presence)
        raise Bio::ParseError.new("Weight #{value} must be finite and not negative", format: FORMAT, entry_id: name.presence) unless value.finite? && value >= 0
        row[index] = value
      end
      row
    end
  end
end
