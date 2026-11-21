require "./gene_model/text"
require "./coordinates"

module Bio::UCSC
  # UCSC cytogenetic band tables (`cytoBand.txt`, `cytoBandIdeo.txt`).
  #
  # ```
  # text = "chr1\t0\t2300000\tp36.33\tgneg\nchr1\t2300000\t5400000\tp36.32\tgpos25\n"
  # map = Bio::UCSC::CytoBand.parse(text)
  # map.band_at("chr1", 2_400_000).name                    # => "p36.32"
  # map.locus("chr1", Bio::Span.new(1_000_000, 3_000_000)) # => "1p36.33-p36.32"
  # ```
  #
  # ## Format
  #
  # Five tab-separated columns: chromosome, start, end (zero-based
  # half-open), band name (`p36.33`; arm letter first), and Giemsa stain
  # (`gneg`, `gpos25`, `gpos50`, `gpos75`, `gpos100`, `acen`, `gvar`,
  # `stalk`). Blank lines and lines starting with `#` are skipped.
  #
  # ## Malformed rows
  #
  # | Row | Strict | Lenient |
  # | --- | --- | --- |
  # | Not five columns | raises | skipped |
  # | Start or end not an integer; start negative or `start >= end` | raises | skipped |
  # | Empty chromosome or band name | raises | skipped |
  # | Unknown stain | raises | kept; the stain is `Stain::Unknown` |
  # | Band overlapping the previous band of its chromosome | raises | skipped |
  #
  # Errors are `Bio::ParseError` (format `"cytoBand"`); lenient mode logs to
  # `Log` source `bio.cytoband`.
  module CytoBand
    enum Stain
      Gneg
      Gpos25
      Gpos50
      Gpos75
      Gpos100
      Acen
      Gvar
      Stalk
      Unknown

      def self.parse?(text : String) : Stain?
        case text
        when "gneg"    then Gneg
        when "gpos25"  then Gpos25
        when "gpos50"  then Gpos50
        when "gpos75"  then Gpos75
        when "gpos100" then Gpos100
        when "acen"    then Acen
        when "gvar"    then Gvar
        when "stalk"   then Stalk
        end
      end
    end

    struct Band
      getter chrom : String
      getter span : Span
      getter name : String
      getter stain : Stain
      getter line_number : Int64?

      def initialize(@chrom, @span, @name, @stain, @line_number = nil)
      end

      # `p` or `q` (the band name's first letter), or `nil` for a name that
      # does not start with one.
      def arm : Char?
        first = @name[0]?
        first if first == 'p' || first == 'q'
      end

      def centromere? : Bool
        @stain.acen?
      end
    end

    # The bands of every chromosome, sorted by position.
    class Map
      getter bands : Array(Band)

      def initialize(bands : Enumerable(Band))
        @by_chrom = {} of String => Array(Band)
        bands.each { |band| (@by_chrom[Map.key(band.chrom)] ||= [] of Band) << band }
        @by_chrom.each_value(&.sort_by!(&.span.start))
        @bands = @by_chrom.values.flatten
      end

      # `chr1` and `1` are the same chromosome here.
      protected def self.key(chrom : String) : String
        chrom.starts_with?("chr") ? chrom[3..] : chrom
      end

      def chromosomes : Array(String)
        @by_chrom.values.map(&.first.chrom)
      end

      # The bands of *chrom*, in order. Empty for an unknown chromosome.
      def bands(chrom : String) : Array(Band)
        @by_chrom[Map.key(chrom)]? || [] of Band
      end

      # The band holding the zero-based *position*, or `nil`.
      def band_at?(chrom : String, position : Int) : Band?
        bands(chrom).find(&.span.includes?(position))
      end

      # :ditto:
      #
      # Raises `KeyError`.
      def band_at(chrom : String, position : Int) : Band
        band_at?(chrom, position) || raise KeyError.new("No band at #{chrom}:#{position}")
      end

      # The bands overlapping *span*, in order.
      def bands_in(chrom : String, span : Span) : Array(Band)
        bands(chrom).select { |band| band.span.start < Math.max(span.stop, span.start + 1) && span.start < band.span.stop }
      end

      # The cytogenetic location of *span*: `"17q21.31"`, or
      # `"17q21.31-q21.32"` when it covers several bands. The chromosome's
      # `chr` prefix is dropped. `nil` if no band overlaps.
      def locus(chrom : String, span : Span) : String?
        found = bands_in(chrom, span)
        return if found.empty?
        text = "#{Map.key(chrom)}#{found.first.name}"
        found.size > 1 ? "#{text}-#{found.last.name}" : text
      end
    end

    def self.each(io : IO, *, lenient : Bool = false, & : Band ->) : Nil
      last = {} of String => Int64
      GeneModel::Text.each_line(io) do |line, number, offset|
        next if line.starts_with?('#')
        begin
          band = parse_line(line, number, offset, lenient)
          if (stop = last[band.chrom]?) && band.span.start < stop
            raise ParseError.new("Band #{band.name} overlaps the previous band of #{band.chrom}", format: "cytoBand", line_number: number, byte_offset: offset)
          end
          last[band.chrom] = band.span.stop
          yield band
        rescue error : ParseError
          GeneModel::Text.recover(error, lenient, "bio.cytoband", "skipping the row")
        end
      end
    end

    def self.parse(input : String | IO, *, lenient : Bool = false) : Map
      io = input.is_a?(String) ? IO::Memory.new(input) : input
      bands = [] of Band
      each(io, lenient: lenient) { |band| bands << band }
      Map.new(bands)
    end

    private def self.parse_line(line : String, number : Int64, offset : Int64, lenient : Bool) : Band
      fields = line.split('\t')
      unless fields.size == 5
        raise ParseError.new("Expected 5 columns, found #{fields.size}", format: "cytoBand", line_number: number, byte_offset: offset)
      end
      if fields[0].empty? || fields[3].empty?
        raise ParseError.new("Empty chromosome or band name", format: "cytoBand", line_number: number, byte_offset: offset)
      end
      start = GeneModel::Text.int(fields[1], "Start", "cytoBand", number, offset)
      stop = GeneModel::Text.int(fields[2], "End", "cytoBand", number, offset)
      unless 0 <= start < stop
        raise ParseError.new("Band #{start}...#{stop} is empty, reversed, or negative", format: "cytoBand", line_number: number, byte_offset: offset)
      end
      stain = Stain.parse?(fields[4])
      if stain.nil?
        error = ParseError.new("Unknown stain #{fields[4].inspect}", format: "cytoBand", line_number: number, byte_offset: offset)
        raise error unless lenient
        ::Log.for("bio.cytoband").warn(exception: error) { "#{error.message}; keeping the band as Unknown" }
        stain = Stain::Unknown
      end
      Band.new(fields[0], Span.new(start, stop), fields[3], stain, number)
    end
  end
end
