require "xml"
require "./reader"

# :nodoc:
lib LibXML
  fun xmlGetLineNo(node : Node*) : LibC::Long
end

module Bio::Blast
  # Reads NCBI BLAST XML reports (BLAST+ `-outfmt 5`, legacy
  # `blastall -m 7`) with libxml2's streaming `XML::Reader`.
  #
  # This file is not part of `require "bio-crystal"`, because requiring
  # `xml` links libxml2 into every program:
  #
  # ```
  # require "bio-crystal"
  # require "bio-crystal/bio/blast/xml"
  #
  # Bio::Blast::XMLReader.open("hits.xml") do |reader|
  #   reader.each { |report| puts "#{report.query_def}: #{report.hits.size} hits" }
  # end
  # ```
  #
  # Requiring it also lets `Bio::Blast.reader` and `.open` read XML.
  #
  # The reader parses one element at a time and holds only the report being
  # built, so a search of many queries reads in bounded memory. Each query is
  # one `Report`; consecutive `<Iteration>`s of the same query (PSI-BLAST
  # rounds) are its iterations. A report takes the program, version,
  # reference, database, and parameters from the document header, and its
  # query from `Iteration_query-ID`, `-def`, and `-len`, or from the header's
  # `BlastOutput_query-*` when the iteration has none (BLAST before 2.2.14).
  # Several documents one after another, as legacy `blastall` writes for
  # several queries, are read in turn.
  #
  # Two quirks of BLAST's XML are undone so that reports agree with the
  # other formats:
  #
  # * on a negative frame, BLAST+ writes the translated coordinates
  #   low-to-high; they are swapped into alignment order (see `Hsp`);
  # * `blastall` 2.2.14 to 2.2.18 left out the `<Iteration>` of a query
  #   without hits. When the iteration numbers of such a document skip, an
  #   empty report stands in for each missing one, with the header's query
  #   for the first query and none for later ones, as BioRuby does.
  #
  # The parser is strict and never loads external DTDs or entities.
  # Malformed XML, a root other than `<BlastOutput>` (such as BLAST XML2,
  # `-outfmt 16`), an invalid number, and an `<Hsp>` without its score,
  # E-value, or coordinates raise `Bio::ParseError` (format `BLAST XML`,
  # with the line and the query as entry). Unknown elements are skipped.
  class XMLReader < Reader
    private OPTIONS = ::XML::ParserOptions::NONET | ::XML::ParserOptions::NOWARNING

    # Serves one XML document from the buffer: ends after the line that
    # closes `</BlastOutput>`, so documents written one after another can be
    # parsed in turn. Never closes the buffer's `IO`.
    private class DocumentIO < IO
      @finished = false
      @line = IO::Memory.new
      @offset = 0

      def initialize(@input : FlatFile::Buffer, @max_line_size : Int64?)
      end

      def read(slice : Bytes) : Int32
        count = 0
        while count < slice.size
          if @offset >= @line.bytesize
            break if @finished || !next_line
          end
          available = @line.to_slice[@offset..]
          chunk = Math.min(available.size, slice.size - count)
          slice[count, chunk].copy_from(available[0, chunk])
          @offset += chunk
          count += chunk
        end
        count
      end

      def write(slice : Bytes) : Nil
        raise IO::Error.new("Read-only")
      end

      private def next_line : Bool
        @line.clear
        @offset = 0
        begin
          return false unless @input.read_line(@line, @max_line_size)
        rescue ex : FlatFile::Buffer::LimitError
          raise ParseError.new("Line longer than #{ex.limit} bytes", format: Format::XML.error_name,
            line_number: @input.line_number, byte_offset: @input.byte_offset)
        end
        @finished = true if String.new(@line.to_slice).includes?("</BlastOutput>")
        true
      end
    end

    # The fields of one element group (`Hsp`, `Hit`, ...) as they are read:
    # each value with the line of its element, for errors.
    private alias Fields = Hash(String, {String, Int64?})

    @max_line_size : Int64?
    @xml : ::XML::Reader? = nil
    @queue = Deque(Report).new
    @done = false

    # Header of the current document.
    @header = Fields.new
    @parameter_fields = Fields.new
    @parameters : Parameters? = nil

    # The report being built.
    @iterations = [] of Iteration
    @query : {String?, String?, Int64?}? = nil
    @first_query_used = false
    @previous_num = 0

    # Elements being read.
    @hsp = Fields.new
    @hsps = [] of Hsp
    @hit = Fields.new
    @hits = [] of Hit
    @iteration = Fields.new
    @statistics = Fields.new
    @text = IO::Memory.new
    @root_checked = false

    # Reads *io*, decompressing it if it is gzip (see
    # `Bio::FlatFile.uncompressed`). *max_line_size* caps one line of XML.
    def self.new(io : IO, *, gzip : Bool? = nil, sync_close : Bool = false, max_line_size : Int? = nil) : self
      if max_line_size && max_line_size <= 0
        raise ArgumentError.new("max_line_size must be positive")
      end
      buffer, closer = buffer(io, gzip, sync_close)
      new(buffer, closer, max_line_size.try(&.to_i64))
    end

    # Opens the file at *path*, yields a reader over it, and closes the file
    # when the block returns.
    def self.open(path : Path | String, *, gzip : Bool? = nil, max_line_size : Int? = nil, & : self -> T) : T forall T
      File.open(path, "rb") do |file|
        reader = new(file, gzip: gzip, max_line_size: max_line_size)
        begin
          yield reader
        ensure
          reader.close
        end
      end
    end

    # :nodoc:
    def initialize(input : FlatFile::Buffer, closer : IO?, @max_line_size : Int64?)
      super(input, closer)
    end

    def format : Format
      Format::XML
    end

    # Parses and returns the next report, or `Iterator::Stop::INSTANCE` at the
    # end of the input.
    def next : Report | Iterator::Stop
      loop do
        return @queue.shift unless @queue.empty?
        return stop if @done
        step
      end
    end

    # Reads XML nodes until a report is queued or the input ends.
    private def step : Nil
      xml = @xml || start_document || return
      while @queue.empty?
        unless xml.read
          raise_xml_error(xml)
          finish_document
          return
        end
        case xml.node_type
        when .element?
          name = xml.name
          check_root(name)
          @text.clear
          end_element(name) if xml.empty_element?
        when .text?, .cdata?, .significant_whitespace?
          @text << xml.value
        when .end_element?
          end_element(xml.name)
          @text.clear
        end
      end
    end

    # Starts the next document, or returns `nil` (and ends) if only
    # whitespace is left.
    private def start_document : ::XML::Reader?
      loop do
        head = @input.peek(1)
        if head.empty?
          @done = true
          return
        end
        break unless head[0].unsafe_chr.ascii_whitespace?
        @input.read(Bytes.new(1))
      end
      document = DocumentIO.new(@input, @max_line_size)
      @root_checked = false
      @header = Fields.new
      @parameter_fields = Fields.new
      @parameters = nil
      @first_query_used = false
      @previous_num = 0
      @xml = ::XML::Reader.new(document, OPTIONS)
    end

    private def finish_document : Nil
      unless @root_checked
        raise ParseError.new("Empty XML document", format: Format::XML.error_name,
          line_number: @input.line_number, byte_offset: @input.byte_offset)
      end
      flush_report
      @xml = nil
    end

    private def check_root(name : String) : Nil
      return if @root_checked
      @root_checked = true
      return if name == "BlastOutput"
      raise error("Expected <BlastOutput>, found <#{name}> (only BLAST XML, -outfmt 5, is supported)")
    end

    private def raise_xml_error(xml : ::XML::Reader) : Nil
      return if xml.errors.empty?
      first = xml.errors.first
      raise ParseError.new("Malformed XML: #{first.message}", format: Format::XML.error_name,
        line_number: first.line_number.to_i64, entry_id: entry_id)
    end

    # Elements that only hold other elements.
    private CONTAINERS = {"BlastOutput_param", "BlastOutput_iterations", "BlastOutput_mbstat",
                          "Hit_hsps", "Iteration_hits", "Iteration_stat"}

    private def end_element(name : String) : Nil
      case name
      when "Hsp"
        @hsps << build_hsp
        @hsp = Fields.new
      when "Hit"
        @hits << build_hit
        @hit = Fields.new
        @hsps = [] of Hsp
      when "Iteration"
        end_iteration
      else
        store_field(name) unless CONTAINERS.includes?(name)
      end
    end

    # Keeps the text of a leaf element, such as `Hsp_score`, in its group.
    private def store_field(name : String) : Nil
      group, _, key = name.partition('_')
      fields = case group
               when "BlastOutput" then @header
               when "Parameters"  then @parameter_fields
               when "Iteration"   then @iteration
               when "Hit"         then @hit
               when "Hsp"         then @hsp
               when "Statistics"  then @statistics
               end
      fields[key] = {@text.to_s, node_line} if fields
    end

    private def parameters : Parameters
      f = @parameter_fields
      Parameters.new(matrix: text?(f, "matrix"), expect: float?(f, "expect"), inclusion: float?(f, "include"),
        sc_match: int32?(f, "sc-match"), sc_mismatch: int32?(f, "sc-mismatch"),
        gap_open: float?(f, "gap-open"), gap_extend: float?(f, "gap-extend"), filter: text?(f, "filter"),
        pattern: text?(f, "pattern"), entrez_query: text?(f, "entrez-query"))
    end

    private def build_hsp : Hsp
      f = @hsp
      query_frame = int32?(f, "query-frame")
      hit_frame = int32?(f, "hit-frame")
      query_from, query_to = ordered(int64!(f, "query-from"), int64!(f, "query-to"), query_frame)
      hit_from, hit_to = ordered(int64!(f, "hit-from"), int64!(f, "hit-to"), hit_frame)
      Hsp.new(num: int32?(f, "num") || @hsps.size + 1,
        bit_score: float!(f, "bit-score"), score: int32?(f, "score"), evalue: float!(f, "evalue"),
        query_from: query_from, query_to: query_to, hit_from: hit_from, hit_to: hit_to,
        query_frame: query_frame, hit_frame: hit_frame,
        identity: int32?(f, "identity"), positive: int32?(f, "positive"), gaps: int32?(f, "gaps"),
        align_len: int32?(f, "align-len"), density: int32?(f, "density"),
        pattern_from: int64?(f, "pattern-from"), pattern_to: int64?(f, "pattern-to"),
        qseq: text?(f, "qseq"), hseq: text?(f, "hseq"), midline: text?(f, "midline"))
    end

    # Puts a negative frame's coordinates in alignment order (high to low).
    private def ordered(from : Int64, to : Int64, frame : Int32?) : {Int64, Int64}
      frame && frame < 0 && from < to ? {to, from} : {from, to}
    end

    private def build_hit : Hit
      f = @hit
      Hit.new(num: int32?(f, "num") || @hits.size + 1, hsps: @hsps, hit_id: text?(f, "id"),
        definition: text?(f, "def"), accession: text?(f, "accession"), len: int64?(f, "len"))
    end

    # Adds the finished iteration to its query's report, starting a new
    # report when the query changes.
    private def end_iteration : Nil
      f = @iteration
      num = int32?(f, "iter-num") || 1
      own_query = f.has_key?("query-ID") || f.has_key?("query-def") || f.has_key?("query-len")
      query = own_query ? {text?(f, "query-ID"), text?(f, "query-def"), int64?(f, "query-len")} : header_query
      if @query != query || @iterations.empty?
        flush_report
        if own_query
          # blastall 2.2.14 to 2.2.18 skip the iterations of queries without hits.
          (@previous_num + 1...num).each do |missing|
            stand_in = @first_query_used ? {nil, nil, nil} : header_query
            @first_query_used = true
            @queue << report([Iteration.new(num: missing)], stand_in)
          end
        end
        @query = query
        @first_query_used = true
      end
      statistics = Statistics.new(db_num: int64?(@statistics, "db-num"), db_len: int64?(@statistics, "db-len"),
        hsp_len: int64?(@statistics, "hsp-len"), eff_space: float?(@statistics, "eff-space"),
        kappa: float?(@statistics, "kappa"), lambda: float?(@statistics, "lambda"),
        entropy: float?(@statistics, "entropy"))
      @iterations << Iteration.new(num: num, hits: @hits, statistics: statistics,
        message: text?(f, "message").presence, query_id: query[0], query_def: query[1], query_len: query[2])
      @previous_num = num
      @iteration = Fields.new
      @statistics = Fields.new
      @hits = [] of Hit
    end

    private def flush_report : Nil
      return if @iterations.empty?
      @queue << report(@iterations, @query || header_query)
      @iterations = [] of Iteration
      @query = nil
    end

    private def report(iterations : Array(Iteration), query : {String?, String?, Int64?}) : Report
      parameters = @parameters ||= self.parameters
      Report.new(format: Format::XML, iterations: iterations, program: text?(@header, "program"),
        version: text?(@header, "version"), reference: text?(@header, "reference"), db: text?(@header, "db"),
        query_id: query[0], query_def: query[1], query_len: query[2], parameters: parameters)
    end

    private def header_query : {String?, String?, Int64?}
      {text?(@header, "query-ID"), text?(@header, "query-def"), int64?(@header, "query-len")}
    end

    private def entry_id : String?
      text?(@iteration, "query-def") || @query.try(&.[1]) || text?(@header, "query-def")
    end

    # The line where the current element starts (libxml's own parser line is
    # ahead of it), or `nil` if unknown.
    private def node_line : Int64?
      xml = @xml || return
      node = LibXML.xmlTextReaderCurrentNode(xml.to_unsafe)
      number = node ? LibXML.xmlGetLineNo(node).to_i64 : 0_i64
      number if number > 0
    end

    private def error(message : String, line : Int64? = node_line) : ParseError
      ParseError.new(message, format: Format::XML.error_name, line_number: line, entry_id: entry_id)
    end

    private def text?(fields : Fields, key : String) : String?
      fields[key]?.try(&.[0])
    end

    private def int64!(fields : Fields, key : String) : Int64
      int64?(fields, key) || raise error("<Hsp> without Hsp_#{key}")
    end

    private def float!(fields : Fields, key : String) : Float64
      float?(fields, key) || raise error("<Hsp> without Hsp_#{key}")
    end

    private def int64?(fields : Fields, key : String) : Int64?
      text, line = fields[key]? || return
      Numbers.int64?(text) || raise error("Invalid #{key} #{text.inspect}", line)
    end

    private def int32?(fields : Fields, key : String) : Int32?
      text, line = fields[key]? || return
      Numbers.int32?(text) || raise error("Invalid #{key} #{text.inspect}", line)
    end

    private def float?(fields : Fields, key : String) : Float64?
      text, line = fields[key]? || return
      Numbers.float?(text) || raise error("Invalid #{key} #{text.inspect}", line)
    end
  end

  register_reader(Format::XML) { |buffer, closer, max_line_size| XMLReader.new(buffer, closer, max_line_size) }
end
