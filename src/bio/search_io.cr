require "./errors"
require "./io/flat_file"
require "./blast"
require "./hmmer"
require "./fasta_search"
require "./blat"
require "./search_io/model"
require "./search_io/adapters"
require "./search_io/hmmer3"
require "./search_io/exonerate"
require "./search_io/hhsuite"

module Bio
  # One result model, `QueryResult` → `Hit` → `HSP` → `Fragment`, over the
  # search and alignment report layouts the shard reads:
  #
  # | Layout | `Format` | Program |
  # | --- | --- | --- |
  # | BLAST text, tabular (`-outfmt 6`/`7`), XML (`-outfmt 5`) | `BlastText`, `BlastTabular`, `BlastXML` | BLAST+, legacy `blastall`, WU-BLAST (`WuBlast`) |
  # | BLAST XML2 (`-outfmt 14`/`16`) | `BlastXML2` | BLAST+ |
  # | HMMER 2 text | `Hmmer2` | `hmmpfam`, `hmmsearch` |
  # | HMMER 3 text, `--tblout`, `--domtblout` | `Hmmer3Text`, `Hmmer3Tblout`, `Hmmer3Domtblout` | `hmmsearch`, `hmmscan`, `phmmer` |
  # | FASTA `-m 10` | `Fasta` | `fasta36`, `ssearch36`, ... |
  # | Exonerate `vulgar:` and `cigar:` | `Exonerate` | `exonerate` |
  # | PSL and PSLX | `BlatPsl` | `blat` |
  # | InterProScan 5 XML | `InterProScanXML` | `interproscan` |
  # | HH-suite HHR | `Hhr` | `hhsearch`, `hhblits` |
  #
  # ```
  # Bio::SearchIO.each(File.open("hits.out")) do |result|
  #   result.each do |hit|
  #     hit.hsps.each { |hsp| puts "#{result.id}\t#{hit.id}\t#{hsp.query_span.to_range}\t#{hsp.evalue}" }
  #   end
  # end
  # ```
  #
  # The layout is detected from the first bytes, or given as *format*. The
  # three XML layouts need `require "bio-crystal/bio/search_io/xml"`, which
  # is opt-in like `bio-crystal/bio/blast/xml`; everything else is in `require "bio-crystal"`. Nothing
  # needs the search programs installed.
  #
  # The v1 report types (`Bio::Blast::Report`, `Bio::HMMER::Report`,
  # `Bio::Fasta::Report`, `Bio::Blat::Report`) are unchanged; `.adapt`
  # converts one to this model without losing a documented field (see
  # `BlastAdapter`, `Hmmer2Adapter`, `FastaAdapter`, `BlatAdapter`).
  #
  # ## Coordinates
  #
  # Every span is zero-based and half-open with a strand (see `Fragment`),
  # whatever the layout counts, so the same alignment gives the same spans in
  # any layout that reports it.
  module SearchIO
    # :nodoc:
    alias XMLHandler = IO, Proc(QueryResult, Nil) -> Nil

    @@xml_handlers = {} of Format => XMLHandler

    # :nodoc:
    #
    # Lets `SearchIO.each` read *format*; `bio-crystal/bio/search_io/xml`
    # registers the XML layouts.
    def self.register_xml(format : Format, &handler : XMLHandler) : Nil
      @@xml_handlers[format] = handler
    end

    # Returns the layout of a report from its first bytes, or `nil`.
    #
    # Only the start of *head* is read: the first line or two for most
    # layouts, and the first few kilobytes for FASTA `-m 10`.
    def self.detect(head : String | Bytes) : Format?
      text = head.is_a?(String) ? head : String.new(head)
      text = text.lstrip
      return if text.empty?
      if text.starts_with?('<')
        return Format::BlastXML2 if text.includes?("<BlastXML2") || text.includes?("<BlastOutput2")
        return Format::BlastXML if text.includes?("<BlastOutput>") || text.includes?("<BlastOutput ")
        return Format::InterProScanXML if text.includes?("<protein-matches")
        return
      end
      first = text.each_line.first? || ""
      return Format::Hmmer3Text if text.matches?(/\A# \w+ :: /) && text.includes?("HMMER 3")
      if first.starts_with?('#') && first.includes?("--- full sequence ---") || text.starts_with?("# target name")
        return text.includes?("this domain") || text.includes?("tlen") ? Format::Hmmer3Domtblout : Format::Hmmer3Tblout
      end
      return Format::Hmmer2 if first.matches?(/\Ahmm(?:pfam|search|calibrate|build) - /)
      return Format::Hhr if text.matches?(/\AQuery\s+\S+/) && text.includes?("Match_columns")
      return Format::Exonerate if text.includes?("C4 Alignment:") || text.matches?(/^(?:vulgar|cigar): \S+ \d+ \d+ [+\-.] /m) ||
                                  text.includes?("[exonerate ")
      return Format::BlatPsl if first.starts_with?("psLayout version") || first.matches?(/\A\d+(?:\t\d+){7}\t[+\-]{1,2}\t/)
      return Format::Fasta if text.matches?(/^\s*\d+>>>/m)
      Blast.detect(text.to_slice).try do |format|
        case format
        in .text?     then Format::BlastText
        in .tabular?  then Format::BlastTabular
        in .xml?      then Format::BlastXML
        in .wu_blast? then Format::WuBlast
        end
      end
    end

    # Yields each query's `QueryResult` from *input* (a report's text or an
    # `IO`; gzip is decompressed). *format* defaults to what `.detect` finds.
    #
    # Detection looks at the first kilobytes; an `IO` that cannot be peeked
    # at is read into memory first.
    #
    # Raises `Bio::FormatDetectionError` if detection fails, `ArgumentError`
    # for an XML layout before `bio-crystal/bio/search_io/xml` is required,
    # and `Bio::ParseError` for malformed reports.
    def self.each(input : String | IO, format : Format? = nil, &block : QueryResult ->) : Nil
      io = input.is_a?(String) ? IO::Memory.new(input) : input
      io = FlatFile.uncompressed(io, gzip: nil)
      unless format
        head = io.peek
        if head.nil? || head.size < 512
          io = IO::Memory.new(io.gets_to_end)
          head = io.peek || Bytes.empty
        end
        format = detect(head[0, Math.min(head.size, 8192)]) ||
                 raise FormatDetectionError.new("Unknown search report format (checked #{Format.names.join(", ")})")
      end
      dispatch(io, format, &block)
    end

    # Parses every query in *input*. See `.each`.
    def self.parse(input : String | IO, format : Format? = nil) : Array(QueryResult)
      results = [] of QueryResult
      each(input, format) { |result| results << result }
      results
    end

    # Parses *input*, which must hold exactly one query's results. Raises
    # `ArgumentError` for none or several.
    def self.read(input : String | IO, format : Format? = nil) : QueryResult
      results = parse(input, format)
      raise ArgumentError.new("Expected one query result, found #{results.size}") unless results.size == 1
      results.first
    end

    # Opens the file at *path* (decompressing gzip) and yields each query's
    # `QueryResult`. See `.each`.
    def self.open(path : Path | String, format : Format? = nil, &block : QueryResult ->) : Nil
      File.open(path, "rb") { |file| each(file, format, &block) }
    end

    # Parses the file at *path*.
    def self.parse_file(path : Path | String, format : Format? = nil) : Array(QueryResult)
      results = [] of QueryResult
      open(path, format) { |result| results << result }
      results
    end

    private def self.dispatch(io : IO, format : Format, &block : QueryResult ->) : Nil
      case format
      in .blast_text?, .blast_tabular?, .wu_blast?
        blast = format.blast_text? ? Blast::Format::Text : (format.wu_blast? ? Blast::Format::WUBlast : Blast::Format::Tabular)
        Blast.reader(io, format: blast).each do |report|
          BlastAdapter.adapt(report).each { |result| block.call(result) }
        end
      in .blast_xml?, .blast_xml2?, .inter_pro_scan_xml?
        handler = @@xml_handlers[format]? ||
                  raise ArgumentError.new("No reader for #{format.error_name}; require \"bio-crystal/bio/search_io/xml\"")
        handler.call(io, ->(result : QueryResult) { block.call(result); nil })
      in .hmmer2?
        Bio::HMMER.reports(io).each { |report| block.call(Hmmer2Adapter.adapt(report)) }
      in .hmmer3_text?
        HMMER3.parse_text(io) { |result| block.call(result) }
      in .hmmer3_tblout?
        HMMER3.parse_tblout(io).each { |result| block.call(result) }
      in .hmmer3_domtblout?
        HMMER3.parse_domtblout(io).each { |result| block.call(result) }
      in .fasta?
        Bio::Fasta::Report.parse(io).each { |report| block.call(FastaAdapter.adapt(report)) }
      in .exonerate?
        Exonerate.parse(io) { |result| block.call(result) }
      in .blat_psl?
        BlatAdapter.adapt(Bio::Blat::Report.new(io)).each { |result| block.call(result) }
      in .hhr?
        HHsuite.parse(io).each { |result| block.call(result) }
      end
    end
  end
end
