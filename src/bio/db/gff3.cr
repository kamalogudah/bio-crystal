require "log"
require "../errors"
require "../format_detector"
require "../io/flat_file"
require "../sequence"
require "./fasta"

module Bio
  # Streaming GFF3 input: feature lines, directives, multi-line features with
  # their `Parent` relations, and the optional `##FASTA` section.
  #
  # ```
  # gff = <<-GFF
  #   ##gff-version 3
  #   ##sequence-region ctg1 1 20
  #   ctg1\t.\tgene\t2\t18\t.\t+\t.\tID=gene1;Name=demo%3B1
  #   ctg1\t.\tmRNA\t2\t18\t.\t+\t.\tID=mrna1;Parent=gene1
  #   ctg1\t.\tCDS\t2\t7\t.\t+\t0\tID=cds1;Parent=mrna1
  #   ctg1\t.\tCDS\t12\t17\t.\t+\t0\tID=cds1;Parent=mrna1
  #   ##FASTA
  #   >ctg1
  #   GATGAAAGTAGCCCTAAGCT
  #   GFF
  #
  # reader = Bio::GFF3::Reader.new(IO::Memory.new(gff))
  # reader.each do |record|
  #   record.type          # => "gene", then "mRNA", "CDS", "CDS"
  #   record.span.to_range # => 1...18, 1...18, 1...7, 11...17
  #   record.parent_ids    # => [], ["gene1"], ["mrna1"], ["mrna1"]
  # end
  # reader.sequence_regions.first.span.to_range # => 0...20
  #
  # reader = Bio::GFF3::Reader.new(IO::Memory.new(gff))
  # block = reader.blocks.first
  # gene = block["gene1"]
  # gene.name                         # => "demo;1"
  # block.children(gene).map(&.id)    # => ["mrna1"]
  # block["cds1"].to_feature.position # => "join(2..7,12..17)"
  #
  # reader = Bio::GFF3::Reader.new(IO::Memory.new(gff))
  # record = reader.annotated_sequences.first
  # cds = record.splice(record.features.last)
  # cds.seq           # => "ATGAAACCCTAA"
  # cds.translate.seq # => "MKP*"
  # ```
  #
  # `Reader` is the entry point. It yields one `Record` per feature line and
  # holds only that line, so memory does not grow with the input; directives
  # it passes are kept (`#version`, `#sequence_regions`, `#directives`).
  # `Reader#blocks` groups records into `Block`s, which join the lines of a
  # multi-line feature into one `Feature` and resolve `Parent` and
  # `Derives_from`; `Reader#sequences` and `Reader#annotated_sequences` read
  # the `##FASTA` section.
  #
  # ## Coordinates
  #
  # GFF3 `start` and `end` are one-based and closed; every API here holds
  # them as zero-based, half-open `Bio::Span`s, converted with
  # `Bio::Span.from_one_based` where a line is parsed, and nowhere else.
  # `start` must not exceed `end`. The strand column (`+`, `-`, `.`, `?`) is
  # the span's `Bio::Strand`. `##sequence-region` and `Target` positions are
  # converted the same way. A zero-length feature (an insertion site, which
  # GFF3 writes with `start == end`) reads as the one base it names.
  #
  # ## Format policy
  #
  # Records follow the GFF3 specification of the Sequence Ontology project
  # (version 1.26):
  #
  # * The first line is `##gff-version 3` (`3.1.26` and other `3.x` versions
  #   too). Other versions, such as GFF2 and GTF, are not read.
  # * A feature line has nine tab-separated columns: seqid, source, type,
  #   start, end, score, strand, phase, and attributes. `.` marks an empty
  #   source, score, phase, or attribute column. The seqid and type are
  #   required.
  # * The score is a floating-point number. The phase is `0`, `1`, or `2`,
  #   and a `CDS` line must have one.
  # * Attributes are `tag=value` pairs separated by `;`; a value may be a
  #   comma-separated list. Repeated tags are kept in order and not merged.
  #   A feature has at most one `ID`.
  # * `%` followed by two hexadecimal digits is an escaped byte in every
  #   column (`%3B` is `;`, `%09` a tab). Columns are split at tabs, the
  #   attributes at `;`, `=`, and `,`, and only then unescaped, so escaped
  #   separators are kept as text. The unescaped text must be valid UTF-8.
  # * Lines that share an `ID` are one feature (a CDS split over exons, for
  #   example), and must share the seqid and type. `Parent` and
  #   `Derives_from` name the `ID` of another feature. `###` ends a block:
  #   references never cross it, so a reader can resolve and release
  #   everything before it.
  # * `##FASTA`, or a line starting with `>`, ends the annotation; FASTA
  #   records follow, read by `Bio::Fasta::Reader`.
  # * Comment lines (`#`, other than the directives) and blank lines are
  #   ignored. LF and CRLF line endings are accepted, and the last line need
  #   not end with a newline.
  #
  # ## Errors
  #
  # Malformed input raises `Bio::ParseError` with the format (`"GFF3"`), the
  # line number and byte offset of the offending column, and, as the entry
  # ID, the line's `ID` when it has one. With `lenient: true` the reader logs
  # a warning to `Log` (source `bio.gff3`) and recovers instead:
  #
  # | Malformed input | Strict | Lenient |
  # | --- | --- | --- |
  # | First line is not `##gff-version` | raises | reads on as GFF3 |
  # | `##gff-version` other than 3 | raises | raises |
  # | Malformed `##sequence-region` | raises | skips the directive |
  # | Eight columns (no attributes) | raises | reads the line without attributes |
  # | Fewer than eight or more than nine columns | raises | skips the line |
  # | Empty or `.` seqid or type; start or end not a positive integer; start after end | raises | skips the line |
  # | Score that is not a number | raises | reads it as `.` |
  # | Strand other than `+`, `-`, `.`, `?` | raises | reads it as `?` |
  # | Phase other than `0`, `1`, `2`, `.`; a `CDS` without a phase | raises | reads it as `.` |
  # | Attribute without `=`, or with an empty tag | raises | skips the attribute |
  # | `%` not followed by two hexadecimal digits | raises | keeps the text as written |
  # | Text that is not valid UTF-8 | raises | replaces invalid bytes with U+FFFD |
  # | More than one `ID` value | raises | keeps them; `id` is the first |
  # | Malformed `Target` | raises | keeps the attribute; `targets` leaves it out |
  # | Lines sharing an `ID` with another seqid or type (`Block`) | raises | skips the line |
  # | `Parent` or `Derives_from` naming no `ID` in the block (`Block`) | raises | keeps the attribute; the link is not resolved |
  # | Line longer than `max_line_size` | raises | raises |
  #
  # Errors in the FASTA section are `Bio::Fasta`'s (format `"FASTA"`, log
  # `bio.fasta`), with positions in the whole input.
  #
  # ## Conversion
  #
  # `Record#to_feature` and `Feature#to_feature` give a `Bio::Feature`: the
  # type as its key, the INSDC location of the line's span (`join(...)` over
  # the lines of a multi-line feature, inside `complement(...)` on the
  # reverse strand), and one qualifier per attribute value, in order. The
  # source, score, phase, and a `.` or `?` strand have no INSDC counterpart
  # and stay on the `Record`. `Reader#annotated_sequences` attaches the
  # features to the FASTA record whose `entry_id` is their seqid; one
  # marked `Is_circular=true` makes its sequence circular.
  #
  # ## Detection
  #
  # Requiring this file registers `"GFF3"` with `Bio::FormatDetector`: input
  # whose first non-blank line is `##gff-version 3` (or `3.x`). A GFF3 file
  # is one annotation set rather than a stream of entries, so it has no
  # `Bio::FlatFile` entry class; read it with `Reader`.
  #
  # ## Not supported
  #
  # GFF2 and GTF (see `Bio::GeneID` and `Bio::GeneMark`). Writing is `Bio::GFF3::Writer` (records and directives only; it does not write `##FASTA`). `Gap` is kept as attribute text; aligning
  # with it is not ported. A feature crossing the origin of a circular
  # sequence (`end` past its length) keeps its one-based coordinates and
  # is not split.
  module GFF3
    # Name used for `Bio::ParseError#format` and `Bio::FormatDetector`.
    FORMAT_NAME = "GFF3"

    # The GFF version this module reads.
    VERSION = 3

    # Destination of lenient-mode warnings.
    Log = ::Log.for("bio.gff3")

    # Returns *text* with every `%XX` escape replaced by the byte it stands
    # for. Hexadecimal digits may be upper or lower case.
    #
    # Raises `ArgumentError` if a `%` is not followed by two hexadecimal
    # digits or the result is not valid UTF-8.
    #
    # ```
    # Bio::GFF3.unescape("Chromosome%20I%3B%20centromere") # => "Chromosome I; centromere"
    # ```
    def self.unescape(text : String) : String
      result = unescape(text.to_slice)
      if result.is_a?(Int32)
        raise ArgumentError.new("Invalid escape #{text[result, 3].inspect} at byte #{result} of #{text.inspect}")
      end
      raise ArgumentError.new("#{text.inspect} does not unescape to valid UTF-8") unless result.valid_encoding?
      result
    end

    # :nodoc:
    #
    # Unescapes *bytes*, returning the text or the index of the first `%`
    # that does not start a valid escape. The text may be invalid UTF-8.
    def self.unescape(bytes : Bytes) : String | Int32
      percent = bytes.index('%'.ord.to_u8)
      return String.new(bytes) unless percent

      String.build(bytes.size) do |io|
        io.write(bytes[0, percent])
        index = percent
        while index < bytes.size
          byte = bytes.unsafe_fetch(index)
          if byte == '%'.ord
            high = bytes[index + 1]?.try { |digit| hex_value(digit) }
            low = bytes[index + 2]?.try { |digit| hex_value(digit) }
            return index unless high && low
            io.write_byte((high << 4) | low)
            index += 3
          else
            io.write_byte(byte)
            index += 1
          end
        end
      end
    end

    private def self.hex_value(byte : UInt8) : UInt8?
      case byte
      when '0'.ord..'9'.ord then byte - '0'.ord
      when 'a'.ord..'f'.ord then byte - 'a'.ord + 10
      when 'A'.ord..'F'.ord then byte - 'A'.ord + 10
      end
    end

    # :nodoc:
    #
    # Parses a one-based coordinate: ASCII digits only, at least 1, and
    # within `Int64`.
    def self.parse_position(bytes : Bytes) : Int64?
      return if bytes.empty? || bytes.size > 19
      value = 0_i64
      bytes.each do |byte|
        return unless '0'.ord <= byte <= '9'.ord
        value = value &* 10 &+ (byte - '0'.ord)
      end
      value >= 1 ? value : nil
    end

    # Returns `true` if *head*, the first bytes of an input, starts with a
    # `##gff-version 3` line (after any blank lines). See "Detection" above.
    def self.detect?(head : Bytes) : Bool
      start = head.index { |byte| !byte.unsafe_chr.ascii_whitespace? } || return false
      prefix = "##gff-version".to_slice
      rest = head[start..]
      return false unless rest.size > prefix.size && rest[0, prefix.size] == prefix

      rest = rest[prefix.size..]
      blank = rest.index { |byte| byte != ' '.ord && byte != '\t'.ord } || return false
      return false if blank == 0 || rest[blank] != '3'.ord
      after = rest[blank + 1]?
      after.nil? || after == '.'.ord || after.unsafe_chr.ascii_whitespace?
    end
  end
end

require "./gff3/record"
require "./gff3/directive"
require "./gff3/feature"
require "./gff3/reader"

Bio::FormatDetector.register(Bio::GFF3::FORMAT_NAME) { |head| Bio::GFF3.detect?(head) }
