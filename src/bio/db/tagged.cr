require "../db"
require "../errors"

module Bio
  # Tag-indexed access to the fields of a flat-file entry, shared by
  # `Bio::NCBIDB` and `Bio::EMBLDB`.
  #
  # An entry is a list of fields, each a tag (the first `tag_size` columns of
  # its first line, stripped) and the text of its lines. A tag can occur more
  # than once, as GenBank `REFERENCE` does. Field text keeps every line as
  # read, tag column included, each ending in `\n` (CRLF becomes LF). The
  # terminator line `//` and blank lines are not part of any field.
  module TaggedFields
    # Width of the tag column.
    getter tag_size : Int32

    @fields = [] of {String, String}

    # Where each field of `@fields` starts: its line number, byte offset, and
    # whether that line ended in CRLF (so later line offsets can be counted
    # from the field's LF-only text).
    @field_starts = [] of {Int64, Int64, Bool}

    # Every tag in the entry, once each, in order of first appearance.
    def tags : Array(String)
      @fields.map(&.[0]).uniq!
    end

    # Returns `true` if the entry has a field with *tag*.
    def exists?(tag : String) : Bool
      @fields.any?(&.[0].==(tag))
    end

    # The text of each field with *tag*, in entry order.
    def fields(tag : String) : Array(String)
      @fields.compact_map { |(name, text)| text if name == tag }
    end

    # The text of every field with *tag* joined in entry order, or `nil` if
    # there is none.
    def get(tag : String) : String?
      found = fields(tag)
      found.join unless found.empty?
    end

    # The contents of every field with *tag*, without the tag column and with
    # each run of whitespace collapsed to one space, or `nil` if there is no
    # such field. *skip* drops that many lines first.
    #
    # ```
    # # A field "DEFINITION  Homo sapiens\n            mRNA.\n" with tag_size 12:
    # entry.fetch("DEFINITION") # => "Homo sapiens mRNA."
    # ```
    def fetch(tag : String, skip : Int32 = 0) : String?
      text = get(tag) || return
      String.build do |io|
        text.each_line.skip(skip).each { |line| io << tag_cut(line) << ' ' }
      end.split.join(' ')
    end

    # The contents of every field with *tag*, one item per line that starts a
    # new item and with continuation lines (indented past the tag column)
    # appended: joined with a space, or with nothing after a line ending in
    # `-`. Empty if there is no such field.
    def field_lines(tag : String) : Array(String)
      items = [] of String
      fields(tag).each do |text|
        text.each_line do |line|
          data = tag_cut(line)
          if items.empty? || !data.starts_with?(' ') && !data.empty?
            items << data.rstrip
          else
            data = data.strip
            items[-1] = items[-1].ends_with?('-') ? items[-1] + data : "#{items[-1]} #{data}"
          end
        end
      end
      items
    end

    # The tag of *line*: its first `tag_size` columns, stripped.
    protected def tag_get(line : String) : String
      tag_column(line).strip
    end

    # *line* without its tag column.
    protected def tag_cut(line : String) : String
      line.size <= @tag_size ? "" : line[@tag_size..].chomp
    end

    private def tag_column(line : String) : String
      line.size <= @tag_size ? line : line[0, @tag_size]
    end

    # Yields the text of each field with *tag*, in entry order, with the line
    # number and byte offset of its first line in the input, and whether that
    # line ended in CRLF. Formats use this to report errors inside a field.
    protected def each_field_at(tag : String, & : String, Int64, Int64, Bool ->) : Nil
      @fields.each_with_index do |(name, text), index|
        next unless name == tag
        line_number, byte_offset, crlf = @field_starts[index]
        yield text, line_number, byte_offset, crlf
      end
    end

    # Returns *entry* if it is valid UTF-8. Otherwise raises
    # `Bio::ParseError` with *format* and the position of the first invalid
    # byte, counted from *line_number* and *byte_offset*, or with *lenient*
    # logs that error to *log* and returns *entry* with each invalid byte
    # replaced by U+FFFD. Field parsers match `Regex`es, which raise
    # `ArgumentError` on invalid UTF-8, so entries are checked first.
    def self.checked_encoding(entry : String, *, format : String, line_number : Int64, byte_offset : Int64,
                              lenient : Bool, log : ::Log) : String
      return entry if entry.valid_encoding?
      reader = Char::Reader.new(entry)
      while reader.has_next? && !reader.error
        reader.next_char
      end
      position = reader.pos
      error = ParseError.new("Entry is not valid UTF-8", format: format,
        line_number: line_number + entry.to_slice[0, position].count('\n'.ord.to_u8),
        byte_offset: byte_offset + position)
      raise error unless lenient
      log.warn(exception: error) { "#{error.message}; replaced invalid bytes with U+FFFD" }
      entry.scrub
    end

    private def check_tag_size(tag_size : Int32) : Nil
      raise ArgumentError.new("tag_size must be positive") unless tag_size > 0
    end

    private def terminator?(line : String) : Bool
      line.rstrip == "//"
    end
  end

  # Base class for entries in NCBI-style tagged flat files: GenBank, GenPept,
  # and (through `Bio::KEGGDB`) KEGG.
  #
  # A field starts at a line whose first character is a letter, `/`, or `*`;
  # indented lines continue it. Within a field, lines indented by fewer than
  # `tag_size` columns start subfields (GenBank `  ORGANISM` under `SOURCE`),
  # which `#subfields` separates.
  #
  # ```
  # class Locus < Bio::NCBIDB
  #   def initialize(text : String)
  #     super(text, 12)
  #   end
  #
  #   def entry_id : String?
  #     fetch("LOCUS").try(&.split.first?)
  #   end
  #
  #   def definition : String?
  #     fetch("DEFINITION")
  #   end
  #
  #   def to_biosequence : Bio::Sequence
  #     Bio::Sequence.new("", entry_id: entry_id, definition: definition)
  #   end
  # end
  #
  # entry = Locus.new("LOCUS       AB000001  10 bp\nDEFINITION  A demo\n            entry.\n//\n")
  # entry.tags       # => ["LOCUS", "DEFINITION"]
  # entry.definition # => "A demo entry."
  # ```
  #
  # Text before the first field (an indented first line) raises
  # `Bio::ParseError` with *format* and the line's position, counted from
  # *line_number* and *byte_offset*, the position of *entry* in its input.
  abstract class NCBIDB < DB
    include TaggedFields

    def initialize(entry : String, tag_size : Int32, *, format : String = "NCBI",
                   line_number : Int64 = 1_i64, byte_offset : Int64 = 0_i64)
      check_tag_size(tag_size)
      @tag_size = tag_size
      field = nil
      tag = ""
      offset = byte_offset
      entry.each_line(chomp: false).with_index do |raw, index|
        line = raw.chomp
        unless line.blank? || terminator?(line)
          if line[0].ascii_letter? || line[0] == '/' || line[0] == '*'
            @fields << {tag, field.to_s} if field
            field = String::Builder.new
            tag = tag_get(line)
            @field_starts << {line_number + index, offset, raw.ends_with?("\r\n")}
          end
          current = field || raise ParseError.new("Expected a field tag at the start of the entry",
            format: format, line_number: line_number + index, byte_offset: offset)
          current << line << '\n'
        end
        offset += raw.bytesize
      end
      @fields << {tag, field.to_s} if field
    end

    # Splits a field's text into its subfields: the first line and each line
    # indented by fewer than `tag_size` columns start one.
    def subfields(text : String) : Array(String)
      parts = [] of String
      text.each_line(chomp: false) do |line|
        indent = line.each_char.take_while(&.==(' ')).size
        if parts.empty? || (0 < indent < @tag_size && indent < line.chomp.size)
          parts << line
        else
          parts[-1] += line
        end
      end
      parts
    end
  end

  # Base class for KEGG flat-file entries: NCBI-style fields with a
  # 12-column tag.
  abstract class KEGGDB < NCBIDB
    # Width of KEGG's tag column.
    TAG_SIZE = 12

    def initialize(entry : String, tag_size : Int32 = TAG_SIZE, *, format : String = "KEGG",
                   line_number : Int64 = 1_i64, byte_offset : Int64 = 0_i64)
      super(entry, tag_size, format: format, line_number: line_number, byte_offset: byte_offset)
    end
  end

  # Base class for entries in EMBL-style flat files, where every line starts
  # with a two-letter line code: EMBL and UniProtKB.
  #
  # Each run of consecutive lines with the same code is one field. `XX`
  # spacer lines end a run and are dropped; reference line codes (`RN`, `RP`,
  # `RX`, `RA`, `RT`, `RL`, ...) all count as `R`, so each reference is one
  # field.
  #
  # ```
  # class Demo < Bio::EMBLDB
  #   def initialize(text : String)
  #     super(text, 5)
  #   end
  #
  #   def entry_id : String?
  #     fetch("ID").try(&.split(';').first?)
  #   end
  #
  #   def definition : String?
  #     fetch("DE")
  #   end
  #
  #   def to_biosequence : Bio::Sequence
  #     Bio::Sequence.new("", entry_id: entry_id, definition: definition)
  #   end
  # end
  #
  # entry = Demo.new("ID   X1; SV 1\nXX\nDE   A demo\nDE   entry.\n//\n")
  # entry.tags       # => ["ID", "DE"]
  # entry.definition # => "A demo entry."
  # ```
  #
  # A line without a line code (starting with whitespace) continues the
  # current field, as sequence data lines continue `SQ`. Where there is no
  # field to continue (first in the entry, or after `XX`) it raises
  # `Bio::ParseError` with *format* and its position.
  abstract class EMBLDB < DB
    include TaggedFields

    def initialize(entry : String, tag_size : Int32, *, format : String = "EMBL",
                   line_number : Int64 = 1_i64, byte_offset : Int64 = 0_i64)
      check_tag_size(tag_size)
      @tag_size = tag_size
      field = nil
      tag = ""
      offset = byte_offset
      entry.each_line(chomp: false).with_index do |raw, index|
        line = raw.chomp
        unless line.blank? || terminator?(line)
          # Sequence data lines have a blank code and continue the SQ field.
          code = line_code(line) || (field && tag) || raise ParseError.new("Expected a line code",
            format: format, line_number: line_number + index, byte_offset: offset)
          if code == "XX"
            @fields << {tag, field.to_s} if field
            field = nil
          else
            current = field
            if current.nil? || code != tag
              @fields << {tag, current.to_s} if current
              field = current = String::Builder.new
              tag = code
              @field_starts << {line_number + index, offset, raw.ends_with?("\r\n")}
            end
            current << line << '\n'
          end
        end
        offset += raw.bytesize
      end
      @fields << {tag, field.to_s} if field
    end

    # The line code of *line*, with reference codes as `R`, or `nil` if the
    # line has none.
    private def line_code(line : String) : String?
      return if line[0].ascii_whitespace?
      code = tag_get(line)
      code.size == 2 && code[0] == 'R' ? "R" : code
    end
  end
end
