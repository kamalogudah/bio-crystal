require "log"
require "../errors"

module Bio::GeneModel
  # :nodoc:
  #
  # Line iteration and strict/lenient error handling shared by the genomic
  # text parsers (refFlat, cytoBand, HGNC, GeneID, GeneMark).
  module Text
    # Yields each line without its terminator, with its 1-based number and
    # the byte offset where it starts. Blank lines are skipped.
    def self.each_line(io : IO, & : String, Int64, Int64 ->) : Nil
      number = 0_i64
      offset = 0_i64
      io.each_line(chomp: false) do |raw|
        number += 1
        start = offset
        offset += raw.bytesize
        line = raw.chomp
        next if line.strip.empty?
        yield line, number, start
      end
    end

    # Raises *error* unless *lenient*, in which case it is logged to
    # `Log.for(source)` with the recovery *action*.
    def self.recover(error : ParseError, lenient : Bool, source : String, action : String) : Nil
      raise error unless lenient
      ::Log.for(source).warn(exception: error) { "#{error.message}; #{action}" }
    end

    def self.int(text : String, what : String, format : String, line : Int64, offset : Int64) : Int64
      text.to_i64? || raise ParseError.new("#{what} #{text.inspect} is not an integer", format: format, line_number: line, byte_offset: offset)
    end

    def self.strand(text : String, format : String, line : Int64, offset : Int64) : Strand
      return Strand::Forward if text == "+"
      return Strand::Reverse if text == "-"
      raise ParseError.new("Strand #{text.inspect} is not + or -", format: format, line_number: line, byte_offset: offset)
    end
  end
end
