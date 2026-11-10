require "../errors"
require "./multi_fasta"
require "./fasta"

module Bio
  class Alignment
    # A2M aligned FASTA. Lowercase insertions are removed from the alignment
    # columns; uppercase residues, `-`, and `.` remain aligned.
    class A2MFormat
      getter alignment : Alignment
      getter insertions : Hash(String, String)
      getter entries : Array({String, String})

      def initialize(input : String | IO)
        fasta = MultiFastaFormat.new(input, format: "A2M")
        @entries = fasta.entries
        @insertions = {} of String => String
        rows = fasta.entries.map do |name, sequence|
          aligned = String::Builder.new
          insertion = String::Builder.new
          sequence.each_char do |char|
            if char.ascii_lowercase?
              insertion << char
            else
              aligned << char
            end
          end
          @insertions[name] = insertion.to_s
          {name, aligned.to_s}
        end
        @alignment = Alignment.new(rows)
      end

      def write(io : IO) : Nil
        @entries.each do |name, sequence|
          io << '>' << name << '\n' << sequence << '\n'
        end
      end

      def to_s : String
        String.build { |io| write(io) }
      end
    end
  end
end
