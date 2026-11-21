require "./errors"
require "./alignment"
require "./alignment/consensus"
require "./io/report_text"
require "./alignment/factory"

module Bio
  # Runs ClustalW (`clustalw2`) and reads its `.aln` alignments.
  #
  # ```
  # aln = Bio::ClustalW.new(["-type=protein"]).align(sequences)
  # report = Bio::ClustalW::Report.new(File.read("example.aln"))
  # ```
  #
  # The command is `clustalw2 -align -infile=<input> -outfile=<output>
  # -output=clustal -newtree=<tree>`, then the caller's options in
  # ClustalW's `-name=value` form; see `Bio::Alignment::Factory`. The
  # options that name files or the output format (`-infile`, `-outfile`,
  # `-output`, `-newtree`, `-profile1`, `-profile2`, `-tree`, `-bootstrap`)
  # are reserved.
  class ClustalW < Alignment::Factory
    RESERVED_OPTIONS = %w[-infile -outfile -output -newtree -profile1 -profile2 -tree -bootstrap -align -options -help -check -quit]

    def default_program : String
      "clustalw2"
    end

    def output_format : Output
      Output::Clustal
    end

    def writes_output_file? : Bool
      true
    end

    def reserved?(option : String) : Bool
      Alignment::Factory.named?(option.downcase, RESERVED_OPTIONS)
    end

    def arguments(input : String, output : String) : Array(String)
      tree = File.join(File.dirname(output), "output.dnd")
      ["-align", "-infile=#{input}", "-outfile=#{output}", "-output=clustal", "-newtree=#{tree}"] + @options
    end

    # A ClustalW `.aln` alignment, as ClustalW, Clustal Omega, MUSCLE
    # (`-clw`), ProbCons (`-clustalw`), and T-Coffee write it.
    # BioRuby's `Bio::ClustalW::Report`.
    #
    # ```
    # report = Bio::ClustalW::Report.new(File.read("example1.aln"))
    # report.header                # => "CLUSTAL 2.0.9 multiple sequence alignment"
    # report.alignment.names.first # => "query"
    # report.match_line[46, 4]     # => ".: :"
    # ```
    #
    # The first non-blank line is the header; it must start with `CLUSTAL`,
    # or name a program and end with `multiple sequence alignment` (MUSCLE).
    # Blocks follow, separated by blank lines: one line per sequence, its
    # name, spaces, and residues, with an optional residue count (ClustalW's
    # `-seqnos=on`); then the conservation line (`*`, `:`, `.`, and spaces)
    # under the residue columns, which may be blank or missing. Every block
    # lists the same names in the same order, and its rows have the same
    # width.
    #
    # `match_line` joins the conservation lines, padded with spaces to each
    # block's width. Residue counts are checked against the residues read
    # (gaps are `-`). The alphabet is *alphabet* if given, or else
    # `Alignment#guess_alphabet`.
    #
    # Raises `Bio::ParseError` (format `ClustalW`) for a missing header, a
    # block whose names or widths differ from the first, a malformed row, a
    # residue count that does not match, or no sequences.
    class Report
      getter header : String
      getter alignment : Alignment
      getter match_line : String

      private ROW = /\A(\S+)[ \t]+(\S+)(?:[ \t]+(\d+))?[ \t]*\z/

      def initialize(input : String | IO, *, alphabet : Alignment::Alphabet? = nil)
        text = ReportText.read(input, "ClustalW")
        text.skip_blank
        header = text.gets || raise ParseError.new("Empty ClustalW alignment", format: "ClustalW")
        unless header.starts_with?("CLUSTAL") || header.rstrip.ends_with?("multiple sequence alignment")
          raise text.error("Expected a CLUSTAL header, not #{header.inspect}")
        end
        @header = header.strip
        names = [] of String
        residues = [] of String::Builder
        counts = [] of Int32
        match = String::Builder.new
        block = 0
        loop do
          text.skip_blank
          break if text.eof?
          rows = [] of {String, String, Int32?, Int32}
          while (line = text.peek) && !line.blank? && !line[0].whitespace?
            text.gets
            row = line.match(ROW) || raise text.error("Expected a sequence row: name, residues, and an optional count")
            rows << {row[1], row[2], row[3]?.try(&.to_i), row.begin(2)}
          end
          raise text.error("Expected a sequence row, not #{text.peek.inspect}", text.index) if rows.empty?
          width = rows[0][1].size
          column = rows[0][3]
          if block == 0
            names = rows.map(&.[0])
            residues = names.map { String::Builder.new }
            counts = names.map { 0 }
          elsif rows.map(&.[0]) != names
            raise text.error("Block #{block + 1} lists #{rows.map(&.[0]).join(", ")}, not #{names.join(", ")}", text.index - 1)
          end
          rows.each_with_index do |(name, seq, count, _), index|
            raise text.error("Row #{name} has #{seq.size} columns, not #{width}", text.index - rows.size + index) unless seq.size == width
            residues[index] << seq
            counts[index] += seq.count { |char| char != '-' && char != '.' }
            if count && count != counts[index]
              raise text.error("Row #{name} ends at residue #{count}, not #{counts[index]}", text.index - rows.size + index)
            end
          end
          if (line = text.peek) && !line.blank? && line[0].whitespace?
            text.gets
            conservation = line[column, width]? || ""
            unless conservation.each_char.all?(&.in?('*', ':', '.', ' '))
              raise text.error("Invalid conservation line #{line.inspect}")
            end
            match << conservation.ljust(width)
          else
            match << " " * width
          end
          block += 1
        end
        raise text.error("ClustalW alignment without sequences") if names.empty?
        pairs = names.zip(residues.map(&.to_s))
        raw = Alignment.new(pairs, alphabet: alphabet)
        @alignment = alphabet ? raw : raw.copy_with(alphabet: raw.guess_alphabet)
        @match_line = match.to_s
      end

      # Reads the file at *path*.
      def self.open(path : Path | String, *, alphabet : Alignment::Alphabet? = nil) : self
        File.open(path, "rb") { |file| new(file, alphabet: alphabet) }
      end

      # The row at *index* as a `Bio::Sequence` named by its row name (its
      # `definition` and `entry_id`). BioRuby's `get_sequence`.
      def get_sequence(index : Int) : Bio::Sequence
        row = @alignment[index]
        Bio::Sequence.new(row.seq, entry_id: row.name, definition: row.name)
      end
    end
  end
end
