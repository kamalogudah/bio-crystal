require "log"
require "../errors"
require "../sequence"
require "../format_detector"
require "../io/flat_file"
require "./tagged"

module Bio
  # One entry of the NBRF/PIR sequence format.
  #
  # ```
  # entry = Bio::NBRF.new(">P1;DEMO1\nDemo protein.\nMKV LLA\n  GG*\n")
  # entry.seq_type   # => "P1"
  # entry.entry_id   # => "DEMO1"
  # entry.definition # => "Demo protein."
  # entry.seq        # => "MKVLLAGG"
  # entry.seq_class  # => Bio::Sequence::AA
  # entry.aaseq.seq  # => "MKVLLAGG"
  #
  # Bio::NBRF.to_nbrf(seq_type: "DL", entry_id: "X1", definition: "demo", seq: "acgt")
  # # => ">DL;X1\ndemo\nacgt*\n"
  # Bio::FlatFile.open(Bio::NBRF, "seqs.pir") { |file| file.each { |e| puts e.entry_id } }
  # ```
  #
  # An entry is a header line `>XX;ID`, where `XX` is the sequence type, a
  # description line, and the sequence, which may be broken into lines and
  # blocks and ends with `*`. Spaces, tabs, line breaks, and digits in the
  # sequence are dropped. The types are `P1` (protein), `F1` (protein
  # fragment), `DL` and `DC` (linear and circular DNA), `RL` and `RC` (linear
  # and circular RNA), `N1` (functional RNA), `N3` (tRNA), and `XX`
  # (unknown).
  #
  # Requiring this file registers `"NBRF"` (a first line `>XX;` with one of
  # those types) with `Bio::FormatDetector` and this class with
  # `Bio::FlatFile::AutoDetect`; FASTA detection does not match such input.
  #
  # A header that is not `>XX;ID` raises `Bio::ParseError` (format `"NBRF"`),
  # as does a sequence without its final `*` unless *lenient*, which logs
  # the error and keeps the sequence.
  #
  # ## Differences from BioRuby
  #
  # `#seq` is a `String`; `#naseq` and `#aaseq` give `Bio::Sequence::NA` and
  # `AA`, and raise `ArgumentError` (BioRuby: `RuntimeError`) for the other
  # kind. `#seq_class` is `Bio::Sequence::NA`, `Bio::Sequence::AA`, or `nil`
  # for an unknown type (BioRuby: `Bio::Sequence`). `#entry_overrun` is not
  # needed: `Bio::FlatFile` splits entries itself. The types `RL` and `RC`
  # are RNA, as the PIR documentation says (BioRuby's comment calls them
  # DNA).
  class NBRF < DB
    # Name used for `Bio::ParseError#format` and `Bio::FormatDetector`.
    FORMAT_NAME = "NBRF"

    # The sequence types and whether each is nucleic (`true`) or protein.
    SEQ_TYPES = {
      "P1" => false, "F1" => false,
      "DL" => true, "DC" => true, "RL" => true, "RC" => true, "N1" => true, "N3" => true,
    }

    # Destination of lenient-mode warnings.
    Log = ::Log.for("bio.nbrf")

    # The two-letter sequence type, such as `"P1"`.
    getter seq_type : String
    # The ID after `;` on the header line.
    getter entry_id : String
    # The description line.
    getter definition : String
    # The sequence lines as written, without the final `*` and the
    # whitespace around it.
    getter data : String
    # The residues, without whitespace, digits, or the final `*`.
    getter seq : String

    # Parses one entry. *line_number* and *byte_offset* are its position in
    # a larger input, for errors.
    def initialize(text : String, *, lenient : Bool = false, line_number : Int64 = 1_i64,
                   byte_offset : Int64 = 0_i64)
      text = TaggedFields.checked_encoding(text, format: FORMAT_NAME, line_number: line_number,
        byte_offset: byte_offset, lenient: lenient, log: Log)
      lines = text.lines(chomp: false)
      skipped = lines.index { |line| !line.blank? } || 0
      header = lines[skipped]?.try(&.chomp) || ""
      unless match = header.match(/\A>([A-Za-z0-9]{2});(\S*)\s*\z/)
        raise ParseError.new("Expected a header line \">XX;ID\"", format: FORMAT_NAME,
          line_number: line_number + skipped)
      end
      @seq_type = match[1]
      @entry_id = match[2]
      @definition = lines[skipped + 1]?.try(&.strip) || ""
      rest = lines[(skipped + 2)..]? || [] of String
      if extra = rest.index(&.starts_with?('>'))
        raise ParseError.new("Expected one NBRF entry, found more", format: FORMAT_NAME,
          line_number: line_number + skipped + 2 + extra, entry_id: @entry_id)
      end
      data = rest.join.gsub("\r\n", "\n")
      if stripped = data.rstrip.rchop?('*')
        data = stripped
      else
        error = ParseError.new("Sequence does not end with '*'", format: FORMAT_NAME,
          line_number: line_number + skipped, entry_id: @entry_id)
        raise error unless lenient
        Log.warn(exception: error) { "#{error.message}; kept the sequence" }
        data = data.rstrip
      end
      @data = data
      @seq = data.delete { |char| char.ascii_whitespace? || char.ascii_number? }
    end

    # A splitter that cuts NBRF input at header lines.
    def self.flat_file_splitter : FlatFile::Splitter
      FlatFile::Delimited.new(FORMAT_NAME, header: ">", log: Log)
    end

    # Parses one raw entry.
    def self.from_flat_file(entry : FlatFile::RawEntry, *, lenient : Bool = false) : NBRF
      new(entry.to_s, lenient: lenient, line_number: entry.line_number, byte_offset: entry.byte_offset)
    end

    # Returns `true` if the first non-blank line of *head* is an NBRF
    # header with one of `SEQ_TYPES` or `XX`.
    def self.detect?(head : Bytes) : Bool
      start = head.index { |byte| !byte.unsafe_chr.ascii_whitespace? } || return false
      header?(head[start, Math.min(head.size - start, 4)])
    end

    # :nodoc:
    #
    # Returns `true` if *bytes* start with `>XX;` for a known type.
    def self.header?(bytes : Bytes) : Bool
      return false unless bytes.size >= 4 && bytes[0] == '>'.ord && bytes[3] == ';'.ord
      type = String.new(bytes[1, 2])
      SEQ_TYPES.has_key?(type) || type == "XX"
    end

    def format_name : String
      FORMAT_NAME
    end

    # `Bio::Sequence::NA` for a nucleic type, `Bio::Sequence::AA` for a
    # protein type, or `nil` if the type is unknown.
    def seq_class : (Sequence::NA.class | Sequence::AA.class)?
      case SEQ_TYPES[@seq_type]?
      when true  then Sequence::NA
      when false then Sequence::AA
      end
    end

    # The number of residues.
    def length : Int32
      @seq.size
    end

    # The sequence as nucleotides. Raises `ArgumentError` for a protein
    # type.
    def naseq : Sequence::NA
      raise ArgumentError.new("#{@entry_id} is a protein sequence (#{@seq_type})") if SEQ_TYPES[@seq_type]? == false
      Sequence::NA.new(@seq)
    end

    # The number of nucleotides. Raises `ArgumentError` for a protein type.
    def nalen : Int32
      naseq.size
    end

    # The sequence as amino acids. Raises `ArgumentError` for a nucleic
    # type.
    def aaseq : Sequence::AA
      raise ArgumentError.new("#{@entry_id} is a nucleic acid sequence (#{@seq_type})") if SEQ_TYPES[@seq_type]?
      Sequence::AA.new(@seq)
    end

    # The number of amino acids. Raises `ArgumentError` for a nucleic type.
    def aalen : Int32
      aaseq.size
    end

    # The entry as a `Bio::Sequence`, with the molecule type `"protein"`,
    # `"DNA"`, or `"RNA"` (from the sequence type) and circular topology
    # for `DC` and `RC`.
    def to_biosequence : Bio::Sequence
      molecule_type = case @seq_type
                      when "P1", "F1"             then "protein"
                      when "DL", "DC"             then "DNA"
                      when "RL", "RC", "N1", "N3" then "RNA"
                      end
      topology = @seq_type.in?("DC", "RC") ? Topology::Circular : Topology::Linear
      Bio::Sequence.new(@seq, entry_id: @entry_id, definition: @definition, molecule_type: molecule_type,
        topology: topology)
    end

    # The entry in NBRF format (see `.to_nbrf`).
    def entry : String
      "#{header_line}\n#{@definition}\n#{@data}*\n"
    end

    # :ditto:
    def to_s(io : IO) : Nil
      io << entry
    end

    private def header_line : String
      ">#{@seq_type};#{@entry_id}"
    end

    # Formats one entry. Without *seq_type*, a `Bio::Sequence::AA` is `P1`, a
    # `Bio::Sequence::NA` `RL` if it holds `u` and `DL` otherwise, and
    # anything else `XX`. The sequence and its final `*` are broken into
    # lines of *width* characters; `nil` writes one line.
    def self.to_nbrf(*, seq : String | Sequence::NA | Sequence::AA, entry_id : String? = nil,
                     definition : String? = nil, seq_type : String? = nil, width : Int32? = 70) : String
      seq_type ||= case seq
                   when Sequence::AA then "P1"
                   when Sequence::NA then seq.seq.includes?('u') ? "RL" : "DL"
                   else                   "XX"
                   end
      raise ArgumentError.new("width must be positive") if width && width <= 0
      residues = seq.is_a?(String) ? seq : seq.seq
      body = "#{residues}*"
      String.build do |io|
        io << '>' << seq_type << ';' << entry_id << '\n' << definition << '\n'
        if width
          body.each_char.each_slice(width) { |chunk| io << chunk.join << '\n' }
        else
          io << body << '\n'
        end
      end
    end
  end
end

Bio::FormatDetector.register(Bio::NBRF::FORMAT_NAME) { |head| Bio::NBRF.detect?(head) }
Bio::FlatFile::AutoDetect.register(Bio::NBRF::FORMAT_NAME, Bio::NBRF)
