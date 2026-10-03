class Bio::GenBank < Bio::NCBIDB
  # Writes `Bio::Sequence` records to an `IO` as GenBank entries, or as
  # GenPept entries for records whose `molecule_type` is `"protein"`.
  #
  # ```
  # cds = Bio::Feature.new("CDS", "1..9", [Bio::Feature::Qualifier.new("translation", "MK*")])
  # record = Bio::Sequence.new("atgaaatga", entry_id: "DEMO1", definition: "Demo gene.",
  #   primary_accession: "DEMO1", sequence_version: 1, features: [cds])
  # io = IO::Memory.new
  # Bio::GenBank::Writer.new(io) << record
  # io.to_s.lines.first # => "LOCUS       DEMO1                      9 bp            linear"
  # ```
  #
  # Lines are at most 79 characters, with fields wrapped at spaces after the
  # 12-column tag, features as `CONTRACTS.md` lays out (key at column 6,
  # location and qualifiers at column 22), and 60 residues per sequence
  # line, in the case they have in the record. A word longer than its line,
  # such as a long URL in a `/note`, is written whole on a longer line,
  # because a reader would add a space where it was broken.
  #
  # ## What a round trip keeps
  #
  # Reading the output with `Bio::GenBank` (or `Bio::GenPept`) gives a
  # record with these fields equal to the written record's:
  #
  # * `seq`, `entry_id`, `definition`, `topology`, `strandedness`,
  #   `division`, `date_modified`, `primary_accession`,
  #   `secondary_accessions`, `sequence_version`, the GI number in
  #   `other_seqids`, `keywords`, `species`, `classification`, `comments`;
  # * `molecule_type` when it is a `LOCUS` molecule type (one word ending in
  #   `NA`, such as `"DNA"` or `"mRNA"`) or `"protein"`;
  # * each feature's `feature`, `position` (with any spaces removed, as a
  #   reader removes them), and qualifiers (name, value, `quoted?`) in order;
  # * each database link's `database` and `id`;
  # * each reference's `authors`, `title`, `journal`, `volume`, `issue`,
  #   `pages`, `year`, `pubmed`, `medline`, `embl_gb_record_number`,
  #   `sequence_position`, and `comments` (written as `REMARK`s).
  #
  # Text fields read back with each run of whitespace as one space, except
  # `comments`, which keeps its lines but not empty ones; a comment line
  # longer than 67 characters is wrapped and reads back as several lines.
  # `id_namespace` is derived from the accession.
  #
  # Dropped: `quality_scores`, `quality_score_type`, `date_created`,
  # `data_class`, `release_created`, `release_modified`, `entry_version`,
  # `organelle`, other identifiers in `other_seqids`, the `secondary_ids` of
  # database links, and the reference fields GenBank has no line for
  # (`doi`, `abstract`, `url`, `mesh`, `affiliations`). A molecule type that
  # is not a `LOCUS` word is written as BioRuby does: `DNA`, `RNA`, or a
  # kind of RNA found in it (`"genomic DNA"` as `DNA`), otherwise `NA`. The
  # `SOURCE` line repeats `species`, as the record has no common name. A
  # reference without a number is numbered by its position; its `volume`,
  # `issue`, `pages`, and `year` read back separately only when all four
  # and the `journal` are present, and otherwise as part of the `journal`.
  #
  # A record parsed from GenBank and written again reads back equal, and
  # writing that record gives the same bytes again. The output is not the
  # original file byte for byte: the `SOURCE` common name and fields
  # without a `Bio::Sequence` field are not written.
  #
  # ## Records that cannot be written
  #
  # These raise `ArgumentError` before anything is written:
  #
  # * no `entry_id`, or one with whitespace; residues other than letters,
  #   `*`, `-`, and `.`;
  # * a `division` that is not three capital letters, or a `date_modified`
  #   that is not `dd-MMM-yyyy`;
  # * secondary accessions or a GI number without a primary accession, or an
  #   accession with whitespace;
  # * a keyword that is empty or holds `;`, a `classification` without a
  #   `species` or with an empty or `;`-holding group;
  # * a database link whose database holds `:` or a line break or whose
  #   identifier holds whitespace or `,`;
  # * a reference `sequence_position` holding `;`, `(`, `)`, or a line break;
  # * the feature rules of `CONTRACTS.md`: a key that is empty, longer than
  #   15 characters, or holds whitespace; a qualifier name that is empty or
  #   holds whitespace, `=`, or `/`; an unquoted value holding whitespace or
  #   `"`; a value holding a line break or other control character; a
  #   `position` that is empty or holds whitespace other than spaces; and a
  #   `/translation` holding whitespace or `"`.
  #
  # The writer does not close or flush *io*.
  class Writer
    # Maximum line width.
    LINE_WIDTH = 79

    # Width of the tag column, and of the columns before a feature location.
    TAG_WIDTH     = 12
    FEATURE_WIDTH = 21

    # :nodoc:
    INDENT = " " * TAG_WIDTH
    # :nodoc:
    FEATURE_INDENT = " " * FEATURE_WIDTH

    def initialize(@io : IO)
    end

    # Creates the file at *path*, yields a writer over it, and closes the
    # file when the block returns.
    def self.open(path : Path | String, & : Writer -> T) : T forall T
      File.open(path, "wb") { |file| yield new(file) }
    end

    # Writes *record* and returns `self`. Raises `ArgumentError` before
    # writing anything if *record* cannot be written (see above).
    def write(record : Bio::Sequence) : self
      @io << Writer.format(record)
      self
    end

    # Converts *entry* with `Bio::DB#to_biosequence` and writes the result.
    def write(entry : Bio::DB) : self
      write(entry.to_biosequence)
    end

    # :ditto:
    def <<(record : Bio::Sequence | Bio::DB) : self
      write(record)
    end

    # Returns *record* as one GenBank entry. Raises like `#write`.
    def self.format(record : Bio::Sequence) : String
      Entry.new(record).to_s
    end

    # :nodoc:
    #
    # Formats one record, checking everything before any text is returned.
    struct Entry
      def initialize(@record : Bio::Sequence)
      end

      def to_s : String
        String.build do |io|
          protein = protein?
          write_locus(io, protein)
          @record.definition.try { |text| write_field(io, "DEFINITION", words(text)) unless text.blank? }
          write_accessions(io)
          write_dblinks(io)
          write_field(io, "KEYWORDS", words(keywords_text))
          write_source(io)
          @record.references.each_with_index { |reference, index| write_reference(io, reference, index, protein) }
          write_comment(io)
          io << "FEATURES             Location/Qualifiers\n"
          @record.features.each { |feature| write_feature(io, feature) }
          write_origin(io)
          io << "//\n"
        end
      end

      private def protein? : Bool
        @record.molecule_type.try(&.downcase) == "protein"
      end

      private def fail(message : String) : NoReturn
        raise ArgumentError.new("Cannot write GenBank record #{@record.entry_id.inspect}: #{message}")
      end

      private def write_locus(io : IO, protein : Bool) : Nil
        name = locus_name
        check_residues
        division = @record.division
        if division && !Locus::DIVISION.matches?(division)
          fail "division #{division.inspect} is not three capital letters"
        end
        date = @record.date_modified
        if date && !Locus::DATE.matches?(date)
          fail "date_modified #{date.inspect} is not dd-MMM-yyyy"
        end
        strand = case @record.strandedness
                 in Bio::Sequence::Strandedness::Single then "ss-"
                 in Bio::Sequence::Strandedness::Double then "ds-"
                 in Bio::Sequence::Strandedness::Mixed  then "ms-"
                 in Nil                                 then ""
                 end
        molecule = protein ? "" : locus_molecule_type
        topology = @record.circular? ? "circular" : "linear"
        line = "LOCUS       #{name.ljust(16)} #{@record.seq.bytesize.to_s.rjust(11)} #{protein ? "aa" : "bp"} " \
               "#{strand.rjust(3)}#{molecule.ljust(6)}  #{topology.ljust(8)} #{(division || "").rjust(3)} #{date}"
        io << line.rstrip << '\n'
      end

      private def locus_name : String
        name = @record.entry_id
        fail "it has no entry_id" if name.nil? || name.empty?
        fail "the entry_id contains whitespace" if name.each_char.any?(&.ascii_whitespace?)
        name
      end

      private def check_residues : Nil
        residues = @record.seq.to_slice
        if invalid = residues.index { |byte| Fasta::BYTE_CLASS.unsafe_fetch(byte) != Fasta::BYTE_RESIDUE }
          fail "invalid residue #{Fasta.describe_byte(residues[invalid])} at index #{invalid}"
        end
      end

      # The molecule type as a LOCUS word, mapped as BioRuby does when it is
      # not one.
      private def locus_molecule_type : String
        type = @record.molecule_type || return ""
        return type if Locus.molecule_type?(type)
        if match = /(DNA|(t|r|m|u|sn|sno)?RNA)/i.match(type)
          match[1].sub(/[DR]NA\z/i, &.upcase)
        else
          "NA"
        end
      end

      private def write_accessions(io : IO) : Nil
        primary = @record.primary_accession
        secondary = @record.secondary_accessions
        gi = @record.other_seqids.find(&.database.==("GI"))
        if primary.nil?
          fail "it has secondary accessions but no primary_accession" unless secondary.empty?
          fail "it has a GI number but no primary_accession" if gi
          return
        end
        accessions = [primary] + secondary.to_a
        accessions.each do |accession|
          if accession.empty? || accession.each_char.any?(&.ascii_whitespace?)
            fail "accession #{accession.inspect} is empty or contains whitespace"
          end
        end
        write_field(io, "ACCESSION", accessions)

        version = @record.sequence_version.try { |number| "#{primary}.#{number}" } || primary
        if gi
          fail "GI number #{gi.id.inspect} contains whitespace" if gi.id.each_char.any?(&.ascii_whitespace?)
          version = "#{version}  GI:#{gi.id}"
        end
        io << "VERSION     " << version << '\n'
      end

      # Consecutive links to one database share an item; a wrapped item's
      # lines end in `,`.
      private def write_dblinks(io : IO) : Nil
        return if @record.dblinks.empty?
        items = [] of {String, Array(String)}
        @record.dblinks.each do |link|
          database = link.database
          if database.includes?(':') || database.includes?('\n') || database.includes?('\r') || database != database.strip
            fail "database link database #{database.inspect} cannot be written on a DBLINK line"
          end
          if link.id.includes?(',') || link.id.each_char.any?(&.ascii_whitespace?)
            fail "database link identifier #{link.id.inspect} contains ',' or whitespace"
          end
          if (last = items.last?) && last[0] == database
            last[1] << link.id
          else
            items << {database, [link.id]}
          end
        end
        tag = "DBLINK"
        items.each do |(database, ids)|
          tokens = ids.map_with_index { |id, index| index < ids.size - 1 ? "#{id}," : id }
          tokens[0] = "#{database}: #{tokens[0]}"
          write_field(io, tag, tokens)
          tag = ""
        end
      end

      private def keywords_text : String
        @record.keywords.each do |keyword|
          fail "keyword #{keyword.inspect} is empty or contains ';'" if keyword.blank? || keyword.includes?(';')
        end
        @record.keywords.empty? ? "." : "#{@record.keywords.join("; ")}."
      end

      private def write_source(io : IO) : Nil
        species = @record.species
        if species.nil?
          fail "it has a classification but no species" unless @record.classification.empty?
          return
        end
        @record.classification.each do |group|
          fail "classification group #{group.inspect} is empty or contains ';'" if group.blank? || group.includes?(';')
        end
        organism = species.split.join(' ')
        write_field(io, "SOURCE", words(organism))
        # The organism stays on one line: a reader takes the first line as
        # the organism and later lines as the lineage.
        io << "  ORGANISM  " << organism << '\n'
        lineage = @record.classification.empty? ? "." : "#{@record.classification.join("; ")}."
        write_field(io, "", words(lineage))
      end

      private def write_reference(io : IO, reference : Bio::Reference, index : Int32, protein : Bool) : Nil
        line = (reference.embl_gb_record_number || index + 1).to_s
        if position = reference.sequence_position
          if position.each_char.any?(&.in?(';', '(', ')', '\n', '\r'))
            fail "reference sequence_position #{position.inspect} contains ';', '(', ')', or a line break"
          end
          ranges = position.split(',').map(&.strip).reject(&.empty?)
            .map(&.sub(/\A(\d+)\s*-\s*(\d+)\z/, "\\1 to \\2"))
          line = "#{line}  (#{protein ? "residues" : "bases"} #{ranges.join("; ")})" unless ranges.empty?
        end
        # NCBI separates the number and the position with two spaces.
        io << "REFERENCE   " << line << '\n'
        unless reference.authors.empty?
          write_field(io, "  AUTHORS", words(authors_text(reference.authors)))
        end
        reference.title.try { |title| write_field(io, "  TITLE", words(title)) unless title.blank? }
        journal = journal_text(reference)
        write_field(io, "  JOURNAL", words(journal)) unless journal.blank?
        reference.medline.try { |medline| write_field(io, "  MEDLINE", words(medline)) unless medline.blank? }
        reference.pubmed.try { |pubmed| write_field(io, "   PUBMED", words(pubmed)) unless pubmed.blank? }
        reference.comments.each { |remark| write_field(io, "  REMARK", words(remark)) unless remark.blank? }
      end

      # `Roemer, T.` is written `Roemer,T.`; the last two are joined by `and`.
      private def authors_text(authors : Slice(String)) : String
        names = authors.map do |author|
          author = author.strip
          if comma = author.rindex(',')
            "#{author[0, comma].rstrip},#{author[comma + 1..].strip.gsub(/\. +/, ".")}"
          else
            author
          end
        end.to_a
        return names.first if names.size == 1
        "#{names[0...-1].join(", ")} and #{names.last}"
      end

      private def journal_text(reference : Bio::Reference) : String
        String.build do |io|
          io << reference.journal
          reference.volume.try { |volume| io << ' ' << volume }
          reference.issue.try { |issue| io << " (" << issue << ')' }
          reference.pages.try { |pages| io << ", " << pages }
          reference.year.try { |year| io << " (" << year << ')' }
        end.strip
      end

      # Each comment line keeps its indentation; lines longer than the field
      # are wrapped at spaces.
      private def write_comment(io : IO) : Nil
        comments = @record.comments || return
        tag = "COMMENT"
        comments.each_line(chomp: true) do |line|
          line = line.rstrip
          next if line.empty?
          if line.size <= LINE_WIDTH - TAG_WIDTH
            io << tag.ljust(TAG_WIDTH) << line << '\n'
          else
            write_field(io, tag, words(line))
          end
          tag = ""
        end
      end

      private def write_feature(io : IO, feature : Bio::Feature) : Nil
        key = feature.feature
        if key.empty? || key.size > 15 || key.each_char.any?(&.ascii_whitespace?)
          fail "feature key #{key.inspect} is empty, longer than 15 characters, or contains whitespace"
        end
        position = feature.position
        if position.blank? || position.each_char.any? { |char| char.ascii_whitespace? && char != ' ' }
          fail "feature #{key} has a location #{position.inspect} that is empty or contains a line break or tab"
        end
        location = position.delete(' ')
        lines = wrap_location(location)
        io << "     " << key.ljust(15) << ' ' << lines.first << '\n'
        lines.skip(1).each { |line| io << FEATURE_INDENT << line << '\n' }
        feature.qualifiers.each do |qualifier|
          check_qualifier(key, qualifier)
          wrap_qualifier(qualifier).each { |line| io << FEATURE_INDENT << line << '\n' }
        end
      end

      private def check_qualifier(key : String, qualifier : Bio::Feature::Qualifier) : Nil
        name = qualifier.qualifier
        if name.empty? || name.each_char.any? { |char| char.ascii_whitespace? || char == '=' || char == '/' }
          fail "feature #{key} has a qualifier name #{name.inspect} that is empty or contains whitespace, '=', or '/'"
        end
        qualifier.value.try { |value| check_value(key, qualifier, value) }
      end

      private def check_value(key : String, qualifier : Bio::Feature::Qualifier, value : String) : Nil
        name = qualifier.qualifier
        if value.each_char.any?(&.control?)
          fail "qualifier /#{name} of feature #{key} contains a line break or control character"
        end
        if !qualifier.quoted? && value.each_char.any? { |char| char.ascii_whitespace? || char == '"' }
          fail "unquoted qualifier /#{name} of feature #{key} contains whitespace or '\"'"
        end
        if name == "translation" && value.each_char.any? { |char| char.ascii_whitespace? || char == '"' }
          fail "qualifier /translation of feature #{key} contains whitespace or '\"'"
        end
      end

      # Breaks after a `,` where one fits, otherwise at the width; a reader
      # joins location lines without whitespace.
      private def wrap_location(text : String) : Array(String)
        width = LINE_WIDTH - FEATURE_WIDTH
        hard_wrap(text, width, 0) { |index| text[index - 1] == ',' }
      end

      private def wrap_qualifier(qualifier : Bio::Feature::Qualifier) : Array(String)
        text = qualifier.to_s
        width = LINE_WIDTH - FEATURE_WIDTH
        return [text] if text.size <= width

        # Breaks must fall after the `=` (and opening quote), so the name
        # stays on the first line.
        minimum = qualifier.qualifier.size + (qualifier.quoted? ? 3 : 2)
        if qualifier.quoted? && qualifier.qualifier != "translation"
          word_wrap(text, width, minimum)
        elsif qualifier.quoted?
          hard_wrap(text, width, minimum) { false }
        else
          hard_wrap(text, width, minimum) { |index| text[index - 1] == ',' }
        end
      end

      # Cuts *text* into lines of at most *width* characters, preferring a
      # cut where the block returns `true` (it gets the index the next line
      # would start at). No line starts with `/`, which would read as a new
      # qualifier, and no cut comes before *minimum*.
      private def hard_wrap(text : String, width : Int32, minimum : Int32, & : Int32 -> Bool) : Array(String)
        lines = [] of String
        start = 0
        while text.size - start > width
          limit = start + width
          cut = (Math.max(start + 1, minimum)..limit).reverse_each.find { |index| text[index] != '/' && yield index }
          cut ||= (Math.max(start + 1, minimum)..limit).reverse_each.find { |index| text[index] != '/' }
          break unless cut
          lines << text[start...cut]
          start = cut
        end
        lines << text[start..]
        lines
      end

      # Breaks at single spaces only, dropping the space: a reader joins the
      # lines with one space. A word longer than *width* stays whole.
      private def word_wrap(text : String, width : Int32, minimum : Int32) : Array(String)
        breaks = [] of Int32
        (minimum...text.size - 1).each do |index|
          breaks << index if text[index] == ' ' && text[index - 1] != ' ' && text[index + 1] != ' '
        end
        lines = [] of String
        start = 0
        while text.size - start > width
          fitting = breaks.select { |index| start < index <= start + width }
          cut = fitting.last? || breaks.find { |index| index > start }
          break unless cut
          lines << text[start...cut]
          start = cut + 1
        end
        lines << text[start..]
        lines
      end

      private def write_origin(io : IO) : Nil
        io << "ORIGIN\n"
        residues = @record.seq.to_slice
        0.step(to: residues.size - 1, by: 60) do |start|
          io << (start + 1).to_s.rjust(9)
          stop = Math.min(start + 60, residues.size)
          start.step(to: stop - 1, by: 10) do |block|
            io << ' '
            io.write(residues[block, Math.min(10, stop - block)])
          end
          io << '\n'
        end
      end

      # Splits *text* into words for `#write_field`.
      private def words(text : String) : Array(String)
        text.split
      end

      # Writes *words* after *tag*, wrapped at spaces to the line width; a
      # word longer than a line stays whole.
      private def write_field(io : IO, tag : String, words : Array(String)) : Nil
        width = LINE_WIDTH - TAG_WIDTH
        line = ""
        first = true
        words.each do |word|
          if !line.empty? && line.size + 1 + word.size > width
            io << (first ? tag.ljust(TAG_WIDTH) : INDENT) << line << '\n'
            first = false
            line = word
          else
            line = line.empty? ? word : "#{line} #{word}"
          end
        end
        io << (first ? tag.ljust(TAG_WIDTH) : INDENT) << line << '\n'
      end
    end
  end

  # The `"genbank"` output format for `Bio::Sequence#output`. It writes
  # exactly what `Writer` writes and raises the same `ArgumentError`s.
  #
  # ```
  # Bio::Sequence.new("acgt", entry_id: "X1").output(:genbank).lines.first
  # # => "LOCUS       X1                         4 bp            linear"
  # ```
  class Formatter < Bio::Sequence::Format::Formatter
    def write(record : Bio::Sequence, io : IO) : Nil
      Writer.new(io).write(record)
    end
  end
end

class Bio::Sequence
  # Returns this record as a GenBank entry. See `Bio::GenBank::Writer`.
  def to_genbank : String
    Bio::GenBank::Writer.format(self)
  end
end
