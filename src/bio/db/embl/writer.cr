class Bio::EMBL < Bio::EMBLDB
  # Writes `Bio::Sequence` records to an `IO` as EMBL entries.
  #
  # ```
  # cds = Bio::Feature.new("CDS", "1..9", [Bio::Feature::Qualifier.new("translation", "MK*")])
  # record = Bio::Sequence.new("atgaaatga", entry_id: "DEMO1", definition: "Demo gene.",
  #   primary_accession: "DEMO1", sequence_version: 1, molecule_type: "mRNA", features: [cds])
  # io = IO::Memory.new
  # Bio::EMBL::Writer.new(io) << record
  # io.to_s.lines.first # => "ID   DEMO1; SV 1; linear; mRNA; XXX; XXX; 9 BP."
  # ```
  #
  # Lines are at most 80 characters, with text wrapped at spaces after the
  # five-column line code, `XX` between groups of lines, features as
  # `CONTRACTS.md` lays out (`FT`, then the key at column 6 and the location
  # and qualifiers at column 22), and 60 residues per sequence line, in the
  # case they have in the record, each line ending with the number of
  # residues so far. A word longer than its line, such as a long URL in a
  # `/note` or a long consortium name, is written whole on a longer line,
  # because a reader would add a space where it was broken. The current
  # (release 87) `ID` layout is written, with `XXX` for a missing sequence
  # version, molecule type, data class, or division, as ENA does.
  #
  # ## What a round trip keeps
  #
  # Reading the output with `Bio::EMBL` gives a record with these fields
  # equal to the written record's:
  #
  # * `seq`, `entry_id`, `definition`, `topology`, `molecule_type`,
  #   `data_class`, `division`, `date_created`, `date_modified`,
  #   `release_created`, `release_modified`, `entry_version`,
  #   `sequence_version`, `primary_accession`, `secondary_accessions`,
  #   `keywords`, `species`, `classification`, `organelle`, `comments`;
  # * each feature's `feature`, `position` (with any spaces removed, as a
  #   reader removes them), and qualifiers (name, value, `quoted?`) in order;
  # * each database link's `database` and `id`, and its `secondary_ids`
  #   when it has at most one (several are written joined by `; ` and read
  #   back as one, as the EMBL `DR` line defines);
  # * each reference's `authors`, `title`, `journal`, `volume`, `issue`,
  #   `pages`, `year`, `pubmed`, `medline`, `doi`, `embl_gb_record_number`,
  #   `sequence_position`, and its `comments` when it has at most one
  #   (several are written as one `RC` text, joined by a space).
  #
  # Text fields read back with each run of whitespace as one space, except
  # `comments`, which keeps its lines (empty ones too) but not leading or
  # trailing empty lines or trailing spaces; a comment line longer than 75
  # characters is wrapped and reads back as several lines. Authors read back
  # as `Name, Initials` with no spaces inside the initials (`"Roemer, T.J."`
  # for `"Roemer, T. J."`); authors without a comma at the end of the list
  # are written as `RG` consortia. `id_namespace` reads back as `"EMBL"`.
  #
  # Dropped: `strandedness`, `quality_scores`, `quality_score_type`,
  # `other_seqids`, and the reference fields EMBL has no line for
  # (`abstract`, `url`, `mesh`, `affiliations`). A reference without a
  # number is numbered by its position; its `volume`, `issue`, `pages`, and
  # `year` read back separately only when the `journal`, `volume`, `pages`,
  # and `year` are present, and otherwise as part of the `journal`. A field
  # that is exactly `XXX` reads back as `nil`.
  #
  # A record parsed from EMBL and written again reads back equal, and
  # writing that record gives the same bytes again. The output is not the
  # original file byte for byte: `PR`, `CO`, `AH`, and other lines without a
  # `Bio::Sequence` field are not written.
  #
  # ## Records that cannot be written
  #
  # These raise `ArgumentError` before anything is written:
  #
  # * no `entry_id`, or one with whitespace or `;`; residues other than
  #   letters, `*`, `-`, and `.`;
  # * a `molecule_type` holding `;` or a line break or with spaces at its
  #   ends, and a `data_class` or `division` holding whitespace or `;`;
  # * a `date_created` or `date_modified` that is not `dd-MMM-yyyy`, a
  #   release without its date or holding whitespace, `,`, or a parenthesis,
  #   and an `entry_version` without a `date_modified`;
  # * secondary accessions without a primary accession, or an accession
  #   that is empty or holds whitespace or `;`;
  # * a keyword or `classification` group that is empty or holds `;`;
  # * a database link whose database or identifier holds `;` or a line
  #   break or has spaces at its ends, or whose secondary identifier holds a
  #   line break;
  # * an author holding `;`, an author other than the last ones without a
  #   comma whose name has a space (it would read back as a person), or an
  #   author with more than one comma; a `pubmed`, `medline`, or `doi`
  #   holding whitespace or `;`, or ending in `.`;
  # * the feature rules of `CONTRACTS.md`, as for `Bio::GenBank::Writer`.
  #
  # The writer does not close or flush *io*.
  class Writer
    # Maximum line width.
    LINE_WIDTH = 80

    # Width of the line-code column.
    TAG_WIDTH = 5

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

    # Returns *record* as one EMBL entry. Raises like `#write`.
    def self.format(record : Bio::Sequence) : String
      Entry.new(record).to_s
    end

    # :nodoc:
    #
    # Formats one record, checking everything before any text is returned.
    struct Entry
      PLACEHOLDER = IdLine::PLACEHOLDER

      # A `DT` date, `dd-MMM-yyyy`.
      DAY = /\A\d{1,2}-[A-Z]{3}-\d{4}\z/

      def initialize(@record : Bio::Sequence)
      end

      def to_s : String
        String.build do |io|
          write_id(io)
          write_accessions(io)
          write_dates(io)
          @record.definition.try { |text| group(io) { write_field(io, "DE", words(text)) } unless text.blank? }
          group(io) { write_field(io, "KW", words(keywords_text)) }
          write_organism(io)
          @record.references.each_with_index { |reference, index| write_reference(io, reference, index) }
          write_dblinks(io)
          write_comment(io)
          write_features(io)
          write_sequence(io)
          io << "//\n"
        end
      end

      private def fail(message : String) : NoReturn
        raise ArgumentError.new("Cannot write EMBL record #{@record.entry_id.inspect}: #{message}")
      end

      # Writes the lines the block writes, then an `XX` line.
      private def group(io : IO, &) : Nil
        yield
        io << "XX\n"
      end

      private def write_id(io : IO) : Nil
        check_id_fields
        check_residues
        fields = [@record.entry_id, @record.sequence_version.try { |number| "SV #{number}" },
                  @record.circular? ? "circular" : "linear", @record.molecule_type, @record.data_class,
                  @record.division].map { |field| field || PLACEHOLDER }
        group(io) { io << "ID   " << fields.join("; ") << "; " << @record.seq.bytesize << " BP.\n" }
      end

      private def check_id_fields : Nil
        name = @record.entry_id
        fail "it has no entry_id" if name.nil? || name.empty?
        fail "the entry_id contains whitespace or ';'" if name.includes?(';') || name.each_char.any?(&.ascii_whitespace?)
        check_molecule_type
        {"data_class" => @record.data_class, "division" => @record.division}.each do |field, value|
          if value && (value.empty? || value.includes?(';') || value.each_char.any?(&.ascii_whitespace?))
            fail "#{field} #{value.inspect} is empty or contains whitespace or ';'"
          end
        end
      end

      private def check_molecule_type : Nil
        molecule = @record.molecule_type || return
        if molecule.empty? || molecule != molecule.strip || molecule.each_char.any?(&.in?(';', '\n', '\r'))
          fail "molecule_type #{molecule.inspect} contains ';' or a line break, or is empty or padded"
        end
      end

      private def check_residues : Nil
        residues = @record.seq.to_slice
        if invalid = residues.index { |byte| Bio::Fasta::BYTE_CLASS.unsafe_fetch(byte) != Bio::Fasta::BYTE_RESIDUE }
          fail "invalid residue #{Bio::Fasta.describe_byte(residues[invalid])} at index #{invalid}"
        end
      end

      private def write_accessions(io : IO) : Nil
        primary = @record.primary_accession
        if primary.nil?
          fail "it has secondary accessions but no primary_accession" unless @record.secondary_accessions.empty?
          return
        end
        accessions = [primary] + @record.secondary_accessions.to_a
        accessions.each do |accession|
          if accession.empty? || accession.includes?(';') || accession.each_char.any?(&.ascii_whitespace?)
            fail "accession #{accession.inspect} is empty or contains whitespace or ';'"
          end
        end
        group(io) { write_field(io, "AC", accessions.map { |accession| "#{accession};" }) }
      end

      private def write_dates(io : IO) : Nil
        check_dates
        created = @record.date_created
        modified = @record.date_modified
        return unless created || modified

        group(io) do
          if created
            notes = [@record.release_created.try { |release| "Rel. #{release}" }, "Created"].compact
            io << "DT   " << created << " (" << notes.join(", ") << ")\n"
          end
          if modified
            notes = [@record.release_modified.try { |release| "Rel. #{release}" }, "Last updated",
                     @record.entry_version.try { |version| "Version #{version}" }].compact
            io << "DT   " << modified << " (" << notes.join(", ") << ")\n"
          end
        end
      end

      private def check_dates : Nil
        {"date_created" => @record.date_created, "date_modified" => @record.date_modified}.each do |field, date|
          fail "#{field} #{date.inspect} is not dd-MMM-yyyy" if date && !DAY.matches?(date)
        end
        {"release_created" => @record.release_created, "release_modified" => @record.release_modified}.each do |field, release|
          if release && (release.empty? || release.each_char.any? { |char| char.ascii_whitespace? || char.in?(',', '(', ')') })
            fail "#{field} #{release.inspect} is empty or contains whitespace, ',', or a parenthesis"
          end
        end
        check_dated_fields
      end

      # Releases and the entry version are written on a `DT` line, so they
      # need its date.
      private def check_dated_fields : Nil
        fail "it has a release_created but no date_created" if @record.date_created.nil? && @record.release_created
        fail "it has a release_modified but no date_modified" if @record.date_modified.nil? && @record.release_modified
        fail "it has an entry_version but no date_modified" if @record.date_modified.nil? && @record.entry_version
      end

      private def keywords_text : String
        @record.keywords.each do |keyword|
          fail "keyword #{keyword.inspect} is empty or contains ';'" if keyword.blank? || keyword.includes?(';')
        end
        @record.keywords.empty? ? "." : "#{@record.keywords.join("; ")}."
      end

      private def write_organism(io : IO) : Nil
        @record.classification.each do |group|
          fail "classification group #{group.inspect} is empty or contains ';'" if group.blank? || group.includes?(';')
        end
        species = @record.species.try { |text| text unless text.blank? }
        organelle = @record.organelle.try { |text| text unless text.blank? }
        return if species.nil? && organelle.nil? && @record.classification.empty?

        group(io) do
          species.try { |text| write_field(io, "OS", words(text)) }
          unless @record.classification.empty?
            write_field(io, "OC", words("#{@record.classification.join("; ")}."))
          end
          organelle.try { |text| write_field(io, "OG", words(text)) }
        end
      end

      private def write_reference(io : IO, reference : Bio::Reference, index : Int32) : Nil
        persons, groups = split_authors(reference.authors)
        identifiers = reference_identifiers(reference)
        group(io) do
          io << "RN   [" << (reference.embl_gb_record_number || index + 1) << "]\n"
          comment = reference.comments.join(' ')
          write_field(io, "RC", words(comment)) unless comment.blank?
          reference.sequence_position.try { |position| write_field(io, "RP", words(position)) unless position.blank? }
          identifiers.each { |database, id| io << "RX   " << database << "; " << id << ".\n" }
          groups.each { |name| io << "RG   " << name.split.join(' ') << '\n' }
          write_field(io, "RA", words(persons.join(", ") + ";")) unless persons.empty?
          title = reference.title.try { |text| text unless text.blank? }
          write_field(io, "RT", title ? words(%("#{title}";)) : [";"])
          journal = journal_text(reference)
          write_field(io, "RL", words(journal)) unless journal.blank?
        end
      end

      # The `RX` identifiers the reference has, checked.
      private def reference_identifiers(reference : Bio::Reference) : Hash(String, String)
        identifiers = {} of String => String
        {"DOI" => reference.doi, "PUBMED" => reference.pubmed, "MEDLINE" => reference.medline}.each do |database, id|
          next unless id
          if id.empty? || id.ends_with?('.') || id.includes?(';') || id.each_char.any?(&.ascii_whitespace?)
            fail "reference #{database} #{id.inspect} is empty, ends in '.', or contains whitespace or ';'"
          end
          identifiers[database] = id
        end
        identifiers
      end

      # Authors as written on the `RA` line (`Roemer T.`), and the authors
      # without a comma at the end of the list, which are written as `RG`
      # consortia.
      private def split_authors(authors : Slice(String)) : {Array(String), Array(String)}
        names = authors.map(&.strip).to_a
        groups = [] of String
        while (last = names.last?) && !last.includes?(',')
          groups.unshift(names.pop)
        end
        persons = names.map do |author|
          fail "author #{author.inspect} contains ';'" if author.includes?(';')
          name, comma, initials = author.rpartition(',')
          if comma.empty?
            fail "author #{author.inspect} has no comma but a space and is not last; it would read back as a person" if author.includes?(' ')
            next author
          end
          written = "#{name.strip} #{initials.strip.gsub(/\.\s+/, ".")}".strip
          fail "author #{author.inspect} has more than one comma" if written.includes?(',')
          written
        end
        groups.each { |name| fail "author #{name.inspect} contains ';'" if name.includes?(';') }
        {persons, groups}
      end

      # `journal volume(issue):pages(year).`
      private def journal_text(reference : Bio::Reference) : String
        String.build do |io|
          io << reference.journal
          reference.volume.try { |volume| io << ' ' << volume }
          reference.issue.try { |issue| io << '(' << issue << ')' }
          reference.pages.try { |pages| io << ':' << pages }
          reference.year.try { |year| io << '(' << year << ')' }
          io << '.' if reference.volume || reference.pages || reference.year
        end.strip
      end

      private def write_dblinks(io : IO) : Nil
        return if @record.dblinks.empty?
        group(io) do
          @record.dblinks.each do |link|
            {link.database, link.id}.each do |text|
              if text.includes?(';') || text.includes?('\n') || text.includes?('\r') || text != text.strip
                fail "database link field #{text.inspect} contains ';' or a line break, or is padded"
              end
            end
            link.secondary_ids.each do |id|
              fail "database link secondary identifier #{id.inspect} contains a line break" if id.includes?('\n') || id.includes?('\r')
            end
            io << "DR   " << link.database << "; " << link.id
            io << "; " << link.secondary_ids.join("; ") unless link.secondary_ids.empty?
            io << ".\n"
          end
        end
      end

      # Each comment line keeps its indentation and empty lines are `CC`
      # alone; lines longer than the field are wrapped at spaces.
      private def write_comment(io : IO) : Nil
        comments = @record.comments.try(&.strip('\n')) || return
        lines = comments.lines.map(&.rstrip)
        return if lines.all?(&.empty?)
        group(io) do
          lines.each do |line|
            if line.empty?
              io << "CC\n"
            elsif line.size <= LINE_WIDTH - TAG_WIDTH
              io << "CC   " << line << '\n'
            else
              write_field(io, "CC", words(line))
            end
          end
        end
      end

      private def write_features(io : IO) : Nil
        return if @record.features.empty?
        group(io) do
          io << "FH   Key             Location/Qualifiers\nFH\n"
          features = Bio::INSDC::FeatureTableWriter.new("FT   ", LINE_WIDTH, ->(message : String) { fail message })
          @record.features.each { |feature| features.write(io, feature) }
        end
      end

      private def write_sequence(io : IO) : Nil
        residues = @record.seq.to_slice
        a = c = g = t = 0
        residues.each do |byte|
          case byte.unsafe_chr.downcase
          when 'a'      then a += 1
          when 'c'      then c += 1
          when 'g'      then g += 1
          when 't', 'u' then t += 1
          end
        end
        other = residues.size - a - c - g - t
        io << "SQ   Sequence " << residues.size << " BP; " << a << " A; " << c << " C; " << g << " G; " \
                                                                                                  << t << " T; " << other << " other;\n"
        0.step(to: residues.size - 1, by: 60) do |start|
          stop = Math.min(start + 60, residues.size)
          line = String.build do |text|
            text << "    "
            start.step(to: stop - 1, by: 10) do |block|
              text << ' '
              text.write(residues[block, Math.min(10, stop - block)])
            end
          end
          io << line.ljust(70) << stop.to_s.rjust(10) << '\n'
        end
      end

      # Splits *text* into words for `#write_field`.
      private def words(text : String) : Array(String)
        text.split
      end

      # Writes *words* after *tag*, each line wrapped at spaces to the line
      # width; a word longer than a line stays whole.
      private def write_field(io : IO, tag : String, words : Array(String)) : Nil
        prefix = tag.ljust(TAG_WIDTH)
        width = LINE_WIDTH - TAG_WIDTH
        line = ""
        words.each do |word|
          if !line.empty? && line.size + 1 + word.size > width
            io << prefix << line << '\n'
            line = word
          else
            line = line.empty? ? word : "#{line} #{word}"
          end
        end
        io << prefix << line << '\n'
      end
    end
  end

  # The `"embl"` output format for `Bio::Sequence#output`. It writes exactly
  # what `Writer` writes and raises the same `ArgumentError`s.
  #
  # ```
  # Bio::Sequence.new("acgt", entry_id: "X1").output(:embl).lines.first
  # # => "ID   X1; XXX; linear; XXX; XXX; XXX; 4 BP."
  # ```
  class Formatter < Bio::Sequence::Format::Formatter
    def write(record : Bio::Sequence, io : IO) : Nil
      Writer.new(io).write(record)
    end
  end
end

class Bio::Sequence
  # Returns this record as an EMBL entry. See `Bio::EMBL::Writer`.
  def to_embl : String
    Bio::EMBL::Writer.format(self)
  end
end
