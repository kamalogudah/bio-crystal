module Bio::GFF3
  # Writes GFF3 text.
  #
  # ```
  # io = IO::Memory.new
  # writer = Bio::GFF3::Writer.new(io)
  # writer.write(Bio::GFF3::Record.new("ctg1", "gene", Bio::Span.from_one_based(2, 18, strand: Bio::Strand::Forward),
  #   source: "demo", attributes: [Bio::GFF3::Attribute.new("ID", "g1"), Bio::GFF3::Attribute.new("Note", "a;b")]))
  # io.to_s # => "##gff-version 3\nctg1\tdemo\tgene\t2\t18\t.\t+\t.\tID=g1;Note=a%3Bb\n"
  # ```
  #
  # The `##gff-version 3` line is written before the first record or
  # directive. Escaping follows the GFF3 specification: in every column `%`,
  # tab, newline, carriage return, and other control characters become
  # `%XX`; in the seqid also every character outside `[a-zA-Z0-9.:^*$@!+_?-|]`;
  # in attributes also `;`, `=`, `&`, and, in values, `,`. `Record#span`'s
  # strand is written as `+`, `-`, `?`, or `.`. The output reads back with
  # `Bio::GFF3::Reader`.
  class Writer
    def initialize(@io : IO)
      @started = false
    end

    # Writes the `##gff-version 3` line now if it has not been written yet.
    def version : self
      header
      self
    end

    # Writes `##text`.
    def directive(text : String) : self
      header
      @io << "##" << text << '\n'
      self
    end

    # Writes the `###` line that ends a block.
    def end_block : self
      header
      @io << "###\n"
      self
    end

    def write(record : Record) : self
      header
      @io << Writer.escape(record.seqid, seqid: true) << '\t'
      @io << (record.source.try { |source| Writer.escape(source) } || ".") << '\t'
      @io << Writer.escape(record.type) << '\t'
      @io << record.span.start + 1 << '\t' << record.span.stop << '\t'
      if score = record.score
        @io << score
      else
        @io << '.'
      end
      @io << '\t' << record.span.strand.symbol << '\t'
      if phase = record.phase
        @io << phase
      else
        @io << '.'
      end
      @io << '\t'
      if record.attributes.empty?
        @io << '.'
      else
        record.attributes.each_with_index do |attribute, i|
          @io << ';' if i > 0
          @io << Writer.escape(attribute.tag, attribute: true) << '='
          attribute.values.each_with_index do |value, j|
            @io << ',' if j > 0
            @io << Writer.escape(value, attribute: true, value: true)
          end
        end
      end
      @io << '\n'
      self
    end

    def <<(record : Record) : self
      write(record)
    end

    # Escapes *text* for a GFF3 column.
    def self.escape(text : String, *, seqid : Bool = false, attribute : Bool = false, value : Bool = false) : String
      String.build do |io|
        text.each_byte do |byte|
          reserved = byte < 0x20 || byte == 0x7f || byte == '%'.ord
          reserved ||= seqid && !(byte.chr.alphanumeric? && byte < 0x80 || ".:^*$@!+_?-|".includes?(byte.chr))
          reserved ||= attribute && (byte == ';'.ord || byte == '='.ord || byte == '&'.ord)
          reserved ||= value && byte == ','.ord
          if reserved
            io << '%' << (byte < 16 ? "0" : "") << byte.to_s(16).upcase
          else
            io.write_byte(byte)
          end
        end
      end
    end

    private def header : Nil
      return if @started
      @started = true
      @io << "##gff-version 3\n"
    end
  end
end
