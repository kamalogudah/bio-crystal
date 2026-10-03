module Bio::GFF3
  # One GFF3 feature: the lines that share an `ID`, or a single line
  # without one.
  #
  # A CDS split over exons, for example, is written as one line per exon
  # with the same `ID`; its `Feature` holds them all, and `#to_feature`
  # joins them into one INSDC location:
  #
  # ```
  # cds = Bio::GFF3::Feature.new([
  #   Bio::GFF3::Record.new("ctg1", "CDS", Bio::Span.from_one_based(30, 45, strand: :reverse), phase: 0,
  #     attributes: [Bio::GFF3::Attribute.new("ID", "cds1")]),
  #   Bio::GFF3::Record.new("ctg1", "CDS", Bio::Span.from_one_based(5, 10, strand: :reverse), phase: 2,
  #     attributes: [Bio::GFF3::Attribute.new("ID", "cds1")]),
  # ])
  # cds.spans.map(&.to_range) # => [29...45, 4...10]
  # cds.bounds.to_range       # => 4...45
  # cds.to_feature.position   # => "complement(join(5..10,30..45))"
  # ```
  #
  # `Block` builds features from a reader's records and resolves their
  # `Parent` relations. A `Feature` is immutable.
  class Feature
    # The lines of the feature, in the order read.
    getter records : Slice(Record)

    # Raises `ArgumentError` if *records* is empty, or if its records differ
    # in `ID`, seqid, or type, or there are several and they have no `ID`.
    def initialize(records : Enumerable(Record))
      @records = Bio.read_only(records)
      first = @records.first? || raise ArgumentError.new("A GFF3 feature needs at least one line")
      if @records.size > 1 && first.id.nil?
        raise ArgumentError.new("Only lines with an ID can form one GFF3 feature")
      end
      @records.each do |record|
        if record.id != first.id || record.seqid != first.seqid || record.type != first.type
          raise ArgumentError.new("GFF3 feature #{first.id} mixes lines of another ID, seqid, or type")
        end
      end
    end

    def_equals_and_hash @records

    # The shared `ID`, or `nil` for a single line without one.
    def id : String?
      @records.first.id
    end

    # The first line's `Name`, or `nil`.
    def name : String?
      @records.first.name
    end

    # The landmark.
    def seqid : String
      @records.first.seqid
    end

    # The feature type.
    def type : String
      @records.first.type
    end

    # The span of each line, in the order read.
    def spans : Array(Span)
      @records.map(&.span).to_a
    end

    # The smallest span covering every line, on the shared strand (or
    # `Strand::Unknown` if the lines differ).
    def bounds : Span
      start = @records.min_of(&.start)
      stop = @records.max_of(&.stop)
      Span.new(start, stop, strand: strand || Strand::Unknown)
    end

    # The strand of every line, or `nil` if they differ.
    def strand : Strand?
      first = @records.first.strand
      first if @records.all? { |record| record.strand == first }
    end

    # The distinct `Parent` IDs of all lines, in order of appearance.
    def parent_ids : Array(String)
      ids_of(&.parent_ids)
    end

    # The distinct `Derives_from` IDs of all lines, in order of appearance.
    def derives_from_ids : Array(String)
      ids_of(&.derives_from_ids)
    end

    # Returns `true` if any line has `Is_circular=true`.
    def circular? : Bool
      @records.any?(&.circular?)
    end

    # The attributes of all lines, each distinct one once, in order of
    # appearance. Lines usually repeat the same attributes.
    def attributes : Array(Attribute)
      seen = Set(Attribute).new
      @records.flat_map(&.attributes.to_a).select { |attribute| seen.add?(attribute) }
    end

    # The INSDC location of the feature: the single line's location, or a
    # `join(...)` of every line in biological order (inside one
    # `complement(...)` when all are on the reverse strand; in the order read
    # when strands are mixed).
    def locations : Locations
      return @records.first.locations if @records.size == 1

      case strand
      when Strand::Reverse
        ordered = @records.to_a.sort_by!(&.start)
        leaves = ordered.map { |record| Record.location(record.span.copy_with(strand: Strand::Forward)) }
        Locations.new(Locations::Operator::Join, leaves, complement: true)
      when Strand::Forward, Strand::Unstranded, Strand::Unknown
        ordered = @records.to_a.sort_by!(&.start)
        Locations.new(Locations::Operator::Join, ordered.map { |record| Record.location(record.span) })
      else
        Locations.new(Locations::Operator::Join, @records.map { |record| Record.location(record.span) })
      end
    end

    # Converts the feature to a `Bio::Feature`: the type as key, `#locations`
    # as position, and one quoted qualifier per value of `#attributes`.
    # Phases, scores, and sources of the lines are not kept.
    def to_feature : Bio::Feature
      Bio::Feature.new(type, locations, Record.qualifiers(attributes))
    end

    def inspect(io : IO) : Nil
      io << "#<Bio::GFF3::Feature " << seqid << ' ' << type
      if id = self.id
        io << " ID=" << id
      end
      io << " lines=" << @records.size << '>'
    end

    private def ids_of(& : Record -> Array(String)) : Array(String)
      ids = [] of String
      @records.each { |record| yield(record).each { |id| ids << id unless ids.includes?(id) } }
      ids
    end
  end

  # The features between two `###` directives (or the start or end of the
  # annotation), with their `Parent` and `Derives_from` links resolved.
  #
  # GFF3 lets a line refer to features before or after it, up to the next
  # `###`, so a block is the smallest unit whose references can be checked.
  # `Reader#blocks` yields one per `###`; a file without `###` is one block,
  # held in memory as a whole.
  #
  # ```
  # gff = "##gff-version 3\n" \
  #       "c\t.\tgene\t1\t90\t.\t+\t.\tID=g1\n" \
  #       "c\t.\tmRNA\t1\t90\t.\t+\t.\tID=m1;Parent=g1\n" \
  #       "c\t.\texon\t1\t30\t.\t+\t.\tParent=m1\n" \
  #       "c\t.\texon\t61\t90\t.\t+\t.\tParent=m1\n"
  # block = Bio::GFF3::Reader.new(IO::Memory.new(gff)).blocks.first
  # block.roots.map(&.id)                        # => ["g1"]
  # block.children(block["m1"]).map(&.type)      # => ["exon", "exon"]
  # block.parents(block.features.last).map(&.id) # => ["m1"]
  # ```
  #
  # Building a block raises `Bio::ParseError`, at the offending line, for
  # lines that share an `ID` but not the seqid and type, and for a `Parent`
  # or `Derives_from` that names no `ID` in the block. With *lenient* it logs
  # a warning to `Bio::GFF3::Log` instead, skipping such a line or leaving
  # such a link unresolved.
  class Block
    include Enumerable(Feature)

    # The features in the order of their first line.
    getter features : Slice(Feature)

    @by_id = {} of String => Feature
    @children = {} of String => Array(Feature)
    @derived = {} of String => Array(Feature)

    # Groups *records* into features and resolves their links.
    def initialize(records : Enumerable(Record), *, lenient : Bool = false)
      groups = [] of Array(Record)
      group_of = {} of String => Array(Record)
      records.each do |record|
        id = record.id
        unless id
          groups << [record]
          next
        end
        if group = group_of[id]?
          first = group.first
          if record.seqid != first.seqid || record.type != first.type
            Block.recover(Block.error("Line of feature #{id} has seqid #{record.seqid} and type #{record.type}, " \
                                      "but its first line #{Block.where(first)}has seqid #{first.seqid} and type #{first.type}",
              record, id), "skipped the line", lenient)
            next
          end
          group << record
        else
          group = group_of[id] = [record]
          groups << group
        end
      end

      @features = Bio.read_only(groups.map { |group| Feature.new(group) })
      @features.each { |feature| feature.id.try { |id| @by_id[id] = feature } }
      @features.each do |feature|
        link(feature, "Parent", @children, lenient, &.parent_ids)
        link(feature, "Derives_from", @derived, lenient, &.derives_from_ids)
      end
    end

    # Yields each feature in order.
    def each(& : Feature ->) : Nil
      @features.each { |feature| yield feature }
    end

    # The number of features.
    def size : Int32
      @features.size
    end

    # The feature with *id*, or `nil`.
    def []?(id : String) : Feature?
      @by_id[id]?
    end

    # The feature with *id*.
    #
    # Raises `KeyError` if there is none.
    def [](id : String) : Feature
      @by_id[id]? || raise KeyError.new("No GFF3 feature with ID #{id} in this block")
    end

    # The features whose `Parent` names *feature*, in order.
    def children(feature : Feature) : Array(Feature)
      feature.id.try { |id| @children[id]?.try(&.dup) } || [] of Feature
    end

    # The features *feature*'s `Parent` names, in order; unresolved IDs are
    # left out.
    def parents(feature : Feature) : Array(Feature)
      feature.parent_ids.compact_map { |id| @by_id[id]? }
    end

    # The features whose `Derives_from` names *feature*, in order.
    def derived(feature : Feature) : Array(Feature)
      feature.id.try { |id| @derived[id]?.try(&.dup) } || [] of Feature
    end

    # The features without a resolved `Parent`, in order.
    def roots : Array(Feature)
      @features.select { |feature| parents(feature).empty? }
    end

    # The features converted with `Feature#to_feature`, in order.
    def to_features : Array(Bio::Feature)
      @features.map(&.to_feature).to_a
    end

    private def link(feature : Feature, tag : String, links : Hash(String, Array(Feature)), lenient : Bool,
                     & : Feature -> Array(String)) : Nil
      yield(feature).each do |id|
        if @by_id.has_key?(id)
          (links[id] ||= [] of Feature) << feature
        else
          record = feature.records.find(&.values(tag).includes?(id)) || feature.records.first
          name = feature.id || feature.type
          Block.recover(Block.error("#{tag} #{id} of #{name} is not an ID in this block", record, feature.id),
            "left the link unresolved", lenient)
        end
      end
    end

    protected def self.error(message : String, record : Record, id : String?) : ParseError
      ParseError.new(message, format: FORMAT_NAME, line_number: record.line_number,
        byte_offset: record.byte_offset, entry_id: id)
    end

    protected def self.where(record : Record) : String
      line = record.line_number
      line ? "(line #{line}) " : ""
    end

    protected def self.recover(error : ParseError, action : String, lenient : Bool) : Nil
      raise error unless lenient
      Log.warn(exception: error) { "#{error.message}; #{action}" }
    end
  end
end
