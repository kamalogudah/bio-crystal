require "./coordinates"
require "./read_only"
require "./feature"
require "./reference"
require "./sequence/common"
require "./sequence/dblink"
require "./sequence/na"
require "./sequence/aa"
require "./sequence/quality_score"
require "./sequence/masker"
require "./sequence/format"
require "./sequence/adapter"

module Bio
  # A biological sequence record: residues plus identifiers, annotations, and
  # quality scores.
  #
  # This is the format-neutral record that parsers produce and writers consume
  # (BioRuby's "biosequence"). The residues are an immutable `String`; every
  # transformation returns a new `Sequence` and leaves the receiver unchanged.
  #
  # ```
  # seq = Bio::Sequence.new("acgtn", entry_id: "chr1", definition: "chr1 test")
  # seq.upcase.seq   # => "ACGTN"
  # seq[1...3].seq   # => "cg"
  # seq.reverse.to_s # => "ntgca"
  #
  # gene = Bio::Sequence.new("ATGAAATGA", entry_id: "g1")
  # gene.reverse_complement.seq # => "TCATTTCAT"
  # gene.translate.seq          # => "MK*"
  # gene.na.gc_percent          # => 22
  # ```
  #
  # Residues are single ASCII bytes, so `size`, indices, and ranges count bytes.
  # Ranges and indices are zero-based and half-open, like `String#[]`; see
  # `Bio::Span` for coordinates read from files. The `Common` operations
  # (`subseq`, `window_search`, `composition`, `total`, `randomize`,
  # `splice`) apply to records. `#na` and `#aa` give the residues as a
  # `Bio::Sequence::NA` or `Bio::Sequence::AA` for the type-specific
  # operations; `#complement`, `#reverse_complement`, and `#translate` are
  # also available on the record, keeping its case and identifiers.
  #
  # ## Metadata
  #
  # Every field but `seq` is optional and defaults to `nil` (or an empty list).
  # Parsers fill what their format holds. Lists are read-only `Slice`s:
  # writing to one raises. `quality_scores`, when present, has one score per
  # residue, except in a *scores-only* record: one with no residues, as read
  # from a numeric QUAL file (`Bio::FastaNumericFormat`), may hold scores
  # alone. Transformations keep or reverse its scores; slicing counts
  # residues, so a slice of it has no scores.
  #
  # ## Quality scores
  #
  # `quality_scores` are decoded integers on the scale `quality_score_type`
  # names (Phred or Solexa), never FASTQ characters, and the scale is never
  # guessed from the values. `Bio::Sequence::QualityScore` documents the
  # conversions and how each FASTQ variant maps scores to ASCII.
  # `#error_probabilities` and `#convert_quality_scores` apply them to a
  # record, and the `SequenceMasker` methods mask residues by score,
  # probability, or any predicate:
  #
  # ```
  # read = Bio::Sequence.new("ACGT", quality_scores: [40, 3, 20, 10],
  #   quality_score_type: :phred)
  # read.error_probabilities                                        # => [0.0001, 0.501..., 0.01, 0.1]
  # read.convert_quality_scores(:solexa).quality_scores.try(&.to_a) # => [40, 0, 20, 10]
  # read.mask_with_quality_score(20, 'N').seq                       # => "ANGN"
  # ```
  #
  # ## What transformations keep
  #
  # | Method | Features | Quality scores | Topology | Other fields |
  # | --- | --- | --- | --- | --- |
  # | `upcase`, `downcase`, `forward_complement` | kept | kept | kept | kept |
  # | masking with a one-character mask | kept | kept | kept | kept |
  # | masking with a longer or empty mask | dropped | dropped | kept | kept |
  # | `reverse`, `reverse_complement` | dropped | reversed | kept | kept |
  # | `[]`, `subseq`, `window_search` | dropped | sliced | linear | kept |
  # | `splice`, `randomize` | dropped | dropped | linear | kept |
  # | `translate` | dropped | dropped | linear | only `entry_id`, `definition` |
  #
  # Features keep their INSDC location text, and mapping it through a
  # transformation that moves residues is not implemented yet, so those
  # transformations drop the features. `#locations_of` parses a feature's
  # location against the record, and `#splice` extracts its residues:
  #
  # ```
  # rec = Bio::Sequence.new("atgcccttt", features: [Bio::Feature.new("CDS", "complement(join(1..3,7..9))")])
  # rec.splice(rec.features.first).seq # => "aaacat"
  # ```
  #
  # ## Ownership
  #
  # A `Sequence`, the `String`s it holds, and its lists are immutable values,
  # so they can be kept, shared between fibers, and used as hash keys freely.
  #
  # * `seq` and `to_s` return the stored `String` itself; nothing is copied.
  # * Slicing (`#[]`) and every transformation return a new `Sequence`. A
  #   slice is not a view: a partial slice copies its residues, so it does not
  #   keep a large original alive. Unchanged residues, as in a full-range
  #   slice, may be shared, which is safe because they are immutable.
  # * The constructor copies the lists it is given (unless they are already
  #   read-only `Slice`s), so changing the caller's arrays later does not
  #   change the record.
  # * A parser builds each record from its own copies. It may reuse its input
  #   buffers for the next record, but records it already returned never change
  #   and do not refer to those buffers.
  #
  # ## Differences from BioRuby
  #
  # BioRuby's `Bio::Sequence` has setters for every field and forwards
  # unknown methods to its `seq`, a mutable `String` subclass. Here fields
  # are set through the constructor or `#copy_with`, and string-like
  # operations are explicit methods. BioRuby's `moltype`, `auto`, and
  # `guess` are not ported; call `#na` or `#aa`.
  class Sequence
    include Common
    include SequenceMasker

    # Whether a molecule is single-, double-, or mixed-stranded.
    enum Strandedness
      Single
      Double
      Mixed
    end

    # The residues, without line breaks or whitespace.
    getter seq : String

    # The record identifier, for example the first word of a FASTA header.
    getter entry_id : String?

    # The free-text definition. For FASTA input this is the whole header line
    # after `>`, so it normally begins with `entry_id`.
    getter definition : String?

    # Whether the molecule is linear or circular. Formats without topology,
    # such as FASTA, read as `Topology::Linear`.
    getter topology : Topology

    # The molecule type as the record states it, for example `"DNA"`,
    # `"mRNA"`, or `"protein"`.
    getter molecule_type : String?

    # Annotated regions, in record order.
    getter features : Slice(Feature)

    # Cited references, in record order.
    getter references : Slice(Reference)

    # Cross-references to entries in other databases.
    getter dblinks : Slice(DBLink)

    # Free-text comments.
    getter comments : String?

    # Keywords, in record order.
    getter keywords : Slice(String)

    # One quality score per residue on the `quality_score_type` scale, or
    # `nil` if the record has none.
    getter quality_scores : Slice(Int32)?

    # The scale of `quality_scores`, if known.
    getter quality_score_type : QualityScoreType?

    # Sequence version: changes when the residues change.
    getter sequence_version : Int32?

    getter strandedness : Strandedness?

    # Data class, for example EMBL's `"STD"`.
    getter data_class : String?

    # Database division, for example GenBank's `"BCT"`.
    getter division : String?

    getter primary_accession : String?
    getter secondary_accessions : Slice(String)

    # Dates and releases are kept as the record writes them.
    getter date_created : String?
    getter date_modified : String?
    getter release_created : String?
    getter release_modified : String?

    # Entry version: changes when any part of the entry changes.
    getter entry_version : Int32?

    # Organism species, for example `"Escherichia coli"`.
    getter species : String?

    # Taxonomic lineage, from the broadest group.
    getter classification : Slice(String)

    # Organelle the molecule comes from, for example `"mitochondrion"`.
    getter organelle : String?

    # Namespace of `entry_id` and the accessions, for example `"GenBank"`.
    getter id_namespace : String?

    # Other identifiers of this entry itself, such as an NCBI GI number.
    # Links to other entries belong in `dblinks`.
    getter other_seqids : Slice(DBLink)

    # Raises `ArgumentError` if *quality_scores* does not have one score per
    # residue. A record with no residues may hold any number of scores.
    def initialize(@seq : String, *, @entry_id : String? = nil, @definition : String? = nil,
                   @topology : Topology = Topology::Linear, @molecule_type : String? = nil,
                   features : Enumerable(Feature) = Slice(Feature).empty,
                   references : Enumerable(Reference) = Slice(Reference).empty,
                   dblinks : Enumerable(DBLink) = Slice(DBLink).empty,
                   @comments : String? = nil,
                   keywords : Enumerable(String) = Slice(String).empty,
                   quality_scores : Enumerable(Int32)? = nil,
                   @quality_score_type : QualityScoreType? = nil,
                   @sequence_version : Int32? = nil, @strandedness : Strandedness? = nil,
                   @data_class : String? = nil, @division : String? = nil,
                   @primary_accession : String? = nil,
                   secondary_accessions : Enumerable(String) = Slice(String).empty,
                   @date_created : String? = nil, @date_modified : String? = nil,
                   @release_created : String? = nil, @release_modified : String? = nil,
                   @entry_version : Int32? = nil, @species : String? = nil,
                   classification : Enumerable(String) = Slice(String).empty,
                   @organelle : String? = nil, @id_namespace : String? = nil,
                   other_seqids : Enumerable(DBLink) = Slice(DBLink).empty)
      @features = Bio.read_only(features)
      @references = Bio.read_only(references)
      @dblinks = Bio.read_only(dblinks)
      @keywords = Bio.read_only(keywords)
      @secondary_accessions = Bio.read_only(secondary_accessions)
      @classification = Bio.read_only(classification)
      @other_seqids = Bio.read_only(other_seqids)
      @quality_scores = scores = quality_scores.try { |list| Bio.read_only(list) }
      if scores && scores.size != @seq.bytesize && !@seq.empty?
        raise ArgumentError.new("#{scores.size} quality scores for #{@seq.bytesize} residues")
      end
    end

    def_equals_and_hash @seq, @entry_id, @definition, @topology, @molecule_type, @features,
      @references, @dblinks, @comments, @keywords, @quality_scores, @quality_score_type,
      @sequence_version, @strandedness, @data_class, @division, @primary_accession,
      @secondary_accessions, @date_created, @date_modified, @release_created, @release_modified,
      @entry_version, @species, @classification, @organelle, @id_namespace, @other_seqids

    # Returns a copy with the given fields replaced. Pass `nil` explicitly to
    # clear a nilable field.
    def copy_with(seq : String = @seq, *, entry_id : String? = @entry_id,
                  definition : String? = @definition, topology : Topology = @topology,
                  molecule_type : String? = @molecule_type,
                  features : Enumerable(Feature) = @features,
                  references : Enumerable(Reference) = @references,
                  dblinks : Enumerable(DBLink) = @dblinks, comments : String? = @comments,
                  keywords : Enumerable(String) = @keywords,
                  quality_scores : Enumerable(Int32)? = @quality_scores,
                  quality_score_type : QualityScoreType? = @quality_score_type,
                  sequence_version : Int32? = @sequence_version,
                  strandedness : Strandedness? = @strandedness,
                  data_class : String? = @data_class, division : String? = @division,
                  primary_accession : String? = @primary_accession,
                  secondary_accessions : Enumerable(String) = @secondary_accessions,
                  date_created : String? = @date_created, date_modified : String? = @date_modified,
                  release_created : String? = @release_created,
                  release_modified : String? = @release_modified,
                  entry_version : Int32? = @entry_version, species : String? = @species,
                  classification : Enumerable(String) = @classification,
                  organelle : String? = @organelle, id_namespace : String? = @id_namespace,
                  other_seqids : Enumerable(DBLink) = @other_seqids) : Sequence
      Sequence.new(seq, entry_id: entry_id, definition: definition, topology: topology,
        molecule_type: molecule_type, features: features, references: references,
        dblinks: dblinks, comments: comments, keywords: keywords, quality_scores: quality_scores,
        quality_score_type: quality_score_type, sequence_version: sequence_version,
        strandedness: strandedness, data_class: data_class, division: division,
        primary_accession: primary_accession, secondary_accessions: secondary_accessions,
        date_created: date_created, date_modified: date_modified,
        release_created: release_created, release_modified: release_modified,
        entry_version: entry_version, species: species, classification: classification,
        organelle: organelle, id_namespace: id_namespace, other_seqids: other_seqids)
    end

    # Returns `self`: a `Sequence` is already the normalized record that
    # `Bio::DB#to_biosequence` produces, so writers can accept either.
    def to_biosequence : Sequence
      self
    end

    # Returns `true` if `topology` is `Topology::Circular`.
    def circular? : Bool
      @topology.circular?
    end

    # Returns `primary_accession` followed by `secondary_accessions`.
    def accessions : Array(String)
      accessions = [] of String
      @primary_accession.try { |accession| accessions << accession }
      accessions.concat(@secondary_accessions)
    end

    # The same as `classification`, as in BioRuby.
    def taxonomy : Slice(String)
      @classification
    end

    # Returns the error probability of each quality score, or `nil` if the
    # record has no quality scores. See `QualityScore.error_probabilities`.
    #
    # Raises `ArgumentError` if the record has quality scores but no
    # `quality_score_type`, since the scale is never guessed.
    def error_probabilities : Array(Float64)?
      scores = @quality_scores || return
      QualityScore.error_probabilities(scores, required_quality_score_type)
    end

    # Returns a copy whose quality scores are converted to scale *type* and
    # whose `quality_score_type` is *type*. See `QualityScore.convert` for
    # rounding. A record without quality scores only gets the new type.
    #
    # Raises `ArgumentError` if the record has quality scores but no
    # `quality_score_type`, or holds a negative Phred score.
    def convert_quality_scores(type : QualityScoreType) : Sequence
      scores = @quality_scores || return copy_with(quality_score_type: type)
      copy_with(quality_scores: QualityScore.convert(scores, from: required_quality_score_type, to: type),
        quality_score_type: type)
    end

    # Returns the residues as a `Bio::Sequence::NA`, lower-cased and without
    # whitespace, for nucleic acid operations.
    def na : NA
      NA.new(@seq)
    end

    # Returns the residues as a `Bio::Sequence::AA`, upper-cased and without
    # whitespace, for amino acid operations.
    def aa : AA
      AA.new(@seq)
    end

    # Returns a copy whose residues are upper-cased (ASCII only).
    def upcase : Sequence
      copy_with(seq: map_bytes { |byte| 'a'.ord <= byte <= 'z'.ord ? byte - 32 : byte })
    end

    # Returns a copy whose residues are lower-cased (ASCII only).
    def downcase : Sequence
      copy_with(seq: map_bytes { |byte| 'A'.ord <= byte <= 'Z'.ord ? byte + 32 : byte })
    end

    # Returns a copy with the residues, and quality scores, in reverse order.
    # A circular sequence stays circular. Features are dropped.
    def reverse : Sequence
      copy_with(seq: @seq.reverse, features: Slice(Feature).empty,
        quality_scores: @quality_scores.try { |scores| reversed(scores) })
    end

    # Returns the reverse complement of nucleotide residues, keeping their
    # case: `"ATGr"` gives `"yCAT"`. RNA (residues holding `U`) pairs `A` with
    # `U`. Symbols that are not nucleotide codes, such as gaps, are kept.
    # Quality scores are reversed, features are dropped, and topology is kept.
    #
    # As in BioRuby, this is also `#complement`; `#forward_complement`
    # complements base by base. Applying it twice gives the original residues
    # unless they mix `T` and `U`.
    def reverse_complement : Sequence
      copy_with(seq: reverse_complement_residues(@seq), features: Slice(Feature).empty,
        quality_scores: @quality_scores.try { |scores| reversed(scores) })
    end

    # :ditto:
    def complement : Sequence
      reverse_complement
    end

    # Returns the complement of each nucleotide residue in place, keeping
    # case, positions, features, and quality scores.
    def forward_complement : Sequence
      copy_with(seq: NA.complement(@seq, NA.rna?(@seq), reverse: false))
    end

    # Returns the protein that the residues encode, keeping `entry_id` and
    # `definition`. See `Bio::Sequence::NA#translate` for *frame*, *table*,
    # and *unknown*; case does not matter here, and the result is upper case.
    def translate(frame : Int = 1, table : CodonTable | Int = 1, unknown : Char = 'X') : Sequence
      Sequence.new(NA.translate(@seq, frame, table, unknown), entry_id: @entry_id,
        definition: @definition)
    end

    # Parses the location of *feature* against this record: with its
    # `topology`, so a circular record accepts ranges and sites that cross
    # the origin, and its length, so local positions past the end raise.
    #
    # Raises `Bio::LocationError` as `Bio::Locations.parse` does.
    def locations_of(feature : Feature) : Locations
      feature.locations(topology: @topology, sequence_length: size)
    end

    # Returns the residues of *feature*, in biological order with each
    # `complement(...)` applied, as `#splice(Locations)` does with
    # `#locations_of(feature)`. The result keeps the identifiers but not
    # features or quality scores.
    #
    # Raises `Bio::LocationError` as `#locations_of` does, and
    # `ArgumentError` if the feature lies on another record.
    def splice(feature : Feature) : Sequence
      splice(locations_of(feature))
    end

    # Returns a copy holding *count* residues from the zero-based *start*,
    # with the matching quality scores. The slice of a circular sequence is
    # linear and does not wrap around the origin. Features are dropped.
    #
    # Raises `IndexError` if *start* is outside the sequence.
    def [](start : Int, count : Int) : Sequence
      residues = @seq.byte_slice(start, count)
      start = start < 0 ? start + size : start
      copy_with(seq: residues, topology: Topology::Linear, features: Slice(Feature).empty,
        quality_scores: @quality_scores.try { |scores| copied(scores, start, residues.bytesize) })
    end

    # Writes the residues to *io*.
    def to_s(io : IO) : Nil
      io << @seq
    end

    private def required_quality_score_type : QualityScoreType
      @quality_score_type ||
        raise ArgumentError.new("The record has quality scores but no quality_score_type")
    end

    private def derived(residues : String) : Sequence
      copy_with(seq: residues, topology: Topology::Linear, features: Slice(Feature).empty,
        quality_scores: nil)
    end

    private def reverse_complement_residues(residues : String) : String
      NA.complement(residues, NA.rna?(@seq), reverse: true)
    end

    private def reversed(scores : Slice(Int32)) : Slice(Int32)
      Slice.new(scores.size, read_only: true) { |i| scores[scores.size - 1 - i] }
    end

    private def copied(scores : Slice(Int32), start : Int, count : Int) : Slice(Int32)
      Slice.new(count, read_only: true) { |i| scores[start + i] }
    end

    # Maps each byte of the residues. The block must leave non-ASCII bytes
    # unchanged so the result stays valid UTF-8.
    private def map_bytes(& : UInt8 -> UInt8) : String
      source = @seq.to_slice
      String.new(source.size) do |buffer|
        source.each_with_index { |byte, index| buffer[index] = yield byte }
        {source.size, 0}
      end
    end
  end
end
