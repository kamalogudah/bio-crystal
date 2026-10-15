# Malformed-input fuzzing for the supported parsers. See fuzz/README.md.
#
# Each target feeds one input to a parser in every mode it has (strict,
# lenient, through `Bio::FlatFile`, auto-detected) and uses what it returns
# (conversion to `Bio::Sequence`, feature locations, writers, re-reading the
# written output). An input passes if it parses or fails with a typed error:
# `Bio::ParseError` (which includes `Bio::LocationError`) or
# `Bio::FormatDetectionError`. Any other exception is a finding.
#
# This file defines no entry point, so specs can require it.
require "digest/sha256"
require "log"
require "../src/bio-crystal"

module Fuzz
  # Errors that malformed input may raise.
  alias Expected = Bio::ParseError | Bio::FormatDetectionError

  enum Outcome
    Parsed
    Rejected
    Unwritable
  end

  # A writer's documented refusal of a value it cannot represent.
  class Unwritable < Exception
  end

  # Runs a writer, turning its documented refusal into `Unwritable`.
  def self.writing(&)
    yield
  rescue error : ArgumentError
    raise error unless error.message.try(&.starts_with?("Cannot write"))
    raise Unwritable.new(error.message)
  end

  # An exception that is not a typed parse error, with the input that raised it.
  class Finding < Exception
    getter target : String
    getter input : Bytes

    def initialize(@target : String, @input : Bytes, cause : Exception)
      super("#{cause.class}: #{cause.message}", cause)
    end

    def digest : String
      Digest::SHA256.hexdigest(@input)[0, 16]
    end
  end

  TARGETS = {
    "fasta"   => ->(input : Bytes) { fasta(input) },
    "fastq"   => ->(input : Bytes) { fastq(input) },
    "genbank" => ->(input : Bytes) { genbank(input) },
    "embl"    => ->(input : Bytes) { embl(input) },
    "gff3"    => ->(input : Bytes) { gff3(input) },
    "newick"  => ->(input : Bytes) { newick(input) },
  }

  # Records each target writes and reads back per input. Every record is
  # parsed; only the first ones are round-tripped, so inputs with millions of
  # records measure the parser rather than the round trip.
  ROUND_TRIPS = 256

  @@round_trips = 0

  # Returns `true` while the current input may round-trip another record.
  private def self.round_trip? : Bool
    (@@round_trips -= 1) >= 0
  end

  # Runs *target* on *input*: `Rejected` if any mode raised an expected
  # error, otherwise `Unwritable` if a writer refused a parsed value, otherwise
  # `Parsed`. Raises `Finding` for anything else.
  def self.check(target : String, input : Bytes) : Outcome
    proc = TARGETS[target]? || raise ArgumentError.new("unknown target #{target}")
    @@round_trips = ROUND_TRIPS
    proc.call(input)
  rescue error : Finding
    raise error
  rescue error : Exception
    raise Finding.new(target, input, error)
  end

  # Runs each block and returns the combined outcome.
  private macro modes(*blocks)
    %outcome = Outcome::Parsed
    {% for block in blocks %}
      begin
        {{ block.body }}
      rescue Expected
        %outcome = Outcome::Rejected
      rescue Unwritable
        %outcome = Outcome::Unwritable if %outcome.parsed?
      end
    {% end %}
    %outcome
  end

  private def self.worst(a : Outcome, b : Outcome) : Outcome
    a.rejected? || b.rejected? ? Outcome::Rejected : (a.unwritable? || b.unwritable? ? Outcome::Unwritable : Outcome::Parsed)
  end

  def self.io(input : Bytes) : IO::Memory
    IO::Memory.new(input, writable: false)
  end

  def self.fasta(input : Bytes) : Outcome
    modes(
      -> { Bio::Fasta::Reader.new(io(input)).each { |record| fasta_use(record) } },
      -> { Bio::Fasta::Reader.new(io(input), 16, lenient: true).each { |record| fasta_use(record) } },
      -> {
        Bio::FlatFile.open(Bio::FastaFormat, io(input)) do |file|
          file.each do |entry|
            entry.gi
            entry.accession
            entry.identifiers
            fasta_use(entry.to_biosequence)
          end
        end
      },
      -> { Bio::FlatFile.auto(io(input)) { |file| file.each(&.to_biosequence) } },
    )
  end

  private def self.fasta_use(record : Bio::Sequence) : Nil
    return unless round_trip?
    text = writing { record.to_fasta }
    again = Bio::Fasta::Reader.new(IO::Memory.new(text)).first
    unless again.seq == record.seq && again.definition == record.definition
      raise "FASTA round trip changed #{record.entry_id.inspect}"
    end
    record.definition.try { |definition| Bio::FastaDefline.new(definition).id_strings }
  end

  ENCODINGS = [Bio::Fastq::Encoding::Sanger, Bio::Fastq::Encoding::Solexa, Bio::Fastq::Encoding::Illumina13]

  def self.fastq(input : Bytes) : Outcome
    outcome = Outcome::Parsed
    ENCODINGS.each do |encoding|
      outcome = worst outcome, modes(
        -> { Bio::Fastq::Reader.new(io(input), encoding: encoding).each { |read| fastq_use(read, encoding) } },
        -> { Bio::Fastq::Reader.new(io(input), encoding: encoding, lenient: true).each { |read| fastq_use(read, encoding) } },
        -> {
          Bio::Fastq.open(io(input), encoding: encoding) do |file|
            file.each { |entry| fastq_use(entry.to_biosequence, encoding) }
          end
        },
      )
    end
    worst outcome, modes(-> { Bio::FlatFile.auto(io(input)) { |file| file.each(&.entry_id) } })
  end

  private def self.fastq_use(read : Bio::Sequence, encoding : Bio::Fastq::Encoding) : Nil
    return unless round_trip?
    read.mask_with_quality_score(20, 'N')
    text = writing { read.to_fastq(encoding) }
    again = Bio::Fastq::Reader.new(IO::Memory.new(text), encoding: encoding).first
    raise "FASTQ round trip changed #{read.entry_id.inspect}" unless again.seq == read.seq
    ENCODINGS.each { |other| writing { read.to_fastq(other) } }
  end

  def self.genbank(input : Bytes) : Outcome
    modes(
      -> { Bio::FlatFile.open(Bio::GenBank, io(input)) { |file| file.each { |entry| insdc_use(entry.to_biosequence, :genbank) } } },
      -> { Bio::FlatFile.open(Bio::GenBank, io(input), lenient: true) { |file| file.each { |entry| insdc_use(entry.to_biosequence, :genbank) } } },
      -> { Bio::FlatFile.open(Bio::GenPept, io(input), lenient: true) { |file| file.each(&.to_biosequence) } },
      -> { Bio::FlatFile.auto(io(input)) { |file| file.each(&.to_biosequence) } },
    )
  end

  def self.embl(input : Bytes) : Outcome
    modes(
      -> { Bio::FlatFile.open(Bio::EMBL, io(input)) { |file| file.each { |entry| insdc_use(entry.to_biosequence, :embl) } } },
      -> { Bio::FlatFile.open(Bio::EMBL, io(input), lenient: true) { |file| file.each { |entry| insdc_use(entry.to_biosequence, :embl) } } },
      -> { Bio::FlatFile.auto(io(input)) { |file| file.each(&.to_biosequence) } },
    )
  end

  # Parses every feature location, splices the features the record can
  # hold, and writes the record in its own format.
  private def self.insdc_use(record : Bio::Sequence, format : Symbol) : Nil
    return unless round_trip?
    record.features.each do |feature|
      begin
        locations = record.locations_of(feature)
        record.splice(locations) unless locations.any?(&.remote?)
      rescue Expected
        # A malformed or out-of-range location is a typed error, not a finding.
      end
    end
    writing { record.output(format == :genbank ? :genbank : :embl) }
  end

  def self.gff3(input : Bytes) : Outcome
    modes(
      -> {
        Bio::GFF3::Reader.new(io(input)).each do |record|
          record.to_feature.locations
          record.to_h
        end
      },
      -> {
        reader = Bio::GFF3::Reader.new(io(input), lenient: true)
        reader.each_block do |block|
          block.roots.each { |root| block.children(root) }
          block.each { |feature| feature.to_feature.locations; block.parents(feature); block.derived(feature) }
        end
        reader.sequences.each(&.seq)
      },
      -> { Bio::GFF3::Reader.new(io(input), lenient: true).annotated_sequences.each { |seq| gff3_use(seq) } },
    )
  end

  private def self.gff3_use(seq : Bio::Sequence) : Nil
    seq.features.each do |feature|
      begin
        seq.splice(feature)
      rescue Expected
      end
    end
  end

  def self.newick(input : Bytes) : Outcome
    modes(
      -> { Bio::Newick::Reader.new(io(input)).each { |tree| newick_use(tree, :names) } },
      -> { Bio::Newick::Reader.new(io(input), internal_labels: :support).each { |tree| newick_use(tree, :support) } },
      -> { Bio::Newick::Reader.new(io(input), max_tree_size: 256).each(&.leaves) },
    )
  end

  # The writer must write every tree the reader returns, and reading the
  # output back must give the same tree.
  private def self.newick_use(tree : Bio::Tree, labels : Bio::Newick::InternalLabels) : Nil
    tree.leaves
    return unless round_trip?
    tree.total_distance
    tree.distance_matrix if tree.size <= 64
    text = writing { tree.to_nhx }
    again = Bio::Newick.parse(text, internal_labels: labels)
    unless again.to_nhx == text
      raise "Newick round trip changed the tree: #{text.inspect} -> #{again.to_nhx.inspect}"
    end
  end
end
