module Bio
  class Sequence
    # Masking of `Bio::Sequence` residues by quality or by any predicate,
    # ported from BioRuby's `Bio::Sequence::SequenceMasker`.
    #
    # ```
    # read = Bio::Sequence.new("ACGTACGT", quality_scores: [10, 30, 40, 5, 30, 30, 20, 40],
    #   quality_score_type: :phred)
    # read.mask_with_quality_score(20, 'N').seq                  # => "NCGNACGT"
    # read.mask_with_error_probability(0.01, 'N').seq            # => "NCGNACGT"
    # read.mask_with_enumerator(0...read.size, '-', &.even?).seq # => "-C-T-C-T"
    # ```
    #
    # Each method returns a new `Sequence` and leaves the receiver unchanged.
    # Position *i* (zero-based) is masked by replacing its residue with
    # *mask*; the case of *mask* is kept as given.
    #
    # *mask* is ASCII. A one-character mask keeps every position in place,
    # so the result keeps its quality scores (masked positions keep theirs)
    # and features. A longer *mask* inserts characters and an empty one
    # deletes the masked residues, as in BioRuby; the residues then no
    # longer line up with the scores or feature positions, so both are
    # dropped. Every other field is kept.
    module SequenceMasker
      # Masks position *i* when the block returns `true` for the *i*-th
      # value of *values*. Values past the last residue are not read, and
      # positions past the last value are not masked.
      #
      # Raises `ArgumentError` if *mask* is not ASCII.
      def mask_with_enumerator(values : Enumerable(T), mask : String | Char,
                               & : T -> Bool) : Sequence forall T
        mask = mask.to_s
        raise ArgumentError.new("Mask #{mask.inspect} is not ASCII") unless mask.ascii_only?
        residues = seq.to_slice
        masked = String.build(residues.size) do |io|
          position = 0
          values.each do |value|
            break if position == residues.size
            if yield value
              io << mask
            else
              io.write_byte(residues[position])
            end
            position += 1
          end
          io.write(residues[position..])
        end
        return copy_with(seq: masked) if mask.bytesize == 1
        copy_with(seq: masked, features: Slice(Feature).empty, quality_scores: nil)
      end

      # Masks each position whose quality score is less than *threshold*.
      # The threshold is on the scale the scores are stored on, whatever
      # `quality_score_type` is; a score equal to it is not masked.
      #
      # Raises `ArgumentError` if the record has no quality scores, or if
      # *mask* is not ASCII.
      def mask_with_quality_score(threshold : Int, mask : String | Char) : Sequence
        scores = quality_scores || raise ArgumentError.new("The record has no quality scores to mask with")
        mask_with_enumerator(scores, mask) { |score| score < threshold }
      end

      # Masks each position whose error probability (see
      # `Bio::Sequence#error_probabilities`) is greater than *threshold*; a
      # probability equal to it is not masked.
      #
      # Raises `ArgumentError` if the record has no quality scores or no
      # `quality_score_type`, or if *mask* is not ASCII.
      def mask_with_error_probability(threshold : Float, mask : String | Char) : Sequence
        probabilities = error_probabilities ||
                        raise ArgumentError.new("The record has no quality scores to mask with")
        mask_with_enumerator(probabilities, mask) { |probability| probability > threshold }
      end
    end
  end
end

# Last, so that `Bio::Sequence` can include the module when this file is
# required on its own.
require "../sequence"
