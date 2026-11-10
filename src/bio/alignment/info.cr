module Bio
  class Alignment
    # Column frequencies and information measures for a multiple alignment.
    # Symbols are counted literally (so ambiguity codes remain distinct);
    # gaps can be included or omitted from each column's denominator.
    class AlignInfo
      getter alignment : Alignment

      def initialize(@alignment : Alignment)
      end

      # Counts residues by column. Short rows contribute the alignment gap
      # character, matching `Alignment#site` semantics.
      def pssm(*, include_gaps : Bool = false) : Array(Hash(Char, Int32))
        Array.new(@alignment.length) do |column|
          counts = Hash(Char, Int32).new(0)
          @alignment.site(column).each do |symbol|
            counts[symbol] += 1 if include_gaps || !@alignment.gap?(symbol)
          end
          counts
        end
      end

      # Shannon entropy in bits for each column. Empty columns have entropy 0.
      def entropy(*, include_gaps : Bool = false) : Array(Float64)
        pssm(include_gaps: include_gaps).map do |counts|
          total = counts.values.sum
          if total == 0
            0.0
          else
            counts.values.sum do |count|
              probability = count.to_f64 / total
              -probability * Math.log2(probability)
            end
          end
        end
      end

      # Information content in bits relative to *alphabet_size* equally
      # likely symbols. Columns without observations have zero information.
      def information_content(alphabet_size : Int32, *, include_gaps : Bool = false) : Array(Float64)
        raise ArgumentError.new("alphabet_size must be positive") unless alphabet_size > 0
        maximum = Math.log2(alphabet_size.to_f64)
        entropy(include_gaps: include_gaps).map { |value| maximum - value }
      end

      # Summary statistics for every alignment column.
      def summary(*, include_gaps : Bool = false) : Array(ColumnSummary)
        pssm(include_gaps: include_gaps).map do |counts|
          total = counts.values.sum
          consensus = counts.max_by? { |symbol, count| {count, -symbol.ord} }.try(&.[0])
          ColumnSummary.new(counts, total, consensus, counts.size)
        end
      end

      struct ColumnSummary
        getter counts : Hash(Char, Int32)
        getter observations : Int32
        getter consensus : Char?
        getter distinct_symbols : Int32

        def initialize(@counts, @observations, @consensus, @distinct_symbols)
        end
      end
    end
  end
end
