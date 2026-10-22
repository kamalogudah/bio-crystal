require "../../errors"

module Bio::KEGG
  # A KEGG EXPRESSION table: tab-separated microarray values, one ORF per
  # line, with `#` comment lines.
  #
  # Each line is `ORF  x  y  control  control_background  target
  # target_background`; the four signal columns become the ORF's values in
  # `#orf2val`. Signals are background-subtracted for the statistics and
  # ratios.
  #
  # ```
  # table = Bio::KEGG::EXPRESSION.new(File.read("experiment.tsv"))
  # table.orf2val["b0001"]   # => [1200.0, 200.0, 4200.0, 200.0]
  # table.orf2ratio["b0001"] # => 2.0 (log2 of 4000 / 1000)
  # table.up_regulated(5)    # => [{"b0001", 2.0}, ...]
  # table.orf2rgb["b0001"]   # => "661900"
  # ```
  #
  # A line with fewer than seven columns or a signal that is not a number
  # raises `Bio::ParseError` (format `KEGG EXPRESSION`, with its line).
  #
  # ## Differences from BioRuby
  #
  # The table is immutable: `#orf2ratio` and `#orf2rgb` are computed when
  # called, not filled in by `up_regulated` or `val2rgb`. With a
  # *threshold*, `#up_regulated`, `#down_regulated`, and `#regulated` return
  # exactly the ORFs beyond it (BioRuby also returns the first one that is
  # not, and fails when every ORF is). Averages and spreads of an empty table
  # are `nil`.
  class EXPRESSION
    FORMAT_NAME = "KEGG EXPRESSION"

    # The four signal values of each ORF: control, control background,
    # target, and target background.
    getter orf2val : Hash(String, Array(Float64))

    # The signal that maps to full intensity in `#orf2rgb`.
    getter max_intensity : Int32

    # Parses a whole table from *input*.
    def initialize(input : String | IO, *, @max_intensity : Int32 = 10000)
      @orf2val = {} of String => Array(Float64)
      input.each_line.with_index(1) do |line, number|
        line = line.rchop('\r')
        next if line.starts_with?('#') || line.blank?
        columns = line.split('\t')
        if columns.size < 7
          raise ParseError.new("Expected 7 tab-separated columns, found #{columns.size}",
            format: FORMAT_NAME, line_number: number.to_i64, entry_id: columns[0]?)
        end
        orf = columns[0]
        @orf2val[orf] = columns[3, 4].map do |text|
          text.strip.to_f? || raise ParseError.new("Signal #{text.inspect} is not a number",
            format: FORMAT_NAME, line_number: number.to_i64, entry_id: orf)
        end
      end
    end

    def control_avg : Float64?
      mean(controls)
    end

    def target_avg : Float64?
      mean(targets)
    end

    # Population variance of the background-subtracted control signals.
    def control_var : Float64?
      variance(controls)
    end

    def target_var : Float64?
      variance(targets)
    end

    def control_sd : Float64?
      control_var.try { |var| Math.sqrt(var) }
    end

    def target_sd : Float64?
      target_var.try { |var| Math.sqrt(var) }
    end

    # log2(target / control) of each ORF, background-subtracted.
    def orf2ratio : Hash(String, Float64)
      @orf2val.transform_values { |v| Math.log2(v[2] - v[3]) - Math.log2(v[0] - v[1]) }
    end

    # Each ORF as a color `"rrgg00"`: red from the target and green from the
    # control signal, scaled so `#max_intensity` is `ff`.
    def orf2rgb : Hash(String, String)
      unit = @max_intensity // 255
      @orf2val.transform_values do |v|
        "#{color((v[2] - v[3]) / unit)}#{color((v[0] - v[1]) / unit)}00"
      end
    end

    # The *num* ORFs with the highest ratio, or with a *threshold* every ORF
    # whose ratio is above it, highest first.
    def up_regulated(num : Int = 20, threshold : Float64? = nil) : Array({String, Float64})
      ranked(num, threshold, &.itself)
    end

    # The *num* ORFs with the lowest ratio, or with a *threshold* every ORF
    # whose ratio is below it, lowest first.
    def down_regulated(num : Int = 20, threshold : Float64? = nil) : Array({String, Float64})
      ranked(num, threshold.try(&.-), &.-)
    end

    # The *num* ORFs with the largest absolute ratio, or with a *threshold*
    # every ORF whose absolute ratio is above it.
    def regulated(num : Int = 20, threshold : Float64? = nil) : Array({String, Float64})
      ranked(num, threshold, &.abs)
    end

    # ORFs ordered by `key` of their ratio, largest first.
    private def ranked(num : Int, threshold : Float64?, & : Float64 -> Float64) : Array({String, Float64})
      ratios = orf2ratio.to_a.sort_by! { |(_, ratio)| -(yield ratio) }
      if threshold
        ratios.select { |(_, ratio)| (yield ratio) > threshold }
      else
        ratios.first(num)
      end
    end

    private def controls : Array(Float64)
      @orf2val.values.map { |v| v[0] - v[1] }
    end

    private def targets : Array(Float64)
      @orf2val.values.map { |v| v[2] - v[3] }
    end

    private def mean(values : Array(Float64)) : Float64?
      values.sum / values.size unless values.empty?
    end

    private def variance(values : Array(Float64)) : Float64?
      avg = mean(values) || return
      values.sum { |x| (x - avg) ** 2 } / values.size
    end

    private def color(value : Float64) : String
      level = value.to_i
      level > 255 ? "ff" : "%02x" % level.clamp(0, 255)
    end
  end
end
