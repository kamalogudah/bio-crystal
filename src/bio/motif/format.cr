require "../errors"
require "../io/report_text"
require "./pfm"

module Bio::Motif
  # Helpers shared by the motif readers and writers.
  # :nodoc:
  module FormatSupport
    # A count from text: finite and not negative, else a `ParseError` at the current line.
    def self.count(report : ReportText, word : String, what : String = "count") : Float64
      value = report.float(word, what)
      raise report.error("Invalid #{what} #{word.inspect}: counts must be finite and not negative") unless value.finite? && value >= 0
      value
    end

    # Rows of letters in file order, put into ACGT order when they are a
    # permutation of ACGT; any other alphabet keeps the order of the file.
    def self.canonical(letters : Array(Char), counts : Array(Array(Float64))) : {String, Array(Array(Float64))}
      upper = letters.map(&.upcase)
      if upper.sort == ['A', 'C', 'G', 'T']
        order = "ACGT".chars.map { |letter| upper.index!(letter) }
        {"ACGT", counts.map { |column| order.map { |index| column[index] } }}
      else
        {upper.join, counts}
      end
    end

    # A number as the writers print it: no `.0` for whole numbers.
    def self.number(value : Float64) : String
      value == value.trunc && value.abs < 1e15 ? value.to_i64.to_s : value.to_s
    end

    # Builds a PFM, turning an `ArgumentError` into a `ParseError` at the line given.
    def self.build(report : ReportText, index : Int32, format : String, & : -> PFM) : PFM
      yield
    rescue ex : ArgumentError
      raise report.error(ex.message || "Invalid motif", index)
    end
  end
end
