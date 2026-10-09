require "../errors"
require "../io/report_text"
require "./control"
require "./runner"

module Bio::PAML
  # Runs PAML's yn00 (pairwise dN and dS) and parses its report.
  #
  # ```
  # report = Bio::PAML::Yn00.new.query(alignment) # a Bio::Alignment of codons
  # pair = report.yang_nielsen.first
  # {pair.name1, pair.name2, pair.omega, pair.dn, pair.ds} # => {"beta", "alpha", 0.507, 0.1616, 0.3187}
  # ```
  #
  # yn00 needs no tree. See `Codeml` for how the alignment is written and
  # `Runner` for how the program runs.
  class Yn00 < Runner
    # The defaults BioRuby uses.
    DEFAULTS = Control.new(verbose: 1, icode: 0, weighting: 0, commonf3x4: 0)

    def program : String
      "yn00"
    end

    def defaults : Control
      DEFAULTS
    end

    # Runs yn00 on *alignment* and parses its report.
    def query(alignment : Alignment | String) : Report
      Report.new(query_by_string(Runner.sequential_text(alignment)).output)
    end

    # A pairwise estimate from the Nei and Gojobori (1986) matrix:
    # dN/dS (`omega`), dN, and dS. yn00 prints `-1` where a distance cannot
    # be estimated; it is kept as is.
    record NeiGojobori, name1 : String, name2 : String, omega : Float64, dn : Float64, ds : Float64

    # A row of the Yang and Nielsen (2000) table. `seq1` and `seq2` are the
    # one-based sequence numbers yn00 prints (the first is the later
    # sequence), and `name1` and `name2` their names.
    record YangNielsen, seq1 : Int32, seq2 : Int32, name1 : String, name2 : String, s : Float64, n : Float64,
      t : Float64, kappa : Float64, omega : Float64, dn : Float64, dn_se : Float64, ds : Float64, ds_se : Float64

    # One method's estimate in a LWL85, LWL85m, or LPB93 block. `s`, `n`,
    # and `rho` are `nil` for methods that do not print them.
    record Estimate, ds : Float64, dn : Float64, omega : Float64, s : Float64? = nil, n : Float64? = nil,
      rho : Float64? = nil

    # The "(C)" block of one pair: the Li, Wu, and Luo (1985) estimate, its
    # modified form, and the Li (1993) and Pamilo and Bianchi (1993) one.
    record LiWuLuo, seq1 : Int32, seq2 : Int32, name1 : String, name2 : String, lwl85 : Estimate?,
      lwl85m : Estimate?, lpb93 : Estimate?

    # A yn00 report (`outfile`): the sequence names and the estimates of
    # each method for every pair of sequences.
    #
    # ```
    # report = Bio::PAML::Yn00::Report.new(File.read("yn00.txt"))
    # report.names                           # => ["alpha", "beta", ...]
    # report.nei_gojobori.size               # => 15 (pairs of 6 sequences)
    # report.yang_nielsen[0].omega           # => 0.507
    # report.li_wu_luo[0].lpb93.try(&.omega) # => 0.4811
    # ```
    #
    # Raises `Bio::ParseError` (format `PAML yn00`) for a report without the
    # Nei and Gojobori matrix or the Yang and Nielsen table, or with a
    # malformed row.
    class Report
      # The sequence names, in the order of the alignment.
      getter names = [] of String

      # Nei and Gojobori (1986) estimates, in the order of the matrix: each
      # sequence with every earlier one.
      getter nei_gojobori = [] of NeiGojobori

      # Yang and Nielsen (2000) estimates.
      getter yang_nielsen = [] of YangNielsen

      # LWL85, LWL85m, and LPB93 estimates.
      getter li_wu_luo = [] of LiWuLuo

      # Parses the report *input*, its text or an `IO` holding it.
      def initialize(input : String | IO)
        report = ReportText.read(input, "PAML yn00")
        matrix = report.find(0, &.starts_with?("Nei & Gojobori 1986")) || raise report.error("No Nei & Gojobori matrix", -1)
        report.index = matrix + 1
        while (line = report.peek) && !line.blank?
          report.gets
        end
        report.skip_blank
        while (line = report.peek) && !line.blank?
          report.gets
          read_matrix_row(report, line)
        end

        table = report.find(&.starts_with?("seq. seq.")) || raise report.error("No Yang & Nielsen table", -1)
        report.index = table + 1
        report.skip_blank
        while (line = report.peek) && !line.blank?
          report.gets
          read_yang_nielsen(report, line)
        end

        while index = report.find(&.matches?(/\A\d+ \(.*\) vs\. \d+ \(.*\)\z/))
          report.index = index + 1
          read_li_wu_luo(report, report.lines[index])
        end
      end

      # Reads the report file at *path*.
      def self.open(path : Path | String) : self
        File.open(path, "rb") { |file| new(file) }
      end

      private def name(report : ReportText, number : Int32) : String
        @names[number - 1]? || raise report.error("No sequence #{number}")
      end

      private def read_matrix_row(report : ReportText, line : String) : Nil
        match = line.match!(/\A(.*?)((?:\s+\S+\s+\(\s*\S+\s+\S+\))*)\s*\z/)
        name = match[1].strip
        values = match[2].scan(/(\S+)\s+\(\s*(\S+)\s+(\S+)\)/)
        raise report.error("Invalid Nei & Gojobori row") if name.empty? || values.size != @names.size
        values.each_with_index do |pair, index|
          @nei_gojobori << NeiGojobori.new(name, @names[index], report.float(pair[1], "dN/dS"),
            report.float(pair[2], "dN"), report.float(pair[3], "dS"))
        end
        @names << name
      end

      private def read_yang_nielsen(report : ReportText, line : String) : Nil
        match = line.match(/\A\s*(\d+)\s+(\d+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+\+-\s+(\S+)\s+(\S+)\s+\+-\s+(\S+)\s*\z/) ||
                raise report.error("Invalid Yang & Nielsen row")
        seq1, seq2 = match[1].to_i, match[2].to_i
        values = (3..11).map { |group| report.float(match[group], "value") }
        @yang_nielsen << YangNielsen.new(seq1, seq2, name(report, seq1), name(report, seq2), *Tuple(Float64, Float64, Float64, Float64, Float64, Float64, Float64, Float64, Float64).from(values))
      end

      private def read_li_wu_luo(report : ReportText, heading : String) : Nil
        numbers = heading.scan(/(\d+) \(/).map(&.[1].to_i)
        seq1, seq2 = numbers[0], numbers[1]
        lwl85 = lwl85m = lpb93 = nil
        while (line = report.peek) && !line.matches?(/\A\d+ \(.*\) vs\. /)
          report.gets
          case line
          when /\ALWL85:/  then lwl85 = estimate(report, line)
          when /\ALWL85m:/ then lwl85m = estimate(report, line)
          when /\ALPB93:/  then lpb93 = estimate(report, line)
          end
        end
        @li_wu_luo << LiWuLuo.new(seq1, seq2, name(report, seq1), name(report, seq2), lwl85, lwl85m, lpb93)
      end

      private def estimate(report : ReportText, line : String) : Estimate
        values = {} of String => Float64
        line.scan(/\b(dS|dN|w|S|N|rho)\s*=\s*(\S+?)\)?(?=\s|\z)/) do |match|
          values[match[1]] = report.float(match[2], match[1])
        end
        ds, dn, omega = values["dS"]?, values["dN"]?, values["w"]?
        raise report.error("Expected dS, dN, and w") unless ds && dn && omega
        Estimate.new(ds, dn, omega, values["S"]?, values["N"]?, values["rho"]?)
      end
    end
  end
end
