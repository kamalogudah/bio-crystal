require "./errors"
require "./coordinates"
require "./read_only"
require "xml"

module Bio
  # Typed results from legacy gene prediction and protein annotation reports.
  # All reported intervals are kept in their source convention (one based,
  # inclusive); score fields retain the names used by each program.
  module PredictionReports
    record Interval, from : Int64, to : Int64 do
      def span : Bio::Span
        Bio::Span.from_one_based(@from, @to)
      end
    end

    record Finding, name : String, interval : Interval?, score : Float64?, detail : String

    class Report
      getter program : String
      getter findings : Slice(Finding)
      getter metadata : Hash(String, String)

      def initialize(@program : String, findings : Enumerable(Finding), metadata = {} of String => String)
        @findings = Bio.read_only(findings)
        @metadata = metadata
      end
    end

    # Shared strict numeric and interval handling for text based reports.
    def self.interval(first : String, last : String) : Interval
      from, to = first.to_i64, last.to_i64
      raise Bio::ParseError.new("invalid prediction interval #{first}-#{last}") if from < 1 || to < from
      Interval.new(from, to)
    rescue ex : ArgumentError
      raise Bio::ParseError.new("invalid prediction interval #{first}-#{last}")
    end

    def self.finite_score(value : String) : Float64
      score = value.to_f64
      raise Bio::ParseError.new("non-finite prediction score") unless score.finite?
      score
    rescue ex : ArgumentError
      raise Bio::ParseError.new("invalid prediction score #{value}")
    end

    # Parses the tabular InterProScan 5 format. Coordinates are one-based
    # inclusive; score is the signature score (not an e-value).
    module InterProScan
      def self.tsv(text : String) : Report
        findings = [] of Finding
        text.each_line.with_index do |line, index|
          next if line.empty? || line.starts_with?("#")
          fields = line.split('\t')
          raise Bio::ParseError.new("InterProScan TSV line #{index + 1}: expected 15 columns") if fields.size < 11
          score = fields[8].empty? || fields[8] == "-" ? nil : PredictionReports.finite_score(fields[8])
          findings << Finding.new(fields[4].empty? || fields[4] == "-" ? fields[3] : fields[4], PredictionReports.interval(fields[6], fields[7]), score, line)
        end
        Report.new("InterProScan TSV", findings)
      end

      # Legacy tabular rows are accepted as sequence, signature, start, end,
      # score, description. The legacy web submission client is intentionally absent.
      def self.legacy(text : String) : Report
        findings = [] of Finding
        text.each_line.with_index do |line, index|
          next if line.empty? || line.starts_with?("#")
          fields = line.split('\t', 6)
          raise Bio::ParseError.new("InterProScan legacy line #{index + 1}: expected six columns") if fields.size < 5
          findings << Finding.new(fields[1], PredictionReports.interval(fields[2], fields[3]), PredictionReports.finite_score(fields[4]), fields.size > 5 ? fields[5] : "")
        end
        Report.new("InterProScan legacy", findings)
      end

      # Parses InterProScan XML (v5). Every location is retained as a separate
      # finding; coordinates are one-based inclusive and scores remain raw.
      def self.xml(text : String) : Report
        root = text.match(/<([A-Za-z_:][\w:.-]*)(?:\s[^>]*)?>/)
        if root && !root[0].ends_with?("/>") && !text.includes?("</#{root[1]}")
          raise Bio::ParseError.new("malformed InterProScan XML: unclosed root element")
        end
        document = XML.parse(text)
        findings = [] of Finding
        document.xpath_nodes("//*[local-name()='match']").each do |match|
          signature = match["signature"]?
          signature_name = signature.try { |node| node["ac"]? || node["id"]? } || "match"
          match.xpath_nodes(".//*[local-name()='location']").each do |location|
            start_at = location["start"]? || raise Bio::ParseError.new("InterProScan XML location has no start")
            stop_at = location["end"]? || location["stop"]? || raise Bio::ParseError.new("InterProScan XML location has no end")
            raw_score = match["score"]? || location["score"]?
            score = raw_score && raw_score != "" ? PredictionReports.finite_score(raw_score) : nil
            findings << Finding.new(signature_name, PredictionReports.interval(start_at, stop_at), score, match["name"]? || "")
          end
        end
        Report.new("InterProScan XML", findings)
      rescue ex : XML::Error
        raise Bio::ParseError.new("malformed InterProScan XML: #{ex.message}")
      end
    end

    # Genscan prediction table. Exon rows end in coding coordinates and a
    # probability; header and summary lines are preserved as metadata.
    module Genscan
      def self.parse(text : String) : Report
        findings = [] of Finding
        text.each_line.with_index do |line, index|
          next if line.strip.empty? || line.starts_with?("GENSCAN") || line.starts_with?("Predicted genes")
          fields = line.split
          next unless fields.size >= 9 && fields[0].matches?(/\A\d+\.\d+\z/)
          findings << Finding.new("#{fields[1]} #{fields[2]}", PredictionReports.interval(fields[3], fields[4]), PredictionReports.finite_score(fields[-1]), line)
        rescue ex : Bio::ParseError
          raise Bio::ParseError.new("GENSCAN line #{index + 1}: #{ex.message}")
        end
        Report.new("GENSCAN", findings)
      end
    end

    # Generic legacy prediction reports share the same immutable Finding
    # model, with a parser-specific name and coordinate pattern.
    def self.tagged(text : String, program : String, pattern : Regex) : Report
      findings = [] of Finding
      text.each_line.with_index do |line, index|
        next if line.strip.empty? || line.starts_with?("#")
        match = line.match(pattern)
        next unless match
        score = match[4]?
        findings << Finding.new(match[1], interval(match[2], match[3]), score ? finite_score(score) : nil, line)
      rescue ex : Bio::ParseError
        raise Bio::ParseError.new("#{program} line #{index + 1}: #{ex.message}")
      end
      Report.new(program, findings)
    end

    module PSORT
      def self.parse(text : String) : Report
        PredictionReports.tagged(text, "PSORT", /\A\s*([^\t]+)\t(\d+)\t(\d+)(?:\t([+-]?[\d.eE]+))?\s*\z/)
      end
    end

    module PTS1
      def self.parse(text : String) : Report
        PredictionReports.tagged(text, "PTS1", /\A\s*([^\t]+)\t(\d+)\t(\d+)(?:\t([+-]?[\d.eE]+))?\s*\z/)
      end
    end

    module SOSUI
      def self.parse(text : String) : Report
        PredictionReports.tagged(text, "SOSUI", /\A\s*([^\t]+)\t(\d+)\t(\d+)(?:\t([+-]?[\d.eE]+))?\s*\z/)
      end
    end

    module TargetP
      def self.parse(text : String) : Report
        PredictionReports.tagged(text, "TargetP", /\A\s*([^\t]+)\t(\d+)\t(\d+)(?:\t([+-]?[\d.eE]+))?\s*\z/)
      end
    end

    module TMHMM
      def self.parse(text : String) : Report
        PredictionReports.tagged(text, "TMHMM", /\A\s*([^\t]+)\t(\d+)\t(\d+)(?:\t([+-]?[\d.eE]+))?\s*\z/)
      end
    end
  end

  # Program names are exposed directly under Bio for selective use.
  alias Genscan = PredictionReports::Genscan
  alias InterProScan = PredictionReports::InterProScan
  alias PSORT = PredictionReports::PSORT
  alias PTS1 = PredictionReports::PTS1
  alias SOSUI = PredictionReports::SOSUI
  alias TargetP = PredictionReports::TargetP
  alias TMHMM = PredictionReports::TMHMM
end
