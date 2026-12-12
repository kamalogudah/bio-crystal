require "xml"
require "../../errors"

module Bio::ExPASy
  # Parser for ExPASy ScanProsite XML responses (`PSScan.cgi?output=xml`).
  #
  # This file links `libxml2` via Crystal's `XML` module and is opt-in:
  # `require "bio-crystal/bio/db/expasy/scan_prosite"` (or required
  # automatically by `bio-crystal/bio/db/expasy/rest`).
  module ScanProsite
    FORMAT_NAME = "ScanProsite XML"

    # A single PROSITE motif match returned by ScanProsite.
    struct Match
      getter sequence_ac : String
      getter sequence_id : String?
      getter sequence_db : String?
      getter start : Int32
      getter stop : Int32
      getter signature_ac : String
      getter signature_id : String?
      getter score : Float64?
      getter level : Int32?
      getter level_tag : String?
      getter sequence_fragment : String?

      def initialize(@sequence_ac : String, @start : Int32, @stop : Int32, @signature_ac : String,
                     @sequence_id : String? = nil, @sequence_db : String? = nil,
                     @signature_id : String? = nil, @score : Float64? = nil,
                     @level : Int32? = nil, @level_tag : String? = nil,
                     @sequence_fragment : String? = nil)
      end
    end

    # Parsed `<matchset>` result from a ScanProsite XML response.
    struct Result
      getter n_match : Int32
      getter n_seq : Int32
      getter matches : Array(Match)

      def initialize(@n_match : Int32, @n_seq : Int32, @matches : Array(Match))
      end

      def empty? : Bool
        @matches.empty?
      end
    end

    # Parses a ScanProsite XML document into a typed `Result`.
    # Raises `Bio::ParseError` on malformed XML or missing required fields.
    def self.parse_xml(body : String) : Result
      trimmed = body.lstrip
      raise ParseError.new("Empty ScanProsite XML response", format: FORMAT_NAME) if trimmed.empty?

      doc = begin
        XML.parse(trimmed, XML::ParserOptions::NONET | XML::ParserOptions::NOERROR | XML::ParserOptions::NOWARNING)
      rescue ex : XML::Error
        raise ParseError.new("Malformed ScanProsite XML: #{ex.message}", format: FORMAT_NAME)
      end

      root = doc.root || raise ParseError.new("Empty ScanProsite XML document", format: FORMAT_NAME)
      matchset = if local_name(root) == "matchset"
                   root
                 elsif local_name(root) == "scanprosite_response"
                   find_child(root, "matchset") || raise ParseError.new("Missing <matchset> in ScanProsite response", format: FORMAT_NAME)
                 else
                   raise ParseError.new("Unexpected root element <#{root.name}> in ScanProsite XML", format: FORMAT_NAME)
                 end

      n_match = parse_attr_int(matchset, "n_match")
      n_seq = parse_attr_int(matchset, "n_seq")

      matches = [] of Match
      matchset.children.each do |node|
        next unless node.element? && local_name(node) == "match"
        seq_ac = required_text(node, "sequence_ac")
        sig_ac = required_text(node, "signature_ac")
        start_pos = required_int(node, "start", seq_ac)
        stop_pos = required_int(node, "stop", seq_ac)
        score = optional_text(node, "score").try do |s|
          s.to_f64? || raise ParseError.new("Invalid score #{s.inspect} in ScanProsite match", format: FORMAT_NAME, entry_id: seq_ac)
        end
        level = optional_text(node, "level").try do |s|
          s.to_i32? || raise ParseError.new("Invalid level #{s.inspect} in ScanProsite match", format: FORMAT_NAME, entry_id: seq_ac)
        end
        matches << Match.new(
          sequence_ac: seq_ac,
          start: start_pos,
          stop: stop_pos,
          signature_ac: sig_ac,
          sequence_id: optional_text(node, "sequence_id"),
          sequence_db: optional_text(node, "sequence_db"),
          signature_id: optional_text(node, "signature_id"),
          score: score,
          level: level,
          level_tag: optional_text(node, "level_tag"),
          sequence_fragment: optional_text(node, "sequence")
        )
      end

      Result.new(n_match || matches.size, n_seq || 0, matches)
    end

    private def self.local_name(node : XML::Node) : String
      name = node.name
      if idx = name.index(':')
        name[idx + 1..]
      else
        name
      end
    end

    private def self.find_child(parent : XML::Node, target : String) : XML::Node?
      parent.children.find { |child| child.element? && local_name(child) == target }
    end

    private def self.optional_text(parent : XML::Node, target : String) : String?
      find_child(parent, target).try(&.content.strip).presence
    end

    private def self.required_text(parent : XML::Node, target : String) : String
      optional_text(parent, target) || raise ParseError.new("Missing <#{target}> in ScanProsite <match>", format: FORMAT_NAME)
    end

    private def self.required_int(parent : XML::Node, target : String, entry_id : String) : Int32
      text = required_text(parent, target)
      text.to_i32? || raise ParseError.new("Expected integer in <#{target}>, found #{text.inspect}", format: FORMAT_NAME, entry_id: entry_id)
    end

    private def self.parse_attr_int(node : XML::Node, attr : String) : Int32?
      val = node[attr]? || return nil
      val.to_i32? || raise ParseError.new("Expected integer in #{attr}=#{val.inspect}", format: FORMAT_NAME)
    end
  end
end
