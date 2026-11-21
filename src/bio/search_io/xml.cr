require "xml"
require "../io/report_text"
require "../search_io"
require "../blast/xml"
require "./model"
require "./adapters"

module Bio::SearchIO
  # The XML layouts: BLAST XML (`-outfmt 5`), BLAST XML2 (`-outfmt 14` and
  # `16`), and InterProScan 5 XML. This file is not part of
  # `require "bio-crystal"`, as `bio-crystal/bio/blast/xml` is not; requiring
  # it lets `SearchIO.parse` read them:
  #
  # ```
  # require "bio-crystal"
  # require "bio-crystal/bio/search_io/xml"
  #
  # Bio::SearchIO.parse(File.read("hits.xml")).each { |result| puts result.id }
  # ```
  #
  # The readers parse one query (or protein) at a time from libxml2's
  # streaming reader, never load external DTDs or entities, and raise
  # `Bio::ParseError` for malformed XML, a root element of another layout,
  # and an `<Hsp>` without its score, E-value, or coordinates.
  module XMLFormats
    private OPTIONS = ::XML::ParserOptions::NONET | ::XML::ParserOptions::NOWARNING

    # :nodoc:
    def self.child?(node : ::XML::Node, name : String) : ::XML::Node?
      node.children.find { |child| child.element? && child.name == name }
    end

    # :nodoc:
    def self.children(node : ::XML::Node, name : String) : Array(::XML::Node)
      node.children.select { |child| child.element? && child.name == name }
    end

    # :nodoc:
    def self.text(node : ::XML::Node, name : String) : String?
      child?(node, name).try(&.content.strip)
    end

    # Yields the expanded element *name* of each match in *io*; the node is
    # only valid inside the block. Returns the root element's *attribute*.
    # :nodoc:
    def self.each_element(io : IO, name : String, format : Format, root_attribute : String? = nil,
                          & : ::XML::Node, String? ->) : Nil
      reader = ::XML::Reader.new(io, OPTIONS)
      root_value : String? = nil
      begin
        more = reader.read
        while more
          element = reader.node_type.element?
          root_value = reader[root_attribute]? if element && root_attribute && reader.depth == 0
          if element && reader.name == name
            yield reader.expand, root_value
            more = reader.next_sibling
          else
            more = reader.read
          end
        end
      rescue ex : ::XML::Error
        raise ParseError.new(ex.message || "Malformed XML", format: format.error_name)
      end
    end

    # BLAST XML (`<BlastOutput>`), through `Bio::Blast::XMLReader`.
    def self.parse_blast_xml(io : IO, & : QueryResult ->) : Nil
      Bio::Blast.reader(io, format: Bio::Blast::Format::XML).each do |report|
        BlastAdapter.adapt(report).each { |result| yield result }
      end
    end

    # BLAST XML2: one `QueryResult` per `<Search>`.
    def self.parse_blast_xml2(io : IO, & : QueryResult ->) : Nil
      each_element(io, "BlastOutput2", Format::BlastXML2) do |output, _|
        BlastXML2.results(output) { |result| yield result }
      end
    end

    # InterProScan 5 XML: one `QueryResult` per `<protein>`.
    def self.parse_interproscan(io : IO, & : QueryResult ->) : Nil
      each_element(io, "protein", Format::InterProScanXML, "interproscan-version") do |protein, version|
        yield InterProScan.result(protein, version)
      end
    end
  end

  # :nodoc:
  module BlastXML2
    private FORMAT = Format::BlastXML2.error_name

    def self.results(output : ::XML::Node, & : QueryResult ->) : Nil
      report = XMLFormats.child?(output, "report").try { |node| XMLFormats.child?(node, "Report") } ||
               raise ParseError.new("BlastOutput2 without a Report", format: FORMAT)
      program = XMLFormats.text(report, "program")
      version = XMLFormats.text(report, "version")
      reference = XMLFormats.text(report, "reference")
      db = XMLFormats.child?(report, "search-target").try { |node| XMLFormats.child?(node, "Target") }
        .try { |node| XMLFormats.text(node, "db") }
      parameters = parameters(XMLFormats.child?(report, "params").try { |node| XMLFormats.child?(node, "Parameters") })
      results = XMLFormats.child?(report, "results").try { |node| XMLFormats.child?(node, "Results") } ||
                raise ParseError.new("Report without Results", format: FORMAT)
      searches = [] of {Int32, ::XML::Node}
      if search = XMLFormats.child?(results, "search")
        XMLFormats.children(search, "Search").each { |node| searches << {1, node} }
      end
      if iterations = XMLFormats.child?(results, "iterations")
        XMLFormats.children(iterations, "Iteration").each_with_index(1) do |iteration, index|
          number = XMLFormats.text(iteration, "iter-num").try(&.to_i?) || index
          XMLFormats.child?(iteration, "search").try do |holder|
            XMLFormats.children(holder, "Search").each { |node| searches << {number, node} }
          end
        end
      end
      searches.each do |(number, search)|
        yield result(search, number, program, version, reference, db, parameters)
      end
    end

    private def self.result(search : ::XML::Node, number : Int32, program : String?, version : String?,
                            reference : String?, db : String?, parameters : Attributes) : QueryResult
      hits = XMLFormats.child?(search, "hits").try { |node| XMLFormats.children(node, "Hit") } || [] of ::XML::Node
      id = XMLFormats.text(search, "query-id")
      QueryResult.new(format: Format::BlastXML2, hits: hits.map { |hit| hit(hit, id) }, id: id,
        description: XMLFormats.text(search, "query-title"), seq_len: XMLFormats.text(search, "query-len").try(&.to_i64?),
        program: program, version: version, db: db, parameters: parameters,
        statistics: statistics(XMLFormats.child?(search, "stat").try { |node| XMLFormats.child?(node, "Statistics") }),
        attributes: SearchIO.attrs({"reference", reference}), iteration: number,
        message: XMLFormats.text(search, "message"))
    end

    private def self.parameters(node : ::XML::Node?) : Attributes
      attributes = Attributes.new
      return attributes unless node
      {"matrix" => "matrix", "expect" => "expect", "include" => "inclusion", "sc-match" => "sc_match",
       "sc-mismatch" => "sc_mismatch", "gap-open" => "gap_open", "gap-extend" => "gap_extend",
       "filter" => "filter", "pattern" => "pattern", "entrez-query" => "entrez_query"}.each do |element, key|
        text = XMLFormats.text(node, element) || next
        attributes[key] = number(text) || text
      end
      attributes
    end

    private def self.statistics(node : ::XML::Node?) : Attributes
      attributes = Attributes.new
      return attributes unless node
      {"db-num" => "db_num", "db-len" => "db_len", "hsp-len" => "hsp_len", "eff-space" => "eff_space",
       "kappa" => "kappa", "lambda" => "lambda", "entropy" => "entropy"}.each do |element, key|
        text = XMLFormats.text(node, element) || next
        attributes[key] = number(text) || text
      end
      attributes
    end

    private def self.number(text : String) : (Int64 | Float64)?
      text.to_i64? || text.to_f64?
    end

    private def self.hit(hit : ::XML::Node, query : String?) : Hit
      descriptions = XMLFormats.child?(hit, "description").try { |node| XMLFormats.children(node, "HitDescr") } ||
                     [] of ::XML::Node
      first = descriptions.first?
      num = XMLFormats.text(hit, "num").try(&.to_i?)
      hsps = XMLFormats.child?(hit, "hsps").try { |node| XMLFormats.children(node, "Hsp") } || [] of ::XML::Node
      Hit.new(id: first.try { |node| XMLFormats.text(node, "id") } || "", description: first.try { |node| XMLFormats.text(node, "title") },
        accession: first.try { |node| XMLFormats.text(node, "accession") },
        seq_len: XMLFormats.text(hit, "len").try(&.to_i64?),
        hsps: hsps.map { |hsp| hsp(hsp, query) },
        attributes: SearchIO.attrs({"num", num}, {"taxid", first.try { |node| XMLFormats.text(node, "taxid") }},
          {"sciname", first.try { |node| XMLFormats.text(node, "sciname") }},
          {"descriptions", descriptions.size > 1 ? descriptions.size : nil}))
    end

    private def self.hsp(hsp : ::XML::Node, query : String?) : HSP
      value = ->(name : String) { XMLFormats.text(hsp, name) }
      required = ->(name : String) do
        value.call(name) || raise ParseError.new("Hsp without #{name}", format: FORMAT, entry_id: query)
      end
      integer = ->(name : String) do
        text = required.call(name)
        text.to_i64? || raise ParseError.new("Invalid #{name} #{text.inspect}", format: FORMAT, entry_id: query)
      end
      float = ->(name : String) do
        text = required.call(name)
        ReportText.float?(text) || raise ParseError.new("Invalid #{name} #{text.inspect}", format: FORMAT, entry_id: query)
      end
      optional_int = ->(name : String) { value.call(name).try(&.to_i?) }
      q_from, q_to = integer.call("query-from"), integer.call("query-to")
      h_from, h_to = integer.call("hit-from"), integer.call("hit-to")
      q_frame, h_frame = optional_int.call("query-frame"), optional_int.call("hit-frame")
      q_reverse = value.call("query-strand") == "Minus" || q_from > q_to || (q_frame || 0) < 0
      h_reverse = value.call("hit-strand") == "Minus" || h_from > h_to || (h_frame || 0) < 0
      begin
        q_span = Span.from_one_based(Math.min(q_from, q_to), Math.max(q_from, q_to),
          strand: q_reverse ? Strand::Reverse : Strand::Forward)
        h_span = Span.from_one_based(Math.min(h_from, h_to), Math.max(h_from, h_to),
          strand: h_reverse ? Strand::Reverse : Strand::Forward)
      rescue ex : ArgumentError
        raise ParseError.new("Invalid Hsp coordinates: #{ex.message}", format: FORMAT, entry_id: query)
      end
      identity, positive, gaps, columns = optional_int.call("identity"), optional_int.call("positive"), optional_int.call("gaps"), optional_int.call("align-len")
      fragment = Fragment.new(query_span: q_span, hit_span: h_span, query_frame: q_frame, hit_frame: h_frame,
        query_seq: value.call("qseq"), hit_seq: value.call("hseq"), midline: value.call("midline"),
        identity_count: identity, positive_count: positive, gap_count: gaps, align_len: columns)
      HSP.new(fragments: [fragment], num: optional_int.call("num") || 1, score: float.call("score"),
        bitscore: float.call("bit-score"), evalue: float.call("evalue"), identity_count: identity,
        positive_count: positive, gap_count: gaps, align_len: columns)
    end
  end

  # :nodoc:
  module InterProScan
    private FORMAT  = Format::InterProScanXML.error_name
    private HANDLED = {"start", "end", "score", "evalue", "hmm-start", "hmm-end"}

    def self.result(protein : ::XML::Node, version : String?) : QueryResult
      xrefs = XMLFormats.children(protein, "xref")
      xref = xrefs.first?
      id = xref.try(&.[]?("id"))
      name = xref.try(&.[]?("name"))
      description = name.try { |text| id && text.starts_with?(id) ? text[id.size..].strip.presence : text.presence }
      sequence = XMLFormats.text(protein, "sequence").try(&.gsub(/\s+/, ""))
      matches = XMLFormats.child?(protein, "matches").try(&.children.select(&.element?)) || [] of ::XML::Node
      QueryResult.new(format: Format::InterProScanXML, hits: matches.map { |match| hit(match, id) }, id: id,
        description: description, seq_len: sequence.try(&.size.to_i64), program: "InterProScan", version: version,
        attributes: SearchIO.attrs({"md5", XMLFormats.child?(protein, "sequence").try(&.[]?("md5"))},
          {"xrefs", xrefs.size > 1 ? xrefs.size : nil}))
    end

    private def self.hit(match : ::XML::Node, query : String?) : Hit
      signature = XMLFormats.child?(match, "signature")
      entry = signature.try { |node| XMLFormats.child?(node, "entry") }
      release = signature.try { |node| XMLFormats.child?(node, "signature-library-release") }
      model = XMLFormats.text(match, "model-ac")
      id = signature.try(&.[]?("ac")) || model || match["id"]? || raise ParseError.new("#{match.name} without a signature", format: FORMAT, entry_id: query)
      locations = XMLFormats.child?(match, "locations").try(&.children.select(&.element?)) || [] of ::XML::Node
      score = match["score"]?.try { |text| ReportText.float?(text) }
      evalue = match["evalue"]?.try { |text| ReportText.float?(text) }
      Hit.new(id: id, description: signature.try { |node| node["desc"]? || node["name"]? }, accession: signature.try(&.[]?("ac")),
        hsps: locations.map_with_index(1) { |location, index| hsp(location, index, match, score, evalue, query) },
        bitscore: score, evalue: evalue,
        attributes: SearchIO.attrs({"match_type", match.name}, {"signature_name", signature.try(&.[]?("name"))},
          {"library", release.try(&.[]?("library"))}, {"library_version", release.try(&.[]?("version"))},
          {"model_ac", model}, {"entry_ac", entry.try(&.[]?("ac"))}, {"entry_name", entry.try(&.[]?("name"))},
          {"entry_desc", entry.try(&.[]?("desc"))}, {"entry_type", entry.try(&.[]?("type"))}))
    end

    private def self.hsp(location : ::XML::Node, num : Int32, match : ::XML::Node, match_score : Float64?,
                         match_evalue : Float64?, query : String?) : HSP
      integer = ->(node : ::XML::Node, name : String) do
        text = node[name]? || raise ParseError.new("#{node.name} without #{name}", format: FORMAT, entry_id: query)
        text.to_i64? || raise ParseError.new("Invalid #{name} #{text.inspect}", format: FORMAT, entry_id: query)
      end
      fragments_xml = XMLFormats.child?(location, "location-fragments").try { |node| XMLFormats.children(node, "location-fragment") } ||
                      [] of ::XML::Node
      ranges = fragments_xml.empty? ? [{integer.call(location, "start"), integer.call(location, "end"), nil.as(String?)}] : fragments_xml.map { |node| {integer.call(node, "start"), integer.call(node, "end"), node["dc-status"]?} }
      hit_span = nil.as(Span?)
      if ranges.size == 1 && (from = location["hmm-start"]?.try(&.to_i64?)) && (to = location["hmm-end"]?.try(&.to_i64?))
        hit_span = Span.from_one_based(from, to) rescue nil
      end
      fragments = ranges.map do |(from, to, status)|
        span = begin
          Span.from_one_based(from, to)
        rescue ex : ArgumentError
          raise ParseError.new("Invalid location #{from}..#{to}: #{ex.message}", format: FORMAT, entry_id: query)
        end
        Fragment.new(query_span: span, hit_span: hit_span, attributes: SearchIO.attrs({"dc_status", status}))
      end
      attributes = Attributes.new
      location.attributes.each do |attribute|
        next if HANDLED.includes?(attribute.name)
        attributes[attribute.name.tr("-", "_")] = attribute.content
      end
      score = location["score"]?.try { |text| ReportText.float?(text) } || match_score
      HSP.new(fragments: fragments, num: num, score: score, bitscore: match.name.starts_with?("hmmer") ? score : nil,
        evalue: location["evalue"]?.try { |text| ReportText.float?(text) } || match_evalue, attributes: attributes)
    end
  end
end

Bio::SearchIO.register_xml(Bio::SearchIO::Format::BlastXML) do |io, block|
  Bio::SearchIO::XMLFormats.parse_blast_xml(io) { |result| block.call(result) }
end

Bio::SearchIO.register_xml(Bio::SearchIO::Format::BlastXML2) do |io, block|
  Bio::SearchIO::XMLFormats.parse_blast_xml2(io) { |result| block.call(result) }
end

Bio::SearchIO.register_xml(Bio::SearchIO::Format::InterProScanXML) do |io, block|
  Bio::SearchIO::XMLFormats.parse_interproscan(io) { |result| block.call(result) }
end
