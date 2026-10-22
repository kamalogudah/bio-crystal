require "../../errors"

module Bio
  # Readers for Gene Ontology files. See `GO::OBO` for current ontologies,
  # `GO::Ontology` for the legacy DAG-Edit flat files, `GO::GeneAssociation`
  # for GAF annotations, and `GO::External2go` for mappings such as
  # `ec2go`.
  module GO
    # A Gene Ontology in the legacy DAG-Edit flat-file format
    # (`component.ontology`, `function.ontology`, `process.ontology`), which
    # GO replaced with OBO.
    #
    # Each term line is indented one space per level below its parent and
    # starts with its relation to that parent (`$` for the root, `%` is-a,
    # `<` part-of, `~` derives-from), then `name ; GO:id`, any secondary IDs
    # (`, GO:id`), synonyms, and cross-references. Further parents follow on
    # the same line as ` % name ; GO:id`. `!` lines are comments, and
    # `!tag: value` lines before the terms are headers.
    #
    # ```
    # go = Bio::GO::Ontology.new(File.read("component.ontology"))
    # go.goid2term("0005575") # => "cellular_component"
    # go.relations.first      # => Bio::GO::Ontology::Relation(@parent="0003673", @child="0005575", @type="<")
    # ```
    #
    # ## Differences from BioRuby
    #
    # BioRuby's `Ontology` is a `Bio::Pathway` graph; here it holds its
    # relations as `Relation` records, and graph algorithms are left to the
    # caller. Header values are stored as text (BioRuby evaluates them as
    # Ruby code). Further parents on a line become relations (BioRuby's
    # pattern never matches them). `!type:` headers are kept, as `"type"`.
    class Ontology
      # An edge from *parent* to *child* (GO IDs without `GO:`), with the
      # relation character of the child's line or of the further parent.
      record Relation, parent : String, child : String, type : String

      # Header lines, by tag with `-` as `_` (`"date"`, `"version"`, ...).
      # A repeated tag keeps its last value.
      getter header_lines : Hash(String, String)

      # Term names by GO ID (without `GO:`), secondary IDs included.
      getter id2term : Hash(String, String)

      # The primary ID of each secondary ID.
      getter id2id : Hash(String, String)

      # Every parent-child edge, in file order.
      getter relations : Array(Relation)

      # The GO IDs (without `GO:`) on *line*: the primary ID after the term
      # name and any `, GO:id` after it.
      def self.parse_goids(line : String) : Array(String)
        match = line.match(/\A *[$%<~]?[^;]*?; *GO:(\d{7})((?:, *GO:\d{7})*)/) || return [] of String
        [match[1]] + match[2].scan(/GO:(\d{7})/).map(&.[1])
      end

      # Parses the ontology in *text*. A term line indented more than one
      # level below the previous one raises `Bio::ParseError` (format
      # `GO ontology`) with its line number.
      def initialize(text : String)
        @header_lines = {} of String => String
        @id2term = {} of String => String
        @id2id = {} of String => String
        @relations = [] of Relation
        stack = [] of String
        text.each_line.with_index(1) do |line, number|
          line = line.rchop('\r')
          if match = line.match(/\A!(.+?):\s+(\S.*)\z/)
            @header_lines[match[1].gsub('-', '_')] = match[2]
            next
          end
          match = line.match(/\A( *)([$<%~])(.+?) ; GO:(\d{7})/) || next
          depth = match[1].size
          rel, term = match[2], match[3]
          goids = Ontology.parse_goids(line)
          goids = [match[4]] if goids.empty?
          if depth > stack.size
            raise ParseError.new("Term at depth #{depth} has no parent at depth #{depth - 1}",
              format: "GO ontology", line_number: number.to_i64, entry_id: "GO:#{goids.first}")
          end
          stack[depth..] = [goids.first]
          goids.each { |goid| @id2term[goid] = term }
          next if depth == 0
          goids.each do |goid|
            @id2id[goid] = goids.first
            @relations << Relation.new(stack[depth - 1], goid, rel)
          end
          # Further parents: " % name ; GO:id" after the term's own fields.
          line[match.end..].scan(/ ([<%~]) (.+?) ; GO:(\d{7})/) do |parent|
            @id2term[parent[3]] ||= parent[2]
            goids.each { |goid| @relations << Relation.new(parent[3], goid, parent[1]) }
          end
        end
      end

      # The name of *goid* (without `GO:`), looking secondary IDs up through
      # their primary ID.
      def goid2term(goid : String) : String?
        @id2term[goid]? || @id2id[goid]?.try { |primary| @id2term[primary]? }
      end
    end
  end
end
