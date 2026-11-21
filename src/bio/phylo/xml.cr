require "xml"
require "../errors"
require "../tree"

module Bio::Phylo
  # Shared helpers for the XML tree formats.
  # :nodoc:
  module XMLSupport
    def self.parse(text : String, format : String) : ::XML::Node
      doc = begin
        ::XML.parse(text, ::XML::ParserOptions::NONET | ::XML::ParserOptions::NOBLANKS)
      rescue ex : ::XML::Error
        raise Bio::ParseError.new("Malformed XML: #{ex.message}", format: format)
      end
      doc.root || raise Bio::ParseError.new("No root element", format: format)
    end

    # The element name without any namespace prefix.
    def self.local(node : ::XML::Node) : String
      node.name.split(':').last
    end

    def self.elements(node : ::XML::Node) : Array(::XML::Node)
      node.children.select(&.element?)
    end

    def self.child(node : ::XML::Node, name : String) : ::XML::Node?
      node.children.find { |c| c.element? && local(c) == name }
    end

    # An attribute by local name (`rdf:ID` is found as `ID`).
    def self.attr(node : ::XML::Node, name : String) : String?
      node.attributes.each { |a| return a.content if a.name.split(':').last == name }
      nil
    end

    def self.number(text : String, what : String, format : String, node : ::XML::Node) : Float64
      value = text.strip.to_f? || raise Bio::ParseError.new("#{what} #{text.strip.inspect} is not a number", format: format)
      raise Bio::ParseError.new("#{what} #{text.strip.inspect} is not finite", format: format) unless value.finite?
      value
    end

    def self.escape(text : String) : String
      text.each_char do |c|
        o = c.ord
        if o < 0x20 && o != 9 && o != 10 && o != 13
          raise ArgumentError.new("#{text.inspect} holds a control character that XML cannot carry")
        end
      end
      text.gsub('&', "&amp;").gsub('<', "&lt;").gsub('>', "&gt;").gsub('"', "&quot;")
    end

    # Builds a tree from reader output, turning a structural error into a
    # `ParseError`.
    def self.build(root : Bio::Tree::Node, edges : Array(Bio::Tree::Edge), root_distance : Float64?, rooted : Bool?,
                   format : String) : Bio::Tree
      Bio::Tree.new(root, edges, root_distance: root_distance, rooted: rooted)
    rescue ex : ArgumentError
      raise Bio::ParseError.new("Invalid tree: #{ex.message}", format: format)
    end

    def self.number_text(value : Float64) : String
      value.to_s
    end
  end

  # Reads and writes PhyloXML (Han and Zmasek 2009), the `phylogeny` /
  # `clade` subset a `Bio::Tree` can hold.
  #
  # **Reading.** Each `phylogeny` is one tree, in order. Names of elements are
  # matched without their namespace prefix. A `phylogeny`'s `rooted="true"`
  # or `"false"` is `Tree#rooted`; absent is `nil`. The one `clade` child of a
  # `phylogeny` is the root, and nested `clade`s are children in document order.
  # For each clade:
  #
  # * `name` is the node name (an empty element is `""`).
  # * The branch length is the `branch_length` child element or the
  #   `branch_length` attribute (different values raise `ParseError`); on the
  #   root clade it is `Tree#root_distance`.
  # * `support` is the first `confidence` with `type="bootstrap"`, else the
  #   first `confidence`; its `type` is kept as the NHX tag
  #   `confidence_type` unless it is `bootstrap`. Other `confidence` elements are dropped.
  # * `taxonomy/scientific_name` is the NHX tag `S`.
  # * Everything else (`color`, `width`, `events`, `sequence`, `property`,
  #   annotations, the `phylogeny`'s own `name`, `description`, and
  #   `confidence`) is ignored.
  #
  # A non-numeric or non-finite length or confidence, a `phylogeny` without
  # exactly one `clade`, malformed XML, or a root element other than
  # `phyloxml` raises `Bio::ParseError`. External entities and network
  # access are off, and libxml2's limit of 256 nested elements applies, so a
  # deeper tree raises `Bio::ParseError` (writing has no such limit).
  #
  # **Writing.** `name`, `branch_length`, `confidence type="bootstrap"` (or the
  # `confidence_type` tag), then `taxonomy/scientific_name` for an `S` tag,
  # in the order the schema requires, with two-space indentation. Other NHX
  # tags and comments are not written. A text that XML cannot carry (a control
  # character) raises `ArgumentError`. Numbers are written with `Float64#to_s`.
  module PhyloXML
    FORMAT = "PhyloXML"

    def self.read(text : String) : Array(Bio::Tree)
      root = XMLSupport.parse(text, FORMAT)
      raise Bio::ParseError.new("Expected a phyloxml root element, found #{root.name.inspect}", format: FORMAT) unless XMLSupport.local(root) == "phyloxml"
      XMLSupport.elements(root).select { |e| XMLSupport.local(e) == "phylogeny" }.map { |p| read_phylogeny(p) }
    end

    def self.read_file(path : Path | String) : Array(Bio::Tree)
      read(File.read(path))
    end

    private def self.read_phylogeny(node : ::XML::Node) : Bio::Tree
      clades = XMLSupport.elements(node).select { |e| XMLSupport.local(e) == "clade" }
      unless clades.size == 1
        raise Bio::ParseError.new("A phylogeny needs exactly one clade, found #{clades.size}", format: FORMAT)
      end
      rooted = case XMLSupport.attr(node, "rooted")
               when "true", "1"  then true
               when "false", "0" then false
               else                   nil
               end
      edges = [] of Bio::Tree::Edge
      top, top_length = make_node(clades[0])
      stack = [{clades[0], top}]
      while item = stack.pop?
        xml, parent = item
        kids = XMLSupport.elements(xml).select { |e| XMLSupport.local(e) == "clade" }
        built = kids.map { |kid| make_node(kid).tap { |(n, l)| edges << Bio::Tree::Edge.new(parent, n, l) } }
        kids.each_with_index.to_a.reverse_each { |(kid, i)| stack << {kid, built[i][0]} }
      end
      XMLSupport.build(top, edges, top_length, rooted, FORMAT)
    end

    private def self.make_node(clade : ::XML::Node) : {Bio::Tree::Node, Float64?}
      name = XMLSupport.child(clade, "name").try(&.content.strip)
      length_text = XMLSupport.child(clade, "branch_length").try(&.content)
      attribute = XMLSupport.attr(clade, "branch_length")
      length = length_text.try { |t| XMLSupport.number(t, "branch_length", FORMAT, clade) }
      from_attribute = attribute.try { |t| XMLSupport.number(t, "branch_length", FORMAT, clade) }
      if length && from_attribute && length != from_attribute
        raise Bio::ParseError.new("branch_length is given twice with different values", format: FORMAT)
      end
      length ||= from_attribute
      confidences = XMLSupport.elements(clade).select { |e| XMLSupport.local(e) == "confidence" }
      chosen = confidences.find { |c| XMLSupport.attr(c, "type") == "bootstrap" } || confidences.first?
      support = chosen.try { |c| XMLSupport.number(c.content, "confidence", FORMAT, c) }
      tags = [] of {String, String}
      if chosen && (type = XMLSupport.attr(chosen, "type")) && type != "bootstrap"
        tags << {"confidence_type", type}
      end
      if (taxonomy = XMLSupport.child(clade, "taxonomy")) && (scientific = XMLSupport.child(taxonomy, "scientific_name"))
        tags << {"S", scientific.content.strip}
      end
      {Bio::Tree::Node.new(name, support: support, nhx: tags), length}
    end

    def self.write(tree : Bio::Tree) : String
      write([tree])
    end

    def self.write(trees : Enumerable(Bio::Tree)) : String
      String.build do |io|
        io << %(<?xml version="1.0" encoding="UTF-8"?>\n)
        io << %(<phyloxml xmlns="http://www.phyloxml.org" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" )
        io << %(xsi:schemaLocation="http://www.phyloxml.org http://www.phyloxml.org/1.10/phyloxml.xsd">\n)
        trees.each do |tree|
          io << "  <phylogeny"
          tree.rooted.try { |r| io << %( rooted=") << r << '"' }
          io << ">\n"
          write_clade(io, tree, tree.root, tree.root_distance, 2)
          io << "  </phylogeny>\n"
        end
        io << "</phyloxml>\n"
      end
    end

    private def self.write_clade(io : IO, tree : Bio::Tree, root : Bio::Tree::Node, root_length : Float64?, depth : Int32) : Nil
      # Iterative preorder with explicit close markers, so depth is unlimited.
      stack = [{root, root_length, depth, false}]
      while item = stack.pop?
        node, length, level, closing = item
        pad = "  " * (level + 1)
        if closing
          io << "  " * level << "</clade>\n"
          next
        end
        io << "  " * level << "<clade>\n"
        node.name.try { |n| io << pad << "<name>" << XMLSupport.escape(n) << "</name>\n" }
        length.try { |l| io << pad << "<branch_length>" << XMLSupport.number_text(l) << "</branch_length>\n" }
        node.support.try do |s|
          type = node.nhx("confidence_type") || "bootstrap"
          io << pad << %(<confidence type=") << XMLSupport.escape(type) << %(">) << XMLSupport.number_text(s) << "</confidence>\n"
        end
        node.nhx("S").try do |species|
          io << pad << "<taxonomy><scientific_name>" << XMLSupport.escape(species) << "</scientific_name></taxonomy>\n"
        end
        stack << {node, nil.as(Float64?), level, true}
        tree.child_edges(node).reverse_each { |edge| stack << {edge.child, edge.distance, level + 1, false} }
      end
    end
  end

  # Reads and writes NeXML (Vos et al. 2012) trees.
  #
  # **Reading.** Each `tree` of each `trees` block is a tree, in order. A
  # leaf's name is the `label` of its `otu` in the `otus` block the `trees`
  # element refers to (the `otu` id if it has no label); a node with no `otu`
  # takes its own `label`; with both, the `otu` label wins. The root is the
  # node with `root="true"`, else the one node no edge leads to (`#rooted` is
  # `true` for the first, `nil` for the second). Edges go from `source` to
  # `target` and children are in edge order; `length` is the branch length.
  # Support is a `meta` element with `property="cdao:has_Support_Value"` (the
  # `content` attribute or text) on the node, or on the edge leading to it.
  # `rootedge` and every other `meta` are ignored. Networks (`xsi:type` ending
  # in `Network`, or a `network` element), a `source` or `target` that names
  # no node, a node with two parents, more than one root candidate, or a
  # non-numeric `length` raise `Bio::ParseError`.
  #
  # **Writing.** One `otus` block holds an `otu` per leaf (labelled with its
  # name); the `trees` block holds the trees as `nex:FloatTree`. The root
  # carries `root="true"` only if `#rooted` is `true`, so an unrooted tree is
  # read back with `rooted` `nil`. Internal names are `label`s; support is
  # written as the `meta` above. `#root_distance`, NHX tags, and comments
  # are not written.
  module NeXML
    FORMAT = "NeXML"
    NS     = "http://www.nexml.org/2009"

    def self.read(text : String) : Array(Bio::Tree)
      root = XMLSupport.parse(text, FORMAT)
      raise Bio::ParseError.new("Expected a nexml root element, found #{root.name.inspect}", format: FORMAT) unless XMLSupport.local(root) == "nexml"
      labels = Hash(String, Hash(String, String?)).new
      XMLSupport.elements(root).each do |block|
        next unless XMLSupport.local(block) == "otus"
        table = Hash(String, String?).new
        XMLSupport.elements(block).each do |otu|
          next unless XMLSupport.local(otu) == "otu"
          id = XMLSupport.attr(otu, "id") || raise Bio::ParseError.new("An otu has no id", format: FORMAT)
          table[id] = XMLSupport.attr(otu, "label")
        end
        labels[XMLSupport.attr(block, "id") || ""] = table
      end
      trees = [] of Bio::Tree
      XMLSupport.elements(root).each do |block|
        next unless XMLSupport.local(block) == "trees"
        table = labels[XMLSupport.attr(block, "otus") || ""]? || Hash(String, String?).new
        XMLSupport.elements(block).each do |tree|
          case XMLSupport.local(tree)
          when "tree"
            if (type = XMLSupport.attr(tree, "type")) && type.ends_with?("Network")
              raise Bio::ParseError.new("Networks are not supported", format: FORMAT)
            end
            trees << read_tree(tree, table)
          when "network"
            raise Bio::ParseError.new("Networks are not supported", format: FORMAT)
          end
        end
      end
      trees
    end

    def self.read_file(path : Path | String) : Array(Bio::Tree)
      read(File.read(path))
    end

    private def self.support_of(node : ::XML::Node) : Float64?
      XMLSupport.elements(node).each do |meta|
        next unless XMLSupport.local(meta) == "meta" && XMLSupport.attr(meta, "property") == "cdao:has_Support_Value"
        text = XMLSupport.attr(meta, "content") || meta.content
        return XMLSupport.number(text, "support", FORMAT, meta)
      end
      nil
    end

    private def self.read_tree(tree : ::XML::Node, otus : Hash(String, String?)) : Bio::Tree
      nodes = Hash(String, Bio::Tree::Node).new
      root_ids = [] of String
      order = [] of String
      supports = Hash(String, Float64?).new
      names = Hash(String, String?).new
      XMLSupport.elements(tree).each do |el|
        next unless XMLSupport.local(el) == "node"
        id = XMLSupport.attr(el, "id") || raise Bio::ParseError.new("A node has no id", format: FORMAT)
        raise Bio::ParseError.new("Node id #{id.inspect} is repeated", format: FORMAT) if names.has_key?(id)
        order << id
        root_ids << id if XMLSupport.attr(el, "root") == "true"
        otu = XMLSupport.attr(el, "otu")
        names[id] = otu ? (otus[otu]? || otu) || otu : XMLSupport.attr(el, "label")
        supports[id] = support_of(el)
      end
      raise Bio::ParseError.new("A tree has no nodes", format: FORMAT) if order.empty?
      links = [] of {String, String, Float64?}
      has_parent = Set(String).new
      XMLSupport.elements(tree).each do |el|
        next unless XMLSupport.local(el) == "edge"
        source = XMLSupport.attr(el, "source")
        target = XMLSupport.attr(el, "target")
        unless source && target && names.has_key?(source) && names.has_key?(target)
          raise Bio::ParseError.new("An edge names a node that does not exist", format: FORMAT)
        end
        unless has_parent.add?(target)
          raise Bio::ParseError.new("Node #{target.inspect} has more than one parent", format: FORMAT)
        end
        length = XMLSupport.attr(el, "length").try { |t| XMLSupport.number(t, "length", FORMAT, el) }
        if edge_support = support_of(el)
          supports[target] = edge_support
        end
        links << {source, target, length}
      end
      candidates = root_ids.empty? ? order.reject { |id| has_parent.includes?(id) } : root_ids
      unless candidates.size == 1
        raise Bio::ParseError.new("Expected one root, found #{candidates.size}", format: FORMAT)
      end
      order.each { |id| nodes[id] = Bio::Tree::Node.new(names[id], support: supports[id]) }
      edges = links.map { |(s, t, l)| Bio::Tree::Edge.new(nodes[s], nodes[t], l) }
      XMLSupport.build(nodes[candidates[0]], edges, nil, root_ids.empty? ? nil : true, FORMAT)
    end

    def self.write(tree : Bio::Tree) : String
      write([tree])
    end

    def self.write(trees : Enumerable(Bio::Tree)) : String
      list = trees.to_a
      String.build do |io|
        io << %(<?xml version="1.0" encoding="UTF-8"?>\n)
        io << %(<nex:nexml version="0.9" xmlns="#{NS}" xmlns:nex="#{NS}" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" )
        io << %(xmlns:xsd="http://www.w3.org/2001/XMLSchema#" xmlns:cdao="http://www.evolutionaryontology.org/cdao/1.0/cdao.owl#">\n)
        io << %(  <otus id="otus1">\n)
        ids = [] of Hash(Bio::Tree::Node, String)
        count = 0
        list.each do |tree|
          table = Hash(Bio::Tree::Node, String).new
          tree.leaves.each do |leaf|
            count += 1
            table[leaf] = "otu#{count}"
            io << %(    <otu id="otu#{count}")
            leaf.name.try { |n| io << %( label=") << XMLSupport.escape(n) << '"' }
            io << "/>\n"
          end
          ids << table
        end
        io << "  </otus>\n"
        io << %(  <trees id="trees1" otus="otus1">\n)
        list.each_with_index do |tree, t|
          io << %(    <tree id="tree#{t + 1}" xsi:type="nex:FloatTree">\n)
          numbers = Hash(Bio::Tree::Node, String).new
          tree.each_with_index { |node, i| numbers[node] = "t#{t + 1}n#{i + 1}" }
          tree.each do |node|
            io << %(      <node id=") << numbers[node] << '"'
            io << %( root="true") if node.same?(tree.root) && tree.rooted == true
            if otu = ids[t][node]?
              io << %( otu=") << otu << '"'
            elsif name = node.name
              io << %( label=") << XMLSupport.escape(name) << '"'
            end
            if support = node.support
              io << %(>\n        <meta xsi:type="nex:LiteralMeta" property="cdao:has_Support_Value" datatype="xsd:double" content=")
              io << XMLSupport.number_text(support) << %("/>\n      </node>\n)
            else
              io << "/>\n"
            end
          end
          tree.edges.each_with_index do |edge, e|
            io << %(      <edge id="t#{t + 1}e#{e + 1}" source=") << numbers[edge.parent] << %(" target=") << numbers[edge.child] << '"'
            edge.distance.try { |d| io << %( length=") << XMLSupport.number_text(d) << '"' }
            io << "/>\n"
          end
          io << "    </tree>\n"
        end
        io << "  </trees>\n</nex:nexml>\n"
      end
    end
  end

  # Reads and writes a profile of CDAO (the Comparative Data Analysis
  # Ontology, Prosdocimi et al. 2009) as RDF/XML.
  #
  # The profile is the one `write` produces; `read` takes that shape (and
  # nothing like arbitrary RDF/XML, where one graph has many serializations).
  # **The property and class names were written from memory of the ontology and
  # have not been checked against `cdao.owl`, and no other tool's CDAO file
  # has been read**, so this is a round-trip format, not yet an exchange one.
  #
  # * A tree is a `cdao:RootedTree` (`#rooted` `true`), `cdao:UnrootedTree`
  #   (`false`), or `cdao:Tree` (`nil`) with `rdf:ID` and a `cdao:has_Root`
  #   whose `rdf:resource` is `#` and the root node's id.
  # * A node is a `cdao:Node` with an `rdf:ID`, `cdao:belongs_to_Tree`, an
  #   optional `rdfs:label` (its name), and an optional `cdao:has_Support_Value`.
  # * A branch is a `cdao:DirectedEdge` with `cdao:has_Parent_Node`,
  #   `cdao:has_Child_Node`, `cdao:belongs_to_Tree`, and optionally
  #   `cdao:has_Annotation` holding a `cdao:EdgeLength` with a `cdao:has_Value`.
  #   Children are in the order of the edges.
  #
  # Ids are read from `rdf:ID` or `rdf:about` (a leading `#` is dropped). The root
  # is `has_Root`, else the one parentless node of the tree. A tree for a node
  # or edge is its `belongs_to_Tree`, or the only tree when there is one. An
  # edge naming an unknown node, a node with two parents, a non-numeric value,
  # or no root raises `Bio::ParseError`. `#root_distance`, NHX tags, and
  # comments are not written.
  module CDAO
    FORMAT = "CDAO"
    NS     = "http://www.evolutionaryontology.org/cdao/1.0/cdao.owl#"

    def self.read(text : String) : Array(Bio::Tree)
      root = XMLSupport.parse(text, FORMAT)
      raise Bio::ParseError.new("Expected an rdf:RDF root element, found #{root.name.inspect}", format: FORMAT) unless XMLSupport.local(root) == "RDF"
      tree_els = XMLSupport.elements(root).select { |e| {"Tree", "RootedTree", "UnrootedTree"}.includes?(XMLSupport.local(e)) }
      tree_ids = tree_els.map { |e| id_of(e) }
      names = Hash(String, Hash(String, String?)).new { |h, k| h[k] = Hash(String, String?).new }
      supports = Hash(String, Hash(String, Float64?)).new { |h, k| h[k] = Hash(String, Float64?).new }
      order = Hash(String, Array(String)).new { |h, k| h[k] = [] of String }
      links = Hash(String, Array({String, String, Float64?})).new { |h, k| h[k] = [] of {String, String, Float64?} }
      belongs = ->(el : ::XML::Node) do
        ref = XMLSupport.child(el, "belongs_to_Tree").try { |c| strip(XMLSupport.attr(c, "resource") || "") }
        ref = tree_ids.first? if ref.nil? && tree_ids.size == 1
        ref || raise Bio::ParseError.new("#{el.name} does not say which tree it belongs to", format: FORMAT)
      end
      XMLSupport.elements(root).each do |el|
        case XMLSupport.local(el)
        when "Node"
          t = belongs.call(el)
          id = id_of(el)
          order[t] << id
          names[t][id] = XMLSupport.child(el, "label").try(&.content)
          supports[t][id] = XMLSupport.child(el, "has_Support_Value").try { |c| XMLSupport.number(c.content, "support", FORMAT, c) }
        when "DirectedEdge"
          t = belongs.call(el)
          parent = XMLSupport.child(el, "has_Parent_Node").try { |c| strip(XMLSupport.attr(c, "resource") || "") }
          child = XMLSupport.child(el, "has_Child_Node").try { |c| strip(XMLSupport.attr(c, "resource") || "") }
          unless parent && child
            raise Bio::ParseError.new("An edge needs a parent and a child node", format: FORMAT)
          end
          value = XMLSupport.child(el, "has_Annotation").try { |a| XMLSupport.child(a, "EdgeLength") }
            .try { |l| XMLSupport.child(l, "has_Value") }
          length = value.try { |v| XMLSupport.number(v.content, "edge length", FORMAT, v) }
          links[t] << {parent, child, length}
        end
      end
      tree_els.map do |el|
        id = id_of(el)
        rooted = case XMLSupport.local(el)
                 when "RootedTree"   then true
                 when "UnrootedTree" then false
                 else                     nil
                 end
        ids = order[id]
        raise Bio::ParseError.new("Tree #{id.inspect} has no nodes", format: FORMAT) if ids.empty?
        nodes = Hash(String, Bio::Tree::Node).new
        ids.each { |n| nodes[n] = Bio::Tree::Node.new(names[id][n], support: supports[id][n]) }
        has_parent = Set(String).new
        edges = links[id].map do |(p, c, l)|
          unless nodes.has_key?(p) && nodes.has_key?(c)
            raise Bio::ParseError.new("An edge names a node not in tree #{id.inspect}", format: FORMAT)
          end
          unless has_parent.add?(c)
            raise Bio::ParseError.new("Node #{c.inspect} has more than one parent", format: FORMAT)
          end
          Bio::Tree::Edge.new(nodes[p], nodes[c], l)
        end
        root_id = XMLSupport.child(el, "has_Root").try { |c| strip(XMLSupport.attr(c, "resource") || "") }
        root_id ||= begin
          candidates = ids.reject { |n| has_parent.includes?(n) }
          raise Bio::ParseError.new("Expected one root, found #{candidates.size}", format: FORMAT) unless candidates.size == 1
          candidates[0]
        end
        root_node = nodes[root_id]? || raise Bio::ParseError.new("The root #{root_id.inspect} is not a node of the tree", format: FORMAT)
        XMLSupport.build(root_node, edges, nil, rooted, FORMAT)
      end
    end

    def self.read_file(path : Path | String) : Array(Bio::Tree)
      read(File.read(path))
    end

    private def self.id_of(el : ::XML::Node) : String
      raw = XMLSupport.attr(el, "ID") || XMLSupport.attr(el, "about") || raise Bio::ParseError.new("#{el.name} has no rdf:ID", format: FORMAT)
      strip(raw)
    end

    private def self.strip(ref : String) : String
      ref.starts_with?('#') ? ref[1..] : ref
    end

    def self.write(tree : Bio::Tree) : String
      write([tree])
    end

    def self.write(trees : Enumerable(Bio::Tree)) : String
      double = "http://www.w3.org/2001/XMLSchema#double"
      String.build do |io|
        io << %(<?xml version="1.0" encoding="UTF-8"?>\n)
        io << %(<rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" xmlns:rdfs="http://www.w3.org/2000/01/rdf-schema#" xmlns:cdao="#{NS}">\n)
        trees.each_with_index do |tree, t|
          tid = "tree#{t + 1}"
          ids = Hash(Bio::Tree::Node, String).new
          tree.each_with_index { |node, i| ids[node] = "t#{t + 1}n#{i + 1}" }
          kind = case tree.rooted
                 when true  then "RootedTree"
                 when false then "UnrootedTree"
                 else            "Tree"
                 end
          io << %(  <cdao:#{kind} rdf:ID="#{tid}">\n    <cdao:has_Root rdf:resource="##{ids[tree.root]}"/>\n  </cdao:#{kind}>\n)
          tree.each do |node|
            io << %(  <cdao:Node rdf:ID="#{ids[node]}">\n    <cdao:belongs_to_Tree rdf:resource="##{tid}"/>\n)
            node.name.try { |n| io << "    <rdfs:label>" << XMLSupport.escape(n) << "</rdfs:label>\n" }
            node.support.try { |s| io << %(    <cdao:has_Support_Value rdf:datatype="#{double}">) << XMLSupport.number_text(s) << "</cdao:has_Support_Value>\n" }
            io << "  </cdao:Node>\n"
          end
          tree.edges.each_with_index do |edge, e|
            io << %(  <cdao:DirectedEdge rdf:ID="t#{t + 1}e#{e + 1}">\n    <cdao:belongs_to_Tree rdf:resource="##{tid}"/>\n)
            io << %(    <cdao:has_Parent_Node rdf:resource="##{ids[edge.parent]}"/>\n    <cdao:has_Child_Node rdf:resource="##{ids[edge.child]}"/>\n)
            edge.distance.try do |d|
              io << %(    <cdao:has_Annotation>\n      <cdao:EdgeLength>\n        <cdao:has_Value rdf:datatype="#{double}">) << XMLSupport.number_text(d)
              io << "</cdao:has_Value>\n      </cdao:EdgeLength>\n    </cdao:has_Annotation>\n"
            end
            io << "  </cdao:DirectedEdge>\n"
          end
        end
        io << "</rdf:RDF>\n"
      end
    end
  end
end
