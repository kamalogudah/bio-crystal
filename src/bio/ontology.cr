require "./errors"
require "./db/go/obo"

module Bio
  # A generic ontology graph built from OBO 1.2/1.4 files (GO, SO, ChEBI, HPO,
  # and other OBO Foundry ontologies).
  #
  # ```
  # onto = Bio::Ontology::Graph.parse(File.read("go-basic.obo"))
  # onto["GO:0005739"].name                                  # => "mitochondrion"
  # onto.ancestors("GO:0005739").map(&.id)                   # all ancestors, nearest first
  # onto.ancestors("GO:0005739", via: ["is_a"]).map(&.id)    # is_a only
  # onto.descendants("GO:0005737", via: ["is_a", "part_of"]) # everything below
  # onto.find_by_synonym("mitochondria", scope: "EXACT")     # => terms
  # onto.cycles                                              # => [] for a well-formed ontology
  # ```
  #
  # It sits on `Bio::GO::OBO`, whose reader turns the file into stanzas; this
  # module turns the stanzas into `Term`s, `RelationType`s (from `[Typedef]`),
  # and `Triple`s, and answers graph questions about them. `Bio::GO::OBO` is
  # unchanged and still the way to stream a file one stanza at a time.
  #
  # ## What is a triple
  #
  # `Graph#triples` holds one `Triple` for each `is_a` line (predicate
  # `"is_a"`) and each `relationship` line, in file order, subject being the
  # term the line is in: `part_of GO:2` in `[Term] id: GO:1` is
  # `Triple("GO:1", "part_of", "GO:2")`. These are the only edges the
  # traversal methods follow. `intersection_of`, `union_of`, and
  # `disjoint_from` are kept on the `Term` but are not edges: a
  # `disjoint_from` is not a kind of ancestry. A triple whose object is not
  # defined in the file is kept and listed by `Graph#dangling`; traversal
  # skips it.
  #
  # ## Traversal rules
  #
  # * `ancestors`, `descendants`, `parents`, and `children` take `via:`, the
  #   relation IDs to follow (`nil`, the default, follows every relation).
  #   A relation implies its super-relations' sub-relations: following
  #   `regulates` also follows `positively_regulates` when the typedef of
  #   the latter says `is_a: regulates`. `subproperties: false` turns that
  #   off. `is_a` is built in and needs no typedef.
  # * Results are in breadth-first order from the start term, nearest first,
  #   ties in file order; each term appears once. The start term is excluded
  #   unless `include_self: true`. The traversal follows the chosen relations
  #   to any depth whether or not their typedef says `is_transitive`.
  # * Cycles do not loop: a term is visited once. In a cycle each member is
  #   an ancestor and a descendant of every other member, and of itself only
  #   when `include_self` is set. `Graph#cycles` lists the cycles (strongly
  #   connected components of more than one term, and self-loops).
  # * Obsolete terms (`is_obsolete: true`) are in `Graph#terms` and can be
  #   looked up, but are not reached by traversal and their own edges are not
  #   followed, unless `include_obsolete: true`. `Graph#replacement` follows
  #   `replaced_by`.
  # * An ID is resolved through `alt_id`, so `onto["GO:old"]` returns the term
  #   that lists it. An unknown ID gives `nil` from `[]?` and raises `KeyError`
  #   from `[]` and from the traversal methods.
  #
  # ## Not done
  #
  # `inverse_of`, `transitive_over`, `holds_over_chain`, `domain`, and `range`
  # are read and exposed on `RelationType` but not used to infer edges.
  # `[Instance]` stanzas, `property_value`, and `treat-xrefs-as-*` header
  # lines are ignored. The reader's handling of escapes and modifiers is that
  # of `Bio::GO::OBO`.
  module Ontology
    # The built-in relation of subclassing.
    IS_A = "is_a"

    # One edge: *subject* has *predicate* to *object*.
    record Triple, subject : String, predicate : String, object : String

    # A synonym, as in `Bio::GO::OBO::Synonym`.
    alias Synonym = Bio::GO::OBO::Synonym

    # One `[Term]`.
    class Term
      getter id : String
      getter name : String?
      # The term's `namespace`, or the header's `default-namespace`.
      getter namespace : String?
      getter definition : String?
      getter comment : String?
      getter synonyms : Array(Synonym)
      getter xrefs : Array(String)
      getter alt_ids : Array(String)
      getter subsets : Array(String)
      getter is_a : Array(String)
      getter relationships : Array({String, String})
      getter intersection_of : Array({String?, String})
      getter union_of : Array(String)
      getter disjoint_from : Array(String)
      getter replaced_by : Array(String)
      getter consider : Array(String)
      # The line of the `[Term]` line.
      getter line_number : Int64?

      getter? obsolete : Bool

      def initialize(stanza : Bio::GO::OBO::Stanza, @id : String, default_namespace : String?)
        @name = stanza.name
        @namespace = stanza.namespace || default_namespace
        @definition = stanza.definition
        @comment = stanza.comment
        @synonyms = stanza.synonyms
        @xrefs = stanza.xrefs
        @alt_ids = stanza.alt_ids
        @subsets = stanza.subsets
        @is_a = stanza.is_a
        @relationships = stanza.relationships
        @intersection_of = stanza.intersection_of
        @union_of = stanza.values("union_of").map { |text| text.split.first? || text }
        @disjoint_from = stanza.values("disjoint_from").map { |text| text.split.first? || text }
        @replaced_by = stanza.replaced_by
        @consider = stanza.consider
        @obsolete = stanza.obsolete?
        @line_number = stanza.line_number
      end

      def to_s(io : IO) : Nil
        io << @id
      end

      def inspect(io : IO) : Nil
        io << "#<Bio::Ontology::Term " << @id
        io << ' ' << @name.inspect if @name
        io << " obsolete" if @obsolete
        io << '>'
      end
    end

    # One `[Typedef]`: a relation between terms, with its logical properties.
    class RelationType
      getter id : String
      getter name : String?
      getter namespace : String?
      getter definition : String?
      # `is_a` lines: the relations this one is a kind of.
      getter is_a : Array(String)
      getter inverse_of : Array(String)
      getter transitive_over : Array(String)
      getter domain : Array(String)
      getter range : Array(String)
      getter alt_ids : Array(String)
      getter line_number : Int64?

      getter? transitive : Bool
      getter? symmetric : Bool
      getter? reflexive : Bool
      getter? cyclic : Bool
      getter? anti_symmetric : Bool
      getter? obsolete : Bool

      def initialize(stanza : Bio::GO::OBO::Stanza, @id : String, default_namespace : String?)
        @name = stanza.name
        @namespace = stanza.namespace || default_namespace
        @definition = stanza.definition
        @is_a = stanza.is_a
        @inverse_of = stanza.values("inverse_of")
        @transitive_over = stanza.values("transitive_over")
        @domain = stanza.values("domain")
        @range = stanza.values("range")
        @alt_ids = stanza.alt_ids
        @transitive = flag(stanza, "is_transitive")
        @symmetric = flag(stanza, "is_symmetric")
        @reflexive = flag(stanza, "is_reflexive")
        @cyclic = flag(stanza, "is_cyclic")
        @anti_symmetric = flag(stanza, "is_anti_symmetric")
        @obsolete = stanza.obsolete?
        @line_number = stanza.line_number
      end

      private def flag(stanza : Bio::GO::OBO::Stanza, tag : String) : Bool
        stanza.value(tag) == "true"
      end

      def inspect(io : IO) : Nil
        io << "#<Bio::Ontology::RelationType " << @id << '>'
      end
    end

    # :nodoc:
    #
    # Strongly connected components by Tarjan's algorithm, run with an
    # explicit stack because ontologies can be deep.
    class StronglyConnected
      def initialize(@nodes : Array(String), @successors : String -> Array(String))
        @index = {} of String => Int32
        @low = {} of String => Int32
        @on_stack = Set(String).new
        @stack = [] of String
        @components = [] of Array(String)
      end

      def components : Array(Array(String))
        @nodes.each { |node| visit(node) unless @index.has_key?(node) }
        @components
      end

      private def open(node : String, work : Array({String, Array(String), Int32})) : Nil
        @index[node] = @low[node] = @index.size
        @stack << node
        @on_stack << node
        work << {node, @successors.call(node), 0}
      end

      private def visit(root : String) : Nil
        work = [] of {String, Array(String), Int32}
        open(root, work)
        until work.empty?
          node, targets, at = work.last
          if at < targets.size
            work[-1] = {node, targets, at + 1}
            target = targets[at]
            if !@index.has_key?(target)
              open(target, work)
            elsif @on_stack.includes?(target)
              @low[node] = {@low[node], @index[target]}.min
            end
          else
            work.pop
            close(node)
            if parent = work.last?
              @low[parent[0]] = {@low[parent[0]], @low[node]}.min
            end
          end
        end
      end

      private def close(node : String) : Nil
        return unless @low[node] == @index[node]
        component = [] of String
        loop do
          member = @stack.pop
          @on_stack.delete(member)
          component << member
          break if member == node
        end
        @components << component
      end
    end

    # The ontology: terms, relation types, and the graph of triples.
    class Graph
      # The lines before the first stanza.
      getter header : Bio::GO::OBO::Header
      # Every `[Term]`, obsolete ones included, in file order.
      getter terms : Array(Term)
      # Every `[Typedef]`, in file order.
      getter relation_types : Array(RelationType)
      # `is_a` and `relationship` edges, in file order (see `Ontology`).
      getter triples : Array(Triple)
      # Problems skipped in lenient mode, each with its line.
      getter warnings : Array(String)

      @by_id : Hash(String, Term)
      @relations : Hash(String, RelationType)
      # Edges from a term to what it points at, and the reverse, by resolved ID.
      @up : Hash(String, Array({String, String}))
      @down : Hash(String, Array({String, String}))
      @expanded = {} of {Array(String), Bool} => Set(String)

      # Reads *input* as OBO and builds the graph. In strict mode (the
      # default) a `[Term]` or `[Typedef]` without an `id`, or an ID defined
      # twice, raises `Bio::ParseError`; with `strict: false` the stanza is
      # skipped (a duplicate keeps the first) and noted in `#warnings`.
      def self.parse(input : String | IO, *, strict : Bool = true) : Graph
        new(Bio::GO::OBO.parse(input), strict: strict)
      end

      def self.from_obo(document : Bio::GO::OBO::Document, *, strict : Bool = true) : Graph
        new(document, strict: strict)
      end

      def initialize(document : Bio::GO::OBO::Document, *, strict : Bool = true)
        @header = document.header
        @terms = [] of Term
        @relation_types = [] of RelationType
        @warnings = [] of String
        @by_id = {} of String => Term
        @relations = {} of String => RelationType
        namespace = @header.default_namespace

        document.stanzas.each do |stanza|
          next unless stanza.term? || stanza.typedef?
          id = stanza.id
          if id.nil? || id.empty?
            problem(strict, "[#{stanza.type}] without an id", stanza.line_number, nil)
            next
          end
          if stanza.term?
            if @by_id.has_key?(id)
              problem(strict, "Term #{id} defined twice", stanza.line_number, id)
              next
            end
            term = Term.new(stanza, id, namespace)
            @terms << term
            @by_id[id] = term
          else
            if @relations.has_key?(id)
              problem(strict, "Typedef #{id} defined twice", stanza.line_number, id)
              next
            end
            relation = RelationType.new(stanza, id, namespace)
            @relation_types << relation
            @relations[id] = relation
          end
        end

        # Alternate IDs resolve to their term unless they collide with a real ID.
        @terms.each do |term|
          term.alt_ids.each { |alt| @by_id[alt] ||= term }
        end

        @triples = [] of Triple
        @terms.each do |term|
          term.is_a.each { |parent| @triples << Triple.new(term.id, IS_A, parent) }
          term.relationships.each { |(relation, target)| @triples << Triple.new(term.id, relation, target) }
        end

        @up = {} of String => Array({String, String})
        @down = {} of String => Array({String, String})
        @triples.each do |triple|
          subject = triple.subject
          object = @by_id[triple.object]?.try(&.id)
          next unless object
          (@up[subject] ||= [] of {String, String}) << {triple.predicate, object}
          (@down[object] ||= [] of {String, String}) << {triple.predicate, subject}
        end
      end

      private def problem(strict : Bool, message : String, line : Int64?, id : String?) : Nil
        if strict
          raise ParseError.new(message, format: Bio::GO::OBO::FORMAT_NAME, line_number: line, entry_id: id)
        end
        @warnings << (line ? "#{message} (line #{line})" : message)
      end

      # The term with *id* or with *id* among its `alt_id`s, or `nil`.
      def []?(id : String) : Term?
        @by_id[id]?
      end

      # Like `#[]?` but raises `KeyError`.
      def [](id : String) : Term
        @by_id[id]? || raise KeyError.new("No term #{id.inspect}")
      end

      def includes?(id : String) : Bool
        @by_id.has_key?(id)
      end

      # The relation type with *id*, or `nil`. `is_a` has none unless the
      # file defines it.
      def relation_type?(id : String) : RelationType?
        @relations[id]?
      end

      # Terms that are not obsolete.
      def active_terms : Array(Term)
        @terms.reject(&.obsolete?)
      end

      # The term that replaces an obsolete *id*, following `replaced_by`
      # (first listed, then onward) with a limit against loops; the term
      # itself if it is not obsolete; `nil` if it has no defined replacement.
      def replacement(id : String) : Term?
        term = self[id]
        seen = Set(String).new
        while term.obsolete?
          return unless seen.add?(term.id)
          next_id = term.replaced_by.find { |candidate| @by_id.has_key?(candidate) }
          return unless next_id
          term = @by_id[next_id]
        end
        term
      end

      # Triples whose object is not a defined term.
      def dangling : Array(Triple)
        @triples.reject { |triple| @by_id.has_key?(triple.object) }
      end

      # Triples with this subject, or with this subject and predicate.
      def triples_of(id : String, predicate : String? = nil) : Array(Triple)
        key = self[id].id
        @triples.select { |triple| triple.subject == key && (predicate.nil? || triple.predicate == predicate) }
      end

      # Direct parents: the objects of *id*'s triples via *via*.
      def parents(id : String, *, via : Enumerable(String)? = nil, subproperties : Bool = true,
                  include_obsolete : Bool = false) : Array(Term)
        neighbors(id, @up, via, subproperties, include_obsolete)
      end

      # Direct children: the subjects of triples pointing at *id* via *via*.
      def children(id : String, *, via : Enumerable(String)? = nil, subproperties : Bool = true,
                   include_obsolete : Bool = false) : Array(Term)
        neighbors(id, @down, via, subproperties, include_obsolete)
      end

      # Every term reachable from *id* by following *via* upward, nearest
      # first. `max_depth` limits the number of steps.
      def ancestors(id : String, *, via : Enumerable(String)? = nil, include_self : Bool = false,
                    subproperties : Bool = true, include_obsolete : Bool = false,
                    max_depth : Int32? = nil) : Array(Term)
        walk(id, @up, via, include_self, subproperties, include_obsolete, max_depth).map { |(term, _)| term }
      end

      # Every term from which *id* is reachable by *via*, nearest first.
      def descendants(id : String, *, via : Enumerable(String)? = nil, include_self : Bool = false,
                      subproperties : Bool = true, include_obsolete : Bool = false,
                      max_depth : Int32? = nil) : Array(Term)
        walk(id, @down, via, include_self, subproperties, include_obsolete, max_depth).map { |(term, _)| term }
      end

      # Whether *ancestor* is reachable upward from *id*. A term is its own
      # ancestor only through a cycle.
      def ancestor?(ancestor : String, of id : String, *, via : Enumerable(String)? = nil,
                    subproperties : Bool = true) : Bool
        target = self[ancestor].id
        start = self[id].id
        found = ancestors(id, via: via, subproperties: subproperties).any? { |term| term.id == target }
        return found unless target == start
        # The term itself: an ancestor only if a parent leads back to it.
        parents(id, via: via, subproperties: subproperties).any? do |parent|
          ancestors(parent.id, via: via, include_self: true, subproperties: subproperties).any? { |term| term.id == target }
        end
      end

      # The fewest steps upward from *from* to *to* via *via*, `0` if they
      # are the same term, or `nil` if *to* is not an ancestor.
      def distance(from : String, to : String, *, via : Enumerable(String)? = nil,
                   subproperties : Bool = true) : Int32?
        target = self[to].id
        return 0 if self[from].id == target
        walk(from, @up, via, false, subproperties, false, nil).each do |(term, depth)|
          return depth if term.id == target
        end
        nil
      end

      # Terms that are ancestors of both *a* and *b* (each counting itself).
      def common_ancestors(a : String, b : String, *, via : Enumerable(String)? = nil,
                           subproperties : Bool = true) : Array(Term)
        mine = ancestors(a, via: via, include_self: true, subproperties: subproperties)
        theirs = ancestors(b, via: via, include_self: true, subproperties: subproperties).map(&.id).to_set
        mine.select { |term| theirs.includes?(term.id) }
      end

      # Active terms with no parent via *via*.
      def roots(*, via : Enumerable(String)? = nil, subproperties : Bool = true) : Array(Term)
        active_terms.select { |term| parents(term.id, via: via, subproperties: subproperties).empty? }
      end

      # Active terms with no child via *via*.
      def leaves(*, via : Enumerable(String)? = nil, subproperties : Bool = true) : Array(Term)
        active_terms.select { |term| children(term.id, via: via, subproperties: subproperties).empty? }
      end

      # The cycles of the graph via *via*: each strongly connected component
      # of more than one active term, or one term that points at itself, as
      # its terms in file order. Components are ordered by their first term.
      def cycles(*, via : Enumerable(String)? = nil, subproperties : Bool = true) : Array(Array(Term))
        allowed = relation_set(via, subproperties)
        successors = ->(node : String) do
          (@up[node]? || [] of {String, String}).compact_map do |(predicate, target)|
            target if (allowed.nil? || allowed.includes?(predicate)) && !@by_id[target].obsolete?
          end
        end
        order = {} of String => Int32
        @terms.each_with_index { |term, position| order[term.id] = position }
        components = StronglyConnected.new(active_terms.map(&.id), successors).components
        components.select! { |members| members.size > 1 || successors.call(members.first).includes?(members.first) }
        components.each(&.sort_by! { |member| order[member] })
        components.sort_by! { |members| order[members.first] }
        components.map { |members| members.map { |member| @by_id[member] } }
      end

      # Terms with *name* (an exact, case-insensitive match on `name`).
      def find_by_name(name : String) : Array(Term)
        wanted = name.downcase
        @terms.select { |term| term.name.try(&.downcase) == wanted }
      end

      # Terms with a synonym whose text equals *text*, ignoring case,
      # optionally limited to a *scope* (`EXACT`, `BROAD`, `NARROW`,
      # `RELATED`).
      def find_by_synonym(text : String, *, scope : String? = nil) : Array(Term)
        wanted = text.downcase
        @terms.select do |term|
          term.synonyms.any? { |syn| syn.text.downcase == wanted && (scope.nil? || syn.scope == scope.upcase) }
        end
      end

      # The relation IDs *via* stands for, with their sub-relations, or `nil`
      # for every relation.
      private def relation_set(via : Enumerable(String)?, subproperties : Bool) : Set(String)?
        return unless via
        key = {via.to_a, subproperties}
        @expanded.fetch(key) do
          set = via.to_set
          if subproperties
            changed = true
            while changed
              changed = false
              @relations.each_value do |relation|
                next if set.includes?(relation.id)
                if relation.is_a.any? { |parent| set.includes?(parent) }
                  set << relation.id
                  changed = true
                end
              end
            end
          end
          @expanded[key] = set
        end
      end

      # The distinct terms one edge from *term* through *allowed* relations.
      private def follow(term : Term, edges : Hash(String, Array({String, String})),
                         allowed : Set(String)?, include_obsolete : Bool) : Array(Term)
        result = [] of Term
        seen = Set(String).new
        (edges[term.id]? || [] of {String, String}).each do |(predicate, other)|
          next unless allowed.nil? || allowed.includes?(predicate)
          neighbor = @by_id[other]
          next if neighbor.obsolete? && !include_obsolete
          result << neighbor if seen.add?(neighbor.id)
        end
        result
      end

      private def neighbors(id : String, edges : Hash(String, Array({String, String})),
                            via : Enumerable(String)?, subproperties : Bool, include_obsolete : Bool) : Array(Term)
        start = self[id]
        return [] of Term if start.obsolete? && !include_obsolete
        follow(start, edges, relation_set(via, subproperties), include_obsolete)
      end

      private def walk(id : String, edges : Hash(String, Array({String, String})), via : Enumerable(String)?,
                       include_self : Bool, subproperties : Bool, include_obsolete : Bool,
                       max_depth : Int32?) : Array({Term, Int32})
        start = self[id]
        allowed = relation_set(via, subproperties)
        result = [] of {Term, Int32}
        result << {start, 0} if include_self
        return result if start.obsolete? && !include_obsolete
        seen = Set{start.id}
        queue = [{start, 0}]
        head = 0
        while head < queue.size
          term, depth = queue[head]
          head += 1
          next if max_depth && depth >= max_depth
          follow(term, edges, allowed, include_obsolete).each do |neighbor|
            next unless seen.add?(neighbor.id)
            queue << {neighbor, depth + 1}
            result << {neighbor, depth + 1}
          end
        end
        result
      end
    end
  end
end
