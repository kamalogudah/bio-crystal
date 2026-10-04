require "./read_only"

module Bio
  # A rooted phylogenetic tree: nodes joined by directed edges from parent to
  # child, each edge with an optional branch length.
  #
  # ```
  # human = Bio::Tree::Node.new("human")
  # chimp = Bio::Tree::Node.new("chimp")
  # mouse = Bio::Tree::Node.new("mouse")
  # apes = Bio::Tree::Node.new("apes", support: 98.0)
  # root = Bio::Tree::Node.new
  # tree = Bio::Tree.new(root, [
  #   Bio::Tree::Edge.new(root, apes, 0.25),
  #   Bio::Tree::Edge.new(apes, human, 0.5),
  #   Bio::Tree::Edge.new(apes, chimp, 0.5),
  #   Bio::Tree::Edge.new(root, mouse, 1.5),
  # ])
  # tree.children(root).map(&.name) # => ["apes", "mouse"]
  # tree.leaves.map(&.name)         # => ["human", "chimp", "mouse"]
  # tree.parent(human).try(&.name)  # => "apes"
  # tree.distance(human, mouse)     # => 2.25
  # tree.path(human, mouse).size    # => 4
  # ```
  #
  # `Bio::Newick::Reader` reads trees from Newick text.
  #
  # ## Contract
  #
  # * A `Tree` is immutable and validated when built: one root, every other
  #   node with exactly one parent, every node reachable from the root.
  # * The structure belongs to the tree, not to its nodes. A `Node` holds only
  #   its own data and is compared by identity, so two leaves with the same
  #   name are still two nodes, and one node may belong to several trees.
  #   Operations that change the shape of a tree return a new `Tree`, which may
  #   share nodes with the old one.
  # * Children keep the order of the edges given to `.new` (for Newick, the
  #   order in the text). `#nodes` and `#each` visit nodes in preorder,
  #   parents before children and children in order.
  # * A branch length is an `Edge#distance`; `nil` means the length is
  #   unknown, which is not the same as `0.0`. The length written above the
  #   root (`(a,b):0.1;`), which has no edge, is `#root_distance`.
  # * Methods that take a node raise `KeyError` for a node not in the tree.
  class Tree
    # One node of a tree: its label, support value, NHX tags, and comments.
    #
    # A node is immutable and has identity: `==` and `hash` are those of the
    # object, not of its fields. Where it sits in a tree is held by the
    # `Tree`.
    class Node
      # The label, or `nil` when the node has none. Newick reading turns `_`
      # into a space in unquoted labels and keeps quoted labels as written,
      # so `''` gives the empty label `""`.
      getter name : String?

      # The support for the clade below this node (a bootstrap percentage or
      # posterior probability, as the source gives it), or `nil`.
      getter support : Float64?

      # The NHX tags (`[&&NHX:S=human:B=98]`) of this node and of the branch
      # above it, as `{key, value}` pairs in the order written. Empty when
      # there are none.
      getter nhx : Slice({String, String})

      # Other comments attached to the node, without their brackets, in the
      # order written. Empty when there are none.
      getter comments : Slice(String)

      # Raises `ArgumentError` if *support* is not finite.
      def initialize(@name : String? = nil, *, @support : Float64? = nil,
                     nhx : Enumerable({String, String}) = Slice({String, String}).empty,
                     comments : Enumerable(String) = Slice(String).empty)
        if (value = @support) && !value.finite?
          raise ArgumentError.new("Node support must be finite, not #{value}")
        end
        @nhx = Bio.read_only(nhx)
        @comments = Bio.read_only(comments)
      end

      # Returns the value of the first NHX tag named *key*, or `nil`.
      def nhx(key : String) : String?
        @nhx.each { |(name, value)| return value if name == key }
        nil
      end

      # Writes the name, or nothing for a node without one.
      def to_s(io : IO) : Nil
        io << @name
      end

      def inspect(io : IO) : Nil
        io << "#<Bio::Tree::Node " << (@name.try(&.inspect) || "(unnamed)")
        if support = @support
          io << " support=" << support
        end
        io << '>'
      end
    end

    # A directed branch from *parent* to *child*. `distance` is its length,
    # or `nil` when unknown.
    struct Edge
      getter parent : Node
      getter child : Node
      getter distance : Float64?

      # Raises `ArgumentError` if *distance* is not finite or the edge is a
      # loop. Negative lengths are allowed, since neighbor joining can give
      # them.
      def initialize(@parent : Node, @child : Node, @distance : Float64? = nil)
        raise ArgumentError.new("An edge cannot join a node to itself") if @parent.same?(@child)
        if (value = @distance) && !value.finite?
          raise ArgumentError.new("Branch length must be finite, not #{value}")
        end
      end
    end

    include Enumerable(Node)

    # The root.
    getter root : Node

    # The branch length written above the root, or `nil`.
    getter root_distance : Float64?

    # Every node, in preorder.
    getter nodes : Slice(Node)

    # Every edge, in the preorder of its child.
    getter edges : Slice(Edge)

    # Shared by every leaf; never changed.
    private NO_EDGES = [] of Edge

    @index : Hash(Node, Int32)
    @parent_edges : Array(Edge?)
    @child_edges : Array(Array(Edge))

    # Builds a tree rooted at *root* from *edges*. Children keep the order of
    # their edges.
    #
    # Raises `ArgumentError` if a node has two parents, an edge leads to the
    # root, or an edge is not connected to the root, or if *root_distance* is
    # not finite.
    def initialize(@root : Node, edges : Enumerable(Edge) = [] of Edge, *, @root_distance : Float64? = nil)
      if (value = @root_distance) && !value.finite?
        raise ArgumentError.new("Branch length must be finite, not #{value}")
      end

      children = Hash(Node, Array(Edge)).new
      has_parent = Set(Node).new
      count = 0
      edges.each do |edge|
        raise ArgumentError.new("An edge leads to the root #{edge.child.inspect}") if edge.child.same?(@root)
        unless has_parent.add?(edge.child)
          raise ArgumentError.new("Node #{edge.child.inspect} has more than one parent")
        end
        (children[edge.parent] ||= [] of Edge) << edge
        count += 1
      end

      nodes = Array(Node).new(count + 1)
      ordered_edges = Array(Edge).new(count)
      @index = Hash(Node, Int32).new(initial_capacity: count + 1)
      @parent_edges = Array(Edge?).new(count + 1)
      @child_edges = Array(Array(Edge)).new(count + 1)

      # Iterative preorder, so a deep tree cannot overflow the stack.
      stack = [{@root, nil.as(Edge?)}]
      while entry = stack.pop?
        node, parent_edge = entry
        @index[node] = nodes.size
        nodes << node
        ordered_edges << parent_edge if parent_edge
        @parent_edges << parent_edge
        out = children[node]? || NO_EDGES
        @child_edges << out
        out.reverse_each { |edge| stack << {edge.child, edge.as(Edge?)} }
      end

      if nodes.size != count + 1
        raise ArgumentError.new("#{count + 1 - nodes.size} edge(s) are not connected to the root")
      end
      @nodes = Bio.read_only(nodes)
      @edges = Bio.read_only(ordered_edges)
    end

    # Yields every node in preorder.
    def each(& : Node ->) : Nil
      @nodes.each { |node| yield node }
    end

    # The number of nodes.
    def size : Int32
      @nodes.size
    end

    # Returns `true` if *node* belongs to this tree.
    def includes?(node : Node) : Bool
      @index.has_key?(node)
    end

    # The parent of *node*, or `nil` for the root.
    def parent(node : Node) : Node?
      parent_edge(node).try(&.parent)
    end

    # The edge from the parent of *node* to *node*, or `nil` for the root.
    def parent_edge(node : Node) : Edge?
      @parent_edges[index(node)]
    end

    # The children of *node*, in order.
    def children(node : Node) : Array(Node)
      child_edges(node).map(&.child)
    end

    # The edges from *node* to its children, in order.
    def child_edges(node : Node) : Array(Edge)
      @child_edges[index(node)].dup
    end

    # Returns `true` if *node* has no children.
    def leaf?(node : Node) : Bool
      @child_edges[index(node)].empty?
    end

    # The nodes without children, in preorder. A tree of one node is its own
    # leaf.
    def leaves : Array(Node)
      @nodes.select { |node| @child_edges[@index[node]].empty? }
    end

    # Every node in postorder: children, in order, before their parent.
    def postorder : Array(Node)
      result = Array(Node).new(size)
      stack = [{@root, false}]
      while entry = stack.pop?
        node, expanded = entry
        if expanded
          result << node
        else
          stack << {node, true}
          @child_edges[@index[node]].reverse_each { |edge| stack << {edge.child, false} }
        end
      end
      result
    end

    # The number of edges between the root and *node*.
    def depth(node : Node) : Int32
      depth = 0
      current = index(node)
      while edge = @parent_edges[current]
        depth += 1
        current = @index[edge.parent]
      end
      depth
    end

    # The ancestors of *node*, from its parent up to the root.
    def ancestors(node : Node) : Array(Node)
      result = [] of Node
      current = index(node)
      while edge = @parent_edges[current]
        result << edge.parent
        current = @index[edge.parent]
      end
      result
    end

    # Every node below *node*, in preorder.
    def descendants(node : Node) : Array(Node)
      result = [] of Node
      stack = @child_edges[index(node)].reverse.map(&.child)
      while current = stack.pop?
        result << current
        @child_edges[@index[current]].reverse_each { |edge| stack << edge.child }
      end
      result
    end

    # The edge joining *a* and *b* in either direction, or `nil` if they are
    # not adjacent.
    def edge(a : Node, b : Node) : Edge?
      if (edge = parent_edge(a)) && edge.parent.same?(b)
        edge
      elsif (edge = parent_edge(b)) && edge.parent.same?(a)
        edge
      end
    end

    # The nodes from *from* to *to*, both included, through their lowest
    # common ancestor.
    def path(from : Node, to : Node) : Array(Node)
      up = [from] + ancestors(from)
      down = [to] + ancestors(to)
      on_up = up.to_set
      meet = down.index! { |node| on_up.includes?(node) }
      up[0..up.index!(&.same?(down[meet]))] + down[0, meet].reverse
    end

    # The sum of the branch lengths on the path between *a* and *b*: `0.0` for
    # the same node, `nil` if a branch on the path has no length.
    def distance(a : Node, b : Node) : Float64?
      nodes = path(a, b)
      total = 0.0
      nodes.each_cons_pair do |x, y|
        # On a path, one of each pair is the parent of the other.
        up = parent_edge(x)
        edge = up && up.parent.same?(y) ? up : parent_edge(y)
        length = edge.try(&.distance) || return
        total += length
      end
      total
    end

    # The first node in preorder named *name*, or `nil`.
    def node_named(name : String) : Node?
      @nodes.find { |node| node.name == name }
    end

    private def index(node : Node) : Int32
      @index[node]? || raise KeyError.new("Node #{node.inspect} is not in this tree")
    end
  end
end
