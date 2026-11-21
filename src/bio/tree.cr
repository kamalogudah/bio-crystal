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
  # * A tree is always held rooted. `#rooted` records whether the source said
  #   it is (`[&R]`) or is not (`[&U]`); `nil` means it did not say. Newick
  #   writes an unrooted tree with a root of three or more children, and
  #   `#unroot` turns a two-child root into that form.
  # * Methods that take a node raise `KeyError` for a node not in the tree.
  #
  # ## Algorithms
  #
  # `#lowest_common_ancestor`, `#path`, `#distance`, `#total_distance`,
  # `#distance_matrix`, and `#adjacency_matrix` query a tree. `#subtree`,
  # `#subtree_with_all_paths`, `#remove_nonsense_nodes`, and `#unroot` return a
  # new tree that shares nodes with this one. Where they join two branches
  # into one, the new length is the sum of the two, or `nil` if either is
  # unknown (BioRuby counts an unknown length as zero instead).
  #
  # ```
  # tree = Bio::Newick.parse("((human:0.5,chimp:0.5)apes:0.25,(mouse:1)rodents:0.75);")
  # human, chimp, mouse = tree.leaves
  # tree.lowest_common_ancestor(human, chimp).name                # => "apes"
  # tree.total_distance                                           # => 3.0
  # tree.remove_nonsense_nodes.parent_edge(mouse).try(&.distance) # => 1.75
  # tree.subtree(tree.node_named("apes").not_nil!).to_newick      # => "(human:0.5,chimp:0.5)apes:0.25;\n"
  # ```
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

    # `true` if the source said the tree is rooted (Newick `[&R]`), `false` if
    # it said it is unrooted (`[&U]`), `nil` if it did not say.
    getter rooted : Bool?

    # Everything is indexed by preorder position. The node at index `i > 0`
    # has the parent edge `@edges[i - 1]`, its parent at `@parents[i]`, and its
    # clade at `@nodes[i...@clade_ends[i]]`; its first child, if any, is at
    # `i + 1` and each next sibling at the previous one's clade end. A few
    # `Int32`s per node, with no per-node arrays, keep large trees small.
    @index : Hash(Node, Int32)
    @parents : Array(Int32)
    @depths : Array(Int32)
    @clade_ends : Array(Int32)

    # Builds a tree rooted at *root* from *edges*. Children keep the order of
    # their edges.
    #
    # Raises `ArgumentError` if a node has two parents, an edge leads to the
    # root, or an edge is not connected to the root, or if *root_distance* is
    # not finite.
    def initialize(@root : Node, edges : Enumerable(Edge) = [] of Edge, *, @root_distance : Float64? = nil,
                   @rooted : Bool? = nil)
      if (value = @root_distance) && !value.finite?
        raise ArgumentError.new("Branch length must be finite, not #{value}")
      end
      list = edges.is_a?(Indexable(Edge)) ? edges : edges.to_a

      # Number the nodes as they are first seen (the root is 0) and link each
      # node's edges in order: `first`/`last` by node, `following` by edge.
      ids = Hash(Node, Int32).new(initial_capacity: list.size + 1)
      ids[@root] = 0
      parent_edge = [-1]
      first = [-1]
      last = [-1]
      following = Array(Int32).new(list.size, -1)
      child_ids = Array(Int32).new(list.size)
      list.each_with_index do |edge, e|
        raise ArgumentError.new("An edge leads to the root #{edge.child.inspect}") if edge.child.same?(@root)
        parent = ids.put_if_absent(edge.parent, ids.size)
        if parent == parent_edge.size
          parent_edge << -1
          first << -1
          last << -1
        end
        child = ids.put_if_absent(edge.child, ids.size)
        if child == parent_edge.size
          parent_edge << -1
          first << -1
          last << -1
        end
        raise ArgumentError.new("Node #{edge.child.inspect} has more than one parent") unless parent_edge[child] == -1
        parent_edge[child] = e
        child_ids << child
        if last[parent] == -1
          first[parent] = e
        else
          following[last[parent]] = e
        end
        last[parent] = e
      end

      built = build_preorder(list, list.size + 1, ids, first, following, child_ids)
      @index = built[:index]
      @nodes = built[:nodes]
      @edges = built[:edges]
      @parents = built[:parents]
      @depths = built[:depths]
      @clade_ends = built[:clade_ends]
    end

    # Walks the linked edges in iterative preorder, so a deep tree cannot
    # overflow the stack, and returns the ordering every lookup uses. Each
    # stack entry is the next edge to follow below a node and that node's
    # preorder index; the node's clade ends when its entry is popped.
    private def build_preorder(list, count, ids, first, following, child_ids)
      nodes = Array(Node).new(count)
      ordered_edges = Array(Edge).new(list.size)
      parents = Array(Int32).new(count)
      depths = Array(Int32).new(count)
      clade_ends = Array(Int32).new(count, 0)
      nodes << @root
      parents << -1
      depths << 0
      stack = [{first[0], 0}]
      while entry = stack.last?
        e, at = entry
        if e == -1
          stack.pop
          clade_ends[at] = nodes.size
          next
        end
        stack[-1] = {following[e], at}
        edge = list[e]
        index = nodes.size
        raise ArgumentError.new("#{count - index} edge(s) are not connected to the root") if index == count
        nodes << edge.child
        ordered_edges << edge
        parents << at
        depths << stack.size
        stack << {first[child_ids[e]], index}
      end

      if nodes.size != count
        raise ArgumentError.new("#{count - nodes.size} edge(s) are not connected to the root")
      end
      # Renumber in preorder, reusing the table.
      nodes.each_with_index { |node, i| ids[node] = i }
      {index: ids, nodes: Bio.read_only(nodes), edges: Bio.read_only(ordered_edges),
       parents: parents, depths: depths, clade_ends: clade_ends}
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
      i = index(node)
      i == 0 ? nil : @edges[i - 1]
    end

    # The children of *node*, in order.
    def children(node : Node) : Array(Node)
      child_edges(node).map(&.child)
    end

    # The edges from *node* to its children, in order.
    def child_edges(node : Node) : Array(Edge)
      result = [] of Edge
      each_child(index(node)) { |j| result << @edges[j - 1] }
      result
    end

    # Returns `true` if *node* has no children.
    def leaf?(node : Node) : Bool
      leaf_at?(index(node))
    end

    # The nodes without children, in preorder. A tree of one node is its own
    # leaf.
    def leaves : Array(Node)
      result = [] of Node
      @nodes.each_with_index { |node, i| result << node if leaf_at?(i) }
      result
    end

    # Every node in postorder: children, in order, before their parent.
    def postorder : Array(Node)
      result = Array(Node).new(size)
      children = [] of Int32
      stack = [{0, false}]
      while entry = stack.pop?
        i, expanded = entry
        if expanded
          result << @nodes[i]
        else
          stack << {i, true}
          children.clear
          each_child(i) { |j| children << j }
          children.reverse_each { |j| stack << {j, false} }
        end
      end
      result
    end

    # The number of edges between the root and *node*.
    def depth(node : Node) : Int32
      @depths[index(node)]
    end

    # The ancestors of *node*, from its parent up to the root.
    def ancestors(node : Node) : Array(Node)
      result = [] of Node
      current = @parents[index(node)]
      while current >= 0
        result << @nodes[current]
        current = @parents[current]
      end
      result
    end

    # Every node below *node*, in preorder.
    def descendants(node : Node) : Array(Node)
      i = index(node)
      @nodes[i + 1...@clade_ends[i]].to_a
    end

    # The leaves of the clade of *node*, in preorder: *node* itself if it is a
    # leaf. (BioRuby's `leaves(node)` gives no leaves for a leaf.)
    def leaves(node : Node) : Array(Node)
      i = index(node)
      (i...@clade_ends[i]).compact_map { |j| @nodes[j] if leaf_at?(j) }
    end

    # The nodes joined to *node* by an edge: its parent, if any, then its
    # children in order.
    def adjacent_nodes(node : Node) : Array(Node)
      result = children(node)
      if up = parent(node)
        result.unshift(up)
      end
      result
    end

    # The number of edges at *node*: its children, plus one unless it is the
    # root.
    def degree(node : Node) : Int32
      i = index(node)
      count = i == 0 ? 0 : 1
      each_child(i) { count += 1 }
      count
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

    # The deepest node that is *a* or an ancestor of *a* and is *b* or an
    # ancestor of *b*. A node is its own ancestor here, so the answer for a
    # node and one of its descendants is the node.
    def lowest_common_ancestor(a : Node, b : Node) : Node
      @nodes[lca_index(index(a), index(b))]
    end

    # The lowest common ancestor of every node in *nodes*: the node itself for
    # one node.
    #
    # Raises `ArgumentError` if *nodes* is empty.
    def lowest_common_ancestor(nodes : Enumerable(Node)) : Node
      result = nil
      nodes.each do |node|
        i = index(node)
        result = result ? lca_index(result, i) : i
      end
      raise ArgumentError.new("No nodes given") unless result
      @nodes[result]
    end

    # The nodes from *from* to *to*, both included, through their lowest
    # common ancestor.
    def path(from : Node, to : Node) : Array(Node)
      i = index(from)
      j = index(to)
      meet = lca_index(i, j)
      up = climb(i, meet)
      down = climb(j, meet)
      down.pop
      (up + down.reverse!).map { |k| @nodes[k] }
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

    # The sum of every branch length, or `nil` if a branch has no length;
    # `0.0` for a single node. `#root_distance` is not counted.
    def total_distance : Float64?
      total = 0.0
      @edges.each { |edge| total += edge.distance || return }
      total
    end

    # The `#distance` between each pair of *nodes*, by default the leaves:
    # row `i`, column `j` is the distance from `nodes[i]` to `nodes[j]`, `0.0`
    # on the diagonal, and `nil` where a branch on the path has no length.
    def distance_matrix(nodes : Enumerable(Node) = leaves) : Array(Array(Float64?))
      list = nodes.to_a
      list.each { |node| index(node) }
      matrix = Array.new(list.size) { Array(Float64?).new(list.size, nil) }
      list.each_with_index do |a, i|
        matrix[i][i] = 0.0
        (i + 1...list.size).each do |j|
          matrix[i][j] = matrix[j][i] = distance(a, list[j])
        end
      end
      matrix
    end

    # The edges between *nodes*, by default every node in preorder: row `i`,
    # column `j` is the edge joining `nodes[i]` and `nodes[j]` in either
    # direction, or `nil` if they are not adjacent (and on the diagonal).
    #
    # Raises `ArgumentError` if a node is listed twice.
    def adjacency_matrix(nodes : Enumerable(Node) = @nodes) : Array(Array(Edge?))
      adjacency_matrix(nodes) { |edge| edge }
    end

    # Like `#adjacency_matrix`, with the block's value for each edge in place
    # of the edge.
    def adjacency_matrix(nodes : Enumerable(Node) = @nodes, & : Edge -> T) : Array(Array(T?)) forall T
      list = nodes.to_a
      positions = Hash(Node, Int32).new(initial_capacity: list.size)
      list.each_with_index do |node, i|
        index(node)
        raise ArgumentError.new("Node #{node.inspect} is listed twice") if positions.put_if_absent(node, i) != i
      end
      matrix = Array.new(list.size) { Array(T?).new(list.size, nil) }
      list.each_with_index do |node, i|
        k = @index[node]
        next if k == 0
        edge = @edges[k - 1]
        j = positions[edge.parent]? || next
        value = yield edge
        matrix[i][j] = value
        matrix[j][i] = value
      end
      matrix
    end

    # The clade of *node*: *node* as the root and everything below it, with
    # the same edges. The branch above *node* becomes the new tree's
    # `#root_distance`.
    def subtree(node : Node) : Tree
      i = index(node)
      # The edge above the node at preorder index `k` is `@edges[k - 1]`.
      Tree.new(node, @edges[i...@clade_ends[i] - 1], root_distance: root_distance_at(i), rooted: @rooted)
    end

    # The tree made of *nodes* and the edges between them. The nodes must be
    # connected: exactly one of them, the new root, has no parent among
    # them. The branch above that node becomes `#root_distance`. Nodes given
    # twice count once.
    #
    # Raises `ArgumentError` if *nodes* is empty or not connected. (BioRuby
    # returns a disconnected graph instead.)
    def subtree(nodes : Enumerable(Node)) : Tree
      chosen = Set(Int32).new
      nodes.each { |node| chosen << index(node) }
      raise ArgumentError.new("No nodes given") if chosen.empty?
      order = chosen.to_a.sort!
      top = order.first
      edges = [] of Edge
      order.each(within: 1..) do |k|
        edge = edge_above(k)
        unless chosen.includes?(@parents[k])
          raise ArgumentError.new("Nodes #{@nodes[top].inspect} and #{@nodes[k].inspect} are not connected through the given nodes")
        end
        edges << edge
      end
      Tree.new(@nodes[top], edges, root_distance: root_distance_at(top), rooted: @rooted)
    end

    # The smallest subtree that holds every node in *nodes*: the nodes, their
    # lowest common ancestor as the root, and every node on the paths between
    # them.
    #
    # Raises `ArgumentError` if *nodes* is empty.
    def subtree_with_all_paths(nodes : Enumerable(Node)) : Tree
      list = nodes.to_a
      top = index(lowest_common_ancestor(list))
      chosen = Set(Int32){top}
      list.each do |node|
        current = @index[node]
        until current == top || !chosen.add?(current)
          current = parent_index(current)
        end
      end
      subtree(chosen.map { |k| @nodes[k] })
    end

    # A tree without the nodes that have exactly one child, each pair of
    # branches through such a node joined into one. A root with one child
    # gives way to the first node below it with none or several, and the
    # branches between them are added to `#root_distance`. The names,
    # support, and annotations of removed nodes are lost.
    #
    # BioRuby also removes a root with two children, since its trees are
    # unrooted; here use `#unroot` first for that.
    def remove_nonsense_nodes : Tree
      top = 0
      chain = 0.0.as(Float64?)
      while only_child?(top)
        # The only child is the next node in preorder.
        chain = add_lengths(chain, @edges[top].distance)
        top += 1
      end
      # A `nil` root distance means no branch is written above the root, so
      # it adds nothing; any unknown branch in the chain makes the sum unknown.
      above = top == 0 ? @root_distance : (@root_distance ? add_lengths(@root_distance, chain) : chain)

      edges = [] of Edge
      (top + 1...@clade_ends[top]).each do |k|
        next if only_child?(k)
        edge = edge_above(k)
        length = edge.distance
        parent = @parents[k]
        while only_child?(parent)
          length = add_lengths(length, edge_above(parent).distance)
          parent = @parents[parent]
        end
        edges << (parent == @parents[k] ? edge : Edge.new(@nodes[parent], @nodes[k], length))
      end
      Tree.new(@nodes[top], edges, root_distance: above, rooted: @rooted)
    end

    # The same tree marked unrooted (`#rooted` is `false`). A root with two
    # children is how a rooted tree is written; when one of them has children
    # of its own, the first such child is removed, its children join the
    # root in its place, and the two branches at the root become one (as
    # `unroot` does in ape). The removed node's name, support, and
    # annotations are lost. Any other tree keeps its shape.
    def unroot : Tree
      below = child_edges(@root)
      gone = below.size == 2 ? below.find { |edge| !leaf?(edge.child) } : nil
      return Tree.new(@root, @edges, root_distance: @root_distance, rooted: false) unless gone
      other = below.find! { |edge| !edge.child.same?(gone.child) }
      joined = add_lengths(gone.distance, other.distance)
      edges = @edges.compact_map do |edge|
        if edge.parent.same?(gone.child)
          Edge.new(@root, edge.child, edge.distance)
        elsif edge.child.same?(gone.child)
          nil
        elsif edge.child.same?(other.child)
          Edge.new(@root, other.child, joined)
        else
          edge
        end
      end
      Tree.new(@root, edges, root_distance: @root_distance, rooted: false)
    end

    # The first node in preorder named *name*, or `nil`.
    def node_named(name : String) : Node?
      @nodes.find { |node| node.name == name }
    end

    private def lca_index(i : Int32, j : Int32) : Int32
      while @depths[i] > @depths[j]
        i = parent_index(i)
      end
      while @depths[j] > @depths[i]
        j = parent_index(j)
      end
      until i == j
        i = parent_index(i)
        j = parent_index(j)
      end
      i
    end

    # The preorder indices from *from* up to its ancestor *to*, both included.
    private def climb(from : Int32, to : Int32) : Array(Int32)
      result = [from]
      until from == to
        from = parent_index(from)
        result << from
      end
      result
    end

    private def parent_index(i : Int32) : Int32
      raise IndexError.new("The root has no parent") if i == 0
      @parents[i]
    end

    # The edge above the node at preorder index *i*, which is not the root.
    private def edge_above(i : Int32) : Edge
      raise IndexError.new("The root has no parent edge") if i == 0
      @edges[i - 1]
    end

    # Yields the preorder index of each child of the node at index *i*, in
    # order.
    private def each_child(i : Int32, & : Int32 ->) : Nil
      j = i + 1
      stop = @clade_ends[i]
      while j < stop
        yield j
        j = @clade_ends[j]
      end
    end

    private def leaf_at?(i : Int32) : Bool
      @clade_ends[i] == i + 1
    end

    # Returns `true` if the node at index *i* has exactly one child.
    private def only_child?(i : Int32) : Bool
      i + 1 < @clade_ends[i] && @clade_ends[i + 1] == @clade_ends[i]
    end

    private def root_distance_at(i : Int32) : Float64?
      i == 0 ? @root_distance : edge_above(i).distance
    end

    # The sum of two branch lengths, or `nil` if either is unknown.
    private def add_lengths(a : Float64?, b : Float64?) : Float64?
      a + b if a && b
    end

    private def index(node : Node) : Int32
      @index[node]? || raise KeyError.new("Node #{node.inspect} is not in this tree")
    end
  end
end
