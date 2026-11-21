require "../tree"

class Bio::Tree
  class Node
    # A copy of this node with *support* instead of its own (the same name,
    # NHX tags, and comments). The copy is a different node.
    def with_support(support : Float64?) : Node
      Node.new(@name, support: support, nhx: @nhx, comments: @comments)
    end
  end

  # The nodes on the path from *from* to *to*, *from* excluded and *to*
  # included (Biopython's `trace`). Empty for the same node.
  def trace(from : Node, to : Node) : Array(Node)
    path(from, to)[1..]
  end

  # Sorts the children of every node by the number of leaves in their clades,
  # fewest first (or most first with *descending*), keeping the order of
  # equal clades. Lengths, support, and the clades themselves are unchanged.
  def ladderize(*, descending : Bool = false) : Tree
    sizes = Hash(Node, Int32).new(initial_capacity: size)
    postorder.each do |node|
      kids = children(node)
      sizes[node] = kids.empty? ? 1 : kids.sum { |kid| sizes[kid] }
    end
    ordered = [] of Edge
    stack = [@root]
    while node = stack.pop?
      kids = child_edges(node).each_with_index.to_a
      kids.sort_by! { |(edge, i)| {descending ? -sizes[edge.child] : sizes[edge.child], i} }
      kids.each { |(edge, _)| ordered << edge }
      kids.reverse_each { |(edge, _)| stack << edge.child }
    end
    Tree.new(@root, ordered, root_distance: @root_distance, rooted: @rooted)
  end

  # The tree without the leaves *leaves*. Internal nodes left without
  # children go too, and a node left with one child (that had several) is
  # joined to it, the two branches becoming one; the child keeps its own
  # support and the removed node's is lost. If the root is left with one
  # child, the first node below with several becomes the root and the
  # branches above it are added to `#root_distance`.
  #
  # Raises `ArgumentError` if a node is not a leaf or no leaf would be left
  # and `KeyError` for a node not in the tree.
  def prune(leaves : Enumerable(Node)) : Tree
    removed = Set(Node).new
    leaves.each do |leaf|
      raise ArgumentError.new("#{leaf.inspect} is not a leaf") unless leaf?(leaf)
      removed << leaf
    end
    alive = Set(Node).new
    postorder.each do |node|
      alive << node if leaf?(node) ? !removed.includes?(node) : children(node).any? { |kid| alive.includes?(kid) }
    end
    raise ArgumentError.new("Pruning would leave no leaves") unless alive.includes?(@root)
    kept = @edges.select { |edge| alive.includes?(edge.child) }
    counts = Hash(Node, Int32).new(0)
    kept.each { |edge| counts[edge.parent] += 1 }
    drop = Set(Node).new
    alive.each { |node| drop << node if counts[node] == 1 && children(node).size > 1 }
    contract(kept, drop)
  end

  # The tree with the internal nodes *nodes* removed: their children join
  # their parents, in place, with the lengths added (see above).
  #
  # Raises `ArgumentError` for the root or a leaf and `KeyError` for a node
  # not in the tree.
  def collapse(nodes : Enumerable(Node)) : Tree
    drop = Set(Node).new
    nodes.each do |node|
      raise ArgumentError.new("The root cannot be collapsed") if node.same?(@root)
      raise ArgumentError.new("#{node.inspect} is a leaf and cannot be collapsed") if leaf?(node)
      drop << node
    end
    contract(@edges.to_a, drop)
  end

  # Collapses every internal node, other than the root, for which the block
  # (given the node and the edge above it) is true.
  def collapse_if(& : Node, Edge -> Bool) : Tree
    chosen = @edges.compact_map { |edge| edge.child if !leaf?(edge.child) && yield(edge.child, edge) }
    collapse(chosen)
  end

  # Collapses internal nodes whose branch length is below *threshold*. An
  # unknown length is never collapsed.
  def collapse_short(threshold : Float64) : Tree
    collapse_if { |_, edge| (d = edge.distance) ? d < threshold : false }
  end

  # Collapses internal nodes whose support is below *threshold*. A node with
  # no support is never collapsed.
  def collapse_support(threshold : Float64) : Tree
    collapse_if { |node, _| (s = node.support) ? s < threshold : false }
  end

  # Removes *drop* from *edges* (a subset of this tree's edges in preorder,
  # whose nodes are all still connected to the root), joining each child of a
  # removed node to its nearest kept ancestor.
  private def contract(edges : Array(Edge), drop : Set(Node)) : Tree
    top = @root
    above = @root_distance
    if drop.includes?(top)
      chain = 0.0.as(Float64?)
      while drop.includes?(top)
        step = edges.find! { |e| e.parent.same?(top) }
        chain = add_lengths(chain, step.distance)
        top = step.child
      end
      above = @root_distance ? add_lengths(@root_distance, chain) : chain
    end
    up = {top => {top, 0.0.as(Float64?)}}
    result = [] of Edge
    edges.each do |edge|
      info = up[edge.parent]? || next
      anchor, length = info
      length = add_lengths(length, edge.distance)
      if drop.includes?(edge.child)
        up[edge.child] = {anchor, length}
      else
        up[edge.child] = {edge.child, 0.0.as(Float64?)}
        result << (anchor.same?(edge.parent) ? edge : Edge.new(anchor, edge.child, length))
      end
    end
    Tree.new(top, result, root_distance: above, rooted: @rooted)
  end

  # Roots the tree on the branch above *node*, a fraction *fraction* of its
  # length from *node* (`0.5`, the middle, by default); *node* gets
  # `fraction × length` and the other side the rest. An unknown length gives
  # unknown halves.
  #
  # When the root has two children, its two branches are one branch of the
  # summed length: the new root is placed on it at *fraction* of the sum from
  # *node*, whichever child *node* is, and the old root stays as the root.
  #
  # Rooting (this and `#root_at`, `#root_with_outgroup`, `#root_at_midpoint`)
  # points every branch away from the new root. A support value belongs to a
  # split of the leaves, so it moves with its branch: after rerooting, the
  # node below a reversed branch carries the support the node above it had,
  # and a branch cut by the new root keeps its support on both halves (names
  # and annotations stay with their nodes). The old root is removed when it is
  # left with two neighbors, its branches joined. `#root_distance` is dropped,
  # `#rooted` is `true`, and the former parent of a node becomes its last
  # child.
  #
  # Raises `ArgumentError` for the root or a *fraction* outside 0..1.
  def root_on_branch(node : Node, fraction : Float64 = 0.5) : Tree
    raise ArgumentError.new("Fraction must be between 0 and 1, not #{fraction}") unless 0.0 <= fraction <= 1.0
    raise ArgumentError.new("The root has no branch above it") if node.same?(@root)
    at = index(node)
    edge = edge_above(at)
    kids = child_edges(@root)
    if kids.size == 2 && edge.parent.same?(@root)
      other = kids.find! { |e| !e.child.same?(node) }
      total = add_lengths(edge.distance, other.distance)
      edges = @edges.map do |e|
        if e.child.same?(node)
          Edge.new(@root, node, total.try { |t| t * fraction })
        elsif e.child.same?(other.child)
          Edge.new(@root, other.child, total.try { |t| t * (1.0 - fraction) })
        else
          e
        end
      end
      return Tree.new(@root, edges, rooted: true)
    end
    spine = ancestors(node).reverse!
    reroot(spine, node, fraction)
  end

  # Makes the internal node *node* the root. Returns the tree itself, marked
  # rooted, for the root.
  #
  # Raises `ArgumentError` for a leaf.
  def root_at(node : Node) : Tree
    raise ArgumentError.new("#{node.inspect} is a leaf and cannot be the root") if leaf?(node)
    return Tree.new(@root, @edges, root_distance: @root_distance, rooted: true) if node.same?(@root)
    spine = ancestors(node).reverse! << node
    reroot(spine, nil, 0.0)
  end

  # Roots the tree on the branch above the clade made of exactly *outgroup*,
  # at the middle of the branch (`#root_on_branch`). One leaf is a clade.
  #
  # A clade is one below a node of the tree as it is now: a set that is the
  # far side of a branch from the root is not one. Raises `ArgumentError` if
  # *outgroup* is empty, is not exactly the leaves of one clade, or is the
  # whole tree.
  def root_with_outgroup(outgroup : Enumerable(Node)) : Tree
    list = outgroup.to_a
    raise ArgumentError.new("The outgroup is empty") if list.empty?
    top = lowest_common_ancestor(list)
    wanted = Set(Node).new
    list.each { |node| leaf?(node) ? wanted << node : raise ArgumentError.new("#{node.inspect} is not a leaf") }
    unless leaves(top).to_set == wanted
      raise ArgumentError.new("The outgroup is not a clade: its smallest clade holds other leaves")
    end
    raise ArgumentError.new("The outgroup is the whole tree") if top.same?(@root)
    root_on_branch(top)
  end

  # Roots the tree at the midpoint of the longest path between two leaves
  # (the first such pair in preorder among equals). A midpoint on a node
  # makes that node the root. A tree whose leaves are all at distance 0 is
  # returned unchanged, and so is one with fewer than two leaves.
  #
  # Raises `ArgumentError` if a branch length is unknown.
  def root_at_midpoint : Tree
    tips = leaves
    return self if tips.size < 2
    best = -1.0
    from = tips[0]
    to = tips[1]
    tips.each_with_index do |a, i|
      ((i + 1)...tips.size).each do |j|
        d = distance(a, tips[j]) || raise ArgumentError.new("A branch length is unknown")
        if d > best
          best = d
          from = a
          to = tips[j]
        end
      end
    end
    return self if best <= 0.0
    target = best / 2.0
    walked = 0.0
    nodes = path(from, to)
    kids = child_edges(@root)
    nodes.each_cons_pair do |x, y|
      edge = self.edge(x, y).not_nil!
      length = edge.distance.not_nil!
      if walked + length >= target
        offset = target - walked
        epsilon = 1e-12 * best
        return (offset <= epsilon ? place(x) : (length - offset <= epsilon ? place(y) : midpoint_on(edge, x, offset, length, kids))) || self
      end
      walked += length
    end
    self
  end

  private def place(node : Node) : Tree?
    leaf?(node) ? nil : root_at(node)
  end

  private def midpoint_on(edge : Edge, from : Node, offset : Float64, length : Float64, kids : Array(Edge)) : Tree
    child = edge.child
    from_child = from.same?(child) ? offset : length - offset
    if kids.size == 2 && edge.parent.same?(@root)
      other = kids.find! { |e| !e.child.same?(child) }
      root_on_branch(child, from_child / (length + other.distance.not_nil!))
    else
      root_on_branch(child, from_child / length)
    end
  end

  # Reverses the branches along *spine* (the nodes from the old root to the
  # node the new root attaches to). With a *below* node the new root splits
  # the branch from the last spine node to it; without, the last spine node is
  # the new root.
  private def reroot(spine : Array(Node), below : Node?, fraction : Float64) : Tree
    last = spine.size - 1
    old_children = child_edges(@root).size
    copies = Hash(Node, Node).new(initial_capacity: spine.size)
    spine.each_with_index do |node, i|
      source = i < last ? spine[i + 1] : below
      copies[node] = i == last && below.nil? ? node.with_support(nil) : node.with_support(source.try(&.support))
    end
    pairs = Hash(Node, Node).new # child on the spine => its old parent
    spine.each_cons_pair { |a, b| pairs[b] = a }
    pairs[below] = spine[last] if below

    kids = Hash(Node, Array(Edge)).new { |h, k| h[k] = [] of Edge }
    new_root = below ? Node.new : copies[spine[last]]
    @edges.each do |edge|
      if below && edge.child.same?(below)
        length = edge.distance
        kids[new_root] << Edge.new(new_root, below, length.try { |l| l * fraction })
        kids[new_root] << Edge.new(new_root, copies[spine[last]], length.try { |l| l * (1.0 - fraction) })
      elsif pairs[edge.child]?.try(&.same?(edge.parent))
        # Reversed below: handled after the other children.
      else
        parent = copies[edge.parent]? || edge.parent
        child = copies[edge.child]? || edge.child
        kids[parent] << Edge.new(parent, child, edge.distance)
      end
    end
    @edges.each do |edge|
      next unless edge.parent.same?(pairs[edge.child]?)
      next if below && edge.child.same?(below)
      # The old edge from spine[i] to spine[i + 1], reversed.
      kids[copies[edge.child]] << Edge.new(copies[edge.child], copies[edge.parent], edge.distance)
    end
    kids[new_root] # ensure the key exists
    edges = [] of Edge
    stack = [new_root]
    while node = stack.pop?
      list = kids.fetch(node, nil) || next
      edges.concat(list)
      list.reverse_each { |edge| stack << edge.child }
    end
    result = Tree.new(new_root, edges, rooted: true)
    if old_children == 2
      drop = Set{copies[spine[0]]}
      result.contract_all(drop)
    else
      result
    end
  end

  protected def contract_all(drop : Set(Node)) : Tree
    contract(@edges.to_a, drop)
  end
end
