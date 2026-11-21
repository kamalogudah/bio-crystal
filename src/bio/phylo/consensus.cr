require "../tree"

module Bio::Phylo
  # Consensus trees from a set of trees on the same leaves.
  #
  # **Input.** Every tree must have the same set of uniquely named leaves
  # (`ArgumentError` otherwise, and for no trees). Leaves are compared by name.
  #
  # **Clades and splits.** By default (`rooted: true`) a tree is its set of
  # *clades*: the leaf sets below its internal nodes, other than the root and
  # single leaves. Two trees that differ only in where they are rooted
  # differ. With `rooted: false` a tree is its set of *splits* instead (a
  # clade and its complement are one split) and the two branches at a root
  # of two children are one branch; the result is then unrooted
  # (`rooted: false`), drawn from its first leaf as a root of several
  # children. `Adam` is for rooted trees only.
  #
  # **Support and lengths.** In the result an internal node's `support` is
  # the percentage (0–100) of the input trees that have its clade or split.
  # A branch length is the mean of that branch's lengths over the trees that
  # have it, or `nil` if one of them has none; leaves get the mean of their
  # branches in every tree. Adam consensus has neither.
  module Consensus
    # The clades or splits common to every tree.
    def self.strict(trees : Enumerable(Bio::Tree), *, rooted : Bool = true) : Bio::Tree
      Collection.new(trees, rooted).build(1.0, :strict)
    end

    # The clades or splits in more than *threshold* of the trees (the
    # majority rule: strictly more than half by default). Any *threshold*
    # from 0.5 up to 1.0 gives compatible clades; a *threshold* of 1.0 gives
    # nothing, since no clade is in more than all the trees (use `strict`).
    #
    # Raises `ArgumentError` for a *threshold* outside 0.5..1.0.
    def self.majority(trees : Enumerable(Bio::Tree), threshold : Float64 = 0.5, *, rooted : Bool = true) : Bio::Tree
      unless 0.5 <= threshold <= 1.0
        raise ArgumentError.new("The threshold must be between 0.5 and 1.0, not #{threshold}")
      end
      Collection.new(trees, rooted).build(threshold, :majority)
    end

    # The greedy (extended majority-rule) consensus: clades by decreasing
    # frequency (ties by size, larger first, then by leaf order), each kept if
    # it is compatible with those kept already.
    def self.greedy(trees : Enumerable(Bio::Tree), *, rooted : Bool = true) : Bio::Tree
      Collection.new(trees, rooted).build(0.0, :greedy)
    end

    # The Adam (1972) consensus of rooted trees: the root's partition of the
    # leaves is the common refinement of the partitions the trees make at
    # their roots, and each part is resolved the same way from the trees
    # reduced to it. It may hold clades that are in none of the trees, and is
    # always at least as resolved as the strict consensus. Children are in the
    # order of their first leaf in the first tree.
    def self.adam(trees : Enumerable(Bio::Tree)) : Bio::Tree
      collection = Collection.new(trees, true)
      collection.adam
    end

    # The clades (rooted) or splits (not) found in *trees* with the share of
    # trees having each, most frequent first, as leaf names in the first
    # tree's leaf order.
    def self.frequencies(trees : Enumerable(Bio::Tree), *, rooted : Bool = true) : Array({Array(String), Float64})
      collection = Collection.new(trees, rooted)
      collection.frequencies.map { |(set, count)| {set.map { |i| collection.names[i] }, count / collection.size} }
    end

    # The clades or splits of one tree (see `Consensus`), as leaf-name sets
    # over *names*' order, for reuse by bootstrap support.
    # :nodoc:
    class Collection
      getter names : Array(String)
      getter size : Int32
      @trees : Array(Bio::Tree)
      @rooted : Bool
      @index : Hash(String, Int32)
      # Per tree: key => {summed length or nil if unknown, node}
      @tables : Array(Hash(Array(Int32), {Float64?, Bio::Tree::Node})) | Nil

      def initialize(trees : Enumerable(Bio::Tree), @rooted : Bool)
        @trees = trees.to_a
        raise ArgumentError.new("No trees given") if @trees.empty?
        @size = @trees.size
        @names = leaf_names(@trees[0])
        @index = Hash(String, Int32).new
        @names.each_with_index { |name, i| @index[name] = i }
        @trees.each_with_index do |tree, i|
          next if i == 0
          other = leaf_names(tree)
          raise ArgumentError.new("Tree #{i + 1} does not have the same leaves as the first tree") unless other.sort == @names.sort
        end
      end

      def self.keys_of(tree : Bio::Tree, index : Hash(String, Int32), rooted : Bool) : Hash(Array(Int32), {Float64?, Bio::Tree::Node})
        n = index.size
        table = Hash(Array(Int32), {Float64?, Bio::Tree::Node}).new
        tree.edges.each do |edge|
          set = tree.leaves(edge.child).map { |leaf| index[leaf.name.not_nil!] }.sort!
          if !rooted && set.includes?(0)
            set = (0...n).to_a - set
          end
          next if set.empty? # the whole tree below a one-child chain
          length = edge.distance
          if existing = table[set]?
            sum = existing[0] && length ? existing[0].not_nil! + length : nil
            table[set] = {sum, existing[1]}
          else
            table[set] = {length, edge.child}
          end
        end
        table
      end

      # The nontrivial keys with their counts, most frequent first.
      def frequencies : Array({Array(Int32), Int32})
        counts = Hash(Array(Int32), Int32).new(0)
        tables.each do |table|
          table.each_key { |key| counts[key] += 1 if nontrivial?(key) }
        end
        counts.to_a.sort_by { |(key, count)| {-count, -key.size, key} }
      end

      def build(threshold : Float64, mode : Symbol) : Bio::Tree
        chosen = [] of {Array(Int32), Int32}
        frequencies.each do |(key, count)|
          keep = case mode
                 when :strict   then count == @size
                 when :majority then count > threshold * @size
                 else                chosen.all? { |(other, _)| compatible?(key, other) }
                 end
          chosen << {key, count} if keep
        end
        assemble(chosen)
      end

      def adam : Bio::Tree
        views = @trees.map { |tree| AdamView.new(tree, @index) }
        edges = [] of Bio::Tree::Edge
        root = Bio::Tree::Node.new
        stack = [{root, (0...@names.size).to_a}]
        while item = stack.pop?
          parent, set = item
          classes = partition(views, set)
          classes.each do |part|
            if part.size == 1
              edges << Bio::Tree::Edge.new(parent, Bio::Tree::Node.new(@names[part[0]]))
            else
              node = Bio::Tree::Node.new
              edges << Bio::Tree::Edge.new(parent, node)
              stack << {node, part}
            end
          end
        end
        Bio::Tree.new(root, edges, rooted: true)
      end

      private def partition(views : Array(AdamView), set : Array(Int32)) : Array(Array(Int32))
        signatures = Hash(Array(Int32), Array(Int32)).new { |h, k| h[k] = [] of Int32 }
        labels = views.map { |view| view.classes(set) }
        set.each do |leaf|
          signatures[labels.map { |l| l[leaf] }] << leaf
        end
        signatures.values.sort_by!(&.first)
      end

      private def nontrivial?(key : Array(Int32)) : Bool
        # Rooted: a clade other than a leaf or everything. Unrooted: a split
        # whose smaller side (the one without the first leaf) has two or more
        # leaves and leaves two or more on the other.
        key.size > 1 && key.size < (@rooted ? @names.size : @names.size - 1)
      end

      private def compatible?(a : Array(Int32), b : Array(Int32)) : Bool
        common = a & b
        common.empty? || common.size == a.size || common.size == b.size
      end

      private def tables
        @tables ||= @trees.map { |tree| self.class.keys_of(tree, @index, @rooted) }
      end

      private def leaf_names(tree : Bio::Tree) : Array(String)
        names = tree.leaves.map { |leaf| leaf.name || raise ArgumentError.new("Every leaf needs a name") }
        raise ArgumentError.new("Leaf names must be unique") unless names.uniq.size == names.size
        names
      end

      private def assemble(chosen : Array({Array(Int32), Int32})) : Bio::Tree
        n = @names.size
        members = @rooted ? (0...n).to_a : (1...n).to_a
        leaves = @names.map { |name| Bio::Tree::Node.new(name) }
        root = Bio::Tree::Node.new
        keys = chosen.map(&.[0])
        nodes = Hash(Array(Int32), Bio::Tree::Node).new
        chosen.each { |(key, count)| nodes[key] = Bio::Tree::Node.new(support: 100.0 * count / @size) }

        # A clade or leaf goes under the smallest chosen clade that holds it.
        by_size = keys.sort_by { |key| {key.size, key} }
        children = Hash(Array(Int32)?, Array({Int32, Int32 | Array(Int32)})).new { |h, k| h[k] = [] of {Int32, Int32 | Array(Int32)} }
        keys.each do |key|
          parent = by_size.find { |other| other.size > key.size && (key - other).empty? }
          children[parent] << {key.first, key}
        end
        members.each do |leaf|
          children[by_size.find(&.includes?(leaf))] << {leaf, leaf}
        end

        edges = [] of Bio::Tree::Edge
        edges << Bio::Tree::Edge.new(root, leaves[0], mean_length(leaf_key(0))) unless @rooted
        stack = [{root, nil.as(Array(Int32)?)}]
        while top = stack.pop?
          node, key = top
          children[key]?.try do |list|
            list.sort_by! { |(first, item)| {first, item.is_a?(Array) ? 0 : 1} }
            list.each do |(_, item)|
              if item.is_a?(Int32)
                edges << Bio::Tree::Edge.new(node, leaves[item], mean_length(leaf_key(item)))
              else
                child = nodes[item]
                edges << Bio::Tree::Edge.new(node, child, mean_length(item))
                stack << {child, item}
              end
            end
          end
        end
        Bio::Tree.new(root, edges, rooted: @rooted)
      end

      # The key a leaf's own branch has in `Collection.keys_of`: unrooted keys
      # are the side without leaf 0.
      private def leaf_key(leaf : Int32) : Array(Int32)
        !@rooted && leaf == 0 ? (1...@names.size).to_a : [leaf]
      end

      private def mean_length(key : Array(Int32)) : Float64?
        lengths = tables.compact_map { |t| t[key]?.try { |entry| {entry[0]} } }
        return nil if lengths.empty? || lengths.any? { |(l)| l.nil? }
        lengths.sum { |(l)| l.not_nil! } / lengths.size
      end

      # Class label of every leaf at the root of the tree reduced to a leaf set.
      struct AdamView
        @tree : Bio::Tree
        @index : Hash(String, Int32)
        @sets : Array({Bio::Tree::Node, Set(Int32)})

        def initialize(@tree, @index)
          @sets = @tree.nodes.to_a.map do |node|
            {node, @tree.leaves(node).map { |leaf| @index[leaf.name.not_nil!] }.to_set}
          end
        end

        def classes(set : Array(Int32)) : Hash(Int32, Int32)
          # The deepest node holding every leaf of the set.
          meet = nil.as(Bio::Tree::Node?)
          smallest = Int32::MAX
          @sets.each do |(node, leaves)|
            if leaves.size < smallest && set.all? { |leaf| leaves.includes?(leaf) }
              meet = node
              smallest = leaves.size
            end
          end
          result = Hash(Int32, Int32).new
          @tree.children(meet.not_nil!).each_with_index do |child, k|
            below = @sets.find! { |(node, _)| node.same?(child) }[1]
            set.each { |leaf| result[leaf] = k if below.includes?(leaf) }
          end
          result
        end
      end
    end
  end
end
