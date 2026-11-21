require "../tree"
require "./aligner"

module Bio
  module MSA
    # How the distance between two sequences is measured for the guide tree.
    enum Distance
      # One minus the identity of the optimal pairwise alignment
      # (`MSA.identity` over aligned columns; `1.0` if no column pairs two
      # residues).
      Alignment
      # One minus the share of *k*-mers of the shorter sequence found in the
      # other (counted with multiplicity; `1.0` for a sequence shorter than
      # *k*). Needs no alignment, so it is the one for many or long sequences.
      Kmer
    end

    # The tree that orders the progressive alignment: leaves are sequences by
    # their position in the input, internal nodes are joins.
    module GuideTree
      class Node
        # The input position of the sequence, for a leaf.
        getter leaf : Int32?
        getter children : Array(Node)
        # Distance from the leaves (UPGMA); `0.0` where not known.
        getter height : Float64
        # Input positions of every sequence below, in order of the leaves.
        getter leaves : Array(Int32)

        def initialize(@leaf : Int32?, @children : Array(Node) = [] of Node, @height : Float64 = 0.0)
          @leaves = (leaf = @leaf) ? [leaf] : @children.flat_map(&.leaves)
        end

        def leaf? : Bool
          !@leaf.nil?
        end

        # Every node below and including this one, children before parents,
        # siblings in order.
        def postorder : Array(Node)
          result = [] of Node
          stack = [{self, 0}]
          until stack.empty?
            node, at = stack.last
            if at < node.children.size
              stack[-1] = {node, at + 1}
              stack << {node.children[at], 0}
            else
              result << node
              stack.pop
            end
          end
          result
        end
      end

      # UPGMA (average linkage) on a symmetric distance matrix. The closest
      # pair is joined first; among equal distances the pair with the lowest
      # first, then second, index. The joined pair's heights are half their
      # distance, and the first of the pair is the left child.
      def self.upgma(distances : Array(Array(Float64))) : Node
        n = distances.size
        raise ArgumentError.new("No sequences to build a tree from") if n == 0
        nodes = Array(Node).new(n) { |i| Node.new(i) }
        sizes = Array(Int32).new(n, 1)
        d = distances.map(&.dup)
        while nodes.size > 1
          best = Float64::INFINITY
          bi = 0
          bj = 1
          nodes.size.times do |i|
            ((i + 1)...nodes.size).each do |j|
              if d[i][j] < best
                best = d[i][j]
                bi = i
                bj = j
              end
            end
          end
          joined = Node.new(nil, [nodes[bi], nodes[bj]], best / 2)
          nodes.size.times do |k|
            next if k == bi || k == bj
            average = (d[bi][k] * sizes[bi] + d[bj][k] * sizes[bj]) / (sizes[bi] + sizes[bj])
            d[bi][k] = d[k][bi] = average
          end
          nodes[bi] = joined
          sizes[bi] += sizes[bj]
          nodes.delete_at(bj)
          sizes.delete_at(bj)
          d.delete_at(bj)
          d.each(&.delete_at(bj))
        end
        nodes.first
      end

      # The guide tree of a `Bio::Tree` whose leaves are named after
      # *names*. Internal nodes with one child are skipped and nodes with
      # more than two children are joined from the left. Raises
      # `ArgumentError` for a leaf without a name, a name not in *names*, one
      # used twice, or a name left out.
      def self.from_tree(tree : Bio::Tree, names : Array(String)) : Node
        index = {} of String => Int32
        names.each_with_index { |name, i| index[name] = i }
        seen = Set(Int32).new
        built = {} of Bio::Tree::Node => Node
        tree.postorder.each do |node|
          if tree.leaf?(node)
            name = node.name || raise ArgumentError.new("The guide tree has a leaf without a name")
            at = index[name]? || raise ArgumentError.new("Guide tree leaf #{name.inspect} is not a sequence")
            raise ArgumentError.new("Guide tree leaf #{name.inspect} appears twice") unless seen.add?(at)
            built[node] = Node.new(at)
          else
            kids = tree.children(node).map { |child| built[child] }
            built[node] = kids.size == 1 ? kids.first : kids[1..].reduce(kids.first) { |left, right| Node.new(nil, [left, right]) }
          end
        end
        missing = names.each_index.reject { |i| seen.includes?(i) }.map { |i| names[i] }.to_a
        raise ArgumentError.new("Sequences missing from the guide tree: #{missing.join(", ")}") unless missing.empty?
        built[tree.root]
      end

      # The guide tree as a `Bio::Tree`: leaves named after *names*, branch
      # lengths the difference of heights.
      def self.to_tree(root : Node, names : Array(String)) : Bio::Tree
        nodes = {} of Node => Bio::Tree::Node
        order = root.postorder
        order.each { |node| nodes[node] = Bio::Tree::Node.new(node.leaf.try { |i| names[i] }) }
        edges = [] of Bio::Tree::Edge
        stack = [root]
        until stack.empty?
          node = stack.pop
          node.children.each { |child| edges << Bio::Tree::Edge.new(nodes[node], nodes[child], node.height - child.height) }
          node.children.reverse_each { |child| stack << child }
        end
        Bio::Tree.new(nodes[root], edges, rooted: true)
      end

      # The matrix of `Distance::Kmer` distances.
      def self.kmer_distances(sequences : Array(String), k : Int32) : Array(Array(Float64))
        raise ArgumentError.new("k must be positive") unless k > 0
        counts = sequences.map do |text|
          tally = Hash(String, Int32).new(0)
          upper = text.upcase
          (0..upper.size - k).each { |start| tally[upper[start, k]] += 1 } if upper.size >= k
          tally
        end
        sizes = sequences.map { |text| Math.max(text.size - k + 1, 0) }
        Array.new(sequences.size) do |i|
          Array.new(sequences.size) do |j|
            next 0.0 if i == j
            smaller = Math.min(sizes[i], sizes[j])
            next 1.0 if smaller == 0
            shared = counts[i].sum { |kmer, count| Math.min(count, counts[j][kmer]? || 0) }
            1.0 - shared / smaller
          end
        end
      end
    end
  end
end
