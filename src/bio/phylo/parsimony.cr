require "../alignment"
require "../tree"
require "./edit"

module Bio::Phylo
  # Maximum parsimony: scoring a tree against an alignment, stepwise-addition
  # trees, and nearest-neighbor-interchange (NNI) hill climbing.
  #
  # **States.** An alignment of nucleotides (`Alignment#alphabet` is
  # `Nucleotide`, or it is unset and every residue is an IUPAC nucleotide
  # code) uses the four states `A C G T` (`U` is `T`) and expands ambiguity
  # codes (`R` is `A` or `G`, and so on). Otherwise each letter is a state,
  # with `B`, `Z`, and `J` expanded to `D/N`, `E/Q`, and `I/L`. Gaps, `?`,
  # `N` (nucleotides), and `X` (proteins) are missing data: they match any
  # state and cost nothing. Case is ignored.
  #
  # **Score.** The unweighted score is the minimum number of state changes
  # summed over columns (Fitch 1971). A node with more than two children
  # takes the states most common among its children and costs the children
  # that do not carry one (Hartigan 1973), which is Fitch's rule for two
  # children. The score does not depend on where an unrooted tree is rooted.
  # A node with one child adds nothing.
  #
  # Leaves are matched to alignment rows by name. Raises `ArgumentError` if
  # the leaf names and row names differ, a leaf is unnamed, or a name is
  # repeated.
  module Parsimony
    # The minimum number of changes, summed over every column.
    def self.score(tree : Bio::Tree, alignment : Bio::Alignment) : Int32
      site_scores(tree, alignment).sum
    end

    # The minimum number of changes in each column.
    def self.site_scores(tree : Bio::Tree, alignment : Bio::Alignment) : Array(Int32)
      matrix = StateMatrix.new(alignment)
      postorder = tree.postorder
      rows = leaf_rows(tree, alignment)
      sets = Hash(Bio::Tree::Node, UInt32).new(initial_capacity: postorder.size)
      kids = postorder.map { |node| tree.children(node) }
      Array(Int32).new(alignment.length) do |site|
        cost = 0
        postorder.each_with_index do |node, i|
          children = kids[i]
          if children.empty?
            sets[node] = matrix.state(rows[node], site)
          elsif children.size == 1
            sets[node] = sets[children[0]]
          elsif children.size == 2
            a = sets[children[0]]
            b = sets[children[1]]
            both = a & b
            if both != 0
              sets[node] = both
            else
              sets[node] = a | b
              cost += 1
            end
          else
            set, extra = matrix.combine(children.map { |child| sets[child] })
            sets[node] = set
            cost += extra
          end
        end
        cost
      end
    end

    # The weighted (Sankoff 1975) score: the minimum total *cost* of the
    # changes, where the block gives the cost of a change from one state (an
    # upper-case letter, `T` for `U`) to another. It must be `0` for equal
    # states; the cost does not have to be symmetric, and the tree is taken
    # as rooted where it is. Ambiguous leaves choose their cheapest state.
    def self.weighted_score(tree : Bio::Tree, alignment : Bio::Alignment, & : Char, Char -> Int32) : Int32
      matrix = StateMatrix.new(alignment)
      postorder = tree.postorder
      rows = leaf_rows(tree, alignment)
      states = matrix.universe
      inf = Int32::MAX // 4
      total = 0
      alignment.length.times do |site|
        costs = Hash(Bio::Tree::Node, Array(Int32)).new(initial_capacity: postorder.size)
        postorder.each do |node|
          kids = tree.children(node)
          if kids.empty?
            set = matrix.state(rows[node], site)
            costs[node] = states.map_with_index { |_, k| set.bit(k) == 1 ? 0 : inf }
          else
            costs[node] = states.map_with_index do |from, _|
              kids.sum do |kid|
                kc = costs[kid]
                states.each_with_index.min_of { |(to, k)| kc[k] + (from == to ? 0 : yield(from, to)) }
              end
            end
          end
        end
        total += costs[tree.root].min
      end
      total
    end

    # A tree built by stepwise addition (unrooted, no branch lengths): the
    # first three rows are joined at a root of three children, and each next
    # row (in order, or in the order of *order*, a list of row names) is
    # attached to the branch where the score is lowest, the first such
    # branch in preorder among equals. Two rows give a root with two
    # children. Branch lengths are not estimated.
    #
    # Raises `ArgumentError` for fewer than two rows, or if *order* is not a
    # permutation of the row names.
    def self.stepwise(alignment : Bio::Alignment, order : Array(String)? = nil) : Bio::Tree
      names = order || alignment.names
      raise ArgumentError.new("Parsimony needs at least two rows") if names.size < 2
      unless names.sort == alignment.names.sort
        raise ArgumentError.new("The order must name every row exactly once")
      end
      nodes = names.map { |name| Bio::Tree::Node.new(name) }
      root = Bio::Tree::Node.new
      edges = nodes.first(3).map { |node| Bio::Tree::Edge.new(root, node) }
      tree = Bio::Tree.new(root, edges, rooted: false)
      nodes.skip(3).each do |node|
        best = nil.as(Bio::Tree?)
        best_score = Int32::MAX
        tree.edges.each_with_index do |edge, at|
          middle = Bio::Tree::Node.new
          list = tree.edges.to_a.map_with_index do |e, k|
            k == at ? Bio::Tree::Edge.new(edge.parent, middle) : e
          end
          list << Bio::Tree::Edge.new(middle, edge.child)
          list << Bio::Tree::Edge.new(middle, node)
          candidate = Bio::Tree.new(root, list, rooted: false)
          s = score(candidate, alignment)
          if s < best_score
            best_score = s
            best = candidate
          end
        end
        tree = best.not_nil!
      end
      tree
    end

    # Stepwise addition followed by `NNI.search`: the tree and its score.
    def self.search(alignment : Bio::Alignment, order : Array(String)? = nil) : {Bio::Tree, Int32}
      NNI.search(stepwise(alignment, order), alignment)
    end

    private def self.leaf_rows(tree : Bio::Tree, alignment : Bio::Alignment) : Hash(Bio::Tree::Node, Int32)
      rows = Hash(Bio::Tree::Node, Int32).new
      seen = Set(String).new
      tree.leaves.each do |leaf|
        name = leaf.name || raise ArgumentError.new("Every leaf needs a name")
        raise ArgumentError.new("Leaf name #{name.inspect} is repeated") unless seen.add?(name)
        row = alignment.names.index(name) || raise ArgumentError.new("Leaf #{name.inspect} is not an alignment row")
        rows[leaf] = row
      end
      if seen.size != alignment.size
        raise ArgumentError.new("The tree has #{seen.size} leaves but the alignment #{alignment.size} rows")
      end
      rows
    end

    # Per-row state sets as bit masks.
    private class StateMatrix
      getter universe : Array(Char)
      @nucleotide : Bool
      @rows : Array(String)
      @all : UInt32

      def initialize(alignment : Bio::Alignment)
        @rows = alignment.map { |row| row.seq.ljust(alignment.length, '-') }
        letters = @rows.flat_map(&.chars).reject { |c| alignment.gap?(c) }.map(&.upcase)
        @nucleotide = alignment.alphabet.try(&.nucleotide?) || (alignment.alphabet.nil? && letters.all? { |c| "ACGTUNRYKMSWBDHV".includes?(c) })
        @universe = @nucleotide ? ['A', 'C', 'G', 'T'] : ('A'..'Z').to_a
        @all = (1_u32 << @universe.size) &- 1
        @gaps = alignment
      end

      def state(row : Int32, site : Int32) : UInt32
        char = @rows[row][site]
        return @all if @gaps.gap?(char)
        c = char.upcase
        @nucleotide ? nucleotide(c) : protein(c)
      end

      private def nucleotide(c : Char) : UInt32
        case c
        when 'A'      then 1_u32
        when 'C'      then 2_u32
        when 'G'      then 4_u32
        when 'T', 'U' then 8_u32
        when 'R'      then 5_u32
        when 'Y'      then 10_u32
        when 'K'      then 12_u32
        when 'M'      then 3_u32
        when 'S'      then 6_u32
        when 'W'      then 9_u32
        when 'B'      then 14_u32
        when 'D'      then 13_u32
        when 'H'      then 11_u32
        when 'V'      then 7_u32
        else               @all
        end
      end

      private def protein(c : Char) : UInt32
        case c
        when 'B'      then bit('D') | bit('N')
        when 'Z'      then bit('E') | bit('Q')
        when 'J'      then bit('I') | bit('L')
        when 'X', '?' then @all
        when 'A'..'Z' then bit(c)
        else               @all
        end
      end

      private def bit(c : Char) : UInt32
        1_u32 << (c.ord - 'A'.ord)
      end

      # Hartigan's rule for a node with several children.
      def combine(sets : Array(UInt32)) : {UInt32, Int32}
        best = 0
        result = 0_u32
        @universe.size.times do |k|
          count = sets.count { |s| s.bit(k) == 1 }
          if count > best
            best = count
            result = 1_u32 << k
          elsif count == best
            result |= 1_u32 << k
          end
        end
        {result, sets.size - best}
      end
    end
  end

  # Nearest-neighbor interchange on unrooted trees.
  module NNI
    # Every tree one interchange away. The tree is first unrooted
    # (`Tree#unroot`), so a root of two children is not an edge of its own.
    # For each internal node *c* below a node *p* (an edge *p–c*), the first
    # other child of *p* is swapped with each child of *c* in turn, with the
    # branches that carry the subtrees (lengths, support, annotations)
    # staying with them. For a fully resolved tree this gives both
    # rearrangements of each internal edge, `2(n − 3)` trees for `n` leaves;
    # a polytomy gets one swap per child. The trees come in preorder of *c*.
    # Distinct internal edges give distinct trees.
    def self.neighbors(tree : Bio::Tree) : Array(Bio::Tree)
      base = tree.unroot
      result = [] of Bio::Tree
      list = base.edges.to_a
      base.edges.each do |edge|
        c = edge.child
        next if base.leaf?(c)
        p = edge.parent
        sibling = base.child_edges(p).find { |e| !e.child.same?(c) } || next
        base.child_edges(c).each do |inner|
          swapped = list.map do |e|
            if e.child.same?(sibling.child)
              Bio::Tree::Edge.new(c, e.child, e.distance)
            elsif e.child.same?(inner.child)
              Bio::Tree::Edge.new(p, e.child, e.distance)
            else
              e
            end
          end
          result << Bio::Tree.new(base.root, swapped, root_distance: base.root_distance, rooted: base.rooted)
        end
      end
      result
    end

    # Hill climbing on the parsimony score: take the best neighbor (the first
    # among equals) while it lowers the score, and stop when none does. Returns
    # the tree and its score. A local optimum, not a guarantee of the best
    # tree.
    def self.search(tree : Bio::Tree, alignment : Bio::Alignment) : {Bio::Tree, Int32}
      current = tree.unroot
      best = Parsimony.score(current, alignment)
      loop do
        improved = nil.as({Bio::Tree, Int32}?)
        neighbors(current).each do |candidate|
          s = Parsimony.score(candidate, alignment)
          improved = {candidate, s} if s < best && (improved.nil? || s < improved[1])
        end
        break unless improved
        current, best = improved
      end
      {current, best}
    end
  end
end
