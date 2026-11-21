require "./distance"

module Bio::Phylo
  # Distance-based tree construction.
  module Construct
    # UPGMA (Sokal and Michener 1958): average linkage on a distance matrix.
    # The closest pair (the lowest first, then second, index among ties) is
    # joined; a joined node's height is half the distance; the new
    # distance to another cluster is the size-weighted mean. The result is
    # rooted (`rooted: true`) and ultrametric: every leaf is at the same
    # distance from the root. The first of a joined pair is the first child.
    #
    # Raises `ArgumentError` for fewer than two taxa.
    def self.upgma(matrix : DistanceMatrix) : Bio::Tree
      n = matrix.size
      raise ArgumentError.new("UPGMA needs at least two taxa") if n < 2
      nodes = matrix.names.map { |name| Bio::Tree::Node.new(name) }
      heights = Array(Float64).new(n, 0.0)
      sizes = Array(Int32).new(n, 1)
      d = matrix.values.map(&.dup)
      edges = [] of Bio::Tree::Edge
      while nodes.size > 1
        bi, bj, best = closest(d)
        parent = Bio::Tree::Node.new
        height = best / 2.0
        edges << Bio::Tree::Edge.new(parent, nodes[bi], height - heights[bi])
        edges << Bio::Tree::Edge.new(parent, nodes[bj], height - heights[bj])
        size = sizes[bi] + sizes[bj]
        row = d.size.times.map do |k|
          k == bi || k == bj ? 0.0 : (d[bi][k] * sizes[bi] + d[bj][k] * sizes[bj]) / size
        end.to_a
        # Replace bi by the join, drop bj.
        d.each_with_index { |r, k| r[bi] = row[k] }
        d[bi] = row.dup
        d[bi][bi] = 0.0
        d.delete_at(bj)
        d.each { |r| r.delete_at(bj) }
        nodes[bi] = parent
        heights[bi] = height
        sizes[bi] = size
        nodes.delete_at(bj)
        heights.delete_at(bj)
        sizes.delete_at(bj)
      end
      from_edges(nodes[0], edges, true)
    end

    # Neighbor joining (Saitou and Nei 1987, with the Studier–Keppler 1988
    # form of the criterion). Each step joins the pair minimizing
    # `Q(i,j) = (r−2)·d(i,j) − R(i) − R(j)` (lowest first, then second, index
    # among ties) and gives them branch lengths
    # `d(i,j)/2 + (R(i)−R(j))/(2(r−2))` and the complement. Negative lengths
    # are **kept**, as the algorithm gives them. The result is unrooted
    # (`rooted: false`) with a root of three children (two taxa give a root
    # with two; the single branch is split evenly).
    #
    # Raises `ArgumentError` for fewer than two taxa.
    def self.neighbor_joining(matrix : DistanceMatrix) : Bio::Tree
      n = matrix.size
      raise ArgumentError.new("Neighbor joining needs at least two taxa") if n < 2
      nodes = matrix.names.map { |name| Bio::Tree::Node.new(name) }
      d = matrix.values.map(&.dup)
      edges = [] of Bio::Tree::Edge
      while nodes.size > 3
        r = nodes.size
        sums = d.map(&.sum)
        bi = 0
        bj = 1
        best = Float64::INFINITY
        r.times do |i|
          ((i + 1)...r).each do |j|
            q = (r - 2) * d[i][j] - sums[i] - sums[j]
            if q < best
              best = q
              bi = i
              bj = j
            end
          end
        end
        li = d[bi][bj] / 2.0 + (sums[bi] - sums[bj]) / (2.0 * (r - 2))
        lj = d[bi][bj] - li
        parent = Bio::Tree::Node.new
        edges << Bio::Tree::Edge.new(parent, nodes[bi], li)
        edges << Bio::Tree::Edge.new(parent, nodes[bj], lj)
        row = (0...r).map { |k| k == bi || k == bj ? 0.0 : (d[bi][k] + d[bj][k] - d[bi][bj]) / 2.0 }
        d.each_with_index { |x, k| x[bi] = row[k] }
        d[bi] = row.dup
        d[bi][bi] = 0.0
        d.delete_at(bj)
        d.each { |x| x.delete_at(bj) }
        nodes[bi] = parent
        nodes.delete_at(bj)
      end
      root = Bio::Tree::Node.new
      if nodes.size == 3
        a = (d[0][1] + d[0][2] - d[1][2]) / 2.0
        b = (d[0][1] + d[1][2] - d[0][2]) / 2.0
        c = (d[0][2] + d[1][2] - d[0][1]) / 2.0
        edges << Bio::Tree::Edge.new(root, nodes[0], a)
        edges << Bio::Tree::Edge.new(root, nodes[1], b)
        edges << Bio::Tree::Edge.new(root, nodes[2], c)
      else
        edges << Bio::Tree::Edge.new(root, nodes[0], d[0][1] / 2.0)
        edges << Bio::Tree::Edge.new(root, nodes[1], d[0][1] / 2.0)
      end
      from_edges(root, edges, false)
    end

    private def self.closest(d : Array(Array(Float64))) : {Int32, Int32, Float64}
      best = Float64::INFINITY
      bi = 0
      bj = 1
      d.size.times do |i|
        ((i + 1)...d.size).each do |j|
          if d[i][j] < best
            best = d[i][j]
            bi = i
            bj = j
          end
        end
      end
      {bi, bj, best}
    end

    # Edges were collected children-first; Tree.new takes any order but
    # children must keep sibling order, which is the order they were added.
    private def self.from_edges(root, edges, rooted) : Bio::Tree
      by_parent = edges.group_by(&.parent)
      ordered = [] of Bio::Tree::Edge
      stack = [root]
      while node = stack.pop?
        kids = by_parent[node]? || next
        ordered.concat(kids)
        kids.reverse_each { |e| stack << e.child }
      end
      Bio::Tree.new(root, ordered, rooted: rooted)
    end
  end
end
