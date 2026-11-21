require "../alignment"
require "../tree"
require "./edit"
require "./consensus"

module Bio::Phylo
  # Felsenstein's (1985) nonparametric bootstrap for alignment columns.
  #
  # ```
  # tree = Bio::Phylo::Bootstrap.tree(alignment, 100, Random.new(1)) do |replicate|
  #   Bio::Phylo::Construct.neighbor_joining(Bio::Phylo::JukesCantor.new.matrix(replicate))
  # end
  # tree.nodes.compact_map(&.support) # percentages, 0-100
  # ```
  #
  # **Support.** The support of an internal node of the reference tree is the
  # percentage (0–100) of replicate trees that contain its clade (*rooted*) or
  # split (not rooted); a clade in none gets `0.0`. Leaves and the root have no
  # support (`nil`), and a node that has a single child, or a root with two
  # children whose two branches are one split, gets the count of the
  # clade it spans. Replicates must have the same leaf names as the reference
  # (`ArgumentError` otherwise). By default clades are used when the
  # reference is marked rooted (`Tree#rooted == true`) and splits otherwise, so
  # an unrooted neighbor-joining tree is compared by splits.
  #
  # The columns drawn depend only on *random*, so a seeded `Random` gives the
  # same replicates on every run.
  module Bootstrap
    # One replicate: as many columns as the alignment has, drawn with
    # replacement. Rows keep their names; shorter rows read as gaps past
    # their end. Raises `ArgumentError` for an alignment with no columns.
    def self.resample(alignment : Bio::Alignment, random : Random = Random.new) : Bio::Alignment
      length = alignment.length
      raise ArgumentError.new("Cannot resample an alignment with no columns") if length == 0
      columns = Array(Int32).new(length) { random.rand(length) }
      gap = alignment.gap_char.to_s
      rows = alignment.map do |row|
        padded = row.size < length ? row.seq + gap * (length - row.size) : row.seq
        Bio::Alignment::Row.new(row.name, String.build { |io| columns.each { |c| io << padded[c] } })
      end
      alignment.copy_with(rows)
    end

    # The tree for each of *count* replicates of *alignment*.
    #
    # Raises `ArgumentError` for a *count* below 1.
    def self.replicates(alignment : Bio::Alignment, count : Int32, random : Random = Random.new,
                        & : Bio::Alignment -> Bio::Tree) : Array(Bio::Tree)
      raise ArgumentError.new("The number of replicates must be at least 1, not #{count}") if count < 1
      Array(Bio::Tree).new(count) { yield resample(alignment, random) }
    end

    # The reference tree built by the block from *alignment*, with bootstrap
    # support from *count* replicates built by the same block.
    def self.tree(alignment : Bio::Alignment, count : Int32, random : Random = Random.new,
                  rooted : Bool? = nil, & : Bio::Alignment -> Bio::Tree) : Bio::Tree
      reference = yield alignment
      trees = replicates(alignment, count, random) { |replicate| yield replicate }
      support(reference, trees, rooted: rooted)
    end

    # *reference* with each internal node's support set from *trees* (see
    # `Bootstrap`). The result is a copy; other fields are kept. Raises
    # `ArgumentError` for no trees, unnamed or repeated leaves, or different
    # leaves.
    def self.support(reference : Bio::Tree, trees : Enumerable(Bio::Tree), *, rooted : Bool? = nil) : Bio::Tree
      list = trees.to_a
      raise ArgumentError.new("No replicate trees given") if list.empty?
      by_clade = rooted.nil? ? reference.rooted == true : rooted
      collection = Consensus::Collection.new([reference] + list, by_clade)
      index = Hash(String, Int32).new
      collection.names.each_with_index { |name, i| index[name] = i }
      counts = Hash(Array(Int32), Int32).new(0)
      list.each do |tree|
        Consensus::Collection.keys_of(tree, index, by_clade).each_key { |key| counts[key] += 1 }
      end
      n = index.size
      copies = Hash(Bio::Tree::Node, Bio::Tree::Node).new
      reference.edges.each do |edge|
        node = edge.child
        next if reference.leaf?(node)
        set = reference.leaves(node).map { |leaf| index[leaf.name.not_nil!] }.sort!
        set = (0...n).to_a - set if !by_clade && set.includes?(0)
        copies[node] = node.with_support(100.0 * counts[set] / list.size)
      end
      edges = reference.edges.map do |edge|
        Bio::Tree::Edge.new(copies[edge.parent]? || edge.parent, copies[edge.child]? || edge.child, edge.distance)
      end
      Bio::Tree.new(reference.root, edges, root_distance: reference.root_distance, rooted: reference.rooted)
    end
  end
end
