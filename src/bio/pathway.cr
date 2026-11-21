require "./read_only"

module Bio
  # A binary relation: an edge from one node to another with a value, such as
  # a weight or an interaction type.
  #
  # ```
  # a = Bio::Relation.new("glucose", "g6p", 1)
  # b = Bio::Relation.new("g6p", "glucose", 1)
  # a.from     # => "glucose"
  # a.relation # => 1
  # a == b     # => true
  # ```
  #
  # As in BioRuby, `==` and `hash` ignore direction: two relations are equal
  # when they join the same two nodes, either way round, with equal values, so
  # `uniq` keeps one of each pair. `<=>` compares the values only, for sorting
  # by weight, and fails to compile for values that cannot be compared.
  struct Relation(N, W)
    # The first node.
    getter from : N
    # The second node.
    getter to : N
    # The value of the edge.
    getter edge : W

    def initialize(@from : N, @to : N, @edge : W)
    end

    # The two nodes, `{from, to}`.
    def node : {N, N}
      {@from, @to}
    end

    # The value of the edge; the same as `#edge`.
    def relation : W
      @edge
    end

    # Returns `true` if *other* joins the same two nodes, in either
    # direction, with an equal value.
    def ==(other : self) : Bool
      return false unless @edge == other.edge
      (@from == other.from && @to == other.to) || (@from == other.to && @to == other.from)
    end

    # The same for the relation and its reverse.
    def hash(hasher)
      low, high = {@from.hash, @to.hash}.minmax
      hasher = low.hash(hasher)
      hasher = high.hash(hasher)
      @edge.hash(hasher)
    end

    # Compares the values of the edges.
    def <=>(other : self)
      @edge <=> other.edge
    end

    def to_s(io : IO) : Nil
      io << @from << " -> " << @to << " (" << @edge << ')'
    end
  end

  # A graph of `Bio::Relation`s between nodes of type `N`, with edge values of
  # type `W`, and the graph algorithms of BioRuby's `Bio::Pathway`.
  #
  # ```
  # graph = Bio::Pathway.new([
  #   Bio::Relation.new("a", "b", 1),
  #   Bio::Relation.new("a", "c", 5),
  #   Bio::Relation.new("b", "c", 3),
  # ])
  # graph.nodes                       # => ["a", "b", "c"]
  # graph.neighbors("a")              # => ["b", "c"]
  # graph.bfs_shortest_path("a", "c") # => {1, ["a", "c"]}
  # distances, predecessors = graph.dijkstra("a")
  # distances                           # => {"a" => 0, "b" => 1, "c" => 4}
  # predecessors["c"]                   # => "b"
  # graph.kruskal.relations.map(&.to_s) # => ["a -> b (1)", "b -> c (3)"]
  # ```
  #
  # ## Contract
  #
  # * A `Pathway` is immutable. `#with_relation`, `#without_relation`,
  #   `#to_undirected`, `#to_directed`, `#subgraph`, and `#kruskal` return a
  #   new graph.
  # * Nodes are kept in the order they are first seen: the extra *nodes* given
  #   to `.new` first, then each relation's `from` and `to`. Each node's
  #   neighbors keep the order of their relations. Every result that lists
  #   nodes or edges, and every traversal, follows these orders, so results
  #   are the same on every run. Pass the nodes in the order you want, or
  #   pass *order* to `#to_matrix`, to fix it.
  # * A directed graph has one edge from `from` to `to` per relation; an
  #   undirected one also has the edge back. A later relation between the same
  #   nodes replaces the value of an earlier one.
  # * Methods that take a node raise `KeyError` for a node not in the graph.
  # * The shortest-path and spanning-tree methods need numeric values (`W`
  #   with `+`, `<`, and `zero`); calling them on other values fails to
  #   compile.
  #
  # ## Differences from BioRuby
  #
  # * The graph is immutable: `append` and `delete` become `#with_relation`
  #   and `#without_relation`, `directed`/`undirected` become `#to_directed` and
  #   `#to_undirected`, and there is no `clear_relations!`.
  # * `nodes` and `edges` are counts in BioRuby; here `#nodes` lists the nodes
  #   and `#node_count`/`#edge_count` count them. An undirected edge counts
  #   once (BioRuby counts both directions).
  # * The node order comes from the relations; there is no mutable `index` or
  #   `label` hash. `#to_matrix` takes an *order*, and `#subgraph` takes the
  #   nodes to keep (BioRuby's `subgraph` without arguments used `label`).
  # * `#to_matrix` returns rows (`Array(Array)`) instead of a Ruby `Matrix`.
  # * `#dijkstra`, `#bellman_ford`, and `#floyd_warshall` leave unreachable
  #   nodes out (or `nil` in the matrix) instead of giving `Infinity`;
  #   `#dijkstra` raises `ArgumentError` for a negative value, which BioRuby
  #   silently mishandles; `#bellman_ford` returns `nil` instead of `false`
  #   for a negative cycle.
  # * `#depth_first_search` returns every classified edge as a `{from, to}`
  #   pair; BioRuby kept one back, cross, and forward edge per node in a hash.
  # * `#cliquishness` is `nil` for a node with fewer than two neighbors,
  #   where it is undefined (BioRuby: `0.0` or `ZeroDivisionError`).
  # * `#cliques` lists the maximal cliques; BioRuby's `clique` and
  #   `common_subgraph` raise `NotImplementedError`.
  # * `#kruskal` keeps every node, so a disconnected graph gives a spanning
  #   forest, and keeps whether the graph is directed.
  class Pathway(N, W)
    @nodes : Array(N)
    @index : Hash(N, Int32)
    # Out-edges of each node by index: `{neighbor index, value}`, in order.
    @adjacency : Array(Array({Int32, W}))
    @undirected : Bool

    # Builds a graph from *relations*, which is directed unless *undirected*.
    # *nodes* adds nodes, which may have no edges, ahead of those of the
    # relations.
    def initialize(relations : Enumerable(Relation(N, W)), *, undirected : Bool = false,
                   nodes : Enumerable(N) = [] of N)
      @undirected = undirected
      @nodes = [] of N
      @index = {} of N => Int32
      @adjacency = [] of Array({Int32, W})
      nodes.each { |node| add_node(node) }
      relations.each { |relation| add_edge(relation.from, relation.to, relation.edge) }
    end

    # Returns `true` unless the graph is undirected.
    def directed? : Bool
      !@undirected
    end

    # Returns `true` if every edge also goes back.
    def undirected? : Bool
      @undirected
    end

    # The nodes, in order.
    def nodes : Array(N)
      @nodes.dup
    end

    # The number of nodes.
    def node_count : Int32
      @nodes.size
    end

    # The number of edges. An undirected edge counts once.
    def edge_count : Int32
      relations.size
    end

    # Returns `true` if *node* is in the graph.
    def includes?(node : N) : Bool
      @index.has_key?(node)
    end

    # The nodes that *node* has an edge to, in order. Raises `KeyError` for a
    # node not in the graph.
    def neighbors(node : N) : Array(N)
      @adjacency[index_of(node)].map { |(to, _)| @nodes[to] }
    end

    # The value of the edge from *from* to *to*, or `nil` if there is none.
    def edge?(from : N, to : N) : W?
      a = @index[from]? || return
      b = @index[to]? || return
      @adjacency[a].each { |(to_index, value)| return value if to_index == b }
      nil
    end

    # One relation per edge, by node order and then neighbor order. An
    # undirected edge is given once, in the direction it was first seen.
    def relations : Array(Relation(N, W))
      list = [] of Relation(N, W)
      seen = Set({Int32, Int32}).new if @undirected
      @adjacency.each_with_index do |edges, from|
        edges.each do |(to, value)|
          if seen
            next if seen.includes?({to, from})
            seen << {from, to}
          end
          list << Relation.new(@nodes[from], @nodes[to], value)
        end
      end
      list
    end

    # Returns a new graph with *relation* added (replacing the value of an
    # edge between the same nodes).
    def with_relation(relation : Relation(N, W)) : Pathway(N, W)
      Pathway(N, W).new(relations + [relation], undirected: @undirected, nodes: @nodes)
    end

    # Returns a new graph without the edges between the two nodes of
    # *relation* that have its value, in either direction (BioRuby's
    # `delete`). The nodes are kept.
    def without_relation(relation : Relation(N, W)) : Pathway(N, W)
      kept = relations.reject do |other|
        other == relation
      end
      Pathway(N, W).new(kept, undirected: @undirected, nodes: @nodes)
    end

    # Returns an undirected copy: every edge also goes back.
    def to_undirected : Pathway(N, W)
      Pathway(N, W).new(relations, undirected: true, nodes: @nodes)
    end

    # Returns a directed copy. An undirected edge becomes an edge each way.
    def to_directed : Pathway(N, W)
      list = [] of Relation(N, W)
      @adjacency.each_with_index do |edges, from|
        edges.each { |(to, value)| list << Relation.new(@nodes[from], @nodes[to], value) }
      end
      Pathway(N, W).new(list, nodes: @nodes)
    end

    # The adjacency matrix: row *i* and column *j* hold the value of the edge
    # from `order[i]` to `order[j]`, or *default* if there is none. The
    # diagonal holds *diagonal* where there is no self-loop, if given.
    #
    # *order* lists the nodes for the rows and columns; nodes it leaves out
    # follow in graph order. Raises `KeyError` for a node not in the graph.
    def to_matrix(default : T, diagonal : T? = nil, order : Enumerable(N) = @nodes) : Array(Array(W | T)) forall T
      positions, _ = matrix_order(order)
      size = @nodes.size
      matrix = Array.new(size) { |i| Array(W | T).new(size) { |j| i == j && !diagonal.nil? ? diagonal.as(T) : default } }
      @adjacency.each_with_index do |edges, from|
        edges.each { |(to, value)| matrix[positions[from]][positions[to]] = value }
      end
      matrix
    end

    # `#to_matrix` as text, headed by a comment naming the nodes:
    #
    # ```text
    # [# a, b
    #  [0, 1],
    #  [0, 0]
    # ]
    # ```
    def dump_matrix(default : T, diagonal : T? = nil, order : Enumerable(N) = @nodes) : String forall T
      _, sorted = matrix_order(order)
      matrix = to_matrix(default, diagonal, order)
      String.build do |io|
        io << "[# "
        sorted.join(io, ", ")
        io << '\n'
        matrix.each_with_index do |row, i|
          io << ' '
          row.inspect(io)
          io << (i < matrix.size - 1 ? ",\n" : "\n")
        end
        io << ']'
      end
    end

    # The adjacency list as text: one line per node, `node => neighbor
    # (value), ...`, in graph order.
    def dump_list : String
      String.build do |io|
        @adjacency.each_with_index do |edges, from|
          io << @nodes[from] << " => "
          edges.each_with_index do |(to, value), i|
            io << ", " if i > 0
            io << @nodes[to] << " (" << value << ')'
          end
          io << '\n'
        end
      end
    end

    # The graph of *nodes* and the edges between them. Nodes not in this graph
    # are ignored; the nodes keep this graph's order, and nodes without edges
    # are kept.
    def subgraph(nodes : Enumerable(N)) : Pathway(N, W)
      keep = Set(Int32).new
      nodes.each { |node| @index[node]?.try { |i| keep << i } }
      kept_nodes = [] of N
      list = [] of Relation(N, W)
      @nodes.each_with_index { |node, i| kept_nodes << node if keep.includes?(i) }
      relations.each do |relation|
        list << relation if keep.includes?(@index[relation.from]) && keep.includes?(@index[relation.to])
      end
      Pathway(N, W).new(list, undirected: @undirected, nodes: kept_nodes)
    end

    # The clustering coefficient of *node*: the edges among its neighbors
    # divided by the most there could be. In a directed graph the neighbors
    # are the nodes it has an edge to, and an edge each way counts twice.
    # `nil` for a node with fewer than two neighbors.
    def cliquishness(node : N) : Float64?
      around = neighbors(node).uniq.reject(node)
      count = around.size
      return if count < 2
      sub = subgraph(around)
      links = sub.relations.count { |relation| relation.from != relation.to }
      possible = count * (count - 1)
      @undirected ? 2.0 * links / possible : links.to_f / possible
    end

    # The maximal cliques: the sets of nodes that are all joined to each other
    # and are not part of a larger such set, ignoring the direction of edges
    # and self-loops. Each clique lists its nodes in graph order, and the
    # cliques are sorted by those orders. A node without edges is a clique of
    # one.
    #
    # Uses the Bron–Kerbosch algorithm with pivoting (Bron and Kerbosch,
    # Commun. ACM 16:575, 1973; Tomita et al., Theor. Comput. Sci. 363:28,
    # 2006). The number of maximal cliques can grow exponentially with the
    # graph.
    def cliques : Array(Array(N))
      links = Array.new(@nodes.size) { Set(Int32).new }
      @adjacency.each_with_index do |edges, from|
        edges.each do |(to, _)|
          next if to == from
          links[from] << to
          links[to] << from
        end
      end
      found = [] of Array(Int32)
      return [] of Array(N) if @nodes.empty?
      bron_kerbosch([] of Int32, (0...@nodes.size).to_set, Set(Int32).new, links, found)
      found.each(&.sort!)
      found.sort!
      found.map { |clique| clique.map { |i| @nodes[i] } }
    end

    # The degree histogram: how many nodes have each number of out-edges,
    # by degree.
    def small_world : Hash(Int32, Int32)
      counts = Hash(Int32, Int32).new(0)
      @adjacency.each { |edges| counts[edges.size] += 1 }
      counts.to_a.sort!.to_h
    end

    # Breadth-first search from *root*: the number of edges to each node it
    # reaches, and each one's predecessor (`nil` for *root*), in the order
    # they are reached.
    #
    # ```
    # graph = Bio::Pathway.new([Bio::Relation.new(1, 2, true), Bio::Relation.new(2, 3, true)])
    # graph.bfs(1) # => {{1 => 0, 2 => 1, 3 => 2}, {1 => nil, 2 => 1, 3 => 2}}
    # ```
    def breadth_first_search(root : N) : {Hash(N, Int32), Hash(N, N?)}
      start = index_of(root)
      distance = {start => 0}
      predecessor = {start => -1}
      queue = Deque{start}
      while from = queue.shift?
        @adjacency[from].each do |(to, _)|
          next if distance.has_key?(to)
          distance[to] = distance[from] + 1
          predecessor[to] = from
          queue << to
        end
      end
      {named(distance), predecessor.to_h { |node, pred| {@nodes[node], pred < 0 ? nil : @nodes[pred]} }}
    end

    # :ditto:
    def bfs(root : N) : {Hash(N, Int32), Hash(N, N?)}
      breadth_first_search(root)
    end

    # The fewest edges from *from* to *to* and a path with that many, from
    # `#breadth_first_search`; `nil` if *to* cannot be reached.
    def bfs_shortest_path(from : N, to : N) : {Int32, Array(N)}?
      index_of(to)
      distance, predecessor = breadth_first_search(from)
      steps = distance[to]? || return
      path = [to]
      node = to
      until (previous = predecessor[node]).nil?
        path.unshift(previous)
        node = previous
      end
      {steps, path}
    end

    # Depth-first search over every node, in graph order, visiting neighbors
    # in order. Returns each node's discovery and finish times (from 1) and
    # the edges by kind, as `{from, to}` pairs in the order they are met:
    # tree edges (to a new node), back edges (to a node still open, which
    # makes a cycle), forward edges (to a descendant already finished), and
    # cross edges (to any other finished node).
    def depth_first_search : NamedTuple(timestamps: Hash(N, {Int32, Int32}), tree_edges: Array({N, N}),
      back_edges: Array({N, N}), cross_edges: Array({N, N}), forward_edges: Array({N, N}))
      size = @nodes.size
      discovered = Array(Int32).new(size, 0)
      finished = Array(Int32).new(size, 0)
      tree, back, cross, forward = Array({N, N}).new, Array({N, N}).new, Array({N, N}).new, Array({N, N}).new
      clock = 0
      # Each frame is a node and the position of its next neighbor.
      stack = [] of {Int32, Int32}
      size.times do |start|
        next if discovered[start] > 0
        discovered[start] = (clock += 1)
        stack << {start, 0}
        until stack.empty?
          from, position = stack.last
          edges = @adjacency[from]
          if position == edges.size
            finished[from] = (clock += 1)
            stack.pop
            next
          end
          stack[-1] = {from, position + 1}
          to = edges[position][0]
          pair = {@nodes[from], @nodes[to]}
          if discovered[to] == 0
            tree << pair
            discovered[to] = (clock += 1)
            stack << {to, 0}
          elsif finished[to] == 0
            back << pair
          elsif discovered[from] < discovered[to]
            forward << pair
          else
            cross << pair
          end
        end
      end
      timestamps = Hash(N, {Int32, Int32}).new
      size.times { |i| timestamps[@nodes[i]] = {discovered[i], finished[i]} }
      {timestamps: timestamps, tree_edges: tree, back_edges: back, cross_edges: cross, forward_edges: forward}
    end

    # :ditto:
    def dfs
      depth_first_search
    end

    # The nodes by decreasing `#depth_first_search` finish time: a
    # topological order if the graph has no cycle. Edges that close a cycle,
    # including self-loops, are ignored, as in BioRuby.
    def dfs_topological_sort : Array(N)
      depth_first_search[:timestamps].to_a.sort_by! { |(_, times)| -times[1] }.map(&.[0])
    end

    # Dijkstra's algorithm: the least total value of a path from *root* to
    # each node it reaches, and each one's predecessor on such a path (`nil`
    # for *root*). Ties go to the node reached first.
    #
    # Raises `ArgumentError` if an edge has a negative value; use
    # `#bellman_ford` for those.
    def dijkstra(root : N) : {Hash(N, W), Hash(N, N?)}
      start = index_of(root)
      @adjacency.each do |edges|
        edges.each do |(_, value)|
          raise ArgumentError.new("Dijkstra's algorithm needs non-negative values, not #{value}") if value < W.zero
        end
      end
      distance = {start => W.zero}
      predecessor = {start => -1}
      done = Set(Int32).new
      # A binary heap of {distance, sequence, node}; the sequence breaks ties
      # by the order nodes were reached. Stale entries are skipped.
      heap = [{W.zero, 0, start}]
      sequence = 0
      until heap.empty?
        cost, _, from = heap_pop(heap)
        next if done.includes?(from)
        done << from
        @adjacency[from].each do |(to, value)|
          next if done.includes?(to)
          candidate = cost + value
          known = distance[to]?
          if known.nil? || candidate < known
            distance[to] = candidate
            predecessor[to] = from
            sequence += 1
            heap_push(heap, {candidate, sequence, to})
          end
        end
      end
      {named(distance), named_predecessors(predecessor)}
    end

    # The Bellman–Ford algorithm: like `#dijkstra`, but values may be
    # negative. Returns `nil` if a cycle of negative total value can be
    # reached from *root*, since paths through it have no least value.
    def bellman_ford(root : N) : {Hash(N, W), Hash(N, N?)}?
      start = index_of(root)
      distance = {start => W.zero}
      predecessor = {start => -1}
      (@nodes.size - 1).times do
        changed = false
        @adjacency.each_with_index do |edges, from|
          cost = distance[from]? || next
          edges.each do |(to, value)|
            known = distance[to]?
            if known.nil? || cost + value < known
              distance[to] = cost + value
              predecessor[to] = from
              changed = true
            end
          end
        end
        break unless changed
      end
      @adjacency.each_with_index do |edges, from|
        cost = distance[from]? || next
        edges.each do |(to, value)|
          return if cost + value < distance[to]
        end
      end
      {named(distance), named_predecessors(predecessor)}
    end

    # The Floyd–Warshall algorithm: the least total value of a path between
    # every pair of nodes, as rows in node order (see *order* in
    # `#to_matrix`). `nil` means no path; the diagonal is zero unless a
    # negative cycle passes through the node.
    def floyd_warshall(order : Enumerable(N) = @nodes) : Array(Array(W?))
      positions, _ = matrix_order(order)
      size = @nodes.size
      d = Array.new(size) { |i| Array(W?).new(size) { |j| i == j ? W.zero : nil } }
      @adjacency.each_with_index do |edges, from|
        edges.each do |(to, value)|
          i, j = positions[from], positions[to]
          current = d[i][j]
          d[i][j] = value if current.nil? || value < current
        end
      end
      size.times do |k|
        size.times do |i|
          ik = d[i][k] || next
          size.times do |j|
            kj = d[k][j] || next
            current = d[i][j]
            d[i][j] = ik + kj if current.nil? || ik + kj < current
          end
        end
      end
      d
    end

    # :ditto:
    def floyd(order : Enumerable(N) = @nodes) : Array(Array(W?))
      floyd_warshall(order)
    end

    # Kruskal's algorithm: a minimum spanning forest, ignoring the direction
    # of edges. Edges are taken by increasing value, ties in `#relations`
    # order, and the result keeps every node and whether the graph is
    # directed.
    def kruskal : Pathway(N, W)
      parent = Array.new(@nodes.size) { |i| i }
      chosen = [] of Relation(N, W)
      ranked = relations.map_with_index { |relation, i| {relation, i} }
      ranked.sort! { |(a, i), (b, j)| (a.edge <=> b.edge).try { |order| order.zero? ? i <=> j : order } || i <=> j }
      ranked.each do |(relation, _)|
        a = find_root(parent, @index[relation.from])
        b = find_root(parent, @index[relation.to])
        next if a == b
        parent[b] = a
        chosen << relation
      end
      Pathway(N, W).new(chosen, undirected: @undirected, nodes: @nodes)
    end

    def to_s(io : IO) : Nil
      io << (@undirected ? "#<Bio::Pathway undirected " : "#<Bio::Pathway directed ")
      io << @nodes.size << " nodes, " << edge_count << " edges>"
    end

    def inspect(io : IO) : Nil
      to_s(io)
    end

    private def add_node(node : N) : Int32
      @index.put_if_absent(node) do
        @nodes << node
        @adjacency << [] of {Int32, W}
        @nodes.size - 1
      end
    end

    private def add_edge(from : N, to : N, value : W) : Nil
      a = add_node(from)
      b = add_node(to)
      set_edge(a, b, value)
      set_edge(b, a, value) if @undirected
    end

    private def set_edge(a : Int32, b : Int32, value : W) : Nil
      edges = @adjacency[a]
      if position = edges.index { |(to, _)| to == b }
        edges[position] = {b, value}
      else
        edges << {b, value}
      end
    end

    private def index_of(node : N) : Int32
      @index[node]? || raise KeyError.new("Node not in the graph: #{node.inspect}")
    end

    # Matrix position of each node index, and the nodes in matrix order.
    private def matrix_order(order : Enumerable(N)) : {Array(Int32), Array(N)}
      sorted = [] of Int32
      placed = Set(Int32).new
      order.each do |node|
        i = index_of(node)
        sorted << i if placed.add?(i)
      end
      @nodes.size.times { |i| sorted << i if placed.add?(i) }
      positions = Array(Int32).new(@nodes.size, 0)
      sorted.each_with_index { |i, position| positions[i] = position }
      {positions, sorted.map { |i| @nodes[i] }}
    end

    private def named(values : Hash(Int32, V)) : Hash(N, V) forall V
      values.to_h { |i, value| {@nodes[i], value} }
    end

    private def named_predecessors(predecessor : Hash(Int32, Int32)) : Hash(N, N?)
      predecessor.to_h { |i, pred| {@nodes[i], pred < 0 ? nil : @nodes[pred]} }
    end

    private def find_root(parent : Array(Int32), i : Int32) : Int32
      while parent[i] != i
        parent[i] = parent[parent[i]]
        i = parent[i]
      end
      i
    end

    private def bron_kerbosch(clique : Array(Int32), candidates : Set(Int32), excluded : Set(Int32),
                              links : Array(Set(Int32)), found : Array(Array(Int32))) : Nil
      if candidates.empty?
        found << clique.dup if excluded.empty?
        return
      end
      # The pivot with the most candidate neighbors; ties go to the lowest index.
      pivot = (candidates | excluded).min_by { |node| {-(links[node] & candidates).size, node} }
      (candidates - links[pivot]).to_a.sort!.each do |v|
        clique << v
        bron_kerbosch(clique, candidates & links[v], excluded & links[v], links, found)
        clique.pop
        candidates.delete(v)
        excluded << v
      end
    end

    private def heap_push(heap : Array({W, Int32, Int32}), item : {W, Int32, Int32}) : Nil
      heap << item
      child = heap.size - 1
      while child > 0
        parent = (child - 1) // 2
        break unless heap_less?(heap[child], heap[parent])
        heap.swap(child, parent)
        child = parent
      end
    end

    private def heap_pop(heap : Array({W, Int32, Int32})) : {W, Int32, Int32}
      top = heap[0]
      last = heap.pop
      unless heap.empty?
        heap[0] = last
        parent = 0
        loop do
          smallest = parent
          {2 * parent + 1, 2 * parent + 2}.each do |child|
            smallest = child if child < heap.size && heap_less?(heap[child], heap[smallest])
          end
          break if smallest == parent
          heap.swap(parent, smallest)
          parent = smallest
        end
      end
      top
    end

    private def heap_less?(a : {W, Int32, Int32}, b : {W, Int32, Int32}) : Bool
      a[0] < b[0] || (a[0] == b[0] && a[1] < b[1])
    end
  end
end
