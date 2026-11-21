require "../spec_helper"

# BioRuby's test_pathway.rb cases restated on original graphs, then boundary
# cases. Expected values for the shared behaviour were checked against
# BioRuby 2.0.6 on the same graphs.

# An original graph of eleven nodes with unit values:
#
#   hxk -> pgi -> pfk -> ald -> tpi
#    ^      |             |      |
#    |      v             v      v
#   pyk <- eno <- pgm <- pgk <- gap        fba -> ald
private UNIT_EDGES = [
  {"hxk", "pgi"}, {"pgi", "pfk"}, {"pfk", "ald"}, {"ald", "tpi"}, {"ald", "gap"}, {"tpi", "gap"},
  {"gap", "pgk"}, {"pgk", "pgm"}, {"pgm", "eno"}, {"eno", "pyk"}, {"pyk", "hxk"}, {"pgi", "eno"},
  {"fba", "ald"},
]

private def unit_graph(undirected : Bool = false) : Bio::Pathway(String, Int32)
  Bio::Pathway.new(UNIT_EDGES.map { |(from, to)| Bio::Relation.new(from, to, 1) }, undirected: undirected)
end

# s -4-> m, s -2-> p, p -1-> m, m -5-> t, p -8-> t
private def weighted_graph : Bio::Pathway(String, Int32)
  Bio::Pathway.new([
    Bio::Relation.new("s", "m", 4), Bio::Relation.new("s", "p", 2), Bio::Relation.new("p", "m", 1),
    Bio::Relation.new("m", "t", 5), Bio::Relation.new("p", "t", 8),
  ])
end

# Two triangles sharing node 30, and a tail: 10-20-30, 30-40-50, 50-60.
private def triangles : Bio::Pathway(Int32, Int32)
  Bio::Pathway.new([{10, 20}, {10, 30}, {20, 30}, {30, 40}, {40, 50}, {30, 50}, {50, 60}].map { |(a, b)|
    Bio::Relation.new(a, b, 1)
  }, undirected: true)
end

describe Bio::Relation do
  describe "BioRuby's TestRelation cases" do
    forward = Bio::Relation.new("atp", "adp", 1)
    reverse = Bio::Relation.new("adp", "atp", 1)
    other_value = Bio::Relation.new("adp", "atp", 2)
    same = Bio::Relation.new("atp", "adp", 1)

    it "compares nodes in either direction and the value" do
      (forward == reverse).should be_true
      (forward == other_value).should be_false
      (forward == same).should be_true
      (other_value == reverse).should be_false
      forward.hash.should eq(reverse.hash)
    end

    it "keeps one of each pair with uniq" do
      unique = [forward, reverse, other_value, same].uniq
      unique.size.should eq(2)
      (unique[0] == forward).should be_true
      (unique[1] == other_value).should be_true
    end
  end

  it "gives its nodes and value, and sorts by value" do
    relation = Bio::Relation.new("a", "b", 3.5)
    relation.node.should eq({"a", "b"})
    relation.relation.should eq(3.5)
    relation.to_s.should eq("a -> b (3.5)")
    [Bio::Relation.new("x", "y", 9), Bio::Relation.new("y", "z", 2)].sort.map(&.edge).should eq([2, 9])
  end
end

describe Bio::Pathway do
  describe "BioRuby's TestMyGraph#test_cliquishness case" do
    it "gives each node's clustering coefficient" do
      graph = triangles
      graph.cliquishness(10).should eq(1.0)
      graph.cliquishness(30).not_nil!.should be_close(1 / 3, 1e-12)
      graph.cliquishness(40).should eq(1.0)
      graph.cliquishness(50).not_nil!.should be_close(1 / 3, 1e-12)
    end

    it "is nil for a node with one neighbor, where it is undefined" do
      triangles.cliquishness(60).should be_nil
    end
  end

  describe "BioRuby's TestSampleGraph cases" do
    it "builds the adjacency matrix in node order (test_to_matrix)" do
      graph = unit_graph
      graph.nodes.should eq(%w[hxk pgi pfk ald tpi gap pgk pgm eno pyk fba])
      matrix = graph.to_matrix(0)
      matrix.size.should eq(11)
      matrix[1].should eq([0, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0])
      matrix[10].should eq([0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0])
      matrix.sum(&.sum).should eq(13)
    end

    it "builds the matrix in a given order (test_to_matrix_fixed_index)" do
      graph = unit_graph
      order = %w[fba ald gap tpi pgk pgm eno pyk hxk pgi pfk]
      matrix = graph.to_matrix(0, order: order)
      order.each_with_index do |from, i|
        order.each_with_index do |to, j|
          matrix[i][j].should eq(UNIT_EDGES.includes?({from, to}) ? 1 : 0)
        end
      end
    end

    it "dumps the matrix (test_dump_matrix)" do
      unit_graph.dump_matrix(0).should eq(<<-TEXT)
        [# hxk, pgi, pfk, ald, tpi, gap, pgk, pgm, eno, pyk, fba
         [0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0],
         [0, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0],
         [0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0],
         [0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0],
         [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0],
         [0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0],
         [0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0],
         [0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0],
         [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0],
         [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
         [0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0]
        ]
        TEXT
    end

    it "dumps the adjacency list (test_dump_list)" do
      unit_graph.dump_list.should eq(<<-TEXT)
        hxk => pgi (1)
        pgi => pfk (1), eno (1)
        pfk => ald (1)
        ald => tpi (1), gap (1)
        tpi => gap (1)
        gap => pgk (1)
        pgk => pgm (1)
        pgm => eno (1)
        eno => pyk (1)
        pyk => hxk (1)
        fba => ald (1)

        TEXT
    end

    it "extracts a subgraph by a list of nodes (test_extract_subgraph_by_list)" do
      lines = ["hxk => ", "ald => tpi (1), gap (1)", "tpi => gap (1)", "gap => pgk (1)", "pgk => "]
      unit_graph.subgraph(%w[ald tpi gap pgk hxk]).dump_list.should eq(lines.join('\n') + '\n')
    end

    it "keeps disconnected nodes in a subgraph (test_extract_subgraph_retains_disconnected_nodes)" do
      unit_graph.subgraph(%w[hxk tpi pgm fba]).node_count.should eq(4)
    end

    it "gives cliquishness on the undirected graph (test_undirected_cliquishness)" do
      graph = unit_graph.to_undirected
      graph.cliquishness("ald").not_nil!.should be_close(1 / 6, 1e-12)
      graph.cliquishness("gap").not_nil!.should be_close(1 / 3, 1e-12)
      graph.cliquishness("pgi").should eq(0.0)
      graph.cliquishness("tpi").should eq(1.0)
    end

    it "gives the out-degree histogram (test_small_world_aka_node_degree_histogram)" do
      unit_graph.small_world.should eq({1 => 9, 2 => 2})
    end

    it "searches breadth first (test_breadth_first_search)" do
      distance, predecessor = unit_graph.breadth_first_search("pgi")
      distance.should eq({
        "pgi" => 0, "pfk" => 1, "eno" => 1, "ald" => 2, "pyk" => 2, "tpi" => 3, "gap" => 3, "hxk" => 3,
        "pgk" => 4, "pgm" => 5,
      })
      predecessor.should eq({
        "pgi" => nil, "pfk" => "pgi", "eno" => "pgi", "ald" => "pfk", "pyk" => "eno", "tpi" => "ald",
        "gap" => "ald", "hxk" => "pyk", "pgk" => "gap", "pgm" => "pgk",
      })
      unit_graph.bfs("pgi").should eq({distance, predecessor})
    end

    it "finds the shortest path by steps (test_bfs_shortest_path)" do
      unit_graph.bfs_shortest_path("pfk", "hxk").should eq({7, %w[pfk ald gap pgk pgm eno pyk hxk]})
    end

    it "keeps false nodes when reconstructing a shortest path" do
      graph = Bio::Pathway.new([Bio::Relation.new(false, true, 1)])
      graph.bfs_shortest_path(false, true).should eq({1, [false, true]})
      graph.bfs_shortest_path(false, false).should eq({0, [false]})
      graph.bfs_shortest_path(true, false).should be_nil
    end

    it "searches depth first and classifies edges (test_depth_first_search)" do
      result = unit_graph.depth_first_search
      result[:timestamps].should eq({
        "hxk" => {1, 20}, "pgi" => {2, 19}, "pfk" => {3, 18}, "ald" => {4, 17}, "tpi" => {5, 16},
        "gap" => {6, 15}, "pgk" => {7, 14}, "pgm" => {8, 13}, "eno" => {9, 12}, "pyk" => {10, 11},
        "fba" => {21, 22},
      })
      result[:tree_edges].should eq([
        {"hxk", "pgi"}, {"pgi", "pfk"}, {"pfk", "ald"}, {"ald", "tpi"}, {"tpi", "gap"}, {"gap", "pgk"},
        {"pgk", "pgm"}, {"pgm", "eno"}, {"eno", "pyk"},
      ])
      result[:back_edges].should eq([{"pyk", "hxk"}])
      result[:cross_edges].should eq([{"fba", "ald"}])
      result[:forward_edges].should eq([{"ald", "gap"}, {"pgi", "eno"}])
      unit_graph.dfs.should eq(result)
    end

    it "finds least-value paths with Dijkstra's algorithm (test_dijkstra)" do
      distance, predecessor = unit_graph.dijkstra("pgi")
      distance.should eq({
        "pgi" => 0, "pfk" => 1, "eno" => 1, "ald" => 2, "pyk" => 2, "tpi" => 3, "gap" => 3, "hxk" => 3,
        "pgk" => 4, "pgm" => 5,
      })
      distance.has_key?("fba").should be_false
      predecessor["hxk"].should eq("pyk")
      predecessor["gap"].should eq("ald")
      predecessor["pgi"].should be_nil
    end

    it "finds least-value paths with Bellman–Ford (test_bellman_ford)" do
      distance, predecessor = unit_graph.bellman_ford("pgi").not_nil!
      distance.should eq(unit_graph.dijkstra("pgi")[0])
      predecessor.should eq(unit_graph.dijkstra("pgi")[1])
    end
  end

  describe "BioRuby's TestTopologicalSort case" do
    it "sorts a DAG so every edge points forward, ignoring a self-loop" do
      steps = [
        {"thaw", "lyse"}, {"lyse", "spin"}, {"spin", "wash"}, {"buffer", "lyse"}, {"buffer", "wash"},
        {"wash", "elute"}, {"label", "label"}, {"column", "wash"}, {"column", "elute"}, {"elute", "store"},
      ]
      sorted = Bio::Pathway.new(steps.map { |(a, b)| Bio::Relation.new(a, b, true) }).dfs_topological_sort
      sorted.sort.should eq(%w[buffer column elute label lyse spin store thaw wash])
      steps.each do |(from, to)|
        next if from == to
        (sorted.index!(from) < sorted.index!(to)).should be_true
      end
    end
  end

  describe "BioRuby's TestWeightedGraph cases" do
    it "follows the cheaper detour with Dijkstra's algorithm" do
      distance, predecessor = weighted_graph.dijkstra("s")
      distance.should eq({"s" => 0, "p" => 2, "m" => 3, "t" => 8})
      predecessor.should eq({"s" => nil, "p" => "s", "m" => "p", "t" => "m"})
    end

    it "handles negative values with Bellman–Ford" do
      graph = weighted_graph
        .with_relation(Bio::Relation.new("t", "q", -3))
        .with_relation(Bio::Relation.new("p", "q", 1))
      distance, predecessor = graph.bellman_ford("s").not_nil!
      distance.should eq({"s" => 0, "m" => 3, "p" => 2, "t" => 8, "q" => 3})
      predecessor.should eq({"s" => nil, "m" => "p", "p" => "s", "t" => "m", "q" => "p"})
    end
  end

  describe "boundary cases" do
    it "infers its types, and lists nodes, counts, neighbors, and edges" do
      graph = weighted_graph
      graph.should be_a(Bio::Pathway(String, Int32))
      graph.directed?.should be_true
      graph.nodes.should eq(%w[s m p t])
      graph.node_count.should eq(4)
      graph.edge_count.should eq(5)
      graph.neighbors("p").should eq(%w[m t])
      graph.edge?("p", "m").should eq(1)
      graph.edge?("m", "p").should be_nil
      graph.edge?("s", "nowhere").should be_nil
      graph.includes?("t").should be_true
      graph.to_s.should eq("#<Bio::Pathway directed 4 nodes, 5 edges>")
    end

    it "raises KeyError for a node not in the graph" do
      graph = weighted_graph
      expect_raises(KeyError, /nowhere/) { graph.neighbors("nowhere") }
      expect_raises(KeyError) { graph.bfs("nowhere") }
      expect_raises(KeyError) { graph.bfs_shortest_path("s", "nowhere") }
      expect_raises(KeyError) { graph.dijkstra("nowhere") }
      expect_raises(KeyError) { graph.bellman_ford("nowhere") }
      expect_raises(KeyError) { graph.to_matrix(0, order: ["nowhere"]) }
    end

    it "keeps extra nodes without edges, first" do
      graph = Bio::Pathway.new([Bio::Relation.new("a", "b", 1)], nodes: ["lonely", "b"])
      graph.nodes.should eq(%w[lonely b a])
      graph.neighbors("lonely").should be_empty
      graph.bfs("lonely").should eq({ {"lonely" => 0}, {"lonely" => nil} })
    end

    it "replaces the value of a repeated edge" do
      graph = Bio::Pathway.new([Bio::Relation.new("a", "b", 1), Bio::Relation.new("a", "b", 7)])
      graph.edge_count.should eq(1)
      graph.edge?("a", "b").should eq(7)
    end

    it "is immutable: with_relation and without_relation return new graphs" do
      graph = weighted_graph
      added = graph.with_relation(Bio::Relation.new("t", "s", 1))
      removed = graph.without_relation(Bio::Relation.new("t", "m", 5))
      graph.edge_count.should eq(5)
      added.edge_count.should eq(6)
      removed.edge_count.should eq(4)
      removed.nodes.should eq(graph.nodes)
      graph.without_relation(Bio::Relation.new("m", "t", 6)).edge_count.should eq(5)
    end

    it "converts between directed and undirected" do
      undirected = weighted_graph.to_undirected
      undirected.undirected?.should be_true
      undirected.edge_count.should eq(5)
      undirected.neighbors("m").should eq(%w[s t p])
      undirected.edge?("m", "s").should eq(4)
      directed = undirected.to_directed
      directed.edge_count.should eq(10)
      directed.edge?("t", "p").should eq(8)
    end

    it "gives undirected relations once and an undirected matrix symmetric" do
      graph = Bio::Pathway.new([Bio::Relation.new("a", "b", 2), Bio::Relation.new("b", "a", 3)], undirected: true)
      graph.relations.map(&.to_s).should eq(["a -> b (3)"])
      graph.to_matrix(0).should eq([[0, 3], [3, 0]])
    end

    it "puts a diagonal value where there is no self-loop" do
      graph = Bio::Pathway.new([Bio::Relation.new("a", "a", 5), Bio::Relation.new("a", "b", 1)])
      graph.to_matrix(-1, diagonal: 0).should eq([[5, 1], [-1, 0]])
      graph.dump_matrix(0, order: ["b"]).should eq("[# b, a\n [0, 0],\n [1, 5]\n]")
    end

    it "returns nil for an unreachable node in bfs_shortest_path" do
      unit_graph.bfs_shortest_path("pgi", "fba").should be_nil
      unit_graph.bfs_shortest_path("pgi", "pgi").should eq({0, ["pgi"]})
    end

    it "raises for negative values in Dijkstra's algorithm" do
      graph = weighted_graph.with_relation(Bio::Relation.new("t", "q", -1))
      expect_raises(ArgumentError, /non-negative/) { graph.dijkstra("s") }
    end

    it "returns nil from Bellman–Ford for a reachable negative cycle only" do
      cycle = weighted_graph
        .with_relation(Bio::Relation.new("t", "q", -3))
        .with_relation(Bio::Relation.new("q", "p", -8))
      cycle.bellman_ford("s").should be_nil
      unreachable = Bio::Pathway.new([Bio::Relation.new("a", "b", 1), Bio::Relation.new("x", "y", -2),
                                      Bio::Relation.new("y", "x", -2)])
      unreachable.bellman_ford("a").should eq({ {"a" => 0, "b" => 1}, {"a" => nil, "b" => "a"} })
    end

    it "gives all-pairs least values with Floyd–Warshall" do
      graph = weighted_graph
      graph.floyd_warshall.should eq([
        [0, 3, 2, 8],
        [nil, 0, nil, 5],
        [nil, 1, 0, 6],
        [nil, nil, nil, 0],
      ])
      graph.floyd(order: %w[t s]).should eq([
        [0, nil, nil, nil],
        [8, 0, 3, 2],
        [5, nil, 0, nil],
        [6, nil, 1, 0],
      ])
      unit_graph.floyd_warshall[2].should eq([7, 8, 0, 1, 2, 2, 3, 4, 5, 6, nil])
      Bio::Pathway.new([Bio::Relation.new(1, 2, -1), Bio::Relation.new(2, 1, -1)]).floyd_warshall[0][0].not_nil!.should be < 0
    end

    it "finds a minimum spanning tree with Kruskal's algorithm" do
      graph = Bio::Pathway.new([
        Bio::Relation.new("a", "b", 4), Bio::Relation.new("b", "c", 2), Bio::Relation.new("a", "c", 3),
        Bio::Relation.new("c", "d", 7), Bio::Relation.new("b", "d", 6),
      ], undirected: true)
      tree = graph.kruskal
      tree.relations.map(&.to_s).should eq(["a -> c (3)", "b -> c (2)", "b -> d (6)"])
      tree.undirected?.should be_true
      tree.nodes.should eq(graph.nodes)
    end

    it "gives a spanning forest of a directed or disconnected graph, ties in relation order" do
      graph = weighted_graph
        .with_relation(Bio::Relation.new("t", "q", -3))
        .with_relation(Bio::Relation.new("q", "p", -2))
        .with_relation(Bio::Relation.new("x", "y", 1))
      forest = graph.kruskal
      forest.relations.map(&.to_s).should eq(["s -> p (2)", "p -> m (1)", "t -> q (-3)", "q -> p (-2)", "x -> y (1)"])
      forest.directed?.should be_true
      forest.edge_count.should eq(graph.node_count - 2)
      Bio::Pathway.new([Bio::Relation.new("u", "v", 1), Bio::Relation.new("v", "u", 1)]).kruskal.edge_count.should eq(1)
    end

    it "lists maximal cliques, ignoring direction and self-loops" do
      triangles.cliques.should eq([[10, 20, 30], [30, 40, 50], [50, 60]])
      unit_graph.cliques.should eq([
        %w[hxk pgi], %w[hxk pyk], %w[pgi pfk], %w[pgi eno], %w[pfk ald], %w[ald tpi gap], %w[ald fba],
        %w[gap pgk], %w[pgk pgm], %w[pgm eno], %w[eno pyk],
      ])
      looped = Bio::Pathway.new([Bio::Relation.new("a", "a", 1), Bio::Relation.new("b", "c", 1)], nodes: ["z"])
      looped.cliques.should eq([["z"], ["a"], %w[b c]])
      complete = Bio::Pathway.new((1..5).to_a.each_combination(2).map { |(a, b)| Bio::Relation.new(a, b, 0) }.to_a)
      complete.cliques.should eq([[1, 2, 3, 4, 5]])
      Bio::Pathway.new([] of Bio::Relation(String, Int32)).cliques.should be_empty
    end

    it "gives directed cliquishness from out-neighbors" do
      graph = Bio::Pathway.new([
        Bio::Relation.new("hub", "x", 1), Bio::Relation.new("hub", "y", 1), Bio::Relation.new("hub", "z", 1),
        Bio::Relation.new("x", "y", 1), Bio::Relation.new("y", "x", 1), Bio::Relation.new("y", "z", 1),
      ])
      graph.cliquishness("hub").not_nil!.should be_close(3 / 6, 1e-12)
      graph.cliquishness("z").should be_nil
    end

    it "classifies a cross edge between finished subtrees" do
      graph = Bio::Pathway.new([Bio::Relation.new("r", "a", 1), Bio::Relation.new("r", "b", 1),
                                Bio::Relation.new("b", "a", 1)])
      result = graph.dfs
      result[:cross_edges].should eq([{"b", "a"}])
      result[:forward_edges].should be_empty
      graph.dfs_topological_sort.should eq(%w[r b a])
    end

    it "searches a long chain without deep recursion" do
      graph = Bio::Pathway.new((0...200_000).map { |i| Bio::Relation.new(i, i + 1, 1) })
      graph.dfs[:timestamps][200_000].should eq({200_001, 200_002})
      graph.dijkstra(0)[0][200_000].should eq(200_000)
    end

    it "works with floating-point values" do
      graph = Bio::Pathway.new([Bio::Relation.new(:a, :b, 0.5), Bio::Relation.new(:b, :c, 0.25),
                                Bio::Relation.new(:a, :c, 1.0)])
      graph.dijkstra(:a)[0].should eq({:a => 0.0, :b => 0.5, :c => 0.75})
      graph.kruskal.edge_count.should eq(2)
    end
  end
end
