require "../spec_helper"

# Every ontology below is invented; the layouts follow the OBO 1.4 syntax
# specification and the way GO, SO, ChEBI, and HPO use it.
private ORGANELLES = <<-OBO
  format-version: 1.4
  data-version: releases/test
  default-namespace: cellular_component
  ontology: test
  subsetdef: goslim_test "Test slim"

  [Term]
  id: T:0001
  name: cell part
  namespace: cellular_component
  def: "A part of a cell." [TEST:def]

  [Term]
  id: T:0002
  name: organelle
  is_a: T:0001 ! cell part
  synonym: "cell organelle" EXACT [TEST:syn]
  synonym: "organelles" RELATED plural []

  [Term]
  id: T:0003
  name: mitochondrion
  alt_id: T:0099
  is_a: T:0002 {source="x"} ! organelle
  relationship: part_of T:0005 ! cell
  relationship: regulates T:0006
  xref: TEST:mito "Mito page"

  [Term]
  id: T:0004
  name: membrane
  is_a: T:0001

  [Term]
  id: T:0005
  name: cell

  [Term]
  id: T:0006
  name: process
  namespace: biological_process

  [Term]
  id: T:0007
  name: obsolete thing
  is_obsolete: true
  replaced_by: T:0003
  consider: T:0004

  [Term]
  id: T:0008
  name: obsolete with edge
  is_obsolete: true
  is_a: T:0002

  [Term]
  id: T:0009
  name: points at obsolete
  is_a: T:0007
  is_a: T:0002

  [Typedef]
  id: part_of
  name: part of
  is_transitive: true
  inverse_of: has_part

  [Typedef]
  id: regulates
  name: regulates
  domain: T:0006

  [Typedef]
  id: positively_regulates
  is_a: regulates
  is_a: some_other

  [Typedef]
  id: some_other
  OBO

describe Bio::Ontology::Graph do
  graph = Bio::Ontology::Graph.parse(ORGANELLES)

  describe "terms" do
    it "reads term fields, the default namespace, and alternate IDs" do
      mito = graph["T:0003"]
      mito.name.should eq("mitochondrion")
      mito.namespace.should eq("cellular_component")
      graph["T:0006"].namespace.should eq("biological_process")
      mito.is_a.should eq(["T:0002"])
      mito.relationships.should eq([{"part_of", "T:0005"}, {"regulates", "T:0006"}])
      mito.xrefs.should eq(["TEST:mito"])
      graph["T:0099"].should be(mito)
      graph["T:0002"].synonyms.map(&.scope).should eq(["EXACT", "RELATED"])
      graph.header.data_version.should eq("releases/test")
    end

    it "keeps terms in file order and reports unknown IDs" do
      graph.terms.map(&.id).first(3).should eq(["T:0001", "T:0002", "T:0003"])
      graph["T:nope"]?.should be_nil
      expect_raises(KeyError) { graph["T:nope"] }
      expect_raises(KeyError) { graph.ancestors("T:nope") }
      graph.includes?("T:0099").should be_true
    end

    it "finds terms by name and synonym, ignoring case and honouring scope" do
      graph.find_by_name("Mitochondrion").map(&.id).should eq(["T:0003"])
      graph.find_by_synonym("CELL ORGANELLE").map(&.id).should eq(["T:0002"])
      graph.find_by_synonym("cell organelle", scope: "exact").map(&.id).should eq(["T:0002"])
      graph.find_by_synonym("cell organelle", scope: "BROAD").should be_empty
      graph.find_by_name("nothing").should be_empty
    end
  end

  describe "triples" do
    it "lists is_a and relationship lines in file order" do
      graph.triples_of("T:0003").map { |triple| {triple.predicate, triple.object} }.should eq(
        [{"is_a", "T:0002"}, {"part_of", "T:0005"}, {"regulates", "T:0006"}])
      graph.triples_of("T:0003", "part_of").size.should eq(1)
      graph.triples.first.should eq(Bio::Ontology::Triple.new("T:0002", "is_a", "T:0001"))
    end

    it "lists triples whose object is undefined as dangling" do
      onto = Bio::Ontology::Graph.parse("[Term]\nid: A:1\nis_a: A:404\nrelationship: part_of A:1\n")
      onto.dangling.map(&.object).should eq(["A:404"])
      onto.ancestors("A:1").map(&.id).should be_empty
    end
  end

  describe "typedefs" do
    it "reads relation properties" do
      part_of = graph.relation_type?("part_of") || raise "no part_of"
      part_of.transitive?.should be_true
      part_of.symmetric?.should be_false
      part_of.inverse_of.should eq(["has_part"])
      graph.relation_type?("regulates").try(&.domain).should eq(["T:0006"])
      graph.relation_types.map(&.id).should eq(["part_of", "regulates", "positively_regulates", "some_other"])
      graph.relation_type?("is_a").should be_nil
    end
  end

  describe "traversal" do
    it "returns ancestors nearest first, once each" do
      graph.ancestors("T:0003").map(&.id).should eq(["T:0002", "T:0005", "T:0006", "T:0001"])
      graph.ancestors("T:0003", include_self: true).first.id.should eq("T:0003")
    end

    it "limits the relations followed" do
      graph.ancestors("T:0003", via: ["is_a"]).map(&.id).should eq(["T:0002", "T:0001"])
      graph.ancestors("T:0003", via: ["part_of"]).map(&.id).should eq(["T:0005"])
      graph.ancestors("T:0003", via: ["is_a", "part_of"]).map(&.id).should eq(["T:0002", "T:0005", "T:0001"])
      graph.ancestors("T:0003", via: ["nothing"]).should be_empty
    end

    it "limits depth" do
      graph.ancestors("T:0003", max_depth: 1).map(&.id).should eq(["T:0002", "T:0005", "T:0006"])
      graph.ancestors("T:0003", max_depth: 0).should be_empty
    end

    it "returns descendants, children, and parents" do
      graph.descendants("T:0001").map(&.id).should eq(["T:0002", "T:0004", "T:0003", "T:0009"])
      graph.descendants("T:0001", via: ["is_a"]).map(&.id).should eq(["T:0002", "T:0004", "T:0003", "T:0009"])
      graph.descendants("T:0005", via: ["part_of"]).map(&.id).should eq(["T:0003"])
      graph.children("T:0002").map(&.id).should eq(["T:0003", "T:0009"])
      graph.parents("T:0003", via: ["is_a"]).map(&.id).should eq(["T:0002"])
      graph.parents("T:0001").should be_empty
    end

    it "treats sub-relations as the relation they refine" do
      onto = Bio::Ontology::Graph.parse(ORGANELLES + "\n\n[Term]\nid: T:0010\nrelationship: positively_regulates T:0006\n")
      onto.ancestors("T:0010", via: ["regulates"]).map(&.id).should eq(["T:0006"])
      onto.ancestors("T:0010", via: ["regulates"], subproperties: false).should be_empty
      onto.ancestors("T:0010", via: ["some_other"]).map(&.id).should eq(["T:0006"])
      onto.ancestors("T:0010", via: ["positively_regulates"]).map(&.id).should eq(["T:0006"])
    end

    it "answers ancestor and distance questions" do
      graph.ancestor?("T:0001", of: "T:0003").should be_true
      graph.ancestor?("T:0003", of: "T:0001").should be_false
      graph.ancestor?("T:0003", of: "T:0003").should be_false
      graph.ancestor?("T:0001", of: "T:0099").should be_true
      graph.distance("T:0003", "T:0001").should eq(2)
      graph.distance("T:0003", "T:0003").should eq(0)
      graph.distance("T:0001", "T:0003").should be_nil
      graph.common_ancestors("T:0003", "T:0004").map(&.id).should eq(["T:0001"])
      graph.common_ancestors("T:0003", "T:0002").map(&.id).should eq(["T:0002", "T:0001"])
    end

    it "finds roots and leaves among active terms" do
      graph.roots.map(&.id).should eq(["T:0001", "T:0005", "T:0006"])
      graph.leaves.map(&.id).should eq(["T:0003", "T:0004", "T:0009"])
    end
  end

  describe "obsolete terms" do
    it "keeps them but does not reach them" do
      graph["T:0007"].obsolete?.should be_true
      graph.terms.count(&.obsolete?).should eq(2)
      graph.active_terms.size.should eq(graph.terms.size - 2)
      graph.parents("T:0009").map(&.id).should eq(["T:0002"])
      graph.parents("T:0009", include_obsolete: true).map(&.id).should eq(["T:0007", "T:0002"])
      graph.descendants("T:0002").map(&.id).should_not contain("T:0008")
      graph.ancestors("T:0008").should be_empty
      graph.ancestors("T:0008", include_obsolete: true).map(&.id).should eq(["T:0002", "T:0001"])
    end

    it "follows replaced_by" do
      graph.replacement("T:0007").try(&.id).should eq("T:0003")
      graph.replacement("T:0003").try(&.id).should eq("T:0003")
      graph.replacement("T:0008").should be_nil
      graph["T:0007"].consider.should eq(["T:0004"])
    end

    it "does not loop on a replaced_by cycle" do
      onto = Bio::Ontology::Graph.parse("[Term]\nid: A:1\nis_obsolete: true\nreplaced_by: A:2\n\n[Term]\nid: A:2\nis_obsolete: true\nreplaced_by: A:1\n")
      onto.replacement("A:1").should be_nil
    end
  end

  describe "cycles" do
    it "terminates on cycles and reports them" do
      onto = Bio::Ontology::Graph.parse(<<-OBO)
        [Term]
        id: C:1
        is_a: C:2

        [Term]
        id: C:2
        relationship: part_of C:3

        [Term]
        id: C:3
        is_a: C:1

        [Term]
        id: C:4
        is_a: C:3

        [Term]
        id: C:5
        is_a: C:5

        [Term]
        id: C:6
        OBO
      onto.ancestors("C:4").map(&.id).should eq(["C:3", "C:1", "C:2"])
      onto.ancestors("C:1").map(&.id).should eq(["C:2", "C:3"])
      onto.ancestors("C:1", include_self: true).map(&.id).should eq(["C:1", "C:2", "C:3"])
      onto.descendants("C:1").map(&.id).should eq(["C:3", "C:2", "C:4"])
      onto.ancestor?("C:1", of: "C:1").should be_true
      onto.ancestor?("C:6", of: "C:6").should be_false
      onto.ancestor?("C:5", of: "C:5").should be_true
      onto.cycles.map(&.map(&.id)).should eq([["C:1", "C:2", "C:3"], ["C:5"]])
      onto.cycles(via: ["is_a"]).map(&.map(&.id)).should eq([["C:5"]])
      onto.roots.map(&.id).should eq(["C:6"])
    end

    it "finds none in an acyclic graph" do
      graph.cycles.should be_empty
    end

    it "does not overflow the stack on a long chain or a long ring" do
      n = 20_000
      chain = String.build do |io|
        n.times { |i| io << "[Term]\nid: L:#{i}\n" << (i + 1 < n ? "is_a: L:#{i + 1}\n" : "") << "\n" }
      end
      onto = Bio::Ontology::Graph.parse(chain)
      onto.ancestors("L:0").size.should eq(n - 1)
      onto.distance("L:0", "L:#{n - 1}").should eq(n - 1)
      onto.cycles.should be_empty
      ring = chain + "[Term]\nid: L:#{n}\nis_a: L:0\n\n[Term]\nid: L:#{n - 1}x\n"
      ringed = Bio::Ontology::Graph.parse(ring.sub("id: L:#{n - 1}\n", "id: L:#{n - 1}\nis_a: L:#{n}\n"))
      ringed.cycles.size.should eq(1)
      ringed.cycles.first.size.should eq(n + 1)
    end
  end

  describe "malformed and unusual input" do
    it "raises on a duplicate or missing ID in strict mode" do
      error = expect_raises(Bio::ParseError, /defined twice/) do
        Bio::Ontology::Graph.parse("[Term]\nid: A:1\n\n[Term]\nid: A:1\n")
      end
      error.line_number.should eq(4)
      error.entry_id.should eq("A:1")
      expect_raises(Bio::ParseError, /without an id/) { Bio::Ontology::Graph.parse("[Term]\nname: x\n") }
      expect_raises(Bio::ParseError, /Typedef r defined twice/) do
        Bio::Ontology::Graph.parse("[Typedef]\nid: r\n\n[Typedef]\nid: r\n")
      end
    end

    it "skips them and warns in lenient mode, keeping the first" do
      onto = Bio::Ontology::Graph.parse("[Term]\nid: A:1\nname: first\n\n[Term]\nid: A:1\nname: second\n\n[Term]\nname: x\n",
        strict: false)
      onto["A:1"].name.should eq("first")
      onto.terms.size.should eq(1)
      onto.warnings.size.should eq(2)
      onto.warnings.first.should contain("line 5")
    end

    it "lets a real ID win over an alt_id and ignores instances" do
      onto = Bio::Ontology::Graph.parse("[Term]\nid: A:1\nalt_id: A:2\n\n[Term]\nid: A:2\n\n[Instance]\nid: I:1\n")
      onto["A:2"].id.should eq("A:2")
      onto["I:1"]?.should be_nil
    end

    it "reads an empty ontology" do
      onto = Bio::Ontology::Graph.parse("format-version: 1.2\n")
      onto.terms.should be_empty
      onto.roots.should be_empty
      onto.cycles.should be_empty
    end

    it "reports syntax errors with the OBO reader's context" do
      expect_raises(Bio::ParseError, /Expected "tag: value"/) { Bio::Ontology::Graph.parse("[Term]\ngarbage\n") }
    end

    it "builds the same graph twice from the same text" do
      a = Bio::Ontology::Graph.parse(ORGANELLES)
      b = Bio::Ontology::Graph.parse(ORGANELLES)
      a.ancestors("T:0003").map(&.id).should eq(b.ancestors("T:0003").map(&.id))
      a.triples.should eq(b.triples)
    end

    it "reads from an IO and from a parsed document" do
      Bio::Ontology::Graph.parse(IO::Memory.new(ORGANELLES)).terms.size.should eq(graph.terms.size)
      Bio::Ontology::Graph.from_obo(Bio::GO::OBO.parse(ORGANELLES)).terms.size.should eq(graph.terms.size)
    end
  end

  describe "ontology styles" do
    it "handles Sequence Ontology style part_of and derives_from" do
      onto = Bio::Ontology::Graph.parse(<<-OBO)
        format-version: 1.2
        default-namespace: sequence

        [Term]
        id: SOX:1
        name: gene_like
        synonym: "locus" EXACT []

        [Term]
        id: SOX:2
        name: transcript_like
        is_a: SOX:3
        relationship: part_of SOX:1
        relationship: derives_from SOX:1 {cardinality="1"}

        [Term]
        id: SOX:3
        name: region_like

        [Typedef]
        id: part_of
        is_transitive: true
        OBO
      onto.ancestors("SOX:2", via: ["part_of"]).map(&.id).should eq(["SOX:1"])
      onto.ancestors("SOX:2").map(&.id).should eq(["SOX:3", "SOX:1"])
      onto["SOX:2"].namespace.should eq("sequence")
    end

    it "handles ChEBI style roles and HPO style synonyms and xrefs" do
      onto = Bio::Ontology::Graph.parse(<<-OBO)
        format-version: 1.2

        [Term]
        id: CHX:1
        name: metabolite
        is_a: CHX:2
        relationship: has_role CHX:3
        property_value: http://example.org/p "v" xsd:string

        [Term]
        id: CHX:2
        name: molecule

        [Term]
        id: CHX:3
        name: role

        [Term]
        id: HPX:1
        name: Abnormal thing
        synonym: "odd thing" EXACT layperson [HPX:s]
        xref: UMLS:C0000 {source="HPX:a"}
        comment: A comment.
        is_a: HPX:2 ! parent

        [Term]
        id: HPX:2
        name: Phenotype
        OBO
      onto.ancestors("CHX:1", via: ["has_role"]).map(&.id).should eq(["CHX:3"])
      onto.find_by_synonym("odd thing", scope: "EXACT").map(&.id).should eq(["HPX:1"])
      onto["HPX:1"].synonyms.first.type.should eq("layperson")
      onto["HPX:1"].xrefs.should eq(["UMLS:C0000"])
      onto.parents("HPX:1").map(&.name).should eq(["Phenotype"])
    end

    it "keeps intersection_of, union_of, and disjoint_from off the graph" do
      onto = Bio::Ontology::Graph.parse(<<-OBO)
        [Term]
        id: X:1
        intersection_of: X:2
        intersection_of: part_of X:3
        disjoint_from: X:3
        union_of: X:2
        union_of: X:3

        [Term]
        id: X:2

        [Term]
        id: X:3
        OBO
      term = onto["X:1"]
      term.intersection_of.should eq([{nil, "X:2"}, {"part_of", "X:3"}])
      term.disjoint_from.should eq(["X:3"])
      term.union_of.should eq(["X:2", "X:3"])
      onto.ancestors("X:1").should be_empty
      onto.triples.should be_empty
    end
  end
end
