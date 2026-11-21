require "./linalg"
require "./entities"
require "./cif"

module Bio::Structure
  # A biological assembly: sets of chains copied by sets of operators.
  #
  # An assembly is a list of generators. Each generator names chains and
  # lists operators (rotation, translation in ångströms); the assembly holds
  # one copy of those chains for each operator.
  #
  # ```
  # s = Bio::Structure::MMCIFFile.read(File.read("1aie.cif"))
  # a = s.assemblies.first
  # tetramer = a.build(s)                # chains A, A-2, A-3, A-4
  # tetramer = a.build(s, naming: :pool) # single-letter IDs, writable as PDB
  # ```
  #
  # ## Sources
  #
  # * PDB: `REMARK 350` blocks, read by `Assembly.parse_pdb` (`BIOMT`
  #   rows, `APPLY THE FOLLOWING TO CHAINS`/`AND CHAINS`, author chain IDs).
  # * mmCIF: `_pdbx_struct_assembly`, `_pdbx_struct_assembly_gen`, and
  #   `_pdbx_struct_oper_list`, read by `Assembly.from_cif` (`label_asym_id`
  #   lists; operator expressions such as `1,2`, `(1-60)`, `(1-5)(6-10)`).
  #
  # A product expression `(a)(b)` yields the operator `a·b` (apply `b`
  # first) for each pair, with the first group varying slowest.
  #
  # Non-crystallographic `MTRIX` records are not assemblies and are not read.
  class Assembly
    enum ChainKind
      # PDB `REMARK 350` chain IDs; matched to a chain's author ID.
      Auth
      # mmCIF `label_asym_id` values; matched residue by residue.
      Label
    end

    enum ChainNaming
      # The first copy of a chain keeps its ID; later copies are
      # `"A-2"`, `"A-3"`, ... as in RCSB assembly files.
      Suffix
      # Each copy gets an unused single-character ID (`A-Z`, `a-z`, `0-9`),
      # falling back to a suffix when those run out. Writable as PDB.
      Pool
    end

    record Operator, name : String, rotation : Mat3, translation : Vec3 do
      def transform : Transform
        Transform.new(rotation, translation)
      end

      def identity?(tol : Float64 = 1e-9) : Bool
        rotation.max_diff(Mat3.identity) <= tol && translation.norm <= tol
      end
    end

    record Generator, chain_ids : Array(String), operators : Array(Operator), kind : ChainKind

    getter id : String
    getter details : String?
    getter generators : Array(Generator)

    def initialize(@id : String, @generators : Array(Generator) = [] of Generator, @details : String? = nil)
    end

    # The number of chain copies the assembly makes: operators times
    # chains, summed over generators.
    def size : Int32
      @generators.sum { |g| g.operators.size * g.chain_ids.size }
    end

    # Every operator of every generator, in order.
    def operators : Array(Operator)
      @generators.flat_map(&.operators)
    end

    # Builds the assembly's coordinates from *structure*'s model *model*:
    # a new `Structure` (id `"<id>-assembly<n>"`, no cell) with one model
    # holding the copies in generator, operator, chain order. Atom serials
    # are renumbered from 1.
    #
    # Raises `KeyError` if a generator names a chain that is absent and
    # `IndexError` if the model does not exist.
    def build(structure : Structure, *, model : Int32 = 0, naming : ChainNaming = ChainNaming::Suffix) : Structure
      source = structure.models[model]? || raise IndexError.new("Structure #{structure.id} has no model #{model}")
      out = Structure.new("#{structure.id}-assembly#{@id}")
      out.header = structure.header.dup
      m = out.add(Model.new(0, source.serial))
      namer = ChainNamer.new(source.chains.map(&.id), naming)
      @generators.each do |gen|
        wanted = gen.chain_ids.to_set
        gen.operators.each do |op|
          copied = Assembly.copy_selection(source, gen.kind, wanted, op.transform)
          missing = wanted - copied.flat_map { |c| c[3] }.to_set
          raise KeyError.new("Assembly #{@id} names chain #{missing.first}, which structure #{structure.id} lacks") unless missing.empty?
          copied.each do |original_id, label_id, residues, _|
            chain = Chain.new(namer.next(original_id), label_id)
            residues.each { |r| chain.add(r) }
            m.add(chain)
          end
        end
      end
      m.atoms(true).each_with_index { |a, i| a.serial = i + 1 }
      out
    end

    # Copies the residues of *model* that belong to the chains in *wanted*
    # (by author chain for `Auth`, `label_asym_id` for `Label`), transformed
    # by *t*, one entry per source chain: its ID, label ID, the copies, and
    # the wanted IDs that matched.
    protected def self.copy_selection(model : Model, kind : ChainKind, wanted : Set(String), t : Transform) : Array({String, String?, Array(Residue), Array(String)})
      result = [] of {String, String?, Array(Residue), Array(String)}
      model.each_chain do |chain|
        picked = [] of Residue
        hit = [] of String
        chain.each_residue do |r|
          key = case kind
                in .auth?  then r.auth_asym_id || chain.id
                in .label? then r.label_asym_id || chain.label_id || chain.id
                end
          next unless wanted.includes?(key)
          hit << key unless hit.includes?(key)
          c = r.copy
          c.transform!(t)
          picked << c
        end
        result << {chain.id, chain.label_id, picked, hit} unless picked.empty?
      end
      result
    end

    # Hands out chain IDs for copies.
    private class ChainNamer
      POOL = ("A".."Z").to_a + ("a".."z").to_a + ("0".."9").to_a

      @count : Hash(String, Int32)
      @used : Set(String)
      @free : Array(String)

      def initialize(originals : Array(String), @naming : ChainNaming)
        @count = Hash(String, Int32).new(0)
        @used = originals.to_set
        @free = POOL.reject { |c| @used.includes?(c) }.reverse
      end

      def next(original : String) : String
        n = (@count[original] += 1)
        return original if n == 1
        if @naming.pool? && (c = @free.pop?)
          @used << c
          return c
        end
        "#{original}-#{n}"
      end
    end

    # --- PDB REMARK 350 ---

    # Reads `REMARK 350` lines (each `{line number, full line}`) into
    # assemblies. Raises `Bio::ParseError` for a `BIOMT` row that is not a
    # complete triple of rows with numbers, or whose three rows disagree in
    # serial number.
    def self.parse_pdb(lines : Array({Int64, String})) : Array(Assembly)
      Parser.new.run(lines)
    end

    private class Parser
      def run(lines : Array({Int64, String})) : Array(Assembly)
        assemblies = [] of Assembly
        id : String? = nil
        details = [] of String
        generators = [] of Generator
        chains = [] of String
        rows = [] of {Int32, Int64, Array(Float64)}
        chain_mode = false
        flush_generator = -> {
          unless chains.empty? && rows.empty?
            generators << Generator.new(chains.dup, operators_from(rows), ChainKind::Auth)
          end
          chains.clear
          rows.clear
          chain_mode = false
          nil
        }
        flush_assembly = -> {
          flush_generator.call
          if i = id
            assemblies << Assembly.new(i, generators.dup, details.empty? ? nil : details.join("; "))
          end
          generators.clear
          details.clear
          nil
        }
        lines.each do |(n, raw)|
          text = (raw[10..]? || "").rstrip
          if m = text.match(/\A\s*BIOMOLECULE:\s*(\S+)/)
            flush_assembly.call
            id = m[1]
          elsif m = text.match(/\A\s*APPLY THE FOLLOWING TO CHAINS:\s*(.*)\z/)
            flush_generator.call
            add_chains(chains, m[1])
            chain_mode = true
          elsif m = text.match(/\A\s*AND CHAINS:\s*(.*)\z/)
            add_chains(chains, m[1])
            chain_mode = true
          elsif m = text.match(/\A\s*BIOMT([123])\s+(\d+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s*\z/)
            chain_mode = false
            nums = m[3..6].map { |v| v.to_f? || raise Bio::ParseError.new("Invalid BIOMT number #{v.inspect}", format: "PDB", line_number: n) }
            rows << {m[1].to_i, n, nums << m[2].to_f}
          elsif chain_mode && text.matches?(/\A\s+[A-Za-z0-9]/) && !text.includes?(':')
            add_chains(chains, text)
          elsif !id.nil? && (m = text.match(/\A\s*([A-Z][A-Z ]+?):\s*(.+)\z/)) && !rows.any?
            details << "#{m[1].downcase}: #{m[2].strip}"
          end
        end
        flush_assembly.call
        assemblies
      end

      private def add_chains(into : Array(String), text : String) : Nil
        text.split(',').each do |c|
          c = c.strip
          into << c unless c.empty?
        end
      end

      # Groups BIOMT rows into operators: rows 1, 2, 3 of one serial.
      private def operators_from(rows : Array({Int32, Int64, Array(Float64)})) : Array(Operator)
        ops = [] of Operator
        i = 0
        while i < rows.size
          group = rows[i, 3]
          line = rows[i][1]
          unless group.size == 3 && group.map(&.[0]) == [1, 2, 3] && group.map(&.[2][4]).uniq.size == 1
            raise Bio::ParseError.new("BIOMT rows must come as rows 1, 2, 3 of one operator", format: "PDB", line_number: line)
          end
          v = group.map(&.[2])
          ops << Operator.new(v[0][4].to_i.to_s,
            Mat3.new(v[0][0], v[0][1], v[0][2], v[1][0], v[1][1], v[1][2], v[2][0], v[2][1], v[2][2]),
            Vec3.new(v[0][3], v[1][3], v[2][3]))
          i += 3
        end
        ops
      end
    end

    # --- mmCIF ---

    # Reads the assembly categories of an mmCIF data block. Returns an
    # empty array if the block has none; raises `Bio::ParseError` for an
    # operator expression naming an operator that is not in
    # `_pdbx_struct_oper_list`, a matrix cell that is not a number, or a bad
    # expression.
    def self.from_cif(block : CIF::DataBlock) : Array(Assembly)
      gen_table = block["pdbx_struct_assembly_gen"]? || return [] of Assembly
      operators = oper_list(block)
      details = {} of String => String
      if t = block["pdbx_struct_assembly"]?
        t.size.times do |r|
          id = t.present(r, "id") || next
          parts = [t.present(r, "details"), t.present(r, "oligomeric_details")].compact
          details[id] = parts.join("; ") unless parts.empty?
        end
      end
      by_id = {} of String => Array(Generator)
      order = [] of String
      gen_table.size.times do |r|
        aid = gen_table.present(r, "assembly_id") || next
        expr = gen_table.present(r, "oper_expression") || raise Bio::ParseError.new("Assembly #{aid} has no oper_expression", format: "mmCIF")
        chains = (gen_table.present(r, "asym_id_list") || "").split(',').map(&.strip).reject(&.empty?)
        ops = expand(expr).map do |seq|
          seq.map { |name| operators[name]? || raise Bio::ParseError.new("Assembly #{aid} uses operator #{name.inspect}, which _pdbx_struct_oper_list lacks", format: "mmCIF") }
            .reduce { |a, b| Operator.new("#{a.name}x#{b.name}", a.rotation * b.rotation, a.rotation * b.translation + a.translation) }
        end
        order << aid unless by_id.has_key?(aid)
        (by_id[aid] ||= [] of Generator) << Generator.new(chains, ops, ChainKind::Label)
      end
      order.map { |aid| Assembly.new(aid, by_id[aid], details[aid]?) }
    end

    private def self.oper_list(block : CIF::DataBlock) : Hash(String, Operator)
      t = block["pdbx_struct_oper_list"]? || raise Bio::ParseError.new("_pdbx_struct_assembly_gen without _pdbx_struct_oper_list", format: "mmCIF")
      result = {} of String => Operator
      t.size.times do |r|
        id = t.present(r, "id") || next
        num = ->(col : String) {
          v = t.present(r, col) || raise Bio::ParseError.new("Operator #{id} lacks #{col}", format: "mmCIF")
          v.to_f? || raise Bio::ParseError.new("Operator #{id}: #{col} is not a number: #{v.inspect}", format: "mmCIF")
        }
        m = Mat3.new(num.call("matrix[1][1]"), num.call("matrix[1][2]"), num.call("matrix[1][3]"),
          num.call("matrix[2][1]"), num.call("matrix[2][2]"), num.call("matrix[2][3]"),
          num.call("matrix[3][1]"), num.call("matrix[3][2]"), num.call("matrix[3][3]"))
        result[id] = Operator.new(id, m, Vec3.new(num.call("vector[1]"), num.call("vector[2]"), num.call("vector[3]")))
      end
      result
    end

    # Expands an `oper_expression` into operator-name sequences: `"1,2"`
    # gives `[["1"], ["2"]]`; `"(1-3)"` gives `[["1"], ["2"], ["3"]]`;
    # `"(1,2)(3-4)"` gives `[["1","3"], ["1","4"], ["2","3"], ["2","4"]]`.
    # Raises `Bio::ParseError` for an empty expression or group, an
    # unbalanced parenthesis, a reversed or non-numeric range.
    def self.expand(expression : String) : Array(Array(String))
      expr = expression.delete(" \t\n'\"")
      raise Bio::ParseError.new("Empty operator expression", format: "mmCIF") if expr.empty?
      groups = [] of Array(String)
      if expr.includes?('(') || expr.includes?(')')
        pos = 0
        while pos < expr.size
          raise Bio::ParseError.new("Bad operator expression #{expression.inspect}", format: "mmCIF") unless expr[pos] == '('
          close = expr.index(')', pos) || raise Bio::ParseError.new("Unbalanced parenthesis in #{expression.inspect}", format: "mmCIF")
          groups << expand_group(expr[(pos + 1)...close], expression)
          pos = close + 1
        end
      else
        groups << expand_group(expr, expression)
      end
      groups.reduce([[] of String]) do |acc, g|
        acc.flat_map { |prefix| g.map { |name| prefix + [name] } }
      end
    end

    private def self.expand_group(text : String, whole : String) : Array(String)
      raise Bio::ParseError.new("Empty group in operator expression #{whole.inspect}", format: "mmCIF") if text.empty?
      names = [] of String
      text.split(',') do |item|
        raise Bio::ParseError.new("Empty item in operator expression #{whole.inspect}", format: "mmCIF") if item.empty?
        if m = item.match(/\A(\d+)-(\d+)\z/)
          lo = m[1].to_i
          hi = m[2].to_i
          raise Bio::ParseError.new("Reversed range #{item} in operator expression #{whole.inspect}", format: "mmCIF") if hi < lo
          lo.upto(hi) { |k| names << k.to_s }
        else
          raise Bio::ParseError.new("Bad range #{item.inspect} in operator expression #{whole.inspect}", format: "mmCIF") if item.includes?('-')
          names << item
        end
      end
      names
    end

    def to_s(io : IO) : Nil
      io << "Assembly " << @id << " (" << size << " chain copies)"
    end
  end
end
