require "./entities"
require "./chemistry"

module Bio::Structure
  # Alignment of the sequence a file declares (`SEQRES`, mmCIF
  # `_pdbx_poly_seq_scheme`) with the residues that have coordinates, so each
  # declared position knows its residue, or that it is missing.
  #
  # ```
  # result = Bio::Structure::SeqresAlignment.align(structure, structure[0]["A"])
  # result.missing        # => declared positions (0-based) with no coordinates
  # result.residue_at(10) # => the residue for the 11th declared residue, or nil
  # result.index_of(res)  # => its declared position
  # result.extra          # => residues not in the declared sequence (e.g. a tag)
  # ```
  #
  # Positions are 0-based indices into the declared sequence. The alignment is
  # global and affine-gap over three-letter names (Gotoh). Scores (integers,
  # larger is better): same residue name 6; different names for the same
  # one-letter code (`MSE`/`MET`) 4; different residues −2; an unknown residue
  # (`UNK`, or a name with no one-letter code) on either side 0. A declared
  # residue with no counterpart (missing from the model, the usual case: open
  # −4, extend −1) is cheap; a modelled residue with no declared counterpart
  # (open −10, extend −3) is expensive, because a model rarely has residues
  # the sequence lacks. Ties prefer aligning residues over gaps, and a gap in
  # the declared sequence over one in the model.
  #
  # Because both sequences are read from the file, a correct file aligns with
  # identical names everywhere and the alignment is then the unique one.
  # Time and memory are proportional to the product of the two lengths
  # (three bytes per cell): 3,000 × 3,000 residues takes about 27 MB. A
  # product beyond `MAX_CELLS` raises `ArgumentError`.
  module SeqresAlignment
    MATCH          =               6
    EQUIVALENT     =               4
    MISMATCH       =              -2
    UNKNOWN        =               0
    MISSING_OPEN   =              -4
    MISSING_EXTEND =              -1
    EXTRA_OPEN     =             -10
    EXTRA_EXTEND   =              -3
    MAX_CELLS      = 100_000_000_i64
    NEG            =  -1_000_000_000

    record Pair, index : Int32, name : String, residue : Residue? do
      def missing? : Bool
        @residue.nil?
      end

      # Whether the model's residue has a different name from the declared one.
      def mismatch? : Bool
        (r = @residue) ? r.resname != @name : false
      end
    end

    class Result
      getter pairs : Array(Pair)
      getter extra : Array(Residue)
      getter score : Int32
      @by_residue : Hash(UInt64, Int32)

      def initialize(@pairs : Array(Pair), @extra : Array(Residue), @score : Int32)
        @by_residue = {} of UInt64 => Int32
        @pairs.each { |p| (r = p.residue) && (@by_residue[r.object_id] = p.index) }
      end

      # The declared length.
      def size : Int32
        @pairs.size
      end

      def residue_at(index : Int32) : Residue?
        raise IndexError.new("Declared position #{index} out of range 0...#{size}") unless 0 <= index < size
        @pairs[index].residue
      end

      # The declared position of *residue*, or `nil` for an extra residue or
      # one that was not given to the alignment.
      def index_of(residue : Residue) : Int32?
        @by_residue[residue.object_id]?
      end

      # Declared positions with no residue.
      def missing : Array(Int32)
        @pairs.select(&.missing?).map(&.index)
      end

      # Aligned pairs whose names differ.
      def mismatches : Array(Pair)
        @pairs.select(&.mismatch?)
      end

      # The number of declared positions with a residue.
      def aligned : Int32
        @pairs.count { |p| !p.missing? }
      end

      # The fraction of aligned pairs with the same name (1.0 when none are
      # aligned and nothing is declared, 0.0 when something is declared but
      # nothing aligned).
      def identity : Float64
        a = aligned
        return @pairs.empty? ? 1.0 : 0.0 if a == 0
        (a - mismatches.size).to_f / a
      end

      # Runs of declared positions without coordinates, as `{first, last}`
      # (inclusive).
      def missing_ranges : Array({Int32, Int32})
        ranges = [] of {Int32, Int32}
        start = -1
        @pairs.each_with_index do |p, i|
          if p.missing?
            start = i if start < 0
          elsif start >= 0
            ranges << {start, i - 1}
            start = -1
          end
        end
        ranges << {start, @pairs.size - 1} if start >= 0
        ranges
      end
    end

    # Aligns the declared sequence of *chain* (`structure.seqres[chain.id]`)
    # with the chain's polymer residues: residues with hetero field `" "` and
    # hetero residues whose name appears in the declared sequence (`MSE`).
    # Waters and ligands are left out. Raises `KeyError` when the structure
    # declared no sequence for the chain.
    def self.align(structure : Structure, chain : Chain) : Result
      declared = structure.seqres[chain.id]? || raise KeyError.new("Structure #{structure.id} declares no sequence for chain #{chain.id}")
      names = Set(String).new(declared)
      residues = chain.residues.select { |r| !r.water? && (!r.hetero? || names.includes?(r.resname)) }
      align(declared, residues)
    end

    # Aligns *declared* (three-letter names) with *residues*.
    def self.align(declared : Array(String), residues : Array(Residue)) : Result
      n = declared.size
      m = residues.size
      raise ArgumentError.new("Alignment of #{n} x #{m} exceeds #{MAX_CELLS} cells") if (n.to_i64 + 1) * (m + 1) > MAX_CELLS
      w = m + 1
      size = (n + 1) * w
      tm = Bytes.new(size)
      tx = Bytes.new(size)
      ty = Bytes.new(size)
      pm = Array(Int32).new(w, NEG)
      px = Array(Int32).new(w, NEG)
      py = Array(Int32).new(w, NEG)
      cm = Array(Int32).new(w, NEG)
      cx = Array(Int32).new(w, NEG)
      cy = Array(Int32).new(w, NEG)
      pm[0] = 0
      (1..m).each do |j|
        py[j] = EXTRA_OPEN + (j - 1) * EXTRA_EXTEND
        ty[j] = j == 1 ? 0_u8 : 2_u8
      end
      dnames = declared
      rnames = residues.map(&.resname)
      (1..n).each do |i|
        cm[0] = NEG
        cy[0] = NEG
        cx[0] = MISSING_OPEN + (i - 1) * MISSING_EXTEND
        tx[i * w] = i == 1 ? 0_u8 : 1_u8
        (1..m).each do |j|
          idx = i * w + j
          # M: aligned pair
          best = pm[j - 1]
          from = 0_u8
          if px[j - 1] > best
            best = px[j - 1]
            from = 1_u8
          end
          if py[j - 1] > best
            best = py[j - 1]
            from = 2_u8
          end
          cm[j] = best <= NEG ? NEG : best + score(dnames[i - 1], rnames[j - 1])
          tm[idx] = from
          # X: declared residue with no model residue (consumes a row)
          a = pm[j] + MISSING_OPEN
          b = px[j] + MISSING_EXTEND
          c = py[j] + MISSING_OPEN
          if a >= b && a >= c
            cx[j] = a
            tx[idx] = 0_u8
          elsif b >= c
            cx[j] = b
            tx[idx] = 1_u8
          else
            cx[j] = c
            tx[idx] = 2_u8
          end
          # Y: model residue with no declared residue (consumes a column)
          a = cm[j - 1] + EXTRA_OPEN
          b = cy[j - 1] + EXTRA_EXTEND
          c = cx[j - 1] + EXTRA_OPEN
          if a >= b && a >= c
            cy[j] = a
            ty[idx] = 0_u8
          elsif b >= c
            cy[j] = b
            ty[idx] = 2_u8
          else
            cy[j] = c
            ty[idx] = 1_u8
          end
          cm[j] = NEG if cm[j] < NEG
          cx[j] = NEG if cx[j] < NEG
          cy[j] = NEG if cy[j] < NEG
        end
        pm, cm = cm, pm
        px, cx = cx, px
        py, cy = cy, py
        cm.fill(NEG)
        cx.fill(NEG)
        cy.fill(NEG)
      end
      # After the swap, p* hold row n.
      state = 0
      final = pm[m]
      if px[m] > final
        final = px[m]
        state = 1
      end
      if py[m] > final
        final = py[m]
        state = 2
      end
      pairs = Array(Pair?).new(n, nil)
      extra = [] of Residue
      i = n
      j = m
      while i > 0 || j > 0
        idx = i * w + j
        case state
        when 0
          pairs[i - 1] = Pair.new(i - 1, declared[i - 1], residues[j - 1])
          state = tm[idx].to_i
          i -= 1
          j -= 1
        when 1
          pairs[i - 1] = Pair.new(i - 1, declared[i - 1], nil)
          state = tx[idx].to_i
          i -= 1
        else
          extra << residues[j - 1]
          state = ty[idx].to_i
          j -= 1
        end
      end
      Result.new(pairs.map(&.not_nil!), extra.reverse!, final)
    end

    private def self.code(name : String) : Char?
      if c = AMINO_ACIDS[name]?
        return c unless c == 'X'
      end
      if Chemistry::DNA_NAMES.includes?(name)
        name == "DI" ? 'I' : name[1]
      elsif Chemistry::RNA_NAMES.includes?(name)
        name[0]
      end
    end

    private def self.score(declared : String, actual : String) : Int32
      return MATCH if declared == actual && declared != "UNK"
      a = code(declared)
      b = code(actual)
      return UNKNOWN if a.nil? || b.nil?
      a == b ? EQUIVALENT : MISMATCH
    end
  end
end
