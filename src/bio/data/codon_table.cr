require "./na"

module Bio
  # A genetic code: the amino acid each codon encodes, and its start and stop
  # codons.
  #
  # Ported from BioRuby's `Bio::CodonTable`. `CodonTable[id]` returns one of
  # the 27 NCBI genetic codes (1-6, 9-16, and 21-33), transcribed from NCBI's
  # `gc.prt` version 4.6. A table is immutable, and the built-in tables are
  # shared, so they are safe to keep and use from any fiber. `#with` returns a
  # modified copy.
  #
  # ```
  # standard = Bio::CodonTable[1]
  # standard.name                   # => "Standard"
  # standard.translate("ATG")       # => 'M'
  # standard.translate("tar")       # => '*' (TAA and TAG are both stops)
  # standard.translate("nnn")       # => 'X'
  # standard.stop_codons            # => ["taa", "tag", "tga"]
  # standard.reverse_translate('W') # => ["tgg"]
  #
  # mito = Bio::CodonTable[2] # Vertebrate Mitochondrial
  # mito.translate("tga")     # => 'W'
  # mito.stop_codon?("aga")   # => true
  #
  # standard.with("tga", 'U').translate("tga") # => 'U' (selenocysteine)
  # ```
  #
  # Codons are three nucleotide codes in either case, and `U` reads as `T`.
  # An IUPAC ambiguity code translates when every codon it stands for gives
  # the same residue. Codons are returned in lower case and listed in NCBI's
  # `TCAG` order.
  #
  # Some codes have codons that are a stop or a sense codon depending on
  # context, such as `TGA` (Trp or stop) in code 27. `#translate` returns the
  # sense residue for them, and `#stop_codon?` is `true`.
  class CodonTable
    include Enumerable({String, Char})

    # Bases in NCBI table order: a codon's index is 16 * first + 4 * second +
    # third.
    private TCAG = "tcag"

    # `TCAG` index of each base bit from `NucleicAcid.bits` (A, C, G, T).
    private BIT_INDEX = {2, 1, 3, 0}

    # All 64 codons in table order.
    private CODONS = Array(String).new(64) do |i|
      String.build(3) { |io| io << TCAG[i >> 4] << TCAG[(i >> 2) & 3] << TCAG[i & 3] }
    end

    # NCBI `gc.prt` version 4.6: id, first name, `ncbieaa`, `sncbieaa`.
    # Provenance and checksum are in LICENSES/provenance.md;
    # spec/bio/data/codon_table_spec.cr checks these rows against the file.
    private DEFINITIONS = {
      {1, "Standard",
       "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
       "---M------**--*----M---------------M----------------------------"},
      {2, "Vertebrate Mitochondrial",
       "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
       "----------**--------------------MMMM----------**---M------------"},
      {3, "Yeast Mitochondrial",
       "FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
       "----------**----------------------MM---------------M------------"},
      {4, "Mold Mitochondrial; Protozoan Mitochondrial; Coelenterate Mitochondrial; Mycoplasma; Spiroplasma",
       "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
       "--MM------**-------M------------MMMM---------------M------------"},
      {5, "Invertebrate Mitochondrial",
       "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG",
       "---M------**--------------------MMMM---------------M------------"},
      {6, "Ciliate Nuclear; Dasycladacean Nuclear; Hexamita Nuclear",
       "FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
       "--------------*--------------------M----------------------------"},
      {9, "Echinoderm Mitochondrial; Flatworm Mitochondrial",
       "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
       "----------**-----------------------M---------------M------------"},
      {10, "Euplotid Nuclear",
       "FFLLSSSSYY**CCCWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
       "----------**-----------------------M----------------------------"},
      {11, "Bacterial, Archaeal and Plant Plastid",
       "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
       "---M------**--*----M------------MMMM---------------M------------"},
      {12, "Alternative Yeast Nuclear",
       "FFLLSSSSYY**CC*WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
       "----------**--*----M---------------M----------------------------"},
      {13, "Ascidian Mitochondrial",
       "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSGGVVVVAAAADDEEGGGG",
       "---M------**----------------------MM---------------M------------"},
      {14, "Alternative Flatworm Mitochondrial",
       "FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
       "-----------*-----------------------M----------------------------"},
      {15, "Blepharisma Macronuclear",
       "FFLLSSSSYY*QCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
       "----------*---*--------------------M----------------------------"},
      {16, "Chlorophycean Mitochondrial",
       "FFLLSSSSYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
       "----------*---*--------------------M----------------------------"},
      {21, "Trematode Mitochondrial",
       "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
       "----------**-----------------------M---------------M------------"},
      {22, "Scenedesmus obliquus Mitochondrial",
       "FFLLSS*SYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
       "------*---*---*--------------------M----------------------------"},
      {23, "Thraustochytrium Mitochondrial",
       "FF*LSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
       "--*-------**--*-----------------M--M---------------M------------"},
      {24, "Rhabdopleuridae Mitochondrial",
       "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG",
       "---M------**-------M---------------M---------------M------------"},
      {25, "Candidate Division SR1 and Gracilibacteria",
       "FFLLSSSSYY**CCGWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
       "---M------**-----------------------M---------------M------------"},
      {26, "Pachysolen tannophilus Nuclear",
       "FFLLSSSSYY**CC*WLLLAPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
       "----------**--*----M---------------M----------------------------"},
      {27, "Karyorelict Nuclear",
       "FFLLSSSSYYQQCCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
       "--------------*--------------------M----------------------------"},
      {28, "Condylostoma Nuclear",
       "FFLLSSSSYYQQCCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
       "----------**--*--------------------M----------------------------"},
      {29, "Mesodinium Nuclear",
       "FFLLSSSSYYYYCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
       "--------------*--------------------M----------------------------"},
      {30, "Peritrich Nuclear",
       "FFLLSSSSYYEECC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
       "--------------*--------------------M----------------------------"},
      {31, "Blastocrithidia Nuclear",
       "FFLLSSSSYYEECCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
       "----------**-----------------------M----------------------------"},
      {32, "Balanophoraceae Plastid",
       "FFLLSSSSYY*WCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
       "---M------*---*----M------------MMMM---------------M------------"},
      {33, "Cephalodiscidae Mitochondrial",
       "FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG",
       "---M-------*-------M---------------M---------------M------------"},
    }

    # The built-in tables, created once on first use and then shared.
    private BUILTIN = DEFINITIONS.to_h do |(id, name, ncbieaa, sncbieaa)|
      {id, new(ncbieaa, sncbieaa, name: name, id: id)}
    end

    # Returns the NCBI genetic code *id*. Raises `KeyError` if NCBI defines no
    # code with that number (7, 8, and 17-20 are unused).
    def self.[](id : Int) : CodonTable
      self[id]? || raise KeyError.new("Unknown NCBI genetic code #{id}")
    end

    # Like `.[]`, but returns `nil` for an unknown code.
    def self.[]?(id : Int) : CodonTable?
      BUILTIN[id]?
    end

    # The numbers of all built-in genetic codes, in ascending order.
    def self.ids : Array(Int32)
      BUILTIN.keys
    end

    # All built-in genetic codes, in ascending order of `id`.
    def self.all : Array(CodonTable)
      BUILTIN.values
    end

    # Builds a table from a codon => residue mapping that covers all 64
    # unambiguous codons, like BioRuby's `CodonTable.new(hash)`. Codons whose
    # residue is `*` are stops, and *starts* lists the start codons.
    #
    # Raises `ArgumentError` if a codon is missing, ambiguous, or invalid, or a
    # residue is not a letter or `*`.
    def self.from_codons(codons : Hash(String, Char), *, starts : Enumerable(String) = [] of String,
                         name : String = "") : CodonTable
      residues = Array(Char?).new(64, nil)
      codons.each do |codon, residue|
        residues[concrete_index(codon)] = residue
      end
      marks = Array.new(64, '-')
      starts.each { |codon| marks[concrete_index(codon)] = 'M' }
      ncbieaa = String.build(64) do |io|
        residues.each_with_index do |residue, i|
          raise ArgumentError.new("Missing codon #{CODONS[i].inspect}") unless residue
          residue = residue.upcase
          marks[i] = '*' if residue == '*'
          io << residue
        end
      end
      new(ncbieaa, marks.join, name: name)
    end

    # The NCBI genetic code number, or `nil` for a table built or modified
    # here.
    getter id : Int32?

    # The table name, for example `"Vertebrate Mitochondrial"`.
    getter name : String

    # The residue of each codon in `TCAG` order, as in NCBI's `ncbieaa` field:
    # 64 letters, with `*` for stop.
    getter ncbieaa : String

    # Start and stop marks in `TCAG` order, as in NCBI's `sncbieaa` field: `M`
    # for a start codon, `*` for a stop codon, and `-` otherwise.
    getter sncbieaa : String

    # Bit `i` is set when codon `i` is a start or a stop codon.
    @start_bits = 0_u64
    @stop_bits = 0_u64

    # Residue for each IUPAC codon, indexed by `#key?`; 0 when the codons it
    # stands for give different residues.
    @lookup : Bytes

    # Creates a table from NCBI's `ncbieaa` and `sncbieaa` strings (see the
    # getters). A codon is a stop when either string marks it `*`. Raises
    # `ArgumentError` unless both are 64 characters from the allowed sets.
    def initialize(@ncbieaa : String, @sncbieaa : String = "-" * 64, *, @name : String = "",
                   @id : Int32? = nil)
      unless @ncbieaa.bytesize == 64 && @ncbieaa.each_char.all? { |char| char.ascii_uppercase? || char == '*' }
        raise ArgumentError.new("ncbieaa must be 64 upper-case letters or '*': #{@ncbieaa.inspect}")
      end
      unless @sncbieaa.bytesize == 64 && @sncbieaa.each_char.all?(&.in?('-', 'M', '*'))
        raise ArgumentError.new("sncbieaa must be 64 of '-', 'M', or '*': #{@sncbieaa.inspect}")
      end
      64.times do |i|
        mark = @sncbieaa.byte_at(i).unsafe_chr
        @start_bits |= 1_u64 << i if mark == 'M'
        @stop_bits |= 1_u64 << i if mark == '*' || @ncbieaa.byte_at(i).unsafe_chr == '*'
      end
      @lookup = build_lookup
    end

    def_equals_and_hash @id, @name, @ncbieaa, @sncbieaa

    # Returns the residue *codon* encodes, `*` for a stop, or `X` for an
    # ambiguous codon whose codons give different residues. Raises
    # `ArgumentError` unless *codon* is three nucleotide codes.
    def translate(codon : String) : Char
      residue = @lookup[key(codon)]
      residue == 0 ? 'X' : residue.unsafe_chr
    end

    # Returns the residue *codon* encodes. Raises `KeyError` if *codon* is
    # invalid or ambiguous with differing residues.
    def [](codon : String) : Char
      self[codon]? || raise KeyError.new("No single residue for codon #{codon.inspect}")
    end

    # Like `#[]`, but returns `nil` where it would raise.
    def []?(codon : String) : Char?
      return unless k = key?(codon)
      residue = @lookup[k]
      residue.unsafe_chr unless residue == 0
    end

    # :nodoc:
    # The residue byte of the codon *first*, *second*, *third* (nucleotide
    # code bytes), or 0 where `#[]?` returns `nil`. Allocation-free, for
    # translating whole sequences.
    def residue_byte(first : UInt8, second : UInt8, third : UInt8) : UInt8
      a = NucleicAcid.bits(first)
      b = NucleicAcid.bits(second)
      c = NucleicAcid.bits(third)
      return 0_u8 if a == 0 || b == 0 || c == 0
      @lookup.unsafe_fetch((a.to_i << 8) | (b.to_i << 4) | c)
    end

    # Returns `true` if *codon* is a start codon. An ambiguous codon is one
    # only when every codon it stands for is. Raises `ArgumentError` unless
    # *codon* is three nucleotide codes.
    def start_codon?(codon : String) : Bool
      all_in?(key(codon), @start_bits)
    end

    # Returns `true` if *codon* is a stop codon, including one that is a stop
    # only in some contexts. An ambiguous codon is one only when every codon
    # it stands for is. Raises `ArgumentError` unless *codon* is three
    # nucleotide codes.
    def stop_codon?(codon : String) : Bool
      all_in?(key(codon), @stop_bits)
    end

    # The start codons in `TCAG` order.
    def start_codons : Array(String)
      codons_in(@start_bits)
    end

    # The stop codons in `TCAG` order, including ones that are a stop only in
    # some contexts.
    def stop_codons : Array(String)
      codons_in(@stop_bits)
    end

    # Returns the codons that encode *residue* (case-insensitive), in `TCAG`
    # order; `'*'` gives the codons whose residue is a stop. Returns an empty
    # array if no codon encodes it. BioRuby calls this `revtrans`.
    def reverse_translate(residue : Char) : Array(String)
      byte = residue.upcase.ord
      codons = [] of String
      64.times { |i| codons << CODONS[i] if @ncbieaa.byte_at(i) == byte }
      codons
    end

    # Yields each codon and its residue in `TCAG` order.
    def each(& : {String, Char} ->) : Nil
      64.times { |i| yield({CODONS[i], @ncbieaa.byte_at(i).unsafe_chr}) }
    end

    # Returns a copy with *codon* encoding *residue* (a letter or `*`). The
    # copy has no `id`. Its stop and start marks for *codon* follow the new
    # residue: `*` makes it a stop, and anything else makes it a sense codon,
    # keeping a start mark. Raises `ArgumentError` if *codon* is ambiguous or
    # invalid.
    def with(codon : String, residue : Char) : CodonTable
      index = CodonTable.concrete_index(codon)
      residue = residue.upcase
      mark = @sncbieaa[index]
      mark = residue == '*' ? '*' : (mark == 'M' ? 'M' : '-')
      CodonTable.new(replace_at(@ncbieaa, index, residue), replace_at(@sncbieaa, index, mark),
        name: @name)
    end

    def to_s(io : IO) : Nil
      io << "Bio::CodonTable("
      @id.try { |id| io << id << ", " }
      @name.inspect(io)
      io << ')'
    end

    def inspect(io : IO) : Nil
      to_s(io)
    end

    # Returns the table index of an unambiguous *codon*.
    protected def self.concrete_index(codon : String) : Int32
      index = 0
      concrete = codon.bytesize == 3 && codon.each_byte.all? do |byte|
        bits = NucleicAcid.bits(byte)
        index = index * 4 + BIT_INDEX[bits.trailing_zeros_count] if bits.popcount == 1
        bits.popcount == 1
      end
      return index if concrete
      raise ArgumentError.new("Not an unambiguous codon: #{codon.inspect}")
    end

    private def key(codon : String) : Int32
      key?(codon) || raise ArgumentError.new("Not a codon of three nucleotide codes: #{codon.inspect}")
    end

    # Packs the base sets of a codon's three codes into 12 bits.
    private def key?(codon : String) : Int32?
      return unless codon.bytesize == 3
      k = 0
      codon.each_byte do |byte|
        bits = NucleicAcid.bits(byte)
        return if bits == 0
        k = (k << 4) | bits
      end
      k
    end

    # Yields the table index of each codon that *k* stands for.
    private def each_index(k : Int32, &)
      4.times do |first|
        next if (k >> 8).bit(first) == 0
        4.times do |second|
          next if (k >> 4).bit(second) == 0
          4.times do |third|
            next if k.bit(third) == 0
            yield 16 * BIT_INDEX[first] + 4 * BIT_INDEX[second] + BIT_INDEX[third]
          end
        end
      end
    end

    private def all_in?(k : Int32, bits : UInt64) : Bool
      each_index(k) { |i| return false if bits.bit(i) == 0 }
      true
    end

    private def build_lookup : Bytes
      lookup = Bytes.new(4096)
      1.upto(15) do |first|
        1.upto(15) do |second|
          1.upto(15) do |third|
            k = (first << 8) | (second << 4) | third
            residue = 0_u8
            each_index(k) do |i|
              byte = @ncbieaa.byte_at(i)
              if residue == 0
                residue = byte
              elsif residue != byte
                residue = 0_u8
                break
              end
            end
            lookup[k] = residue
          end
        end
      end
      lookup
    end

    private def codons_in(bits : UInt64) : Array(String)
      (0...64).select { |i| bits.bit(i) == 1 }.map { |i| CODONS[i] }
    end

    private def replace_at(string : String, index : Int32, char : Char) : String
      string.sub(index, char)
    end
  end
end
