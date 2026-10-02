require "./read_only"

module Bio
  # An annotated region of a sequence, such as a gene or a CDS, as listed in
  # a GenBank or EMBL feature table.
  #
  # ```
  # cds = Bio::Feature.new("CDS", "join(12..78,134..202)", [
  #   Bio::Feature::Qualifier.new("gene", "mraY"),
  #   Bio::Feature::Qualifier.new("pseudo"),
  # ])
  # cds.feature             # => "CDS"
  # cds["gene"]?            # => "mraY"
  # cds.qualifiers[1].value # => nil
  # ```
  #
  # This is the record that `Bio::Sequence#features` holds. `position` is the
  # INSDC location text as written in the file; `Bio::Locations.parse` reads
  # it into zero-based spans. Typed qualifier values come with #10.
  # A `Feature` is immutable, and `qualifiers` is a read-only `Slice` that
  # keeps repeated qualifiers in file order.
  class Feature
    # A `/key=value` qualifier of a feature. `value` is `nil` for a qualifier
    # without one, such as `/pseudo`.
    record Qualifier, qualifier : String, value : String? = nil

    # The feature key, for example `"gene"`, `"CDS"`, or `"source"`.
    getter feature : String

    # The INSDC location text, for example `"complement(<1..>300)"`.
    getter position : String

    # The qualifiers, in file order.
    getter qualifiers : Slice(Qualifier)

    def initialize(@feature : String, @position : String,
                   qualifiers : Enumerable(Qualifier) = Slice(Qualifier).empty)
      @qualifiers = Bio.read_only(qualifiers)
    end

    def_equals_and_hash @feature, @position, @qualifiers

    # Returns the value of the first qualifier named *name*, or `nil` if there
    # is none or it has no value.
    def []?(name : String) : String?
      @qualifiers.find { |qualifier| qualifier.qualifier == name }.try(&.value)
    end
  end
end
