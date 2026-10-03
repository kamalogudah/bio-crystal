require "../sequence"

module Bio
  class Sequence
    # Generates `to_biosequence` from a list of field mappings.
    #
    # A parsed entry includes this module (every `Bio::DB` does) and calls
    # `def_to_biosequence` with one mapping per `Bio::Sequence` field it can
    # fill. A field given as a symbol is read from the entry method of the
    # same name; a field given as `name: expression` is read from the
    # expression, evaluated inside the entry:
    #
    # ```
    # class TabEntry < Bio::DB
    #   def initialize(@line : String)
    #   end
    #
    #   def entry_id : String?
    #     @line.split('\t')[0]
    #   end
    #
    #   def definition : String?
    #     @line.split('\t')[1]?
    #   end
    #
    #   def residues : String
    #     @line.split('\t')[2]? || ""
    #   end
    #
    #   def accessions : Array(String)
    #     @line.split('\t')[3]?.try(&.split(',')) || [] of String
    #   end
    #
    #   def_to_biosequence :entry_id, :definition,
    #     seq: residues,
    #     primary_accession: accessions.first?,
    #     secondary_accessions: accessions[1..]?,
    #     id_namespace: "TAB"
    # end
    #
    # rec = TabEntry.new("x1\tdemo\tacgt\tA1,A2,A3").to_biosequence
    # rec.primary_accession    # => "A1"
    # rec.secondary_accessions # => Slice["A2", "A3"]
    # ```
    #
    # The macro expands to a plain `Bio::Sequence.new` call, so every mapping
    # is checked when the program compiles: an unknown field name, a missing
    # `seq`, or a field given twice is a macro error, and an expression of
    # the wrong type is a type error. Nothing is looked up at run time.
    #
    # ## Absent values
    #
    # Fields that are nilable on `Bio::Sequence` take a nilable expression
    # as is. Two kinds of field are not nilable there, and a `nil`
    # expression maps to their empty value:
    #
    # * List fields (`features`, `references`, `dblinks`, `keywords`,
    #   `secondary_accessions`, `classification`, `other_seqids`): `nil` gives
    #   an empty list.
    # * `topology`: `nil` gives `Bio::Topology::Linear`.
    #
    # `seq` must be a `String`; give an explicit fallback such as
    # `seq: residues || ""` if the entry may lack one. Fields not mapped get
    # their `Bio::Sequence.new` defaults.
    #
    # ## Differences from BioRuby
    #
    # BioRuby's `def_biosequence_adapter` defines one lazily evaluated reader
    # per field on a `Bio::Sequence` that keeps the source entry. Here
    # `to_biosequence` builds a complete, immutable record each time it is
    # called; the record does not refer to the entry.
    module Adapter
      # Defines `to_biosequence : Bio::Sequence` from field mappings. See
      # `Bio::Sequence::Adapter`.
      macro def_to_biosequence(*same_named, **mapped)
        {%
          list_fields = {
            "features"             => "Bio::Feature",
            "references"           => "Bio::Reference",
            "dblinks"              => "Bio::Sequence::DBLink",
            "keywords"             => "String",
            "secondary_accessions" => "String",
            "classification"       => "String",
            "other_seqids"         => "Bio::Sequence::DBLink",
          }
          plain_fields = %w[seq entry_id definition topology molecule_type comments
            quality_scores quality_score_type sequence_version strandedness data_class
            division primary_accession date_created date_modified release_created
            release_modified entry_version species organelle id_namespace]

          fields = {} of Nil => Nil
          same_named.each do |name|
            key = name.id.stringify
            raise "#{key.id} is mapped twice in def_to_biosequence" if fields[key]
            fields[key] = name.id
          end
          mapped.each do |name, value|
            key = name.stringify
            raise "#{key.id} is mapped twice in def_to_biosequence" if fields[key]
            fields[key] = value
          end
          fields.keys.each do |key|
            unless plain_fields.includes?(key) || list_fields[key]
              raise "Unknown Bio::Sequence field #{key.id} in def_to_biosequence"
            end
          end
          raise "def_to_biosequence needs a seq mapping" unless fields["seq"]
        %}

        # Converts this entry to the normalized `Bio::Sequence` model.
        def to_biosequence : ::Bio::Sequence
          ::Bio::Sequence.new(
            ({{ fields["seq"] }}),
            {% for key, value in fields %}
              {% if key == "seq" %}
              {% elsif list_fields[key] %}
                {{ key.id }}: ({{ value }}) || ::Slice({{ list_fields[key].id }}).empty,
              {% elsif key == "topology" %}
                topology: ({{ value }}) || ::Bio::Topology::Linear,
              {% else %}
                {{ key.id }}: ({{ value }}),
              {% end %}
            {% end %}
          )
        end
      end
    end
  end
end
