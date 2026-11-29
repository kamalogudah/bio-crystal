require "./entities"

module Bio::Structure
  # A residue range assigned to a structural domain. Coordinates are 1-based,
  # inclusive sequence positions. `origin` is always explicit: predicted
  # assignments are not confused with CATH/ECOD/source annotations.
  record DomainAssignment, chain_id : String, start : Int32, stop : Int32,
    domain_id : String? = nil, classification : String? = nil,
    origin : Origin = Origin::Prediction do
    enum Origin
      Prediction
      SourceAnnotation
    end

    def initialize(@chain_id : String, @start : Int32, @stop : Int32,
                   @domain_id : String? = nil, @classification : String? = nil,
                   @origin : Origin = Origin::Prediction)
      raise ArgumentError.new("Domain range must be positive and ordered") unless @start > 0 && @stop >= @start
    end

    def predicted? : Bool
      origin.prediction?
    end

    def source_annotation? : Bool
      origin.source_annotation?
    end

    def length : Int32
      stop - start + 1
    end

    def covers?(position : Int32) : Bool
      start <= position <= stop
    end
  end

  # Clean-room PDP-style domain assignment from CA geometry. It partitions a
  # chain into compact, contiguous domains by minimizing cross-boundary CA
  # contacts subject to minimum domain length. This is a practical heuristic,
  # not a reproduction of the original PDP calibration.
  module PDP
    # Assign domains to a chain's ordered residues. Missing CA atoms are
    # ignored for scoring but remain in the residue numbering. Boundaries are
    # selected greedily only when they improve the normalized contact cut by
    # `cutoff`; `min_length` prevents tiny terminal fragments.
    def self.assign(chain : Chain, *, min_length : Int32 = 35,
                    cutoff : Float64 = 0.18, contact_distance : Float64 = 8.0) : Array(DomainAssignment)
      raise ArgumentError.new("min_length must be positive") if min_length < 1
      raise ArgumentError.new("cutoff must be between 0 and 1") unless 0.0 <= cutoff <= 1.0
      raise ArgumentError.new("contact_distance must be positive") if contact_distance <= 0
      residues = chain.residues
      return [] of DomainAssignment if residues.empty?
      ca = residues.map { |residue| residue["CA"]?.try(&.coord) }
      contacts = [] of {Int32, Int32}
      ca.each_with_index do |a, i|
        next unless a
        ((i + 4)...ca.size).each do |j|
          b = ca[j] || next
          contacts << {i, j} if a.distance(b) <= contact_distance
        end
      end
      boundaries = [] of Int32
      start = 0
      while start + min_length * 2 <= residues.size
        candidates = (start + min_length..residues.size - min_length).to_a
        best = candidates.max_by do |boundary|
          cross = contacts.count { |i, j| i < boundary && j >= boundary }
          left = contacts.count { |i, j| i >= start && j < boundary }
          right = contacts.count { |i, j| i >= boundary && j < residues.size }
          total = cross + left + right
          total == 0 ? 0.0 : 1.0 - cross.to_f / total
        end
        break unless best
        cross = contacts.count { |i, j| i < best && j >= best }
        local = contacts.count { |i, j| i >= start && j < best || i >= best && j < residues.size }
        score = local == 0 ? 0.0 : cross.to_f / (cross + local)
        break if score > cutoff
        boundaries << best
        start = best
      end
      points = [0] + boundaries + [residues.size]
      points.each_cons(2).map_with_index do |pair, k|
        first, after = pair
        DomainAssignment.new(chain.id, first + 1, after, "#{chain.id}:#{k + 1}")
      end.to_a
    end
  end

  # CATH domain identifier and classification parser. Supports classic
  # `1abcA00` IDs, classifications (`1.10.8.10`), the combined
  # `1abcA00/1.10.8.10` form, and an optional release version such as
  # `1abcA00/1.10.8.10@4.3.0`.
  module CATH
    record Identifier, domain_id : String, class_id : String?, architecture : String?,
      topology : String?, homologous_superfamily : String?, version : String? do
      def classification : String?
        c = class_id || return
        a = architecture || return
        t = topology || return
        h = homologous_superfamily || return
        "#{c}.#{a}.#{t}.#{h}"
      end

      # CATH identifiers are source annotations, never predictions.
      def origin : DomainAssignment::Origin
        DomainAssignment::Origin::SourceAnnotation
      end

      def assignment(chain_id : String, start : Int32, stop : Int32) : DomainAssignment
        DomainAssignment.new(chain_id, start, stop, domain_id, classification, origin)
      end
    end

    # Parses a CATH identifier. The release version may be embedded with
    # `@version`, `#version`, or a third slash-separated field.
    def self.parse(text : String, *, version : String? = nil) : Identifier
      s = text.strip
      raise ArgumentError.new("Empty CATH identifier") if s.empty?
      body, embedded = split_version(s)
      ver = version || embedded
      fields = body.split('/').map(&.strip)
      raise ArgumentError.new("Invalid CATH identifier: #{text}") if fields.size > 3
      id = fields[0]
      ver ||= fields[2]? if fields.size == 3
      if fields.size == 1 && classification_text?(id)
        return from_classification(id, ver)
      end
      suffix = fields[1]?
      raise ArgumentError.new("Invalid CATH domain identifier: #{text}") unless id.matches?(/\A[0-9][A-Za-z0-9]{3}[A-Za-z0-9][0-9]{2}\z/)
      levels = suffix.try(&.split('.')) || [] of String
      raise ArgumentError.new("Invalid CATH classification: #{text}") unless levels.empty? || (levels.size == 4 && levels.all?(&.matches?(/\A[0-9]+\z/)))
      Identifier.new(id, levels[0]?, levels[1]?, levels[2]?, levels[3]?, ver)
    end

    # Parses a bare CATH classification (`1.10.8.10`) with an optional
    # version. The domain ID is the classification text.
    def self.parse_classification(text : String, *, version : String? = nil) : Identifier
      s = text.strip
      raise ArgumentError.new("Empty CATH classification") if s.empty?
      body, embedded = split_version(s)
      raise ArgumentError.new("Invalid CATH classification: #{text}") unless classification_text?(body)
      from_classification(body, version || embedded)
    end

    private def self.from_classification(body : String, version : String?) : Identifier
      levels = body.split('.')
      Identifier.new(body, levels[0]?, levels[1]?, levels[2]?, levels[3]?, version)
    end

    private def self.classification_text?(text : String) : Bool
      text.matches?(/\A[0-9]+(?:\.[0-9]+){3}\z/)
    end

    private def self.split_version(text : String) : {String, String?}
      at = text.index('@') || text.index('#')
      return {text, nil} unless at
      body = text[0...at].strip
      ver = text[(at + 1)..].strip
      {body, ver.empty? ? nil : ver}
    end
  end

  # ECOD identifier and classification parser. A domain ID is
  # `e<pdb><chain><domain>` (for example `e1a0aA1`), a classification is the
  # dotted X/H/T/F hierarchy (`1.2.3.4`), and a release version may follow
  # `@version`. The older `e<uid>` form is still accepted. Classification
  # fields are optional because mappings are not complete in every release.
  module ECOD
    record Identifier, domain_id : String, family_id : String?, version : String?,
      classification : String? = nil, uid : String? = nil, pdb_id : String? = nil,
      chain_id : String? = nil, domain_number : Int32? = nil,
      x_group : String? = nil, h_group : String? = nil, t_group : String? = nil,
      f_group : String? = nil do
      # ECOD identifiers are source annotations, never predictions.
      def origin : DomainAssignment::Origin
        DomainAssignment::Origin::SourceAnnotation
      end

      def assignment(chain_id : String, start : Int32, stop : Int32) : DomainAssignment
        DomainAssignment.new(chain_id, start, stop, domain_id, classification, origin)
      end
    end

    # The X/H/T/F hierarchy of an ECOD classification. A one-component ID is
    # an X-group; four components are an F-group. Fields absent from the
    # supplied ID are `nil`.
    record Classification, x_group : String?, h_group : String?, t_group : String?,
      f_group : String?, version : String? do
      def to_s(io : IO) : Nil
        io << (f_group || t_group || h_group || x_group)
      end
    end

    def self.parse(text : String, *, version : String? = nil) : Identifier
      s = text.strip
      raise ArgumentError.new("Empty ECOD identifier") if s.empty?
      body, embedded = split_version(s)
      ver = version || embedded
      if match = /\A(e[0-9]+)(?:\.([0-9]+))?\z/.match(body)
        return Identifier.new(match[1], match[2]?, ver, nil, match[1][1..])
      end
      if classification_only?(body)
        c = parse_classification(body, version: ver)
        return Identifier.new(body, c.f_group, ver, c.to_s, nil, nil, nil, nil,
          c.x_group, c.h_group, c.t_group, c.f_group)
      end
      fields = body.split('/', 2).map(&.strip)
      id = fields[0]
      classification = fields[1]?
      c = classification ? parse_classification(classification) : nil
      if match = /\Ae([0-9][A-Za-z0-9]{3})([A-Za-z0-9]+?)([0-9]+)\z/.match(id)
        return Identifier.new(id, c.try(&.f_group), ver, c.try(&.to_s), nil,
          match[1], match[2], match[3].to_i, c.try(&.x_group),
          c.try(&.h_group), c.try(&.t_group), c.try(&.f_group))
      end
      # AlphaFold ECOD domain IDs use the UniProt accession, for example
      # `A0A077Z1I8_F1_nD2`.
      if match = /\A([A-Z0-9]+)_F[0-9]+_nD([0-9]+)\z/.match(id)
        return Identifier.new(id, c.try(&.f_group), ver, c.try(&.to_s), nil,
          nil, nil, match[2].to_i, c.try(&.x_group), c.try(&.h_group),
          c.try(&.t_group), c.try(&.f_group))
      end
      raise ArgumentError.new("Invalid ECOD identifier: #{text}")
    end

    def self.parse_classification(text : String, *, version : String? = nil) : Classification
      s = text.strip
      raise ArgumentError.new("Empty ECOD classification") if s.empty?
      body, embedded = split_version(s)
      fields = body.split('.')
      unless (1..4).includes?(fields.size) && fields.all?(&.matches?(/\A[0-9]+\z/))
        raise ArgumentError.new("Invalid ECOD classification: #{text}")
      end
      x = fields[0]
      h = fields.size >= 2 ? fields[0, 2].join('.') : nil
      t = fields.size >= 3 ? fields[0, 3].join('.') : nil
      f = fields.size == 4 ? fields.join('.') : nil
      Classification.new(x, h, t, f, version || embedded)
    end

    private def self.classification_only?(text : String) : Bool
      text.matches?(/\A[0-9]+(?:\.[0-9]+){1,3}\z/)
    end

    private def self.split_version(text : String) : {String, String?}
      at = text.index('@') || text.index('#')
      return {text, nil} unless at
      body = text[0...at].strip
      ver = text[(at + 1)..].strip
      {body, ver.empty? ? nil : ver}
    end
  end
end
