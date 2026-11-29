require "./entities"
require "./superposition"

module Bio::Structure
  # Stoichiometry inferred from protein chain sequences. Every grouping is a
  # prediction; chains without a usable sequence are returned as singletons.
  module Stoichiometry
    record SubunitType, representative : String, chains : Array(String), sequence : String do
      def copy_count : Int32
        chains.size
      end

      def includes?(chain_id : String) : Bool
        chains.includes?(chain_id)
      end
    end

    record Result, subunits : Array(SubunitType), threshold : Float64 do
      def formula : String
        subunits.map { |subunit| "#{subunit.chains.size}×#{subunit.representative}" }.join(" ")
      end

      def total_chains : Int32
        subunits.sum(&.copy_count)
      end

      def chains : Array(String)
        subunits.flat_map(&.chains)
      end

      def subunit_of(chain_id : String) : SubunitType?
        subunits.find(&.includes?(chain_id))
      end
    end

    # Groups chains by global sequence identity. The identity is the longest
    # common subsequence divided by the longer sequence, so insertions and
    # deletions do not inflate or deflate the comparison. Use 1.0 for exact
    # stoichiometry. This does not infer oligomeric state from crystal
    # contacts.
    def self.infer(model : Model, *, identity : Float64 = 0.90) : Result
      raise ArgumentError.new("identity must be between 0 and 1") unless 0.0 <= identity <= 1.0
      reps = [] of {String, String}
      groups = [] of Array(String)
      model.chains.each do |chain|
        seq = chain.residues.select(&.amino_acid?).map(&.one_letter).join
        next if seq.empty?
        found = nil.as(Int32?)
        reps.each_with_index do |(_, rep), i|
          next if sequence_identity(seq, rep) < identity
          found = i
          break
        end
        if i = found
          groups[i] << chain.id
        else
          reps << {chain.id, seq}
          groups << [chain.id]
        end
      end
      types = reps.each_with_index.map { |(id, seq), i| SubunitType.new(id, groups[i], seq) }.to_a
      Result.new(types, identity)
    end

    # Global sequence identity from the longest common subsequence over the
    # longer sequence (0.0 to 1.0). Empty strings are handled explicitly.
    def self.sequence_identity(first : String, second : String) : Float64
      return 1.0 if first == second
      return 0.0 if first.empty? || second.empty?
      longer, shorter = first.size >= second.size ? {first, second} : {second, first}
      previous = Array(Int32).new(shorter.size + 1, 0)
      current = Array(Int32).new(shorter.size + 1, 0)
      longer.each_char do |a|
        current[0] = 0
        shorter.each_char_with_index do |b, j|
          current[j + 1] = a == b ? previous[j] + 1 : {previous[j + 1], current[j]}.max
        end
        previous, current = current, previous
      end
      previous[shorter.size].to_f / longer.size
    end
  end

  # Geometry-only symmetry classification for already-built assemblies. It
  # tests chain centroids and, when the chains have enough Cα atoms, the rigid
  # transforms that map one subunit onto another. It reports explicit
  # uncertainty and never claims a crystallographic space group.
  #
  # Point groups are inferred from the observed transformations: a common
  # axis with angles that are multiples of `2π/n` is cyclic (`C`*n*); the same
  # axis plus perpendicular two-fold axes is dihedral (`D`*n*); a consistent
  # rotation with an axial translation is helical. Chains must be passed in
  # assembly operator order for helices.
  module QuaternarySymmetry
    enum Kind
      Asymmetric
      Cyclic
      Dihedral
      Helical
    end

    record Result, kind : Kind, order : Int32, axis : Vec3, rise : Float64,
      angular_step : Float64, confidence : Float64, chain_ids : Array(String) do
      def predicted? : Bool
        true
      end

      def symmetric? : Bool
        !kind.asymmetric?
      end

      def label : String
        case kind
        in .asymmetric? then "C1"
        in .cyclic?     then "C#{order}"
        in .dihedral?   then "D#{order}"
        in .helical?    then "helical(#{order})"
        end
      end
    end

    private record ChainEntry, id : String, coords : Array(Vec3), sequence : String,
      centroid : Vec3

    private record RotationInfo, angle : Float64, axis : Vec3, rmsd : Float64,
      translation : Vec3

    # Classifies the model's quaternary symmetry. `tolerance` bounds the
    # angular and geometric error (radians for axes and angles); `identity`
    # groups equivalent chains; `max_rmsd` rejects transformations that do not
    # superimpose the Cα traces.
    def self.detect(model : Model, *, tolerance : Float64 = 0.20,
                    identity : Float64 = 0.90, max_rmsd : Float64 = 3.0) : Result
      raise ArgumentError.new("tolerance must be between 0 and 1") unless 0.0 < tolerance < 1.0
      raise ArgumentError.new("identity must be between 0 and 1") unless 0.0 <= identity <= 1.0
      raise ArgumentError.new("max_rmsd must be positive") unless max_rmsd > 0.0
      entries = model.chains.compact_map { |chain| chain_entry(chain) }
      ids = entries.map(&.id)
      return asymmetric(ids) if entries.size < 2
      groups = group_entries(entries, identity)
      best : Result? = nil
      groups.each do |group|
        next if group.size < 2
        candidate = detect_group(group, tolerance, max_rmsd, ids)
        next unless candidate
        if current = best
          best = candidate if better?(candidate, current)
        else
          best = candidate
        end
      end
      best || asymmetric(ids)
    end

    private def self.asymmetric(ids : Array(String)) : Result
      Result.new(Kind::Asymmetric, 1, Vec3.new(0.0, 0.0, 1.0), 0.0, 0.0, 0.0, ids)
    end

    private def self.chain_entry(chain : Chain) : ChainEntry?
      residues = chain.residues.select(&.amino_acid?)
      coords = residues.compact_map { |residue| residue["CA"]?.try(&.coord) }
      return if coords.empty?
      sequence = residues.map(&.one_letter).join
      ChainEntry.new(chain.id, coords, sequence, Superposition.centroid(coords))
    end

    private def self.group_entries(entries : Array(ChainEntry), identity : Float64) : Array(Array(ChainEntry))
      groups = [] of Array(ChainEntry)
      entries.each do |entry|
        found = nil.as(Int32?)
        groups.each_with_index do |group, i|
          next if Stoichiometry.sequence_identity(entry.sequence, group.first.sequence) < identity
          found = i
          break
        end
        if i = found
          groups[i] << entry
        else
          groups << [entry]
        end
      end
      groups
    end

    private def self.better?(candidate : Result, current : Result) : Bool
      rank = kind_rank(candidate) <=> kind_rank(current)
      return rank > 0 unless rank == 0
      order = candidate.order <=> current.order
      return order > 0 unless order == 0
      candidate.confidence > current.confidence
    end

    private def self.kind_rank(result : Result) : Int32
      case result.kind
      in .asymmetric? then 0
      in .cyclic?     then 1
      in .helical?    then 1
      in .dihedral?   then 2
      end
    end

    private def self.detect_group(group : Array(ChainEntry), tolerance : Float64,
                                  max_rmsd : Float64, all_ids : Array(String)) : Result?
      lengths = group.map(&.coords.size).uniq!
      if group.all? { |entry| entry.coords.size >= 3 } && lengths.size == 1
        # The subunit orientations are available, so a centroid-only answer
        # would overstate the evidence when the traces disagree.
        return detect_orientations(group, tolerance, max_rmsd, all_ids)
      end
      detect_centroids(group, tolerance, all_ids)
    end

    private def self.detect_orientations(group : Array(ChainEntry), tolerance : Float64,
                                         max_rmsd : Float64,
                                         all_ids : Array(String)) : Result?
      rotations = [] of RotationInfo
      group.each_with_index do |first, i|
        ((i + 1)...group.size).each do |j|
          second = group[j]
          fit = Superposition.kabsch(second.coords, first.coords)
          next if fit.rmsd > max_rmsd
          angle, axis = rotation_angle_axis(fit.rotation)
          next if angle < 1e-3
          rotations << RotationInfo.new(angle, axis, fit.rmsd, fit.translation)
        end
      end
      return if rotations.empty?
      best : Result? = nil
      cluster_axes(rotations, tolerance).each do |indices|
        members = indices.map { |index| rotations[index] }
        order = rotational_order(members)
        next unless order && order >= 2
        axis = mean_axis(members)
        next unless members.all? { |rotation| angle_multiple?(rotation.angle, order, tolerance) }
        rise = axial_rise(members, axis)
        confidence = confidence(members, axis, order, tolerance, max_rmsd)
        candidate =
          if order == group.size
            kind = rise.abs <= 0.5 ? Kind::Cyclic : Kind::Helical
            Result.new(kind, group.size, axis, rise.abs, 2.0 * Math::PI / order,
              confidence, all_ids)
          elsif group.size == 2 * order && perpendicular_twofold_count(rotations, axis, tolerance) >= order
            Result.new(Kind::Dihedral, order, axis, 0.0, 2.0 * Math::PI / order,
              confidence, all_ids)
          end
        next unless candidate
        if current = best
          best = candidate if better?(candidate, current)
        else
          best = candidate
        end
      end
      # D2 has no rotation of order greater than two, so its three mutually
      # perpendicular two-fold axes are all that identify it.
      if best.nil? && group.size == 4 && rotations.all? { |rotation| (rotation.angle - Math::PI).abs <= tolerance }
        axes = cluster_axes(rotations, tolerance)
        if axes.size >= 3
          axis = mean_axis(axes.first.map { |index| rotations[index] })
          confidence = confidence(rotations, axis, 2, tolerance, max_rmsd)
          best = Result.new(Kind::Dihedral, 2, axis, 0.0, Math::PI, confidence, all_ids)
        end
      end
      best
    end

    # Fallback for chains with too few Cα atoms for a rigid fit.
    private def self.detect_centroids(group : Array(ChainEntry), tolerance : Float64,
                                      all_ids : Array(String)) : Result?
      points = group.map(&.centroid)
      return if points.size < 2
      if points.size == 2
        delta : Vec3 = points[1] - points[0]
        axis = perpendicular_axis(delta)
        return Result.new(Kind::Cyclic, 2, axis, 0.0, Math::PI, 1.0, all_ids)
      end
      origin = points.reduce(Vec3::ZERO) { |sum, point| sum + point } / points.size
      vectors = points.map { |point| point - origin }
      normal = Vec3::ZERO
      vectors.each_with_index do |a, i|
        ((i + 1)...vectors.size).each do |j|
          cross = a.cross(vectors[j])
          normal = cross if cross.norm > normal.norm
        end
      end
      return if normal.norm < 1e-6
      axis = normal.normalize
      radial = vectors.map { |vector| vector - axis * vector.dot(axis) }
      radii = radial.map(&.norm)
      mean_radius = radii.sum / radii.size
      return if mean_radius < 1e-6
      plane_error = vectors.max_of(&.dot(axis).abs) / mean_radius
      angular = radial.map { |vector| Math.atan2(axis.dot(radial[0].cross(vector)), radial[0].dot(vector)) }
      sorted = angular.sort
      gaps = sorted.each_with_index.map do |angle, i|
        following = sorted[(i + 1) % sorted.size] + (i == sorted.size - 1 ? 2.0 * Math::PI : 0.0)
        following - angle
      end.to_a.sort
      gap = 2.0 * Math::PI / points.size
      gap_error = gaps.max_of { |value| (value - gap).abs / gap }
      radius_error = radii.max_of { |radius| (radius - mean_radius).abs / mean_radius }
      error = {plane_error, gap_error, radius_error}.max
      if error <= tolerance
        return Result.new(Kind::Cyclic, points.size, axis, 0.0, gap, 1.0 - error, all_ids)
      end
      if points.size == 4 && antipodal_pairs?(vectors, mean_radius, tolerance)
        return Result.new(Kind::Dihedral, 2, axis, 0.0, Math::PI, 0.5, all_ids)
      end
      # Ordered operator copies form a helix when their projections advance
      # steadily and their radial angular increments are consistent.
      end_to_end = points.last - points.first
      helix_axis = end_to_end.norm > 1e-6 ? end_to_end.normalize : axis
      helix_radial = vectors.map { |vector| vector - helix_axis * vector.dot(helix_axis) }
      if helix_radial.all? { |vector| vector.norm > 1e-6 }
        angles = helix_radial.map { |vector| Math.atan2(helix_axis.dot(helix_radial[0].cross(vector)), helix_radial[0].dot(vector)) }
        axial = vectors.map(&.dot(helix_axis))
      else
        angles = [] of Float64
        axial = [] of Float64
      end
      rises = axial.each_cons(2).map { |pair| pair[1] - pair[0] }.to_a
      steps = angles.each_cons(2).map do |pair|
        step_delta = pair[1] - pair[0]
        step_delta < -Math::PI ? step_delta + 2.0 * Math::PI : (step_delta > Math::PI ? step_delta - 2.0 * Math::PI : step_delta)
      end.to_a
      if points.size >= 3 && rises.all? { |value| value.abs > 1e-4 } && steps.size > 1
        mean_rise = rises.sum / rises.size
        mean_step = steps.sum / steps.size
        rise_error = rises.max_of { |value| (value - mean_rise).abs / mean_rise.abs }
        step_error = steps.max_of { |value| (value - mean_step).abs / {mean_step.abs, 1e-4}.max }
        if rise_error <= tolerance && step_error <= tolerance
          return Result.new(Kind::Helical, points.size, helix_axis, mean_rise, mean_step,
            1.0 - {rise_error, step_error}.max, all_ids)
        end
      end
      nil
    end

    private def self.perpendicular_axis(vector : Vec3) : Vec3
      return Vec3.new(0.0, 0.0, 1.0) if vector.norm < 1e-6
      candidate = vector.cross(Vec3.new(0.0, 0.0, 1.0))
      candidate = vector.cross(Vec3.new(1.0, 0.0, 0.0)) if candidate.norm < 1e-6
      candidate.normalize
    end

    private def self.antipodal_pairs?(vectors : Array(Vec3), radius : Float64,
                                      tolerance : Float64) : Bool
      used = Array(Bool).new(vectors.size, false)
      pairs = 0
      vectors.each_with_index do |vector, i|
        next if used[i]
        ((i + 1)...vectors.size).each do |j|
          next if used[j]
          next unless (vector + vectors[j]).norm <= tolerance * radius
          used[i] = true
          used[j] = true
          pairs += 1
          break
        end
      end
      pairs == 2
    end

    private def self.rotation_angle_axis(rotation : Mat3) : {Float64, Vec3}
      cosine = ((rotation.trace - 1.0) / 2.0).clamp(-1.0, 1.0)
      angle = Math.acos(cosine)
      if Math.sin(angle) > 1e-6
        axis = Vec3.new(rotation[2, 1] - rotation[1, 2],
          rotation[0, 2] - rotation[2, 0],
          rotation[1, 0] - rotation[0, 1])
        {angle, canonical(axis.normalize)}
      elsif angle < 1e-6
        {0.0, Vec3.new(0.0, 0.0, 1.0)}
      else
        # A half turn has no skew part; recover the axis from R + I.
        columns = [
          Vec3.new(rotation[0, 0] + 1.0, rotation[1, 0], rotation[2, 0]),
          Vec3.new(rotation[0, 1], rotation[1, 1] + 1.0, rotation[2, 1]),
          Vec3.new(rotation[0, 2], rotation[1, 2], rotation[2, 2] + 1.0),
        ]
        best = columns.max_by(&.norm)
        {angle, best.norm > 1e-6 ? canonical(best.normalize) : Vec3.new(0.0, 0.0, 1.0)}
      end
    end

    private def self.canonical(axis : Vec3) : Vec3
      value = axis.normalize
      flip = value.x < -1e-9 ||
             (value.x.abs <= 1e-9 && (value.y < -1e-9 ||
                                      (value.y.abs <= 1e-9 && value.z < 0.0)))
      flip ? -value : value
    end

    private def self.cluster_axes(rotations : Array(RotationInfo),
                                  tolerance : Float64) : Array(Array(Int32))
      clusters = [] of {Vec3, Array(Int32)}
      rotations.each_with_index do |rotation, index|
        axis = canonical(rotation.axis)
        found = nil.as(Int32?)
        clusters.each_with_index do |(representative, _), i|
          next if representative.dot(axis).abs < Math.cos(tolerance)
          found = i
          break
        end
        if i = found
          clusters[i][1] << index
        else
          clusters << {axis, [index]}
        end
      end
      clusters.map { |(_, indices)| indices }
    end

    private def self.rotational_order(rotations : Array(RotationInfo)) : Int32?
      angles = rotations.map(&.angle).reject { |angle| angle < 1e-3 }
      return if angles.empty?
      order = (2.0 * Math::PI / angles.min).round.to_i
      order >= 2 ? order : nil
    end

    private def self.angle_multiple?(angle : Float64, order : Int32,
                                     tolerance : Float64) : Bool
      step = 2.0 * Math::PI / order
      ratio = angle / step
      (ratio - ratio.round).abs <= tolerance
    end

    private def self.mean_axis(rotations : Array(RotationInfo)) : Vec3
      sum = rotations.reduce(Vec3::ZERO) { |total, rotation| total + canonical(rotation.axis) }
      sum.norm > 1e-6 ? sum.normalize : canonical(rotations.first.axis)
    end

    private def self.axial_rise(rotations : Array(RotationInfo), axis : Vec3) : Float64
      minimum = rotations.min_of(&.angle)
      steps = rotations.select { |rotation| (rotation.angle - minimum).abs <= 1e-3 }
      steps.map(&.translation.dot(axis)).max_by(&.abs) || 0.0
    end

    private def self.perpendicular_twofold_count(rotations : Array(RotationInfo),
                                                 axis : Vec3,
                                                 tolerance : Float64) : Int32
      representatives = [] of Vec3
      rotations.each do |rotation|
        next if (rotation.angle - Math::PI).abs > tolerance
        candidate = canonical(rotation.axis)
        next if candidate.dot(axis).abs > Math.sin(tolerance)
        next if representatives.any? { |other| other.dot(candidate).abs >= Math.cos(tolerance) }
        representatives << candidate
      end
      representatives.size
    end

    private def self.confidence(rotations : Array(RotationInfo), axis : Vec3,
                                order : Int32, tolerance : Float64,
                                max_rmsd : Float64) : Float64
      rmsd_error = rotations.max_of(&.rmsd) / max_rmsd
      step = 2.0 * Math::PI / order
      angle_error = rotations.max_of do |rotation|
        ratio = rotation.angle / step
        (ratio - ratio.round).abs
      end
      axis_error = rotations.max_of do |rotation|
        Math.acos(canonical(rotation.axis).dot(axis).clamp(-1.0, 1.0)) / tolerance
      end
      (1.0 - {rmsd_error, angle_error, axis_error}.max).clamp(0.0, 1.0)
    end
  end

  # Internal structural repeat search over non-overlapping windows in one
  # chain. A hit requires a rigid CA superposition below the RMSD threshold;
  # the result is a prediction, not an annotated repeat family.
  module InternalRepeats
    record Repeat, first_start : Int32, second_start : Int32, length : Int32,
      rmsd : Float64, sequence_identity : Float64 do
      def predicted? : Bool
        true
      end
    end

    def self.find(chain : Chain, *, min_length : Int32 = 12, max_length : Int32 = 80,
                  max_rmsd : Float64 = 3.5, min_sequence_identity : Float64 = 0.0) : Array(Repeat)
      raise ArgumentError.new("min_length must be at least 3") if min_length < 3
      raise ArgumentError.new("max_length must be at least min_length") if max_length < min_length
      raise ArgumentError.new("max_rmsd must be positive") if max_rmsd <= 0
      raise ArgumentError.new("min_sequence_identity must be between 0 and 1") unless 0.0 <= min_sequence_identity <= 1.0
      residues = chain.residues.select(&.amino_acid?)
      coords = residues.map { |residue| residue["CA"]?.try(&.coord) }
      sequence = residues.map(&.one_letter)
      hits = [] of Repeat
      length = min_length
      while length <= max_length && length * 2 <= coords.size
        0.upto(coords.size - length * 2) do |i|
          ((i + length)..(coords.size - length)).each do |j|
            a = coords[i, length].compact
            b = coords[j, length].compact
            next unless a.size == length && b.size == length
            identity = (0...length).count { |k| sequence[i + k] == sequence[j + k] }.to_f / length
            next if identity < min_sequence_identity
            rmsd = Superposition.kabsch(a, b).rmsd
            next if rmsd > max_rmsd
            hits << Repeat.new(i + 1, j + 1, length, rmsd, identity)
          end
        end
        length += 1
      end
      # Prefer longer, better-fitted repeat pairs and suppress nested hits.
      hits.sort_by! { |hit| {-hit.length, hit.rmsd, hit.first_start, hit.second_start} }
      chosen = [] of Repeat
      hits.each do |hit|
        overlap = chosen.any? do |other|
          first_overlap = hit.first_start < other.first_start + other.length && other.first_start < hit.first_start + hit.length
          second_overlap = hit.second_start < other.second_start + other.length && other.second_start < hit.second_start + hit.length
          first_overlap && second_overlap
        end
        chosen << hit unless overlap
      end
      chosen.sort_by { |hit| {hit.first_start, hit.second_start} }
    end
  end
end
