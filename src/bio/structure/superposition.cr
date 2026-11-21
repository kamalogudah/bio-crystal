require "./entities"

module Bio::Structure
  # Optimal rigid superposition of two equally long point sets.
  #
  # ```
  # r = Bio::Structure::Superposition.kabsch(fixed, moving)
  # r.rmsd                          # root-mean-square deviation after fitting
  # r.transform.apply(moving.first) # a point moved onto the fixed set
  # ```
  #
  # `transform` maps the *moving* set onto the *fixed* one
  # (`p' = R·p + t`, `R` a proper rotation, determinant +1: a mirror image is
  # never returned). `kabsch` uses the singular value decomposition of the
  # covariance matrix; `qcp` (Theobald's quaternion characteristic polynomial
  # method) finds the largest eigenvalue of Horn's 4×4 matrix by Newton
  # iteration, so it gives the RMSD without forming a rotation. Both are
  # unweighted and agree to about 1e-9 Å on well-conditioned input.
  #
  # Sets with fewer than 3 points, or of different sizes, raise
  # `ArgumentError`. Collinear sets have a rotation about their axis free;
  # one valid choice is returned.
  module Superposition
    struct Result
      getter transform : Transform
      getter rmsd : Float64

      def initialize(@transform : Transform, @rmsd : Float64)
      end

      def rotation : Mat3
        @transform.rotation
      end

      def translation : Vec3
        @transform.translation
      end
    end

    def self.centroid(points : Array(Vec3)) : Vec3
      raise ArgumentError.new("Cannot take the centroid of no points") if points.empty?
      sum = Vec3::ZERO
      points.each { |p| sum += p }
      sum / points.size
    end

    # The RMSD between *a* and *b* as they are (no fitting).
    def self.rmsd(a : Array(Vec3), b : Array(Vec3)) : Float64
      check(a, b, 1)
      sum = 0.0
      a.each_with_index { |p, i| sum += p.distance2(b[i]) }
      Math.sqrt(sum / a.size)
    end

    private def self.check(a : Array(Vec3), b : Array(Vec3), min : Int32) : Nil
      raise ArgumentError.new("Point sets differ in size: #{a.size} and #{b.size}") unless a.size == b.size
      raise ArgumentError.new("At least #{min} points are needed, got #{a.size}") if a.size < min
    end

    def self.kabsch(fixed : Array(Vec3), moving : Array(Vec3)) : Result
      check(fixed, moving, 3)
      cf = centroid(fixed)
      cm = centroid(moving)
      h = Mat3.zero.m.clone
      fixed.each_with_index do |f, i|
        m = moving[i] - cm
        d = f - cf
        h[0] += m.x * d.x; h[1] += m.x * d.y; h[2] += m.x * d.z
        h[3] += m.y * d.x; h[4] += m.y * d.y; h[5] += m.y * d.z
        h[6] += m.z * d.x; h[7] += m.z * d.y; h[8] += m.z * d.z
      end
      u, _s, v = Mat3.new(h).svd
      vu = v * u.transpose
      d = vu.det < 0 ? -1.0 : 1.0
      rot = v * Mat3.new(1, 0, 0, 0, 1, 0, 0, 0, d) * u.transpose
      t = Transform.new(rot, cf - rot * cm)
      sum = 0.0
      moving.each_with_index { |p, i| sum += t.apply(p).distance2(fixed[i]) }
      Result.new(t, Math.sqrt(sum / fixed.size))
    end

    def self.qcp(fixed : Array(Vec3), moving : Array(Vec3)) : Result
      check(fixed, moving, 3)
      cf = centroid(fixed)
      cm = centroid(moving)
      sxx = sxy = sxz = syx = syy = syz = szx = szy = szz = 0.0
      ga = 0.0
      gb = 0.0
      fixed.each_with_index do |f, i|
        m = moving[i] - cm
        d = f - cf
        ga += m.norm2
        gb += d.norm2
        sxx += m.x * d.x; sxy += m.x * d.y; sxz += m.x * d.z
        syx += m.y * d.x; syy += m.y * d.y; syz += m.y * d.z
        szx += m.z * d.x; szy += m.z * d.y; szz += m.z * d.z
      end
      k = [
        [sxx + syy + szz, syz - szy, szx - sxz, sxy - syx],
        [syz - szy, sxx - syy - szz, sxy + syx, szx + sxz],
        [szx - sxz, sxy + syx, -sxx + syy - szz, syz + szy],
        [sxy - syx, szx + sxz, syz + szy, -sxx - syy + szz],
      ]
      # det(S) from the 3×3 cross-covariance.
      det_s = sxx * (syy * szz - syz * szy) - sxy * (syx * szz - syz * szx) + sxz * (syx * szy - syy * szx)
      sq = sxx*sxx + sxy*sxy + sxz*sxz + syx*syx + syy*syy + syz*syz + szx*szx + szy*szy + szz*szz
      c2 = -2.0 * sq
      c1 = -8.0 * det_s
      c0 = det4(k)
      lambda = (ga + gb) / 2.0
      50.times do
        l2 = lambda * lambda
        f = l2 * l2 + c2 * l2 + c1 * lambda + c0
        df = 4.0 * l2 * lambda + 2.0 * c2 * lambda + c1
        break if df.abs < 1e-300
        step = f / df
        lambda -= step
        break if step.abs < 1e-14 * {lambda.abs, 1.0}.max
      end
      q = eigenvector(k, lambda)
      # The Rayleigh quotient of the eigenvector is second-order accurate, so
      # it repairs the slow Newton convergence at a repeated root (collinear
      # sets); an eigenvector that does not satisfy K·q = λ·q is replaced by
      # the Jacobi one.
      lambda = rayleigh(k, q)
      residual = (0...4).max_of { |i| ((0...4).sum { |j| k[i][j] * q[j] } - lambda * q[i]).abs }
      if residual > 1e-9 * {ga + gb, 1.0}.max
        q = Bio::Structure.symmetric_eigen(k)[1].map { |row| row[0] }
        lambda = rayleigh(k, q)
      end
      w, x, y, z = q
      rot = Mat3.new(
        w*w + x*x - y*y - z*z, 2*(x*y - w*z), 2*(x*z + w*y),
        2*(x*y + w*z), w*w - x*x + y*y - z*z, 2*(y*z - w*x),
        2*(x*z - w*y), 2*(y*z + w*x), w*w - x*x - y*y + z*z)
      rmsd = Math.sqrt({(ga + gb - 2.0 * lambda) / fixed.size, 0.0}.max)
      Result.new(Transform.new(rot, cf - rot * cm), rmsd)
    end

    private def self.rayleigh(k : Array(Array(Float64)), q : Array(Float64)) : Float64
      sum = 0.0
      4.times { |i| 4.times { |j| sum += q[i] * k[i][j] * q[j] } }
      sum / q.sum { |x| x * x }
    end

    private def self.det4(m : Array(Array(Float64))) : Float64
      det = 0.0
      4.times do |c|
        minor = (1...4).map { |r| (0...4).reject { |cc| cc == c }.map { |cc| m[r][cc] } }
        sub = minor[0][0] * (minor[1][1] * minor[2][2] - minor[1][2] * minor[2][1]) -
              minor[0][1] * (minor[1][0] * minor[2][2] - minor[1][2] * minor[2][0]) +
              minor[0][2] * (minor[1][0] * minor[2][1] - minor[1][1] * minor[2][0])
        det += (c.even? ? 1.0 : -1.0) * m[0][c] * sub
      end
      det
    end

    # A unit eigenvector of *k* for *lambda*: the largest row of the adjugate
    # of `k - λI`, else (a degenerate maximum) the Jacobi decomposition's.
    private def self.eigenvector(k : Array(Array(Float64)), lambda : Float64) : Array(Float64)
      a = k.map_with_index { |row, i| row.map_with_index { |v, j| i == j ? v - lambda : v } }
      best = nil
      best_norm = 0.0
      4.times do |r|
        # Cofactors of row r give a vector in the null space.
        vec = (0...4).map do |c|
          minor = (0...4).reject { |rr| rr == r }.map { |rr| (0...4).reject { |cc| cc == c }.map { |cc| a[rr][cc] } }
          det3 = minor[0][0] * (minor[1][1] * minor[2][2] - minor[1][2] * minor[2][1]) -
                 minor[0][1] * (minor[1][0] * minor[2][2] - minor[1][2] * minor[2][0]) +
                 minor[0][2] * (minor[1][0] * minor[2][1] - minor[1][1] * minor[2][0])
          ((r + c).even? ? 1.0 : -1.0) * det3
        end
        n = Math.sqrt(vec.sum { |v| v * v })
        if n > best_norm
          best_norm = n
          best = vec
        end
      end
      scale = k.sum { |row| row.sum(&.abs) }
      if (b = best) && best_norm > 1e-9 * {scale, 1.0}.max * 1e-3
        return b.map { |v| v / best_norm }
      end
      Bio::Structure.symmetric_eigen(k)[1].map { |row| row[0] }
    end
  end

  # Superimposes one set of atoms on another.
  #
  # ```
  # sup = Bio::Structure::Superimposer.new(fixed_atoms, moving_atoms)
  # sup.rms # => RMSD after fitting
  # sup.apply(moving_model)
  # ```
  #
  # The atoms are paired in order; sizes must match (`ArgumentError`).
  # `apply` moves every atom (all alternate locations) of the given entities
  # or atoms in place.
  class Superimposer
    getter transform : Transform
    getter rms : Float64

    def initialize(fixed : Array(Atom), moving : Array(Atom), *, method : Symbol = :kabsch)
      a = fixed.map(&.coord)
      b = moving.map(&.coord)
      r = case method
          when :kabsch then Superposition.kabsch(a, b)
          when :qcp    then Superposition.qcp(a, b)
          else              raise ArgumentError.new("Unknown superposition method #{method.inspect} (use :kabsch or :qcp)")
          end
      @transform = r.transform
      @rms = r.rmsd
    end

    def apply(atoms : Array(Atom)) : Nil
      atoms.each(&.transform!(@transform))
    end

    def apply(entity : Structure | Model | Chain | Residue | Atom) : Nil
      entity.transform!(@transform)
    end
  end
end
