module Bio
  # Structures: the SMCRA model, readers and writers, geometry, and spatial
  # analysis. See `Bio::Structure`.
  module Structure
    # A point or vector in three dimensions (ångströms for coordinates).
    # Immutable; arithmetic returns new values.
    struct Vec3
      getter x : Float64
      getter y : Float64
      getter z : Float64

      def initialize(@x : Float64, @y : Float64, @z : Float64)
      end

      def self.new(x : Number, y : Number, z : Number) : Vec3
        new(x.to_f64, y.to_f64, z.to_f64)
      end

      ZERO = Vec3.new(0.0, 0.0, 0.0)

      def +(o : Vec3) : Vec3
        Vec3.new(@x + o.x, @y + o.y, @z + o.z)
      end

      def -(o : Vec3) : Vec3
        Vec3.new(@x - o.x, @y - o.y, @z - o.z)
      end

      def - : Vec3
        Vec3.new(-@x, -@y, -@z)
      end

      def *(s : Number) : Vec3
        Vec3.new(@x * s, @y * s, @z * s)
      end

      def /(s : Number) : Vec3
        Vec3.new(@x / s, @y / s, @z / s)
      end

      def dot(o : Vec3) : Float64
        @x * o.x + @y * o.y + @z * o.z
      end

      def cross(o : Vec3) : Vec3
        Vec3.new(@y * o.z - @z * o.y, @z * o.x - @x * o.z, @x * o.y - @y * o.x)
      end

      def norm2 : Float64
        dot(self)
      end

      def norm : Float64
        Math.sqrt(norm2)
      end

      def distance(o : Vec3) : Float64
        (self - o).norm
      end

      def distance2(o : Vec3) : Float64
        (self - o).norm2
      end

      # The unit vector in this direction. Raises `ArgumentError` for the
      # zero vector.
      def normalize : Vec3
        n = norm
        raise ArgumentError.new("Cannot normalize a zero vector") if n == 0.0
        self / n
      end

      # The angle in radians (0 to π) between this vector and *o*. Raises
      # `ArgumentError` if either is the zero vector.
      def angle(o : Vec3) : Float64
        d = norm * o.norm
        raise ArgumentError.new("The angle with a zero vector is undefined") if d == 0.0
        Math.acos((dot(o) / d).clamp(-1.0, 1.0))
      end

      def [](i : Int) : Float64
        case i
        when 0 then @x
        when 1 then @y
        when 2 then @z
        else        raise IndexError.new("Vec3 index #{i} is not 0, 1, or 2")
        end
      end

      def to_a : Array(Float64)
        [@x, @y, @z]
      end

      def close?(o : Vec3, tol : Float64 = 1e-9) : Bool
        (self - o).norm <= tol
      end

      def to_s(io : IO) : Nil
        io << "Vec3[" << @x << ", " << @y << ", " << @z << ']'
      end

      def inspect(io : IO) : Nil
        to_s(io)
      end

      # The angle in radians at *b* between *a* and *c*, in 0 to π.
      def self.angle(a : Vec3, b : Vec3, c : Vec3) : Float64
        (a - b).angle(c - b)
      end

      # The signed dihedral angle in radians (-π to π) about the bond *b*–*c*,
      # in the IUPAC convention (a trans arrangement is ±π, cis is 0). Raises
      # `ArgumentError` when three consecutive points are collinear.
      def self.dihedral(a : Vec3, b : Vec3, c : Vec3, d : Vec3) : Float64
        b1 = b - a
        b2 = c - b
        b3 = d - c
        n1 = b1.cross(b2)
        n2 = b2.cross(b3)
        raise ArgumentError.new("Dihedral angle of collinear points is undefined") if n1.norm2 < 1e-24 || n2.norm2 < 1e-24
        Math.atan2(b2.norm * b1.dot(n2), n1.dot(n2))
      end
    end

    # A 3×3 matrix, row-major.
    struct Mat3
      getter m : StaticArray(Float64, 9)

      def initialize(@m : StaticArray(Float64, 9))
      end

      def self.new(*v : Number) : Mat3
        raise ArgumentError.new("Mat3 needs 9 values") unless v.size == 9
        a = StaticArray(Float64, 9).new(0.0)
        v.each_with_index { |e, i| a[i] = e.to_f64 }
        new(a)
      end

      def self.identity : Mat3
        new(1, 0, 0, 0, 1, 0, 0, 0, 1)
      end

      def self.zero : Mat3
        new(0, 0, 0, 0, 0, 0, 0, 0, 0)
      end

      def self.from_columns(a : Vec3, b : Vec3, c : Vec3) : Mat3
        new(a.x, b.x, c.x, a.y, b.y, c.y, a.z, b.z, c.z)
      end

      # The rotation by *angle* radians about *axis* (right-handed).
      def self.rotation(axis : Vec3, angle : Float64) : Mat3
        u = axis.normalize
        c = Math.cos(angle)
        s = Math.sin(angle)
        t = 1.0 - c
        new(
          t * u.x * u.x + c, t * u.x * u.y - s * u.z, t * u.x * u.z + s * u.y,
          t * u.x * u.y + s * u.z, t * u.y * u.y + c, t * u.y * u.z - s * u.x,
          t * u.x * u.z - s * u.y, t * u.y * u.z + s * u.x, t * u.z * u.z + c)
      end

      @[AlwaysInline]
      def [](row : Int, col : Int) : Float64
        @m[row * 3 + col]
      end

      def row(i : Int) : Vec3
        Vec3.new(@m[i * 3], @m[i * 3 + 1], @m[i * 3 + 2])
      end

      def col(j : Int) : Vec3
        Vec3.new(@m[j], @m[3 + j], @m[6 + j])
      end

      def *(v : Vec3) : Vec3
        Vec3.new(row(0).dot(v), row(1).dot(v), row(2).dot(v))
      end

      def *(o : Mat3) : Mat3
        a = StaticArray(Float64, 9).new(0.0)
        3.times do |i|
          3.times do |j|
            a[i * 3 + j] = self[i, 0] * o[0, j] + self[i, 1] * o[1, j] + self[i, 2] * o[2, j]
          end
        end
        Mat3.new(a)
      end

      def *(s : Number) : Mat3
        a = StaticArray(Float64, 9).new(0.0)
        9.times { |i| a[i] = @m[i] * s }
        Mat3.new(a)
      end

      def +(o : Mat3) : Mat3
        a = StaticArray(Float64, 9).new(0.0)
        9.times { |i| a[i] = @m[i] + o.m[i] }
        Mat3.new(a)
      end

      def transpose : Mat3
        Mat3.new(@m[0], @m[3], @m[6], @m[1], @m[4], @m[7], @m[2], @m[5], @m[8])
      end

      def det : Float64
        self[0, 0] * (self[1, 1] * self[2, 2] - self[1, 2] * self[2, 1]) -
          self[0, 1] * (self[1, 0] * self[2, 2] - self[1, 2] * self[2, 0]) +
          self[0, 2] * (self[1, 0] * self[2, 1] - self[1, 1] * self[2, 0])
      end

      def trace : Float64
        @m[0] + @m[4] + @m[8]
      end

      # The largest absolute difference between elements.
      def max_diff(o : Mat3) : Float64
        d = 0.0
        9.times { |i| d = {d, (@m[i] - o.m[i]).abs}.max }
        d
      end

      def to_a : Array(Array(Float64))
        [[@m[0], @m[1], @m[2]], [@m[3], @m[4], @m[5]], [@m[6], @m[7], @m[8]]]
      end

      # The singular value decomposition `self = U · diag(S) · Vᵀ`, by one-sided
      # Jacobi rotations. `S` is in descending order and non-negative; `U` and
      # `V` are orthogonal (each may have determinant -1). Columns of `U` for
      # zero singular values are completed to an orthonormal basis, so the
      # decomposition also holds for rank-deficient matrices (collinear or
      # coplanar point sets).
      def svd : {Mat3, Vec3, Mat3}
        # Work on columns of A; accumulate rotations in V.
        cols = [col(0), col(1), col(2)]
        v = [Vec3.new(1, 0, 0), Vec3.new(0, 1, 0), Vec3.new(0, 0, 1)]
        scale = {@m.max_of(&.abs), 1e-300}.max
        60.times do
          rotated = false
          [{0, 1}, {0, 2}, {1, 2}].each do |(p, q)|
            alpha = cols[p].norm2
            beta = cols[q].norm2
            gamma = cols[p].dot(cols[q])
            if gamma.abs > 1e-15 * Math.sqrt(alpha * beta) && gamma.abs > 1e-300 * scale
              rotated = true
              zeta = (beta - alpha) / (2.0 * gamma)
              t = (zeta >= 0 ? 1.0 : -1.0) / (zeta.abs + Math.sqrt(1.0 + zeta * zeta))
              c = 1.0 / Math.sqrt(1.0 + t * t)
              s = c * t
              cp = cols[p]
              cq = cols[q]
              cols[p] = cp * c - cq * s
              cols[q] = cp * s + cq * c
              vp = v[p]
              vq = v[q]
              v[p] = vp * c - vq * s
              v[q] = vp * s + vq * c
            end
          end
          break unless rotated
        end
        sing = cols.map(&.norm)
        order = [0, 1, 2].sort_by { |i| -sing[i] }
        s_sorted = Vec3.new(sing[order[0]], sing[order[1]], sing[order[2]])
        v_cols = order.map { |i| v[i] }
        tol = s_sorted.x * 1e-12
        u_cols = [] of Vec3
        order.each_with_index do |i, k|
          if sing[i] > tol && sing[i] > 1e-300
            u_cols << cols[i] / sing[i]
          else
            u_cols << Mat3.complete_basis(u_cols, k)
          end
        end
        {Mat3.from_columns(u_cols[0], u_cols[1], u_cols[2]), s_sorted, Mat3.from_columns(v_cols[0], v_cols[1], v_cols[2])}
      end

      # A unit vector orthogonal to the first *k* vectors of *basis* (k is 0,
      # 1, or 2), orthogonal to each other.
      protected def self.complete_basis(basis : Array(Vec3), k : Int32) : Vec3
        case k
        when 0
          Vec3.new(1, 0, 0)
        when 1
          a = basis[0]
          axis = a.x.abs <= a.y.abs && a.x.abs <= a.z.abs ? Vec3.new(1, 0, 0) : (a.y.abs <= a.z.abs ? Vec3.new(0, 1, 0) : Vec3.new(0, 0, 1))
          (axis - a * a.dot(axis)).normalize
        else
          basis[0].cross(basis[1]).normalize
        end
      end

      def to_s(io : IO) : Nil
        io << "Mat3" << to_a
      end
    end

    # A rigid motion `p' = rotation · p + translation` (column-vector
    # convention: `rotation` multiplies a coordinate on its right).
    struct Transform
      getter rotation : Mat3
      getter translation : Vec3

      def initialize(@rotation : Mat3 = Mat3.identity, @translation : Vec3 = Vec3::ZERO)
      end

      def self.identity : Transform
        new
      end

      def apply(p : Vec3) : Vec3
        @rotation * p + @translation
      end

      # The transform that applies *other* first, then this one.
      def compose(other : Transform) : Transform
        Transform.new(@rotation * other.rotation, @rotation * other.translation + @translation)
      end

      def inverse : Transform
        rt = @rotation.transpose
        Transform.new(rt, -(rt * @translation))
      end
    end

    # Eigen decomposition of a real symmetric *n*×*n* matrix by cyclic Jacobi
    # rotations. Returns eigenvalues (descending) and the matching eigenvectors
    # as the columns of the second matrix (row-major `Array(Array(Float64))`).
    def self.symmetric_eigen(matrix : Array(Array(Float64))) : {Array(Float64), Array(Array(Float64))}
      n = matrix.size
      a = matrix.map(&.dup)
      v = Array.new(n) { |i| Array.new(n) { |j| i == j ? 1.0 : 0.0 } }
      100.times do
        off = 0.0
        n.times { |i| (i + 1...n).each { |j| off += a[i][j] * a[i][j] } }
        break if off < 1e-30
        n.times do |p|
          (p + 1...n).each do |q|
            next if a[p][q].abs < 1e-300
            theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q])
            t = (theta >= 0 ? 1.0 : -1.0) / (theta.abs + Math.sqrt(theta * theta + 1.0))
            c = 1.0 / Math.sqrt(t * t + 1.0)
            s = t * c
            n.times do |k|
              akp = a[k][p]
              akq = a[k][q]
              a[k][p] = c * akp - s * akq
              a[k][q] = s * akp + c * akq
            end
            n.times do |k|
              apk = a[p][k]
              aqk = a[q][k]
              a[p][k] = c * apk - s * aqk
              a[q][k] = s * apk + c * aqk
            end
            n.times do |k|
              vkp = v[k][p]
              vkq = v[k][q]
              v[k][p] = c * vkp - s * vkq
              v[k][q] = s * vkp + c * vkq
            end
          end
        end
      end
      order = (0...n).to_a.sort_by { |i| -a[i][i] }
      values = order.map { |i| a[i][i] }
      vectors = Array.new(n) { |r| order.map { |c| v[r][c] } }
      {values, vectors}
    end
  end
end
