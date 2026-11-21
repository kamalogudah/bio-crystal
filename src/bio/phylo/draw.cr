require "../tree"

module Bio::Phylo
  # Positions shared by the ASCII and SVG drawings: one row per leaf, in
  # preorder, and a horizontal position for each node.
  #
  # With `lengths: true` (a phylogram) a node's position is its distance from
  # the root; an unknown branch length counts as `1.0` and a negative one (as
  # neighbor joining can give) as `0.0`. With `lengths: false` (a cladogram)
  # the leaves are aligned and a node is placed by its height, the number of
  # branches to its farthest leaf. An internal node is centered between its
  # first and last child.
  # :nodoc:
  struct Layout
    getter tree : Bio::Tree
    getter x : Hash(Bio::Tree::Node, Float64)
    getter row : Hash(Bio::Tree::Node, Float64)
    getter leaf_count : Int32
    getter x_max : Float64

    def initialize(@tree : Bio::Tree, lengths : Bool)
      @x = Hash(Bio::Tree::Node, Float64).new(initial_capacity: tree.size)
      @row = Hash(Bio::Tree::Node, Float64).new(initial_capacity: tree.size)
      if lengths
        @x[tree.root] = 0.0
        tree.edges.each do |edge|
          step = edge.distance || 1.0
          @x[edge.child] = @x[edge.parent] + (step > 0.0 ? step : 0.0)
        end
      else
        height = Hash(Bio::Tree::Node, Int32).new(initial_capacity: tree.size)
        tree.postorder.each do |node|
          kids = tree.children(node)
          height[node] = kids.empty? ? 0 : 1 + kids.max_of { |kid| height[kid] }
        end
        top = height[tree.root]
        tree.each { |node| @x[node] = (top - height[node]).to_f }
      end
      @x_max = @x.values.max
      count = 0
      tree.postorder.each do |node|
        kids = tree.children(node)
        if kids.empty?
          @row[node] = count.to_f
          count += 1
        else
          @row[node] = (@row[kids.first] + @row[kids.last]) / 2.0
        end
      end
      @leaf_count = count
    end
  end

  # A plain-text drawing of a tree, root at the left.
  #
  # ```
  # puts Bio::Phylo::ASCII.draw(Bio::Newick.parse("((a:1,b:1):1,c:2);"), width: 20)
  # ```
  #
  # Every leaf is a row, separated by an empty row. A node's branch is a run
  # of `-` ending at the node; a node with children has a column of `|` from
  # its first to its last child, `+` where each child's branch joins it
  # and where its own branch ends. The leaf name follows its branch after a
  # space. Rows have no trailing spaces and the text ends with a newline.
  #
  # *width* is the number of columns the drawing may take, labels
  # included, `>= 10`. Positions follow `Layout`; each branch is at least one
  # column long, so a deep tree can come out wider than *width*. With
  # *support* (a number) or *names* set, the text is written along the
  # branch above an internal node when it fits (two `-` stay on each side).
  module ASCII
    def self.draw(tree : Bio::Tree, *, width : Int32 = 80, lengths : Bool = true,
                  names : Bool = false, support : Bool = false) : String
      raise ArgumentError.new("Width must be at least 10, not #{width}") if width < 10
      layout = Layout.new(tree, lengths)
      label_width = tree.leaves.max_of { |leaf| leaf.name.try(&.size) || 0 }
      plot = {width - label_width - 2, 2}.max
      columns = Hash(Bio::Tree::Node, Int32).new(initial_capacity: tree.size)
      columns[tree.root] = 0
      tree.edges.each do |edge|
        scaled = layout.x_max > 0.0 ? (layout.x[edge.child] / layout.x_max * (plot - 1)).round.to_i : 0
        columns[edge.child] = {scaled, columns[edge.parent] + 1}.max
      end
      rows = {(layout.leaf_count - 1) * 2 + 1, 1}.max
      row_of = Hash(Bio::Tree::Node, Int32).new
      layout.row.each { |node, r| row_of[node] = (r * 2).floor.to_i }
      far = columns.values.max
      canvas = Array.new(rows) { Array(Char).new(far + label_width + 3, ' ') }

      tree.each do |node|
        kids = tree.children(node)
        next if kids.empty?
        col = columns[node]
        top = row_of[kids.first]
        bottom = row_of[kids.last]
        (top..bottom).each { |r| canvas[r][col] = '|' }
        kids.each do |kid|
          r = row_of[kid]
          canvas[r][col] = '+'
          ((col + 1)..(columns[kid] - (tree.leaf?(kid) ? 0 : 1))).each { |c| canvas[r][c] = '-' }
        end
      end
      tree.each do |node|
        next if node.same?(tree.root)
        kid_col = columns[node]
        r = row_of[node]
        canvas[r][kid_col] = '+' unless tree.leaf?(node)
        if tree.leaf?(node)
          text = node.name || ""
          text.each_char_with_index { |ch, i| canvas[r][kid_col + 2 + i] = ch }
        else
          text = label(node, names, support)
          start = columns[tree.parent(node).not_nil!] + 1
          if !text.empty? && kid_col - start >= text.size + 4
            text.each_char_with_index { |ch, i| canvas[r][start + 2 + i] = ch }
          end
        end
      end
      if tree.leaf?(tree.root)
        (tree.root.name || "").each_char_with_index { |ch, i| canvas[0][2 + i] = ch }
      end
      String.build do |io|
        canvas.each { |line| io << line.join.rstrip << '\n' }
      end
    end

    private def self.label(node : Bio::Tree::Node, names : Bool, support : Bool) : String
      parts = [] of String
      parts << node.name.not_nil! if names && node.name
      parts << Bio::Phylo.format_number(node.support.not_nil!) if support && node.support
      parts.join(' ')
    end
  end

  # A drawing of a tree as SVG text, root at the left, with
  # byte-for-byte reproducible output.
  #
  # Leaves are *row_height* apart; with *lengths* (the default) branch lengths
  # set the horizontal scale to fit *width* (labels reserve `0.6 * font_size`
  # per character), otherwise the leaves are aligned (see `Layout`).
  # Elements come in preorder: one `<path>` for each branch and each vertical
  # connector, then the leaf names as `<text>`, then support or internal-node
  # text if asked for. Numbers have at most two decimals with trailing zeros
  # dropped. Text is XML-escaped. The length above the root is not drawn.
  module SVG
    def self.render(tree : Bio::Tree, *, width : Int32 = 640, row_height : Int32 = 20, margin : Int32 = 10,
                    font_size : Int32 = 12, lengths : Bool = true, names : Bool = false,
                    support : Bool = false) : String
      raise ArgumentError.new("Width must be larger than the margins, not #{width}") if width <= 2 * margin + 20
      raise ArgumentError.new("Row height must be positive, not #{row_height}") if row_height < 1
      layout = Layout.new(tree, lengths)
      label_width = tree.leaves.max_of { |leaf| leaf.name.try(&.size) || 0 } * font_size * 0.6
      plot = {width - 2 * margin - label_width - 6, 10.0}.max
      px = ->(node : Bio::Tree::Node) { margin + (layout.x_max > 0.0 ? layout.x[node] / layout.x_max * plot : 0.0) }
      py = ->(node : Bio::Tree::Node) { margin + (layout.row[node] + 0.5) * row_height }
      height = 2 * margin + layout.leaf_count * row_height
      f = ->(v : Float64) { Bio::Phylo.format_number(v) }
      String.build do |io|
        io << %(<svg xmlns="http://www.w3.org/2000/svg" width="#{width}" height="#{height}" viewBox="0 0 #{width} #{height}">\n)
        io << %(<g fill="none" stroke="#000000" stroke-width="1">\n)
        tree.each do |node|
          kids = tree.children(node)
          next if kids.empty?
          x = px.call(node)
          io << %(<path d="M#{f.call(x)} #{f.call(py.call(kids.first))}V#{f.call(py.call(kids.last))}"/>\n) if kids.size > 1
          kids.each do |kid|
            io << %(<path d="M#{f.call(x)} #{f.call(py.call(kid))}H#{f.call(px.call(kid))}"/>\n)
          end
        end
        io << "</g>\n"
        io << %(<g font-family="sans-serif" font-size="#{font_size}" fill="#000000" stroke="none">\n)
        tree.each do |node|
          if tree.leaf?(node)
            name = node.name || next
            io << %(<text x="#{f.call(px.call(node) + 6)}" y="#{f.call(py.call(node) + font_size * 0.35)}">#{escape(name)}</text>\n)
          end
        end
        if names || support
          tree.each do |node|
            next if tree.leaf?(node) || node.same?(tree.root)
            text = [] of String
            text << node.name.not_nil! if names && node.name
            text << Bio::Phylo.format_number(node.support.not_nil!) if support && node.support
            next if text.empty?
            io << %(<text x="#{f.call(px.call(node) - 3)}" y="#{f.call(py.call(node) - 3)}" text-anchor="end">#{escape(text.join(' '))}</text>\n)
          end
        end
        io << "</g>\n</svg>\n"
      end
    end

    private def self.escape(text : String) : String
      text.gsub('&', "&amp;").gsub('<', "&lt;").gsub('>', "&gt;").gsub('"', "&quot;")
    end
  end

  # *value* with at most two decimals, trailing zeros and a bare point dropped.
  def self.format_number(value : Float64) : String
    text = sprintf("%.2f", value)
    text = text.rstrip('0').rstrip('.') if text.includes?('.')
    text == "-0" ? "0" : text
  end
end

class Bio::Tree
  # `Bio::Phylo::ASCII.draw(self, ...)`.
  def to_ascii(**options) : String
    Bio::Phylo::ASCII.draw(self, **options)
  end

  # `Bio::Phylo::SVG.render(self, ...)`.
  def to_svg(**options) : String
    Bio::Phylo::SVG.render(self, **options)
  end
end
