require "../../errors"
require "../../tree"

module Bio::Newick
  # Where `Writer` puts a node's support value.
  enum SupportStyle
    # In brackets after the branch length, as Molphy and BioRuby write it:
    # `a:0.5[98]`. `Reader` reads it back by default.
    Molphy
    # As the label of a node with children, in place of its name:
    # `(a,b)98:0.5`, read back with `internal_labels: :support`. A node with
    # children cannot have both a name and support; a leaf's support is
    # written as for `Molphy`.
    Label
    # As an NHX `B` tag, first among the node's tags: `a:0.5[&&NHX:B=98]`.
    NHX
    # Not written.
    None
  end

  # Writes `Bio::Tree`s as Newick, one tree per line ending in `;`.
  #
  # ```
  # tree = Bio::Newick.parse("((human:0.5,chimp:0.5)apes:0.25[98],'house mouse':1.5)root;")
  # io = IO::Memory.new
  # Bio::Newick::Writer.new(io) << tree
  # io.to_s     # => "((human:0.5,chimp:0.5)apes:0.25[98],house_mouse:1.5)root;\n"
  # tree.to_nhx # => "((human:0.5,chimp:0.5)apes:0.25[&&NHX:B=98],house_mouse:1.5)root;\n"
  # tree.to_newick(indent: "  ")
  # # => "(\n  (\n    human:0.5,\n    chimp:0.5\n  )apes:0.25[98],\n  house_mouse:1.5\n)root;\n"
  # ```
  #
  # By default, `Reader` reads what the writer writes back to an equal tree:
  # the same shape, children in the same order, and the same names, branch
  # lengths (as `Float64`, exactly), root distance, support, NHX tags,
  # comments, and `Tree#rooted`. Node identity is not kept.
  #
  # * A name is written unquoted when it can be, with spaces as `_`.
  #   Otherwise it is quoted with `'`, a `'` inside doubled: a name that is
  #   empty or holds `_`, whitespace other than a space, a control
  #   character, or one of `( ) [ ] ' : ; ,`. A node without a name has no
  #   label.
  # * Numbers are written in the shortest form that reads back to the same
  #   `Float64`, without a trailing `.0` (`0.5`, `98`, `1.0e-5`).
  # * NHX tags are written as `[&&NHX:key=value:...]` in their order, then
  #   each comment in its own brackets.
  # * `Tree#rooted` is written as `[&R] ` or `[&U] ` before the tree.
  #
  # Differences from BioRuby's `output_newick` and `output_nhx`: children keep
  # their order in the tree instead of being sorted by name; the tree is on
  # one line unless *indent* is given (BioRuby indents with two spaces); the
  # length above the root is written; and NHX tags are not sorted.
  #
  # A tree the reader could not read back unchanged raises `ArgumentError`
  # before anything is written: a single node with nothing to write (`;` is
  # not a tree), a comment that is a number, starts with `&&NHX`, or has
  # unbalanced brackets, `&R` or `&U` as the first thing in the tree, an NHX tag that cannot be written (see
  # `Bio::Newick`), a `B` tag that is not a number or differs from the
  # node's support, or, with `SupportStyle::Label`, a node with children
  # that has both a name and support. Options that leave data out
  # (`branch_lengths: false`, `nhx: false`, `comments: false`,
  # `support: :none`) skip the checks on what they leave out.
  #
  # The writer does not close or flush *io*; use `.open` to write a file by
  # path.
  class Writer
    # The text written once per level of depth before each node, or `nil` to
    # write each tree on one line.
    getter indent : String?

    # Where support values go.
    getter support : SupportStyle

    # Whether branch lengths are written.
    getter? branch_lengths : Bool

    # Whether NHX tags are written.
    getter? nhx : Bool

    # Whether comments are written.
    getter? comments : Bool

    private DIGITS   = /\A[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?\z/
    private NHX_KEY  = /\A[^\s:=\[\]]+\z/
    private NHX_TEXT = /\A(?:[^\s:\[\]\x00-\x1f\x7f](?:[^:\[\]\x00-\x1f\x7f]*[^\s:\[\]\x00-\x1f\x7f])?)?\z/

    # Raises `ArgumentError` if *indent* holds anything other than spaces and
    # tabs.
    def initialize(@io : IO, *, @indent : String? = nil, @support : SupportStyle = :molphy,
                   @branch_lengths : Bool = true, @nhx : Bool = true, @comments : Bool = true)
      if (text = @indent) && !text.each_char.all? { |char| char == ' ' || char == '\t' }
        raise ArgumentError.new("indent must be spaces and tabs, not #{text.inspect}")
      end
    end

    # Creates the file at *path*, yields a writer over it, and closes the file
    # when the block returns.
    def self.open(path : Path | String, *, indent : String? = nil, support : SupportStyle = :molphy,
                  branch_lengths : Bool = true, nhx : Bool = true, comments : Bool = true,
                  & : Writer -> T) : T forall T
      File.open(path, "wb") do |file|
        yield new(file, indent: indent, support: support, branch_lengths: branch_lengths, nhx: nhx, comments: comments)
      end
    end

    # Writes *tree* and returns `self`.
    def write(tree : Tree) : self
      @io << String.build { |text| format(tree, text) }
      self
    end

    # :ditto:
    def <<(tree : Tree) : self
      write(tree)
    end

    private def format(tree : Tree, io : String::Builder) : Nil
      case tree.rooted
      when true  then io << "[&R] "
      when false then io << "[&U] "
      end
      start = io.bytesize

      newline = @indent ? "\n" : ""
      # Iterative, so a deep tree cannot overflow the stack. An entry is a
      # node to open or close at its depth, or `nil` for the `,` between
      # siblings.
      stack = [{tree.root.as(Tree::Node?), 0, false}]
      while entry = stack.pop?
        node, depth, closing = entry
        unless node
          io << ',' << newline
          next
        end
        children = tree.child_edges(node)
        if closing
          io << newline
          pad(io, depth)
          io << ')'
          label(io, tree, node, true, start)
        elsif children.empty?
          pad(io, depth)
          label(io, tree, node, false, start)
        else
          pad(io, depth)
          io << '(' << newline
          stack << {node, depth, true}
          children.reverse_each.with_index do |edge, i|
            stack << {nil, 0, false} unless i == 0
            stack << {edge.child, depth + 1, false}
          end
        end
      end

      if io.bytesize == start
        raise ArgumentError.new("Cannot write a tree of one node without a label, length, or annotation as Newick")
      end
      io << ";\n"
    end

    private def pad(io : IO, depth : Int32) : Nil
      if text = @indent
        depth.times { io << text }
      end
    end

    # Writes everything after a node's children: label, length, support,
    # NHX tags, and comments.
    private def label(io : String::Builder, tree : Tree, node : Tree::Node, internal : Bool, start : Int32) : Nil
      support = @support.none? ? nil : node.support
      # Support not yet written, once a label may have taken it.
      pending = write_label(io, node, internal, support)

      distance = node.same?(tree.root) ? tree.root_distance : tree.parent_edge(node).try(&.distance)
      io << ':' << number(distance) if distance && @branch_lengths

      io << '[' << number(pending) << ']' if pending && !@support.nhx?
      write_nhx(io, node, support, @support.nhx? ? pending : nil)

      if @comments
        node.comments.each do |text|
          check_comment(node, text, io.bytesize == start)
          io << '[' << text << ']'
        end
      end
    end

    # Writes the name, or the support of a node with children in `Label`
    # style. Returns the support still to write.
    private def write_label(io : IO, node : Tree::Node, internal : Bool, support : Float64?) : Float64?
      if @support.label? && internal && support
        if name = node.name
          raise ArgumentError.new("Node #{name.inspect} has both a name and support; " \
                                  "support: :label cannot write both")
        end
        io << number(support)
        return
      end
      node.name.try { |name| write_name(io, name) }
      support
    end

    # Writes the node's NHX tags, with *b_tag* as `B` first unless it has one.
    private def write_nhx(io : IO, node : Tree::Node, support : Float64?, b_tag : Float64?) : Nil
      tags = @nhx ? node.nhx : Slice({String, String}).empty
      check_nhx(node, tags, support)
      b_tag = nil if tags.any? { |(key, _)| key == "B" }
      return if tags.empty? && b_tag.nil?
      io << "[&&NHX"
      io << ":B=" << number(b_tag) if b_tag
      tags.each { |(key, value)| io << ':' << key << '=' << value }
      io << ']'
    end

    private def check_nhx(node : Tree::Node, tags : Slice({String, String}), support : Float64?) : Nil
      tags.each do |(key, value)|
        unless key.matches?(NHX_KEY) && value.matches?(NHX_TEXT)
          raise ArgumentError.new("Cannot write NHX tag #{key.inspect}=#{value.inspect} of node #{node.inspect}")
        end
        next unless key == "B"
        unless value.matches?(DIGITS) && support && value.to_f? == support
          raise ArgumentError.new("NHX tag B=#{value} of node #{node.inspect} is not its support")
        end
      end
    end

    # *first* is whether the comment would be the first thing in the tree.
    private def check_comment(node : Tree::Node, text : String, first : Bool) : Nil
      stripped = text.strip
      problem =
        if first && stripped.upcase.in?("&R", "&U")
          "would be read as the tree's rooting"
        elsif stripped.matches?(DIGITS)
          "would be read as support"
        elsif stripped.starts_with?("&&NHX")
          "would be read as NHX tags"
        elsif !balanced?(text)
          "has unbalanced brackets"
        end
      raise ArgumentError.new("Comment #{text.inspect} of node #{node.inspect} #{problem}") if problem
    end

    private def balanced?(text : String) : Bool
      depth = 0
      text.each_char do |char|
        if char == '['
          depth += 1
        elsif char == ']'
          depth -= 1
          return false if depth < 0
        end
      end
      depth == 0
    end

    private def write_name(io : IO, name : String) : Nil
      if name.empty? || name.each_char.any? { |char| quote?(char) }
        io << '\''
        name.each_char { |char| char == '\'' ? (io << "''") : (io << char) }
        io << '\''
      else
        name.each_char { |char| io << (char == ' ' ? '_' : char) }
      end
    end

    private def quote?(char : Char) : Bool
      case char
      when '(', ')', '[', ']', '\'', ':', ';', ',', '_'
        true
      when ' '
        false
      else
        char.ascii_control? || char.ascii_whitespace?
      end
    end

    # The shortest text that reads back to *value*, without a trailing `.0`.
    private def number(value : Float64) : String
      text = value.to_s
      text.ends_with?(".0") ? text[0...-2] : text
    end
  end
end

class Bio::Tree
  # Returns this tree as Newick. The options are those of
  # `Bio::Newick::Writer`.
  def to_newick(*, indent : String? = nil, support : Bio::Newick::SupportStyle = :molphy,
                branch_lengths : Bool = true, nhx : Bool = true, comments : Bool = true) : String
    String.build do |io|
      Bio::Newick::Writer.new(io, indent: indent, support: support, branch_lengths: branch_lengths,
        nhx: nhx, comments: comments).write(self)
    end
  end

  # Returns this tree as NHX: Newick with support written as the NHX `B`
  # tag.
  def to_nhx(*, indent : String? = nil) : String
    to_newick(indent: indent, support: :nhx)
  end

  # Returns this tree as `"newick"` (`#to_newick`) or `"nhx"` (`#to_nhx`), as
  # BioRuby's `output(:newick)` and `output(:nhx)` do.
  #
  # Raises `Bio::UnknownFormatError` for any other format.
  def output(format : String | Symbol) : String
    case format.to_s.downcase
    when "newick" then to_newick
    when "nhx"    then to_nhx
    else               raise Bio::UnknownFormatError.new(format.to_s, ["newick", "nhx"])
    end
  end
end
