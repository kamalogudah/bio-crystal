require "../errors"
require "../io/flat_file"
require "../tree"
require "./newick/writer"

module Bio
  # Newick tree input, read into `Bio::Tree`.
  #
  # ```
  # text = "((human:0.5,chimp:0.5)apes:0.25[98],'house mouse':1.5)root;"
  # tree = Bio::Newick.parse(text)
  # tree.root.name                       # => "root"
  # tree.children(tree.root).map(&.name) # => ["apes", "house mouse"]
  # apes = tree.node_named("apes").not_nil!
  # apes.support                           # => 98.0
  # tree.parent_edge(apes).try(&.distance) # => 0.25
  # human = tree.node_named("human").not_nil!
  # mouse = tree.node_named("house mouse").not_nil!
  # tree.distance(human, mouse) # => 2.25
  #
  # Bio::Newick::Reader.new(IO::Memory.new("(a,b);\n(c,(d,e));\n")).map(&.size).to_a # => [3, 5]
  # ```
  #
  # `Reader` reads the trees of a stream one at a time; `.parse` reads a
  # string holding exactly one.
  #
  # ## Format policy
  #
  # Trees follow the Newick format as PHYLIP defines it
  # (https://phylipweb.github.io/phylip/newicktree.html), with the
  # bracketed extensions that other programs write:
  #
  # * A tree is a node followed by `;`. A node is either a leaf or a list of
  #   one or more child nodes in parentheses, separated by `,`, then an
  #   optional label and an optional `:` branch length. Any number of children
  #   is allowed (polytomies, and single-child nodes). An input may hold
  #   several trees; whitespace, including line breaks, may appear between
  #   any two tokens.
  # * An unquoted label is any run of characters other than whitespace and
  #   `( ) [ ] ' : ; ,`, with each `_` read as a space. A quoted label is
  #   enclosed in `'`, keeps every character as written (spaces, `_`,
  #   punctuation, line breaks), and writes a `'` inside it as `''`. A node
  #   without a label has a `nil` name; `''` is the empty name `""`. Labels
  #   must be valid UTF-8.
  # * A branch length is a decimal number, optionally signed and with an
  #   exponent (`0.5`, `-1`, `1e-3`). `inf`, `nan`, and hexadecimal numbers
  #   are rejected.
  # * Comments are enclosed in `[` and `]` and may nest. Those around a
  #   node's label and branch length (for a node with children, after its
  #   `)`; for a leaf, after the `(` or `,` before it) belong to that node,
  #   up to the next `,`, `)`, or `;`: a number (`[98]`, as Molphy and
  #   BioRuby write it) is its `support`, `[&&NHX:key=value:...]` its `nhx`
  #   tags (and `B=` also its support), and anything else is kept in its
  #   `comments`. Other comments before a `(` are skipped.
  # * `[&R]` or `[&U]` before a tree (in any letter case) sets `Tree#rooted`
  #   to `true` or `false`; without one it is `nil`.
  # * Many programs write support values as the labels of internal nodes
  #   (`(a,b)95`). Labels are never guessed to be support: with
  #   `internal_labels: :support`, a reader reads the label of every node with
  #   children as its support instead of its name.
  #
  # Not read: Nexus `TREES` blocks and their translation tables (deferred),
  # and the extended Newick of phylogenetic networks (`#H1` hybrid nodes are
  # read as plain labels).
  #
  # ## Errors
  #
  # Reading is strict: malformed input raises `Bio::ParseError` with format
  # `Newick` and the line number and byte offset of the offending byte. The
  # cases are an unbalanced `(` or `)`, a missing `;` at the end of the input,
  # two labels for one node or a node followed by anything other than `,`,
  # `)`, `;`, both `[&R]` and `[&U]` before a tree, a `:` without a number, an
  # invalid number, an unterminated quote or comment, a malformed NHX tag, two
  # different support values for one node, a control character outside a
  # quoted label or comment, a label that is not UTF-8, an empty tree (`;`
  # alone), a non-numeric internal label with `internal_labels: :support`, and
  # a tree longer than `max_tree_size`.
  #
  # ## NHX
  #
  # NHX tags are kept as the `{key, value}` text pairs written, in order, and
  # written back the same way; only `B` (support) is interpreted. Not
  # supported:
  #
  # * Typed NHX fields: `S` (species), `T` (taxonomy ID), `E` (EC number), `D`
  #   (duplication), `L` (log likelihood), `W` (width), and the others are
  #   read with `Tree::Node#nhx("S")` as text. BioRuby's `scientific_name`,
  #   `taxonomy_id`, `ec_number`, `events`, `log_likelihood`, and `width`
  #   accessors are not provided.
  # * Branch tags: `L` and `W` describe the branch above a node but are kept
  #   with that node's own tags, since an `Edge` holds only a length.
  # * Values holding `:`, `[`, or `]`, and keys holding `=`, whitespace, or
  #   those characters: the reader splits tags at every `:` and the writer
  #   raises `ArgumentError` for them.
  # * Other bracketed annotation schemes, such as BEAST and FigTree's
  #   `[&rate=0.5,height=2]`, are kept whole as comments and not parsed.
  #
  # `Writer` writes trees back as Newick (see there for what it writes).
  module Newick
    # How a reader reads the labels of nodes with children.
    enum InternalLabels
      # As names, like leaf labels.
      Names
      # As support values; a label that is not a number raises.
      Support
    end

    # The format name used in errors.
    FORMAT = "Newick"

    # Reads the one tree in *text*.
    #
    # Raises `Bio::ParseError` if *text* holds no tree or more than one, or is
    # malformed.
    def self.parse(text : String, *, internal_labels : InternalLabels = :names) : Tree
      reader = Reader.new(IO::Memory.new(text), internal_labels: internal_labels)
      tree = reader.next
      raise ParseError.new("No tree in input", format: FORMAT) if tree.is_a?(Iterator::Stop)
      reader.check_end
      tree
    end

    # Reads the trees of a Newick stream, one per `;`.
    #
    # It holds one fixed input buffer and the tree being read, so memory grows
    # with the largest tree, not with the input. Gzip input is decompressed as
    # it is read, recognised by its magic bytes unless *gzip* says otherwise.
    # A reader over a caller's `IO` leaves it open unless `sync_close: true`.
    #
    # ```
    # Bio::Newick::Reader.open("trees.nwk") do |reader|
    #   reader.each { |tree| puts tree.leaves.size }
    # end
    # ```
    class Reader
      include Iterator(Tree)

      # How labels of nodes with children are read.
      getter internal_labels : InternalLabels

      # The largest number of bytes one tree may span, or `nil` for no limit.
      getter max_tree_size : Int64?

      # Whether `#close` has been called.
      getter? closed : Bool = false

      private DIGITS = /\A[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?\z/

      @tree_start = 0_i64
      @one = Bytes.new(1)
      @label = IO::Memory.new
      # The comments of the node being read, with their positions.
      @comments = [] of {String, Int64, Int64}
      # The children read so far of every open `(`, with their branch lengths,
      # one list for the whole tree: each open list is the tail from its start
      # in `@open`. No per-node arrays, so deep or wide trees stay small.
      @pending = [] of {Node, Float64?}
      @open = [] of Int32
      @closer : IO?
      @input : FlatFile::Buffer

      # Raises `ArgumentError` if *max_tree_size* is not positive.
      def initialize(io : IO, *, @internal_labels : InternalLabels = :names, gzip : Bool? = nil,
                     sync_close : Bool = false, max_tree_size : Int? = nil)
        if max_tree_size && max_tree_size <= 0
          raise ArgumentError.new("max_tree_size must be positive")
        end
        @max_tree_size = max_tree_size.try(&.to_i64)
        input = FlatFile.uncompressed(io, gzip: gzip, sync_close: sync_close)
        @closer = sync_close || !input.same?(io) ? input : nil
        @input = FlatFile::Buffer.new(input)
      end

      # Opens *path*, yields a reader over it, and closes the file afterwards.
      def self.open(path : Path | String, *, internal_labels : InternalLabels = :names, gzip : Bool? = nil,
                    max_tree_size : Int? = nil, & : Reader -> T) : T forall T
        File.open(path, "rb") do |file|
          reader = new(file, internal_labels: internal_labels, gzip: gzip, max_tree_size: max_tree_size)
          begin
            yield reader
          ensure
            reader.close
          end
        end
      end

      # The 1-based line number of the next unread byte.
      def line_number : Int64
        @input.line_number
      end

      # Reads the next tree.
      def next : Tree | Iterator::Stop
        read_tree || stop
      end

      # Closes the decompressing stream the reader created, and the caller's
      # `IO` if it was given `sync_close: true`.
      def close : Nil
        return if @closed
        @closed = true
        @closer.try(&.close)
      end

      # :nodoc:
      #
      # Raises unless only whitespace and comments are left. `Newick.parse`
      # uses it to reject a second tree.
      def check_end : Nil
        skip_space
        raise error("Expected the end of the input after the tree, found #{describe(peek)}") if peek
      end

      private alias Node = Tree::Node
      private alias Edge = Tree::Edge

      private def read_tree : Tree?
        @tree_start = @input.byte_offset
        skip_blank
        @tree_start = @input.byte_offset
        @comments.clear
        skip_space(@comments)
        return unless peek
        rooted = take_rooting

        edges = [] of Edge
        @pending.clear
        @open.clear
        loop do
          # A node starts here: open lists until a leaf. Comments before a
          # `(` belong to no node; those before a leaf's label are its own.
          skip_space(@comments)
          while peek == '('.ord
            advance
            @open << @pending.size
            @comments.clear
            skip_space(@comments)
          end
          node, distance = read_node(nil, edges)

          # Close every list that ends after this node.
          loop do
            return finish_tree(node, distance, edges, rooted) if @open.empty?
            @pending << {node, distance}
            skip_space
            case byte = peek
            when ','.ord
              advance
              @comments.clear
              break
            when ')'.ord
              advance
              @comments.clear
              node, distance = read_node(@open.pop, edges)
            when nil
              raise error("Unexpected end of input: #{@open.size} unclosed '('")
            when ';'.ord
              raise error("Unexpected ';': #{@open.size} unclosed '('")
            else
              raise error("Expected ',' or ')' after a node, found #{describe(byte)}")
            end
          end
        end
      end

      # Removes `[&R]` and `[&U]` from the comments before a tree and returns
      # what they say.
      private def take_rooting : Bool?
        rooted = nil
        @comments.reject! do |(text, line, offset)|
          value = case text.strip.upcase
                  when "&R" then true
                  when "&U" then false
                  else           next false
                  end
          raise error("Tree marked both rooted and unrooted", line, offset) if !rooted.nil? && rooted != value
          rooted = value
          true
        end
        rooted
      end

      private def finish_tree(root : Node, distance : Float64?, edges : Array(Edge), rooted : Bool?) : Tree
        skip_space
        case byte = peek
        when ';'.ord
          if edges.empty? && root.name.nil? && distance.nil? && root.support.nil? &&
             root.nhx.empty? && root.comments.empty?
            raise error("Empty tree")
          end
          advance
          Tree.new(root, edges, root_distance: distance, rooted: rooted)
        when ')'.ord
          raise error("Unmatched ')'")
        when nil
          raise error("Missing ';' at the end of the tree")
        else
          raise error("Expected ';' after the tree, found #{describe(byte)}")
        end
      end

      # Reads a node's label, branch length, and comments (after any already
      # in `@comments`), then builds it with its children, the entries of
      # `@pending` from *children* on (`nil` for a leaf), adding their edges
      # to *edges* and removing them from `@pending`.
      private def read_node(children : Int32?, edges : Array(Edge)) : {Node, Float64?}
        comments = @comments
        skip_space(comments)
        label_line = @input.line_number
        label_offset = @input.byte_offset
        label = read_label
        skip_space(comments)
        distance = nil
        if peek == ':'.ord
          advance
          skip_space(comments)
          distance = read_number
          skip_space(comments)
        end

        name = label
        support = nil
        if label && children && @internal_labels.support?
          unless label.matches?(DIGITS)
            raise error("Internal label #{label.inspect} is not a support value", label_line, label_offset)
          end
          name = nil
          support = finite_number(label, label_line, label_offset, "Internal support")
        end

        # Most nodes have no comments, so their lists are not allocated.
        nhx = nil
        kept = nil
        comments.each do |(text, line, offset)|
          stripped = text.strip
          if stripped.matches?(DIGITS)
            support = merge_support(support, stripped, line, offset)
          elsif stripped.starts_with?("&&NHX")
            tags = read_nhx(stripped, line, offset)
            tags.each { |(key, value)| support = merge_support(support, value, line, offset, "NHX support B=") if key == "B" }
            (nhx ||= [] of {String, String}).concat(tags)
          else
            (kept ||= [] of String) << text
          end
        end

        node = Node.new(name, support: support, nhx: nhx || Slice({String, String}).empty,
          comments: kept || Slice(String).empty)
        if children
          (children...@pending.size).each do |i|
            child, length = @pending.unsafe_fetch(i)
            edges << Edge.new(node, child, length)
          end
          @pending.pop(@pending.size - children)
        end
        {node, distance}
      end

      # Returns *support*, or *text* as a number if *support* is `nil`.
      # Raises if *text* is not a number or differs from *support*.
      private def merge_support(support : Float64?, text : String, line : Int64, offset : Int64,
                                prefix : String = "Support ") : Float64
        raise error("#{prefix}#{text} is not a number", line, offset) unless text.matches?(DIGITS)
        value = finite_number(text, line, offset, prefix.strip)
        raise error("Two support values for one node", line, offset) if support && support != value
        value
      end

      private def read_nhx(text : String, line : Int64, offset : Int64) : Array({String, String})
        fields = text.split(':')
        unless fields.first == "&&NHX"
          raise error("Malformed NHX comment #{text.inspect}", line, offset)
        end
        tags = [] of {String, String}
        fields.each(within: 1..) do |field|
          next if field.empty?
          key, equals, value = field.partition('=')
          if equals.empty? || key.empty?
            raise error("Malformed NHX tag #{field.inspect}", line, offset)
          end
          tags << {key, value}
        end
        tags
      end

      # Reads a quoted or unquoted label, or returns `nil` if none starts here.
      private def read_label : String?
        byte = peek || return
        if byte == '\''.ord
          read_quoted
        elsif label_byte?(byte)
          text = read_word
          text.includes?('_') ? text.tr("_", " ") : text
        end
      end

      private def read_quoted : String
        line = @input.line_number
        offset = @input.byte_offset
        advance
        @label.clear
        loop do
          byte = peek || raise error("Unterminated quoted label", line, offset)
          advance
          if byte == '\''.ord
            break unless peek == '\''.ord
            advance
          end
          @label.write_byte(byte)
        end
        label_text(line, offset)
      end

      # Reads a run of unquoted label characters.
      private def read_word : String
        line = @input.line_number
        offset = @input.byte_offset
        @label.clear
        while (byte = peek) && label_byte?(byte)
          @label.write_byte(byte)
          advance
        end
        label_text(line, offset)
      end

      private def label_text(line : Int64, offset : Int64) : String
        text = String.new(@label.to_slice)
        raise error("Label is not valid UTF-8", line, offset) unless text.valid_encoding?
        text
      end

      private def read_number : Float64
        line = @input.line_number
        offset = @input.byte_offset
        byte = peek
        unless byte && label_byte?(byte)
          raise error("Missing branch length after ':', found #{describe(byte)}")
        end
        text = read_word
        raise error("Invalid branch length #{text.inspect}", line, offset) unless text.matches?(DIGITS)
        finite_number(text, line, offset, "Branch length")
      end

      private def finite_number(text : String, line : Int64, offset : Int64, kind : String) : Float64
        value = text.to_f? || raise error("#{kind} #{text.inspect} is not finite", line, offset)
        raise error("#{kind} #{text.inspect} is not finite", line, offset) unless value.finite?
        value
      end

      private def skip_blank : Nil
        while (byte = peek) && blank?(byte)
          advance
        end
      end

      private def blank?(byte : UInt8) : Bool
        byte == ' '.ord || byte == '\t'.ord || byte == '\n'.ord || byte == '\r'.ord || byte == 0x0b || byte == 0x0c
      end

      # Skips whitespace and comments. With *into*, keeps each comment's text
      # and position.
      private def skip_space(into : Array({String, Int64, Int64})? = nil) : Nil
        while byte = peek
          if blank?(byte)
            advance
            next
          end
          case byte
          when '['.ord
            line = @input.line_number
            offset = @input.byte_offset
            text = read_comment
            into << {text, line, offset} if into
          else
            if control?(byte)
              raise error("Invalid control character #{describe(byte)}")
            end
            return
          end
        end
      end

      private def read_comment : String
        line = @input.line_number
        offset = @input.byte_offset
        advance
        @label.clear
        depth = 1
        loop do
          byte = peek || raise error("Unterminated comment", line, offset)
          advance
          if byte == '['.ord
            depth += 1
          elsif byte == ']'.ord
            depth -= 1
            break if depth == 0
          end
          @label.write_byte(byte)
        end
        text = String.new(@label.to_slice)
        raise error("Comment is not valid UTF-8", line, offset) unless text.valid_encoding?
        text
      end

      private def label_byte?(byte : UInt8) : Bool
        case byte
        when '('.ord, ')'.ord, '['.ord, ']'.ord, '\''.ord, ':'.ord, ';'.ord, ','.ord
          false
        else
          byte > 0x20 && byte != 0x7f
        end
      end

      private def control?(byte : UInt8) : Bool
        byte < 0x20 || byte == 0x7f
      end

      private def peek : UInt8?
        @input.peek(1)[0]?
      end

      private def advance : Nil
        @input.read(@one)
        if (limit = @max_tree_size) && @input.byte_offset - @tree_start > limit
          raise error("Tree exceeds #{limit} bytes")
        end
      end

      private def describe(byte : UInt8?) : String
        case byte
        when nil
          "the end of the input"
        when 0x20..0x7e
          "'#{byte.chr}'"
        else
          "byte 0x#{byte.to_s(16).rjust(2, '0')}"
        end
      end

      private def error(message : String, line : Int64 = @input.line_number,
                        offset : Int64 = @input.byte_offset) : ParseError
        ParseError.new(message, format: FORMAT, line_number: line, byte_offset: offset)
      end
    end
  end
end
