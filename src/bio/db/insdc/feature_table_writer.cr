module Bio
  # :nodoc:
  #
  # Feature-table reading and writing shared by the INSDC formats
  # (`Bio::GenBank`, `Bio::EMBL`) and `Bio::UniProtKB`.
  module INSDC
    # :nodoc:
    #
    # Writes `Bio::Feature`s as INSDC feature-table lines, for the GenBank
    # and EMBL writers. Each line starts with *prefix* (five columns: GenBank
    # `"     "`, EMBL `"FT   "`), then the key in 15 columns and a space, so
    # the location and qualifiers start at column 22. Lines are at most
    # *line_width* characters, except that a word longer than a line is
    # written whole. See `CONTRACTS.md` for the rules this follows.
    #
    # Every check raises `ArgumentError` through *fail*, so a caller that
    # writes into a buffer writes nothing for a record that cannot be
    # written.
    struct FeatureTableWriter
      # Columns before a location or qualifier.
      COLUMN = 21

      def initialize(@prefix : String, @line_width : Int32, @fail : String -> NoReturn)
        @indent = @prefix.ljust(COLUMN)
      end

      def write(io : IO, feature : Bio::Feature) : Nil
        key = feature.feature
        if key.empty? || key.size > 15 || key.each_char.any?(&.ascii_whitespace?)
          @fail.call "feature key #{key.inspect} is empty, longer than 15 characters, or contains whitespace"
        end
        position = feature.position
        if position.blank? || position.each_char.any? { |char| char.ascii_whitespace? && char != ' ' }
          @fail.call "feature #{key} has a location #{position.inspect} that is empty or contains a line break or tab"
        end
        lines = wrap_location(position.delete(' '))
        io << @prefix << key.ljust(15) << ' ' << lines.first << '\n'
        lines.skip(1).each { |line| io << @indent << line << '\n' }
        feature.qualifiers.each do |qualifier|
          check_qualifier(key, qualifier)
          wrap_qualifier(qualifier).each { |line| io << @indent << line << '\n' }
        end
      end

      private def width : Int32
        @line_width - COLUMN
      end

      private def check_qualifier(key : String, qualifier : Bio::Feature::Qualifier) : Nil
        name = qualifier.qualifier
        if name.empty? || name.each_char.any? { |char| char.ascii_whitespace? || char == '=' || char == '/' }
          @fail.call "feature #{key} has a qualifier name #{name.inspect} that is empty or contains whitespace, '=', or '/'"
        end
        qualifier.value.try { |value| check_value(key, qualifier, value) }
      end

      private def check_value(key : String, qualifier : Bio::Feature::Qualifier, value : String) : Nil
        name = qualifier.qualifier
        if value.each_char.any?(&.control?)
          @fail.call "qualifier /#{name} of feature #{key} contains a line break or control character"
        end
        if !qualifier.quoted? && value.each_char.any? { |char| char.ascii_whitespace? || char == '"' }
          @fail.call "unquoted qualifier /#{name} of feature #{key} contains whitespace or '\"'"
        end
        if name == "translation" && value.each_char.any? { |char| char.ascii_whitespace? || char == '"' }
          @fail.call "qualifier /translation of feature #{key} contains whitespace or '\"'"
        end
      end

      # Breaks after a `,` where one fits, otherwise at the width; a reader
      # joins location lines without whitespace.
      private def wrap_location(text : String) : Array(String)
        hard_wrap(text, 0) { |before| before == ',' }
      end

      private def wrap_qualifier(qualifier : Bio::Feature::Qualifier) : Array(String)
        text = qualifier.to_s
        return [text] if text.size <= width

        # Breaks must fall after the `=` (and opening quote), so the name
        # stays on the first line.
        minimum = qualifier.qualifier.size + (qualifier.quoted? ? 3 : 2)
        if qualifier.quoted? && qualifier.qualifier != "translation"
          word_wrap(text, minimum)
        elsif qualifier.quoted?
          hard_wrap(text, minimum) { false }
        else
          hard_wrap(text, minimum) { |before| before == ',' }
        end
      end

      # Cuts *text* into lines of at most `#width` characters, preferring a
      # cut where the block returns `true` (it gets the character before the
      # cut). No line starts with `/`, which would read as a new qualifier,
      # and no cut comes before *minimum*.
      #
      # Works on an array of characters: indexing a non-ASCII `String` by
      # character is linear, which made long values quadratic.
      private def hard_wrap(text : String, minimum : Int32, & : Char -> Bool) : Array(String)
        chars = text.chars
        lines = [] of String
        start = 0
        while chars.size - start > width
          limit = start + width
          cut = (Math.max(start + 1, minimum)..limit).reverse_each.find { |index| chars[index] != '/' && yield chars[index - 1] }
          cut ||= (Math.max(start + 1, minimum)..limit).reverse_each.find { |index| chars[index] != '/' }
          break unless cut
          lines << chars[start...cut].join
          start = cut
        end
        lines << chars[start..].join
        lines
      end

      # Breaks at single spaces only, dropping the space: a reader joins the
      # lines with one space. A word longer than `#width` stays whole.
      private def word_wrap(text : String, minimum : Int32) : Array(String)
        chars = text.chars
        breaks = [] of Int32
        (minimum...chars.size - 1).each do |index|
          breaks << index if chars[index] == ' ' && chars[index - 1] != ' ' && chars[index + 1] != ' '
        end
        lines = [] of String
        start = 0
        # The first break after `start`; breaks only move forward.
        next_break = 0
        while chars.size - start > width
          while next_break < breaks.size && breaks[next_break] <= start
            next_break += 1
          end
          cut = nil
          index = next_break
          while index < breaks.size && breaks[index] <= start + width
            cut = breaks[index]
            index += 1
          end
          cut ||= breaks[next_break]?
          break unless cut
          lines << chars[start...cut].join
          start = cut + 1
        end
        lines << chars[start..].join
        lines
      end
    end
  end
end
