module Bio
  class Alignment
    # Row-name cleaning shared by the alignment writers, ported from
    # BioRuby's `Bio::Alignment::Output`.
    #
    # ```
    # Bio::Alignment::Names.clean(["sp|P1| (x, y)", "b\nc"])               # => ["sp|P1|", "b"]
    # Bio::Alignment::Names.avoid_same_name(["ATP ATG", "ATP ATA", "BBB"]) # => ["ATP_ATG", "ATP_ATA", "BBB"]
    # Bio::Alignment::Names.avoid_same_name(["ATP", "ATP", "BBB"])         # => ["0_ATP", "1_ATP", "2_BBB"]
    # ```
    module Names
      extend self

      # Returns *names* with line breaks and NUL turned into spaces, then,
      # in this order: with *replace_space*, each whitespace character turned
      # into `_`; with *escape*, each of `:;,()` turned into `_`; and with
      # *split*, everything from the first whitespace character on removed.
      def clean(names : Enumerable(String), *, replace_space : Bool = false, escape : Bool = true,
                split : Bool = true) : Array(String)
        names.map do |name|
          name = single_line(name)
          name = name.gsub(/\s/, '_') if replace_space
          name = name.tr(":;,()", "_____") if escape
          name = name[0, name.index(/\s/) || name.size] if split
          name
        end
      end

      # Returns *name* with line breaks and NUL turned into spaces.
      def single_line(name : String) : String
        name.tr("\r\n\0", "   ")
      end

      # Returns the indices, in order, of the names whose first word, cut to
      # *width* characters, is the same as another's, or `nil` if there are
      # none. BioRuby's `__clustal_have_same_name?`.
      #
      # ```
      # Bio::Alignment::Names.duplicates(["ATP ATG", "ATP ATA", "BBB"]) # => [0, 1]
      # ```
      def duplicates(names : Enumerable(String), width : Int32 = 30) : Array(Int32)?
        groups = Hash(String, Array(Int32)).new { |hash, key| hash[key] = [] of Int32 }
        names.each_with_index do |name, index|
          word = name[0, name.index(/[\0\s]/) || name.size]
          groups[word[0, width]? || word] << index
        end
        indices = groups.values.select { |group| group.size > 1 }.flatten.sort!
        indices unless indices.empty?
      end

      # Returns *names* changed so that no two collide once cut to their
      # first word and *width* characters (see `#duplicates`), as BioRuby's
      # `__clustal_avoid_same_name` does: first the whitespace in the first
      # *width* characters of each colliding name becomes `_`; if names
      # still collide, every name is prefixed with its index and `_`.
      # Line breaks and NUL become spaces first.
      def avoid_same_name(names : Enumerable(String), width : Int32 = 30) : Array(String)
        result = names.map { |name| single_line(name) }
        indices = duplicates(result, width) || return result
        indices.each do |index|
          name = result[index]
          head = name[0, width]? || name
          result[index] = head.gsub(/\s/, '_') + name[head.size..]
        end
        if duplicates(result, width)
          result = result.map_with_index { |name, index| "#{index}_#{name}" }
        end
        result
      end
    end
  end
end
