module Bio
  module RestrictionEnzyme
    # The character that marks a cut in a pattern: `"g^aattc"`.
    CUT_SYMBOL = '^'

    # Helpers for patterns written with `n` padding and cut symbols.
    #
    # ```
    # Bio::RestrictionEnzyme::StringFormatting.strip_padding("nngattn") # => "gatt"
    # Bio::RestrictionEnzyme::StringFormatting.add_spacing("n^ng^at")   # => "n^n g^a t"
    # ```
    module StringFormatting
      extend self

      # Puts a space between bases that no cut symbol (*symbol*) separates.
      def add_spacing(seq : String, symbol : Char = CUT_SYMBOL) : String
        String.build(seq.bytesize * 2) do |io|
          spaced = false
          seq.each_char do |char|
            if char == symbol
              io << char
              spaced = false
            else
              io << ' ' if spaced
              io << char
              spaced = true
            end
          end
        end
      end

      # Removes the `n`s that pad the start and end of *s*, keeping at least
      # one character at each step, as BioRuby does.
      def strip_padding(s : String) : String
        lead = Math.min(left_padding(s).size, s.size - 1)
        s = s[lead.clamp(0, nil)..]
        trail = Math.min(right_padding(s).size, s.size - 1)
        s[0, s.size - trail.clamp(0, nil)]
      end

      # Removes the cut symbols, then the padding.
      def strip_cuts_and_padding(s : String) : String
        strip_padding(s.delete(CUT_SYMBOL))
      end

      # The run of `n`s that starts *s*, or `""`.
      def left_padding(s : String) : String
        s[0, s.each_char.take_while(&.== 'n').size]
      end

      # The run of `n`s that ends *s*, or `""`.
      def right_padding(s : String) : String
        count = s.reverse.each_char.take_while(&.== 'n').size
        s[s.size - count, count]
      end
    end
  end
end
