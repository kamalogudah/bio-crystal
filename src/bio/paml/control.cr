require "../errors"
require "../io/report_text"

module Bio::PAML
  # A PAML control file: `key = value` lines that codeml, baseml, and yn00
  # read their options from.
  #
  # ```
  # control = Bio::PAML::Control.new(seqfile: "codons.phy", NSsites: [0, 3], omega: 0.4)
  # control["outfile"] = "results.txt"
  # control["fix_alpha"] = true
  # control.to_s
  # # => "seqfile = codons.phy\nNSsites = 0 3\nomega = 0.4\noutfile = results.txt\nfix_alpha = 1\n"
  # Bio::PAML::Control.parse(control.to_s)["NSsites"] # => "0 3"
  # ```
  #
  # Options keep the order they were first set in, and setting one again
  # replaces its value in place. Values are stored as the text written to the
  # file: integers and floats as Crystal writes them (`5.0e-7` is read by
  # PAML's `atof`), `true` and `false` as `1` and `0`, and a list of numbers
  # (`NSsites = 0 1 2`) separated by single spaces. Setting `nil` removes the
  # option.
  #
  # Every value is checked so that a control file always reads back as the
  # options that built it. PAML reads each value as one word up to the first
  # space and drops the rest of a line from `*`, so a string value must be
  # nonempty and free of whitespace, control characters, `*`, and `=`; a key
  # must be a letter followed by letters, digits, or `_`. Anything else, and
  # a float that is not finite, raises `ArgumentError`, so a value can never
  # start a second option or hide one in a comment.
  class Control
    include Enumerable({String, String})

    # What a key looks like.
    KEY = /\A[A-Za-z][A-Za-z0-9_]*\z/

    @options = {} of String => String

    # An empty control file.
    def initialize
    end

    # A control file with each pair of *options* set in order, as by `#[]=`.
    def initialize(options : Hash(K, V)) forall K, V
      options.each { |key, value| self[key.to_s] = value }
    end

    # A control file with each named option set in order, as by `#[]=`.
    def self.new(**options) : self
      control = new
      options.each { |key, value| control[key.to_s] = value }
      control
    end

    # Reads a control file. `*` starts a comment that runs to the end of the
    # line, and blank lines are skipped. Each other line must be
    # `key = value`, with spaces around `=` optional; the value is the rest
    # of the line with surrounding spaces removed. A key set twice keeps its
    # last value, as PAML does.
    #
    # Raises `Bio::ParseError` (format `PAML control`) for a line without
    # `=`, a malformed key, or an empty value. BioRuby's `load_parameters`.
    def self.parse(text : String) : self
      report = ReportText.new(text, "PAML control")
      control = new
      while line = report.gets
        line = line.split('*', 2).first.strip
        next if line.empty?
        key, separator, value = line.partition('=')
        key, value = key.strip, value.strip.gsub(/\s+/, ' ')
        raise report.error("Expected key = value") if separator.empty?
        raise report.error("Invalid option name #{key.inspect}") unless KEY.matches?(key)
        raise report.error("Option #{key} has no value") if value.empty?
        control.@options[key] = value
      end
      control
    end

    # The value of *key* as written to the file. Raises `KeyError` if unset.
    def [](key : String) : String
      @options[key]
    end

    # The value of *key*, or `nil` if unset.
    def []?(key : String) : String?
      @options[key]?
    end

    def has_key?(key : String) : Bool
      @options.has_key?(key)
    end

    # Sets *key* to a string value. See `Control` for what is accepted.
    def []=(key : String, value : String) : String
      check_key(key)
      if value.empty? || value.each_char.any? { |char| char.whitespace? || char.control? || char.in?('*', '=') }
        raise ArgumentError.new("Invalid value for #{key}: #{value.inspect} (one word without '*' or '=')")
      end
      @options[key] = value
    end

    # Sets *key* to an integer.
    def []=(key : String, value : Int) : Int
      self[key] = value.to_s
      value
    end

    # Sets *key* to a float. Raises `ArgumentError` if it is not finite.
    def []=(key : String, value : Float) : Float
      self[key] = Control.number(key, value)
      value
    end

    # Sets *key* to `1` or `0`.
    def []=(key : String, value : Bool) : Bool
      self[key] = value ? "1" : "0"
      value
    end

    # Sets *key* to a list of numbers, such as `NSsites = 0 1 2`. Raises
    # `ArgumentError` if *values* is empty.
    def []=(key : String, values : Enumerable(T)) : Nil forall T
      {% unless T <= Int || T <= Float %}
        {% raise "Control values must be numbers, not #{T}" %}
      {% end %}
      check_key(key)
      words = values.map { |value| value.is_a?(Float) ? Control.number(key, value) : value.to_s }
      raise ArgumentError.new("Empty list for #{key}") if words.empty?
      @options[key] = words.join(' ')
    end

    # Removes *key*.
    def []=(key : String, value : Nil) : Nil
      @options.delete(key)
      nil
    end

    # Removes *key* and returns its value, or `nil` if it was unset.
    def delete(key : String) : String?
      @options.delete(key)
    end

    # Sets every option of *other* in its order, replacing values already set.
    def merge!(other : Control) : self
      other.each { |key, value| @options[key] = value }
      self
    end

    def each(& : {String, String} ->) : Nil
      @options.each { |pair| yield pair }
    end

    def keys : Array(String)
      @options.keys
    end

    def size : Int32
      @options.size
    end

    def empty? : Bool
      @options.empty?
    end

    def to_h : Hash(String, String)
      @options.dup
    end

    def dup : self
      Control.new.merge!(self)
    end

    def ==(other : Control) : Bool
      @options == other.@options
    end

    # Writes one `key = value` line per option. BioRuby's `dump_parameters`.
    def to_s(io : IO) : Nil
      @options.each { |key, value| io << key << " = " << value << '\n' }
    end

    def inspect(io : IO) : Nil
      io << "#<Bio::PAML::Control " << @options << '>'
    end

    # Writes the control file to *path*.
    def write(path : Path | String) : Nil
      File.write(path, to_s)
    end

    private def check_key(key : String) : Nil
      unless KEY.matches?(key)
        raise ArgumentError.new("Invalid option name #{key.inspect}")
      end
    end

    # :nodoc:
    def self.number(key : String, value : Float) : String
      raise ArgumentError.new("Invalid value for #{key}: #{value}") unless value.finite?
      value.to_s
    end
  end
end
