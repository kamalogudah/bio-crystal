class Bio::FlatFileIndex
  # :nodoc:
  #
  # The contents of `config.dat`: one `key<TAB>value` setting per line.
  #
  # ```text
  # index	flat/1
  # format	URN:LSID:open-bio.org:genbank
  # fileid_0	/data/gbpri1.seq	1048576
  # primary_namespace	LOCUS
  # secondary_namespaces	ACCESSION	VERSION
  # bio_crystal_duplicates	raise
  # bio_crystal_mtime_0	1760000000.123456789
  # ```
  #
  # The `bio_crystal_` settings are this shard's; other OBDA readers ignore
  # them.
  struct Config
    URN_PREFIX     = "URN:LSID:open-bio.org:"
    MTIME_PREFIX   = "bio_crystal_mtime_"
    DUPLICATES_KEY = "bio_crystal_duplicates"

    getter scheme : Scheme
    getter primary : String
    getter secondary : Array(String)
    getter sources : Array(Source)
    getter duplicates : Duplicates

    def initialize(@scheme, @primary, @secondary, @sources, @duplicates)
    end

    def self.read(dir : String) : Config
      path = File.join(dir, CONFIG_FILE)
      settings = settings(dir, path)

      case kind = settings["index"]?
      when MAGIC, nil
      when MAGIC_BDB
        raise InvalidIndexError.new("#{dir} is a Berkeley DB index, which is not supported; " \
                                    "rebuild it with Bio::FlatFileIndex.build")
      else
        raise InvalidIndexError.new("Unknown index type #{kind.inspect} in #{path}")
      end

      format = settings["format"]? || raise InvalidIndexError.new("No format in #{path}")
      primary = settings["primary_namespace"]?.presence || raise InvalidIndexError.new("No primary_namespace in #{path}")
      secondary = settings["secondary_namespaces"]?.try(&.split('\t').reject(&.empty?)) || [] of String
      scheme = begin
        (secondary + [primary]).each { |name| Scheme.check_namespace(name) }
        Scheme.for(format)
      rescue error : ArgumentError
        raise InvalidIndexError.new("#{path}: #{error.message}")
      end
      duplicates = settings[DUPLICATES_KEY]?.try { |name| Duplicates.parse?(name) } || Duplicates::Raise
      new(scheme, primary, secondary, sources(settings, path), duplicates)
    end

    private def self.settings(dir : String, path : String) : Hash(String, String)
      text = begin
        File.read(path)
      rescue error : File::Error
        raise InvalidIndexError.new("No flat-file index in #{dir}: #{error.message}")
      end
      settings = {} of String => String
      text.each_line do |line|
        key, _, value = line.partition('\t')
        settings[key] = value unless line.blank?
      end
      settings
    end

    # The `fileid_<N>` sources, numbered from 0 without gaps.
    private def self.sources(settings : Hash(String, String), path : String) : Array(Source)
      sources = [] of Source
      while value = settings["fileid_#{sources.size}"]?
        file, _, size = value.rpartition('\t')
        size = size.to_i64?
        raise InvalidIndexError.new("Malformed fileid_#{sources.size} in #{path}") if file.empty? || size.nil?
        sources << Source.new(file, size, settings["#{MTIME_PREFIX}#{sources.size}"]?)
      end
      sources
    end

    def to_s(io : IO) : Nil
      io << "index\t" << MAGIC << '\n'
      io << "format\t" << URN_PREFIX << @scheme.obda_format << '\n'
      @sources.each_with_index { |source, i| io << "fileid_" << i << '\t' << source.path << '\t' << source.size << '\n' }
      io << "primary_namespace\t" << @primary << '\n'
      io << "secondary_namespaces\t"
      @secondary.join(io, '\t')
      io << '\n'
      io << DUPLICATES_KEY << '\t' << @duplicates.to_s.downcase << '\n'
      @sources.each_with_index do |source, i|
        source.mtime.try { |mtime| io << MTIME_PREFIX << i << '\t' << mtime << '\n' }
      end
    end
  end
end
