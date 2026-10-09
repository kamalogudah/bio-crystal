class Bio::FlatFileIndex
  # Destination of warnings about entries dropped under `Duplicates::First`.
  Log = ::Log.for("bio.flat_file_index")

  # :nodoc:
  #
  # Writes indexes for `FlatFileIndex.build` and `FlatFileIndex.update`.
  module Builder
    # One primary record. `secondary` holds the `{namespace, key}` pairs of
    # an entry just read, and is `nil` for a record kept from the old index.
    record Rec, key : String, file_id : Int32, offset : Int64, length : Int64,
      secondary : Array({String, String})? = nil do
      def position : {Int32, Int64, Int64}
        {file_id, offset, length}
      end
    end

    def self.build(dir : String, paths : Array(String), format : String | Bio::DB.class | Nil,
                   namespaces : Array(String)?, duplicates : Duplicates, lenient : Bool) : Nil
      paths = paths.map { |path| File.expand_path(path) }.uniq!
      paths.each { |path| check_path(path) }
      scheme = if format
                 Scheme.for(format)
               elsif first = paths.first?
                 Scheme.for(FlatFile.detect(first, gzip: false))
               else
                 raise ArgumentError.new("Give a format to build an index without sources")
               end
      secondary = namespaces.try(&.uniq.map { |name| scheme.namespace(name) }) || scheme.secondary

      records = [] of Rec
      sources = paths.map_with_index do |path, file_id|
        scan(scheme, secondary, path, file_id.to_i32, lenient) { |rec| records << rec }
      end
      records = resolve(records, sources, duplicates)

      secondary_lines = secondary.to_h { |namespace| {namespace.name, [] of String} }
      records.each do |rec|
        rec.secondary.try &.each { |(name, key)| secondary_lines[name] << "#{key}\t#{rec.key}" }
      end
      config = Config.new(scheme, scheme.primary, secondary.map(&.name), sources, duplicates)
      write(dir, config, records, secondary_lines)
    end

    def self.update(dir : String, paths : Array(String), lenient : Bool) : Array(String)
      config = Config.read(dir)
      scheme = config.scheme
      secondary = config.secondary.map do |name|
        scheme.namespace(name)
      rescue error : ArgumentError
        raise InvalidIndexError.new("#{dir}: #{error.message}")
      end

      known = config.sources.map(&.path)
      added = paths.map { |path| File.expand_path(path) }.uniq! - known
      added.each { |path| check_path(path) }
      changed = [] of Int32
      config.sources.each_with_index do |source, file_id|
        next if unchanged?(source)
        raise StaleSourceError.new("Indexed source is missing; build the index again without it", source.path) unless File.exists?(source.path)
        changed << file_id.to_i32
      end
      return [] of String if changed.empty? && added.empty?

      FlatFileIndex.open(dir, lenient: lenient) do |index|
        old = [] of Rec
        index.each_location { |location| old << Rec.new(location.key, location.file_id, location.offset, location.length) }
        old_secondary = secondary.to_h do |namespace|
          by_key = Hash(String, Array(String)).new { |hash, key| hash[key] = [] of String }
          read_mapping(dir, "id_#{namespace.name}.index") { |fields| by_key[fields[1]] << fields[0] if fields.size >= 2 }
          {namespace.name, by_key}
        end

        sources = config.sources.dup
        records = old.reject(&.file_id.in?(changed))
        (changed + (known.size...known.size + added.size).to_a).each do |file_id|
          path = file_id < known.size ? known[file_id] : added[file_id - known.size]
          source = scan(scheme, secondary, path, file_id.to_i32, lenient) { |rec| records << rec }
          file_id < sources.size ? (sources[file_id] = source) : (sources << source)
        end
        records = resolve(records, sources, duplicates: config.duplicates)

        # Secondary IDs are reused for a primary ID whose records did not
        # change, and computed again (re-reading kept entries) for the rest.
        old_positions = old.group_by(&.key).transform_values(&.map(&.position).to_set)
        secondary_lines = secondary.to_h { |namespace| {namespace.name, [] of String} }
        records.chunk_while { |a, b| a.key == b.key }.each do |group|
          key = group.first.key
          if group.all?(&.secondary.nil?) && old_positions[key]? == group.map(&.position).to_set
            old_secondary.each { |name, by_key| by_key[key]?.try &.each { |id| secondary_lines[name] << "#{id}\t#{key}" } }
            next
          end
          group.each do |rec|
            pairs = rec.secondary || begin
              entry = index.read(Location.new(rec.key, sources[rec.file_id].path, rec.file_id, rec.offset, rec.length))
              secondary_keys(secondary, entry)
            end
            pairs.each { |(name, id)| secondary_lines[name] << "#{id}\t#{key}" }
          end
        end

        write(dir, Config.new(scheme, config.primary, config.secondary, sources, config.duplicates),
          records, secondary_lines)
      end
      changed.map { |file_id| known[file_id] } + added
    end

    # Returns `true` if *source* is a regular file of its recorded size and
    # modification time (when recorded).
    def self.unchanged?(source : Source) : Bool
      info = File.info?(source.path) || return false
      info.file? && info.size == source.size && (source.mtime.nil? || mtime(info) == source.mtime)
    end

    def self.mtime(info : File::Info) : String
      time = info.modification_time
      "#{time.to_unix}.#{time.nanosecond.to_s.rjust(9, '0')}"
    end

    # Raises unless *path* is a regular file. Checked before opening, which
    # would block on a FIFO.
    private def self.check_path(path : String) : Nil
      raise ArgumentError.new("Source path contains a tab or line break: #{path.inspect}") if path.matches?(/[\t\r\n]/)
      info = File.info?(path) || raise Error.new("No such source file: #{path}")
      return if info.file?
      raise UnseekableSourceError.new("Cannot index a #{info.type.to_s.underscore.tr("_", " ")}; " \
                                      "index needs a regular file", path)
    end

    # Reads every entry of the source at *path* and yields its record.
    # Returns the source as it was read; raises `StaleSourceError` if it
    # changed meanwhile.
    private def self.scan(scheme : Scheme, secondary : Array(Scheme::Namespace), path : String, file_id : Int32,
                          lenient : Bool, & : Rec ->) : Source
      check_path(path)
      before = File.info(path)
      File.open(path, "rb") do |file|
        scheme.scan(file, path, lenient) do |entry, offset, length|
          key = scheme.primary_key(entry)
          unless key && valid_key?(key)
            raise Error.new("Entry at byte #{offset} of #{path} has no usable #{scheme.primary} ID (#{key.inspect})")
          end
          yield Rec.new(key, file_id, offset, length, secondary_keys(secondary, entry))
        end
      end
      after = File.info(path)
      unless after.size == before.size && mtime(after) == mtime(before)
        raise StaleSourceError.new("Source changed while it was being indexed", path)
      end
      Source.new(path, after.size, mtime(after))
    end

    private def self.secondary_keys(secondary : Array(Scheme::Namespace), entry : Bio::DB) : Array({String, String})
      secondary.flat_map do |namespace|
        namespace.keys.call(entry).select { |id| valid_key?(id) }.uniq!.map { |id| {namespace.name, id} }
      end
    end

    private def self.valid_key?(key : String) : Bool
      !key.empty? && key.each_char.none? { |char| char.whitespace? || char.control? }
    end

    # Sorts *records* by key, then source and offset, and applies
    # *duplicates*.
    private def self.resolve(records : Array(Rec), sources : Array(Source), duplicates : Duplicates) : Array(Rec)
      records.sort_by! { |rec| {rec.key, rec.file_id, rec.offset} }
      return records if duplicates.all?
      result = [] of Rec
      records.chunk_while { |a, b| a.key == b.key }.each do |group|
        result << group.first
        next if group.size == 1
        locations = group.map { |rec| Location.new(rec.key, sources[rec.file_id].path, rec.file_id, rec.offset, rec.length) }
        raise DuplicateKeyError.new(group.first.key, locations) if duplicates.raise?
        kept = locations.first
        message = "Duplicate primary ID #{kept.key.inspect}: kept #{kept.path} byte #{kept.offset}, " \
                  "dropped #{locations.size - 1} later"
        Log.warn { message }
      end
      result
    end

    private def self.read_mapping(dir : String, name : String, & : Array(String) ->) : Nil
      file = MappingFile.open(File.join(dir, name))
      begin
        file.each { |fields| yield fields }
      ensure
        file.close
      end
    end

    # Writes every file to a temporary name first, then renames them,
    # `config.dat` last, and removes the files of namespaces the old index
    # had and the new one does not.
    private def self.write(dir : String, config : Config, records : Array(Rec),
                           secondary_lines : Hash(String, Array(String))) : Nil
      Dir.mkdir_p(dir)
      old_files = begin
        old = Config.read(dir)
        ["key_#{old.primary}.key"] + old.secondary.map { |name| "id_#{name}.index" }
      rescue InvalidIndexError
        [] of String
      end

      temps = {} of String => String
      begin
        primary = records.map { |rec| "#{rec.key}\t#{rec.file_id}\t#{rec.offset}\t#{rec.length}" }
        temps["key_#{config.primary}.key"] = MappingFile.write_temp(dir, primary)
        secondary_lines.each do |name, lines|
          temps["id_#{name}.index"] = MappingFile.write_temp(dir, lines.sort!.uniq!)
        end
        temp = File.tempfile("config", ".tmp", dir: dir) { |file| file << config }
        (temps.values << temp.path).each { |path| File.chmod(path, 0o644) }
        temps.each { |name, path| File.rename(path, File.join(dir, name)) }
        File.rename(temp.path, File.join(dir, CONFIG_FILE))
      rescue error
        temps.each_value { |path| File.delete?(path) }
        raise error
      end
      (old_files - temps.keys).each { |name| File.delete?(File.join(dir, name)) }
    end
  end
end
