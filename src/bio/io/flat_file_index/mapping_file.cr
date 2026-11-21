class Bio::FlatFileIndex
  # :nodoc:
  #
  # A `flat/1` mapping file: a 4-digit record width, then fixed-width
  # records of tab-separated fields padded with spaces, sorted by their first
  # field in byte order.
  class MappingFile
    WIDTH_DIGITS = 4
    MAX_WIDTH    = 10 ** WIDTH_DIGITS - 1

    getter size : Int32

    @file : File
    @width : Int32

    def self.open(path : String) : self
      file = begin
        File.open(path, "rb")
      rescue error : File::Error
        raise InvalidIndexError.new("Cannot open index file #{path}: #{error.message}")
      end
      begin
        new(file)
      rescue error
        file.close
        raise error
      end
    end

    def initialize(@file : File)
      header = Bytes.new(WIDTH_DIGITS)
      count = @file.read(header)
      width = String.new(header[0, count]).to_i32? if count == WIDTH_DIGITS && header.all?(&.unsafe_chr.ascii_number?)
      unless width && width > 0
        raise InvalidIndexError.new("Bad record width in #{@file.path}")
      end
      @width = width
      data = @file.size - WIDTH_DIGITS
      unless data % @width == 0
        raise InvalidIndexError.new("Truncated index file #{@file.path} (#{data} bytes of #{@width}-byte records)")
      end
      @size = (data // @width).to_i32
      @record = Bytes.new(@width)
    end

    # The fields of record *i*, without padding.
    def fields(i : Int32) : Array(String)
      @file.pos = WIDTH_DIGITS + i.to_i64 * @width
      @file.read_fully(@record)
      stop = @record.size
      while stop > 0 && (@record[stop - 1] == 0x20 || @record[stop - 1] == 0)
        stop -= 1
      end
      String.new(@record[0, stop]).split('\t')
    end

    # The fields of every record whose key is *key*, in file order.
    def search(key : String) : Array(Array(String))
      low = 0
      high = @size
      while low < high
        middle = low + (high - low) // 2
        if fields(middle)[0] < key
          low = middle + 1
        else
          high = middle
        end
      end
      results = [] of Array(String)
      while low < @size && (record = fields(low))[0] == key
        results << record
        low += 1
      end
      results
    end

    def each(& : Array(String) ->) : Nil
      @size.times { |i| yield fields(i) }
    end

    def close : Nil
      @file.close
    end

    # Writes *lines*, which must be sorted and free of line breaks, to a
    # temporary file in *dir* and returns its path; `Builder` renames it.
    def self.write_temp(dir : String, lines : Array(String)) : String
      width = lines.max_of?(&.bytesize) || 1
      if width > MAX_WIDTH
        raise Error.new("Index record of #{width} bytes exceeds the flat/1 limit of #{MAX_WIDTH}")
      end
      file = File.tempfile("flat", ".tmp", dir: dir)
      begin
        file << width.to_s.rjust(WIDTH_DIGITS, '0')
        padding = Bytes.new(width, 0x20_u8)
        lines.each do |line|
          file << line
          file.write(padding[0, width - line.bytesize])
        end
        file.close
      rescue error
        file.close
        file.delete
        raise error
      end
      file.path
    end
  end
end
