require "./location"

module Bio
  # Genetic and physical maps, the markers placed on them, and the mappings
  # between the two.
  #
  # A map (`ActsLikeMap`) and a marker (`ActsLikeMarker`) each keep the
  # mappings they take part in; adding a mapping from either side adds it to
  # both. A mapping's position is a `Bio::Locations` in the map's coordinates,
  # given as INSDC text (`"5"`, `"12..18"`) or a parsed value, or `nil` for a
  # marker known to be on the map but not placed.
  #
  # ```
  # map = Bio::Map::SimpleMap.new("chr7", "linkage", 150, "cM")
  # m1 = Bio::Map::Marker.new("D7S2465")
  # m2 = Bio::Map::Marker.new("D7S1830")
  # map.add_mapping_as_map(m2, "37")
  # m1.add_mapping_as_marker(map, "5")
  # map.contains_marker?(m1)                                     # => true
  # map.ordered_mappings.map(&.marker.as(Bio::Map::Marker).name) # => ["D7S2465", "D7S1830"]
  # m1.positions_on(map).map(&.to_s)                             # => ["5"]
  # ```
  #
  # Positions are whole map units, as `Bio::Locations` are; a map measured
  # in centimorgans with fractions needs its units scaled (to 0.01 cM, say).
  module Map
    # A map that markers are placed on. Include it in a class and override
    # `#map_length` if positions past some point are invalid.
    #
    # Only classes can include it: mappings refer to their map by identity.
    module ActsLikeMap
      @mappings_as_map = [] of Mapping

      macro included
        {% unless @type.class? %}
          {% raise "#{@type} includes Bio::Map::ActsLikeMap but is not a class" %}
        {% end %}
      end

      # The mappings onto this map, in the order they were added. The slice
      # is a read-only copy.
      def mappings_as_map : Slice(Mapping)
        Bio.read_only(@mappings_as_map)
      end

      # The length of the map in its units, or `nil` (the default) for no
      # limit. A position past it is rejected.
      def map_length : Int64?
        nil
      end

      # Places *marker* on this map at *location*, unless it is already at
      # that location (two unplaced mappings are the same location). Returns
      # `self`.
      #
      # Raises `Bio::LocationError` for malformed location text, and
      # `ArgumentError` for a remote location (`ACC.1:5`) or one that ends
      # past `#map_length`.
      def add_mapping_as_map(marker : ActsLikeMarker, location : (Locations | String)? = nil) : self
        Map.link(self, marker, location)
        self
      end

      # Returns `true` if *marker* has a mapping on this map.
      def contains_marker?(marker : ActsLikeMarker) : Bool
        @mappings_as_map.any?(&.marker.same?(marker))
      end

      # The mappings onto this map ordered by position (as `Mapping#<=>`
      # orders them), then the unplaced ones; mappings at the same position
      # stay in the order they were added.
      def ordered_mappings : Array(Mapping)
        placed, unplaced = @mappings_as_map.each_with_index.partition { |(mapping, _)| mapping.location }
        placed.sort! do |(a, i), (b, j)|
          cmp = a <=> b
          cmp == 0 ? i <=> j : cmp
        end
        (placed + unplaced).map(&.[0])
      end

      # :nodoc:
      def mapping_list_as_map : Array(Mapping)
        @mappings_as_map
      end
    end

    # A marker that is placed on maps.
    #
    # Only classes can include it: mappings refer to their marker by identity.
    module ActsLikeMarker
      @mappings_as_marker = [] of Mapping

      macro included
        {% unless @type.class? %}
          {% raise "#{@type} includes Bio::Map::ActsLikeMarker but is not a class" %}
        {% end %}
      end

      # The mappings of this marker, in the order they were added. The slice
      # is a read-only copy.
      def mappings_as_marker : Slice(Mapping)
        Bio.read_only(@mappings_as_marker)
      end

      # Places this marker on *map* at *location*, as
      # `ActsLikeMap#add_mapping_as_map` does. Returns `self`.
      def add_mapping_as_marker(map : ActsLikeMap, location : (Locations | String)? = nil) : self
        Map.link(map, self, location)
        self
      end

      # Returns `true` if this marker has a mapping on *map*.
      def mapped_to?(map : ActsLikeMap) : Bool
        @mappings_as_marker.any?(&.map.same?(map))
      end

      # The positions of this marker on *map*, in the order they were added;
      # `nil` for an unplaced mapping.
      def positions_on(map : ActsLikeMap) : Array(Locations?)
        mappings_on(map).map(&.location)
      end

      # The mappings of this marker on *map*, in the order they were added.
      def mappings_on(map : ActsLikeMap) : Array(Mapping)
        @mappings_as_marker.select(&.map.same?(map))
      end

      # :nodoc:
      def mapping_list_as_marker : Array(Mapping)
        @mappings_as_marker
      end
    end

    # The placing of a marker on a map. Mappings are created by
    # `ActsLikeMap#add_mapping_as_map` and `ActsLikeMarker#add_mapping_as_marker`
    # and do not change.
    #
    # Mappings on the same map compare by position (`<`, `>`, `<=>`, `sort`);
    # `==` is identity, so two markers at the same position are distinct
    # mappings with `<=>` giving `0`.
    class Mapping
      include Comparable(Mapping)

      getter map : ActsLikeMap
      getter marker : ActsLikeMarker
      # The position on the map, or `nil` for an unplaced marker.
      getter location : Locations?

      # :nodoc:
      def initialize(@map : ActsLikeMap, @marker : ActsLikeMarker, @location : Locations?)
      end

      # Compares positions on the map: the start of the location's bounds,
      # then its end. The bounds cover every part of a `join(...)` and ignore
      # the strand.
      #
      # Raises `ArgumentError` if the mappings are on different maps or one
      # is unplaced.
      def <=>(other : Mapping) : Int32
        raise ArgumentError.new("Mappings on different maps cannot be compared") unless @map.same?(other.map)
        a = bounds
        b = other.bounds
        {a.start, a.stop} <=> {b.start, b.stop}
      end

      def ==(other : Mapping) : Bool
        same?(other)
      end

      def inspect(io : IO) : Nil
        io << "#<Bio::Map::Mapping " << (@location || "unplaced") << '>'
      end

      protected def bounds : Span
        @location.try(&.bounds) || raise ArgumentError.new("An unplaced mapping has no position to compare")
      end
    end

    # A map with a name, a type (`"linkage"`, `"radiation hybrid"`, ...), a
    # length, and the units of its positions.
    class SimpleMap
      include ActsLikeMap

      getter name : String?
      getter type : String?
      # The last valid position, or `nil` for no limit.
      getter length : Int64?
      getter units : String?

      # Raises `ArgumentError` if *length* is negative.
      def initialize(@name : String? = nil, @type : String? = nil, length : Int? = nil, @units : String? = nil)
        raise ArgumentError.new("Map length must not be negative, got #{length}") if length && length < 0
        @length = length.try(&.to_i64)
      end

      def map_length : Int64?
        @length
      end

      def inspect(io : IO) : Nil
        io << "#<Bio::Map::SimpleMap " << @name.inspect << ", " << @mappings_as_map.size << " mappings>"
      end
    end

    # A named marker.
    class Marker
      include ActsLikeMarker

      getter name : String

      def initialize(@name : String)
      end

      def inspect(io : IO) : Nil
        io << "#<Bio::Map::Marker " << @name.inspect << '>'
      end
    end

    # :nodoc:
    def self.link(map : ActsLikeMap, marker : ActsLikeMarker, location : (Locations | String)?) : Nil
      location = Locations.parse(location) if location.is_a?(String)
      check_location(map, location) if location
      return if marker.mapping_list_as_marker.any? { |mapping| mapping.map.same?(map) && mapping.location == location }
      mapping = Mapping.new(map, marker, location)
      map.mapping_list_as_map << mapping
      marker.mapping_list_as_marker << mapping
    end

    private def self.check_location(map : ActsLikeMap, location : Locations) : Nil
      raise ArgumentError.new("A map position cannot be remote, got #{location}") if location.remote?
      if (length = map.map_length) && (bounds = location.bounds) && bounds.stop > length
        raise ArgumentError.new("Position #{location} is past the end of the map (#{length})")
      end
    end
  end
end
