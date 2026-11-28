require "json"
require "../errors"

module Bio::Structure
  # Parsers for the JSON the EMDB and PDBe APIs return, and the identifier
  # rules for the archives. No network code lives here; the clients that fetch
  # the documents are in `bio-crystal/bio/structure/remote`.
  #
  # Malformed JSON, a document of the wrong shape, or a missing identifier
  # raises `Bio::ParseError` (`format` `"EMDB"` or `"PDBe"`).
  module EMDB
    FORMAT = "EMDB"

    # Normalises *id* (`"EMD-2500"`, `"emd_2500"`, `"2500"`) to `"EMD-2500"`.
    # Raises `ArgumentError` for anything that is not an `EMD-` number of 4 to
    # 5 digits, so no path or query can be injected through it.
    def self.check_id(id : String) : String
      if m = id.strip.match(/\A(?:EMD[-_])?(\d{4,5})\z/i)
        "EMD-#{m[1]}"
      else
        raise ArgumentError.new("Invalid EMDB ID #{id.inspect}: expected EMD- and 4 or 5 digits")
      end
    end

    # The metadata of one map, in the units the API gives: lengths in Å,
    # angles in degrees.
    record MapInfo, file : String, format : String, data_type : String, dimensions : {Int32, Int32, Int32},
      origin : {Int32, Int32, Int32}, spacing : {Int32, Int32, Int32}, pixel_size : {Float64, Float64, Float64},
      cell : {Float64, Float64, Float64, Float64, Float64, Float64}, minimum : Float64, maximum : Float64,
      average : Float64, std : Float64, contour_level : Float64?, size_kbytes : Int64?

    record Entry, id : String, title : String, status : String?, method : String?, resolution : Float64?,
      resolution_method : String?, map : MapInfo?, fitted_pdb_ids : Array(String), deposition_date : String?,
      release_date : String?

    # Reads the API's entry document (`https://www.ebi.ac.uk/emdb/api/entry/EMD-1234`).
    def self.parse_entry(json : String) : Entry
      doc = begin
        JSON.parse(json)
      rescue ex : JSON::ParseException
        raise Bio::ParseError.new("Invalid EMDB JSON: #{ex.message}", format: FORMAT)
      end
      h = doc.as_h? || fail("The EMDB response is not an object")
      id = h["emdb_id"]?.try(&.as_s?) || fail("The EMDB response has no emdb_id")
      admin = h["admin"]?.try(&.as_h?) || {} of String => JSON::Any
      title = admin["title"]?.try(&.as_s?) || ""
      status = admin["current_status"]?.try(&.as_h?).try { |s| s["code"]?.try(&.as_h?).try { |c| c["valueOf_"]?.try(&.as_s?) } }
      dates = admin["key_dates"]?.try(&.as_h?)
      det = h["structure_determination_list"]?.try(&.as_h?).try { |l| l["structure_determination"]?.try(&.as_a?).try(&.first?) }.try(&.as_h?)
      method = det.try { |d| d["method"]?.try(&.as_s?) }
      res = nil
      res_method = nil
      if (ip = det.try { |d| d["image_processing"]?.try(&.as_a?).try(&.first?) }.try(&.as_h?)) && (fr = ip["final_reconstruction"]?.try(&.as_h?))
        res = fr["resolution"]?.try(&.as_h?).try { |r| number(r["valueOf_"]?) }
        res_method = fr["resolution_method"]?.try(&.as_s?)
      end
      fitted = [] of String
      if (cr = h["crossreferences"]?.try(&.as_h?)) && (pl = cr["pdb_list"]?.try(&.as_h?)) && (refs = pl["pdb_reference"]?.try(&.as_a?))
        refs.each { |r| r.as_h?.try { |x| x["pdb_id"]?.try(&.as_s?).try { |p| fitted << p.upcase } } }
      end
      Entry.new(id, title, status, method, res, res_method, h["map"]?.try { |m| map_info(m, id) }, fitted,
        dates.try { |d| d["deposition"]?.try(&.as_s?) }, dates.try { |d| d["map_release"]?.try(&.as_s?) })
    end

    private def self.number(v : JSON::Any?) : Float64?
      return unless v
      v.as_f? || v.as_i64?.try(&.to_f) || v.as_s?.try(&.to_f?)
    end

    private def self.map_info(m : JSON::Any, id : String) : MapInfo
      h = m.as_h? || fail("The map of #{id} is not an object")
      dims = h["dimensions"]?.try(&.as_h?) || fail("The map of #{id} has no dimensions")
      origin = h["origin"]?.try(&.as_h?) || {} of String => JSON::Any
      spacing = h["spacing"]?.try(&.as_h?) || fail("The map of #{id} has no spacing")
      pixel = h["pixel_spacing"]?.try(&.as_h?) || fail("The map of #{id} has no pixel_spacing")
      cell = h["cell"]?.try(&.as_h?) || fail("The map of #{id} has no cell")
      stats = h["statistics"]?.try(&.as_h?) || fail("The map of #{id} has no statistics")
      i = ->(src : Hash(String, JSON::Any), k : String) { src[k]?.try(&.as_i?).try(&.to_i32) || fail("The map of #{id} lacks an integer #{k}") }
      px = ->(k : String) { number(pixel[k]?.try(&.as_h?).try { |x| x["valueOf_"]? }) || fail("The map of #{id} lacks pixel_spacing #{k}") }
      cl = ->(k : String) { number(cell[k]?.try(&.as_h?).try { |x| x["valueOf_"]? }) || fail("The map of #{id} lacks cell #{k}") }
      st = ->(k : String) { number(stats[k]?) || fail("The map of #{id} lacks statistics #{k}") }
      contour = h["contour_list"]?.try(&.as_h?).try { |c| c["contour"]?.try(&.as_a?).try(&.first?).try(&.as_h?).try { |x| number(x["level"]?) } }
      MapInfo.new(h["file"]?.try(&.as_s?) || "", h["format"]?.try(&.as_s?) || "", h["data_type"]?.try(&.as_s?) || "",
        {i.call(dims, "col"), i.call(dims, "row"), i.call(dims, "sec")},
        {origin["col"]?.try(&.as_i?).try(&.to_i32) || 0, origin["row"]?.try(&.as_i?).try(&.to_i32) || 0, origin["sec"]?.try(&.as_i?).try(&.to_i32) || 0},
        {i.call(spacing, "x"), i.call(spacing, "y"), i.call(spacing, "z")},
        {px.call("x"), px.call("y"), px.call("z")},
        {cl.call("a"), cl.call("b"), cl.call("c"), cl.call("alpha"), cl.call("beta"), cl.call("gamma")},
        st.call("minimum"), st.call("maximum"), st.call("average"), st.call("std"), contour, h["size_kbytes"]?.try(&.as_i64?))
    end

    private def self.fail(message : String) : NoReturn
      raise Bio::ParseError.new(message, format: FORMAT)
    end
  end

  # The PDBe entry summary.
  module PDBe
    FORMAT = "PDBe"

    # Checks a PDB ID (a digit and three letters or digits), returns it in
    # lower case as PDBe's URLs use it. Raises `ArgumentError` otherwise.
    def self.check_id(id : String) : String
      raise ArgumentError.new("Invalid PDB ID #{id.inspect}: expected a digit and three letters or digits") unless id.matches?(/\A[0-9][A-Za-z0-9]{3}\z/)
      id.downcase
    end

    record Summary, id : String, title : String, methods : Array(String), deposition_date : String?, release_date : String?,
      revision_date : String?, authors : Array(String), entity_counts : Hash(String, Int32), assemblies : Array({String, String})

    # Reads `https://www.ebi.ac.uk/pdbe/api/pdb/entry/summary/<id>`.
    def self.parse_summary(json : String) : Summary
      doc = begin
        JSON.parse(json)
      rescue ex : JSON::ParseException
        raise Bio::ParseError.new("Invalid PDBe JSON: #{ex.message}", format: FORMAT)
      end
      top = doc.as_h? || fail("The PDBe response is not an object")
      id, list = top.first? || fail("The PDBe response is empty")
      e = list.as_a?.try(&.first?).try(&.as_h?) || fail("Entry #{id} has no summary")
      counts = {} of String => Int32
      e["number_of_entities"]?.try(&.as_h?).try &.each { |k, v| v.as_i?.try { |n| counts[k] = n.to_i32 } }
      assemblies = [] of {String, String}
      e["assemblies"]?.try(&.as_a?).try &.each do |a|
        h = a.as_h? || next
        assemblies << {h["assembly_id"]?.try(&.as_s?) || "", h["name"]?.try(&.as_s?) || ""}
      end
      Summary.new(id.upcase, e["title"]?.try(&.as_s?) || "", e["experimental_method"]?.try(&.as_a?).try(&.compact_map(&.as_s?)) || [] of String,
        e["deposition_date"]?.try(&.as_s?), e["release_date"]?.try(&.as_s?), e["revision_date"]?.try(&.as_s?),
        e["entry_authors"]?.try(&.as_a?).try(&.compact_map(&.as_s?)) || [] of String, counts, assemblies)
    end

    private def self.fail(message : String) : NoReturn
      raise Bio::ParseError.new(message, format: FORMAT)
    end
  end
end
