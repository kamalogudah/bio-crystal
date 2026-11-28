require "./cif"
require "./pdb_file"

module Bio::Structure
  # Reads and writes mmCIF, and builds a `Structure` from any CIF-model
  # `DataBlock` (BinaryCIF and PDBML read into the same model).
  #
  # ```
  # s = Bio::Structure::MMCIFFile.read(File.read("1crn.cif"))
  # s = Bio::Structure::MMCIFFile.read(text, chain: :label)
  # Bio::Structure::MMCIFFile.write(s, io)
  # ```
  #
  # ## Mapping
  #
  # `_atom_site` rows become atoms: the model from `pdbx_PDB_model_num`
  # (model id is its order of appearance, `serial` the number), the chain from
  # `auth_asym_id` (`chain: :label` uses `label_asym_id`; the other is kept in
  # `Chain#label_id`), the residue ID from `auth_seq_id` and
  # `pdbx_PDB_ins_code`, the residue name from `label_comp_id`, and the
  # alternate location from `label_alt_id`. `group_PDB` of `HETATM` gives the
  # hetero field as in `PDBFile`. `_atom_site_anisotrop` fills `Atom#anisou`.
  # `_cell` and `_symmetry` give `Structure#cell`, `_space_group_symop` (or
  # `_symmetry_equiv`) `Structure#symmetry_operations`,
  # `_pdbx_struct_assembly*` `Structure#assemblies`; `_struct.title`,
  # `_struct_keywords.pdbx_keywords`, `_exptl.method`, and `_refine`/`_reflns`
  # resolution fill `header`.
  #
  # Rows missing coordinates, or with unparsable numbers, raise
  # `Bio::ParseError`.
  module MMCIFFile
    enum Chains
      Auth
      Label
    end

    def self.read(text : String, *, block : String? = nil, chain : Chains = Chains::Auth) : Structure
      blocks = CIF.parse(text)
      b = block ? (blocks.find { |x| x.name == block } || raise KeyError.new("No data block #{block}")) : blocks.first? || raise Bio::ParseError.new("No data block", format: "mmCIF")
      Builder.build(b, chain)
    end

    def self.read_file(path : Path | String, **options) : Structure
      read(File.read(path), **options)
    end

    # Builds a `Structure` from the `_atom_site` category of *block*.
    def self.from_block(block : CIF::DataBlock, chain : Chains = Chains::Auth) : Structure
      Builder.build(block, chain)
    end

    module Builder
      def self.build(block : CIF::DataBlock, chains_by : Chains) : Structure
        id = block.value("_entry.id") || block.name
        s = Structure.new(id)
        header(block, s)
        if a = block["atom_site"]?
          atoms(a, block, s, chains_by)
        end
        s.assemblies = Assembly.from_cif(block)
        s.seqres = seqres(block, s, chains_by)
        s.symmetry_operations = symmetry_operations(block)
        s
      end

      private def self.header(b : CIF::DataBlock, s : Structure) : Nil
        {"title" => "_struct.title", "classification" => "_struct_keywords.pdbx_keywords", "method" => "_exptl.method",
         "date" => "_pdbx_database_status.recvd_initial_deposition_date"}.each do |k, tag|
          if v = b.value(tag)
            s.header[k] = v
          end
        end
        if r = b.value("_refine.ls_d_res_high") || b.value("_reflns.d_resolution_high")
          s.header["resolution"] = r
        end
        if (la = b.value("_cell.length_a")) && (lb = b.value("_cell.length_b")) && (lc = b.value("_cell.length_c"))
          f = ->(tag : String, dflt : Float64) { b.value(tag).try(&.to_f?) || dflt }
          s.cell = Cell.new(la.to_f, lb.to_f, lc.to_f, f.call("_cell.angle_alpha", 90.0), f.call("_cell.angle_beta", 90.0),
            f.call("_cell.angle_gamma", 90.0), b.value("_symmetry.space_group_name_H-M") || "P 1",
            b.value("_cell.Z_PDB").try(&.to_i?) || 1)
        end
      end

      # The declared polymer sequences by chain ID: `_pdbx_poly_seq_scheme`
      # (by author strand, or label asym with `chain: :label`), else
      # `_entity_poly_seq` expanded over the `_struct_asym` chains of each
      # entity. A residue number repeated for microheterogeneity counts once.
      private def self.seqres(block : CIF::DataBlock, s : Structure, chains_by : Chains) : Hash(String, Array(String))
        result = {} of String => Array(String)
        if t = block["pdbx_poly_seq_scheme"]?
          seen = Set({String, String}).new
          key = chains_by.label? || !t.has_column?("pdb_strand_id") ? "asym_id" : "pdb_strand_id"
          t.size.times do |r|
            chain = t.present(r, key) || next
            seq_id = t.present(r, "seq_id") || next
            mon = t.present(r, "mon_id") || next
            next unless seen.add?({chain, seq_id})
            (result[chain] ||= [] of String) << mon
          end
        elsif (poly = block["entity_poly_seq"]?) && (asym = block["struct_asym"]?)
          by_entity = {} of String => Array(String)
          seen = Set({String, String}).new
          poly.size.times do |r|
            e = poly.present(r, "entity_id") || next
            next unless seen.add?({e, poly.present(r, "num") || ""})
            (by_entity[e] ||= [] of String) << (poly.present(r, "mon_id") || "UNK")
          end
          labels = {} of String => String
          s.chains.each { |c| labels[c.label_id || c.id] = c.id }
          asym.size.times do |r|
            seq = by_entity[asym.present(r, "entity_id") || ""]? || next
            label = asym.present(r, "id") || next
            id = chains_by.label? ? label : (labels[label]? || next)
            result[id] ||= seq.dup
          end
        end
        result
      end

      # The operations of `_space_group_symop.operation_xyz` or the older
      # `_symmetry_equiv_pos_as_xyz`; raises `Bio::ParseError` if one does
      # not parse.
      private def self.symmetry_operations(block : CIF::DataBlock) : Array(SymmetryOperation)
        t = block["space_group_symop"]? || block["symmetry_equiv"]? || return [] of SymmetryOperation
        column = t.has_column?("operation_xyz") ? "operation_xyz" : (t.has_column?("pos_as_xyz") ? "pos_as_xyz" : return [] of SymmetryOperation)
        t.size.times.compact_map do |r|
          text = t.present(r, column) || next
          begin
            SymmetryOperation.parse(text)
          rescue ex : ArgumentError
            raise Bio::ParseError.new("Bad symmetry operation: #{ex.message}", format: "mmCIF", line_number: (r + 1).to_i64)
          end
        end.to_a
      end

      private def self.atoms(t : CIF::Category, block : CIF::DataBlock, s : Structure, chains_by : Chains) : Nil
        c_group = t.index?("group_pdb")
        c_id = t.index?("id")
        c_elem = t.index?("type_symbol")
        c_atom = t.index?("label_atom_id") || t.index?("auth_atom_id")
        c_alt = t.index?("label_alt_id")
        c_comp = t.index?("label_comp_id") || t.index?("auth_comp_id")
        c_label_asym = t.index?("label_asym_id")
        c_auth_asym = t.index?("auth_asym_id")
        c_seq = t.index?("auth_seq_id") || t.index?("label_seq_id")
        c_label_seq = t.index?("label_seq_id")
        c_icode = t.index?("pdbx_pdb_ins_code")
        c_x = t.index?("cartn_x")
        c_y = t.index?("cartn_y")
        c_z = t.index?("cartn_z")
        c_occ = t.index?("occupancy")
        c_b = t.index?("b_iso_or_equiv")
        c_chg = t.index?("pdbx_formal_charge")
        c_model = t.index?("pdbx_pdb_model_num")
        unless c_atom && c_comp && c_x && c_y && c_z && (c_auth_asym || c_label_asym) && c_seq
          raise Bio::ParseError.new("_atom_site lacks required columns (atom, comp, asym, seq, Cartn_x/y/z)", format: "mmCIF")
        end
        w = t.columns.size
        d = t.data
        by_serial = {} of String => Atom
        models = {} of String => Model
        chain_index = {} of {Int32, String} => Chain
        sequential = 0
        t.size.times do |r|
          base = r * w
          row = r + 1
          fail = ->(m : String) { raise Bio::ParseError.new("#{m} in _atom_site row #{row}", format: "mmCIF", line_number: row.to_i64) }
          model_key = c_model ? d[base + c_model] : "1"
          model = models[model_key]? || begin
            m = Model.new(models.size, model_key.to_i?)
            s.add(m)
            models[model_key] = m
            m
          end
          label_asym = c_label_asym ? d[base + c_label_asym] : ""
          auth_asym = c_auth_asym ? d[base + c_auth_asym] : ""
          cid, lid = chains_by.auth? ? {auth_asym, label_asym} : {label_asym, auth_asym}
          cid = lid if cid.empty? || cid == "." || cid == "?"
          cid = "" if cid == "." || cid == "?"
          lid = "" if lid == "." || lid == "?"
          chain = chain_index[{model.id, cid}]? || begin
            c = Chain.new(cid, lid.empty? || lid == cid ? nil : lid)
            model.add(c)
            chain_index[{model.id, cid}] = c
            c
          end
          resname = d[base + c_comp.not_nil!]
          seq_text = d[base + c_seq.not_nil!]
          seq = seq_text.to_i? || fail.call("Invalid residue number #{seq_text.inspect}")
          icode = ' '
          if c_icode
            v = d[base + c_icode]
            icode = v[0] unless v == "?" || v == "." || v.empty?
          end
          group = c_group ? d[base + c_group] : "ATOM"
          hetero = group == "HETATM"
          het_field = !hetero ? " " : (PDBFile::WATER_NAMES.includes?(resname) ? "W" : "H_#{resname}")
          num = ->(col : Int32?, name : String) {
            if col.nil?
              nil
            else
              v = d[base + col]
              fail.call("Missing #{name}") if v == "?" || v == "."
              v.to_f? || fail.call("Invalid #{name} #{v.inspect}")
            end
          }
          x = num.call(c_x, "Cartn_x") || fail.call("Missing Cartn_x")
          y = num.call(c_y, "Cartn_y") || fail.call("Missing Cartn_y")
          z = num.call(c_z, "Cartn_z") || fail.call("Missing Cartn_z")
          occ = c_occ && !{"?", "."}.includes?(d[base + c_occ]) ? num.call(c_occ, "occupancy") || 1.0 : 1.0
          bf = c_b && !{"?", "."}.includes?(d[base + c_b]) ? num.call(c_b, "B_iso_or_equiv") || 0.0 : 0.0
          alt = ' '
          if c_alt
            v = d[base + c_alt]
            alt = v[0] unless v == "." || v == "?" || v.empty?
          end
          serial_text = c_id ? d[base + c_id] : ""
          serial = serial_text.to_i? || (sequential + 1)
          sequential = serial
          elem = c_elem ? d[base + c_elem] : ""
          charge = nil
          if c_chg
            v = d[base + c_chg]
            charge = v unless v == "?" || v == "." || v.empty? || v == "0"
          end
          atom = Atom.new(d[base + c_atom.not_nil!], Vec3.new(x, y, z), bfactor: bf, occupancy: occ, altloc: alt,
            serial: serial, element: elem.empty? || elem == "?" ? nil : elem.capitalize, charge: charge)
          atom.hetero = hetero
          rid = {het_field, seq, icode}
          residue = residue_for(chain, rid, resname)
          residue.auth_asym_id = auth_asym unless auth_asym.empty? || auth_asym == "." || auth_asym == "?"
          residue.label_asym_id = label_asym unless label_asym.empty? || label_asym == "." || label_asym == "?"
          if c_label_seq
            residue.label_seq_id = d[base + c_label_seq].to_i?
          end
          begin
            residue.add(atom)
          rescue ex : ArgumentError
            fail.call(ex.message || "Duplicate atom")
          end
          by_serial["#{model_key}/#{serial_text.empty? ? serial.to_s : serial_text}"] = atom
        end
        anisotropic(block, by_serial)
      end

      private def self.residue_for(chain : Chain, rid : ResidueId, resname : String) : Residue
        existing = chain[rid]?
        return chain.add(Residue.new(rid, resname)) if existing.nil?
        if existing.is_a?(DisorderedResidue)
          return existing.children[resname]? || begin
            r = Residue.new(rid, resname)
            existing.add(r)
            r
          end
        end
        return existing if existing.resname == resname
        r = Residue.new(rid, resname)
        chain.add(r)
        r
      end

      private def self.anisotropic(block : CIF::DataBlock, by_serial : Hash(String, Atom)) : Nil
        t = block["atom_site_anisotrop"]? || return
        names = ["u[1][1]", "u[2][2]", "u[3][3]", "u[1][2]", "u[1][3]", "u[2][3]"]
        return unless names.all? { |n| t.has_column?(n) } && t.has_column?("id")
        model_col = t.has_column?("pdbx_pdb_model_num")
        t.size.times do |r|
          key = "#{model_col ? t[r, "pdbx_PDB_model_num"] : "1"}/#{t[r, "id"]}"
          atom = by_serial[key]? || next
          vals = names.map { |n| t[r, n].to_f? }
          next if vals.any?(Nil)
          atom.anisou = vals.map(&.not_nil!)
        end
      end
    end

    def self.write(s : Structure, io : ::IO) : Nil
      io << "data_" << (s.id.empty? ? "structure" : s.id) << "\n#\n"
      io << "_entry.id " << CIF.quote(s.id.empty? ? "?" : s.id) << "\n#\n"
      if t = s.header["title"]?
        io << "_struct.title " << (t.includes?('\n') ? CIF.quote(t.tr("\n", " ")) : CIF.quote(t)) << "\n#\n"
      end
      if c = s.header["classification"]?
        io << "_struct_keywords.pdbx_keywords " << CIF.quote(c) << "\n#\n"
      end
      if m = s.header["method"]?
        io << "_exptl.method " << CIF.quote(m) << "\n#\n"
      end
      if r = s.header["resolution"]?
        io << "_refine.ls_d_res_high " << r << "\n#\n"
      end
      if c = s.cell
        io << "_cell.length_a " << c.a << "\n_cell.length_b " << c.b << "\n_cell.length_c " << c.c << '\n'
        io << "_cell.angle_alpha " << c.alpha << "\n_cell.angle_beta " << c.beta << "\n_cell.angle_gamma " << c.gamma << '\n'
        io << "_cell.Z_PDB " << c.z << '\n'
        io << "_symmetry.space_group_name_H-M " << CIF.quote(c.space_group) << "\n#\n"
      end
      columns = %w[group_PDB id type_symbol label_atom_id label_alt_id label_comp_id label_asym_id label_seq_id
        pdbx_PDB_ins_code Cartn_x Cartn_y Cartn_z occupancy B_iso_or_equiv pdbx_formal_charge auth_seq_id
        auth_comp_id auth_asym_id auth_atom_id pdbx_PDB_model_num]
      rows = IO::Memory.new
      aniso = IO::Memory.new
      n = 0
      s.models.each do |model|
        model.chains.each do |chain|
          chain.residues.each do |res|
            kids = res.is_a?(DisorderedResidue) ? res.children.values : [res.as(Residue)]
            kids.each do |rr|
              rr.atoms.each do |a|
                (a.is_a?(DisorderedAtom) ? a.children.values : [a]).each do |x|
                  n += 1
                  serial = x.serial > 0 ? x.serial : n
                  write_row(rows, x, rr, chain, model, serial)
                  if u = x.anisou
                    aniso << serial << ' ' << CIF.quote(x.name) << ' ' << model.serial
                    u.each { |v| aniso << ' ' << v }
                    aniso << '\n'
                  end
                end
              end
            end
          end
        end
      end
      io << "loop_\n"
      columns.each { |column| io << "_atom_site." << column << '\n' }
      io << rows.to_s
      unless aniso.empty?
        io << "#\nloop_\n"
        %w[id auth_atom_id pdbx_PDB_model_num U[1][1] U[2][2] U[3][3] U[1][2] U[1][3] U[2][3]].each { |column| io << "_atom_site_anisotrop." << column << '\n' }
        io << aniso.to_s
      end
      io << "#\n"
    end

    def self.to_s(s : Structure) : String
      String.build { |io| write(s, io) }
    end

    private def self.write_row(io : ::IO, a : Atom, r : Residue, chain : Chain, model : Model, serial : Int32) : Nil
      label_seq = r.label_seq_id || (r.hetero? ? nil : r.seq_number)
      io << (a.hetero || r.hetero? ? "HETATM" : "ATOM") << ' ' << serial << ' ' << CIF.quote(a.element.upcase) << ' '
      io << CIF.quote(a.name) << ' ' << (a.altloc == ' ' ? "." : a.altloc.to_s) << ' ' << CIF.quote(r.resname) << ' '
      io << CIF.quote(r.label_asym_id || chain.label_id || chain.id) << ' ' << (label_seq || ".") << ' '
      io << (r.insertion_code == ' ' ? "?" : r.insertion_code.to_s) << ' '
      io << a.coord.x << ' ' << a.coord.y << ' ' << a.coord.z << ' ' << a.occupancy << ' ' << a.bfactor << ' '
      io << (a.charge ? CIF.quote(a.charge.not_nil!) : "?") << ' ' << r.seq_number << ' ' << CIF.quote(r.resname) << ' '
      io << CIF.quote(r.auth_asym_id || chain.id) << ' ' << CIF.quote(a.name) << ' ' << model.serial << '\n'
    end
  end
end
