#!/usr/bin/env python3
"""Generates the original disorder fixtures (PDB, mmCIF, PDBML, BinaryCIF) of
one small invented structure with Python's standard library only, so the
Crystal readers are checked against an independent writer. Run from this
directory: `python3 generate.py`. The coordinates are invented; nothing is
copied from the wwPDB or any library."""
import struct

# group, serial, name, alt, resname, chain, label_asym, seq, icode, x, y, z, occ, b, elem, charge, model
A = []
def add(*a): A.append(a)
# chain A: GLY 1, SER 2 (OG/CB alt A,B), residue 3 SER/PRO (A/B), ALA 3A, water, zinc
add("ATOM",1,"N","."," GLY".strip(),"A","A",1," ",0.000,0.000,0.000,1.00,10.00,"N",None,1)
add("ATOM",2,"CA",".","GLY","A","A",1," ",1.458,0.000,0.000,1.00,10.50,"C",None,1)
add("ATOM",3,"C",".","GLY","A","A",1," ",2.009,1.420,0.000,1.00,11.00,"C",None,1)
add("ATOM",4,"O",".","GLY","A","A",1," ",1.251,2.390,0.000,1.00,11.50,"O",None,1)
add("ATOM",5,"N",".","SER","A","A",2," ",3.332,1.536,0.000,1.00,12.00,"N",None,1)
add("ATOM",6,"CA",".","SER","A","A",2," ",3.970,2.846,0.000,1.00,12.50,"C",None,1)
add("ATOM",7,"C",".","SER","A","A",2," ",5.490,2.710,0.000,1.00,13.00,"C",None,1)
add("ATOM",8,"O",".","SER","A","A",2," ",6.000,1.590,0.000,1.00,13.50,"O",None,1)
add("ATOM",9,"CB","A","SER","A","A",2," ",3.510,3.610,1.240,0.60,14.00,"C",None,1)
add("ATOM",10,"CB","B","SER","A","A",2," ",3.520,3.600,-1.250,0.40,14.50,"C",None,1)
add("ATOM",11,"OG","A","SER","A","A",2," ",3.980,4.930,1.150,0.60,15.00,"O",None,1)
add("ATOM",12,"OG","B","SER","A","A",2," ",3.900,4.950,-1.180,0.40,15.50,"O",None,1)
# residue 3: serine (A) / proline (B) share an ID
for k,(nm,xyz) in enumerate([("N",(6.200,3.800,0.100)),("CA",(7.650,3.790,0.150)),("C",(8.200,5.200,0.200)),("O",(7.500,6.180,0.250))]):
    add("ATOM",13+2*k,nm,"A","SER","A","A",3," ",xyz[0],xyz[1],xyz[2],0.70,16.00,nm[0],None,1)
    add("ATOM",14+2*k,nm,"B","PRO","A","A",3," ",xyz[0]+0.05,xyz[1]-0.05,xyz[2],0.30,17.00,nm[0],None,1)
add("ATOM",21,"OG","A","SER","A","A",3," ",8.100,3.000,1.300,0.70,16.50,"O",None,1)
add("ATOM",22,"CB","B","PRO","A","A",3," ",8.050,3.100,-1.200,0.30,17.50,"C",None,1)
add("ATOM",23,"CG","B","PRO","A","A",3," ",6.900,3.400,-2.100,0.30,18.00,"C",None,1)
add("ATOM",24,"CD","B","PRO","A","A",3," ",5.900,3.600,-1.000,0.30,18.50,"C",None,1)
# insertion-code residue
add("ATOM",25,"N",".","ALA","A","A",3,"A",9.500,5.300,0.250,1.00,19.00,"N",None,1)
add("ATOM",26,"CA",".","ALA","A","A",3,"A",10.050,6.650,0.300,1.00,19.50,"C",None,1)
add("ATOM",27,"CB",".","ALA","A","A",3,"A",11.570,6.600,0.350,1.00,20.00,"C",None,1)
# hetero atoms: water and a zinc ion, with a nitrogen carrying a charge in chain B
add("HETATM",28,"O",".","HOH","A","B",101," ",15.000,15.000,15.000,1.00,30.00,"O",None,1)
add("HETATM",29,"ZN",".","ZN","A","C",102," ",5.000,5.000,5.000,1.00,25.00,"Zn","2+",1)
# second model with shifted coordinates (a two-model file)
SECOND = [(g,s,n,al,rn,c,la,q,ic,x+0.5,y-0.25,z+0.125,o,b,e,ch,2) for (g,s,n,al,rn,c,la,q,ic,x,y,z,o,b,e,ch,m) in A]
A2 = A + SECOND
ANISO = {6: (0.0100,0.0200,0.0300,0.0010,-0.0020,0.0030)}  # CA of SER 2 in model 1
CELL = (25.0, 30.0, 35.0, 90.0, 100.0, 90.0, "P 1 21 1", 2)
TITLE = "INVENTED DISORDER TEST STRUCTURE"
ID = "9TST"

def pdb_name(name, elem):
    if len(name) >= 4: return name
    if len(elem) == 2: return name.ljust(4)
    return (" " + name).ljust(4)

def write_pdb(path):
    L = []
    L.append("HEADER    TEST DATA                               01-JAN-26   %s" % ID)
    L.append("TITLE     " + TITLE)
    L.append("EXPDTA    X-RAY DIFFRACTION")
    a,b,c,al,be,ga,sg,z = CELL
    L.append("CRYST1%9.3f%9.3f%9.3f%7.2f%7.2f%7.2f %-11s%4d" % (a,b,c,al,be,ga,sg,z))
    for model in (1,2):
        L.append("MODEL     %4d" % model)
        last_het = False
        ter_done = False
        for at in [x for x in A2 if x[16]==model]:
            g,s,n,alt,rn,ch,la,q,ic,x,y,z,o,b,e,chg,m = at
            if g == "HETATM" and not ter_done:
                L.append("TER   %5d      %3s %s%4d%s" % (s,"ALA","A",3,"A")); ter_done=True
            serial = s
            if ter_done: serial = s+1
            altc = " " if alt=="." else alt
            chgs = "" if chg is None else (chg[1]+chg[0])  # '2+' -> '+2'? PDB writes '2+'
            chgs = "" if chg is None else chg
            L.append("%-6s%5d %s%s%3s %s%4d%s   %8.3f%8.3f%8.3f%6.2f%6.2f          %2s%2s" %
                     (g, serial, pdb_name(n,e), altc, rn, ch, q, ic, x,y,z,o,b, e.upper(), chgs))
            if model==1 and s in ANISO:
                u = ANISO[s]
                L.append("ANISOU%5d %s%s%3s %s%4d%s %7d%7d%7d%7d%7d%7d          %2s%2s" %
                         (serial, pdb_name(n,e), altc, rn, ch, q, ic, *[round(v*10000) for v in u], e.upper(), ""))
        L.append("ENDMDL")
    L.append("END")
    open(path,"w").write("\n".join(l.rstrip() if not l.startswith(("ATOM","HETATM")) else l for l in L)+"\n")

def q(v):
    if v == "": return "?"
    if any(ch.isspace() for ch in v) or v[0] in "'\"_#$;[]":
        return "'%s'" % v if "'" not in v else '"%s"' % v
    return v

def write_cif(path):
    a,b,c,al,be,ga,sg,z = CELL
    L = ["# invented fixture, see generate.py", "data_%s" % ID, "_entry.id %s" % ID,
         "_struct.title", ";" + TITLE, ";", "_exptl.method 'X-RAY DIFFRACTION'",
         "_cell.length_a %s" % a, "_cell.length_b %s" % b, "_cell.length_c %s" % c,
         "_cell.angle_alpha %s" % al, "_cell.angle_beta %s" % be, "_cell.angle_gamma %s" % ga, "_cell.Z_PDB %d" % z,
         "_symmetry.space_group_name_H-M '%s'" % sg, "#", "loop_"]
    cols = "group_PDB id type_symbol label_atom_id label_alt_id label_comp_id label_asym_id label_seq_id pdbx_PDB_ins_code Cartn_x Cartn_y Cartn_z occupancy B_iso_or_equiv pdbx_formal_charge auth_seq_id auth_comp_id auth_asym_id auth_atom_id pdbx_PDB_model_num".split()
    L += ["_atom_site." + c_ for c_ in cols]
    for at in A2:
        g,s,n,alt,rn,ch,la,sq,ic,x,y,z_,o,bb,e,chg,m = at
        L.append(" ".join([g, str(s + (len(A) if m==2 else 0)), e.upper(), q(n), alt, rn, la, "." if g=="HETATM" else str(sq),
                           "?" if ic==" " else ic, "%.3f"%x, "%.3f"%y, "%.3f"%z_, "%.2f"%o, "%.2f"%bb,
                           "?" if chg is None else chg, str(sq), rn, ch, q(n), str(m)]))
    L += ["#", "loop_"]
    L += ["_atom_site_anisotrop." + c_ for c_ in ["id","pdbx_PDB_model_num","U[1][1]","U[2][2]","U[3][3]","U[1][2]","U[1][3]","U[2][3]"]]
    for s,u in ANISO.items():
        L.append("%d 1 %s" % (s, " ".join("%.4f"%v for v in u)))
    L.append("#")
    open(path,"w").write("\n".join(L)+"\n")

def write_xml(path):
    a,b,c,al,be,ga,sg,z = CELL
    X = ['<?xml version="1.0" encoding="UTF-8"?>',
         '<PDBx:datablock datablockName="%s" xmlns:PDBx="http://pdbml.pdb.org/schema/pdbx-v50.xsd" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">' % ID,
         ' <PDBx:entryCategory><PDBx:entry id="%s"/></PDBx:entryCategory>' % ID,
         ' <PDBx:structCategory><PDBx:struct entry_id="%s"><PDBx:title>%s</PDBx:title></PDBx:struct></PDBx:structCategory>' % (ID, TITLE),
         ' <PDBx:cellCategory><PDBx:cell entry_id="%s"><PDBx:Z_PDB>%d</PDBx:Z_PDB><PDBx:angle_alpha>%s</PDBx:angle_alpha><PDBx:angle_beta>%s</PDBx:angle_beta><PDBx:angle_gamma>%s</PDBx:angle_gamma><PDBx:length_a>%s</PDBx:length_a><PDBx:length_b>%s</PDBx:length_b><PDBx:length_c>%s</PDBx:length_c></PDBx:cell></PDBx:cellCategory>' % (ID,z,al,be,ga,a,b,c),
         ' <PDBx:symmetryCategory><PDBx:symmetry entry_id="%s"><PDBx:space_group_name_H-M>%s</PDBx:space_group_name_H-M></PDBx:symmetry></PDBx:symmetryCategory>' % (ID, sg),
         ' <PDBx:atom_siteCategory>']
    for at in A2:
        g,s,n,alt,rn,ch,la,sq,ic,x,y,z_,o,bb,e,chg,m = at
        sid = s + (len(A) if m==2 else 0)
        nil = ' xsi:nil="true"'
        X.append('  <PDBx:atom_site id="%d">' % sid)
        X.append('   <PDBx:B_iso_or_equiv>%.2f</PDBx:B_iso_or_equiv>' % bb)
        X.append('   <PDBx:Cartn_x>%.3f</PDBx:Cartn_x><PDBx:Cartn_y>%.3f</PDBx:Cartn_y><PDBx:Cartn_z>%.3f</PDBx:Cartn_z>' % (x,y,z_))
        X.append('   <PDBx:auth_asym_id>%s</PDBx:auth_asym_id><PDBx:auth_atom_id>%s</PDBx:auth_atom_id><PDBx:auth_comp_id>%s</PDBx:auth_comp_id><PDBx:auth_seq_id>%d</PDBx:auth_seq_id>' % (ch, n, rn, sq))
        X.append('   <PDBx:group_PDB>%s</PDBx:group_PDB>' % g)
        X.append('   <PDBx:label_alt_id%s/>' % nil if alt=="." else '   <PDBx:label_alt_id>%s</PDBx:label_alt_id>' % alt)
        X.append('   <PDBx:label_asym_id>%s</PDBx:label_asym_id><PDBx:label_atom_id>%s</PDBx:label_atom_id><PDBx:label_comp_id>%s</PDBx:label_comp_id>' % (la, n, rn))
        X.append('   <PDBx:label_seq_id%s/>' % nil if g=="HETATM" else '   <PDBx:label_seq_id>%d</PDBx:label_seq_id>' % sq)
        X.append('   <PDBx:occupancy>%.2f</PDBx:occupancy>' % o)
        X.append('   <PDBx:pdbx_PDB_ins_code%s/>' % nil if ic==" " else '   <PDBx:pdbx_PDB_ins_code>%s</PDBx:pdbx_PDB_ins_code>' % ic)
        X.append('   <PDBx:pdbx_PDB_model_num>%d</PDBx:pdbx_PDB_model_num>' % m)
        X.append('   <PDBx:pdbx_formal_charge%s/>' % nil if chg is None else '   <PDBx:pdbx_formal_charge>%s</PDBx:pdbx_formal_charge>' % chg)
        X.append('   <PDBx:type_symbol>%s</PDBx:type_symbol>' % e.upper())
        X.append('  </PDBx:atom_site>')
    X += [' </PDBx:atom_siteCategory>', '</PDBx:datablock>']
    open(path,"w").write("\n".join(X)+"\n")

# ---- BinaryCIF ----------------------------------------------------------
def mp(v):
    if v is None: return b"\xc0"
    if v is True: return b"\xc3"
    if v is False: return b"\xc2"
    if isinstance(v, int):
        if 0 <= v < 128: return bytes([v])
        if -32 <= v < 0: return struct.pack(">b", v)
        if 0 <= v < 256: return b"\xcc" + bytes([v])
        if 0 <= v < 65536: return b"\xcd" + struct.pack(">H", v)
        if 0 <= v < 2**32: return b"\xce" + struct.pack(">I", v)
        return b"\xd3" + struct.pack(">q", v)
    if isinstance(v, float): return b"\xcb" + struct.pack(">d", v)
    if isinstance(v, str):
        b = v.encode(); n = len(b)
        if n < 32: return bytes([0xa0|n]) + b
        if n < 256: return b"\xd9" + bytes([n]) + b
        return b"\xda" + struct.pack(">H", n) + b
    if isinstance(v, (bytes, bytearray)):
        n = len(v)
        if n < 256: return b"\xc4" + bytes([n]) + bytes(v)
        if n < 65536: return b"\xc5" + struct.pack(">H", n) + bytes(v)
        return b"\xc6" + struct.pack(">I", n) + bytes(v)
    if isinstance(v, list):
        n = len(v)
        h = bytes([0x90|n]) if n < 16 else (b"\xdc" + struct.pack(">H", n))
        return h + b"".join(mp(x) for x in v)
    if isinstance(v, dict):
        n = len(v)
        h = bytes([0x80|n]) if n < 16 else (b"\xde" + struct.pack(">H", n))
        return h + b"".join(mp(k) + mp(x) for k, x in v.items())
    raise TypeError(type(v))

def pack_ints(vals, byte_count, unsigned):
    if byte_count == 1: up, down = (255, 0) if unsigned else (127, -128)
    else: up, down = (65535, 0) if unsigned else (32767, -32768)
    out = []
    for v in vals:
        if v >= 0:
            while v >= up: out.append(up); v -= up
            out.append(v)
        else:
            while v <= down: out.append(down); v -= down
            out.append(v)
    return out

def byte_array(vals, t):
    fmt = {1:"b",2:"h",3:"i",4:"B",5:"H",6:"I",32:"f",33:"d"}[t]
    return struct.pack("<%d%s" % (len(vals), fmt), *vals)

def col_int_delta(name, vals, w=1):
    d = [vals[0]] + [vals[i]-vals[i-1] for i in range(1,len(vals))]
    p = pack_ints(d, w, False)
    return {"name": name, "data": {"encoding": [{"kind":"Delta","origin":0,"srcType":3},
            {"kind":"IntegerPacking","byteCount":w,"isUnsigned":False,"srcSize":len(vals)},
            {"kind":"ByteArray","type":1 if w==1 else 2}], "data": byte_array(p, 1 if w==1 else 2)}, "mask": None}

def col_int_plain(name, vals):
    return {"name": name, "data": {"encoding":[{"kind":"ByteArray","type":3}], "data": byte_array(vals,3)}, "mask": None}

def col_runlength(name, vals):
    runs = []
    for v in vals:
        if runs and runs[-1][0] == v: runs[-1][1] += 1
        else: runs.append([v,1])
    flat = [x for r in runs for x in r]
    return {"name": name, "data": {"encoding":[{"kind":"RunLength","srcType":3,"srcSize":len(vals)},
            {"kind":"IntegerPacking","byteCount":1,"isUnsigned":True,"srcSize":len(flat)},
            {"kind":"ByteArray","type":4}], "data": byte_array(pack_ints(flat,1,True),4)}, "mask": None}

def col_fixed_delta(name, vals, factor):
    ints = [round(v*factor) for v in vals]
    d = [ints[0]] + [ints[i]-ints[i-1] for i in range(1,len(ints))]
    p = pack_ints(d, 2, False)
    return {"name": name, "data": {"encoding":[{"kind":"FixedPoint","factor":factor,"srcType":33},
            {"kind":"Delta","origin":0,"srcType":3},
            {"kind":"IntegerPacking","byteCount":2,"isUnsigned":False,"srcSize":len(ints)},
            {"kind":"ByteArray","type":2}], "data": byte_array(p,2)}, "mask": None}

def col_fixed(name, vals, factor):
    ints = [round(v*factor) for v in vals]
    p = pack_ints(ints, 2, False)
    return {"name": name, "data": {"encoding":[{"kind":"FixedPoint","factor":factor,"srcType":33},
            {"kind":"IntegerPacking","byteCount":2,"isUnsigned":False,"srcSize":len(ints)},
            {"kind":"ByteArray","type":2}], "data": byte_array(p,2)}, "mask": None}

def col_string(name, vals, masked=None):
    """masked: list of 0/1/2 (present, '.', '?') or None."""
    uniq = []
    for v in vals:
        if v not in uniq: uniq.append(v)
    offsets = [0]
    for u in uniq: offsets.append(offsets[-1] + len(u))
    idx = [uniq.index(v) for v in vals]
    col = {"name": name, "data": {"encoding":[{"kind":"StringArray","dataEncoding":[{"kind":"ByteArray","type":4}],
           "stringData":"".join(uniq),"offsetEncoding":[{"kind":"ByteArray","type":5}],"offsets":byte_array(offsets,5)}],
           "data": byte_array(idx,4)}, "mask": None}
    if masked is not None:
        col["mask"] = {"encoding":[{"kind":"ByteArray","type":4}], "data": byte_array(masked,4)}
    return col

def write_bcif(path):
    a,b,c,al,be,ga,sg,z = CELL
    rows = [(at[0], at[1] + (len(A) if at[16]==2 else 0)) + at[2:] for at in A2]
    g = lambda i: [r[i] for r in rows]
    n = len(rows)
    alt = g(3); ins = g(8); chg = g(15)
    cols = [
      col_string("group_PDB", g(0)),
      col_int_delta("id", g(1)),
      col_string("type_symbol", [e.upper() for e in g(14)]),
      col_string("label_atom_id", g(2)),
      col_string("label_alt_id", ["" if x=="." else x for x in alt], [1 if x=="." else 0 for x in alt]),
      col_string("label_comp_id", g(4)),
      col_string("label_asym_id", g(6)),
      col_int_plain("label_seq_id", [0 if r[0]=="HETATM" else r[7] for r in rows]),
      col_string("pdbx_PDB_ins_code", ["" if x==" " else x for x in ins], [2 if x==" " else 0 for x in ins]),
      col_fixed_delta("Cartn_x", g(9), 1000), col_fixed_delta("Cartn_y", g(10), 1000), col_fixed_delta("Cartn_z", g(11), 1000),
      col_fixed("occupancy", g(12), 100), col_fixed("B_iso_or_equiv", g(13), 100),
      col_string("pdbx_formal_charge", ["" if x is None else x for x in chg], [2 if x is None else 0 for x in chg]),
      col_int_plain("auth_seq_id", g(7)),
      col_string("auth_comp_id", g(4)),
      col_string("auth_asym_id", g(5)),
      col_string("auth_atom_id", g(2)),
      col_runlength("pdbx_PDB_model_num", g(16)),
    ]
    # label_seq_id of hetero rows is masked as '.'
    cols[7]["mask"] = {"encoding":[{"kind":"ByteArray","type":4}], "data": byte_array([1 if r[0]=="HETATM" else 0 for r in rows],4)}
    def one_str(name, v): return col_string(name, [v])
    def one_f(name, v): return {"name":name,"data":{"encoding":[{"kind":"ByteArray","type":33}],"data":byte_array([v],33)},"mask":None}
    cats = [
      {"name":"_entry","rowCount":1,"columns":[one_str("id", ID)]},
      {"name":"_struct","rowCount":1,"columns":[one_str("title", TITLE)]},
      {"name":"_cell","rowCount":1,"columns":[one_f("length_a",a),one_f("length_b",b),one_f("length_c",c),one_f("angle_alpha",al),one_f("angle_beta",be),one_f("angle_gamma",ga),col_int_plain("Z_PDB",[z])]},
      {"name":"_symmetry","rowCount":1,"columns":[one_str("space_group_name_H-M", sg)]},
      {"name":"_atom_site","rowCount":n,"columns":cols},
    ]
    doc = {"version":"0.3.0","encoder":"bio-crystal fixture generator","dataBlocks":[{"header":ID,"categories":cats}]}
    open(path,"wb").write(mp(doc))

if __name__ == "__main__":
    write_pdb("disorder.pdb"); write_cif("disorder.cif"); write_xml("disorder.xml"); write_bcif("disorder.bcif")
    print(len(A2), "atom rows")
