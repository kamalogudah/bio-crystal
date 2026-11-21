import os
out = "spec/fixtures/search_io/hmmer3"
os.makedirs(out, exist_ok=True)
def w(name, text):
    open(os.path.join(out, name), "w").write(text)

def blocks(mname, m_start, mseq, mid, tname, t_start, tseq, pp, cs=None, width=60):
    """HMMER-style alignment blocks, wrapped at `width` columns."""
    nm = max(len(mname), len(tname))
    res = []
    ms, ts = m_start, t_start
    for i in range(0, len(mseq), width):
        ma, mi, ta, pa = mseq[i:i+width], mid[i:i+width], tseq[i:i+width], pp[i:i+width]
        m_n = sum(1 for c in ma if c not in "-.")
        t_n = sum(1 for c in ta if c != "-")
        m_e, t_e = ms + m_n - 1, ts + t_n - 1
        prefix = 2 + nm + 1 + 7 + 1  # "  name start " with start in 7 columns
        lines = []
        if cs is not None:
            lines.append(" " * prefix + cs[i:i+width] + " CS")
        lines.append(f"  {mname:>{nm}} {ms:>7} {ma} {m_e}")
        lines.append(" " * prefix + mi)
        lines.append(f"  {tname:>{nm}} {ts:>7} {ta} {t_e}")
        lines.append(" " * prefix + pa + " PP")
        res.append("\n".join(lines))
        ms, ts = m_e + 1, t_e + 1
    return "\n\n".join(res)

HEADER = """# {prog} :: {desc}
# HMMER 3.4 (Aug 2023); http://hmmer.org/
# Copyright (C) 2023 Howard Hughes Medical Institute.
# Freely distributed under the BSD open source license.
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# {qlabel}:{qpad}{qfile}
# {tlabel}:{tpad}{tfile}
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

"""

# One 80-column model; seq1 matches it with one 75-column domain (two blocks),
# seq2 with two gapped domains.
M1 = "ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY"[:80]
d1_model = M1[0:75]
d1_target = d1_model[:30] + "S" + d1_model[31:60] + "T" + d1_model[61:]   # two substitutions
d1_mid = "".join(c if c == t else ("+" if (c, t) in {("C", "S"), ("W", "T")} or True and False else " ") for c, t in zip(d1_model, d1_target))
d1_mid = d1_mid[:30] + "+" + d1_mid[31:60] + " " + d1_mid[61:]
d1_pp = ("9" * 30 + "7" + "8" * 29 + "5" + "9" * 13 + "*" * 1)[:75].ljust(75, "9")
d1_cs = "E" * 10 + "H" * 40 + "C" * 25

d2a_model = "ACDEFGHIKLMNPQRSTV"
d2a_target = "ACDEF-HIKLMNPQRSTV"
d2a_mid = "ACDEF HIKLMNPQRSTV"
d2a_pp = "9" * 18
d2b_model = "KLMNPQRS..TVWYAC"
d2b_target = "KLMNPQRSAGTVWYAC"
d2b_mid = "KLMNPQRS  TVWYAC"
d2b_pp = "8" * 16

search = HEADER.format(prog="hmmsearch", desc="search profile(s) against a sequence database",
                       qlabel="query HMM file", qpad="                  ", qfile="toy.hmm",
                       tlabel="target sequence database", tpad="        ", tfile="toy.fa")
search += """Query:       toy  [M=80]
Accession:   TOY001.1
Description: An invented toy domain
Scores for complete sequences (score includes all domains):
   --- full sequence ---   --- best 1 domain ---    -#dom-
    E-value  score  bias    E-value  score  bias    exp  N  Sequence Description
    ------- ------ -----    ------- ------ -----   ---- --  -------- -----------
    1.2e-10   38.1   0.4    1.5e-10   37.8   0.4    1.0   1  seq1     first toy sequence
    3.4e-04   18.0   0.1      4e-04   17.7   0.1    2.1   2  seq2     second toy sequence
  ------ inclusion threshold ------
       0.05   10.2   0.0       0.07    9.9   0.0    1.2   1  seq3     weak toy sequence


Domain annotation for each sequence (and alignments):
>> seq1  first toy sequence
   #    score  bias  c-Evalue  i-Evalue hmmfrom  hmm to    alifrom  ali to    envfrom  env to     acc
 ---   ------ ----- --------- --------- ------- -------    ------- -------    ------- -------    ----
   1 !   37.8   0.4   4.5e-14   1.5e-10       1      75 [.       5      79 ..       4      80 .] 0.97

  Alignments for each domain:
  == domain 1  score: 37.8 bits;  conditional E-value: 4.5e-14
""" + blocks("toy", 1, d1_model, d1_mid, "seq1", 5, d1_target, d1_pp, d1_cs) + """

>> seq2  second toy sequence
   #    score  bias  c-Evalue  i-Evalue hmmfrom  hmm to    alifrom  ali to    envfrom  env to     acc
 ---   ------ ----- --------- --------- ------- -------    ------- -------    ------- -------    ----
   1 ?    9.0   0.0     0.011      0.02       1      18 [.       3      19 ..       2      20 .] 0.90
   2 !   17.7   0.1   1.0e-07     4e-04      40      53 ..      40      55 ..      39      56 .. 0.95

  Alignments for each domain:
  == domain 1  score: 9.0 bits;  conditional E-value: 0.011
""" + blocks("toy", 1, d2a_model, d2a_mid, "seq2", 3, d2a_target, d2a_pp) + """

  == domain 2  score: 17.7 bits;  conditional E-value: 1e-07
""" + blocks("toy", 40, d2b_model, d2b_mid, "seq2", 40, d2b_target, d2b_pp) + """

>> seq3  weak toy sequence
   #    score  bias  c-Evalue  i-Evalue hmmfrom  hmm to    alifrom  ali to    envfrom  env to     acc
 ---   ------ ----- --------- --------- ------- -------    ------- -------    ------- -------    ----
   1 ?    9.9   0.0      0.05      0.07       2      10 .. 	      7      15 ..       6      16 .. 0.88


Internal pipeline statistics summary:
-------------------------------------
Query model(s):                            1  (80 nodes)
Target sequences:                          3  (260 residues searched)
Passed MSV filter:                         3  (1); expected 0.1 (0.02)
Passed bias filter:                        3  (1); expected 0.1 (0.02)
Initial search space (Z):                  3  [actual number of targets]
Domain search space  (domZ):               3  [number of targets reported over threshold]
# CPU time: 0.00u 0.00s 00:00:00.00 Elapsed: 00:00:00.00
# Mc/sec: 5.00
//
[ok]
"""
# the weak hit has no alignment (--noali-like): fix tab artefact above
search = search.replace(" ..  \t      7", " ..       7")
w("hmmsearch.out", search)

# hmmscan: the query is a sequence, hits are models
d3_model = "ACDEFGHIKLMNPQRSTVWY"
d3_target = "ACDEFGHIKLMNPQRSTVWY"
scan = HEADER.format(prog="hmmscan", desc="search sequence(s) against a profile database",
                     qlabel="target HMM database", qpad="               ", qfile="toy.hmm",
                     tlabel="query sequence file", tpad="                ", tfile="toy.fa")
scan = scan.replace("# target HMM database:               toy.hmm\n# query sequence file:                toy.fa", "# target HMM database:               toy.hmm\n# query sequence file:             toy.fa")
scan += """Query:       seqA  [L=100]
Description: invented query sequence
Scores for complete sequences (score includes all domains):
   --- full sequence ---   --- best 1 domain ---    -#dom-
    E-value  score  bias    E-value  score  bias    exp  N  Model    Description
    ------- ------ -----    ------- ------ -----   ---- --  -------- -----------
    2.0e-06   25.1   0.2    2.5e-06   24.9   0.2    1.0   1  toy      An invented toy domain


Domain annotation for each model (and alignments):
>> toy  An invented toy domain
   #    score  bias  c-Evalue  i-Evalue hmmfrom  hmm to    alifrom  ali to    envfrom  env to     acc
 ---   ------ ----- --------- --------- ------- -------    ------- -------    ------- -------    ----
   1 !   24.9   0.2   8.0e-10   2.5e-06       1      20 [.      11      30 ..      10      31 .] 0.96

  Alignments for each domain:
  == domain 1  score: 24.9 bits;  conditional E-value: 8e-10
""" + blocks("toy", 1, d3_model, d3_model, "seqA", 11, d3_target, "9" * 20) + """


Internal pipeline statistics summary:
-------------------------------------
Query sequence(s):                         1  (100 residues searched)
Target model(s):                           1  (80 nodes)
Initial search space (Z):                  1  [actual number of targets]
Domain search space  (domZ):               1  [number of targets reported over threshold]
# CPU time: 0.00u 0.00s 00:00:00.00 Elapsed: 00:00:00.00
# Mc/sec: 1.00
//
[ok]
"""
w("hmmscan.out", scan)

TAIL = """#
# Program:         {prog}
# Version:         3.4 (Aug 2023)
# Pipeline mode:   {mode}
# Query file:      {qf}
# Target file:     {tf}
# Option settings: {prog} --{opt} out toy.hmm toy.fa
# Current dir:     /tmp
# Date:            Fri Nov 20 10:00:00 2026
# [ok]
"""
tbl = """#                                                               --- full sequence ---- --- best 1 domain ---- --- domain number estimation ----
# target name        accession  query name           accession    E-value  score  bias   E-value  score  bias   exp reg clu  ov env dom rep inc description of target
#------------------- ---------- -------------------- ---------- --------- ------ ----- --------- ------ ----- --- --- --- --- --- --- --- --- ---------------------
seq1                 -          toy                  TOY001.1     1.2e-10   38.1   0.4   1.5e-10   37.8   0.4   1.0   1   0   0   1   1   1   1 first toy sequence
seq2                 -          toy                  TOY001.1     3.4e-04   18.0   0.1     4e-04   17.7   0.1   2.1   2   0   0   2   2   2   1 second toy sequence
""" + TAIL.format(prog="hmmsearch", mode="SEARCH", opt="tblout", qf="toy.hmm", tf="toy.fa")
w("hmmsearch.tbl", tbl)
dom = """#                                                                            --- full sequence --- -------------- this domain -------------   hmm coord   ali coord   env coord
# target name        accession   tlen query name           accession   qlen   E-value  score  bias   #  of  c-Evalue  i-Evalue  score  bias  from    to  from    to  from    to  acc description of target
#------------------- ---------- ----- -------------------- ---------- ----- --------- ------ ----- --- --- --------- --------- ------ ----- ----- ----- ----- ----- ----- ----- ---- ---------------------
seq1                 -             90 toy                  TOY001.1      80   1.2e-10   38.1   0.4   1   1   4.5e-14   1.5e-10   37.8   0.4     1    75     5    79     4    80 0.97 first toy sequence
seq2                 -             60 toy                  TOY001.1      80   3.4e-04   18.0   0.1   1   2      0.011      0.02    9.0   0.0     1    18     3    19     2    20 0.90 second toy sequence
seq2                 -             60 toy                  TOY001.1      80   3.4e-04   18.0   0.1   2   2   1.0e-07     4e-04   17.7   0.1    40    53    40    55    39    56 0.95 second toy sequence
""" + TAIL.format(prog="hmmsearch", mode="SEARCH", opt="domtblout", qf="toy.hmm", tf="toy.fa")
w("hmmsearch.domtbl", dom)
scan_dom = """#                                                                            --- full sequence --- -------------- this domain -------------   hmm coord   ali coord   env coord
# target name        accession   tlen query name           accession   qlen   E-value  score  bias   #  of  c-Evalue  i-Evalue  score  bias  from    to  from    to  from    to  acc description of target
#------------------- ---------- ----- -------------------- ---------- ----- --------- ------ ----- --- --- --------- --------- ------ ----- ----- ----- ----- ----- ----- ----- ---- ---------------------
toy                  TOY001.1      80 seqA                 -           100   2.0e-06   25.1   0.2   1   1   8.0e-10   2.5e-06   24.9   0.2     1    20    11    30    10    31 0.96 An invented toy domain
""" + TAIL.format(prog="hmmscan", mode="SCAN", opt="domtblout", qf="toy.fa", tf="toy.hmm")
w("hmmscan.domtbl", scan_dom)
