import os
out = "spec/fixtures/search_io/cross"
os.makedirs(out, exist_ok=True)
SEQ = "ACGTTGCAAC" * 6
MID = "|" * 60
HEAD_FA = """# fasta36 -q -m 10 q.fa t.fa
FASTA searches a protein or DNA sequence data bank
 version 36.3.8i May, 2023

Query: q.fa
  1>>>qx invented cross-format query - 100 nt
Library: t.fa
      500 residues in     1 sequences

The best scores are:                                      opt bits E(1)
tx invented cross-format target                    ( 500)  300 111.0 3e-27

>>>qx, 100 nt vs t.fa library
; pg_name: fasta36
; pg_ver: 36.3.8i
; pg_name_alg: FASTA
; pg_matrix: +5/-4
"""
def write(name, text):
    with open(os.path.join(out, name), "w") as f:
        f.write(text)

for tag, rev in (("fwd", False), ("rev", True)):
    h_from, h_to = (400, 341) if rev else (101, 160)
    write(f"{tag}.tsv", f"qx\ttx\t100.000\t60\t0\t0\t11\t70\t{h_from}\t{h_to}\t3e-27\t111\n")
    write(f"{tag}.xml", f"""<?xml version="1.0"?>
<!DOCTYPE BlastOutput PUBLIC "-//NCBI//NCBI BlastOutput/EN" "http://www.ncbi.nlm.nih.gov/dtd/NCBI_BlastOutput.dtd">
<BlastOutput>
  <BlastOutput_program>blastn</BlastOutput_program>
  <BlastOutput_version>BLASTN 2.16.0+</BlastOutput_version>
  <BlastOutput_db>t</BlastOutput_db>
  <BlastOutput_query-ID>Query_1</BlastOutput_query-ID>
  <BlastOutput_query-def>qx invented cross-format query</BlastOutput_query-def>
  <BlastOutput_query-len>100</BlastOutput_query-len>
<BlastOutput_iterations>
<Iteration>
  <Iteration_iter-num>1</Iteration_iter-num>
  <Iteration_query-ID>Query_1</Iteration_query-ID>
  <Iteration_query-def>qx invented cross-format query</Iteration_query-def>
  <Iteration_query-len>100</Iteration_query-len>
<Iteration_hits>
<Hit>
  <Hit_num>1</Hit_num>
  <Hit_id>tx</Hit_id>
  <Hit_def>invented cross-format target</Hit_def>
  <Hit_accession>tx</Hit_accession>
  <Hit_len>500</Hit_len>
  <Hit_hsps>
    <Hsp>
      <Hsp_num>1</Hsp_num>
      <Hsp_bit-score>111.0</Hsp_bit-score>
      <Hsp_score>60</Hsp_score>
      <Hsp_evalue>3e-27</Hsp_evalue>
      <Hsp_query-from>11</Hsp_query-from>
      <Hsp_query-to>70</Hsp_query-to>
      <Hsp_hit-from>{h_from}</Hsp_hit-from>
      <Hsp_hit-to>{h_to}</Hsp_hit-to>
      <Hsp_query-frame>1</Hsp_query-frame>
      <Hsp_hit-frame>{-1 if rev else 1}</Hsp_hit-frame>
      <Hsp_identity>60</Hsp_identity>
      <Hsp_positive>60</Hsp_positive>
      <Hsp_gaps>0</Hsp_gaps>
      <Hsp_align-len>60</Hsp_align-len>
      <Hsp_qseq>{SEQ}</Hsp_qseq>
      <Hsp_hseq>{SEQ}</Hsp_hseq>
      <Hsp_midline>{MID}</Hsp_midline>
    </Hsp>
  </Hit_hsps>
</Hit>
</Iteration_hits>
</Iteration>
</BlastOutput_iterations>
</BlastOutput>
""")
    write(f"{tag}.xml2", f"""<?xml version="1.0"?>
<BlastXML2 xmlns="http://www.ncbi.nlm.nih.gov" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">
<BlastOutput2>
  <report>
    <Report>
      <program>blastn</program>
      <version>BLASTN 2.16.0+</version>
      <search-target>
        <Target>
          <db>t</db>
        </Target>
      </search-target>
      <params>
        <Parameters>
          <expect>10</expect>
          <sc-match>1</sc-match>
          <sc-mismatch>-2</sc-mismatch>
          <gap-open>0</gap-open>
          <gap-extend>0</gap-extend>
          <filter>L;m;</filter>
        </Parameters>
      </params>
      <results>
        <Results>
          <search>
            <Search>
              <query-id>Query_1</query-id>
              <query-title>qx invented cross-format query</query-title>
              <query-len>100</query-len>
              <hits>
                <Hit>
                  <num>1</num>
                  <description>
                    <HitDescr>
                      <id>tx</id>
                      <accession>tx</accession>
                      <title>invented cross-format target</title>
                    </HitDescr>
                  </description>
                  <len>500</len>
                  <hsps>
                    <Hsp>
                      <num>1</num>
                      <bit-score>111.0</bit-score>
                      <score>60</score>
                      <evalue>3e-27</evalue>
                      <identity>60</identity>
                      <positive>60</positive>
                      <query-from>11</query-from>
                      <query-to>70</query-to>
                      <query-strand>Plus</query-strand>
                      <hit-from>{h_from}</hit-from>
                      <hit-to>{h_to}</hit-to>
                      <hit-strand>{"Minus" if rev else "Plus"}</hit-strand>
                      <align-len>60</align-len>
                      <gaps>0</gaps>
                      <qseq>{SEQ}</qseq>
                      <hseq>{SEQ}</hseq>
                      <midline>{MID}</midline>
                    </Hsp>
                  </hsps>
                </Hit>
              </hits>
              <stat>
                <Statistics>
                  <db-num>1</db-num>
                  <db-len>500</db-len>
                  <hsp-len>9</hsp-len>
                  <eff-space>44100</eff-space>
                  <kappa>0.41</kappa>
                  <lambda>1.33</lambda>
                  <entropy>0.62</entropy>
                </Statistics>
              </stat>
            </Search>
          </search>
        </Results>
      </results>
    </Report>
  </report>
</BlastOutput2>
</BlastXML2>
""")
    if rev:
        # PSL '-' means the query is reverse complemented; qStarts count on that strand.
        write(f"{tag}.psl", "60\t0\t0\t0\t0\t0\t0\t0\t-\tqx\t100\t10\t70\ttx\t500\t340\t400\t1\t60,\t30,\t340,\n")
    else:
        write(f"{tag}.psl", "60\t0\t0\t0\t0\t0\t0\t0\t+\tqx\t100\t10\t70\ttx\t500\t100\t160\t1\t60,\t10,\t100,\n")
    q_start, q_stop = (70, 11) if rev else (11, 70)
    write(f"{tag}.m10", HEAD_FA + f""">>tx invented cross-format target
; fa_frame: {"r" if rev else "f"}
; fa_initn: 300
; fa_init1: 300
; fa_opt: 300
; fa_z-score: 400.0
; fa_bits: 111.0
; fa_expect: 3e-27
; sw_score: 300
; sw_ident: 1.000
; sw_sim: 1.000
; sw_overlap: 60
>qx ..
; sq_len: 100
; sq_offset: 1
; sq_type: D
; al_start: {q_start}
; al_stop: {q_stop}
; al_display_start: 11
{SEQ}
>tx ..
; sq_len: 500
; sq_offset: 1
; sq_type: D
; al_start: {341 if rev else 101}
; al_stop: {400 if rev else 160}
; al_display_start: {341 if rev else 101}
{SEQ}
; al_cons:
{":" * 60}
>>><<<
 Function used was FASTA [36.3.8i May, 2023]
""")
    if rev:
        write(f"{tag}.vulgar", """Command line: [exonerate -m ungapped:local q.fa t.fa]

C4 Alignment:
------------
         Query: qx invented cross-format query
        Target: tx invented cross-format target
         Model: ungapped
     Raw score: 111
   Query range: 10 -> 70
  Target range: 400 -> 340

vulgar: qx 10 70 + tx 400 340 - 111 M 60 60
-- completed exonerate analysis
""")
    else:
        write(f"{tag}.vulgar", """Command line: [exonerate -m ungapped:local q.fa t.fa]

C4 Alignment:
------------
         Query: qx invented cross-format query
        Target: tx invented cross-format target
         Model: ungapped
     Raw score: 111
   Query range: 10 -> 70
  Target range: 100 -> 160

vulgar: qx 10 70 + tx 100 160 + 111 M 60 60
-- completed exonerate analysis
""")
