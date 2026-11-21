# Sequence utility calculations

`Bio::SeqUtils` provides dependency-free helpers for sequence calculations.
Sequence calculations treat residue codes case-insensitively. CRC32 and CRC64
hash input bytes exactly; SEGUID and GCG normalize case. Nucleotide ambiguity
codes are expanded uniformly by `gc_fraction`; invalid symbols raise
`ArgumentError`. Empty GC fraction, melting temperature, and local complexity
are `0.0`.

| Method | Result and convention |
| --- | --- |
| `gc_fraction(sequence)` | Expected GC share in `[0, 1]`; each IUPAC code contributes the fraction of its expansions that are G or C. |
| `six_frame_translation(sequence, table = 1)` | Forward frames 1–3, then reverse-complement frames 1–3. Incomplete terminal codons follow `Bio::Sequence::NA#translate` and are ignored. |
| `molecular_weight(sequence, molecule = :dna, double_stranded = false, monoisotopic = false)` | Average or monoisotopic mass in daltons for DNA, RNA, or protein. DNA double-strand mode sums both complementary strands. Double-stranded RNA and ambiguous residues raise. |
| `melting_temperature(sequence, method = :wallace, sodium_molar = 0.05, strand_molar = 2.5e-7)` | Wallace estimate (`2 × AT + 4 × GC`), SantaLucia nearest-neighbor enthalpy/entropy, or Wallace plus the SantaLucia monovalent salt correction. Returns °C. Salt must be between `1e-6` and `1.0` M; nearest-neighbor rejects ambiguity. |
| `amino_acid_composition(sequence)` | Counts of the 20 standard amino acids; ambiguous codes raise. |
| `gravy(sequence)` | Kyte-Doolittle grand average of hydropathicity; empty sequence is `0.0`. |
| `aromaticity(sequence)` | `(F + W + Y) / length`; empty sequence is `0.0`. |
| `aliphatic_index(sequence)` | ProtParam index `A% + 2.9 × V% + 3.9 × (I% + L%)`. |
| `extinction_coefficient(sequence)` | Tuple `{reduced Cys, cystine-assumed}` of molar coefficients at 280 nm (`M⁻¹ cm⁻¹`), using W=5500, Y=1490, cystine=125. |
| `charge_at_ph(sequence, pH)` / `isoelectric_point(sequence)` | Henderson–Hasselbalch charge and its pH 0–14 zero, using ProtParam pKa values. pI uses bisection; empty-sequence charge and pI are zero. |
| `codon_adaptation_index(sequence, reference, table = 1)` | Geometric mean of relative synonymous codon frequencies from the coding-sequence reference set. Stop and partial terminal codons are ignored; a missing target codon gives 0. |
| `crc32(sequence)` | Lowercase, eight-digit CRC-32/ISO-HDLC hex digest of exact input bytes (case-sensitive). |
| `crc64(sequence)` | Lowercase, sixteen-digit CRC-64/ISO reflected polynomial `0xD800000000000000`, init/xorout zero (case-sensitive). |
| `gcg_checksum(sequence)` | Position-weighted uppercase ASCII sum modulo 10,000; positions restart after each 57 input characters. |
| `seguid(sequence)` | Base64 SHA-1 of uppercase residues, padding removed. |
| `local_complexity(sequence, window = 100)` | Observed distinct substrings divided by the maximum possible distinct substrings at each length in the selected prefix. Negative window raises. |

The protein metrics are composition-derived estimates; they do not model
post-translational modifications. Salt-adjusted Tm uses a monovalent salt
model and does not include divalent-ion correction. Instability index and
estimated half-life are not implemented. `local_complexity` uses the distinct
substring count divided by `sum_k min(L-k+1, alphabet_size^k)` over the
selected prefix; it is a dimensionless value in `[0, 1]`.

## Formula and data conventions

The SantaLucia method sums unified DNA nearest-neighbor ΔH° (kcal/mol) and
ΔS° (cal mol⁻¹ K⁻¹) values, adds initiation and terminal A/T terms, applies
`0.368 × (N−1) × ln([Na+])` to entropy, then computes
`Tm = 1000 ΔH / (ΔS + R ln(Ct/4)) − 273.15` with
`R = 1.987 cal mol⁻¹ K⁻¹`. Concentrations are mol/L. The :santalucia_salt
option applies `16.6 log10([Na+])` °C to the Wallace estimate. These methods
are monovalent-only; use them within the enforced sodium range.

Protein average masses use `Bio::AminoAcid` data. Monoisotopic protein masses
sum standard residue masses and remove one water (18.010565 Da) per peptide
bond. Nucleotide monoisotopic masses use residue mass tables plus one terminal
water per linear strand. Average and monoisotopic double-stranded DNA sum two
complementary linear strands independently. These conventions do not model
chemical modifications.

Protein charge uses Henderson–Hasselbalch fractions and pKa values: N terminus
9.69, C terminus 2.34, D 3.86, E 4.25, C 8.33, Y 10.07, H 6.00, K 10.50,
R 12.00. pI is solved by bisection over pH 0–14 with default tolerance
`1e-6`. Aliphatic index, GRAVY, extinction coefficients, and aromaticity
follow [ExPASy ProtParam definitions](https://web.expasy.org/protparam/protparam-doc.html).
CAI uses geometric mean of Sharp–Li relative adaptiveness weights
`w = count(codon) / max_count(synonymous codons)`; absent reference codons
yield zero.

References: SantaLucia, *PNAS* 95 (1998),
[doi:10.1073/pnas.95.4.1460](https://doi.org/10.1073/pnas.95.4.1460);
Sharp & Li, *Nucleic Acids Research* 15 (1987),
[doi:10.1093/nar/15.3.1281](https://doi.org/10.1093/nar/15.3.1281);
ExPASy ProtParam documentation linked above.

The nearest-neighbor ΔH°/ΔS° entries used (including reverse-complement
equivalents) are:

| Pair | ΔH° (kcal/mol) | ΔS° (cal mol⁻¹ K⁻¹) |
| --- | ---: | ---: |
| AA/TT | -7.9 | -22.2 |
| AT | -7.2 | -20.4 |
| TA | -7.2 | -21.3 |
| CA/TG | -8.5 | -22.7 |
| GT/AC | -8.4 | -22.4 |
| CT/AG | -7.8 | -21.0 |
| GA/TC | -8.2 | -22.2 |
| CG | -10.6 | -27.2 |
| GC | -9.8 | -24.4 |
| GG/CC | -8.0 | -19.9 |

Monoisotopic polymer residue masses in daltons are drawn from the internal
lookup: DNA A 313.0576, C 289.0464, G 329.0525, T 304.0460; RNA A 329.0525,
C 305.0413, G 345.0474, U 306.0253. Protein residue masses are in
`Bio::SeqUtils::MONO_AA`; their source values use standard monoisotopic
elemental masses. Average residue weights remain in the public
`Bio::AminoAcid` and `Bio::NucleicAcid` tables.

The monoisotopic free amino acid masses in daltons are: A 89.04768, R
174.11168, N 132.05349, D 133.03751, C 121.01975, E 147.05316, Q
146.06914, G 75.03203, H 155.06948, I/L 131.09463, K 146.10553, M
149.05105, F 165.07898, P 115.06333, S 105.04259, T 119.05824, W
204.08988, Y 181.07390, V 117.07898.

GRAVY uses the Kyte–Doolittle scale (hydropathy units): A 1.8, R -4.5,
N -3.5, D -3.5, C 2.5, Q -3.5, E -3.5, G -0.4, H -3.2, I 4.5, L 3.8,
K -3.9, M 1.9, F 2.8, P -1.6, S -0.8, T -0.7, W -0.9, Y -1.3, V 4.2.

## Reference vectors

Checksum specs include CRC-32 `123456789` = `cbf43926`, CRC-32
`acgtACGTacgt` = `64a5c8f3`, CRC-64 `ACGTACGTACGT` =
`c4fbb762c4a87ebd`, GCG `ACGTACGTACGT` = 5688, and the SEGUID empty-sequence
vector. The CRC/GCG outputs match the published Biopython 1.88
`Bio.SeqUtils.CheckSum` examples; no implementation, test source, or fixture
was imported.
