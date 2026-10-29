# hORFeome clone-info parse QC

Source archives downloaded 2026-10-19 from the CCSB hORFeome distribution site (horfdb.dfci.harvard.edu):

| release | archive | FASTA (file date) | records |
|---|---|---|---|
| 7.1 | `hv7/docs/human_orfeome71.tar.gz` | `human_orfeome71` (2010-04-09) | 19,239 |
| 8.1 | `docs/human_orfeome81.tar.gz` | `horf81_cloneInfo20120427.fa` (2012-04-27) | 12,692 |

## Header grammar
- **7.1** `>PLATE@WELL|ORF_ID: n|BC_NUM: acc,acc|GENE_ID: entrez` — all 19,239 records conform.
- **8.1** `>PLATE@WELL|ORF_ID: n|ORF_SIZE:nt|TEMPLATE_ACCESSION: acc, acc|GENE_ID: entrez|STATUS` — all 12,692 records conform; `ORF_SIZE` equals the measured insert length in every record.

No malformed or unparseable headers in either file.

## Insert-sequence conventions (verified, not assumed)
In both releases 100% of inserts begin with ATG, 100% have a length divisible by 3, 100% end in a stop codon (TAA/TAG/TGA), and none contain ambiguity characters. The distributed clone-info sequences therefore **include** the terminal stop codon, so the encoded peptide is `insert_len/3 - 1` residues. (The commercial stop-codon-free fusion-ready plates are a different product from these files.)

Insert length (nt): 7.1 median 1,053, range 75–10,506; 8.1 median 978, range 75–7,701.

## Sequence-verification status
7.1 carries no per-clone status field. 8.1: 12,411 `PERFECT_MATCH`, 281 `ONE_NON_SYNONOMOUS_MUT`.

## Duplicate handling
8.1 lists 11 physical wells more than once (12 extra records). In every case the insert is byte-identical and only `GENE_ID` differs — these are ORFs that map ambiguously to more than one Entrez gene (81012@B03 → 3047/3048 HBG1/HBG2; 81024@H06 → 94115/93659/1082, CGB family). They are collapsed to one clone row carrying a one-to-many clone→gene link, so a query on any mapped gene still finds the well. Final clone rows: **7.1 19,239, 8.1 12,680** (31,919 total).

## Gene-ID completeness
119 records carry `GENE_ID: NA` and 109 carry an empty `GENE_ID`; 219 clone wells end up with no Entrez link. These remain searchable by clone ID, ORF ID, plate/well and template accession. Distinct Entrez IDs across both releases, as annotated at release time: **15,746**.

## Relationship between the two releases
Clone IDs do **not** overlap — 7.1 plates are numbered 1xxxx/7xxxx and 8.1 plates 81xxx — so the releases share no well identifiers. **`ORF_ID` is the cross-release key**: 12,631 ORF IDs occur in both, 6,608 are 7.1-only, 49 are 8.1-only. All 12,631 shared-ORF_ID clone pairs have byte-identical inserts (12,631/12,631), so 8.1 is a re-arrayed, sequence-verified subset of 7.1 plus 49 new ORFs. A gene present in 7.1 but absent from 8.1 is therefore the common case, not an anomaly.


---

# hORFeome 9.1 parse QC (added later)

Source: `hORFeome9.1_annotation.tsv.gz` (user-supplied, 18,892 rows) joined to
`hORFeome9.1_plate_map.tsv` (downloaded from `horfdb.dfci.harvard.edu/docs/`, 18,419 rows).

## Structure
The 9.1 release is distributed as two tables rather than one FASTA. The annotation table is keyed
on `orf_id` and carries `ensembl_gene_id`, `uniprot_AC_iso`, `symbol`, `entrez_gene_id`, `orf_class`
and `cds`; the plate map is keyed on `orf_id` and carries `entry_plate`/`entry_well` plus the
Gateway destination-vector positions (`db`, `ad`, `ad_2u`, `ad_2u_c`). Clone IDs are therefore
constructed as `entry_plate@entry_well`, e.g. `GDEh101001@A01`.

- 18,382 distinct ORFs in the annotation; 18,383 in the plate map; **18,419 physical entry wells**
  across 215 entry plates (35 ORFs are arrayed in more than one well).
- One ORF (55451, well `GDEhG09_07@A10`) is in the plate map with no annotation row; its CDS is
  recovered from the same ORF ID in 7.1, where the clone `51033@H01` carries it.
- `orf_class`: 17,505 pcORF, 580 npcORF, 300 umORF, 33 mutORF (clone-well counts).
- Selection marker: 17,284 wells Spectinomycin, 1,135 Kanamycin.
- Destination-vector positions present for 16,110 (DB), 18,220 (AD), 18,020 (AD-2µ) and
  17,354 (AD-2µ-C) wells.

## Sequence convention differs from 7.1 / 8.1
**The 9.1 `cds` field does NOT include the stop codon** — 0% of 9.1 records end in TAA/TAG/TGA,
against 100% of 7.1 and 8.1 records. The encoded peptide is therefore `len/3` residues for 9.1 but
`len/3 − 1` for 7.1/8.1. Mixing the two conventions silently shifts every peptide length by one
residue. 18,374 of 18,382 ORFs are ATG-start with a length divisible by three; the 8 exceptions are
four pcORFs that begin mid-codon (`PRPS1L1`, `FGF2`, `C16orf82`, `NFE4` — FGF2 has genuine
CUG-initiated isoforms) and four umORFs whose length is not a multiple of three.

137 clone wells (23 in 7.1, 114 in 9.1) translate to a peptide with an in-frame stop before the end
of the insert; these are concentrated in the umORF and npcORF classes and are flagged in the app.

## ORF_ID is stable across all three releases
All **15,419** ORF IDs shared between 9.1 and 7.1/8.1 have byte-identical CDS once the 7.1/8.1
terminal stop codon is removed (15,419/15,419). ORF_ID is therefore a reliable collection-wide key,
and the per-release clone IDs are not. 9.1 contributes 2,963 ORF IDs not present in 7.1 or 8.1.

## Gene-ID reconciliation
17,938 of the 9.1 Entrez IDs are current, 11 were forward-mapped from retired IDs, and 2 are
withdrawn without replacement. 369 entry wells have no Entrez assignment (mostly umORFs) and remain
searchable by clone ID, ORF ID, plate and ORF ID only.

## Effect on the 7.1 / 8.1 calls
The 9.1 annotation names the specific UniProt **isoform** each ORF encodes. Adopting that isoform as
the reference protein — valid for 7.1/8.1 clones too, since the shared-ORF CDS is identical —
reclassified **2,705 of 31,919** 7.1/8.1 clone wells (8.5%), almost entirely from a fragment
call to full-length (1,195 N-terminal and 885 C-terminal fragments became full-length). Those clones
were never truncated; they encode a shorter annotated isoform and were previously being measured
against the longer canonical sequence.
