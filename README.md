# hORFeome 7.1 / 8.1 / 9.1 clone search engine

**[→ Open the search engine](https://linjianglao.github.io/horfeome-search/)**

A single self-contained HTML page that searches the CCSB human ORFeome collections (releases 7.1,
8.1 and 9.1) by gene symbol, alias, Entrez ID, Ensembl ID, UniProt accession, ORF ID, clone ID or
plate, and tells you — per clone — whether the gene is in each release, whether the clone is
full-length, which part of the protein it expresses, and what the gene does.

Everything runs in the browser. There is no server, no API and no network call after the page
loads; you can download `orfeome_search.html` and open it from disk.

## Repository layout

| path | what it is |
|---|---|
| `index.html` | landing page (what GitHub Pages serves) |
| `orfeome_search.html` | the search engine — self-contained, 20 MB, works offline |
| `orfeome_clone_index.csv.gz` | one row per clone well (50,338 × 42) — `pd.read_csv(..., compression='gzip')` |
| `orfeome_gene_presence.csv.gz` | one row per gene (21,316) with per-release presence |
| `coverage_summary.csv` | the call-distribution table |
| `parse_qc.md` | parse audit for all three releases |
| `library_overview.png` | coverage calls, insert lengths, gene coverage by release |
| `src/app_shell.html`, `src/app.js` | the page's own source, with the index payload factored out |

`src/` is the front-end exactly as published: substituting the base64 payload back into
`__PAYLOAD__` in `app_shell.html` and appending `app.js` in a `<script>` block reproduces
`orfeome_search.html` byte-for-byte.

---

## What you can search on
Official gene symbol · alias / previous symbol · Entrez Gene ID (retired IDs are forward-mapped) ·
Ensembl gene ID (with or without the version suffix) · HGNC ID · UniProt accession · ORF ID ·
clone ID (`81024@H06`, `GDEh101001@A01`, also accepts `81024-H06`) · plate name (lists the whole
plate). Pasting several identifiers separated by commas or newlines returns a presence table with
one column per release.

## What a result tells you
1. **Is the gene in the library** — answered separately for 7.1, 8.1 and 9.1, with clone counts. A
   valid gene in none of them gets an explicit "Not in this release" answer rather than an empty
   page; if the locus is non-coding or a pseudogene the card says so.
2. **Full-length or not** — per clone: full-length ORF, partial (N-terminal / C-terminal / internal
   part only), divergent from the reference, or no reference protein.
3. **Which part is expressed** — the aligned residue range on the reference protein
   ("aa 1–110 of 3,056"), drawn as a coverage bar with UniProt domains overlaid (fully encoded /
   partly encoded / absent), plus the domain names in text. Each clone names the exact accession its
   region is measured against.
4. **Gene function** — the UniProtKB function annotation, with protein name, locus, and links to
   NCBI Gene, Ensembl, HGNC and UniProt.
5. **The sequence** — insert DNA and encoded protein, viewable inline and downloadable as FASTA.
6. **Where the clone physically is** — plate and well, selection marker (9.1), and the Gateway
   destination-vector positions (DB / AD / AD-2µ / AD-2µ-C) where 9.1 provides them.

## Contents of the index

| release | clones | genes | source |
|---|---|---|---|
| hORFeome 7.1 | 19,239 | 15,636 | `human_orfeome71` (2010-04-09) |
| hORFeome 8.1 | 12,680 | 11,415 | `horf81_cloneInfo20120427.fa` (2012-04-27) |
| hORFeome 9.1 | 18,419 | 17,943 | `hORFeome9.1_annotation.tsv.gz` + `hORFeome9.1_plate_map.tsv` |

7.1 and 8.1 were downloaded from `horfdb.dfci.harvard.edu` (`hv7/docs/human_orfeome71.tar.gz`,
`docs/human_orfeome81.tar.gz`); 9.1 combines the supplied annotation table with the plate map from
the same site. **18,354 genes are represented across the three releases.**

## ORF_ID is the only cross-release key
Clone IDs do not overlap between releases — 7.1 plates are numbered 1xxxx/7xxxx, 8.1 plates 81xxx,
9.1 plates `GDEh*`. `ORF_ID` is stable across all three: every one of the 15,419 ORF IDs shared
between 9.1 and 7.1/8.1 has a byte-identical CDS, as do all 12,631 shared between 7.1 and 8.1.

Gene coverage by release combination: 11,110 genes in all three, 4,123 in 7.1 + 9.1,
**2,677 new in 9.1**, 264 in 7.1 + 8.1 only, 139 in 7.1 only, 33 in 8.1 + 9.1,
8 in 8.1 only, and 2,962 protein-coding genes in none of them. If you are screening a
7.1-based pool, 403 of its genes are absent from 9.1.

## Sequence conventions differ between releases — this matters
7.1 and 8.1 inserts are ATG-start, in-frame, and **include the terminal stop codon** (100% of
records). The 9.1 `cds` field **excludes it** (0% of records end in a stop). The encoded peptide is
therefore `len/3 − 1` residues for 7.1/8.1 but `len/3` for 9.1; mixing the conventions shifts every
peptide length by one residue. The app stores one stop-free CDS per ORF and re-appends each clone's
own stop codon, so the FASTA you download is byte-identical to what the release distributes and is
labelled `incl_stop` or `no_stop`.

## How the full-length call is made
Each clone's insert is translated in frame 1 and compared to a reference protein chosen in three
tiers: the specific UniProt **isoform** named in the 9.1 annotation where available
(39,037 clone wells, including 6,691 on a non-canonical isoform); otherwise the gene's canonical
reviewed UniProt entry; otherwise RefSeq MANE Select v1.5. Comparisons resolve by exact peptide
containment where possible, and otherwise by local Smith-Waterman alignment (BLOSUM62, gap open
−11, extend −1).

A clone is **full-length** when the aligned span starts at residue 1–2, ends within 2 residues of
the C-terminus, and covers ≥98% of the protein. Otherwise it is an N-terminal, C-terminal or
internal fragment. Clones aligning at <70% identity, or over <70% of their own length, are reported
as *divergent from the current reference* rather than forced into a fragment class.

| call | 7.1 | 8.1 | 9.1 | total |
|---|---|---|---|---|
| full-length | 14,787 | 9,828 | 15,537 | 40,152 |
| C-terminal fragment | 1,822 | 1,154 | 1,180 | 4,156 |
| N-terminal fragment | 1,169 | 694 | 572 | 2,435 |
| no reference protein | 737 | 548 | 739 | 2,024 |
| divergent from current reference | 406 | 259 | 227 | 892 |
| internal fragment | 311 | 193 | 159 | 663 |
| no alignment to reference | 7 | 4 | 5 | 16 |

40,152 of 50,338 clone wells (80%) encode the complete reference protein.

**Two caveats on reading these calls.** First, the clones were built between 2010 and 2016 against
the reference proteome of the day, so a *divergent* call (892 clones, 1.8%) usually means
the reference has been revised since, not that the clone is bad — identity and span are shown so you
can judge. Second, 2,024 clones have no current reference protein because the locus has
since been reclassified as non-coding; they are still real physical wells and remain searchable.

UniProt domain coordinates are defined on canonical sequences, so the domain overlay is **suppressed**
for clones measured against a non-canonical isoform; those cards say so rather than drawing domains
at coordinates that do not apply.

## Annotation sources
- NCBI `Homo_sapiens.gene_info` + `gene_history` — symbols, aliases, descriptions, gene type, locus,
  Ensembl/HGNC cross-references, forward-mapping of retired Entrez IDs.
- UniProtKB/Swiss-Prot human reviewed **including isoforms** — reference protein sequences, protein
  names, function text, domain features.
- RefSeq MANE Select v1.5 — fallback reference protein.

## Caveats
- Insert length is the clone's own insert; it carries no information about expression level.
- Sequence-verification status exists only for 8.1 (12,399 perfect match, 281 with one
  non-synonymous mutation). 7.1 and 9.1 carry no equivalent field; 9.1 instead classifies ORFs as
  pcORF / npcORF / umORF / mutORF, which is shown on the clone card.
- 634 clone wells have no current Entrez gene assignment; they are searchable by clone ID,
  ORF ID and plate, but will not surface from a gene query.
- 137 clone wells translate to a peptide with an in-frame stop before the end of the insert
  (mostly 9.1 umORF/npcORF entries); these are flagged on the card.
- The HTML file is 20 MB because it embeds all 21,837 unique CDS. First load takes a second
  or two while the index inflates; search is instant afterwards.
