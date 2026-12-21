# hORFeome 7.1 / 8.1 / 9.1 Clone Search

**Search the CCSB human ORFeome collections by gene, ID or plate, and see per clone whether it is full-length, which part of the protein it encodes, and where it sits on the plate.**

[![License: PolyForm Noncommercial 1.0.0](https://img.shields.io/badge/license-PolyForm%20Noncommercial%201.0.0-orange.svg)](LICENSE)
[![Free for academic use](https://img.shields.io/badge/academic%20use-free-brightgreen.svg)](#license)
[![No install](https://img.shields.io/badge/install-none-brightgreen.svg)](#getting-started)
[![Data stays local](https://img.shields.io/badge/data-never%20uploaded-brightgreen.svg)](#privacy)

A single self-contained HTML page that searches the CCSB human ORFeome collections (releases 7.1, 8.1 and 9.1). It accepts gene symbols, aliases, Entrez IDs, Ensembl IDs, UniProt accessions, ORF IDs, clone IDs or plates. For each clone it tells you whether the gene is in each release, whether the clone is full-length, which part of the protein it expresses, and what the gene does. There is no server, no API and no network call after the page loads.

**[→ Open the live app](https://lao-labtools.org/orfeome-search/)**  ·  **[Download the file](orfeome_search.html)**  ·  **[Report a bug](https://github.com/laolabtools/horfeome-search/issues)**  ·  **[More Lao LabTools](https://lao-labtools.org)**

![Coverage calls, insert lengths and gene coverage by release](library_overview.png)

## Why this exists

The human ORFeome is a shared resource for building expression libraries, interactome screens and lentiviral ORF collections, but answering "do we have a usable clone of gene X?" has meant downloading three releases in three different formats with different conventions, then checking by hand whether a clone covers the whole protein. This page joins the three releases, re-checks every clone against today's reference proteins, and answers the question in one search.

## Privacy

Your files are read by JavaScript in your own browser. Nothing is uploaded, there is no server, no account and no tracking, and once the page has loaded it keeps working with the network disconnected. That makes it safe for unpublished data and for data you are not allowed to put in a cloud service.

Links on a result card (NCBI Gene, Ensembl, HGNC, UniProt) open those databases in a new tab only when you click them.

The hosted copy on [lao-labtools.org](https://lao-labtools.org) is covered by the site's [privacy policy](https://lao-labtools.org/privacy.html). A downloaded copy opened from your own disk makes no connection to the site at all.

## Getting started

There is nothing to install.

- **Online:** open **[lao-labtools.org/orfeome-search](https://lao-labtools.org/orfeome-search/)**.
- **Offline:** download [`orfeome_search.html`](orfeome_search.html) (open it on GitHub and press the download button) and double-click it. It opens in Chrome, Edge, Safari or Firefox and runs from your disk.

The file is 20 MB because it embeds all 21,837 unique CDS. The first load takes a second or two while the index inflates; after that, search is instant.

## How to use

Type into the search box. Accepted inputs:

- official gene symbol, alias or previous symbol;
- Entrez Gene ID (retired IDs are forward-mapped) or HGNC ID;
- Ensembl gene ID, with or without the version suffix;
- UniProt accession or ORF ID;
- clone ID (`81024@H06`, `GDEh101001@A01`; `81024-H06` is also accepted);
- plate name, which lists the whole plate.

Paste several identifiers separated by commas or newlines to get a **presence table** with one column per release.

### What a result tells you

1. **Is the gene in the library.** This is answered separately for 7.1, 8.1 and 9.1, with clone counts. A valid gene that is in none of them gets an explicit "Not in this release" answer rather than an empty page. If the locus is non-coding or a pseudogene, the card says so.
2. **Full-length or not**, per clone, always judged against the gene's **full-length UniProt canonical protein**: full-length ORF; partial (N-terminal, C-terminal or internal part only, or spanning N- to C-terminus with an internal region missing); divergent from the reference; or no reference protein. When the insert exactly encodes a shorter annotated isoform, the card says so ("matches UniProt isoform Q495Y8-2 in full (258 aa)").
3. **Which part is expressed.** The residue range on the full-length protein ("aa 1–110 of 3,056", or split ranges such as "aa 1–107 + 224–451 of 451" where a clone skips an internal region) is drawn as a coverage bar with UniProt domains overlaid (fully encoded, partly encoded or absent), and the domain names are listed.
4. **Gene function:** the UniProtKB function annotation, with protein name, locus, and links to NCBI Gene, Ensembl, HGNC and UniProt.
5. **The sequence:** insert DNA and encoded protein, viewable inline and downloadable as FASTA.
6. **Where the clone physically is:** plate and well, selection marker (9.1), and the Gateway destination-vector positions (DB / AD / AD-2µ / AD-2µ-C) where 9.1 provides them.

## Contents of the index

| release | clones | genes | source |
|---|---|---|---|
| hORFeome 7.1 | 19,239 | 15,636 | `human_orfeome71` (2010-04-09) |
| hORFeome 8.1 | 12,680 | 11,415 | `horf81_cloneInfo20120427.fa` (2012-04-27) |
| hORFeome 9.1 | 18,419 | 17,943 | `hORFeome9.1_annotation.tsv.gz` + `hORFeome9.1_plate_map.tsv` |

7.1 and 8.1 were downloaded from `horfdb.dfci.harvard.edu` (`hv7/docs/human_orfeome71.tar.gz` and `docs/human_orfeome81.tar.gz`). 9.1 combines the supplied annotation table with the plate map from the same site. **18,354 genes are represented across the three releases.**

### ORF_ID is the only cross-release key

Clone IDs do not overlap between releases: 7.1 plates are numbered 1xxxx/7xxxx, 8.1 plates 81xxx, and 9.1 plates `GDEh*`. `ORF_ID` is stable across all three. Every one of the 15,419 ORF IDs shared between 9.1 and 7.1/8.1 has a byte-identical CDS, as do all 12,631 shared between 7.1 and 8.1.

Gene coverage by release combination:

| releases | genes |
|---|---|
| all three | 11,110 |
| 7.1 + 9.1 | 4,123 |
| **new in 9.1** | **2,677** |
| 7.1 + 8.1 only | 264 |
| 7.1 only | 139 |
| 8.1 + 9.1 | 33 |
| 8.1 only | 8 |
| protein-coding genes in none of them | 2,962 |

If you are screening a 7.1-based pool, 403 of its genes are absent from 9.1.

### Sequence conventions differ between releases (this matters)

7.1 and 8.1 inserts are ATG-start, in-frame, and **include the terminal stop codon** (100% of records). The 9.1 `cds` field **excludes it** (0% of records end in a stop). The encoded peptide is therefore `len/3 − 1` residues for 7.1/8.1 but `len/3` for 9.1, and mixing the conventions shifts every peptide length by one residue.

The app stores one stop-free CDS per ORF and re-appends each clone's own stop codon. The FASTA you download is therefore byte-identical to what the release distributes, and is labelled `incl_stop` or `no_stop`.

## How the full-length call is made

Each clone's insert is translated in frame 1 and compared with the gene's **UniProtKB/Swiss-Prot canonical protein** (20,429 reviewed human entries, downloaded 2026-12-21), so "full-length" and "aa X–Y of N" always refer to the gene's full-length protein. 48,080 clone wells have such a reference; the rest keep their earlier reference (RefSeq MANE Select v1.5) or have none.

Comparisons resolve by exact peptide containment where possible, and otherwise by local Smith–Waterman alignment (BLOSUM62, gap open −11, extend −1). Identity counts substitutions only; a deletion of ≥5 residues in the alignment splits the encoded region into segments.

A clone is **full-length** when its encoded region starts at residue 1–2 and ends within 2 residues of the C-terminus with no internal gap of ≥5 residues (or covers ≥98% of the protein). A clone that reaches both ends but skips an internal stretch is reported as an *internal deletion*. Otherwise it is an N-terminal, C-terminal or internal fragment. Clones aligning at <70% identity, or over <70% of their own length, are reported as *divergent from the current reference* rather than forced into a fragment class.

| call | 7.1 | 8.1 | 9.1 | total |
|---|---|---|---|---|
| full-length | 12,705 | 8,398 | 13,487 | 34,590 |
| C-terminal fragment | 2,266 | 1,485 | 1,666 | 5,417 |
| N-terminal fragment | 1,879 | 1,200 | 1,346 | 4,425 |
| internal deletion | 797 | 484 | 631 | 1,912 |
| internal fragment | 407 | 270 | 261 | 938 |
| divergent from current reference | 455 | 300 | 290 | 1,045 |
| no reference protein | 730 | 543 | 738 | 2,011 |

34,590 of 50,338 clone wells (69%) encode the complete canonical protein.

**Change on 2026-12-21.** Earlier versions measured each clone against the UniProt isoform named in the 9.1 annotation, so a clone encoding a shorter isoform was called full-length against that isoform. For example, SPDYE2 ORF 52788 (isoform Q495Y8-2, 258 aa) was shown as "aa 1–258 of 258". Every clone is now measured against the canonical protein instead. ORF 52788 now reads "aa 145–402 of 402", and only the two new 9.1 SPDYE2 clones are full-length. The isoform match is kept as a note on the card and in the `isoform_match` column (5,914 clone wells). The old start-and-end rule also missed clones that skip an internal stretch (for example, a TUBA1B clone lacking aa 108–223); these are now called *internal deletion*.

**Caveats on reading these calls.**

- **Divergent clones.** The clones were built between 2010 and 2016 against the reference proteome of the day, so a *divergent* call (1,045 clones, 2.1%) usually means the reference has been revised since, not that the clone is bad. Identity and span are shown so you can judge.
- **No reference protein.** 2,011 clones have no current reference protein, mostly because the locus has since been reclassified as non-coding. They are still real physical wells and remain searchable.
- **Canonical is not always longest.** UniProt's canonical isoform is usually, but not always, the longest one.

## Limitations

- Insert length is the clone's own insert; it carries no information about expression level.
- Sequence-verification status exists only for 8.1 (12,399 perfect match, 281 with one non-synonymous mutation). 7.1 and 9.1 carry no equivalent field. 9.1 instead classifies ORFs as pcORF / npcORF / umORF / mutORF, which is shown on the clone card.
- 634 clone wells have no current Entrez gene assignment. They are searchable by clone ID, ORF ID and plate, but will not surface from a gene query.
- 137 clone wells translate to a peptide with an in-frame stop before the end of the insert (mostly 9.1 umORF/npcORF entries). These are flagged on the card.
- Always confirm a clone by sequencing before you build on it.

## Repository layout

| path | what it is |
|---|---|
| `orfeome_search.html` | **the search engine**: self-contained, 20 MB, works offline |
| `index.html` | landing page for GitHub Pages |
| `orfeome_clone_index.csv.gz` | one row per clone well (50,338 × 44); read with `pd.read_csv(..., compression='gzip')` |
| `orfeome_gene_presence.csv.gz` | one row per gene (21,316) with per-release presence |
| `coverage_summary.csv` | the call-distribution table |
| `parse_qc.md` | parse audit for all three releases |
| `library_overview.png` | coverage calls, insert lengths and gene coverage by release |
| `DATA-NOTICES.md` | attribution and licence terms of the data sources, including UniProt's copyright statement |
| `src/app_shell.html`, `src/app.js` | the page's own source, with the index payload factored out |

## Building from source

`src/` is the front end exactly as published. To rebuild `orfeome_search.html` byte-for-byte:

1. Substitute the base64 index payload back into `__PAYLOAD__` in `src/app_shell.html`.
2. Append `src/app.js` in a `<script>` block.

The CSV tables are the same index in analysis-friendly form, so you can query the collection in Python or R without the web page.

## Reporting bugs and requesting features

Please use **[GitHub Issues](https://github.com/laolabtools/horfeome-search/issues)** for bugs, wrong results and feature requests. A useful report includes:

- what you did, what you expected and what happened instead;
- your browser and operating system;
- a screenshot, and if you can, the identifiers you searched so the problem can be reproduced (remove anything confidential first).

## Acknowledgements and references

**The clone collections.** All clone, plate and sequence information comes from the Center for Cancer Systems Biology (CCSB) at Dana-Farber Cancer Institute and the ORFeome collaborations, distributed through the [hORFeome database](https://horfdb.dfci.harvard.edu). This tool only re-indexes and re-annotates their data.

- Lamesch P *et al.* hORFeome v3.1: a resource of human open reading frames representing over 10,000 human genes. *Genomics* 89, 307–315 (2007). [doi:10.1016/j.ygeno.2006.11.012](https://doi.org/10.1016/j.ygeno.2006.11.012). The hORFeome lineage that 7.1 extends.
- Yang X *et al.* A public genome-scale lentiviral expression library of human ORFs. *Nat Methods* 8, 659–661 (2011). [doi:10.1038/nmeth.1638](https://doi.org/10.1038/nmeth.1638). hORFeome 8.1.
- Luck K *et al.* A reference map of the human binary protein interactome. *Nature* 580, 402–408 (2020). [doi:10.1038/s41586-020-2188-x](https://doi.org/10.1038/s41586-020-2188-x). hORFeome 9.1.

**Annotation sources.**
- NCBI Gene (`Homo_sapiens.gene_info`, `gene_history`): Brown GR *et al.* Gene: a gene-centered information resource at NCBI. *Nucleic Acids Res* 43, D36–D42 (2015). [doi:10.1093/nar/gku1055](https://doi.org/10.1093/nar/gku1055). Symbols, aliases, descriptions, gene type, locus, cross-references and forward-mapping of retired IDs.
- UniProtKB/Swiss-Prot human reviewed entries: The UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2025. *Nucleic Acids Res* 53, D609–D617 (2025). [doi:10.1093/nar/gkae1010](https://doi.org/10.1093/nar/gkae1010). Canonical full-length reference proteins and domain features (download of 2026-12-21), protein names and function text, under [CC BY 4.0](https://www.uniprot.org/help/license). The isoform each ORF encodes comes from the hORFeome 9.1 annotation.
- RefSeq MANE Select v1.5: Morales J *et al.* A joint NCBI and EMBL-EBI transcript set for clinical genomics and research. *Nature* 604, 310–315 (2022). [doi:10.1038/s41586-022-04558-8](https://doi.org/10.1038/s41586-022-04558-8). The fallback reference protein.
- HGNC: Seal RL *et al.* Genenames.org: the HGNC resources in 2023. *Nucleic Acids Res* 51, D1003–D1009 (2023). Gene symbols and HGNC IDs.

**Methods.**
- Smith TF, Waterman MS. Identification of common molecular subsequences. *J Mol Biol* 147, 195–197 (1981). [doi:10.1016/0022-2836(81)90087-5](https://doi.org/10.1016/0022-2836(81)90087-5). Local alignment.
- Henikoff S, Henikoff JG. Amino acid substitution matrices from protein blocks. *Proc Natl Acad Sci USA* 89, 10915–10919 (1992). [doi:10.1073/pnas.89.22.10915](https://doi.org/10.1073/pnas.89.22.10915). BLOSUM62.

**Software.** No third-party code is bundled.

## License

**Free for academic and other non-commercial use** under the [PolyForm Noncommercial License 1.0.0](LICENSE).

In plain terms (the licence text is what counts): you may use, copy, modify and share this software for research, teaching, study and any other non-commercial purpose, including at universities, hospitals, non-profit research institutes and government laboratories. **Commercial use**, such as use by or for a company, in industry R&D, contract research or a paid service, is not covered and needs a separate licence; to ask about one, open an issue in this repository.

**Data.** The embedded index and the CSV tables are derived from the hORFeome releases (CCSB/DFCI), NCBI Gene, HGNC, RefSeq MANE and UniProtKB, and remain under their providers' terms. UniProt-derived content is © UniProt Consortium under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Full attributions and UniProt's required copyright statement are in [DATA-NOTICES.md](DATA-NOTICES.md), and a short attribution is shown at the foot of the search page. The PolyForm licence covers the software and the curation done here (the joined index, the full-length calls and the QC), not the underlying public data. To obtain clones, contact the distributors listed on the [hORFeome site](https://horfdb.dfci.harvard.edu)

## Disclaimer

This is an independent research tool. It is provided as is, without warranty of any kind. Cross-check key numbers against established software before you publish them. It is for research use only. It is not a medical device and must not be used for diagnostic or clinical decisions.

---

Part of **[Lao LabTools](https://lao-labtools.org)**: free, install-free browser tools for the bench, by Linjiang Lao.
