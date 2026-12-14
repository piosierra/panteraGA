[![pantera](images/panteraGA.png?raw=true "pantera")](images/panteraGA.png?raw=true)

**Identification of transposable element families from whole genome alignments using FastGA**

panteraGA is the new version of [pantera](https://github.com/piosierra/pantera). It aligns two or more genomes with [FastGA](https://github.com/thegenemyers/FASTGA) and builds a library of transposable elements (TEs) from the polymorphic segments between them. It generates TE libraries in minutes for most species and can handle genomes over 10 Gb in a few hours.

Rather than an all-vs-all alignment, genomes in the list are aligned pairwise in a ring (1 vs 2, 2 vs 3, ..., last vs 1), and the polymorphic segments from all the alignments are processed together. With two genomes there is a single alignment (1 vs 2), from which the polymorphic segments of both genomes are taken.

## Installation

### Conda (recommended)

```bash
conda create -n pantera -c conda-forge -c bioconda panteraga
conda activate pantera
```

This installs panteraGA with all its dependencies (FastGA, FasTAN, alntools, BLAST, MAFFT, MMseqs2, HMMER, miniprot, Infernal, TRF and the R packages) and the HMM libraries of the classifier.

### Containers

Every bioconda package is also available as a container from [BioContainers](https://biocontainers.pro). Find the current tag at [quay.io/repository/biocontainers/panteraga](https://quay.io/repository/biocontainers/panteraga?tab=tags), then:

```bash
singularity pull panteraga.sif docker://quay.io/biocontainers/panteraga:<tag>
singularity exec panteraga.sif panteraGA -V
singularity exec panteraga.sif panteraGA -g genomes.txt -b mylib -o out
```

### From source

Cloning the repository is only needed for development. The HMM libraries of the classifier are not stored in git: download `pantera_hmm_v2.tar.gz` (51 MB, [doi:10.5281/zenodo.24543291](https://doi.org/10.5281/zenodo.24543291)) and unpack it as `model/hmm/` (`curl -LO https://zenodo.org/records/24543291/files/pantera_hmm_v2.tar.gz && tar -xzf pantera_hmm_v2.tar.gz && mv pantera_hmm_v2 model/hmm`). The optional host-protein part (Swiss-Prot host proteins, flag `host_protein`, needs DIAMOND) is not in the archive: `bash model/hmm/host_build/build_host_part.sh model/hmm` builds it (see the library's README). The dependencies listed in [`recipes/panteraga/meta.yaml`](recipes/panteraga/meta.yaml) must be on the `PATH`.

panteraGA reads the classifier (`scripts/pantera_classify.R`) and its label map (`model/label_map.tsv`) from its own folder, and the HMM libraries from `model/hmm/` next to the script, or in the folder given by the `PANTERA_HOME` environment variable. `scripts/test_classifier.sh <library folder>` checks the classifier against an exact expected output (`test/` is in the repository, not in the release tarball). `test/run_tests.sh` runs panteraGA on the two test genomes (about 4 minutes), exports the library for Dfam, checks the outputs against the genomes and checks that a rules replay (`-S`) of the run gives the same files; `test/check_run.R -i <run folder> -g <genomes list>` does the same checks on any run: the copies are on the strand of their family and the full-length ones end as the consensus does, the annotations are the copies, the consensus row of each alignment is the library sequence, the domains found in open reading frames are open at their coordinates and, with `-s <file.stk>`, every row of the Dfam export is the genome sequence at the coordinates in its name.

## Usage

```bash
panteraGA -g genomes.txt -b mylib -o out -T 16
```

- `genomes.txt`: a plain text file with the paths to the genomes (FASTA), one per line, at least two. The file names (not the folders) must differ between genomes and have no spaces or `#`: the file name is part of the name of every segment.
- `mylib`: an identifier appended to the names of the elements in the library.

To classify a library that already exists, without genomes, see [Classifying a library](#classifying-a-library) (`panteraGA -F library.fa`, or `-H` for the output of HiRepEat).

### Options

| Option | Default | Description |
|---|---|---|
| `-g, --genomes` | required | File with the paths to the genomes, one per line (min 2) |
| `-b, --lib_name` | required | Identifier appended to element names |
| `-o, --output_folder` | `pantera_output` | Output folder |
| `-T, --threads` | 8 (or the number of cores, if fewer) | Threads |
| `-s, --min_size` | 50 | Min length of a polymorphic insertion, without flanks |
| `-l, --max_size` | 30000 | Max length of a polymorphic insertion, without flanks |
| `-i, --identity1` | 0.90 | Min identity for clustering, first round (0.8 to 1). Each round is one MMseqs2 linclust run over all its segments, both strands, with 80% coverage of both sequences |
| `-y, --identity2` | 0.85 | Min identity for clustering, second round (0.8 to 1) |
| `-m, --min_cluster` | 3 | Min sequences to build a consensus |
| `-e, --min_copies` | 2 | Min copies in at least one genome for an element to be accepted. Exempt: elements with a high or low homology call that a structure rule accepted and with a TSD in at least half of the copies |
| `-n, --max_ns` | 0.001 | Max fraction of Ns in a segment |
| `-c, --max_cons_ns` | 0.02 | Max fraction of Ns in a final consensus |
| `-p, --min_polya` | 10 | Min length of a 3' tail (polyA or short tandem repeat, unit 1-6 bp) |
| `-f, --flanking` | automatic | Min length of the flanks of a segment. If not given, the fraction `-q` of segments with the shortest flanks is discarded instead |
| `-q, --flank_quantile` | 0.05 | Without `-f`: fraction of segments with the shortest flanks to discard |
| `-r, --seed` | 1 | Random seed for the TIR test. The same data and seed give identical results, whatever `-T` |
| `-N, --no_tandem_mask` | | Do not mask tandem arrays before aligning. By default the tandem arrays of each genome, found with [FasTAN](https://github.com/thegenemyers/FASTAN), are soft masked before aligning (`FastGA -M`): much faster with genomes rich in satellites, with almost the same segments (see [Tandem masking](#tandem-masking)). The genome databases and masks are written to `tandem/` in the output folder, and kept with `-k` or `-d`. `-t, --tandem_mask` is still accepted and does nothing (an error together with `-N`). With `-N`, FastGA writes the genome databases and indexes next to each genome file, so its folder must be writable |
| `-w, --tandem_min_len` | 1000 | Min length of the tandem arrays masked, in bp. Shorter arrays add little alignment time, but are found inside some TEs (e.g. in LTRs), whose copies masking can lose. `0` masks them all |
| `-A, --annotate` | | Write `annotations/`: a BED and a GFF3 file per genome with the copies of the accepted elements found as polymorphic insertions; the GFF3 also has the empty sites of the genome and tells in which genomes each copy is missing. Off by default; it adds no measurable time |
| `-P, --plots` | | Draw a plot of each accepted element at the end of the run (`plots/`, see [Plots](#plots)). Off by default; the plots can also be made later with `pantera_plot.R` |
| `-k, --keep_alignments` | | Keep the FastGA alignments, named after the two genomes (`<genome1>_<genome2>.1aln`). A run reuses the alignments it finds in its output folder, including ones named `pantera<n>.1aln` by earlier versions |
| `-B, --both_sides` | | Three or more genomes, experimental: read the insertions of each genome from its alignments with both neighbours in the ring (the next and the previous genome), not only with the next. Of the second reading, only the segments that overlap none of the first are kept, so no locus enters twice. In four Drosophila species (melanogaster, simulans, sechellia, mauritiana) this gave 29,113 segments for 16,875 and 72 curated families full-length for 70 |
| `-d, --debug` | | Keep intermediate files (all segments in `pantera_lib_0.fa`, the loop 1 output in `segments_candidates.fa`, the clusters of each loop in `loop1_clusters.tsv` and `loop2_clusters.tsv` (columns `name` segment, `clus` cluster number, `n` segments in the cluster), the loop 2 consensi before classification (`all_consensi.fa`, named `cluster_<n>`), their table `loop2_consensi.tsv` (copies, loci, TSD, copies per genome, and `cons_s`, `cons_e`: the alignment columns where the consensus starts and ends) and the members of their clusters `loop2_members.tsv` (`name` segment, `locus` first segment of its insertion site, `copy` as in the copies file, and the position of aligned copies inside the consensus columns), the classifier's per-chunk tool outputs in `hmm_classifier/`), and write the loop 2 alignment timing (`loop2_mafft_timing.tsv`; summarise it with `scripts/loop2_timing_summary.R`). A `-d` run can be replayed with `-R` (from loop 2) or `-S` (the structure rules only, from the small `rules_replay/` folder it keeps) |
| `-R, --replay` | | Folder of an earlier run made with `-d`: start at loop 2 with its clusters (`loop2_clusters.tsv`, `segments_candidates.fa`, `all_segments_flanks.tsv`), skipping the alignments and loop 1. Use the same genome list and options. MMseqs2 linclust gives slightly different clusters in identical runs (about 0.5% of the clusters), so `-R` is the way to get identical results when testing changes to the later steps; the output folder must be another one |
| `-S, --rules_replay` | | Folder of an earlier run made with `-d`: run the structure rules only, on its classified consensi (its `rules_replay/` folder: the consensi and their clusters, the genome names, the protein domains and the hits of the rules' BLAST searches). No genomes or `-g` are needed and it takes seconds to minutes (a folder made before the searches between elements were changed, in 2.2, has no hits for them: they are searched again, which takes as long as in a full run), so the rules and the options they read (`-e`, `-c`, `-p`) can be tried on runs of any size. It writes the library, stats, copies and domains files (identical to those of the run with the same code and options), not the alignments, so it cannot be exported for Dfam. `rules_replay/` is all it reads: that folder alone can be moved to another computer, inside a folder given to `-S`. `scripts/rule_coverage.R <run folder> ...` counts the elements each rule decides in each run, `scripts/replay_diff.R <run A> <run B>` lists the elements whose acceptance differs between two replays, and `scripts/score_library.R <run folder> <library.fa>` scores a run against a curated library of the species |
| `-F, --fasta` | | Classify the sequences of a FASTA library instead of building one ([Classifying a library](#classifying-a-library)). `-g` is not needed; `-b` defaults to the file name |
| `-H, --hirepeat` | | Classify the families of a [HiRepEat](https://github.com/AnantMaheshwari/HiRepEat) run, given its output folder (`<genome>_ltr_output`), with the copies and the TSD that HiRepEat found for each ([Classifying a library](#classifying-a-library)). `-g` is not needed |
| `-v, --verbose` | | Show log messages on screen |
| `-V, --version` | | Show the version and exit |
| `-h, --help` | | Show the options and exit |

### Output

In the output folder:

| File | Content |
|---|---|
| `mylib-pantera-final.fa` | The library: the TE consensus sequences accepted by the structural checks |
| `mylib-pantera-rejected.fa` | The consensus sequences rejected by the checks |
| `mylib-pantera-final.stats.tsv` | One row per element, accepted or rejected: why, homology, TSD, structure, copies per genome ([Stats file](#stats-file)) |
| `mylib-pantera-copies.tsv` | The copies of each accepted element in the genomes, from the clusters and alignments of the run ([Copies file](#copies-file)) |
| `mylib-pantera-domains.tsv` | The protein domains found by the classifier on each element, accepted or rejected, with their positions on its consensus: `name`, `domain` (GAG, RT, INT...), `start`, `end`, `strand`, `label` and `model` (the domain model), `score`, `evalue`, `hmm_cover` (fraction of the model aligned) and `product` (the protein they were found on: `orf`, or `miniprot:<reference protein>`). Used by the plots |
| `alignments/` | The alignment behind each consensus (aligned FASTA, `.fa`), named as the element. The first row, `consensus`, is the consensus on its columns, with `-` in the columns of the flanks and where it has no base. Each copy shows its flanks in lowercase and the insertion in uppercase |
| `annotations/` | Only with `-A`, two files per genome, coloured by class with the colours of [tenote](https://github.com/piosierra/tenote) (`model/te_class_colors.tsv`). `<genome>.bed`: the copies of the accepted elements found as polymorphic insertions, that is, missing in at least one genome. BED9: contig, start, end, element, score, strand, thickStart, thickEnd, itemRgb. The score is the per mille of the consensus the copy covers (0 for copies taken from the cluster of another consensus, see the copies file). It is the copies file split by genome: no search of the genomes is made, and insertions present in all genomes are not annotated. `<genome>.gff3`: the same copies (`dispersed_repeat`) and the empty sites of the genome (`insertion_site`), see [Annotations](#annotations) |
| `plots/` | Only with `-P`: a plot of each accepted element ([Plots](#plots)) |
| `pantera.log` | Log of the run |

Unless `-N` is given, `tandem/` holds the genome databases (`.1gdb`), the tandem arrays found by FasTAN (`<genome>_tan.1ano`) and the ones masked, at least `-w` bp long (`<genome>_tan<w>.1ano`), when kept with `-k` or `-d`. The alignments refer to the databases, so keep them together.

Elements are named `<class>_<n>-<lib_name>#<class>`, numbered by length within each class (accepted and rejected elements share the numbering).

### Stats file

One row per element, accepted or rejected (duplicates removed before the stats are not in it). The class is the part of `name` after `#` (there is no class column).

| Column | Content |
|---|---|
| `name` | Element name, `<class>_<n>-<lib_name>#<class>` |
| `TE_len` | Length (bp) |
| `pass` | TRUE: in the library (`-final.fa`); FALSE: rejected (`-rejected.fa`) |
| `dfam_id`, `dfam_path` | The class in the [Dfam classification](https://dfam-consortium.github.io/dfam-classification/): identifier (`DFC:0000254`) and full path. Non-autonomous elements (`-NA`, a class of panteraGA) have those of their superfamily |
| `reason` | The rule that accepted or rejected it (see [Classification](#classification) and below) |
| `homology_*` | Homology call of the classifier ([below](#classification)) |
| `cluster_size` | Copies (segments) behind the consensus, including segments identical to another one, flanks included (the same insertion in several genomes) |
| `loci` | Insertion sites: copies of the same insertion in several genomes count once |
| `TSD_*` | Target site duplication ([below](#element-edges-tsds-and-partners)) |
| `gen_count` | Genomes with at least one copy |
| `struct_type` | Terminal structure found by the self-alignment: `LTR` (direct terminal repeats), `TIR` (inverted) or `palindrome` (an inverted repeat over more than 45% of the element, `rules_cfg$pal_frac`, with no short TIR at its ends: not a TIR); empty if none |
| `struct_len` | Length of that terminal repeat (bp; 0 if none). For a TIR, the whole inverted repeat: half the element when it is a palindrome (`self_structure`) |
| `left_gap`, `right_gap` | Distance (bp) from the terminal repeat to the start and to the end of the element |
| `polyA`, `tail3_motif`, `tail3_len`, `tail5_motif`, `tail5_len` | Tails ([below](#element-edges-tsds-and-partners)) |
| `tr3_relatives` | Shorter elements of the run that match this one's 3' end (5'-truncated copies of a LINE) |
| `fragment_of` | The longer LINE or PLE whose 3' end this element is, if any |
| `orientation` | How the element was oriented: `protein`, `container`, `tail` or `ORF` |
| `partner`, `partner_type`, `partner_ident` | Element whose termini this one shares ([below](#element-edges-tsds-and-partners)) |
| `ends_match`, `ends_identity` | DNA element with a superfamily call whose ends (first and last 20 bp) are the closest to this one's, and their identity; `ends_match` only from 0.8 ([below](#element-edges-tsds-and-partners)) |
| `nested` | Elements of another class inserted in this one: their own call, or DNA ends and TSD, and covered at 95% or more by one hit inside it ([below](#element-edges-tsds-and-partners)) |
| `domain_order` | The protein domains from 5' to 3', each with its strand (`GAG+ AP+ RT+ RH+ INT+`); consecutive hits of one domain count once |
| `domain_flag` | `repeated` when a domain comes back after another one (RT ... INT ... RT), `both_strands` when there are domains on both strands. An element has each of its domains once and in one direction, so either is a sign of a mosaic of elements (nested insertions, a segment spanning several elements) or of a tandem. Elements with genes on both strands by nature (Mavericks) are flagged too. Information only: no rule reads it; the plots show it in their subtitle |
| `orf1`, `orf2`, `orf3` | The three longest ORFs (nt) |
| `maxTR` | Longest internal direct self-match of the element (bp, at least 20): a LINE, or an element with terminal direct repeats and `maxTR` over 100, is rejected when `maxTR` is over 40% of its length ("mostly a repeat of itself", "mostly tandem repeat") |
| `maxIR` | Longest internal inverted self-match (bp, at least 20) |
| `self_structure` | `tandem:<period>` when a direct self-match covers at least half of the element at an offset (period) of up to 500 bp; `palindrome` when an inverted one covers at least 60% of it; empty otherwise |
| `Ns` | Number of N bases |
| one column per genome | Copies in that genome (column named as the genome file) |

### Copies file

`mylib-pantera-copies.tsv` has one row per copy of an accepted element, taken from the loop 2 clusters. No search of the genomes is made: the file lists the insertions found as polymorphic (missing in at least one genome), not every copy of the element. An element has the copies of its own cluster and of the clusters whose consensus was removed for it or rejected as part of it.

| Column | Meaning |
|---|---|
| `family` | The accepted element |
| `genome`, `contig`, `start`, `end` | Position of the copy: 0-based start, end not included (as in BED), on the forward strand |
| `strand` | Strand of the copy against the consensus in the library |
| `cons_start`, `cons_end` | Consensus positions the copy covers, for the copies of the element's own cluster (`relation` `self`) |
| `cons_len` | Length of the element's consensus |
| `relation` | `self`: the element's own cluster. `identical_consensus`: a cluster with the same consensus. `duplicate`: a near-identical consensus removed before the rules. `redundant`, `contained`, `solo_LTR`, `internal_deletion`, `fragment`: the cluster of a rejected element that is redundant with the family, contained in it, a solo LTR or an internal deletion of it, or a 3' fragment of it. A rejected element that points to another rejected one is followed to the accepted one |
| `source` | The element whose cluster holds the copy (a row of the stats file), or `cluster_<n>` for consensi removed before the rules |
| `copy` | `aligned`: a row of the alignment; its edges are the first and last base inside the consensus columns. `same_locus`: a copy of a locus left out of the alignment (one copy per locus is aligned). `identical`: a segment identical to another one, flanks included. The last two take the edges of the aligned copy of their locus, measured from the ends of the insertion |
| `locus` | The first segment of the copy's insertion site: copies with the same `locus` are one insertion in several genomes |
| `segment` | The svfind segment (`genome#contig:start-end`, the insertion without flanks) |

Nested insertions and elements classified by similarity to another one are other families and keep their own copies; copies of rejected elements that are part of no accepted one are not listed.

## Annotations

With `-A`, `annotations/<genome>.gff3` has two kinds of features, both from the alignments the run already made (no search of the genomes):

- `dispersed_repeat`: a copy of an accepted element in this genome, with `Name` (the element), `Target` (the consensus positions it covers, when known), `class`, `locus`, and the genomes it is missing from: `absent_in` (genome file names) and `empty_site` (`genome:contig:start-end` of the empty site in each);
- `insertion_site`: an empty site of this genome, where a copy that another genome has is missing, with `present_in` (the genome that has it) and `present_at` (`genome:contig:start-end` of the copy there). It spans the stretch between the two flanking alignments, which is the target site duplication seen once, or one base. Its colour is that of the class mixed with white.

The positions in `empty_site` and `present_at` are those of the feature they point to in the other genome's GFF3 (1-based, end included), so each copy and its empty site name each other.

What `absent_in` says is limited by the alignments: each genome is aligned with the next one of the list, and with `-B` with the previous one too. A copy is therefore known to be missing from one genome, or two; nothing is said of the others, in which it may be present or missing. With two genomes the record is complete. Runs replayed with `-R` or `-S` from a run made before 2.3 have the copies only (the empty sites were not kept then).

## Plots

`scripts/pantera_plot.R` (in the conda package, `pantera_plot.R`) draws one plot per element of a finished run, after [TEplot](https://github.com/piosierra/TEplot). It reads the run folder only (library, stats, domains and copies files, which every run keeps), so it can be run at any time after panteraGA, on all the elements or some; `panteraGA -P` runs it on the accepted elements at the end of the run:

```
pantera_plot.R -i mylib_out                 # every accepted element, in mylib_out/plots/
pantera_plot.R -i mylib_out -e 'Gypsy' -r   # the elements with Gypsy in their name, rejected ones too
pantera_plot.R -i library.fa                # any TE library in FASTA, in library.fa.plots/
```

With a FASTA file as input the plots hold what the sequences alone give: the dotplot, the ORFs, the ends, GC content and internal repeats, and the protein domains, which are searched then with the protein step of the classifier (miniprot and hmmsearch on the HMM libraries: `model/hmm` next to panteraGA or in `PANTERA_HOME`, or the folder given with `-L`; `-n` skips the search). The TSD, the terminal repeat, the tails and the copies come from a run and are not drawn.

Each plot has the self-dotplot of the consensus as a triangle (its base is the sequence; direct repeats are horizontal lines, inverted repeats vertical ones) and, under it and on the same scale:

- the terminal repeat found by panteraGA (LTR or TIR), as bars at both ends;
- the ORFs longer than `-a` codons (ATG to stop), one lane per strand and frame, with their length above them and the protein domains of the classifier inside them, coloured and named. A domain can lie outside an arrow: the classifier looks for domains in every stretch between two stops, with or without an ATG, and in the translations of reference proteins;
- the number of copies of the element's own alignment that cover each position of the consensus, in a colour that tells how many there are: black with 3 copies, through dark reds (half way with about 100), to bright red with 200 or more.

Beside the triangle: the TSD (motif and length, confidence and p-value), copies and loci, the ends of the sequence, GC content and the fraction of the sequence in internal repeats.

| Option | Default | Meaning |
|---|---|---|
| `-i, --input` | | Output folder of the run |
| `-o, --output` | `<input>/plots` | Folder for the plots |
| `-e, --elements` | all | Only the elements whose name matches this regular expression |
| `-r, --rejected` | | Also the rejected elements |
| `-k, --kmer` | 12 | k-mer length of the dotplot |
| `-a, --min_orf` | 200 | ORFs longer than this many codons are drawn |
| `-f, --format` | `png` | `png` or `pdf` |
| `-T, --threads` | 1 | Threads |

It needs the R package ggplot2 (in the conda package from 2.2). For a run made before 2.2 it plots what it finds, without domains or copies.

## Dfam submission

`scripts/pantera_dfam_export.R` (in the conda package, `pantera_dfam_export.R`) writes the accepted elements of a finished run as Dfam seed alignments (Stockholm), following [Dfam_Seeds.md](https://github.com/Dfam-consortium/dfam-curator/blob/main/Dfam_Seeds.md). It reads the run folder only: library, stats, copies file and `alignments/`.

```
pantera_dfam_export.R -i mylib_out -u "First Last; ORCID:0000-0000-0000-0000 First Last" -t "Apis mellifera"
```

| Option | Default | Meaning |
|---|---|---|
| `-i, --input` | | Output folder of the run |
| `-u, --authors` | | Authors (`AU`), separated by `;`, given names in full, an ORCID before the name |
| `-t, --taxa` | | NCBI scientific name(s) (`OC`), separated by `;` |
| `-a, --accessions` | from file names | TSV, genome file and assembly accession. Not needed for genome files named `GCA_...`/`GCF_...` |
| `-s, --consensus` | `pantera` | `pantera`: `#=GC RF` is the consensus of the library, with `#=GF CT handbuilt` (Dfam's word for a consensus that its own caller does not give for the alignment). `dfam`: Dfam's consensus, called by dfam-curator's `stk` (needed; `-k` gives its path); it can differ from the library's |
| `-l, --columns` | `all` | The alignment is cut at the first and last base of the consensus, so the flanks are left out. `all` keeps every column in between; `consensus` keeps only the columns where the consensus has a base, and the copies lose the bases they have in the others |
| `-m, --names` | | Write the element names as `ID` |
| `-o, --output` | `<input>/<lib>-dfam.stk` | Output file, or an existing folder to write `<lib>-dfam.stk` in |
| `-e, -d, -c, -n` | | `DE` template, DOI, min TSD confidence to write `TD` [0.67], do not run `stk lint` |

Rows are the copies of the element's own alignment, named `accession:sequence:start-end_strand` with the coordinates of the copies file. `TP` is the full path of the class in the Dfam classification. `TD` is the TSD motif (or its length as Ns when there is no motif) when the TSD is in at least `-c` of the copies; a `CC` line gives the length, motif, confidence, p-value and source of every TSD found. With `stk` in the PATH the file is checked with `stk lint`; run `stk lint --genome <assembly>` before submitting. The run must be from panteraGA 2.2 or later; for an earlier run the export says what is missing. Run panteraGA again: into the same folder, FastGA alignments kept with `-k` are used again (move `alignments/` away first).

## Classification

Each consensus is classified by homology with the HMM classifier (`scripts/pantera_classify.R`, libraries `pantera_hmm_v2`), then checked and, for some classes, reclassified by its structure (terminal repeats, TSDs, tails, ORFs; the `reason` column of the stats says which rule decided, and [`docs/rules.md`](docs/rules.md) lists the rules in the order they run, with their thresholds and the observations behind them). The classifier combines, in this order of precedence:

1. protein domains: HMMs of TE protein domains (`hmmsearch --cut_ga`) on miniprot translations of curated TE proteins and on six-frame ORFs;
2. TIR end models (DNA transposons) and end partners (ends shared with an autonomous DNA transposon of the same library or of a curated set);
3. Helitron end models;
4. SINE head and body models.

The classifier's label (pantera classification) becomes the class written in the library through `model/label_map.tsv`, which gives RepeatMasker names (e.g. `LINE/Jockey` -> `LINE/I-Jockey`, `DIRS/DIRS` -> `LTR/DIRS`). When a sub label is reported and RepeatMasker has a name for it, the name is refined (e.g. `DNA/Tc1-Mariner` with sub label Pogo -> `DNA/TcMar-Pogo`). Without a call the class is `Unknown`. The classifier can also run alone on any library: `Rscript scripts/pantera_classify.R -i library.fa -o out -L model/hmm -T 8` (output `out/classification.tsv`). Every class in that file is a class of the [Dfam classification](https://dfam-consortium.github.io/dfam-classification/) (version 1.0.0, copied in `model/dfam_classes.tsv` with the Dfam identifier and full path of each class); `Rscript scripts/check_dfam_classes.R` checks it, also against a newer Dfam release.

Homology columns of the stats file:

| Column | Content |
|---|---|
| `homology_label` | Label of the classifier (pantera classification, `TYPE/subtype`), or `none` |
| `homology_confidence` | `high`, `low`, `weak` or `none` (below) |
| `homology_evidence` | What made the call: `protein`, `TIR` (TIR end models), `partner` (shared ends), `TIR+partner`, `Helitron` (end models), `SINE` |
| `homology_sub` | Sub label (lineage below the subtype, e.g. Tekay, Pogo); not reported for a protein sub label when it is the only lineage of its label that scored on the element (`class_cfg$min_sub_models`), except DNA/CMC EnSpm (`class_cfg$single_sub_ok`), so CACTA is `DNA/CMC-EnSpm` |
| `homology_domains` | Domain classes of the protein call (e.g. `GAG,INT,RH,RT`; abbreviations below) |
| `homology_alternatives` | For `weak` calls: other labels that share the only domain found |
| `homology_flags` | Warnings: `tandem` (TRF arrays cover >= 50%), `low_complexity` (dustmasker >= 30%), `ncRNA:<families>` (Rfam hits >= 30%, or any rRNA), `host_protein:<Swiss-Prot entry>` (only with the optional host part), `chimera:<what>` (strong evidence for two TYPEs) |
| `homology_notes` | `single_domain:<class>` for weak calls; `close_runner_up:<label>` when the call leads the next label by < 50 bits; `partner_conflict:<label>` when TIR ends and partner disagree; `ends_tsd_conflict:<class>` when the element has the ends of a DNA superfamily (`homology_ends`) but a TSD of another kind, so its own call stays |
| `homology_ends` | DNA transposon class of the element's ends (TIR end models, or end partner) when they match both ends, whatever the final call; empty otherwise |

Confidence: `high` and `low` are the protein rule's confidence (`low`: one domain class below 100 bits, or RH, YR, CHD or HEL alone), TIR + partner of the same superfamily is `high`, TIR alone keeps its own, partner alone is `low`. `weak`: protein calls whose only domain class is shared with other TYPEs (LTR integrase, RNase H or low reverse transcriptase alone, DIRS tyrosine recombinase alone, PLE GIY-YIG alone, envelope alone), and Helitron-end calls; structure must confirm them. panteraGA makes an envelope-only call weak (`homology_notes` `single_domain:ENV`). In cross-validation on curated elements, protein calls were right in 99.98% (high), 99.7% (low) and 72% (weak) of cases.

Domain classes: AP aspartic protease, ATPase, CHD chromodomain, ENDO endonuclease, ENV envelope, GAG capsid, GIY GIY-YIG nuclease, HEL helicase, INT integrase, POLB DNA polymerase B, REP Rep nuclease, RH RNase H, RT reverse transcriptase, TPase DDE transposase, YR tyrosine recombinase.

## Classifying a library

The classifier and the structure rules can be run on a library that already exists, without genomes:

```bash
panteraGA -F library.fa -o out -T 16          # any FASTA library
panteraGA -H genome_ltr_output -o out -T 16   # the output folder of a HiRepEat run
```

Both run the HMM classifier on every sequence and then the same structure rules as a run from genomes (terminal repeats, tails, ORFs, ends shared with other elements of the library, pieces and near-identical copies of other elements). FastGA, svfind, MMseqs2 and MAFFT are not needed. `-b` names the output files (default: the name of the file or folder), and `-p`, `-c`, `-r`, `-d` and `-e` (`-H` only) work as in a run. A library made with `-d` can be replayed with `-S`.

| File | Content |
|---|---|
| `<name>-classified.fa` | Every sequence, in the order of the input, named `<its name>#<class>`: its name up to the first space or `#`, and the class given here. Sequences are written on the strand of their protein (or longest ORF), so some are the reverse complement of the input (`reversed` in the stats); letters other than A, C, G, T and N are read as N |
| `<name>-classified.stats.tsv` | One row per sequence: the [stats file](#stats-file) of a run, with two more columns after `reason`: `input_class`, the class the sequence came with (after `#` in its name, or `class=` in a HiRepEat header), and `reversed` |
| `<name>-classified.accepted.fa` | The sequences the rules accept (`pass` in the stats) |
| `<name>-classified.domains.tsv` | The protein domains of each sequence, as in a run |

What each input gives the rules:

- **`-F`, a FASTA file.** There are no copies and no TSDs, so the columns for them are empty and the rules that need them are not applied: an element with a high or low homology call is accepted on the call (a run asks for a TSD or a tail as evidence of its ends), `-e` is not used, and no Unknown is accepted for its number of loci or its TSD. `pass` then says less than in a run: that the sequence has a class with homology or structure behind it and is not a piece or a near-identical copy of another sequence of the file, a satellite or a microsatellite. Every sequence is in `<name>-classified.fa`, accepted or not.
- **`-H`, a HiRepEat run.** The families are read from `all_rounds/<base>_all_rounds_classified.fasta` (all of them, also those HiRepEat's own classifier did not call LTR) and their members from `<base>_all_rounds_membership.tsv`. The name HiRepEat gives a consensus has its number of copies and its TSD (length, fraction of the copies with it, motif), and the members give the copies per genome when the run had several (`--genome-list`); with these the rules run as in a run from genomes (`TSD_source` is `HiRepEat`). Every copy counts as a locus: HiRepEat finds the copies inside each genome and does not tell one insertion shared by two genomes from two insertions. There is no TSD p-value, no copies file and no alignments.

`scripts/pantera_classify.R -i library.fa -o outdir -L <model/hmm>` runs the HMM classifier alone (the homology call of each sequence, `classification.tsv`), without the structure rules.

## Element edges, TSDs and partners

Copies from different genomes whose flanks next to the insertion (60 bp each side) share 16-mers on both sides are the same insertion found in several genomes (one locus, an orthologous copy). When a cluster has at least `-m` loci, one copy per locus is aligned: orthologous copies have conserved flanks, which would look like a segmental duplication and bias the TSD. Unknown elements found at more than 5 loci are accepted ("Unknown: many loci"; `rules_cfg$unknown_min_loci`), unless the classifier flags them `ncRNA` (tRNA, rRNA and other gene families have many loci too). Unknowns that no other rule accepts or rejects are accepted when their longest ORF is at least 300 aa (`rules_cfg$unknown_min_orf`, 900 nt) and a TSD supports their edges in at least half of the copies, outside short tandem repeats ("Unknown: long ORF and TSD"). The stats columns `orf1`, `orf2` and `orf3` are the three longest ORFs in nucleotides.

The edges of each element are where most of its copies' svfind segments start and end: svfind finds each insertion against the other genome, without its target site duplication (TSD). They are moved by at most one base to where the copies agree best on a TSD. When no copy has svfind boundaries, the edges come from the conservation of the alignment and a search for the TSD.

The TSD is called from both sources. svfind sees the target of each insertion in the empty allele, so the bases of the empty allele found at both ends of the insertion are its TSD (confirmed by the copy's own flanks). The flank caller compares the bases next to the edges in every copy. When at least two copies have an svfind TSD, the element has one, of the flank caller's length if it is within the copies' range, otherwise of their median. Without svfind support, the flank caller's TSD is reported only if the copies' own flanks match better than flanks of different copies do (cross-copy null). TSDs up to 20 bp are tested. A TSD motif that is itself a homopolymer (3 bp or more) or a short tandem repeat (at least 6 bp, period up to 3 bp; e.g. 19 bp TATATA... of TcMar elements in (TA)n) is not a duplication of the target: it is reported, with `TSD_flag`, but no rule uses it.

An Unknown element whose two termini are those of an element classified by homology takes that element's class: as a non-autonomous derivative (`-NA` added to the class, e.g. `DNA/TcMar-NA`) if it has the partner's edges (allowing up to 3 A, T or N bases of microsatellite target at either end) and terminal repeat at high identity, as a low-confidence call (`NA_low`) otherwise. Solo LTRs and internal deletions of LINEs take the partner's class and are rejected. Calls to a DNA partner (DNA `-NA`) come last, after every other reclassification, and only for elements still Unknown or DNA, or LTR by their terminal direct repeats alone when the partner has a high or low protein call (DNA transposons can have direct terminal repeats): an Unknown with TG..CA ends and a 4-6 bp TSD in at least a third of its copies (`rules_cfg$tgca_tsd_conf`) is an LTR, and stays one even if its termini match a DNA element. TG..CA within `rules_cfg$tgca_near` (3) bases of the ends, with a 4-6 bp TSD in at least half of the copies (`rules_cfg$tgca_near_tsd_conf`), also makes an Unknown an LTR when no TIR or LTR rule took it (consensus edges can be a few bases off).

The homology call is not changed by structure, except to refine it (superfamily, `-NA`, solo LTR, contained) and where the ends and the TSD of a DNA transposon decide (below): only Unknowns are reclassified by end-to-end similarity to an element with TIRs or LTRs at both ends ("reclassified as DNA/LTR"). DIRS-group elements (Ngaro, PAT) are accepted on a split direct repeat: a repeat at one end whose copy ends `rules_cfg$split_gap_min` to `split_gap_max` (100-800) bp before the other end ("DIRS: split direct repeats"). DIRS1-type elements are accepted on inverted terminal repeats of 80-300 bp ending within 60 bp of both ends (`rules_cfg$dirs_itr_*`; the inner complementary region sits tens of bp from one end): "DIRS: inverted terminal repeats". Both confirm weak calls. Near-identical consensi (`rules_cfg$dup_cover`, `dup_ident`, `dup_len_diff`) are removed before the stats, one of each pair, and only if the other one is kept; the one kept is the one with the stronger homology call, then the larger cluster. After the rules, of two accepted elements with one hit over 95% of the shorter one at 98% identity or more and lengths within 5% (`rules_cfg$red_*`), the one with the weaker call, then fewer loci, then the smaller cluster, is rejected ("redundant with <element>"), only if the other one stays accepted. An accepted LINE, LTR, PLE or RC element that would contain an accepted element of its class found at more loci, at least 80% of its length (`rules_cfg$version_len`), with all its protein domains and as long an ORF, is itself rejected ("longer version of <element>, which is at more loci"): the two are versions of one element, and the one found more often is kept.

Ends and TSD. The ends of every element (first and last 20 bp, `rules_cfg$ends_len`) are compared with those of the DNA elements of the run with a superfamily from a high or low call (stats `ends_match`, `ends_identity`). The superfamily of an element's ends is that of the classifier (`homology_ends`), otherwise that of the closest ends when they are at least 80% identical (`rules_cfg$ends_ident`). A TSD confirms it when it is the superfamily's (hAT 8 bp, TcMar TA, PIF-Harbinger 3 bp TWA or 2 bp, PiggyBac and Kolobok TTAA, MULE 8-11 bp, CMC 2-3 bp) in at least 80% of the copies, or 50% with more than 20 loci (`rules_cfg$ends_tsd_*`), and is usable (not in short tandem repeats, no `TSD_flag`). Termini alone are not enough: many superfamilies share their first bases. Then: an element of another class (a protein inside) or Unknown with the ends and the TSD of a DNA superfamily is a non-autonomous DNA transposon of that superfamily, `DNA/<superfamily>-NA`, whatever it carries (a piece of another TE mobilized by the DNA element): "non-autonomous DNA: <class> ends and TSD, <inner class> inside". An element with the classifier's DNA ends and no usable TSD is `DNA/<superfamily>-NA` as before ("... ends, <inner class> protein inside"); with a TSD that contradicts its ends its own call stays (`homology_notes` `ends_tsd_conflict`). A `DNA` element (TIRs, no superfamily) with the ends and the TSD of a superfamily takes it: "DNA: <class> ends and TSD".

SINE calls from the body of a model. A SINE call needs the head of its type (the tRNA, 7SL or 5S promoter region) for high confidence. Without one, the call rests on a match to the body of a SINE model, and the classifier notes the fraction of the element that the match covers (`SINE_body_only:0.16` in `homology_notes`). When it covers less than a third (`rules_cfg$sine_body_cover`) and the element has no tail, most of the element is something else: the call is taken as weak and the class is Unknown, for the structure rules to decide (solo LTRs of IAP in mouse and of DIRS elements in Danio rerio got such calls and were accepted as SINEs).

TIRs and TG..CA ends. An Unknown with terminal inverted repeats becomes `DNA` (`Unknown to DNA: TIRs`). LTRs also end in short inverted repeats, inside their TG..CA, so an Unknown with inverted termini of up to 20 bp (`rules_cfg$ltr_inv_max`) and TG..CA exactly at its ends is `DNA` only with evidence from its copies: a TSD that fits a DNA superfamily (TA, TWA, TTAA, 8-11 bp...; not the 4-6 bp of LTR elements) in at least half of them, or ends like those of an element with that evidence or of a DNA element with a homology call. Otherwise it is `LTR` (`Unknown to LTR: TG..CA ends and inverted termini`); with a 4-6 bp TSD it already was (`Unknown to LTR: TG..CA ends and TSD`). In the Dfam library of Danio rerio and a curated one of mouse, 857 of 966 solo LTR entries start TG and end CA, and 10 of 954 DNA entries.

Class by similarity. Elements still without a class, Unknown or `DNA` by their TIRs alone, that one element of a class (with a high or low call, or accepted) covers over 80% of their length with hits of 80% identity or more (100 bp or longer; `rules_cfg$sim_*`) take that element's class as it is (`-NA` is for elements mobilized in trans, not for pieces or degraded copies). SINEs covered over 90% by an accepted TIR element take its class (MITEs with a tRNA-like stretch). Whether the element is accepted does not change; `reason` ends with "class by similarity to <element>".

Elements are oriented by the strand of their protein call; without one, as the longer element (with a protein call) whose 3' end they match, if any (solo LTRs, 5'-truncated LINE copies); otherwise by their longest ORF. The stats column `orientation` says which: `protein`, `container` (turned to the longer element's strand), `tail` (a SINE turned so that its tail is 3') or `ORF` (including fragments already on their container's strand).

Tails (stats `tail3_motif`, `tail3_len`, `tail5_motif`, `tail5_len`; `polyA` is TRUE when either is an A tail) are short tandem repeats (unit 1-6 bp, polyA = unit 1) of at least `-p` bp ending within 10 bp of an end. A LINE needs a long ORF and one of: a tail at its 3' end, no terminal repeat, a self-match more than 10 bp from both ends, or shorter elements of the run that match its 3' end (`tr3_relatives`). SINEs come only from the classifier's SINE models; a SINE with its tail only at the 5' end is turned (`orientation` `tail`). Elements contained in a longer accepted LINE, LTR, PLE or RC element (one hit over 98% of the element at 98% identity, tails excluded), and Unknowns that are 3' fragments of an accepted LINE or PLE (90% at 90%), take the container's class and are rejected ("contained in"). Not elements with a class of their own that is not the container's (a high or low call of another top-level class, or the ends and TSD of a DNA superfamily inside a non-DNA element): they are insertions into the container, or into the copies behind its consensus, and the container lists them in `nested` (as do longer elements that hold one, covered at 95% by one hit at 95% identity away from their ends; `rules_cfg$nested_*`). Elements with no homology call that the classifier flags both `tandem` and `low_complexity` are microsatellites: class `Simple_repeat`, rejected ("microsatellite"); so are SINEs whose tails make up more than half of them ("SINE, mostly tail"). LINEs longer than 10 kb whose longest ORF covers less than 20% of them are rejected whatever their call ("LINE: long with little coding sequence"; `rules_cfg$line_long_*`): genomic segments carrying LINE fragments. Elements with no homology call that are tandem arrays (a direct self-match over 80% of them at a period up to 500 bp) are satellites, rejected ("tandem array (satellite)", class `Satellite`) unless a TSD is found in at least 80% of their copies (insertions with an array inside, kept with their `self_structure`). Elements of any class with a high or low homology call (protein, TIR end models, end partner, Helitron or SINE models) are accepted on that call when no structure rule accepts them (`reason` "<class>: <evidence> call"), except low calls of LINE, LTR (DIRS included) and PLE elements shorter than 1 kb (`rules_cfg$low_call_*`: one low domain in a fragment): the structure rules (a long ORF and a tail for LINEs, terminal LTRs, TIRs, SINE length...) decide only for weak calls and Unknowns, and the rejection rules still apply. PLE elements need a tail, terminal direct repeats, or 3'-truncated relatives (`tr3_relatives`) when no PLE with a high or low protein call covers them over 80% ("PLE: tail or terminal repeats"), or a high or low call. An element whose ends are those of a known DNA transposon (`homology_ends`) but whose call is another class (e.g. a reverse transcriptase inside) is a non-autonomous DNA transposon of that superfamily (see Ends and TSD above). Elements with a high or low call may have three times the `-c` fraction of Ns (`rules_cfg$ns_call_factor`). Non-autonomous elements found by shared termini (`partner_type` `NA_low`) are accepted too. The `-NA` LTR elements with terminal LTRs of their own are then partners for solo-LTR calls, so that solo LTRs of non-autonomous LTR elements are rejected as such.

TSD and partner columns of the stats file:

| Column | Content |
|---|---|
| `TSD_length`, `TSD_confidence`, `TSD_motif`, `TSD_pvalue` | TSD length (bp, 0 = none), fraction of copies supporting it, IUPAC motif, p-value (flank caller and cross-copy null; empty for svfind lengths) |
| `TSD_svfind` | Most frequent svfind empty-site overlap of the copies (bp) |
| `TSD_svfind_support` | Fraction of copies with that overlap |
| `TSD_source` | What gave the TSD: `flanks` (flank caller, within the svfind range), `svfind` (median svfind TSD), `null` (flank caller against the cross-copy null), `none` |
| `TSD_target_tandem` | Fraction of copies inserted into a short tandem repeat (both flanks repeat with a period up to 6 bp); from 0.5 the TSD is not used to reclassify |
| `TSD_superfamily` | DNA elements only: superfamily suggested by the TSD alone (low confidence; the class is not changed): `DNA/TcMar` (TA; any TcMar-* but Tc4), `DNA/PIF-Harbinger|DNA/PIF-ISL2EU` (AT), `DNA/PIF-Harbinger|DNA/PIF-ISL2EU|DNA/TcMar-Tc4` (3 bp TWA), `DNA/TcMar-Tc4` (other 3 bp TNA: Tc4 and Tc5), `DNA/hAT` (8 bp; any hAT-*), `DNA/PiggyBac|DNA/Kolobok` (TTAA); empty for other TSDs, for targets in short tandem repeats and for flagged motifs |
| `TSD_flag` | `homopolymer` or `microsatellite` when the TSD motif is one (not a duplication; not used by the rules); empty otherwise |
| `partner` | Element of the run whose termini this one shares |
| `partner_type` | `NA_high` (non-autonomous, `-NA` class), `NA_low` (same, low termini identity), `solo_LTR`, `internal_deletion` |
| `partner_ident` | Identity over the partner's terminal repeat (TIR or LTR; 60 bp without one), the lower of the two termini |

## Tandem masking

Long tandem arrays (satellites, centromeres) make FastGA extend huge alignments through them, and can dominate the alignment time. By default (`-N` turns it off), FasTAN finds the tandem arrays of each genome and those at least `-w` bp long (1 kb by default) are soft masked in the genome index, so FastGA starts no alignment inside them (alignments can still extend through them). Coordinates and sequences are unchanged: segments, alignments and annotations refer to the original genomes.

Short arrays are left unmasked because they add little alignment time, but are found inside some TEs: masking them all lost, in a test, a young Gypsy element with 51 bp tandem repeats in its LTRs.

In a test with the two haplotypes of gorilla chromosome 22 (T2T, 59 Mb, 36% in tandem arrays, 2 threads), FastGA took 632 s without masking, 20 s masking all the arrays (8,952 in one haplotype) and 21 s masking those of 1 kb or more (363, holding 95% of the arrays' length). svfind found 201 segments without masking; masking all arrays kept 176 of them, and masking arrays of 2 kb or more 186. The segments lost were at tandem arrays (likely array length differences). In a 25 Mb genome with 6% in tandem arrays, masking made no difference in time.

## Citation

Manuscript in preparation. Please cite this repository (with the version used) and the HMM libraries of the classifier, pantera_hmm_v2: doi:[10.5281/zenodo.24543291](https://doi.org/10.5281/zenodo.24543291).

The HMM libraries of the classifier, pantera_hmm_v2: doi:[10.5281/zenodo.24543291](https://doi.org/10.5281/zenodo.24543291) (all versions: doi:[10.5281/zenodo.24543290](https://doi.org/10.5281/zenodo.24543290)) (up to 1.4.1, the XGBoost classification model: doi:[10.5281/zenodo.22990589](https://doi.org/10.5281/zenodo.22990589))

## Acknowledgements

Thanks to Arian Smit and Robert Hubley (Dfam, RepeatMasker, RepeatModeler) for allowing us to use their curated peptide library in releases up to 1.4.1.
Thanks to Claude for helping with the development.

## Licence

MIT, see [LICENSE](LICENSE).













