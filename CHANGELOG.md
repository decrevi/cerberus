# Change log

## Version 1.5.1

### v1.5.1 Improvements

- Package data (style sheet, plotly, FragGeneScanRs) located relative to the module instead of via importlib_resources
- `databases.tsv` synced with MetaCerberus: md5 checksums, updated VOG links, added NFixDB and MetHMMDB
  - Cerberus is now the source of the database list (downloaded from raw-lab/cerberus)
- Added pytest test suite (`tests/`), including end-to-end runs through HydraMPP (`pytest -m e2e`)
- Packaging moved from `setup.py` to `pyproject.toml`
  - Requires pyhmmer >= 0.12, pyrodigal >= 3, pyrodigal-gv >= 0.3, hydrampp >= 0.1.0
  - Requires Python >= 3.9; setuptools is no longer a runtime dependency
- Simplified `searchHMM` for the pyhmmer 0.12 API
- Faster HMMER result filtering: database IDs are looked up in a set instead of regex-searching the whole lookup table for every hit
- Bioconda recipe (`src/meta.yaml`) updated for the new packaging and dependency pins
- `--hmmer-tsv` completed: annotate existing HMMER results without searching (EXPERIMENTAL)
  - accepts `hmmsearch`/`hmmscan` `--domtblout` files and Cerberus hit tables, filtered by `--evalue` and `--minscore`
  - a protein FASTA with the same name next to the table (`X.faa` + `X.tsv`) is used for protein statistics and the annotated FASTA
- Database downloads are verified against their md5 checksum and only replace existing files once complete
- `--hmm ALL` uses every downloaded database, including KOFam_all
- Removed the `--uninstall` option (`pip uninstall` removes the installed files; databases elsewhere can be deleted directly)
- Removed the global suppression of Python warnings
- Version defined once, in `cerberus_x.__version__` (read dynamically by `pyproject.toml` and `cerberus.py`)
- The online database list is only used if it has md5 checksums; otherwise a valid local list, or the list included with Cerberus, is used. `--hmm` recognises databases from the list in `--db-path`
- Bar chart reports restored to a single drill-down chart per database: click a bar to open its next level, with a path to go back up and a choice of how many bars to show
  - replaces one pre-rendered figure per tree node (e.g. 367 figures and 3.4 MB for one genome with COG, now ~250 KB) and works offline with the bundled plotly.js
  - counts are per branch (a level name under two parents is counted separately in each), and empty levels in the middle of a path show as `(no L<n>)`
- HTML reports (bar charts, sunburst, PCA, stats) load plotly.js from the report folder, so they work offline
  - it is the copy included with the installed plotly package, matching the figures it creates; the bundled plotly.js 2.0.0 was removed
  - previously each figure added a script tag loading plotly.js from the internet, and the local copy was referenced from the wrong folder

### v1.5.1 Bug Fixes

- **Fixed Prodigal single-genome training** (`--prodigal` without `--meta`): training was given the raw FASTA text, so headers and line breaks were treated as sequence, shifting the reading frame. Gene predictions from earlier versions in this mode may be inaccurate and should be re-run.
  - Genomes shorter than 20 kb, too short to train Prodigal, now fall back to metagenomic mode with a warning instead of failing
- Fixed crash on startup with recent setuptools, which no longer provides `pkg_resources`
- Fixed crash in HMMER search with pyhmmer >= 0.12 (names changed from `bytes` to `str`)
- Fixed database list download, which had been disabled
- Fixed version check flagging every installed database as out of date (bundled list had dates instead of md5 checksums)
- Fixed missing logo in HTML reports
- Fixed HMMER filtering matching database IDs as substrings or regex patterns (e.g. `COG000` matched `COG0001`; IDs containing `(`, `+`, `.` could be dropped)
- Fixed top-5 hits (`top_5.tsv`) not being the 5 best hits: they were ranked by e-value text instead of score
- Fixed `lvlN: nan` entries in count tables when a lookup row has empty levels
- Fixed Function counts in count tables being multiplied by the number of lookup rows for an ID (e.g. a KEGG KO listed in several pathways); this also inflated the `ID Count` statistic
- Fixed "Protein Count (>Min Score)" leaving out proteins with exactly one hit above the minimum score
- Fixed per-database annotation summary file names (`annotation_summary_<DB>..tsv` → `annotation_summary_<DB>.tsv`)
- Fixed lookup warnings being overwritten between databases (now `lookup_<DB>.err`)
- Fixed a race on the shared `complete` marker when count tables for several databases were written at once
- Fixed crash with `--cpus` below 4 (HMMER jobs always requested 4 CPUs)
- Fixed `--chunker` crashing, and searching the whole input once per chunk instead of each chunk
- Fixed `--grouped`, which enabled the chunker and crashed
  - the grouped protein file is no longer appended to on every re-run
  - samples are no longer searched before every sample has finished gene calling
  - samples without hits now get their annotation files
- Fixed HMMER results being emptied when the output path contained "KEGG" (KEGG/FOAM pairing is now decided by database name)
- Fixed merged count tables losing a sample when two inputs had the same file name (e.g. `--protein X.faa --prodigal X.fna`); prefixes are now also removed from `prodigalgv_` and `phanotate_` sample names
- Fixed report copying another sample's top-5 files, or crashing, when a sample had no hits
- Fixed `final/fasta/<sample>.fna` and `.ffn` not being written
- Fixed chunker re-using stale chunk files left from an earlier run
- Fixed `--update` without database names doing nothing (it now updates all out-of-date databases), and `--update` deleting the old files before the new download succeeded
- Fixed bar charts never being created in the HTML report
- Fixed failed trimming/decontamination being marked complete with a missing output; the step now warns, continues with the input reads, and is retried on resume
- Fixed assembly statistics crashing when `countAssembly.py` fails or is missing
- Fixed FASTQ conversion crashing on read headers without a description, and repeated read names colliding after the second copy
- Fixed `--remove-n-repeats` creating empty contigs when a sequence starts or ends with N's
- Fixed Phanotate GFF output always being empty
- Fixed FragGeneScanRs running in complete-genome mode (`-w 1`) on reads; reads now use `-w 0` with the sequencing error model
- Fixed the report using an unrelated `.gff` file from the protein file's folder
- Fixed the per-database annotation summaries (`annotation_summary_<DB>.tsv`) having shifted columns from `ORF_length-aa` onwards
- Fixed `ORF_length-aa` counting the stop codon for Prodigal proteins, and the alignment length being one short (alignment coordinates are inclusive)
- Renamed the annotation summary columns `product_start`, `product_end`, `product_length` to `hit_start`, `hit_end`, `hit_length-aa`: they are the HMM alignment coordinates on the protein, not related to the `product` column (GFF attributes renamed to match)
- Fixed ORF coordinates and GFF annotations being matched to proteins by line order instead of by ID
- Fixed GFF/GenBank creation failing for Phanotate (phase `.`), GFF3 attributes not being escaped (e.g. commas in product names), wrong `product_*` attribute values, and the `.gtf` file not using GTF attributes

## Version 1.5.0

Major re-write of infrastructure

### New Features

-Pipeline rework to make more modular

### Bug Fixes

-Pyhmmer update fix
-Resume fixes

## Version 1.4.1

### v1.4.1 New Features

- Implemented update feature to check version and corrupted downloads
- Added resume feature to more steps

### v1.4.1 Improvements

- Code refactoring to be easily incorporated into other pipelines
- Added PCA to MPP for efficiency
- Better chunker library

### v1.4.1 Bug Fixes

- Fixed load HMM parsing from command line
  - commas were causing issues
- Fixed hmmsearch bug not always detecting fasta alphabet correctly
  - assume amino
- fixed bug with pyhmmer update

## Version 1.4.0

### v1.4.0 New Features

- Replaced Ray with HydraMPP
  - Reduced number of dependencies making install easier

### v1.4.0 Improvements

- Removed a redundant hmm search when using KOFam
- Organized output files

### v1.4.0 Bug Fixes

- Fixed resume feature for hmm step
- Fixed counting conflict between parser and filter steps

## Version 1.3.2

### v1.3.2 Bug Fixes

- Fixed Ray dependency issue for MetaCerberus-lite, or when Ray is not available.

## Version 1.3.1

Changing name from MetaCerberus to Cerberus to avoid confusion, Cerberus is not just for metagenomic data.

### New Features

-Implemented PyHMMER
-Implemented Pyrodigal
-Implemented Pyrodigal-gv
-Added ORF start and end to output summary files
-Improved speed in creating final GFF files
-Fixed dependency checking for lite version
-Made N removal optional
-Improved Genbank output

### Bug Fixes

-Fixed prodigal-gv GFF
-Fixed some Phanotate bugs
-Fixed bug with --protein option
-Fixed crash when GFF is not present
-Other minor bug fixes

## Version 1.3.0

### New Features

-Custom download location for databases
-Ability to download individual databases
-Update downloaded databases (currently re-downloads the database)
-List available databases
-Custom database support
  -HMM file with .hmm extension (also supports .hmm.gz)
  -A TSV file is also required with minimum columns: ID, Function
  -The ID field must match the NAME field of the HMM file, one row per HMM entry
-Output files
  -reworked output directories to separate graphs/stats from annotation files
  -Final folder with annotation summary and files in GTF, genbank, GFF, .FAA, .FNA, .FFN
-Other improvements
  -Performance improvements
  -Improved some error handling and reporting

### Bug Fixes

-Multi-domain in summary files
  -Individual database summary files contain a line per match found
  -The combined summary file lists only the best match based on e-value
-Slurm on cluster with multiple nodes now working
-Filtering algorithm fix (on rare circumstances it would enter an infinite loop)
