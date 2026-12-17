# Change log

## Version 1.5.1

### v1.5.1 Improvements

- HMM databases are loaded into RAM once and shared by all workers; new `--low-ram` option reads them from file for each search instead
- CPUs per HMMER search are spread over all samples, databases and nodes (was always 4)
- `--protein` inputs are searched largest first, so a large sample doesn't run alone at the end while other CPUs sit idle
- Bar chart reports restored to a single drill-down chart per database (click a bar to open its next level)
- HTML reports load plotly.js from the report folder and work offline; removed the bundled plotly.js 2.0.0
- `--hmmer-tsv` completed: annotate existing HMMER `--domtblout` results or Cerberus hit tables without searching (EXPERIMENTAL)
- `--hmm ALL` uses every downloaded database, including KOFam_all
- `databases.tsv` synced with MetaCerberus (md5 checksums, updated VOG links, added NFixDB and MetHMMDB); Cerberus is now the source of the database list
- Database downloads are verified by md5 checksum and only replace existing files once complete
- Faster HMMER result filtering and annotation summaries
- Packaging moved from `setup.py` to `pyproject.toml`; Bioconda recipe updated
  - Requires Python >= 3.9, pyhmmer >= 0.12, pyrodigal >= 3, pyrodigal-gv >= 0.3, hydrampp >= 0.1.0
- Version defined once, in `cerberus_x.__version__`
- Added pytest test suite (`tests/`), including end-to-end runs (`pytest -m e2e`)
- Removed the `--uninstall` option and the global suppression of Python warnings

### v1.5.1 Bug Fixes

- **Fixed Prodigal single-genome training** (`--prodigal` without `--meta`): headers and line breaks were treated as sequence. Gene predictions from earlier versions in this mode should be re-run.
  - Genomes too short to train Prodigal fall back to metagenomic mode with a warning
- Fixed crashes with recent setuptools (`pkg_resources`) and pyhmmer >= 0.12
- Fixed `--cpus` below 4 crashing
- Fixed `--chunker` and `--grouped`
- Fixed `--chunker` giving different E-values and more hits than an unchunked run: each chunk's E-values were computed for that chunk's protein count instead of the sample's, which also changed what passed `--evalue`
- Fixed database list download, version check and `--update`
- Fixed HMMER filtering matching database IDs as substrings or regex patterns
- Fixed HMMER results being emptied when the output path contained "KEGG"
- Best hits and top-5 hits are now ranked the same way: lowest e-value first, with bit score as a tie-breaker (top-5 files were ranked by e-value text)
- Fixed count tables: `lvlN: nan` entries, inflated Function counts and `ID Count`, and samples with the same file name overwriting each other
- Fixed "Protein Count (>Min Score)" leaving out proteins with exactly one hit
- Fixed annotation summaries: file names, shifted columns, `ORF_length-aa` and alignment lengths, and proteins matched by line order instead of ID
  - Renamed columns `product_start`, `product_end`, `product_length` to `hit_start`, `hit_end`, `hit_length-aa` (HMM alignment coordinates on the protein)
- Fixed lookup warnings being overwritten between databases (now `lookup_<DB>.err`)
- Fixed HTML report: missing logo, bar charts never created, wrong top-5 files or crash for samples without hits, unrelated `.gff` files used
- Fixed `final/fasta/<sample>.fna` and `.ffn` not being written
- Fixed failed trimming/decontamination being marked complete; it now warns and continues with the input reads
- Fixed assembly statistics crashing when `countAssembly.py` fails or is missing
- Fixed FASTQ conversion of headers without a description and repeated read names
- Fixed `--remove-n-repeats` creating empty contigs
- Fixed contig/read statistics (Metaome Stats: N50, GC, contig lengths) only being computed with `--remove-n-repeats`; they now run for every FASTA and FASTQ sample, in parallel with gene calling
- Fixed external tools (fastp, porechop, FastQC, FLASH, FragGeneScanRs) failing on paths with spaces; commands no longer go through a shell
- Fixed Phanotate GFF output always being empty
- Fixed FragGeneScanRs running in complete-genome mode on reads
- Fixed race conditions writing count tables for several databases at once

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
