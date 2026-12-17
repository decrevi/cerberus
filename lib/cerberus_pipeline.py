# -*- coding: utf-8 -*-

"""pipeline.py Cerberus module for processing the main pipeline jobs.
"""


import os
import shutil
import subprocess
import urllib.request as request
from pathlib import Path
import time
import hydraMPP as hydra

from cerberus_x import (
	cerberus_setup,
	cerberus_qc, cerberus_merge, cerberus_trim, cerberus_decon, cerberus_formatFasta, cerberus_metastats,
	cerberus_genecall, cerberus_hmm, cerberus_parser,
	cerberus_prostats, cerberus_visual, cerberus_report, Chunker
)


# known file extensions
FILES_FASTQ = ['.fastq', '.fq']#, '.fastq.gz', '.fq.gz']
FILES_FASTA = [".fasta", ".fa", ".fna", ".ffn"]
FILES_AMINO = [".faa"]

# step names
STEP = {
    1:"step_01-loadFiles",
    2:"step_02-QC",
    3:"step_03-trim",
    4:"step_04-decontaminate",    
    5:"step_05-format",
    6:"step_06-metaomeQC",
    7:"step_07-geneCall",
    8:"step_08-hmmer",
    9:"step_09-parse",
    10:"step_10-visualizeData"}


def set_add(to_set:set, item, msg:str):
    if item not in to_set:
        to_set.add(item)
        print('\n', msg, '\n', sep='')
    return to_set

def logTime(dirout, host, funcName, path, timed):
    now = time.localtime()
    now = f"{now[3]:2}:{now[4]:2}:{now[5]:2}"
    with open(f'{dirout}/time.tsv', 'a+') as outTime:
        print(host, now, timed, funcName, path, file=outTime, sep='\t')
    return


# KOFam databases are loaded twice (see cerberus_hmm.loadHMMs): '<name>_KEGG' and
# '<name>_FOAM' share one HMM file but use different lookup tables. The HMMs are
# searched once, under the KEGG name, and the results filtered with both tables.
def foam_twin(hmm:str, dbHMM:dict):
    '''Return the '<name>_FOAM' database paired with a '<name>_KEGG' one, else None.'''
    if hmm.endswith("_KEGG"):
        foam = hmm.removesuffix("_KEGG") + "_FOAM"
        if foam in dbHMM:
            return foam
    return None

def is_foam_twin(hmm:str, dbHMM:dict):
    '''True for a '<name>_FOAM' database whose '<name>_KEGG' twin is also loaded.'''
    return hmm.endswith("_FOAM") and hmm.removesuffix("_FOAM") + "_KEGG" in dbHMM


def largest_first(files:dict) -> dict:
	'''{key: path} sorted by file size, largest first.

	HydraMPP starts jobs in the order they are submitted, so submitting the largest
	samples first lets the smaller ones fill the other CPUs while they run, instead of
	a large sample running alone at the end (5 proteomes x 4 databases: 784 s largest
	first, 879 s smallest first).
	'''
	return dict(sorted(files.items(), key=lambda item: os.path.getsize(item[1]), reverse=True))


def concat_files(parts:list, outfile:Path):
    '''Concatenate files (sorted by name) into outfile, written atomically.'''
    outfile.parent.mkdir(parents=True, exist_ok=True)
    tmpfile = outfile.with_suffix('.tmp')
    with tmpfile.open('wb') as writer:
        for part in sorted(parts):
            with open(part, 'rb') as reader:
                shutil.copyfileobj(reader, writer)
    tmpfile.replace(outfile)
    return outfile


def split_grouped_hits(parts:list, groupIndex:dict, outfiles:dict):
    '''Split hmmsearch results of the grouped protein file back into one file per sample.
    groupIndex maps protein name -> sample, outfiles maps sample -> output path.
    Every sample gets a file, even if it had no hits.'''
    writers = dict()
    try:
        for sample,outfile in outfiles.items():
            outfile.parent.mkdir(parents=True, exist_ok=True)
            writers[sample] = outfile.open('w')
        for part in sorted(parts):
            with open(part) as reader:
                for line in reader:
                    writers[groupIndex[line.split('\t', 1)[0]]].write(line)
    finally:
        for writer in writers.values():
            writer.close()
    return outfiles


# Sample keys are '<gene caller>_<file name>'; the merged tables drop the prefix
SAMPLE_PREFIXES = ("FragGeneScan_", "prodigalgv_", "prodigal_", "phanotate_", "Protein_", "HMMER_")

def sample_names(keys) -> dict:
    '''Map sample keys to display names without the gene-caller prefix.
    Keys whose short name would collide (e.g. prodigal_X and FragGeneScan_X) keep the full key.'''
    short = dict()
    for key in keys:
        short[key] = next((key.removeprefix(p) for p in SAMPLE_PREFIXES if key.startswith(p)), key)
    taken = [name for name in short.values()]
    return {key: name if taken.count(name) == 1 else key for key,name in short.items()}



def run_jobs(fastq, fasta, amino, rollup, config, outpath):
	# Main Pipeline
	pipeline = dict()
	step_curr = set()

	dbHMM = config['HMM']
	n_searched_samples = len(fastq) + len(fasta) + len(amino) # before --hmmer-tsv samples are added to amino

	outpath = Path(outpath)
	outpath.mkdir(parents=True, exist_ok=True)

	if "EXE_FGS" not in config:
		config["EXE_FGS"] = cerberus_setup.FGS()

	# Entry Point: Fastq
	if fastq:
		# Step 2 (check quality of fastq files)
		print("\nSTEP 2: Merging paired-end reads and checking quality of fastq files")
		# Merge Paired End Reads
		fastqPaired = dict()
		for ext in FILES_FASTQ:
			fastqPaired.update( {k:v for k,v in fastq.items() if "R1"+ext in v and v.replace("R1"+ext, "R2"+ext) in fastq.values() } )
		if len(fastqPaired) > 0 and not config['EXE_FLASH']:
			print('ERROR: FLASH is required for merging paired end FASTQ files.\nPlease install FLASH and edit the PATH variable or set the path in a config file')
			return None
		print("\nSTEP 3: Trimming fastq files")
		for key,value in fastqPaired.items():
			reverse = fastq.pop(key.replace("R1", "R2"))
			forward = fastq.pop(key)
			key = key.removesuffix("R1").rstrip('-_')
			# Check quality - paired end reads
			pipeline[cerberus_qc.checkQuality.remote([forward,reverse], config['EXE_FASTQC'],
				Path(outpath, STEP[2], key))] = key
			#TODO: quick fix, make parallel
			if not config['EXE_FASTP']:
				print("WARNING: Skipping paired end trimming, FASTP not found")
				r1 = value
				r2 = reverse
			else:
				r1,r2 = cerberus_trim.trimPairedRead([key, [value,reverse]], config, Path(outpath, STEP[3], key))
			value = cerberus_merge.mergePairedEnd([r1,r2], config, Path(outpath, STEP[3], key, "merged"))
			pipeline[hydra.put('trimSingleRead', value)] = key
		del fastqPaired # memory cleanup
		# Check quality - single end reads
		for key,value in fastq.items():
			pipeline[cerberus_qc.checkQuality.remote(value, config['EXE_FASTQC'], Path(outpath, STEP[2], key))] = key
		# Trim
		if config['NANOPORE'] and not config['EXE_PORECHOP']:
			print("WARNING: Skipping Nanopore trimming, PORECHOP not found")
			for key,value in fastq.items():
				pipeline[hydra.put("trimSingleRead", value)] = key
		elif not config['EXE_FASTP']:
			print("WARNING: Skipping single-end trimming, FASTP not found")
			for key,value in fastq.items():
				pipeline[hydra.put("trimSingleRead", value)] = key
		else:
			for key,value in fastq.items():
				pipeline[cerberus_trim.trimSingleRead.remote([key, value], config, Path(outpath, STEP[3], key))] = key

	# Step 5 Contig Entry Point
	# Only do this if a fasta file was given, not if fastq
	if fasta:# and "scaffold" in config:
		if config['REMOVE_N_REPEATS']:
			print("\nSTEP 5a: Removing N's from contig files")
			for key,value in fasta.items():
				pipeline[cerberus_formatFasta.removeN.remote(value, Path(outpath, STEP[5], key), config['REPLACE'])] = key
		else:
			for key,value in fasta.items():
				pipeline[hydra.put("reformat", value)] = key


	# Step 8 Protein Entry Point
	if amino:
		set_add(step_curr, 8, "STEP 8: HMMER Search")
		for key,value in amino.items():
			pipeline[hydra.put('findORF_', value)] = key

	# Grouped option: every sample reaches the findORF_ step once, wait for all of them.
	# (QC jobs share their sample's key, so count distinct keys.)
	groupORF = len(set(pipeline.values()))
	grouped_keys = set()
	grouped_faa = Path(outpath, 'grouped', 'grouped.faa')
	if config['GROUPED']:
		grouped_faa.parent.mkdir(parents=True, exist_ok=True)
		grouped_faa.unlink(missing_ok=True)

	# Step 8 HMMER results Entry Point (--hmmer-tsv): no search, convert the results and filter them
	# rollup: {key: {'tsv': HMMER table, 'faa': matching protein FASTA or None}}
	hmm_tsv = dict()
	hmm_tsvs = dict()
	if rollup:
		set_add(step_curr, 8.5, "STEP 8: Loading HMMER results")
		for key,value in rollup.items():
			amino[key] = value.get('faa') # optional, for protein stats and the annotated FASTA
			converted = Path(outpath, STEP[8], key, f"hmmer-{key}.tsv")
			if not config['REPLACE'] and converted.exists():
				pipeline[hydra.put("convertHMMER", str(converted))] = key
			else:
				pipeline[cerberus_hmm.convertHMMER.remote(value['tsv'], converted, config['EVALUE'], config['MINSCORE'])] = key

	NStats = dict()
	readStats = dict()

	groupIndex = dict()
	dictChunks = dict()
	hmmRollup = {}
	hmmCounts = {}

	# CPUs per hmmsearch job, spread over every search (samples x databases) on all nodes
	searched_dbs = [hmm for hmm in dbHMM if not is_foam_twin(hmm, dbHMM)]
	n_samples = 1 if config['GROUPED'] else n_searched_samples
	node_cpus = [node['num_cpus'] for node in hydra.nodes()]
	hmmer_cpus = cerberus_hmm.search_threads(sum(node_cpus), max(node_cpus), n_samples * len(searched_dbs))

	def schedule_filters(hmm, key):
		'''Queue filterHMM for one sample's hmmsearch results, and for the
		FOAM twin of a KOFam KEGG search (same HMMs, FOAM lookup table).'''
		tsv_out = Path(outpath, STEP[8], key, f"{hmm}-{key}.tsv")
		set_add(step_curr, 8.1, "STEP 8: Filtering HMMER results")
		tsv_filtered = Path(outpath, STEP[8], key, f"filtered-{hmm}.tsv")
		pipeline[cerberus_hmm.filterHMM.remote(tsv_out, tsv_filtered, dbHMM[hmm], config['REPLACE'])] = f"{hmm}/{key}"
		hmm_foam = foam_twin(hmm, dbHMM)
		if hmm_foam:
			tsv_out_foam = Path(outpath, STEP[8], key, f"{hmm_foam}-{key}.tsv")
			shutil.copyfile(tsv_out, tsv_out_foam)
			tsv_filtered_foam = Path(outpath, STEP[8], key, f"filtered-{hmm_foam}.tsv")
			pipeline[cerberus_hmm.filterHMM.remote(tsv_out_foam, tsv_filtered_foam, dbHMM[hmm_foam], config['REPLACE'])] = f"{hmm_foam}/{key}"
	while pipeline:
		ready,queue = hydra.wait(pipeline, timeout=1)
		if not ready:
			continue
		key = pipeline.pop(ready[0])
		s,func,value,_,delay,hostname = hydra.get(ready[0])
		logTime(outpath, hostname, func, key, delay)

		if func == "convertHMMER":
			if value is None:
				print("ERROR: skipping HMMER results that could not be read:", key)
				continue
			# same layout as searched results: one hit table per database, then filter
			for hmm in dbHMM:
				if is_foam_twin(hmm, dbHMM):
					continue # filtered with its KEGG twin, see schedule_filters()
				shutil.copyfile(value, Path(outpath, STEP[8], key, f"{hmm}-{key}.tsv"))
				schedule_filters(hmm, key)
		if func == "checkQuality":
			if value:
				name = key
				key = key.rstrip('_decon').rstrip('_trim')
				#os.makedirs(os.path.join(report_path, key), exist_ok=True)
				#shutil.copy(value, os.path.join(report_path, key, f"qc_{name}.html"))
		if func == "trimSingleRead":
			# Wait for Trimmed Reads
			fastq[key] = value
			pipeline[cerberus_qc.checkQuality.remote(value, config['EXE_FASTQC'], Path(outpath, STEP[3], key, "quality"))] = key+'_trim'
			if fastq and config['ILLUMINA']:
				if config['SKIP_DECON'] or not config['EXE_BBDUK']:
					if not config['EXE_BBDUK']:
						set_add(step_curr, "decon", "WARNING: Skipping decontamination, BBDUK not found")
					set_add(step_curr, 5.2, "STEP 5b: Reformating FASTQ files to FASTA format")
					pipeline[cerberus_formatFasta.reformat.remote(value, Path(outpath, STEP[5], key), config['REPLACE'])] = key
				else:
					set_add(step_curr, 4, "STEP 4: Decontaminating trimmed files")
					pipeline[cerberus_decon.deconSingleReads.remote([key, value], config, Path(outpath, STEP[4], key))] = key
			else:
				set_add(step_curr, 5.2, "STEP 5b: Reformating FASTQ files to FASTA format")
				pipeline[cerberus_formatFasta.reformat.remote(value, Path(outpath, STEP[5], key), config['REPLACE'])] = key
		if func.startswith("decon"):
			fastq[key] = value
			set_add(step_curr, 5.2, "STEP 5b: Reformating FASTQ files to FASTA format")
			pipeline[cerberus_qc.checkQuality.remote(value, config['EXE_FASTQC'], Path(outpath, STEP[4], key, "quality"))] = key+'_decon'
			pipeline[cerberus_formatFasta.reformat.remote(value, Path(outpath, STEP[5], key))] = key
		if func == "removeN" or func == "reformat":
			if func == "removeN":
				fasta[key] = value[0]
				if value[1]:
					NStats[key] = value[1]
			elif func == "reformat":
				fasta[key] = value
			set_add(step_curr, 6, "STEP 6: Metaome Stats")
			pipeline[cerberus_metastats.getReadStats.remote(fasta[key], config, Path(outpath, STEP[6], key))] = key
			set_add(step_curr, 7, "STEP 7: ORF Finder")
			if key.startswith("FragGeneScan_"):
				pipeline[cerberus_genecall.findORF_fgs.remote(fasta[key], config, Path(outpath, STEP[7], key), reads=key in fastq)] = key
			elif key.startswith("prodigalgv_"):
				pipeline[cerberus_genecall.findORF_prod.remote(fasta[key], config, Path(outpath, STEP[7], key), config['META'], True)] = key
			elif key.startswith("prodigal_"):
				pipeline[cerberus_genecall.findORF_prod.remote(fasta[key], config, Path(outpath, STEP[7], key), config['META'])] = key
			elif key.startswith("phanotate_"):
				pipeline[cerberus_genecall.findORF_phanotate.remote(fasta[key], config, Path(outpath, STEP[7], key), config['META'])] = key
		if func == "getReadStats":
			readStats[key] = value
		if func.startswith("findORF_"):
			orfs_found = True
			if not value:
				print("ERROR: error from ORF caller")
				orfs_found = False
			elif Path(value).stat().st_size == 0:
				print("WARNING: no ORFs found in:", key, value)
				orfs_found = False
			#TODO: Check for duplicate headers in amino acids
			#      This causes an issue with the GFF and summary files
			if config['GROUPED']:
				#TODO: Remove GROUPED option?
				groupORF -= 1
				if orfs_found:
					amino[key] = value
					grouped_keys.add(key)
					with grouped_faa.open('a') as writer, Path(value).open() as reader:
						for line in reader:
							writer.write(line)
							if line.startswith('>'):
								name = line[1:].rstrip().split()[0]
								if name in groupIndex:
									print("WARNING: Duplicate header:", name)
								groupIndex[name] = key
				if groupORF > 0 or not grouped_keys:
					continue #Continue until all ORFs are done
				value = grouped_faa
				key = "grouped"
			elif not orfs_found:
				continue
			set_add(step_curr, 8, "STEP 8: HMMER Search")
			amino[key] = value
			chunks = None
			if config['CHUNKER'] > 0:
				# n_proteins: E-values of each chunk are computed for the whole sample (searchHMM's Z)
				chunks,n_proteins = Chunker.create_chunks(value, Path(outpath, 'chunks', key), f"{config['CHUNKER']}M", '>', count=True)
			for hmm,hmm_path in dbHMM.items():
				if is_foam_twin(hmm, dbHMM):
					continue # searched with its KEGG twin, see schedule_filters()
				outfile = Path(outpath, STEP[8], key, f'{hmm}-{key}.tsv')
				if not config['REPLACE'] and outfile.exists():
					pipeline[hydra.put("searchHMM", str(outfile))] = f"{hmm}/{key}"
				elif chunks is None:
					pipeline[cerberus_hmm.searchHMM.options(num_cpus=hmmer_cpus).remote(
						value, config['EVALUE'], config['MINSCORE'], hmm_path, outfile, hmmer_cpus)] = f"{hmm}/{key}"
				else:
					for chunk in chunks:
						chunk_out = Path(outpath, STEP[8], key, "chunks", f"{hmm}-{Path(chunk).stem}.tsv")
						pipeline[cerberus_hmm.searchHMM.options(num_cpus=hmmer_cpus).remote(
							Path(chunk), config['EVALUE'], config['MINSCORE'], hmm_path, chunk_out, hmmer_cpus, Z=n_proteins)] = ("chunk", hmm, key, len(chunks))
		if func.startswith('searchHMM'):
			if value is None:
				print("Error with hmmsearch")
				continue
			if isinstance(key, tuple): # one chunk of a chunked search
				_,hmm,key,n_chunks = key
				parts = dictChunks.setdefault((hmm,key), [])
				parts.append(Path(value))
				if len(parts) < n_chunks:
					continue # wait for the rest of the chunks
				del dictChunks[(hmm,key)]
				if config['GROUPED']:
					# Split the grouped results back into each sample's own file
					samples = sorted(grouped_keys)
					split_grouped_hits(parts, groupIndex, {k:Path(outpath, STEP[8], k, f"{hmm}-{k}.tsv") for k in samples})
				else:
					samples = [key]
					concat_files(parts, Path(outpath, STEP[8], key, f"{hmm}-{key}.tsv"))
				if not config['KEEP']:
					for part in parts:
						part.unlink(missing_ok=True)
			else:
				hmm,key = key.split(sep='/', maxsplit=1)
				samples = [key]
			for k in samples:
				schedule_filters(hmm, k)
		if func.startswith('filterHMM'):
			hmm,key = key.split('/')
			set_add(step_curr, 9, "STEP 9: Parse HMMER results")
			pipeline[cerberus_parser.parseHmmer.remote(value, config, Path(outpath, STEP[9], key), hmm, dbHMM[hmm])] = key

			#TODO: This becomes a bottleneck with a large amount of samples. This begins when hmm/filtering ends, and becomes linear.. Large memory holding all the jobs in queue
			tsv_filtered = Path(outpath, STEP[8], key, "filtered.tsv")
			if key not in hmm_tsvs:
				hmm_tsvs[key] = dict()
				with tsv_filtered.open('w') as writer:
					print("target", "query", "e-value", "score", "length", "start", "end", "hmmDB", sep='\t', file=writer)
			if hmm not in hmm_tsvs[key]:
				hmm_tsvs[key][hmm] = value
			with tsv_filtered.open('a') as writer, open(value) as reader:
				reader.readline() # Skip header
				for line in reader:
					print(*line.rstrip('\n').split('\t'), hmm, sep='\t', file=writer)
			if len(hmm_tsvs[key]) == len(dbHMM):
				hmm_tsv[key] = tsv_filtered
				outfile = Path(outpath, STEP[9], key, f"top_5.tsv")
				pipeline[cerberus_parser.top5.remote(tsv_filtered, outfile)] = key
		if func.startswith('parseHmmer'):
			if not value:
				print("WARNING: no hmm results for:", key)
			if key not in hmmRollup:
				hmmRollup[key] = dict()
			hmmRollup[key].update(value)
			pipeline[cerberus_parser.createCountTables.remote(value, Path(outpath, STEP[9], key), config['REPLACE'])] = key
		if func.startswith('createCountTables'):
			if key not in hmmCounts:
				hmmCounts[key] = dict()
			hmmCounts[key].update(value)

	# End main pipeline
	return fastq, fasta, amino, rollup, hmm_tsv, hmm_tsvs, hmmRollup, hmmCounts, readStats, NStats

def report(outpath, config, dbHMM, fasta, amino, hmm_tsv, hmm_tsvs, hmmRollup, hmmCounts, readStats, NStats):

	report_path = Path(outpath, STEP[10])
	final_path = Path(outpath, "final")

	# Copy report files from QC, Parser
	Path(final_path, "top-5").mkdir(parents=True, exist_ok=True)
	Path(final_path, "rollup").mkdir(parents=True, exist_ok=True)
	Path(final_path, "counts").mkdir(parents=True, exist_ok=True)
	Path(final_path, "gff").mkdir(parents=True, exist_ok=True)
	Path(final_path, "genbank").mkdir(parents=True, exist_ok=True)
	Path(final_path, "fasta").mkdir(parents=True, exist_ok=True)
	for key in hmm_tsvs.keys():
		Path(final_path, f"annotations-{key}").mkdir(parents=True, exist_ok=True)
		Path(report_path, key).mkdir(parents=True, exist_ok=True)
		parse_path = Path(outpath, STEP[9], key) # where parseHmmer and top5 write
		for src in parse_path.glob("top_5*.tsv"):
			dst = Path(final_path, "top-5", f"{key}-{src.name}")
			shutil.copy(src, dst)
		# Input contigs
		if fasta.get(key):
			shutil.copy(fasta[key], Path(final_path, "fasta", f"{key}.fna"))
		# Gene nucleotide sequences: FragGeneScanRs writes .ffn, prodigal writes .fna
		# next to proteins.faa (for --protein input only look for a matching .ffn)
		if amino.get(key):
			amino_path = Path(amino[key])
			called = amino_path.parent.parent.name == STEP[7]
			for genes in [amino_path.with_suffix(".ffn")] + ([amino_path.with_suffix(".fna")] if called else []):
				if genes.exists():
					shutil.copy(genes, Path(final_path, "fasta", f"{key}.ffn"))
					break

	# Write Stats
	jobStat = dict()
	print("Creating final reports and statistics\n")


	print("Protein stats")
	protStats = {}
	for key in hmm_tsvs.keys():
		# Protein statistics & annotation summary
		summary_tsv = Path(final_path, f"annotations-{key}", 'final_annotation_summary.tsv')
		jobStat[cerberus_prostats.getStats.remote(amino[key], hmm_tsvs[key], hmmCounts[key], config['MINSCORE'], dbHMM, summary_tsv, Path(final_path, "fasta", f"{key}.faa"))] = key
	while jobStat:
		ready,queue = hydra.wait(jobStat)
		key = jobStat.pop(ready[0])
		s,func,value,_,delay,hostname = hydra.get(ready[0])
		logTime(outpath, hostname, func, key, delay)
		protStats[key] = value

	print("Creating GFF and Genbank files")
	for key in hmm_tsvs.keys():
		# Create GFFs #TODO: Incorporate this into getStats (or separate all summary into new module)
		summary_tsv = Path(final_path, f"annotations-{key}", 'final_annotation_summary.tsv')
		# the gene caller's GFF (or a user's X.gff next to X.faa), same name as the proteins
		gff = [Path(amino[key]).with_suffix(".gff")] if amino.get(key) else []
		gff = [x for x in gff if x.exists()]
		out_gff = Path(final_path, "gff", f"{key}.gff")
		if len(gff) == 1 and fasta.get(key):
			out_genbank = Path(final_path, "genbank", f"{key}_template.gbk")
			jobStat[cerberus_report.write_datafiles.remote(gff[0], fasta[key], amino[key], summary_tsv, out_gff, out_genbank)] = key
		else: # no gene coordinates: annotations only
			cerberus_report.write_gff_summary(summary_tsv, fasta.get(key), out_gff)
	while jobStat:
		ready,queue = hydra.wait(jobStat)
		key = jobStat.pop(ready[0])
		s,func,value,_,delay,hostname = hydra.get(ready[0])
		logTime(outpath, hostname, func, key, delay)

	cerberus_report.write_Stats(report_path, readStats, protStats, NStats, config)
	del protStats

	# Write Roll-up Tables
	print("Creating Rollup Tables")
	for sample,tables in hmmCounts.items():
		os.makedirs(f"{report_path}/{sample}", exist_ok=True)
		for name,table in tables.items():
			cerberus_report.writeTables(table, f"{report_path}/{sample}/{name}")
	for sample,tables in hmmRollup.items():
		os.makedirs(f"{report_path}/{sample}", exist_ok=True)
		for name,table in tables.items():
			shutil.copy(table, Path(final_path, "rollup", f'rollup_{sample}-{name}.tsv'))

	# Counts Tables
	print("Mergeing Count Tables")
	dfCounts = dict()
	names = sample_names(hmm_tsv.keys())
	for dbname,dbpath in dbHMM.items():
		tsv_list = dict()
		for key in hmm_tsv.keys():
			table_path = Path(outpath, STEP[9], key, f'counts_{dbname}.tsv')
			if table_path.exists():
				tsv_list[names[key]] = table_path
		combined_path = Path(final_path, "counts", f'counts_{dbname}.tsv')
		cerberus_parser.merge_tsv(tsv_list, Path(combined_path))
		if combined_path.exists():
			dfCounts[dbname] = combined_path
		del(combined_path)

	# PCA output (HTML)
	pcaFigures = None
	if config['SKIP_PCA']:
		pass
	elif len(hmm_tsv) < 4:
		print("NOTE: PCA Tables created only when there are at least four sequence files.\n")
	else:
		print("PCA Analysis")
		pcaFigures = cerberus_visual.graphPCA.remote(dfCounts)
		ready,pending = hydra.wait([pcaFigures])
		s,func,value,_,delay,hostname = hydra.get(ready[0])
		logTime(outpath, hostname, func, "PCA", delay)
		pcaFigures = value
		Path(report_path, 'combined').mkdir(parents=True, exist_ok=True)
		cerberus_report.write_PCA(os.path.join(report_path, "combined"), pcaFigures)

	# Run post processing analysis in R
	if not [True for x in dfCounts if x.startswith("KOFam")]:
		print("NOTE: Pathview created only when KOFams are used since it uses KOs for its analysis.\n")
	elif len(hmm_tsv) < 4 or not config['CLASS']:
		print("NOTE: Pathview created only when there are at least four sequence files, and a class tsv file is specified with --class specifying the class for each input file.\n")
	else:
		print("\nSTEP 11: Post Analysis with GAGE and Pathview")
		outpathview = Path(report_path, 'pathview')
		outpathview.mkdir(exist_ok=True, parents=True)
		rscript = Path(outpathview, 'run_pathview.sh')

		# Check for internet
		try:
			#attempt to connect to Google
			request.urlopen('http://216.58.195.142', timeout=1)
			is_internet = True
		except:
			is_internet = False
		
		with rscript.open('w') as writer:
			writer.write(f"#!/bin/bash\n\n")
			for name,countpath in dfCounts.items():
				if not name.startswith("KOFam"):
					continue
				shutil.copy(countpath, Path(outpathview, f"{name}_counts.tsv"))
				shutil.copy(config['CLASS'], Path(outpathview, f"{name}_class.tsv"))
				writer.write(f"mkdir -p {name}\n")
				writer.write(f"cd {name}\n")
				writer.write(f"pathview-cerberus.R ../{name}_counts.tsv ../{name}_class.tsv\n")
				writer.write(f"cd ..\n")
				outcmd = Path(outpathview, name)
				outcmd.mkdir(parents=True, exist_ok=True)
				if is_internet:
					subprocess.run(['pathview-cerberus.R', countpath, config['CLASS']],
									cwd=outcmd,
									stdout=Path(outcmd, 'stdout.txt').open('w'),
									stderr=Path(outcmd, 'stderr.txt').open('w')
								)
		if not is_internet:
			print(f"GAGE and Pathview require internet access to run. Run the script '{rscript}'")

	# Figure outputs (HTML)
	print("Creating combined sunburst and bargraphs")
	figSunburst = {}
	for key,value in hmmCounts.items():
		figSunburst[key] = cerberus_visual.graphSunburst(value)

	jobCharts = dict()
	for key,value in hmmRollup.items():
		jobCharts[cerberus_visual.graphBarcharts.remote(value)] = key

	figCharts = {}
	while(jobCharts):
		ready,queue = hydra.wait(jobCharts)
		if ready:
			key = jobCharts.pop(ready[0])
			s,func,value,cpus,delay,hostname = hydra.get(ready[0])
			figCharts[key] = value
			logTime(outpath, hostname, func, key, delay)
	figSunburstTree = {key: cerberus_visual.graphSunburstTree(trees) for key,trees in figCharts.items()}

	cerberus_report.createReport(figSunburst, figCharts, Path(outpath, STEP[10]), figSunburstTree)

	return
