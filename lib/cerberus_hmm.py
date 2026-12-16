# -*- coding: utf-8 -*-

"""cerberus_hmm.py Module to find FOAM annotations using Hidden Markov Models
Uses HMMER hmmsearch
"""

import os
import re
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import psutil
import pyhmmer
import hydraMPP


PATHDB = str(Path(__file__).parent / "DB")


def loadHMMs(db_path, hmm_list:list):
    db_path = Path(db_path)
    # HMM Databases
    DB_HMM = dict()

    # Clean hmm_list
    b_all = False
    hmm_list = [item.strip(',') for item in hmm_list]
    if any( item in hmm_list for item in ["ALL", "All", "all"] ):
        b_all = True
        hmm_list = [item for item in hmm_list if item not in ["ALL", "All", "all"]]

    # the list downloaded to db_path (may list newer databases), else the one included with Cerberus
    db_list = Path(db_path, "databases.tsv")
    if not db_list.exists():
        db_list = Path(PATHDB, "databases.tsv")
    if db_list.exists():
        with db_list.open() as reader:
            header = reader.readline().split()
            for line in reader:
                name,filename,urlpath,md5 = line.split()[0:4]
                if ".hmm" in Path(filename).suffixes:
                    if name == "KOFam":
                        name = Path(filename).with_suffix('').stem
                    DB_HMM[name] = Path(db_path, filename)
                    # ALL: every downloaded database (KOFam_all covers the KOFam subsets)
                    if b_all and DB_HMM[name].exists() and name not in ("KOFam_prokaryote", "KOFam_eukaryote"):
                        hmm_list += [name]

    hmm_list = set(hmm_list)
    dbHMM = dict()
    for hmm in hmm_list:
        if hmm in DB_HMM:
            if DB_HMM[hmm].exists():
                if Path(DB_HMM[hmm]).name.startswith("KOFam"):
                    dbHMM[f"{hmm}_KEGG"] = DB_HMM[hmm]
                    dbHMM[f"{hmm}_FOAM"] = DB_HMM[hmm]
                else:
                    dbHMM[hmm] = DB_HMM[hmm]
            else:
                print(f"ERROR: Cannot use '{hmm}', please download it using 'cerberus.py --download {hmm}'")
        else:
            dbpath = Path(hmm)
            while Path(hmm).suffixes:
                hmm = Path(hmm).with_suffix('')
            if dbpath.exists() and Path(hmm).with_suffix('.tsv').exists():
                dbname = Path(dbpath).with_suffix('').stem
                dbHMM[dbname] = dbpath
                print("Loading custom HMM:", dbname, dbpath)
            else:
                print("Unable to load custom database:", hmm)
    return dbHMM


## Databases held in RAM
# preload_hmms() is called before HydraMPP starts, so the worker processes it forks share
# these HMMs instead of each one decompressing and parsing the database again. Any search
# without a preloaded copy (--low-ram, not enough memory, a worker started with "spawn")
# reads the HMMs from the file instead.
HMM_CACHE = dict() # str(path) -> list of pyhmmer HMMs

# Parsed HMMs take 2-4x the size of the .hmm.gz in RAM (measured: COG 2.1x, VOG 3.9x)
RAM_PER_GZ_BYTE = 4
RAM_FRACTION = 0.8 # of the available memory, at most, for preloaded databases


def preload_hmms(hmm_paths, threads:int=1, available:int=None) -> dict:
    """Load HMM databases into HMM_CACHE, smallest first, while their estimated size fits in
    RAM_FRACTION of the available memory; the rest are left to be read from file.
    Several databases are parsed at once with `threads` threads.
    Returns {path: list of HMMs} of the databases loaded."""
    paths = sorted({str(path) for path in hmm_paths if str(path) not in HMM_CACHE}, key=lambda path: os.path.getsize(path))
    if available is None:
        available = psutil.virtual_memory().available
    budget = available * RAM_FRACTION
    to_load = []
    for path in paths:
        estimate = os.path.getsize(path) * RAM_PER_GZ_BYTE
        if estimate > budget:
            break
        budget -= estimate
        to_load.append(path)
    skipped = paths[len(to_load):]
    if skipped:
        print(f"WARNING: not enough free memory to load every database into RAM, these will be read from file for each search instead:",
              ', '.join(Path(path).name for path in skipped))
    if not to_load:
        return dict()

    def load(path):
        with pyhmmer.plan7.HMMFile(path) as reader:
            return path, list(reader)
    start = time.time()
    with ThreadPoolExecutor(max(1, min(threads, len(to_load)))) as pool:
        loaded = dict(pool.map(load, to_load))
    HMM_CACHE.update(loaded)
    print(f"Loaded {len(loaded)} database{'s' if len(loaded) > 1 else ''} into RAM ({sum(map(len, loaded.values()))} HMMs) in {time.time()-start:.0f} seconds")
    return loaded


MIN_SEARCH_THREADS = 4
def search_threads(total_cpus:int, max_node_cpus:int, searches:int) -> int:
    """CPUs for each hmmsearch job: spread all CPUs over the searches, at least 4 per job.

    Benchmarks (pyhmmer 0.12, 6-core/12-thread laptop): how the CPUs are split between equal
    jobs barely matters (12 jobs x 1 thread to 1 x 12 within 10%), so with few searches the
    CPUs are spread out to not leave any idle. But searches differ a lot in size (sample size
    x database size), and one-thread jobs leave the largest ones running alone at the end:
    5 genomes x 4 databases took 1242 s with 1 thread per job and 821 s with 4. A job can't
    use more CPUs than one node has.
    """
    spread = -(-total_cpus // max(1, searches))
    return max(1, min(max_node_cpus, max(MIN_SEARCH_THREADS, spread)))


## HMMER Search
@hydraMPP.remote
def searchHMM(amino:Path, evalue:float, minscore:int, hmm:Path, outfile:Path, CPUs:int=4, replace=False, Z:int=None):
    '''
    amino (Path): Path to the amino acid file
    evalue (float): the evalue cutoff for filtering
    minscore (int): the minimum score for filtering
    hmm (Path): Path to the hmm file for hmmsearch
    outfile (Path): Path for the output file
    CPUS (int)=4: optional number of CPUs
    replace (Boolean)=False: Flag to replace files. If set to True will replace output files if they exist already
    Z (int)=None: number of sequences E-values are computed for. HMMER defaults to the number of
        sequences in amino, so a chunk of a sample needs the sample's total for its E-values
        (and the evalue cutoff) to match an unchunked search. Bit scores don't depend on it.
    '''

    if not replace and outfile.exists():
        return outfile

    outfile.parent.mkdir(parents=True, exist_ok=True)
    tmpfile = outfile.with_suffix('.tmp')

    # HMMER (requires pyhmmer >= 0.12, where names are str)
    alphabet = pyhmmer.easel.Alphabet.amino()
    with pyhmmer.easel.SequenceFile(amino, digital=True, alphabet=alphabet) as seq_reader:
        targets = seq_reader.read_block()
    hmms = HMM_CACHE.get(str(hmm))
    hmm_reader = None
    if hmms is None: # not preloaded, read the HMMs from the file during the search
        hmms = hmm_reader = pyhmmer.plan7.HMMFile(hmm)
    try:
        with open(tmpfile, 'wt') as hmm_writer:
            # one TopHits per HMM query
            options = dict(E=evalue, cpus=CPUs)
            if Z is not None:
                options['Z'] = Z
            for top_hits in pyhmmer.hmmer.hmmsearch(hmms, targets, **options):
                query_name = top_hits.query.name
                for hit in top_hits:
                    for domain in hit.domains.included:
                        if domain.score < minscore:
                            continue
                        align = domain.alignment
                        print(hit.name, query_name, f'{hit.evalue:.1E}', f"{domain.score:.1f}", hit.length,
                            align.target_from, align.target_to,
                            sep='\t', file=hmm_writer)
    finally:
        if hmm_reader is not None:
            hmm_reader.close()
    tmpfile.rename(outfile)

    return outfile


## Import HMMER results (--hmmer-tsv)
def _parse_cerberus_row(line:str):
    '''A row of Cerberus' own hit table: target, query, e-value, score, length, start, end'''
    fields = line.rstrip('\r\n').split('\t')
    if len(fields) < 7:
        return None
    try:
        return fields[0], fields[1], float(fields[2]), float(fields[3]), int(fields[4]), int(fields[5]), int(fields[6])
    except ValueError:
        return None


def _parse_domtblout_row(line:str, hmmscan:bool):
    '''A row of HMMER --domtblout. hmmsearch: target=sequence, query=HMM; hmmscan: the reverse.'''
    fields = line.split(maxsplit=22)
    if len(fields) < 22:
        return None
    try:
        seq, seq_len, hmm = fields[0], int(fields[2]), fields[3]
        if hmmscan:
            seq, seq_len, hmm = fields[3], int(fields[5]), fields[0]
        # full sequence E-value, domain score, alignment coordinates on the sequence
        return seq, hmm, float(fields[6]), float(fields[13]), seq_len, int(fields[17]), int(fields[18])
    except ValueError:
        return None


@hydraMPP.remote
def convertHMMER(hmmer_tsv:Path, outfile:Path, evalue:float, minscore:float):
    '''Convert HMMER results to Cerberus' hit table (the format written by searchHMM),
    keeping hits with E-value <= evalue and domain score >= minscore.
    Accepts hmmsearch/hmmscan --domtblout output, or a Cerberus hit table.
    Returns outfile, or None if the file format is not recognised.'''
    hmmer_tsv, outfile = Path(hmmer_tsv), Path(outfile)
    outfile.parent.mkdir(parents=True, exist_ok=True)

    # The program name is in the trailing comments of HMMER tables (assume hmmsearch, as Cerberus runs)
    hmmscan = False
    with open(hmmer_tsv) as reader:
        for line in reader:
            match = re.match(r"#\s*Program:\s*(\S+)", line)
            if match:
                hmmscan = match.group(1) == "hmmscan"

    tmpfile = outfile.with_suffix('.tmp')
    parsed, unknown = 0, 0
    with open(hmmer_tsv) as reader, tmpfile.open('w') as writer:
        for line in reader:
            if line.startswith('#') or not line.strip() or line.startswith("target\t"):
                continue
            row = _parse_cerberus_row(line) if '\t' in line else None
            if row is None:
                row = _parse_domtblout_row(line, hmmscan)
            if row is None:
                unknown += 1
                continue
            parsed += 1
            target, query, e_value, score, length, start, end = row
            if e_value > evalue or score < minscore:
                continue
            print(target, query, f'{e_value:.1E}', f"{score:.1f}", length, start, end, sep='\t', file=writer)

    if unknown and not parsed:
        tmpfile.unlink()
        print(f"ERROR: '{hmmer_tsv}' is not a recognised HMMER table. Use hmmsearch/hmmscan --domtblout output "
              "(--tblout has no alignment coordinates) or a Cerberus hit table.")
        return None
    if unknown:
        print(f"WARNING: skipped {unknown} unrecognised lines in '{hmmer_tsv}'")
    tmpfile.replace(outfile)
    return outfile


def load_lookup_ids(lookup_tsv:Path) -> set:
    '''Return the set of IDs in the 'ID' column of a lookup table.'''
    with open(lookup_tsv) as reader:
        cols = reader.readline().rstrip('\r\n').split('\t')
        i = cols.index('ID')
        ids = set()
        for line in reader:
            line = line.rstrip('\r\n').split('\t')
            if len(line) > i:
                ids.add(line[i])
    return ids


# Filter HMM results
@hydraMPP.remote
def filterHMM(hmm_tsv:Path, outfile:Path, dbpath:Path, replace:bool=True):
    hmm_tsv, outfile, dbpath = Path(hmm_tsv), Path(outfile), Path(dbpath)
    if not replace and outfile.exists():
        return outfile

    outfile.parent.mkdir(parents=True, exist_ok=True)
    tmpfile = outfile.with_suffix('.tmp')

    for i in range(1, len(dbpath.suffixes)):
        dbpath = Path(dbpath.with_suffix(''))
    dbLookup = dbpath.with_suffix('.tsv')
    match = re.search(r"^KOFam_[a-z]+_([A-Z]+)", hmm_tsv.name)
    if match:
        dbLookup = dbpath.with_name(f'{match.group(1)}.tsv')
    lookup_ids = load_lookup_ids(dbLookup)

    BH_target = dict()
    logfile = outfile.with_suffix('.log')
    with hmm_tsv.open() as reader, logfile.open('w') as logger:
        for i,line in enumerate(reader, 1):
            line = line.split('\t')
            try:
                target = line[0]
                query = line[1]
                e_value = float(line[2])
                score = float(line[3])
                length = int(line[4])
                start = int(line[5])
                end = int(line[6])
            except:
                print("Failed to read line:", i, hmm_tsv, file=logger)
                continue
            # Check if Query is in the Database
            if query not in lookup_ids:
                continue
            
            # Count Proper Hits
            # 1) Overlapping: Count best hit (lowest e-value, then highest score as a tie-breaker)
            # 2) Unique: Count both
            if target not in BH_target:
                BH_target[target] = [(query, e_value, score, length, start, end)]
            else: # More than one match/target
                #keys = list(BH_target[target].keys())
                item = (query, e_value, score, length, start, end)
                add = False
                overlap = False
                for c,match in enumerate(BH_target[target]):
                    # Check for overlap
                    if start <= match[5] and end >= match[4]:
                        overlap_len = min(end, match[5]) - max(start, match[4])
                        if overlap_len > 10:
                            overlap = True
                            # Equal Score
                            if e_value == match[1] and score == match[2]:
                                add = True
                            # Winner takes all
                            elif e_value < match[1]:
                                BH_target[target][c] = item
                            elif e_value == match[1]:
                                if score > match[2]:
                                    BH_target[target][c] = item
                if add or not overlap:
                    # Equal score OR Dual domain
                    BH_target[target] += [item]
            # next line
            continue
    # Write filtered overlaps to file
    with tmpfile.open('w') as writer:
        print("target", "query", "e-value", "score", "length", "start", "end", sep='\t', file=writer)
        for target in sorted(BH_target):
            for match in set(BH_target[target]):
                query, e_value, score, length, start, end = match
                print(target, query, e_value, score, length, start, end, sep='\t', file=writer)
    tmpfile.rename(outfile)

    return outfile
