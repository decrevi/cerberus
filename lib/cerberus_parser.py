# -*- coding: utf-8 -*-
"""cerberus_parser.py Parses HMMER output
1) Get best hits
2) Save rollup file
3) Convert rollup file to table
"""

def warn(*args, **kwargs):
    pass
import warnings
warnings.warn = warn

import re
from pathlib import Path
import pandas as pd
import hydraMPP


@hydraMPP.remote
def top5(hmm_tsv:Path, outfile:Path):
    outfile = Path(outfile)
    outfile.parent.mkdir(parents=True, exist_ok=True)

    # best hit first: highest score, then lowest e-value
    def rank(match):
        return (-match[4], float(match[3]))

    # Calculate Best Hits, keeping the top 5 per target
    BH_top5 = {}
    with open(hmm_tsv, "r") as reader:
        reader.readline()
        for line in reader:
            line = line.rstrip('\r\n').split('\t')
            target = line[0]
            query = line[1]
            e_value = line[2]
            score = float(line[3])
            hmm = line[7]
            ec = '' #TODO: Match query to EC

            hits = BH_top5.setdefault(target, [])
            hits.append([target, query, ec, e_value, score, hmm])
            if len(hits) > 5:
                hits.sort(key=rank)
                hits.pop()

    # Save Top 5 hits tsv rollup
    with outfile.open('w') as writer:
        print("Target Name", "ID", "EC value", "E-Value (sequence)", "Score (domain)", "hmmDB", sep='\t', file=writer)
        for target in sorted(BH_top5.keys()):
            for line in sorted(BH_top5[target], key=rank):
                print(*line, sep='\t', file=writer)
    return outfile


@hydraMPP.remote
def parseHmmer(hmm_tsv, config, subdir, dbname, dbpath):
    path = Path(subdir)
    path.mkdir(exist_ok=True, parents=True)

    #done = path / "complete"
    #if not config['REPLACE'] and done.exists():
    #    print("AH CRAP!!!")
    #    rollup_files = dict()
    #    outfile = Path(path, f"HMMER_BH_{dbname}_rollup.tsv")
    #    if outfile.exists():
    #        rollup_files[name] = outfile
    #        return rollup_files
    #done.unlink(missing_ok=True)


    minscore = config["MINSCORE"]

    top5File = Path(path, f"top_5-{dbname}.tsv")


    # Calculate Best Hit
    BH_top5 = {}
    ID_counts = {}
    #"target", "query", "e-value", "score", "length", "start", "end"
    with open(hmm_tsv, "r") as reader:
        for line in reader:
            line = line.split('\t')
            try:
                target = line[0]
                query = line[1]
                e_value = line[2]
                line[3] = float(line[3])
                score = line[3]
                length = int(line[4])
                start = int(line[5])
                end = int(line[6])
            except:
                continue
            if score < minscore:            # Skip scores less than minscore
                continue

            # store top 5 per query
            if query not in BH_top5:
                BH_top5[query] = [line]
            elif len(BH_top5[query]) < 5:
                BH_top5[query].append(line)
            else:
                BH_top5[query].sort(key = lambda x: x[3], reverse=False)
                if score > float(BH_top5[query][0][3]):
                    BH_top5[query][0] = line

            # Create dictionary with found IDs and counts
            #IDs = [ID for ID in line[1].split(",")]
            #for ID in IDs:
            if query not in ID_counts:
                ID_counts[query] = 0
            ID_counts[query] += 1


    # Save Top 5 hits tsv rollup
    with top5File.open('w') as writer:
        print("Target Name", "ID", "EC value", "E-Value (sequence)", "Score (domain)", file=writer, sep='\t')
        for query in sorted(BH_top5.keys()):
            BH_top5[query].sort(key = lambda x: x[3], reverse=True)
            for line in BH_top5[query]:
                id = [i for i in line[1].split(',')]
                ec = []
                print(line[0], ','.join(id), ','.join(ec), line[2], line[3], file=writer, sep='\t')


    # Write rollup files to disk
    dbRollup = rollup(ID_counts, dbname, dbpath, path)
    rollup_files = dict()
    if len(dbRollup) > 1:
        outfile = Path(path, f"HMMER_BH_{dbname}_rollup.tsv")
        with open(outfile, 'w') as writer:
            for line in dbRollup:
                print(*line, sep='\t', file=writer)
        rollup_files[dbname] = outfile

    #done.touch()
    return rollup_files

######### Roll-Up #########
def rollup(COUNTS:dict, dbname:str, dbpath:Path, outpath:str):
    while(dbpath.suffixes):
        dbpath = Path(dbpath.with_suffix(''))
    dbpath = dbpath.with_suffix('.tsv')
    if dbname.startswith("KOFam"):
        match = re.search(r"KOFam_.*_([A-Z]+)", dbname).group(1)
        dbpath = dbpath.with_name(f'{match}.tsv')

    dbLookup = dict()
    with open(dbpath) as reader:
        cols = reader.readline().rstrip('\n').split('\t')
        for line in reader:
            line = line.rstrip('\n').split('\t')
            ID = line[cols.index('ID')]    
            if line[cols.index('Function')]:
                if ID not in dbLookup:
                    dbLookup[ID] = list()
                dbLookup[ID] += [line]

    dbRollup = [cols+['Count']]
    count_file = Path(outpath, f'counts_{dbname}.tsv')
    # one error log per database: parseHmmer runs for each database in parallel in the same folder
    with count_file.open('w') as count_writer, Path(outpath, f'lookup_{dbname}.err').open('w') as errlog:
        print('ID', 'count', sep='\t', file=count_writer)
        for ID,count in sorted(COUNTS.items()):
            if ID in dbLookup:
                rows:list = dbLookup[ID]
                print(ID, count, sep='\t', file=count_writer)
                for row in rows:
                    dbRollup += [row+[count]]
            else:
                print("WARNING:'", ID, "'not found in any Lookup File, or does not have a 'Function'", file=errlog)
                continue
    
    return dbRollup


########## Counts Table #########
@hydraMPP.remote
def createCountTables(rollup_files:dict, subdir:Path, replace=False):
    subdir = Path(subdir)
    subdir.mkdir(parents=True, exist_ok=True)
    dfCounts = dict()
    re_level = re.compile(r"^L(\d+)$")

    for dbName,filepath in rollup_files.items():
        # written atomically (tmp + rename), so an existing file is complete
        outfile = Path(subdir, f"rollup-counts_{dbName}.tsv")
        if not replace and outfile.exists():
            dfCounts[dbName] = outfile
            continue

        try:
            # keep empty cells as '' (not NaN, which is truthy)
            df = pd.read_csv(filepath, sep='\t', dtype=str, keep_default_na=False)
        except:
            continue
        level_cols = [(col, re_level.match(col).group(1)) for col in df.columns if re_level.match(col)]
        dictCount = {}
        for values in df.itertuples(index=False, name=None):
            row = dict(zip(df.columns, values))
            count = int(row['Count'])
            # Levels: counted once per lookup row (an ID may be in several pathways)
            for colName,level in level_cols:
                if row[colName]:
                    name = f"lvl{level}: {row[colName]}"
                    if name not in dictCount:
                        dictCount[name] = [level, 0, ""]
                    dictCount[name][1] += count
            # Function: counted once per ID, even if the ID has several lookup rows
            if not row['Function']:
                continue
            name = f"{row['ID']}: {row['Function']}"
            if name not in dictCount:
                dictCount[name] = ['Function', count, row['ID']]
        data = {
        'Id':[x[2] for x in dictCount.values()],
        'Name':list(dictCount.keys()),
        'Level':[x[0] for x in dictCount.values()],
        'Count':[x[1] for x in dictCount.values()]}

        df = pd.DataFrame(data=data)
        tmpfile = outfile.with_suffix('.tmp')
        df.to_csv(tmpfile, index=False, header=True, sep='\t')
        tmpfile.replace(outfile)
        dfCounts[dbName] = outfile

    return dfCounts


# Merge TSV Files
def merge_tsv(tsv_list:dict, out_file:Path):
    names = sorted(list(tsv_list.keys()))
    file_list = dict()
    lines = dict()
    IDS = set()
    for name in names:
        file_list[name] = open(tsv_list[name])
        file_list[name].readline() # skip header
        lines[name] = file_list[name].readline().split()
        if lines[name]:
            IDS.add(lines[name][0])
    if len(IDS) == 0: # Fail if nothing to merge
        return False
    with open(out_file, 'w') as writer:
        print("ID", '\t'.join(names), sep='\t', file=writer)
        while IDS:
            ID = sorted(IDS)[0]
            IDS.remove(ID)
            line = [ID]
            for name in names:
                if not lines[name]: # End of file
                    line.append('0')
                elif lines[name][0] > ID: # File ID comes after current
                    line.append('0')
                else:
                    line.append(lines[name][1])
                    lines[name] = file_list[name].readline().split()
                    if lines[name]:
                        IDS.add(lines[name][0])
            print('\t'.join(line), file=writer)
    for name in names:
        file_list[name].close()
    return True
