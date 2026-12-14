# -*- coding: utf-8 -*-

"""cerberus_prostats.py Calculates protein stats from HMMER and Amino Acid sequences

"""

import re
from pathlib import Path
import pandas as pd
import statistics as stat
import hydraMPP


# Phanotate IDs look like 'contig_CDS_[1..465]', its protein names 'contig_CDS_1_465'
RE_PHANOTATE_ID = re.compile(r'\[(\d+)\.\.(\d+)\]')

def read_gff(gff:Path) -> list:
    '''Feature rows of a GFF file, in file order, as (ID, [9 columns]).
    Stops at a ##FASTA section. Phanotate style IDs are normalised to the protein names.'''
    rows = list()
    with open(gff) as reader:
        for line in reader:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip('\r\n').split('\t')
            if len(fields) < 9:
                continue
            match = re.search(r'(?:^|;)ID=([^;]+)', fields[8])
            feature_id = RE_PHANOTATE_ID.sub(r'\1_\2', match.group(1)) if match else None
            rows.append((feature_id, fields))
    return rows


def match_gff(gff_rows:list, proteins:list) -> dict:
    '''Map protein names to their GFF columns: by ID, or by position when the GFF
    has no matching IDs and one feature per protein.'''
    by_id = {feature_id: fields for feature_id,fields in gff_rows if feature_id}
    if any(name in by_id for name in proteins):
        return {name: by_id[name] for name in proteins if name in by_id}
    if len(gff_rows) == len(proteins):
        return {name: fields for name,(_,fields) in zip(proteins, gff_rows)}
    return dict()


@hydraMPP.remote
def getStats(faa:str, hmm_tsv:dict, dfCount:dict, minscore:int, dbhmms:dict, summary_out:Path, fasta_prefix:Path):

    # sum up proteins in FASTA file
    protein_index = dict()
    proteins = dict()
    if faa:
        with open(faa, "r") as reader:
            name = ""
            line = reader.readline()
            while line:
                if line.startswith('>'):
                    name = line[1:].rstrip().split(sep=None, maxsplit=1)[0]
                    protein_index[name] = reader.tell()
                    length = 0
                    line = reader.readline()
                    while line:
                        if line.startswith('>'):
                            break
                        length += len(line.strip().replace('*', '')) # amino acids, without the stop
                        line = reader.readline()
                    proteins[name] = dict(count=0, found=0, length=length)
                    continue
                line = reader.readline()
    #else:

    # sum up proteins in HMMER file
    hmmHits = dict()
    for dbname,filename in hmm_tsv.items():
    #with open(hmm_tsv, "r") as reader:
        reader = open(filename, "r")
        for i,line in enumerate(reader,1):
            #"target", "query", "e-value", "score", "length", "start", "end"
            line = line.split('\t')
            try:
                target = line[0]
                query = line[1]
                evalue = float(line[2])
                score = float(line[3])
                length = int(line[4])
                start = int(line[5])
                end = int(line[6])
            except:
                continue

            # Add to hmm tsv dict
            if target not in hmmHits:
                hmmHits[target] = list()
            hmmHits[target].append([query, evalue, score, length, start, end, dbname])

            # Count protein matches
            if target in proteins:
                proteins[target]['count'] += 1
                if score >= minscore:
                    proteins[target]['found'] += 1
            else:
                if faa:
                    print("WARNING: Target on line", i, "of HMMER target not in protein fasta:", hmm_tsv)
                    continue
                else: #TODO: There is probably a better way to do this.
                    proteins[target] = dict(count=1, found=0, length=length)
                    if score >= minscore:
                        proteins[target]['found'] += 1
        reader.close()

    # Annotate proteins
    #TODO: use evalue as well as score for best comparison
    # Load Lookup Tables, create header
    header = ["target", "product", "best_hit", "HMM", "evalue", "score", "EC", "gene", "ORF_start", "ORF_end", "ORF_length-aa", "hit_start", "hit_end", "hit_length-aa"]
    empty = ["" for x in header][2:]
    dfLookup = dict()
    hmmFiles = dict()
    for dbname,dbpath in dbhmms.items():
        # Load .tsv of same name as hmm
        while Path(dbpath).suffixes:
            dbpath = Path(dbpath).with_suffix('')
        dbLookup = dbpath.with_suffix('.tsv')
        if dbname.startswith("KOFam"):
            dbLookup = re.search(r"KOFam_.*_([A-Z]+)", dbname).group(1)
            dbLookup = dbpath.with_name(f'{dbLookup}.tsv')
        dfLookup[dbname] = pd.read_csv(dbLookup, sep='\t').fillna('')
        # open outfile for hmm matches
        hmmFiles[dbname] = open(summary_out.with_name(f"annotation_summary_{dbname}{summary_out.suffix}"), 'w')
        print("target", "product", "best_hit", "evalue", "score", "EC", "gene", "ORF_start", "ORF_end", "ORF_length-aa", "hit_start", "hit_end", "hit_length-aa", sep='\t', file=hmmFiles[dbname])
    # ORF coordinates on the contigs, from the gene caller's GFF
    gff = Path(faa).with_suffix(".gff") if faa else None
    gff = match_gff(read_gff(gff), list(proteins)) if gff and gff.exists() else dict()

    # Annotated protein FASTA (only when the protein sequences are available)
    faa_reader = open(faa) if faa else None
    faa_writer = fasta_prefix.open('w') if faa else None
    def write_protein(target, description):
        if not faa_reader:
            return
        faa_reader.seek(protein_index[target])
        print(f">{target}", description, file=faa_writer)
        for line in faa_reader:
            if line.startswith('>'):
                break
            faa_writer.write(line)

    with open(summary_out, 'w') as writer:
        print(*header, sep='\t', file=writer)
        for i,target in enumerate(proteins.keys()):
            if target in gff:
                orf_start, orf_end = gff[target][3:5]
            else:
                orf_start,orf_end = ["N/A", "N/A"]
            orf_length_aa = proteins[target]['length']
            empty[6] = orf_start
            empty[7] = orf_end
            empty[8] = orf_length_aa
            if target in hmmHits:
                # sort by score
                hmmHits[target].sort(key = lambda x: x[1], reverse=False)
                # Best Match
                query,eval,score,length_orf,start,end,dbname = hmmHits[target][0]
                name,EC,gene = ["", "", ""]
                rows = pd.DataFrame(dfLookup[dbname][dfLookup[dbname].ID==query])
                if not rows.empty:
                    name = rows.iloc[0].Function
                    try: EC = rows.iloc[0].EC
                    except: pass
                    try: gene = rows.iloc[0].Gene
                    except: pass
                orf_length_aa = proteins[target]['length']
                annotate = [name, query, dbname, eval, score, EC, gene, orf_start, orf_end, orf_length_aa, start, end, end-start+1]
                print(target, *annotate, sep='\t', file=writer)

                write_protein(target, name)
                annotate = list()

                # Individual matches
                annotations = dict() # TODO: this can probably be a set instead of dict
                for match in hmmHits[target]:
                    query,eval,score,length_orf,start,end,dbname = match
                    rows = pd.DataFrame(dfLookup[dbname][dfLookup[dbname].ID==query])
                    name,EC, gene = ["", "", ""]
                    if not rows.empty:
                        name = rows.iloc[0].Function
                        try: EC = rows.iloc[0].EC
                        except: pass
                        try: gene = rows.iloc[0].Gene
                        except: pass
                    else:
                        print("WARNING, query not in lookup:", target, dbname, query)
                    # add match to corresponding file
                    annotation = [name, query, eval, score, EC, gene, orf_start, orf_end, orf_length_aa, start, end, end-start+1]
                    print(target, *annotation, sep='\t', file=hmmFiles[dbname])
                    # keep track of db names with matches
                    if dbname not in annotations:
                        annotations[dbname] = annotation
                # if db name wasn't in a match, mark target as hypothetical for that db
                for dbname in dbhmms.keys():
                    if dbname not in annotations:
                        print(target, "Hypothetical", *empty[1:], sep='\t', file=hmmFiles[dbname])
            else:
                # no match found for target, mark in all files as hypothetical
                print(target, "Hypothetical", *empty, sep='\t', file=writer)
                for dbname in dbhmms.keys():
                    print(target, "Hypothetical", *empty[1:], sep='\t', file=hmmFiles[dbname])
                write_protein(target, "Hypothetical")
                annotate = list()
    for handle in (faa_reader, faa_writer):
        if handle:
            handle.close()
    del dfLookup
    for v in hmmFiles.values():
        v.close()

    # calculate stats
    lengths = [ item['length'] for item in proteins.values() ]
    found = [ v['found'] for k,v in proteins.items() if v['found']>=1 ]

    stats = {
        "Protein Count (Total)": len(proteins),
        f"Protein Count (>Min Score)": len(found),
        "% Proteins > Min Score": 0 if not len(proteins) else round(100.0*len(found)/len(proteins), 2),
        "Average Protein Length": 0 if not len(lengths) else round(stat.mean(lengths), 2)
    }
    for dbName,filepath in dfCount.items():
        if Path(filepath).exists():
            df = pd.read_csv(filepath, sep='\t')
            stats[dbName+' ID Count'] = df[df['Level']=='Function']['Count'].sum()

    return stats


#def get_summary(key, final_path, amino, hmm_tsv, hmmCount, config, dbHMM):
#    prostat = None
#    # Protein statistics & annotation summary
#    summary_tsv = Path(final_path, key, 'final_annotation_summary.tsv')
#    protStats[key] = getStats(amino[key], hmm_tsvs[key], hmmCounts[key], config, dbHMM, summary_tsv, Path(final_path, "fasta", f"{key}.faa"))
#    # Create GFFs #TODO: Incorporate this into getStats (or separate all summary into new module)
#    gff = [x for x in Path(config['DIR_OUT'], STEP[7], key).glob("*.gff")]
#    Path(final_path, "gff").mkdir(511, True, True)
#    if len(gff) == 1:
#        out_gff = Path(final_path, "gff", f"{key}.gff")
#        out_genbank = Path(final_path, f"{key}_template.gbk")
#        cerberus_report.write_datafiles(gff[0], fasta[key], amino[key], summary_tsv, out_gff, out_genbank)
#    else:
#        out_gff = Path(final_path, "gff", f"{key}.gff")
#        with out_gff.open('w') as writer:
#            with summary_tsv.open() as read_summary:
#                read_summary.readline()
#                print("##gff-version  3", file=writer)
#                for summ in read_summary:
#                    summ = summ.split('\t')
#                    data = [summ[0].split('_')[0], ".", ".", ".", ".", ".", ".", ".", ]
#                    attributes = ';'.join([f"ID={summ[0]}", f"Name={summ[1]}", f"Alias={summ[2]}", f"Dbxref={summ[3]}", f"evalue={summ[4]}", f"product_start={summ[8]}", f"product_end={summ[9]}", f"product_length={summ[10]}"])
#                    print(*data, attributes, sep='\t', file=writer)
#            try:
#                with open(fasta[key]) as read_fasta:
#                    print("##FASTA", file=writer)
#                    for line in read_fasta:
#                        writer.write(line)
#            except: pass
#