# -*- coding: utf-8 -*-
"""cerberus_merge.py: Module to merge paired end .fastq files
Uses flash [https://github.com/dstreett/FLASH2]
"""

import os
import re
from pathlib import Path
import shutil
import subprocess


# Merge paired end reads
def mergePairedEnd(pairedFastq, config, subdir):
    outpath = Path(subdir)

    R1 = pairedFastq[0]
    R2 = pairedFastq[1]
    prefix = os.path.basename(R1)
    merged = outpath / prefix.replace('_R1', '_merged')

    done = outpath / "complete"
    if not config['REPLACE'] and done.exists() and merged.exists():
        return merged
    done.unlink(missing_ok=True)
    outpath.mkdir(exist_ok=True, parents=True)

    #read stats
    lengths = list()
    for seq in [R1,R2]:
        with open(seq) as reader:
            line = reader.readline()
            while line:
                if re.search(r'^[+]$', line):
                    line = reader.readline().rstrip()
                    lengths += [len(line)]
                else:
                    seq = line.rstrip()
                    line = reader.readline()
    mu = round(sum(lengths) / len(lengths))
    var = sum([((x - mu)**2) for x in lengths]) / len(lengths)
    std = var**0.5
    _99th = round(mu + (3*std))
    #print(R1, mu, var, std, _99th, max(lengths), file=sys.stderr)

    command = [config['EXE_FLASH'], str(R1), str(R2), "-d", str(outpath), "-o", prefix, "-M", str(_99th), "--interleaved-output"]
    with open(outpath / "stdout.txt", 'w') as fout, open(outpath / "stderr.txt", 'w') as ferr:
        subprocess.run(command, check=True, stdout=fout, stderr=ferr)

    # combine FLASH's outputs (merged and not combined reads) into one file
    parts = sorted(part for part in outpath.glob("*.fastq") if part != merged)
    tmpfile = merged.with_suffix('.tmp')
    with tmpfile.open('wb') as writer:
        for part in parts:
            with part.open('rb') as reader:
                shutil.copyfileobj(reader, writer)
    tmpfile.rename(merged)

    done.touch()
    return merged
