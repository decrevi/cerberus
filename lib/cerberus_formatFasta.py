# -*- coding: utf-8 -*-
"""cerberus_formatFasta.py: Module for reformating FASTQ files to FASTA files
Also removes N's from scaffolds
"""

import os
from pathlib import Path
import re
import subprocess
import textwrap
import hydraMPP


# Remove quality from fastq
@hydraMPP.remote
def reformat(fastq:Path, subdir:Path, replace=False):
    path = Path(subdir)
    fastq = Path(fastq)

    fasta = Path(path, fastq.name).with_suffix(".fna")

    done = Path(path, 'complete')
    if not replace and done.exists() and fasta.exists():
        return fasta
    done.unlink(missing_ok=True)
    path.mkdir(exist_ok=True, parents=True)

    with fastq.open('r') as reader, fasta.open('w') as writer:
        headers = set()
        line = reader.readline()
        while line:
            fields = line[1:].split(maxsplit=1)
            name = fields[0]
            # make duplicate read names unique: name, name:2, name:3, ...
            if name in headers:
                n = 2
                while f"{name}:{n}" in headers:
                    n += 1
                name = f"{name}:{n}"
            headers.add(name)
            if len(fields) > 1:
                writer.write(f">{name} {fields[1]}")
            else:
                writer.write(f">{name}\n")
            writer.write(reader.readline())
            line = [reader.readline() for line in range(3)][-1]

    done.touch()
    return fasta


# Helper for removeN
def split_sequenceN(name, sequence):
    N_lengths = []
    regex = re.compile(r"(N+)")
    for match in regex.finditer(sequence):
        N_lengths.append(len(match.group(1)))
    sequences = regex.sub('\n', sequence).split('\n')
    name = name.split()
    basename = name[0]
    info = ' '.join(name[1:])
    seqs = []
    # N runs at the start or end leave empty pieces, skip them
    for i, seq in enumerate([seq for seq in sequences if seq], 1):
        header = f">{basename}_{i} {info}".rstrip()
        seqs.append(header)
        seqs += textwrap.wrap(seq, 80)
    
    return seqs, N_lengths


# Remove N's
@hydraMPP.remote
def removeN(fasta:str, subdir:os.PathLike, replace=False):
    path = Path(subdir)

    outFasta, ext = os.path.splitext(fasta)
    outFasta = os.path.basename(outFasta) + "_clean"+ ext
    outFasta = Path(path, outFasta)

    done = Path(path, 'complete')
    if not replace and done.exists() and outFasta.exists():
        return outFasta, None
    done.unlink(missing_ok=True)
    path.mkdir(exist_ok=True, parents=True)

    proc = subprocess.run(['grep', '-cE', '^[^>].*N', fasta], stdout=subprocess.PIPE, text=True)
    res = int(proc.stdout.strip())
    if res == 0:
        done.touch()
        return fasta, None

    with open(fasta) as reader, outFasta.open('w') as writer:
        NStats = dict()
        line = reader.readline()
        while line:
            line = line.strip()
            if line.startswith('>'):
                name = line[1:]
                sequence = ""
                line = reader.readline()
                while line:
                    line = line.strip()
                    if line.startswith('>'):
                        break
                    sequence += line
                    line = reader.readline()
                if 'N' in sequence:
                    sequences, stats = split_sequenceN(name, sequence)
                    NStats[name] = stats
                    print('\n'.join(sequences), file=writer)
                else:
                    print('>', name, sep='', file=writer)
                    print('\n'.join(textwrap.wrap(sequence, 80)), file=writer)
                continue #already got next line, next item in loop
            line = reader.readline()

    done.touch()
    return outFasta, NStats
