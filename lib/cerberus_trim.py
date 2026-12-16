# -*- coding: utf-8 -*-
"""cerberus_trim.py: Module for trimming .fastq files
Uses fastp [https://github.com/OpenGene/fastp#quality-filter]
Uses porechop
"""

import os
from pathlib import Path
import shlex
import subprocess
import hydraMPP


# Trim single end reads
@hydraMPP.remote
def trimSingleRead(key_value, config, subdir):
    path = Path(subdir)

    key = key_value[0]
    value = key_value[1]

    trimmedRead = path / f'trimmed_{key}.fastq'

    done = path / "complete"
    if not config['REPLACE'] and done.exists() and trimmedRead.exists():
        return trimmedRead
    done.unlink(missing_ok=True)
    path.mkdir(exist_ok=True, parents=True)

    adapters = ["--adapter_fasta", str(config['ADAPTERS'])] if config['ADAPTERS'] else []

    if config['NANOPORE']:
        command = [config['EXE_PORECHOP'], "-i", str(value), "-o", str(trimmedRead), "--threads", str(config['CPUS'])]
    else:
        command = [config['EXE_FASTP'], "-i", str(value), "-o", str(trimmedRead), "-p", "20", "-M", "30", "-q", "30",
                   "--low_complexity_filter", *adapters, "-h", str(path / f"fastp.{key}.html"), "-j", str(path / f"fastp.{key}.json")]
    try:
        with open(path / "stdout.txt", 'w') as fout, open(path / "stderr.txt", 'w') as ferr:
            subprocess.run(command, check=True, stdout=fout, stderr=ferr)
    except Exception as e:
        # not marked complete, so a resumed run tries again
        print(e)
        print(f"WARNING: Failed to trim '{key}', continuing with untrimmed reads. Command: {shlex.join(command)}")
        return value

    done.touch()
    return trimmedRead


# Trim paired end reads
def trimPairedRead(key_value, config, subdir):
    path = Path(subdir)

    key = key_value[0]
    value = key_value[1]
    outR1 = f"trimmed_{os.path.basename(value[0])}"
    outR2 = f"trimmed_{os.path.basename(value[1])}"

    trimmedReads = (Path(path, outR1), Path(path, outR2))

    done = path / "complete"
    if not config['REPLACE'] and done.exists() and trimmedReads[0].exists() and trimmedReads[1].exists():
        return trimmedReads
    done.unlink(missing_ok=True)
    path.mkdir(exist_ok=True, parents=True)

    adapters = ["--adapter_fasta", str(config['ADAPTERS'])] if config['ADAPTERS'] else []

    command = [config['EXE_FASTP'], "-i", str(value[0]), "-I", str(value[1]), "-o", str(trimmedReads[0]), "-O", str(trimmedReads[1]),
               "-p", "20", "-M", "30", "-q", "30", "--low_complexity_filter", *adapters,
               "-h", str(path / f"fastp.{key}.html"), "-j", str(path / f"fastp.{key}.json")]
    try:
        with open(path / "stdout.txt", 'w') as fout, open(path / "stderr.txt", 'w') as ferr:
            subprocess.run(command, check=True, stdout=fout, stderr=ferr)
    except Exception as e:
        # not marked complete, so a resumed run tries again
        print(e)
        print(f"WARNING: Failed to trim '{key}', continuing with untrimmed reads. Command: {shlex.join(command)}")
        return tuple(value)

    done.touch()
    return trimmedReads
