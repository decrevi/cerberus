# -*- coding: utf-8 -*-

"""cerberus_metastats.py: Module for assembly statistics of FASTA files
Uses countAssembly.py (metaomestats)
"""

import subprocess
from pathlib import Path
import hydraMPP


# Check contigs
@hydraMPP.remote
def getReadStats(contig, config:dict, subdir:Path):
    '''Run countAssembly.py on a FASTA file and return its report as text.
    Returns an empty string if the tool is missing or fails.'''
    subdir = Path(subdir)
    subdir.mkdir(parents=True, exist_ok=True)

    stats = ""
    if not config.get('EXE_COUNT_ASSEMBLY'):
        print("WARNING: countAssembly.py not found, skipping assembly statistics")
        return stats

    # Metaome_stats
    command = [config['EXE_COUNT_ASSEMBLY'], '-f', str(contig), '-i', '100']
    try:
        with open(f"{subdir}/stderr.txt", 'w') as ferr, open(f"{subdir}/read-stats.txt", 'w') as writer:
            proc = subprocess.run(command, check=True, stdout=subprocess.PIPE, stderr=ferr)
            stats = proc.stdout.decode('utf-8', 'ignore')
            writer.write(stats)
    except Exception as e:
        print(e)
        print(f"Error: countAssembly.py failed: {subdir}")
        print(' '.join(command))

    return stats
