# -*- coding: utf-8 -*-
"""cerberus_qc.py: Module for checking quality of .fastq files
Uses FastQC [https://www.bioinformatics.babraham.ac.uk/projects/fastqc/]
"""

import os
import subprocess
import hydraMPP


## Check quality
@hydraMPP.remote
def checkQuality(rawRead, fastq_path, outpath):
    if type(rawRead) is list or type(rawRead) is tuple:
        return checkPairedRead(rawRead, fastq_path, outpath)
    else:
        return checkSingleRead(rawRead, fastq_path, outpath)


# Check single end quality
def checkSingleRead(singleRead, fastq_path, outpath):
    
    os.makedirs(outpath, exist_ok=True)
    
    if not fastq_path:
        return None

    command = [fastq_path, "-o", str(outpath), str(singleRead)]
    try:
        with open(os.path.join(outpath, "stdout.txt"), 'w') as fout, open(os.path.join(outpath, "stderr.txt"), 'w') as ferr:
            subprocess.run(command, check=True, stdout=fout, stderr=ferr)
        return os.path.join(outpath, os.path.splitext(os.path.basename(singleRead))[0]+'_fastqc.html')
    except Exception as e:
        print(e)

    return None


# Check paired end quality
def checkPairedRead(pairedRead, fastq_path, outpath):
    
    os.makedirs(outpath, exist_ok=True)

    if not fastq_path:
        return None

    command = [fastq_path, "-o", str(outpath), str(pairedRead[0]), str(pairedRead[1])]
    try:
        with open(os.path.join(outpath, "stdout.txt"), 'w') as fout, open(os.path.join(outpath, "stderr.txt"), 'w') as ferr:
            subprocess.run(command, check=True, stdout=fout, stderr=ferr)
    except Exception as e:
        print(e)

    return outpath


## End of script
