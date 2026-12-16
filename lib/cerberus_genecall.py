# -*- coding: utf-8 -*-
"""cerberus_genecall.py: Module for finding Open Reading Frames (ORF) in FASTA nucleotide files
Uses Pyrodigal
Uses Pyrodigal-gv
Uses FGS+
Uses Phanotate
"""

import re
from pathlib import Path
import subprocess
import pyrodigal
import pyrodigal_gv
import hydraMPP


# Prodigal needs at least this many bases to train on a single genome
MIN_TRAINING_LENGTH = 20000


def read_fasta(path):
    '''Yield (id, sequence) for each record in a FASTA file.
    The id is the first word of the header; sequence lines are joined.
    '''
    seq_id, seq = None, []
    with open(path, 'rt') as reader:
        for line in reader:
            if line.startswith('>'):
                if seq_id is not None:
                    yield seq_id, ''.join(seq)
                seq_id, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if seq_id is not None:
        yield seq_id, ''.join(seq)


# Eukaryotic option
@hydraMPP.remote
def findORF_fgs(contig, config, subdir, reads=False):
    '''reads: True when the sequences are reads (from FASTQ input), False for contigs/genomes'''
    path = Path(subdir)
    done = path / "complete"

    baseOut = path / "proteins"
    faaOut  = path / "proteins.faa"

    if not config['REPLACE'] and done.exists() and faaOut.exists():
            return faaOut
    done.unlink(missing_ok=True)
    path.mkdir(exist_ok=True, parents=True)

    # complete genomic sequences (-w 1), or short reads with an error model (-w 0)
    complete, train = 1, "complete"
    if reads:
        complete = 0
        if config['ILLUMINA']:
            train = "illumina_10"
        elif config['NANOPORE'] or config['PACBIO']:
            train = "454_30"

    command = [config['EXE_FGS'], "-p", str(config['CPUS']), "-s", str(contig), "-o", str(baseOut), "-w", str(complete), "-t", train]
    try:
        with Path(path,"stdout.txt").open('w') as fout, Path(path,"stderr.txt").open('w') as ferr:
            subprocess.run(command, check=True, stdout=fout, stderr=ferr)
    except Exception as e:
        print(e)
        return None

    done.touch()
    return faaOut


# Microbial option
@hydraMPP.remote
def findORF_prod(contig, config, subdir, meta=False, viral=False):
    path = Path(subdir)
    path.mkdir(exist_ok=True, parents=True)
    done = path / "complete"

    faa = path / "proteins.faa"
    fna = faa.with_suffix(".fna")
    gff = faa.with_suffix(".gff")
    gbk = faa.with_suffix(".gbk")

    if not config['REPLACE'] and done.exists() and faa.exists():
        return faa
    done.unlink(missing_ok=True)

    if viral:
        orf_finder = pyrodigal_gv.ViralGeneFinder(meta=True, viral_only=True)
    elif not meta:
        # Train on the nucleotide sequences only; pyrodigal joins multiple
        # contigs with linkers, the same as Prodigal does.
        sequences = [seq for _, seq in read_fasta(contig)]
        if sum(map(len, sequences)) < MIN_TRAINING_LENGTH:
            print(f"WARNING: '{contig}' is shorter than {MIN_TRAINING_LENGTH} bp, "
                  "too short to train Prodigal. Using metagenomic mode instead.")
            orf_finder = pyrodigal.GeneFinder(meta=True)
        else:
            train = pyrodigal.GeneFinder(meta=False).train(*sequences)
            orf_finder = pyrodigal.GeneFinder(training_info=train, meta=False)
        del sequences
    else:
        orf_finder = pyrodigal.GeneFinder(meta=True)
    with open(faa, 'wt') as w_faa, open(fna, 'wt') as w_fna, open(gff, 'wt') as w_gff, open(gbk, 'wt') as w_gbk:
        for seq_id, seq in read_fasta(contig):
            genes = orf_finder.find_genes(seq)
            genes.write_translations(w_faa, seq_id)
            genes.write_genes(w_fna, seq_id)
            genes.write_gff(w_gff, seq_id)
            genes.write_genbank(w_gbk, seq_id)

    done.touch()
    return faa


# Phage
@hydraMPP.remote
def findORF_phanotate(contig, config, subdir, meta=False):
    path = Path(subdir)
    done = path / "complete"

    faa = path / "proteins.faa"
    fna = faa.with_suffix(".fna")
    gff = faa.with_suffix(".gff")
    gbk = faa.with_suffix(".gbk")

    if not config['REPLACE'] and done.exists() and faa.exists():
            return faa
    done.unlink(missing_ok=True)
    path.mkdir(exist_ok=True, parents=True)

    re_fix = re.compile(r'\[(\d+)\.\.(\d+)\] \[(.+)\]')
    re_clean = re.compile(r'[+*#]')
    re_id = re.compile(r'\[(\d+)\.\.(\d+)\]')
    with Path(path, "stderr.txt").open('w') as ferr:
        try:
            # Phanotate > genbank file
            with gbk.open('w') as fout:
                subprocess.run([config['EXE_PHANOTATE'], '-f', 'genbank', str(contig)], stdout=fout, stderr=ferr, check=True)

            # Genbank > faa
            proc = subprocess.run(["genbank.py", "-f", "faa", str(gbk)], stdout=subprocess.PIPE, stderr=ferr, text=True, check=True)
            with faa.open('w') as faa_writer:
                for line in proc.stdout.splitlines(keepends=True):
                    if line.startswith(">"):
                        faa_writer.write(re_fix.sub(r'\1_\2 \3', line))
                    else:
                        faa_writer.write(re_clean.sub('', line))
        except Exception as e:
            print(e, file=ferr)
            print(f"ERROR: Phanotate failed for '{contig}', see {path}/stderr.txt")
            return None

        # Genbank > GFF, FNA (optional outputs, used for the reports)
        try:
            proc = subprocess.run(["genbank.py", "-f", "gff", str(gbk)], stdout=subprocess.PIPE, stderr=ferr, text=True, check=True)
            #TODO: Filtering out tRNA from GFF until figuring out how to put them in the FAA file. Causes report to fail if they don't match.
            with gff.open('w') as gff_writer:
                for line in proc.stdout.splitlines(keepends=True):
                    fields = line.split('\t')
                    if len(fields) > 2 and fields[2] == "tRNA":
                        continue
                    # IDs 'contig_CDS_[1..465]' -> 'contig_CDS_1_465', the protein names in the .faa
                    gff_writer.write(re_id.sub(r'\1_\2', line))

            with fna.open('w') as fout:
                subprocess.run(["genbank.py", "-f", "fna", str(gbk)], stdout=fout, stderr=ferr, check=True)
        except Exception as e:
            print(e, file=ferr)

    done.touch()
    return faa
