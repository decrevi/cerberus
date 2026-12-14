# -*- coding: utf-8 -*-

"""cerberus_setup.py: Module for seting up dependencies
"""

import os
import re
import shutil
import time
import subprocess
import platform
import urllib.request as url
from pathlib import Path
import hashlib

PATHFGS = Path(__file__).parent / "FGS"
DB_LIST_BUNDLED = Path(__file__).parent / "DB" / "databases.tsv"
DB_LIST_URL = "https://raw.githubusercontent.com/raw-lab/cerberus/main/lib/DB/databases.tsv"


def get_hash(filepath):
    with open(filepath, "rb") as reader:
        md5 = hashlib.md5()
        for chunk in iter(lambda: reader.read(4096), b""):
            md5.update(chunk)
    return md5.hexdigest()


def valid_db_list(path) -> bool:
    '''True if path is a database list with columns name, filename, url, md5 (and md5 checksums)'''
    try:
        lines = Path(path).read_text().splitlines()
    except OSError:
        return False
    if not lines or lines[0].split() != ["name", "filename", "url", "md5"]:
        return False
    rows = [line.split() for line in lines[1:] if line.strip()]
    return bool(rows) and all(len(row) == 4 and re.fullmatch(r"[0-9a-f]{32}", row[3]) for row in rows)


def update_db_list(pathDB:Path) -> Path:
    '''Put the latest database list in pathDB/databases.tsv: the online list if it is valid,
    otherwise a valid list already there, otherwise the list included with Cerberus.'''
    db_tsv = Path(pathDB, "databases.tsv")
    partial = db_tsv.with_name("databases.tsv.part")
    try:
        url.urlretrieve(DB_LIST_URL, partial)
        if valid_db_list(partial):
            partial.replace(db_tsv)
            return db_tsv
        print("WARNING: The online database list is not in the expected format (name, filename, url, md5), ignoring it")
    except Exception:
        print("WARNING: Failed to download database list")
    finally:
        partial.unlink(missing_ok=True)
    if valid_db_list(db_tsv):
        print("Using previously downloaded list")
    elif db_tsv.resolve() != DB_LIST_BUNDLED.resolve() and valid_db_list(DB_LIST_BUNDLED):
        print("Using the database list included with Cerberus")
        shutil.copyfile(DB_LIST_BUNDLED, db_tsv)
    return db_tsv


def list_db(pathDB):
    pathDB = Path(pathDB).absolute()
    pathDB.mkdir(exist_ok=True, parents=True)
    db_tsv = update_db_list(pathDB)
    if not db_tsv.exists():
        return dict(), dict(), dict(), dict()
    databases = dict()
    url_paths = dict()
    hmm_version = dict()
    hmm_hash = dict()
    downloaded = dict()
    incomplete = dict()
    to_download = dict()
    with db_tsv.open() as reader:
        header = reader.readline().split()
        for line in reader:
            name,filename,urlpath,hash = line.split()
            if name not in databases:
                databases[name] = list()
            databases[name] += [filename]

            if name not in url_paths:
                url_paths[name] = dict()
            url_paths[name][filename] = urlpath

            hmm_version[name] = hash
            hmm_hash[filename] = hash

    for name,filelist in databases.items():
        down = True
        to_down = False
        for filename in filelist:
            filepath = Path(pathDB, filename)
            if not filepath.exists():
                down = False
            elif get_hash(filepath) != hmm_hash[filename]:
                    print("WARNING:", filename, "File hash did not match latest version, either file is corrupt or out of date. Marking as not downloaded.")
                    to_down = True

        if down:
            downloaded[name] = list()
            for filename in filelist:
                filepath = Path(pathDB, filename)
                downloaded[name] += [filepath]
        else:
            to_download[name] = filelist
        if to_down:
            to_download[name] = filelist
    return downloaded, to_download, url_paths, hmm_version


def file_hashes(pathDB) -> dict:
    '''Expected md5 per filename, from databases.tsv in pathDB.'''
    db_tsv = Path(pathDB, "databases.tsv")
    if not db_tsv.exists():
        return dict()
    with db_tsv.open() as reader:
        reader.readline()
        return {line.split()[1]: line.split()[3] for line in reader if len(line.split()) >= 4}


# Downloader
def download_hmm(pathDB, url_list, md5:dict=None):
    '''Download each file to a temporary name and only replace the existing file
    once the download is complete (and matches its md5, when known), so a failed or
    interrupted download never leaves a corrupt or missing database file.'''
    md5 = md5 or dict()
    start = time.time()
    def progress(block, read, size):
        nonlocal start
        if size > 0 and time.time() - start > 10:
            start = time.time()
            print(f"Progress: {round(min(100, (100*block*read) / size), 2)}%")
        return

    ok = True
    for filename,urlpath in url_list.items():
        filepath = Path(pathDB, filename)
        partial = filepath.with_name(filepath.name + ".part")
        print("Downloading:", filename)
        try:
            url.urlretrieve(urlpath, partial, reporthook=progress)
            if filename in md5 and get_hash(partial) != md5[filename]:
                raise ValueError("md5 checksum does not match")
            partial.replace(filepath)
        except Exception as e:
            print("Failed to download:", filename, f"({e})")
            partial.unlink(missing_ok=True)
            ok = False
        else:
            print(f"Progress: 100%")

    return ok


# Download Database
def download(pathDB, hmms):
    pathDB = Path(pathDB).absolute()
    pathDB.mkdir(exist_ok=True, parents=True)
    print(f"Downloading Database files to {pathDB}")
    
    downloaded,to_download,urls,hmm_version = list_db(pathDB)
    md5 = file_hashes(pathDB)

    if not hmms:
        if to_download:
            print("This may take a few minutes...")
        else:
            print("\nAll know databases already downloaded")
        for name,filelist in to_download.items():
            download_hmm(pathDB, urls[name], md5)

    else:
        print("This may take a few minutes...")
        for hmm in hmms:
            if hmm in downloaded:
                print("Database exists, use --update to re-download:", hmm)
            elif hmm in to_download:
                download_hmm(pathDB, urls[hmm], md5)
            else:
                print("Warning: '",hmm, "' not found in HMMs to download.")
    return


# Update already downloaded databases
def update(pathDB, db_list):
    downloaded,to_download,urls,hmm_md5 = list_db(pathDB)
    md5 = file_hashes(pathDB)

    # update download list
    to_download = {k:v for k,v in downloaded.items() if k in to_download}
    if db_list:
        to_download = {k:v for k,v in to_download.items() if k in db_list}

    if not to_download:
        print("Requested HMM databases are already up to date")

    for name,filelist in to_download.items():
        print("Updating:", name)
        # existing files are replaced only after a successful download
        download_hmm(pathDB, urls[name], md5)
    return


# Extract FragGeneScanRS
def FGS(pathFGS:os.PathLike = PATHFGS):
    system = platform.system()

    if system == "Windows":
        print("Windows is not supported")
        return None
    subprocess.run(['tar', '-xzf', f'FragGeneScanRS-{system}.tar.gz'], cwd=pathFGS)

    return os.path.join(pathFGS, 'FragGeneScanRs')
