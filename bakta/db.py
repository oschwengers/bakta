import csv
import gzip
import hashlib
import io
import json
import logging
import os
import re
import shutil
import subprocess as sp
import stat
import sys
import tarfile
import tempfile

from datetime import date
from pathlib import Path

import pyhmmer
import requests

from alive_progress import alive_bar

import bakta
import bakta.config as cfg
import bakta.constants as bc
import bakta.kofam as kofam
import bakta.utils as bu


KOFAM_URL = 'https://www.genome.jp/ftp/db/kofam'
RE_KOFAM_EC = re.compile(r'\s*\[EC:([^\]]+)\]')


log = logging.getLogger('DB')


FILE_NAMES = [
        'antifam.h3f',
        'antifam.h3i',
        'antifam.h3m',
        'antifam.h3p',
        'bakta.db',
        'expert-protein-sequences.dmnd',
        'ncRNA-genes.i1f',
        'ncRNA-genes.i1i',
        'ncRNA-genes.i1m',
        'ncRNA-genes.i1p',
        'ncRNA-regions.i1f',
        'ncRNA-regions.i1i',
        'ncRNA-regions.i1m',
        'ncRNA-regions.i1p',
        'oric.fna',
        'orit.fna',
        'pfam.h3f',
        'pfam.h3i',
        'pfam.h3m',
        'pfam.h3p',
        'rfam-go.tsv',
        'rRNA.i1f',
        'rRNA.i1i',
        'rRNA.i1m',
        'rRNA.i1p',
        'sorf.dmnd'
]
ARCHAEAL_FILE_NAMES = [
        'antifam-archaea.h3f',
        'antifam-archaea.h3i',
        'antifam-archaea.h3m',
        'antifam-archaea.h3p',
        'ncRNA-genes-archaea.i1f',
        'ncRNA-genes-archaea.i1i',
        'ncRNA-genes-archaea.i1m',
        'ncRNA-genes-archaea.i1p',
        'ncRNA-regions-archaea.i1f',
        'ncRNA-regions-archaea.i1i',
        'ncRNA-regions-archaea.i1m',
        'ncRNA-regions-archaea.i1p',
        'rRNA-archaea.i1f',
        'rRNA-archaea.i1i',
        'rRNA-archaea.i1m',
        'rRNA-archaea.i1p'
    ]
FILE_PERMISSIONS = stat.S_IRUSR | stat.S_IWUSR | stat.S_IRGRP | stat.S_IWGRP | stat.S_IROTH
DIR_PERMISSIONS = stat.S_IRUSR | stat.S_IWUSR | stat.S_IXUSR | stat.S_IRGRP | stat.S_IWGRP | stat.S_IXGRP | stat.S_IROTH | stat.S_IXOTH


def check(db_path: Path, domain: str = bc.DOMAIN_BACTERIA) -> dict:
    """Check if database directory exists, is accessible and contains necessary files."""

    if(db_path is None):
        log.error('directory neither provided nor detected!')
        sys.exit('ERROR: database directory not provided nor detected!\nPlease provide a valid path to the database directory.')

    if(not os.access(str(db_path), os.R_OK & os.X_OK)):
        log.error('directory (%s) not readable/accessible!', db_path)
        sys.exit(f'ERROR: database directory ({db_path}) not readable/accessible!')

    version_path = db_path.joinpath('version.json')
    if(not os.access(str(version_path), os.R_OK) or not version_path.is_file()):
        log.error('version file not readable!')
        sys.exit(f'ERROR: database version file (version.json) not readable!\nPlease check if {db_path} is the correct path. Maybe there is another \'db\' subdirectory?')

    try:
        with version_path.open() as fh:
            db_info = json.load(fh)
    except:
        log.exception('could not parse database version file!')
        sys.exit('ERROR: could not parse database version file!')

    for key in ['date', 'major', 'minor', 'type']:
        if(key not in db_info):
            log.error('wrong db version info file content! missed key=%s', key)
            sys.exit(f"ERROR: wrong db version info file format! Missed key '{key}' in JSON structure.")

    log.info('detected: major=%i, minor=%i, type=%s, date=%s', db_info['major'], db_info['minor'], db_info['type'], db_info['date'])
    if(db_info['major'] < bakta.__db_schema_version__):
        log.error('wrong database version detected! required=%i, detected=%i', bakta.__db_schema_version__, db_info['major'])
        sys.exit(f"ERROR: wrong database version detected!\nBakta version {cfg.version} requires database version {bakta.__db_schema_version__}.x, but {db_info['major']}.{db_info['minor']} was detected. Please, update the database from https://doi.org/10.5281/zenodo.4247253")
    elif(db_info['major'] > bakta.__db_schema_version__):
        log.error('wrong database version detected! required=%i, detected=%i', bakta.__db_schema_version__, db_info['major'])
        sys.exit(f"ERROR: wrong database version detected!\nBakta version {cfg.version} requires database version {bakta.__db_schema_version__}.x, but {db_info['major']}.{db_info['minor']} was detected. Please, update Bakta or download a compatible database version from https://doi.org/10.5281/zenodo.4247253")

    # New database builds contain both profiles. Require only the selected
    # profile here so existing bacterial database releases remain usable.
    profile_files = {
        'ncRNA-genes.i1f', 'ncRNA-genes.i1i', 'ncRNA-genes.i1m', 'ncRNA-genes.i1p',
        'ncRNA-regions.i1f', 'ncRNA-regions.i1i', 'ncRNA-regions.i1m', 'ncRNA-regions.i1p',
        'rRNA.i1f', 'rRNA.i1i', 'rRNA.i1m', 'rRNA.i1p'
    }
    required_db_files = [file_name for file_name in FILE_NAMES if file_name not in profile_files]
    if domain == bc.DOMAIN_ARCHAEA:
        required_db_files = [file_name for file_name in required_db_files if file_name not in {'oric.fna', 'orit.fna'}]
        required_db_files.extend(ARCHAEAL_FILE_NAMES)
    else:
        required_db_files.extend(profile_files)
    required_db_files.append('psc.dmnd' if db_info['type'] == 'full' else 'pscc.dmnd')
    for file_name in required_db_files:
        path = db_path.joinpath(file_name)
        if(not os.access(str(path), os.R_OK) or not path.is_file()):
            log.error('file not readable! file=%s', file_name)
            sys.exit(f'ERROR: database file ({file_name}) not readable!')

    return db_info


def fetch_db_versions():
    try:
        with requests.get(bc.DB_VERSIONS_URL) as resp:
            versions = json.loads(resp.content)
    except IOError as e:
        print(e, file=sys.stderr)
        raise e
    else:
        return versions


def download(db_url: str, tarball_path: Path):
    try:
        headers = {
            'User-Agent': f'bakta/{cfg.version} (contact: github.com/oschwengers/bakta)'
        }
        with tarball_path.open('wb') as fh_out, requests.get(db_url, headers=headers, stream=True) as resp:
            total_length = resp.headers.get('content-length')
            if(total_length is not None):  # content length header is set
                total_length = int(total_length)
            with alive_bar(total=total_length, scale='SI') as bar:
                for data in resp.iter_content(chunk_size=1024*1024):
                        fh_out.write(data)
                        bar(count=len(data))
    except IOError:
        sys.exit(f'ERROR: Could not download file! url={db_url}, path={tarball_path}')


def calc_md5_sum(tarball_path: Path, buffer_size: int=1024*1024) -> str:
    md5 = hashlib.md5()
    with tarball_path.open('rb') as fh:
        data = fh.read(buffer_size)
        while data:
            md5.update(data)
            data = fh.read(buffer_size)
    return md5.hexdigest()


def untar(tarball_path: Path, output_path: Path):
    try:
        with tarball_path.open('rb') as fh_in, tarfile.open(fileobj=fh_in, mode='r:*') as tar_file:
            tar_file.extractall(path=str(output_path))
    except OSError:
        sys.exit(f'ERROR: Could not extract {tarball_path} to {output_path}')


def parse_ko_list(ko_list_path: Path) -> dict:
    """Parse all KOs which have a KEGG threshold. KOs without a threshold have no reliable assignment criterion."""
    kos = {}
    with gzip.open(ko_list_path, 'rt') as fh:
        for row in csv.DictReader(fh, delimiter='\t', quoting=csv.QUOTE_NONE):
            if(row['threshold'] != '-'):
                ecs = [ec for m in RE_KOFAM_EC.finditer(row['definition']) for ec in m[1].split()]
                kos[row['knum']] = [row['threshold'], row['score_type'], RE_KOFAM_EC.sub('', row['definition']).strip(), ','.join(ecs)]
    return kos


def build_kofam(ko_list_path: Path, profiles_path: Path, kofam_path: Path) -> int:
    """Write the HMMs of all KOs with a KEGG threshold to a single binary file, streamed from the KOfam tarball."""
    kos = parse_ko_list(ko_list_path)
    alphabet = pyhmmer.easel.Alphabet.amino()
    knums = []
    with tarfile.open(profiles_path, mode='r|gz') as tar_file, kofam_path.joinpath(kofam.FILE_HMMS).open('wb') as fh_out, alive_bar(total=len(kos)) as bar:
        for member in tar_file:
            knum = Path(member.name).stem
            if(not member.isfile()  or  not member.name.endswith('.hmm')  or  knum not in kos):
                continue
            hmm_buffer = io.BytesIO(tar_file.extractfile(member).read())  # pyhmmer crashes on non-seekable tar streams
            with pyhmmer.plan7.HMMFile(hmm_buffer, alphabet=alphabet) as hmm_fh:
                hmm_fh.read().write(fh_out, binary=True)
            knums.append(knum)
            bar()
    if(len(knums) == 0):
        raise ValueError('no HMMs found')
    no_missing = len(kos) - len(knums)
    if(no_missing > 0):
        log.warning('KOs without HMM: %i', no_missing)
        print(f'\tWARNING: skipped KOs without HMM: {no_missing}')
    with kofam_path.joinpath(kofam.FILE_KOS).open('w') as fh_out:
        fh_out.write('\t'.join(kofam.KOS_HEADER) + '\n')
        for knum in sorted(knums):
            fh_out.write('\t'.join([knum, *kos[knum]]) + '\n')
    return len(knums)


def setup_kofam(output_path: Path):
    """Download KOfam and create a KOfam directory."""
    kofam_path = output_path.joinpath('kofam')
    if(kofam_path.exists()):
        sys.exit(f'ERROR: KOfam directory ({kofam_path}) already exists!')
    with tempfile.TemporaryDirectory(prefix='kofam-', dir=output_path) as tmp_dir:  # same file system as the final directory
        tmp_path = Path(tmp_dir)
        ko_list_path = tmp_path.joinpath('ko_list.gz')
        profiles_path = tmp_path.joinpath('profiles.tar.gz')
        for path in [ko_list_path, profiles_path]:
            print(f'Download {KOFAM_URL}/{path.name}...')
            download(f'{KOFAM_URL}/{path.name}', path)
        print('Create KOfam files...')
        tmp_kofam_path = tmp_path.joinpath('kofam')
        tmp_kofam_path.mkdir()
        try:
            no_models = build_kofam(ko_list_path, profiles_path, tmp_kofam_path)
        except (OSError, EOFError, KeyError, ValueError, tarfile.TarError) as e:
            log.exception('could not create KOfam files!')
            sys.exit(f'ERROR: could not create KOfam files! Downloaded files might be incomplete: {e}')
        with tmp_kofam_path.joinpath(kofam.FILE_VERSION).open('w') as fh:
            json.dump({
                'date': date.today().isoformat(),  # KOfam is updated continuously without version numbers
                'models': no_models,
                'url': KOFAM_URL,
                'md5': {path.name: calc_md5_sum(path) for path in [ko_list_path, profiles_path]}
            }, fh, indent=4)
        tmp_kofam_path.rename(kofam_path)
    print(f"\t... done: {no_models} models\n\nKOs are subject to KEGG's license terms: https://www.kegg.jp/kegg/legal.html")
    print(f"Run Bakta using '--kofam {kofam_path}'")


def main():
    # parse options and arguments
    parser = bu.init_parser(sub_command='_db')
    group_runtime = parser.add_argument_group('Runtime & auxiliary options')
    group_runtime.add_argument('--help', '-h', action='help', help='Show this help message and exit')
    group_runtime.add_argument('--version', '-V', action='version', version=f'%(prog)s {cfg.version}')

    subparsers = parser.add_subparsers(dest='subcommand', help='sub-command help')
    parser_list = subparsers.add_parser('list', help='List available database versions')  # add list sub-command options
    parser_list.add_argument('--all', action='store_true', help='Show all versions including incompatible')

    parser_download = subparsers.add_parser('download', help='Download a database')  # add download sub-command options
    parser_download.add_argument('--output', '-o', action='store', default=Path.cwd(), help='output directory (default = current working directory)')
    parser_download.add_argument('--minor', '-n', action='store', type=int, default=0, help='Database minor version (default = most recent db minor version)')
    parser_download.add_argument('--type', choices=['full', 'light'], default='full', help='Database type (defaut = full)')

    parser_install = subparsers.add_parser('install', help='Install a database from a local tarball file')  # add download sub-command options
    parser_install.add_argument('--db-file', '-i', action='store', dest='db_file', type=Path, help='Database tarball file')
    parser_install.add_argument('--output', '-o', action='store', default=Path.cwd(), type=Path, help='output directory (default = current working directory)')

    parser_update = subparsers.add_parser('update', help='Update an existing database to the most recent compatible version')  # add download sub-command options
    parser_update.add_argument('--db', '-d', action='store', default=None, help='Current database path (default = <bakta_path>/db). Can also be provided as BAKTA_DB environment variable.')
    parser_update.add_argument('--tmp-dir', '-t', action='store', dest='tmp_dir', default=Path.cwd(), help='Temporary directory to download & extract (default = current working directory)')

    parser_kofam = subparsers.add_parser('kofam', help='Download KOfam HMMs for the annotation of KEGG orthologs')  # add kofam sub-command options
    parser_kofam.add_argument('--output', '-o', action='store', default=Path.cwd(), help='output directory (default = current working directory)')

    args = parser.parse_args()
    print(f'Bakta software version: {cfg.version}')
    print(f'Required database schema version: {bakta.__db_schema_version__}\n')
    if(args.subcommand == 'list'):
        versions = fetch_db_versions()
        if(not args.all):
            versions = [v for v in versions if v['major'] == bakta.__db_schema_version__]

        print('Available DB versions:')
        for v in sorted(versions, key=lambda v: (v['major'], v['minor'])):
            print(f"{v['major']}.{v['minor']}\t{v['date']}\t{v['doi']}")
        
        print("\nRun 'bakta_db download --type <TYPE>' to download the most recent version either as type 'full' (default) or 'light'.")
        print("Run 'bakta_db download --minor <MINOR>' to download a specific minor version (either as type 'full' or 'light').")
        print("\nType 'bakta_db download --help' for further details")
    elif(args.subcommand == 'download'):
        bu.test_dependency(bu.DEPENDENCY_AMRFINDERPLUS)
        output_path = cfg.check_output_path(args.output, True)

        print(f'Selected DB type: {args.type}\n')
        print('Fetch DB versions...')
        versions = fetch_db_versions()
        compatible_versions = [v for v in versions if v['major'] == bakta.__db_schema_version__]
        if(len(compatible_versions) == 0):
            sys.exit(f'Error: no compatible version available for current major db version {bakta.__db_schema_version__}')
        else:
            print(f'\t... compatible DB versions: {len(compatible_versions)}')

        required_version = None
        if(args.minor > 0):
            for v in versions:
                if(v['minor'] == args.minor):
                    required_version = v
                    break
            if(required_version is None):
                sys.exit(f"requested DB minor version {args.minor} is not available. Please use 'bakta_db list' to get a list of available DB versions")
        else:
            compatible_sorted = sorted(compatible_versions, key=lambda v: v['minor'], reverse=True)
            required_version = compatible_sorted[0]

        tarball_path = output_path.joinpath(f"{'db-light' if args.type == 'light' else 'db'}.tar.xz")
        db_url = f"https://zenodo.org/record/{required_version['record']}/files/{'db-light' if args.type == 'light' else 'db'}.tar.xz"
        print(f"Download database: v{required_version['major']}.{required_version['minor']}, type={args.type}, {required_version['date']}, DOI: {required_version['doi']}, URL: {db_url}...")
        download(db_url, tarball_path)
        print('\t... done')

        print('Check MD5 sum...')
        md5_sum = calc_md5_sum(tarball_path)
        required_md5 = required_version['md5-light' if args.type == 'light' else 'md5']
        if(md5_sum == required_md5):
            print(f'\t...database file OK: {md5_sum}')
        else:
            sys.exit(f"Error: corrupt database file! MD5 should be '{required_md5}' but is '{md5_sum}'")

        print(f'Extract DB tarball: file={tarball_path}, output={output_path}')
        untar(tarball_path, output_path)
        tarball_path.unlink()

        db_path = output_path.joinpath('db-light' if args.type == 'light' else 'db')
        db_info = check(db_path)
        if(db_info['major'] != required_version['major']):
            sys.exit(f"ERROR: wrong major db detected! required={required_version['major']}, detected={db_info['major']}")
        elif(db_info['minor'] != required_version['minor']):
            sys.exit(f"ERROR: wrong minor db detected! required={required_version['minor']}, detected={db_info['minor']}")
        elif(db_info['type'] != args.type == 'light'):
            sys.exit(f"ERROR: wrong db type detected! required={args.type}, detected={db_info['type']}")
        print('Successfully downloaded Bakta database!')
        print(f"\tversion: {required_version['major']}.{required_version['minor']}")
        print(f"\tType: {args.type}")
        print(f"\tDOI: {required_version['doi']}")
        print(f'\tpath: {db_path}')

        try:
            db_path.chmod(DIR_PERMISSIONS)  # set write permissions on old (existing) directory with updated content
            for db_file_path in db_path.iterdir():
                db_file_path.chmod(DIR_PERMISSIONS if db_file_path.is_dir() else FILE_PERMISSIONS)
        except:
            sys.exit(f'ERROR: cannot set read|write|execute permissions on new database! path={db_path}, owner={db_path.owner()}, group={db_path.group()}, permissions={oct(db_path.stat().st_mode )[-3:]}')

        print('Update AMRFinderPlus database...')
        update_amrfinderplus_db(db_path)
        print('\t... done')

        print(f"\nRun Bakta using '--db {db_path}' or set a BAKTA_DB environment variable: 'export BAKTA_DB={db_path}'")
    elif(args.subcommand == 'install'):
        bu.test_dependency(bu.DEPENDENCY_AMRFINDERPLUS)
        output_path = cfg.check_output_path(args.output, True)

        tarball_path = args.db_file
        try:
            if(tarball_path is None):
                raise ValueError('File path argument must be non-empty')
            if(not tarball_path.is_file()):
                raise ValueError(f'File path argument must be a file')
            tarball_path = Path(args.db_file).resolve()
            cfg.check_readability('database tarball', tarball_path)
            cfg.check_content_size('database tarball', tarball_path)
        except:
            log.error('provided database tarball file not valid! path=%s', args.db_file)
            sys.exit(f'ERROR: database tarball file ({args.db_file}) not valid!')        

        print('Check file...')
        md5_sum = calc_md5_sum(tarball_path)
        print(f'\tMD5 sum: {md5_sum}')

        print(f'Extract DB tarball: file={tarball_path}, output={output_path}')
        untar(tarball_path, output_path)

        db_path = output_path.joinpath(tarball_path.name.replace('.gz', '').replace('.xz', '').replace('.tar', ''))
        db_info = check(db_path)
        if(db_info['major'] != bakta.__db_schema_version__):
            sys.exit(f"ERROR: wrong major db detected! required={bakta.__db_schema_version__}, detected={db_info['major']}")
        print('Successfully installed Bakta database!')
        print(f"\tversion: {db_info['major']}.{db_info['minor']}")
        print(f"\tType: {db_info['type']}")
        print(f"\tDOI: {db_info['doi']}")
        print(f'\tpath: {db_path}')

        try:
            db_path.chmod(DIR_PERMISSIONS)  # set write permissions on old (existing) directory with updated content
            for db_file_path in db_path.iterdir():
                db_file_path.chmod(DIR_PERMISSIONS if db_file_path.is_dir() else FILE_PERMISSIONS)
        except:
            sys.exit(f'ERROR: cannot set read|write|execute permissions on new database! path={db_path}, owner={db_path.owner()}, group={db_path.group()}, permissions={oct(db_path.stat().st_mode )[-3:]}')

        print('Update AMRFinderPlus database...')
        update_amrfinderplus_db(db_path)
        print('\t... done')

        print(f"\nRun Bakta using '--db {db_path}' or set a BAKTA_DB environment variable: 'export BAKTA_DB={db_path}'")
    elif(args.subcommand == 'update'):
        bu.test_dependency(bu.DEPENDENCY_AMRFINDERPLUS)
        tmp_path = cfg.check_tmp_path(args)
        db_old_path = cfg.check_db_path(args)
        db_old_info = check(db_old_path)
        print(f"Existing database: v{db_old_info['major']}.{db_old_info['minor']}, type={db_old_info['type']}")
        print('Fetch DB versions...')
        versions = fetch_db_versions()
        compatible_versions = [v for v in versions if v['major'] == bakta.__db_schema_version__]
        if(len(compatible_versions) == 0):
            sys.exit(f'Error: no compatible version available for current major db version {bakta.__db_schema_version__}')
        else:
            print(f'\t... compatible DB versions: {len(compatible_versions)}')

        compatible_sorted = sorted(compatible_versions, key=lambda v: v['minor'], reverse=True)
        if(compatible_sorted[0]['minor'] <= db_old_info['minor']):
            print(f"Database version {db_old_info['major']}.{db_old_info['minor']} is up-to-date")
            sys.exit()
        required_version = compatible_sorted[0]

        tarball_path = tmp_path.joinpath(f"{'db-light' if db_old_info['type'] == 'light' else 'db'}.tar.xz")
        db_url = f"https://zenodo.org/record/{required_version['record']}/files/{'db-light' if db_old_info['type'] == 'light' else 'db'}.tar.xz"
        print(f"Download database: v{required_version['major']}.{required_version['minor']}, type={db_old_info['type']}, {required_version['date']}, DOI: {required_version['doi']}, URL: {db_url}...")
        download(db_url, tarball_path)
        print('\t... done')

        print('Check MD5 sum...')
        md5_sum = calc_md5_sum(tarball_path)
        required_md5 = required_version['md5-light' if db_old_info['type'] == 'light' else 'md5']
        if(md5_sum == required_md5):
            print(f'\t...database file OK: {md5_sum}')
        else:
            sys.exit(f"Error: corrupt database file! MD5 should be '{required_md5}' but is '{md5_sum}'")

        print(f'Extract DB tarball: file={tarball_path}, output-directory={tmp_path}')
        untar(tarball_path, tmp_path)
        tarball_path.unlink()

        db_new_path = tmp_path.joinpath('db-light' if db_old_info['type'] == 'light' else 'db')
        db_new_info = check(db_new_path)
        if(db_new_info['major'] != required_version['major']):
            sys.exit(f"ERROR: wrong major db detected! required={required_version['major']}, detected={db_new_info['major']}")
        elif(db_new_info['minor'] != required_version['minor']):
            sys.exit(f"ERROR: wrong minor db detected! required={required_version['minor']}, detected={db_new_info['minor']}")
        elif(db_new_info['type'] != db_old_info['type'] == 'light'):
            sys.exit(f"ERROR: wrong db type detected! required={db_old_info['type']}, detected={db_new_info['type']}")
        print('Successfully downloaded Bakta DB:')
        print(f"\tversion: {required_version['major']}.{required_version['minor']}")
        print(f"\tType: {db_new_info['type']}")
        print(f"\tDOI: {required_version['doi']}")
        print(f'\tpath: {db_new_path}')
        print('Remove old database...')
        try:
            db_old_path.chmod(DIR_PERMISSIONS)  # set write permissions on old directory
            for db_old_file_path in db_old_path.iterdir():
                db_old_file_path.chmod(DIR_PERMISSIONS if db_old_file_path.is_dir() else FILE_PERMISSIONS)
        except:
            sys.exit(f'ERROR: cannot set read|write|execute permissions on old database! path={db_old_path}, owner={db_old_path.owner()}, group={db_old_path.group()}, permissions={oct(db_old_path.stat().st_mode )[-3:]}')
        try:
            shutil.rmtree(db_old_path)
        except:
            sys.exit(f'ERROR: cannot remove old database! path={db_old_path}, owner={db_old_path.owner()}, group={db_old_path.group()}, permissions={oct(db_old_path.stat().st_mode )[-3:]}')
        db_old_path.mkdir()

        try:
            db_new_path.chmod(DIR_PERMISSIONS)  # set write permissions on db_new_path directory
            for db_new_file_path in db_new_path.iterdir():
                db_new_file_path.chmod(DIR_PERMISSIONS if db_new_file_path.is_dir() else FILE_PERMISSIONS)
        except:
            sys.exit(f'ERROR: cannot set read|write|execute permissions on new database! path={db_new_path}, owner={db_new_path.owner()}, group={db_new_path.group()}, permissions={oct(db_new_path.stat().st_mode )[-3:]}')
        try:
            for db_new_file_path in db_new_path.iterdir():  # move new db files into old (existing) db directory
                name = db_new_file_path.name
                shutil.move(db_new_file_path, db_old_path.joinpath(name))
        except:
            sys.exit(f'ERROR: cannot move new database to existing path! new-path={db_new_path}, existing-path={db_old_path.parent}')
        shutil.rmtree(tmp_path)

        try:
            db_old_path.chmod(DIR_PERMISSIONS)  # set write permissions on old (existing) directory with updated content
            for db_old_file_path in db_old_path.iterdir():
                db_old_file_path.chmod(DIR_PERMISSIONS if db_old_file_path.is_dir() else FILE_PERMISSIONS)
        except:
            sys.exit(f'ERROR: cannot set read|write|execute permissions on new database! path={db_old_path}, owner={db_old_path.owner()}, group={db_old_path.group()}, permissions={oct(db_old_path.stat().st_mode )[-3:]}')

        print('\t... done')

        print('Update AMRFinderPlus database...')
        update_amrfinderplus_db(db_old_path)
        print('\t... done')

        print(f"\nRun Bakta using '--db {db_old_path}' or set a BAKTA_DB environment variable: 'export BAKTA_DB={db_old_path}'")
    elif(args.subcommand == 'kofam'):
        setup_kofam(cfg.check_output_path(args.output, True))
    else:
        parser.print_help()
        sys.exit('Error: no subcommand provided!')


def update_amrfinderplus_db(db_path: Path):
    amrfinderplus_db_path = db_path.joinpath('amrfinderplus-db')
    cmd = [
        'amrfinder_update',
        '--database', str(amrfinderplus_db_path),
        '--force_update'
    ]
    log.debug('cmd=%s', cmd)
    proc = sp.run(
        cmd,
        stdout=sp.PIPE,
        stderr=sp.PIPE,
        universal_newlines=True
    )
    if(proc.returncode != 0):
        log.debug('stdout=\'%s\', stderr=\'%s\'', proc.stdout, proc.stderr)
        log.warning('AMRFinderPlus failed! amrfinder-error-code=%d', proc.returncode)
        sys.exit(f"ERROR: AMRFinderPlus failed! command: 'amrfinder_update --force_update --database {amrfinderplus_db_path}', error code: {proc.returncode}")


if __name__ == '__main__':
    main()
