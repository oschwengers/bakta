import argparse
import logging

import csv
import json

from pathlib import Path


parser = argparse.ArgumentParser(
    description='Extract oriC sequences from DoriC.'
)
parser.add_argument('--doric', action='store', help='Path to DoriC ori file.')
parser.add_argument('--fasta', action='store', help='Path to oriC fasta file.')
args = parser.parse_args()


doric_path = Path(args.doric).resolve()
fasta_path = Path(args.fasta)


logging.basicConfig(
    filename='bakta.db.log',
    filemode='a',
    format='%(name)s - EXPERT-SEQ - %(levelname)s - %(message)s',
    level=logging.DEBUG
)
log = logging.getLogger('ORI')


oris = 0
with (
    open(doric_path, mode="r", encoding="utf-8-sig", newline="") as fh_doric,
    open(fasta_path, mode="w", encoding="utf-8") as fh_fasta,
):
    reader = csv.DictReader(fh_doric)
    for row in reader:
        if row.get("domain", "").strip().lower() == "archaea":  # Filter out Archaea
            continue

        ori_id = row.get("ori_id", "").strip()
        orics_raw = row.get("orics", "").strip()
        if not ori_id or not orics_raw:
            continue

        for entry in json.loads(orics_raw):  # Parse JSON and write only the first valid oric_seq
            seq = entry.get("oric_seq", "").strip().upper()
            if seq:
                fh_fasta.write(f">{ori_id}\n{seq}\n")
                oris += 1
                break

print(f'\tstored ORI sequences: {oris}')
log.debug('summary: ORI sequences=%i', oris)
