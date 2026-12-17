import json
import logging
import re
import sys

from pathlib import Path
from typing import Dict, Optional, Sequence

import pyhmmer
from pyhmmer.easel import AA, DigitalSequenceBlock, TextSequenceBlock, TextSequence

import bakta.config as cfg
import bakta.constants as bc
import bakta.features.annotation as anno
import bakta.features.orf as orf


############################################################################
# KOfam directory files, created via 'bakta_db kofam'
############################################################################
FILE_HMMS = 'kofam.h3m'
FILE_KOS = 'kofam.tsv'
FILE_VERSION = 'version.json'
KOS_HEADER = ['knum', 'threshold', 'score_type', 'definition', 'ecs']

SCORE_TYPE_FULL = 'full'
SCORE_TYPE_DOMAIN = 'domain'
METHOD_THRESHOLD = 'threshold'
METHOD_RESCUE = 'rescue'

RE_UNINFORMATIVE_DEFINITION = re.compile(r'(?:uncharacteri[sz]ed|hypothetical) protein', flags=re.IGNORECASE)


log = logging.getLogger('KOFAM')


def check(kofam_path: Path) -> dict:
    """Check if the KOfam directory contains all necessary files and return its version information."""
    for file_name in [FILE_HMMS, FILE_KOS, FILE_VERSION]:
        cfg.check_readability('KOfam', kofam_path.joinpath(file_name))
        cfg.check_content_size('KOfam', kofam_path.joinpath(file_name))
    with kofam_path.joinpath(FILE_VERSION).open() as fh:
        kofam_info = json.load(fh)
    log.info('detected: date=%s, models=%i', kofam_info['date'], kofam_info['models'])
    return kofam_info


def load_kos(kos_path: Path) -> Dict[str, dict]:
    """Read thresholds and definitions of all KOs."""
    kos = {}
    with kos_path.open() as fh:
        next(fh)  # skip header
        for line in fh:
            (knum, threshold, score_type, definition, ecs) = line.rstrip('\n').split('\t')
            kos[knum] = {
                'threshold': float(threshold),
                'score_type': score_type,
                'definition': definition,
                'ecs': ecs.split(',') if ecs != '' else []
            }
    log.info('loaded KOs: %i', len(kos))
    return kos


def classify_hit(score: float, evalue: float, threshold: float) -> Optional[str]:
    """
    Classify a hit as either above its KEGG threshold or as a rescue candidate.
    Criteria follow anvi'o's anvi-run-kegg-kofams: the KEGG threshold is the only criterion for regular hits.
    """
    if(score >= threshold):
        return METHOD_THRESHOLD
    elif(evalue <= bc.KOFAM_RESCUE_EVALUE  and  score > bc.KOFAM_RESCUE_SCORE_FRACTION * threshold):
        return METHOD_RESCUE
    else:
        return None


def select_hits(hits: Sequence[dict], rescue: bool=True) -> Sequence[dict]:
    """
    Select the KO assignments of a single CDS from its classified hits.
    All hits above their KEGG threshold are assigned. If there are none, rescue candidates are
    assigned only if all of them agree on the same KO.
    """
    threshold_hits = [hit for hit in hits if hit['method'] == METHOD_THRESHOLD]
    if(len(threshold_hits) > 0):
        return sorted(threshold_hits, key=lambda k: k['score'], reverse=True)
    if(rescue  and  len({hit['id'] for hit in hits}) == 1):
        return [min(hits, key=lambda k: k['evalue'])]
    return []


def search(cdss: Sequence[dict], kofam_path: Path, rescue: bool=True) -> Sequence[dict]:
    """Search CDSs against all KOfam HMMs and store assigned KOs."""
    kos = load_kos(kofam_path.joinpath(FILE_KOS))
    orf_by_aa_digest = orf.get_orf_dictionary(cdss)
    hits_by_aa_digest = {}
    alphabet: "AA" = pyhmmer.easel.Alphabet.amino()
    proteins: "DigitalSequenceBlock[AA]" = TextSequenceBlock(TextSequence(sequence=cds['aa'], name=orf.get_orf_key(cds)) for cds in cdss).digitize(alphabet)
    with pyhmmer.plan7.HMMFile(kofam_path.joinpath(FILE_HMMS), alphabet=alphabet) as hmms_fh:
        # do not use bit cutoffs here: hits below the KEGG thresholds are required for the rescue
        for top_hits in pyhmmer.hmmsearch(hmms_fh, proteins, cpus=cfg.threads):
            knum = top_hits.query.name
            ko = kos.get(knum, None)
            if(ko is None):
                log.error('unknown KO in HMM file! ko=%s', knum)
                sys.exit(f"ERROR: KO ({knum}) missing in KOfam list! Please, recreate the KOfam directory via 'bakta_db kofam'.")
            for top_hit in top_hits.reported:
                domain = top_hit.best_domain
                if(ko['score_type'] == SCORE_TYPE_DOMAIN):
                    (score, evalue) = (domain.score, domain.i_evalue)
                else:
                    (score, evalue) = (top_hit.score, top_hit.evalue)
                score = round(score, 1)  # KEGG thresholds refer to scores as printed by HMMER
                method = classify_hit(score, evalue, ko['threshold'])
                if(method is None):
                    continue
                aa_identifier = top_hit.name
                alignment = domain.alignment
                hits_by_aa_digest.setdefault(aa_identifier, []).append({
                    'id': knum,
                    'definition': ko['definition'],
                    'ecs': ko['ecs'],
                    'method': method,
                    'score_type': ko['score_type'],
                    'score': score,
                    'threshold': ko['threshold'],
                    'evalue': evalue,
                    'query_cov': (alignment.target_to - alignment.target_from + 1) / len(orf_by_aa_digest[aa_identifier]['aa']),
                    'subject_cov': (alignment.hmm_to - alignment.hmm_from + 1) / top_hits.query.M
                })

    cdss_found = []
    for aa_identifier, hits in hits_by_aa_digest.items():
        cds = orf_by_aa_digest[aa_identifier]
        selected_hits = select_hits(hits, rescue=rescue)
        if(len(selected_hits) == 0):
            log.debug(
                'ambiguous or disabled rescue: seq=%s, start=%i, stop=%i, strand=%s, kos=%s',
                cds['sequence'], cds['start'], cds['stop'], cds['strand'], [hit['id'] for hit in hits]
            )
            continue
        cds['kofam'] = selected_hits
        cdss_found.append(cds)
        for hit in selected_hits:
            log.info(
                'hit: seq=%s, start=%i, stop=%i, strand=%s, ko=%s, method=%s, score-type=%s, score=%0.1f, threshold=%0.1f, evalue=%1.1e, definition=%s',
                cds['sequence'], cds['start'], cds['stop'], cds['strand'], hit['id'], hit['method'], hit['score_type'], hit['score'], hit['threshold'], hit['evalue'], hit['definition']
            )
    log.info('found=%i, rescued=%i', len(cdss_found), len([cds for cds in cdss_found if cds['kofam'][0]['method'] == METHOD_RESCUE]))
    return cdss_found


def annotate(cdss: Sequence[dict]) -> Sequence[dict]:
    """
    Add assigned KOs to fully annotated CDSs and return those named by a KO.
    Existing gene symbols and products are never changed. Only hypothetical CDSs are named by their best informative KO.
    """
    cdss_named = []
    for cds in cdss:
        hits = cds.get('kofam', [])
        db_xrefs = set(cds.get('db_xrefs', [])) - get_precomputed_kos(cds)
        for hit in hits:
            db_xrefs.add(f"{bc.DB_XREF_KOFAM}:{hit['id']}")
            db_xrefs.update([f'{bc.DB_XREF_EC}:{ec}' for ec in hit['ecs']])
        cds['db_xrefs'] = sorted(db_xrefs)

        if('hypothetical' in cds):
            for hit in hits:  # sorted by score
                if(RE_UNINFORMATIVE_DEFINITION.fullmatch(hit['definition']) is None  and  anno.annotate_hypothetical(cds, hit['definition'])):
                    hit['names_product'] = True
                    cdss_named.append(cds)
                    log.info(
                        'named hypothetical: seq=%s, start=%i, stop=%i, strand=%s, ko=%s, gene=%s, product=%s',
                        cds['sequence'], cds['start'], cds['stop'], cds['strand'], hit['id'], cds['gene'], cds['product']
                    )
                    break
    log.info('named hypotheticals=%i', len(cdss_named))
    return cdss_named


def get_precomputed_kos(cds: dict) -> set:
    """Get KO DbXrefs of the pre-annotated PSC which are superseded by the runtime search."""
    prefix = f'{bc.DB_XREF_KOFAM}:'
    precomputed = set()
    for psc in [cds.get('psc', None), cds.get(bc.PSEUDOGENE, {}).get('psc', None)]:
        if(psc):
            precomputed.update([db_xref for db_xref in psc.get('db_xrefs', []) if db_xref.startswith(prefix)])
    for hit in cds.get('expert', []):  # keep KOs provided by expert systems, e.g. user proteins
        precomputed.difference_update(hit.get('db_xrefs', []))
    return precomputed
