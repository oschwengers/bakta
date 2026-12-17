import gzip
import json
import tarfile

from pathlib import Path
from subprocess import run

import pyhmmer
import pytest

import bakta.config as cfg
import bakta.constants as bc
import bakta.db as db
import bakta.io.tsv as tsv
import bakta.kofam as kofam


# CDSs of test/data/NC_002127.1.fna, all hypothetical using test/db
AA_1 = 'SSASSCSFSHMVACSSASSASSFSSSVRLWLFMNPAMLSAVCCCLFIFLFSPFCLSSASCDYIAHHFSTVLPPVFCRRTFQSDNTVTAKKQQCFVGNSNLQTGQDVQLLYRAYMHAITITLVRASPRHPMSDTEPCFMTKRSGSNTRRRAISRPVRLTAEEDQEIRKRAAECGKTVSGFLRAAALGKKVNSLTDDRVLKEVMRLGALQKKLFIDGKRVGDREYAEVLIAITEYHRALLSRLMAD'
AA_2 = 'MKKDKKYQIEAIKNKDKTLFIVYATDIYSPSEFFSKIESDLKKKKSKGDVFFDLIIPNGGKKDRYVYTSFNGEKFSSYTLNKVTKTDEYNDLSELSASFFKKNFDKINVNLLSKATSFALKKGIPI'
AA_3 = 'MAQNPFKALNINIDKIESALTQNGVTNYSSNVKNERETHISGTYKGIDFLIKLMPSGGNTTIGRASGQNNTYFDEIALIIKENCLYSDTKNFEYTIPKFSDDDRANLFEFLSEEGITITEDNNNDPNCKHQYIMTTSNGDRVRAKIYKRGSIQFQGKYLQIASLINDFMCSILNMKEIVEQKNKEFNVDIKKETIESELHSKLPKSIDKIHEDIKKQLSCSLIMKKIDVEMEDYSTYCFSALRAIEGFIYQILNDVCNPSSSKNLGEYFTENKPKYIIREIHQETINGEIAEVLCECYTYWHENRHGLFHMKPGIADTKTINKLESIAIIDTVCQLIDGGVARLKL'

KO_LIST_HEADER = 'knum\tthreshold\tscore_type\tprofile_type\tF-measure\tnseq\tnseq_used\talen\tmlen\teff_nseq\tre/pos\tdefinition'
SKIP_PARAMETERS = ['--skip-trna', '--skip-tmrna', '--skip-rrna', '--skip-ncrna', '--skip-ncrna-region', '--skip-crispr', '--skip-sorf', '--skip-ori', '--skip-gap']


def hit(knum, score, threshold, evalue=1e-20):
    return {'id': knum, 'score': score, 'evalue': evalue, 'method': kofam.classify_hit(score, evalue, threshold)}


def create_cds(aa=AA_3, **kwargs):
    return {
        'type': bc.FEATURE_CDS, 'sequence': 'contig_1', 'start': 1, 'stop': 3 * len(aa), 'strand': '+', 'locus': 'LOCUS_1',
        'aa': aa, 'aa_hexdigest': 'digest', 'db_xrefs': ['SO:0001217'], **kwargs
    }


def create_kofam_hit(knum='K90001', definition='test replication protein', ecs=(), score=100.):
    return {
        'id': knum, 'definition': definition, 'ecs': list(ecs), 'method': kofam.METHOD_THRESHOLD, 'score_type': 'full',
        'score': score, 'threshold': 50., 'evalue': 1e-30, 'query_cov': 0.9, 'subject_cov': 0.8
    }


@pytest.fixture(scope='module')
def kofam_source(tmp_path_factory):
    """Mock KOfam downloads by single sequence HMMs built from test CDSs."""
    path = tmp_path_factory.mktemp('kofam-source')
    alphabet = pyhmmer.easel.Alphabet.amino()
    builder = pyhmmer.plan7.Builder(alphabet)
    background = pyhmmer.plan7.Background(alphabet)
    profiles_path = path.joinpath('profiles')
    profiles_path.mkdir()
    scores = {}
    for knum, aa in [('K90001', AA_3), ('K90002', AA_2), ('K90003', AA_1), ('K90004', AA_1)]:
        seq = pyhmmer.easel.TextSequence(name=knum, sequence=aa).digitize(alphabet)
        hmm, _, _ = builder.build(seq, background)
        with profiles_path.joinpath(f'{knum}.hmm').open('wb') as fh:
            hmm.write(fh)
        top_hits = next(pyhmmer.hmmsearch(hmm, pyhmmer.easel.DigitalSequenceBlock(alphabet, [seq])))
        scores[knum] = top_hits[0].best_domain.score
    rows = [
        ('K90001', '50.00', 'full', 'test replication protein [EC:1.1.1.1 2.7.7.-]'),
        ('K90002', '50.00', 'full', 'uncharacterized protein'),
        ('K90003', f"{scores['K90003'] / 0.9:.2f}", 'domain', 'test subunit A" protein'),  # requires rescue
        ('K90004', '-', '-', 'KO without KEGG threshold')
    ]
    with gzip.open(path.joinpath('ko_list.gz'), 'wt') as fh:
        fh.write(KO_LIST_HEADER + '\n')
        for (knum, threshold, score_type, definition) in rows:
            fh.write('\t'.join([knum, threshold, score_type, 'all', '0.9', '1', '1', '1', '1', '1', '0.59', definition]) + '\n')
    with tarfile.open(path.joinpath('profiles.tar.gz'), 'w:gz') as tar_file:
        tar_file.add(profiles_path, arcname='profiles')
    return path


@pytest.fixture(scope='module')
def kofam_path(kofam_source, tmp_path_factory):
    path = tmp_path_factory.mktemp('kofam')
    assert db.build_kofam(kofam_source.joinpath('ko_list.gz'), kofam_source.joinpath('profiles.tar.gz'), path) == 3
    path.joinpath(kofam.FILE_VERSION).write_text(json.dumps({'date': '2026-01-01', 'models': 3}))
    return path


@pytest.mark.parametrize(
    'score, evalue, expected',
    [
        (100.0, 1e-20, kofam.METHOD_THRESHOLD),  # threshold is inclusive
        (100.0, 1., kofam.METHOD_THRESHOLD),  # no evalue criterion above the threshold
        (99.9, 1e-20, kofam.METHOD_RESCUE),
        (99.9, 1e-5, kofam.METHOD_RESCUE),  # max evalue is inclusive
        (99.9, 1.1e-5, None),
        (75.1, 1e-20, kofam.METHOD_RESCUE),
        (75.0, 1e-20, None),  # min score fraction is exclusive
    ]
)
def test_classify_hit(score, evalue, expected):
    assert kofam.classify_hit(score, evalue, 100.0) == expected


@pytest.mark.parametrize(
    'hits, rescue, expected',
    [
        ([hit('K1', 100, 90), hit('K2', 200, 90)], True, ['K2', 'K1']),  # all hits above the threshold, best first
        ([hit('K1', 100, 90), hit('K2', 200, 210)], True, ['K1']),  # no rescue if there is a regular hit
        ([hit('K1', 80, 90)], True, ['K1']),  # rescue
        ([hit('K1', 80, 90), hit('K2', 85, 90)], True, []),  # no rescue of ambiguous hits
        ([hit('K1', 80, 90)], False, []),  # rescue disabled
        ([hit('K1', 100, 90), hit('K2', 85, 90)], False, ['K1'])
    ]
)
def test_select_hits(hits, rescue, expected):
    assert [h['id'] for h in kofam.select_hits(hits, rescue=rescue)] == expected


def test_build(kofam_path):
    kos = kofam.load_kos(kofam_path.joinpath(kofam.FILE_KOS))
    assert list(kos.keys()) == ['K90001', 'K90002', 'K90003']
    assert kos['K90001']['definition'] == 'test replication protein'
    assert kos['K90001']['ecs'] == ['1.1.1.1', '2.7.7.-']
    assert kos['K90002']['ecs'] == []
    assert kos['K90003']['definition'] == 'test subunit A" protein'
    assert kos['K90003']['score_type'] == 'domain'


def test_build_truncated_download(kofam_source, tmp_path):
    profiles_path = tmp_path.joinpath('profiles.tar.gz')
    data = kofam_source.joinpath('profiles.tar.gz').read_bytes()
    profiles_path.write_bytes(data[:len(data) // 2])
    with pytest.raises((EOFError, OSError, ValueError, tarfile.TarError)):
        db.build_kofam(kofam_source.joinpath('ko_list.gz'), profiles_path, tmp_path)


def test_search(kofam_path, monkeypatch):
    monkeypatch.setattr(cfg, 'threads', 1)
    cdss = [create_cds(aa, start=i, aa_hexdigest=str(i)) for i, aa in enumerate([AA_1, AA_2, AA_3, 'M' + 'AG' * 50])]
    assert len(kofam.search(cdss, kofam_path)) == 3
    assert [(h['id'], h['method']) for h in cdss[0]['kofam']] == [('K90003', kofam.METHOD_RESCUE)]
    assert [(h['id'], h['method']) for h in cdss[2]['kofam']] == [('K90001', kofam.METHOD_THRESHOLD)]
    assert cdss[2]['kofam'][0]['query_cov'] == pytest.approx(1, abs=0.05)
    assert 'kofam' not in cdss[3]

    cdss = [create_cds(AA_1)]
    assert len(kofam.search(cdss, kofam_path, rescue=False)) == 0
    assert 'kofam' not in cdss[0]


def test_annotate_keeps_existing_annotation():
    cds = create_cds(gene='abcD', genes=['abcD'], product='existing product', kofam=[create_kofam_hit(ecs=['1.1.1.1'])])
    assert kofam.annotate([cds]) == []
    assert (cds['gene'], cds['product']) == ('abcD', 'existing product')
    assert cds['db_xrefs'] == ['EC:1.1.1.1', 'KEGG:K90001', 'SO:0001217']


@pytest.mark.parametrize(
    'definitions, expected',
    [
        (['test replication protein'], 'test replication protein'),
        (['uncharacterized protein'], None),
        (['uncharacterized protein', 'test replication protein'], 'test replication protein'),  # best informative hit
        (['uncharacterized membrane protein'], 'uncharacterized membrane protein'),
        ([], None)
    ]
)
def test_annotate_hypotheticals(definitions, expected):
    cds = create_cds(hypothetical=True, gene=None, genes=[], product=bc.HYPOTHETICAL_PROTEIN)
    cds['kofam'] = [create_kofam_hit(f'K{i}', definition) for i, definition in enumerate(definitions)]
    kofam.annotate([cds])
    assert cds['product'] == (expected if expected else bc.HYPOTHETICAL_PROTEIN)
    assert ('hypothetical' in cds) == (expected is None)
    assert len([db_xref for db_xref in cds['db_xrefs'] if db_xref.startswith('KEGG:')]) == len(definitions)


def test_annotate_precomputed_kos():
    # superseded by runtime KOs
    cds = create_cds(product='existing product', psc={'db_xrefs': ['KEGG:K00009']}, kofam=[create_kofam_hit()])
    cds['db_xrefs'].append('KEGG:K00009')
    kofam.annotate([cds])
    assert cds['db_xrefs'] == ['KEGG:K90001', 'SO:0001217']

    # provided by the user
    cds = create_cds(product='existing product', psc={'db_xrefs': ['KEGG:K00009']}, expert=[{'db_xrefs': ['KEGG:K00009']}])
    cds['db_xrefs'].append('KEGG:K00009')
    kofam.annotate([cds])
    assert cds['db_xrefs'] == ['KEGG:K00009', 'SO:0001217']


@pytest.mark.parametrize('expert', [[], [{'rank': 50, 'product': None, 'db_xrefs': ['foo:bar']}]])
def test_inference(expert, tmp_path, monkeypatch):
    monkeypatch.setattr(cfg, 'db_info', {'major': 6, 'minor': 0, 'type': 'full'})
    cds = create_cds(hypothetical=True, gene=None, genes=[], product=bc.HYPOTHETICAL_PROTEIN, kofam=[create_kofam_hit()])
    if(expert):
        cds['expert'] = expert
    kofam.annotate([cds])
    path = tmp_path.joinpath('inference.tsv')
    tsv.write_feature_inferences([{'id': 'contig_1'}], {'contig_1': [cds]}, path)
    assert path.read_text().splitlines()[-1].split('\t')[6:] == ['100.0', '1.0e-30', '0.900', '0.800', '-', 'KEGG:K90001']


def read_tsv(path):
    return [line.split('\t') for line in path.read_text().splitlines() if not line.startswith('#')]


@pytest.mark.parametrize('db_path', ['test/db', 'test/db-light'])
def test_bakta(db_path, kofam_path, tmp_path):
    user_proteins_path = tmp_path.joinpath('user.faa')
    user_proteins_path.write_text(f'>user-1 abcD~~~user product~~~\n{AA_2}\n')
    output_path = tmp_path.joinpath('out')
    proc = run(['bin/bakta', '--db', db_path, '--output', output_path, '--prefix', 'test', '--kofam', kofam_path, '--proteins', user_proteins_path] + SKIP_PARAMETERS + ['test/data/NC_002127.1.fna'])
    assert proc.returncode == 0

    (cds_1, cds_2, cds_3) = read_tsv(output_path.joinpath('test.tsv'))
    assert cds_1[7] == "(5' truncated) test subunit A\" protein"
    assert 'KEGG:K90003' in cds_1[8]
    assert (cds_2[6], cds_2[7]) == ('abcD', 'user product')  # existing annotations are not replaced
    assert 'KEGG:K90002' in cds_2[8]
    assert cds_3[7] == 'test replication protein'
    assert cds_3[8] == 'EC:1.1.1.1, EC:2.7.7.-, KEGG:K90001'
    rows = read_tsv(output_path.joinpath('test.kofam.tsv'))
    assert [(row[2], row[5], row[10]) for row in rows] == [('K90003', 'rescue', 'yes'), ('K90002', 'threshold', 'no'), ('K90001', 'threshold', 'yes')]

    # recreate output files from JSON
    io_path = tmp_path.joinpath('io')
    proc = run(['bin/bakta_io', '--output', io_path, '--prefix', 'test', output_path.joinpath('test.json')])
    assert proc.returncode == 0
    for suffix in ['tsv', 'kofam.tsv', 'inference.tsv']:
        assert read_tsv(io_path.joinpath(f'test.{suffix}')) == read_tsv(output_path.joinpath(f'test.{suffix}'))


def test_bakta_proteins(kofam_path, tmp_path):
    input_path = tmp_path.joinpath('input.faa')
    input_path.write_text(f'>protein-1\n{AA_1}\n>protein-3\n{AA_3}\n')
    output_path = tmp_path.joinpath('out')
    proc = run(['bin/bakta_proteins', '--db', 'test/db', '--output', output_path, '--prefix', 'test', '--kofam', kofam_path, '--kofam-skip-rescue', input_path])
    assert proc.returncode == 0
    lines = output_path.joinpath('test.tsv').read_text().splitlines()
    assert lines[2].split('\t')[-1] == 'KEGG'
    assert [(line.split('\t')[3], line.split('\t')[-1]) for line in lines[3:]] == [('hypothetical protein', ''), ('test replication protein', 'K90001')]
    assert len(read_tsv(output_path.joinpath('test.kofam.tsv'))) == 1


@pytest.mark.parametrize('kofam_dir', ['', 'test/foo', 'test/data/empty', 'test/data'])
def test_kofam_failing(kofam_dir, tmp_path):
    proc = run(['bin/bakta', '--db', 'test/db', '--output', tmp_path.joinpath('out'), '--kofam', kofam_dir, '--skip-plot'] + SKIP_PARAMETERS + ['test/data/NC_002127.1.fna'])
    assert proc.returncode != 0
