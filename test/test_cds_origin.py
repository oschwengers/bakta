import pytest

from bakta import constants as bc
from bakta.features import cds as feat_cds


# Origin of the Asgard MAG Hod-007, rotated by dnaapler to its orc1/cdc6 gene:
# the sequence starts with the ORC1 ATG, and the in-frame codons upstream
# across the origin (genome end) read ...TAA TAT ACG AAG CTG GTT ATT AAA,
# i.e. a stop codon 24 nt upstream without any alternative start codon.
HOD007_HEAD = 'ATGAATGATGAATCACTAGATGACATCTTAGAT'
HOD007_TAIL = 'TAGAAAGAAAGACTGGTATTACGTATGGAAAATGTATAATATACGAAGCTGGTTATTAAA'
FILLER = 'C' * 300


def sequence(nt: str, complete: bool=True, topology: str=bc.TOPOLOGY_CIRCULAR) -> dict:
    return {'id': 'contig_1', 'nt': nt, 'length': len(nt), 'complete': complete, 'topology': topology}


def forward_cds(truncated: str=bc.FEATURE_END_5_PRIME, start: int=1) -> dict:
    return {'start': start, 'stop': start + 98, 'strand': bc.STRAND_FORWARD, 'truncated': truncated}


def reverse_cds(length: int, truncated: str=bc.FEATURE_END_5_PRIME) -> dict:
    return {'start': length - 98, 'stop': length, 'strand': bc.STRAND_REVERSE, 'truncated': truncated}


def test_forward_genuine_start_hod007():
    seq = sequence(HOD007_HEAD + FILLER + HOD007_TAIL)
    assert feat_cds.has_genuine_start_at_origin(forward_cds(), seq, 11)


def test_forward_alternative_upstream_start():
    # in-frame ATG upstream across the origin before any stop -> ORF may be longer
    seq = sequence(HOD007_HEAD + FILLER + 'TAA' + 'ATG' + 'AAA')
    assert not feat_cds.has_genuine_start_at_origin(forward_cds(), seq, 11)


@pytest.mark.parametrize('start_codon', ['GTG', 'TTG'])
def test_forward_alternative_start_codons(start_codon):
    seq = sequence(start_codon + HOD007_HEAD[3:] + FILLER + HOD007_TAIL)
    assert feat_cds.has_genuine_start_at_origin(forward_cds(), seq, 11)


def test_forward_no_start_codon():
    # first codon is no start codon -> real edge/truncated gene
    seq = sequence('AAA' + HOD007_HEAD[3:] + FILLER + HOD007_TAIL)
    assert not feat_cds.has_genuine_start_at_origin(forward_cds(), seq, 11)


def test_translation_table_stop_codons():
    # TGA is a stop codon in table 11, but tryptophan in table 4
    seq = sequence(HOD007_HEAD + FILLER + 'TAA' + 'ATG' + 'TGA')
    assert feat_cds.has_genuine_start_at_origin(forward_cds(), seq, 11)
    assert not feat_cds.has_genuine_start_at_origin(forward_cds(), seq, 4)


def test_reverse_genuine_start():
    # minus strand gene ending at the last base: start codon = revcomp(CAT) = ATG,
    # first upstream codon across the origin = revcomp(TTA) = TAA (stop)
    nt = 'TTA' + FILLER + 'CAT'
    assert feat_cds.has_genuine_start_at_origin(reverse_cds(len(nt)), sequence(nt), 11)


def test_reverse_alternative_upstream_start():
    # first upstream codon across the origin = revcomp(CAT) = ATG (alternative start)
    nt = 'CATTTA' + FILLER + 'CAT'
    assert not feat_cds.has_genuine_start_at_origin(reverse_cds(len(nt)), sequence(nt), 11)


def test_no_upstream_stop():
    # no in-frame stop or start upstream within the scanned region -> keep truncated
    nt = HOD007_HEAD + 'CCC' * 200
    assert not feat_cds.has_genuine_start_at_origin(forward_cds(), sequence(nt), 11)


@pytest.mark.parametrize(
    'cds, seq',
    [
        (forward_cds(), sequence(HOD007_HEAD + FILLER + HOD007_TAIL, complete=False)),  # draft contig
        (forward_cds(), sequence(HOD007_HEAD + FILLER + HOD007_TAIL, topology=bc.TOPOLOGY_LINEAR)),  # linear replicon
        (forward_cds(truncated=bc.FEATURE_END_3_PRIME), sequence(HOD007_HEAD + FILLER + HOD007_TAIL)),  # wrong end
        (forward_cds(truncated=bc.FEATURE_END_BOTH), sequence(HOD007_HEAD + FILLER + HOD007_TAIL)),  # both ends open
        (forward_cds(start=4), sequence(HOD007_HEAD + FILLER + HOD007_TAIL))  # not at the origin
    ]
)
def test_not_applicable(cds, seq):
    assert not feat_cds.has_genuine_start_at_origin(cds, seq, 11)
