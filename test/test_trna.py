import pytest

from Bio.SeqFeature import CompoundLocation, FeatureLocation

from bakta.features import t_rna
from bakta.io import insdc


# Intron columns as reported by tRNAscan-SE 2.0 (-A) for archaeal tRNAs of
# the Asgard MAG Hod-007: a two-intron tRNA-Arg(GCG) on the forward strand,
# a single-intron tRNA-Pro(CGG) on the reverse strand (begin > end) and an
# intron-less tRNA (0/0).
@pytest.mark.parametrize(
    'begins, ends, expected',
    [
        ('0', '0', []),
        ('37599', '37621', [{'start': 37599, 'stop': 37621}]),
        ('4355520', '4355492', [{'start': 4355492, 'stop': 4355520}]),
        ('4194514,4194557', '4194542,4194584', [{'start': 4194514, 'stop': 4194542}, {'start': 4194557, 'stop': 4194584}]),
        (' 4194514,4194557 ', ' 4194542,4194584 ', [{'start': 4194514, 'stop': 4194542}, {'start': 4194557, 'stop': 4194584}]),
        ('4194557,4194514', '4194584,4194542', [{'start': 4194514, 'stop': 4194542}, {'start': 4194557, 'stop': 4194584}])  # unsorted input
    ]
)
def test_parse_introns(begins, ends, expected):
    assert t_rna.parse_introns(begins, ends) == expected


def test_parse_introns_unequal():
    with pytest.raises(ValueError):
        t_rna.parse_introns('4194514,4194557', '4194542')


@pytest.mark.parametrize(
    'trna_type, expected',
    [
        ('iMet', ('Met', True)),
        ('Met', ('Met', False)),
        ('fMet', ('fMet', False)),
        ('Ile2', ('Ile2', False)),
        ('Undet', ('Undet', False))
    ]
)
def test_normalize_trna_type(trna_type, expected):
    assert t_rna.normalize_trna_type(trna_type) == expected


def test_intron_location_none():
    location = insdc.create_intron_location(99, 200, 1, [])
    assert location == FeatureLocation(99, 200, strand=1)


def test_intron_location_single():
    # tRNA 100..200 (1-based), intron 140..150 -> join(100..139,151..200)
    location = insdc.create_intron_location(99, 200, 1, [{'start': 140, 'stop': 150}])
    assert isinstance(location, CompoundLocation)
    assert [(int(p.start), int(p.end)) for p in location.parts] == [(99, 139), (150, 200)]


def test_intron_location_two_forward():
    # tRNA-Arg(GCG) 4194475..4194606 with introns 4194514..4194542 and 4194557..4194584
    introns = t_rna.parse_introns('4194514,4194557', '4194542,4194584')
    location = insdc.create_intron_location(4194474, 4194606, 1, introns)
    assert isinstance(location, CompoundLocation)
    assert [(int(p.start), int(p.end)) for p in location.parts] == [(4194474, 4194513), (4194542, 4194556), (4194584, 4194606)]
    assert all(p.strand == 1 for p in location.parts)
    assert len(location) == 132 - (4194542 - 4194514 + 1) - (4194584 - 4194557 + 1)  # mature tRNA length


def test_intron_location_two_reverse():
    # minus strand: exons in biological order, i.e. reversed
    introns = [{'start': 140, 'stop': 150}, {'start': 170, 'stop': 180}]
    location = insdc.create_intron_location(99, 200, -1, introns)
    assert [(int(p.start), int(p.end)) for p in location.parts] == [(180, 200), (150, 169), (99, 139)]
    assert all(p.strand == -1 for p in location.parts)


@pytest.mark.parametrize(
    'introns',
    [
        [{'start': 100, 'stop': 150}],  # intron starts at the tRNA start
        [{'start': 140, 'stop': 200}],  # intron ends at the tRNA end
        [{'start': 140, 'stop': 160}, {'start': 155, 'stop': 170}],  # overlapping introns
        [{'start': 140, 'stop': 250}]  # intron beyond the tRNA
    ]
)
def test_intron_location_invalid(introns):
    location = insdc.create_intron_location(99, 200, 1, introns)
    assert location == FeatureLocation(99, 200, strand=1)
