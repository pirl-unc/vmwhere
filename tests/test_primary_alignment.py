import pysam
import pytest
from vmwhere.genotyper import is_primary_alignment


def make_read(flag):
    read = pysam.AlignedSegment()
    read.query_name = "read"
    read.flag = flag
    return read


@pytest.mark.parametrize(
    "flag, expected",
    [
        (0, True),      # primary, forward strand
        (16, True),     # primary, reverse strand
        (256, False),   # secondary
        (272, False),   # secondary, reverse strand
        (2048, False),  # supplementary
        (2064, False),  # supplementary, reverse strand
        (4, False),     # unmapped
    ],
)
def test_only_primary_alignments_are_used(flag, expected):
    assert is_primary_alignment(make_read(flag)) is expected
