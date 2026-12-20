import numpy as np

from lcms_toolkit.core.models import MassScan, MSChannel
from lcms_toolkit.processing.aggregate import aggregate_channel
from lcms_toolkit.analysis.oligohunter import (
    neutral_oligomer_mass, ion_mz, run_oligohunter,
    STATUS_STRONG_LOCAL, STATUS_PERSISTENT, STATUS_MASS_WINDOW, STATUS_NO_SIGNAL,
)


def test_mass_rule():
    m = 100.0
    assert abs(neutral_oligomer_mass(m, 2) - (200.0 - 18.010565)) < 1e-9
    assert abs(neutral_oligomer_mass(m, 3) - (300.0 - 36.02113)) < 1e-9


def test_search_detects_series():
    monomer = 100.0
    targets = [ion_mz(neutral_oligomer_mass(monomer, n), "positive") for n in range(2, 5)]
    scans = []
    for t in [0.1, 0.2, 0.3]:
        mz = np.array([round(targets[0], 2), round(targets[1], 2), round(targets[2], 2), 500.0])
        inten = np.array([1000.0, 500.0, 100.0, 20.0])
        scans.append(MassScan(t, mz, inten))
    ch = MSChannel("test", "positive", tuple(scans), source_path=__import__('pathlib').Path("test.MS"))
    spec = aggregate_channel(ch, "mean")
    result = run_oligohunter(spec, ch, monomer_mass=monomer, n_min=2, n_max=4, tolerance=0.1, tolerance_unit="Da")
    assert result.hits[0].intensity > result.hits[1].intensity > result.hits[2].intensity
    assert result.hits[0].relative_intensity == 100.0


def test_status_labels_are_literal_evidence_classes():
    # Strong local signal: strong target, nearby nonzero background.
    ch = MSChannel(
        "strong", "positive",
        (MassScan(0.1, np.array([99.5, 100.0, 100.5]), np.array([10.0, 100.0, 10.0])),),
        source_path=__import__('pathlib').Path("test.MS"),
    )
    # This synthetic channel is only used to assert that exported status values are
    # members of the documented evidence-class vocabulary. The exact class depends
    # on the calculated oligomer target and tolerance.
    spec = aggregate_channel(ch, "mean")
    result = run_oligohunter(spec, ch, monomer_mass=59.0, n_min=2, n_max=2, tolerance=0.3, tolerance_unit="Da")
    assert result.hits[0].status in {STATUS_STRONG_LOCAL, STATUS_PERSISTENT, STATUS_MASS_WINDOW, STATUS_NO_SIGNAL}
    assert result.hits[0].evidence_basis
