"""A missing primer3-py must stop the run immediately, not degrade it silently."""

from __future__ import annotations

import builtins
import logging

import pytest

from amplicon_primer_design import primer_design, primer_qc
from amplicon_primer_design.config import DesignConfig
from amplicon_primer_design.primer_qc import Primer3NotAvailableError
from amplicon_primer_design.windows import AmpliconWindow


@pytest.fixture
def primer3_unavailable(monkeypatch: pytest.MonkeyPatch):
    real_import = builtins.__import__

    def fake_import(name, *args, **kwargs):
        if name == "primer3" or name.startswith("primer3."):
            raise ImportError("No module named 'primer3'")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", fake_import)


def test_load_primer3_bindings_raises_actionable_error(primer3_unavailable):
    with pytest.raises(Primer3NotAvailableError) as excinfo:
        primer_qc.load_primer3_bindings()

    message = str(excinfo.value)
    assert "primer3-py" in message
    assert "pip install primer3-py" in message


def test_primer3_candidate_search_does_not_swallow_missing_dependency(primer3_unavailable):
    config = DesignConfig(fasta="target.fasta")
    config.target_amplicon_size = 100
    window = AmpliconWindow(
        amplicon_id="Amplicon_001",
        index=0,
        start=0,
        end=200,
        target_start=0,
        target_end=200,
        target_size=200,
    )

    with pytest.raises(Primer3NotAvailableError):
        primer_design._primer3_design_candidates(
            "ACGT" * 100,
            window,
            config,
            primer_design._relaxation_stages(config)[0],
            config.preferred_primer_length,
            logging.getLogger("test"),
            set(),
        )
