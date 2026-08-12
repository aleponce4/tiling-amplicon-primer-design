from __future__ import annotations

from functools import lru_cache
from typing import Any

DNA_BASES = frozenset("ACGT")
IUPAC_DNA_BASES = frozenset("ACGTRYSWKMBDHVN")
_REVCOMP = str.maketrans("ACGTRYSWKMBDHVNacgtryswkmbdhvn", "TGCAYRSWMKVHDBNtgcayrswmkvhdbn")


def normalize_sequence(sequence: str) -> str:
    return "".join(str(sequence).split()).upper()


def reverse_complement(sequence: str) -> str:
    return normalize_sequence(sequence).translate(_REVCOMP)[::-1]


def has_ambiguous_bases(sequence: str) -> bool:
    seq = normalize_sequence(sequence)
    return any(base not in DNA_BASES for base in seq)


def has_invalid_iupac_bases(sequence: str) -> bool:
    seq = normalize_sequence(sequence)
    return any(base not in IUPAC_DNA_BASES for base in seq)


def max_homopolymer_run(sequence: str) -> int:
    seq = normalize_sequence(sequence)
    if not seq:
        return 0
    longest = 1
    current = 1
    previous = seq[0]
    for base in seq[1:]:
        if base == previous:
            current += 1
        else:
            longest = max(longest, current)
            current = 1
            previous = base
    return max(longest, current)


def gc_percent(sequence: str) -> float:
    seq = normalize_sequence(sequence)
    if not seq:
        return 0.0
    gc = seq.count("G") + seq.count("C")
    called = sum(1 for base in seq if base in DNA_BASES)
    if called == 0:
        return 0.0
    return (gc / called) * 100


def primer_sequence_rejection_reason(
    sequence: str,
    *,
    allow_ambiguous: bool,
    max_homopolymer: int,
) -> str | None:
    seq = normalize_sequence(sequence)
    if not seq:
        return "empty_sequence"
    if has_invalid_iupac_bases(seq):
        return "invalid_non_iupac_base"
    if not allow_ambiguous and has_ambiguous_bases(seq):
        return "ambiguous_base"
    if max_homopolymer_run(seq) > max_homopolymer:
        return "homopolymer_exceeds_limit"
    return None


PRIMER3_MISSING_MESSAGE = (
    "primer3-py is required for primer design and thermodynamic calculations, but it could not "
    "be imported. Install it with 'pip install primer3-py' (or 'pip install -e .', or recreate "
    "the conda environment from environment.yml) and rerun."
)


class Primer3NotAvailableError(RuntimeError):
    """Raised when the primer3-py dependency cannot be imported."""


def load_primer3_bindings():
    """Import and return the primer3 bindings module, or fail with a clear message."""
    try:
        from primer3 import bindings
    except ImportError as exc:  # pragma: no cover - exercised only when dependency is absent
        raise Primer3NotAvailableError(PRIMER3_MISSING_MESSAGE) from exc
    return bindings


def _bindings():
    return load_primer3_bindings()


def _chemistry_key(kwargs: dict[str, Any] | None = None) -> tuple[float, float, float, float, float]:
    kwargs = kwargs or {}
    return (
        float(kwargs.get("mv_conc", 50.0)),
        float(kwargs.get("dv_conc", 1.5)),
        float(kwargs.get("dntp_conc", 0.6)),
        float(kwargs.get("dna_conc", 50.0)),
        float(kwargs.get("dmso_conc", 0.0)),
    )


def _chemistry_kwargs(key: tuple[float, float, float, float, float]) -> dict[str, float]:
    return {
        "mv_conc": key[0],
        "dv_conc": key[1],
        "dntp_conc": key[2],
        "dna_conc": key[3],
        "dmso_conc": key[4],
    }


def _oligo_chemistry_kwargs(key: tuple[float, float, float, float, float]) -> dict[str, float]:
    return {
        "mv_conc": key[0],
        "dv_conc": key[1],
        "dntp_conc": key[2],
        "dna_conc": key[3],
    }


@lru_cache(maxsize=100_000)
def _calc_tm_cached(sequence: str, chemistry_key: tuple[float, float, float, float, float]) -> float:
    return float(_bindings().calc_tm(normalize_sequence(sequence), **_chemistry_kwargs(chemistry_key)))


def calc_tm(sequence: str, **chemistry_kwargs: float) -> float:
    return _calc_tm_cached(sequence, _chemistry_key(chemistry_kwargs))


def _thermo_tm(value: object) -> float:
    tm = getattr(value, "tm", 0.0)
    try:
        return max(0.0, float(tm))
    except (TypeError, ValueError):
        return 0.0


@lru_cache(maxsize=100_000)
def _calc_hairpin_cached(sequence: str, chemistry_key: tuple[float, float, float, float, float]) -> float:
    return _thermo_tm(_bindings().calc_hairpin(normalize_sequence(sequence), **_oligo_chemistry_kwargs(chemistry_key)))


def calc_hairpin_tm(sequence: str, **chemistry_kwargs: float) -> float:
    return _calc_hairpin_cached(sequence, _chemistry_key(chemistry_kwargs))


@lru_cache(maxsize=100_000)
def _calc_homodimer_cached(sequence: str, chemistry_key: tuple[float, float, float, float, float]) -> float:
    return _thermo_tm(_bindings().calc_homodimer(normalize_sequence(sequence), **_oligo_chemistry_kwargs(chemistry_key)))


def calc_homodimer_tm(sequence: str, **chemistry_kwargs: float) -> float:
    return _calc_homodimer_cached(sequence, _chemistry_key(chemistry_kwargs))


@lru_cache(maxsize=100_000)
def _calc_heterodimer_cached(
    sequence_a: str,
    sequence_b: str,
    chemistry_key: tuple[float, float, float, float, float],
) -> float:
    return _thermo_tm(
        _bindings().calc_heterodimer(
            normalize_sequence(sequence_a),
            normalize_sequence(sequence_b),
            **_oligo_chemistry_kwargs(chemistry_key),
        )
    )


def calc_heterodimer_tm(sequence_a: str, sequence_b: str, **chemistry_kwargs: float) -> float:
    return _calc_heterodimer_cached(sequence_a, sequence_b, _chemistry_key(chemistry_kwargs))


@lru_cache(maxsize=100_000)
def _calc_end_stability_tm_cached(
    sequence_a: str,
    sequence_b: str,
    chemistry_key: tuple[float, float, float, float, float],
) -> float:
    return _thermo_tm(
        _bindings().calc_end_stability(
            normalize_sequence(sequence_a),
            normalize_sequence(sequence_b),
            **_oligo_chemistry_kwargs(chemistry_key),
        )
    )


def calc_end_stability_tm(sequence_a: str, sequence_b: str, **chemistry_kwargs: float) -> float:
    return _calc_end_stability_tm_cached(sequence_a, sequence_b, _chemistry_key(chemistry_kwargs))


@lru_cache(maxsize=100_000)
def _calc_three_prime_end_stability_cached(
    sequence: str,
    chemistry_key: tuple[float, float, float, float, float],
) -> float:
    seq = normalize_sequence(sequence)
    if not seq:
        return 0.0
    tail = seq[-5:] if len(seq) >= 5 else seq
    result = _bindings().calc_end_stability(
        tail,
        reverse_complement(tail),
        **_oligo_chemistry_kwargs(chemistry_key),
    )
    try:
        return max(0.0, -float(result.dg) / 1000.0)
    except (TypeError, ValueError):
        return 0.0


def calc_three_prime_end_stability(sequence: str, **chemistry_kwargs: float) -> float:
    return _calc_three_prime_end_stability_cached(sequence, _chemistry_key(chemistry_kwargs))
