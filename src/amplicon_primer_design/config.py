from __future__ import annotations

from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

import yaml

DEFAULT_PRESET = "lab_tiled_1kb"


class ConfigError(ValueError):
    """Raised when user settings are internally inconsistent."""


@dataclass(slots=True)
class ChemistryConfig:
    mv_conc: float = 50.0
    dv_conc: float = 1.5
    dntp_conc: float = 0.6
    dna_conc: float = 50.0
    dmso_conc: float = 0.0

    def to_primer3_args(self) -> dict[str, float]:
        return {
            "PRIMER_SALT_MONOVALENT": self.mv_conc,
            "PRIMER_SALT_DIVALENT": self.dv_conc,
            "PRIMER_DNTP_CONC": self.dntp_conc,
            "PRIMER_DNA_CONC": self.dna_conc,
            "PRIMER_DMSO_CONC": self.dmso_conc,
        }

    def to_thermo_kwargs(self) -> dict[str, float]:
        return {
            "mv_conc": self.mv_conc,
            "dv_conc": self.dv_conc,
            "dntp_conc": self.dntp_conc,
            "dna_conc": self.dna_conc,
            "dmso_conc": self.dmso_conc,
        }


COMMON_QC_SETTINGS: dict[str, Any] = {
    "max_homopolymer_length": 4,
    "allow_ambiguous_primers": False,
    "allow_duplicate_primers": True,
    "prefer_gc_clamp": False,
    "gc_clamp_last_n_bases": 5,
    "gc_clamp_min_gc": 1,
    "gc_clamp_max_gc": 4,
    "require_gc_clamp": False,
    "max_self_any_th": 45.0,
    "max_self_end_th": 35.0,
    "max_pair_compl_any_th": 45.0,
    "max_pair_compl_end_th": 35.0,
    "max_hairpin_th": 45.0,
    "max_end_stability": 9.0,
    "wt_self_end_th": 1.0,
    "pair_wt_compl_end_th": 1.0,
    "pair_wt_product_size_lt": 0.25,
    "pair_wt_product_size_gt": 0.25,
    "pair_wt_diff_tm": 4.0,
    "wt_gc_percent_lt": 0.25,
    "wt_gc_percent_gt": 0.25,
    "wt_tm_lt": 2.0,
    "wt_tm_gt": 2.0,
    "specificity_3prime_seed_length": 12,
    "fail_on_3prime_seed_multi_bind": True,
    "min_primer_pools": 4,
    "max_primer_pools": 6,
    "pool_overlap_conflict_bp": 1,
    "pool_shared_primer_conflict": True,
    "allow_3prime_terminal_skip": True,
    "max_3prime_terminal_skip": 120,
    "chemistry": ChemistryConfig(),
}


PRESETS: dict[str, dict[str, Any]] = {
    "lab_tiled_1kb": {
        **COMMON_QC_SETTINGS,
        "target_amplicon_size": "auto",
        "fallback_target_amplicon_size": 1000,
        "min_amplicon_size": 850,
        "max_amplicon_size": 1150,
        "end_min_amplicon_size": 400,
        "end_max_amplicon_size": 1150,
        "min_coverage": 2,
        "min_primer_length": 16,
        "preferred_primer_length": 19,
        "max_primer_length": 23,
        "relaxed_min_primer_length": 15,
        "relaxed_max_primer_length": 24,
        "min_primer_gc": 35.0,
        "optimal_gc_low": 45.0,
        "optimal_gc_high": 60.0,
        "max_primer_gc": 67.0,
        "min_primer_tm": 55.0,
        "optimal_tm_low": 58.0,
        "optimal_tm_high": 62.0,
        "max_primer_tm": 65.0,
        "max_tm_difference": 2.0,
        "relaxed_max_tm_difference": 4.0,
        "prefer_gc_clamp": True,
    },
    "legacy_tiled_1kb": {
        **COMMON_QC_SETTINGS,
        "target_amplicon_size": 1000,
        "fallback_target_amplicon_size": 1000,
        "min_amplicon_size": 800,
        "max_amplicon_size": 1200,
        "end_min_amplicon_size": 800,
        "end_max_amplicon_size": 1200,
        "min_coverage": 2,
        "min_primer_length": 18,
        "preferred_primer_length": 21,
        "max_primer_length": 24,
        "relaxed_min_primer_length": 18,
        "relaxed_max_primer_length": 24,
        "min_primer_gc": 35.0,
        "optimal_gc_low": 35.0,
        "optimal_gc_high": 65.0,
        "max_primer_gc": 65.0,
        "min_primer_tm": 58.0,
        "optimal_tm_low": 60.0,
        "optimal_tm_high": 62.0,
        "max_primer_tm": 64.0,
        "max_tm_difference": 2.0,
        "relaxed_max_tm_difference": 3.5,
    },
}


@dataclass(slots=True)
class DesignConfig:
    preset: str = DEFAULT_PRESET
    fasta: Path | None = None
    record_id: str | None = None
    concatenate_records: bool = True
    num_amplicons: int = 25
    target_amplicon_size: int | str = "auto"
    fallback_target_amplicon_size: int = 1000
    min_amplicon_size: int = 850
    max_amplicon_size: int = 1150
    end_min_amplicon_size: int = 400
    end_max_amplicon_size: int = 1150
    min_primer_length: int = 16
    max_primer_length: int = 23
    preferred_primer_length: int = 19
    relaxed_min_primer_length: int = 15
    relaxed_max_primer_length: int = 24
    min_primer_tm: float = 55.0
    max_primer_tm: float = 65.0
    optimal_tm_low: float = 58.0
    optimal_tm_high: float = 62.0
    max_tm_difference: float = 2.0
    relaxed_max_tm_difference: float = 4.0
    min_primer_gc: float = 35.0
    max_primer_gc: float = 67.0
    optimal_gc_low: float = 45.0
    optimal_gc_high: float = 60.0
    prefer_gc_clamp: bool = True
    gc_clamp_last_n_bases: int = 5
    gc_clamp_min_gc: int = 1
    gc_clamp_max_gc: int = 4
    require_gc_clamp: bool = False
    max_homopolymer_length: int = 4
    allow_ambiguous_primers: bool = False
    allow_duplicate_primers: bool = True
    max_self_any_th: float = 45.0
    max_self_end_th: float = 35.0
    max_pair_compl_any_th: float = 45.0
    max_pair_compl_end_th: float = 35.0
    max_hairpin_th: float = 45.0
    max_end_stability: float = 9.0
    wt_self_end_th: float = 1.0
    pair_wt_compl_end_th: float = 1.0
    pair_wt_product_size_lt: float = 0.25
    pair_wt_product_size_gt: float = 0.25
    pair_wt_diff_tm: float = 4.0
    wt_gc_percent_lt: float = 0.25
    wt_gc_percent_gt: float = 0.25
    wt_tm_lt: float = 2.0
    wt_tm_gt: float = 2.0
    specificity_3prime_seed_length: int = 12
    fail_on_3prime_seed_multi_bind: bool = True
    min_primer_pools: int = 4
    max_primer_pools: int = 6
    pool_overlap_conflict_bp: int = 1
    pool_shared_primer_conflict: bool = True
    allow_3prime_terminal_skip: bool = True
    max_3prime_terminal_skip: int = 120
    guide_primer_set: Path | None = None
    guide_primer_format: str = "snapgene"
    guide_max_shift: int = 200
    guide_initial_shift: int = 50
    guide_keep_valid_exact: bool = True
    chemistry: ChemistryConfig = field(default_factory=ChemistryConfig)
    min_amplicon_overlap: int = 0
    min_coverage: int = 2
    outdir: Path = Path("primer_design_out")
    allow_failed_designs: bool = False
    bed_output: bool = False
    dry_run_windows_only: bool = False
    primer_search_flank: int = 80
    max_coverage_cv: float = 0.75
    primer3_num_return: int = 12
    settings_notes: list[str] = field(default_factory=list)

    @property
    def amplicon_size_range(self) -> tuple[int, int]:
        return self.min_amplicon_size, self.max_amplicon_size

    @property
    def end_amplicon_size_range(self) -> tuple[int, int]:
        return self.end_min_amplicon_size, self.end_max_amplicon_size

    @property
    def primer_length_range(self) -> tuple[int, int]:
        return self.min_primer_length, self.max_primer_length

    @property
    def primer_tm_range(self) -> tuple[float, float]:
        return self.min_primer_tm, self.max_primer_tm

    @property
    def primer_gc_range(self) -> tuple[float, float]:
        return self.min_primer_gc, self.max_primer_gc

    def primer3_chemistry_args(self) -> dict[str, float]:
        return self.chemistry.to_primer3_args()

    def thermo_kwargs(self) -> dict[str, float]:
        return self.chemistry.to_thermo_kwargs()

    def resolve_for_target_length(self, target_length: int) -> None:
        """Resolve target-length-dependent settings after FASTA parsing."""
        if isinstance(self.target_amplicon_size, int):
            return
        target_value = str(self.target_amplicon_size).strip().lower()
        if target_value != "auto":
            try:
                self.target_amplicon_size = int(target_value)
                return
            except ValueError as exc:
                raise ConfigError("--target-amplicon-size must be a positive integer or 'auto'.") from exc

        raw_size = (target_length * self.min_coverage) / self.num_amplicons
        practical = max(50, int(round(raw_size / 50.0) * 50))
        if abs(raw_size - self.fallback_target_amplicon_size) <= 150:
            practical = self.fallback_target_amplicon_size
        if target_length < self.min_amplicon_size:
            resolved = target_length
        else:
            resolved = min(max(practical, self.min_amplicon_size), self.max_amplicon_size)
        self.target_amplicon_size = int(resolved)
        self.settings_notes.append(
            "target_amplicon_size auto resolved "
            f"from target_length={target_length}, min_coverage={self.min_coverage}, "
            f"num_amplicons={self.num_amplicons}: raw={raw_size:.1f}, practical={practical}, "
            f"resolved={resolved}"
        )

    def validate(self, target_length: int | None = None) -> None:
        if self.preset not in PRESETS:
            raise ConfigError(f"Unknown preset '{self.preset}'. Available presets: {', '.join(sorted(PRESETS))}.")
        if self.fasta is None:
            raise ConfigError("A FASTA file is required. Provide --fasta or set fasta in the config file.")
        if self.num_amplicons < 1:
            raise ConfigError("--num-amplicons must be at least 1.")
        if isinstance(self.target_amplicon_size, str) and self.target_amplicon_size.strip().lower() != "auto":
            raise ConfigError("--target-amplicon-size must be a positive integer or 'auto'.")
        if isinstance(self.target_amplicon_size, int) and self.target_amplicon_size < 1:
            raise ConfigError("--target-amplicon-size must be positive.")
        if self.min_amplicon_size < 1 or self.max_amplicon_size < 1:
            raise ConfigError("Amplicon size range values must be positive.")
        if self.min_amplicon_size > self.max_amplicon_size:
            raise ConfigError("Amplicon size range minimum cannot be greater than maximum.")
        if self.end_min_amplicon_size < 1 or self.end_max_amplicon_size < 1:
            raise ConfigError("End amplicon size range values must be positive.")
        if self.end_min_amplicon_size > self.end_max_amplicon_size:
            raise ConfigError("End amplicon size range minimum cannot be greater than maximum.")
        if self.min_primer_length < 1 or self.max_primer_length < 1:
            raise ConfigError("Primer length range values must be positive.")
        if self.min_primer_length > self.max_primer_length:
            raise ConfigError("Primer length range minimum cannot be greater than maximum.")
        if not (self.min_primer_length <= self.preferred_primer_length <= self.max_primer_length):
            raise ConfigError("Preferred primer length must fall within the primer length range.")
        if self.relaxed_min_primer_length < 1 or self.relaxed_max_primer_length < 1:
            raise ConfigError("Relaxed primer length range values must be positive.")
        if self.relaxed_min_primer_length > self.relaxed_max_primer_length:
            raise ConfigError("Relaxed primer length range minimum cannot be greater than maximum.")
        if not (self.relaxed_min_primer_length <= self.preferred_primer_length <= self.relaxed_max_primer_length):
            raise ConfigError("Preferred primer length must fall within the relaxed primer length range.")
        if self.min_primer_tm > self.max_primer_tm:
            raise ConfigError("Primer Tm minimum cannot be greater than maximum.")
        if self.optimal_tm_low > self.optimal_tm_high:
            raise ConfigError("Optimal Tm lower bound cannot be greater than upper bound.")
        if self.min_primer_gc > self.max_primer_gc:
            raise ConfigError("Primer GC minimum cannot be greater than maximum.")
        if self.optimal_gc_low > self.optimal_gc_high:
            raise ConfigError("Optimal GC lower bound cannot be greater than upper bound.")
        if self.max_tm_difference < 0:
            raise ConfigError("Maximum forward/reverse Tm difference cannot be negative.")
        if self.relaxed_max_tm_difference < self.max_tm_difference:
            raise ConfigError("Relaxed maximum Tm difference cannot be lower than the preferred maximum.")
        if self.gc_clamp_last_n_bases < 1:
            raise ConfigError("GC clamp window must be at least one base.")
        if self.gc_clamp_min_gc < 0 or self.gc_clamp_max_gc < 0:
            raise ConfigError("GC clamp counts cannot be negative.")
        if self.gc_clamp_min_gc > self.gc_clamp_max_gc:
            raise ConfigError("GC clamp minimum cannot be greater than maximum.")
        if self.gc_clamp_max_gc > self.gc_clamp_last_n_bases:
            raise ConfigError("GC clamp maximum cannot exceed the GC clamp window length.")
        if self.max_homopolymer_length < 1:
            raise ConfigError("Maximum homopolymer length must be at least 1.")
        for field_name in (
            "max_self_any_th",
            "max_self_end_th",
            "max_pair_compl_any_th",
            "max_pair_compl_end_th",
            "max_hairpin_th",
            "max_end_stability",
        ):
            if getattr(self, field_name) < 0:
                raise ConfigError(f"{field_name} cannot be negative.")
        if self.specificity_3prime_seed_length < 1:
            raise ConfigError("Specificity 3-prime seed length must be at least 1.")
        if self.min_primer_pools < 1 or self.max_primer_pools < 1:
            raise ConfigError("Primer pool counts must be positive.")
        if self.min_primer_pools > self.max_primer_pools:
            raise ConfigError("Minimum primer pool count cannot exceed maximum primer pool count.")
        if self.pool_overlap_conflict_bp < 0:
            raise ConfigError("Pool overlap conflict threshold cannot be negative.")
        if self.max_3prime_terminal_skip < 0:
            raise ConfigError("Maximum 3-prime terminal skip cannot be negative.")
        if self.guide_primer_format.lower() != "snapgene":
            raise ConfigError("Only guide primer format 'snapgene' is currently supported.")
        if self.guide_primer_set is not None and not self.guide_primer_set.is_file():
            raise ConfigError(f"Guide primer set does not exist: {self.guide_primer_set}")
        if self.guide_max_shift < 0:
            raise ConfigError("Guide maximum shift cannot be negative.")
        if self.guide_initial_shift < 0:
            raise ConfigError("Guide initial shift cannot be negative.")
        if self.guide_initial_shift > self.guide_max_shift:
            raise ConfigError("Guide initial shift cannot be greater than guide maximum shift.")
        for field_name in ("mv_conc", "dv_conc", "dntp_conc", "dna_conc", "dmso_conc"):
            if getattr(self.chemistry, field_name) < 0:
                raise ConfigError(f"chemistry.{field_name} cannot be negative.")
        if self.min_amplicon_overlap < 0:
            raise ConfigError("Minimum amplicon overlap cannot be negative.")
        if self.min_coverage < 1:
            raise ConfigError("Minimum theoretical coverage must be at least 1.")
        if self.primer_search_flank < self.max_primer_length:
            raise ConfigError("Primer search flank must be at least as large as the maximum primer length.")
        if target_length is not None:
            if target_length < 1:
                raise ConfigError("Target sequence is empty.")
            min_required = (2 * self.min_primer_length) + 1
            if target_length < min_required:
                raise ConfigError(
                    f"Target length ({target_length} bp) is too short for two primers with "
                    f"minimum length {self.min_primer_length} nt."
                )

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        for key in ("fasta", "outdir", "guide_primer_set"):
            if data.get(key) is not None:
                data[key] = str(data[key])
        return data


def load_config_file(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        data = yaml.safe_load(handle) or {}
    if not isinstance(data, dict):
        raise ConfigError(f"Config file must contain a YAML mapping: {path}")
    return data


def _normalize_target_amplicon_size(value: Any) -> Any:
    if not isinstance(value, str):
        return value
    stripped = value.strip()
    if stripped.lower() == "auto":
        return "auto"
    try:
        return int(stripped)
    except ValueError:
        return stripped


def _apply_range_alias(data: dict[str, Any], source: str, low_key: str, high_key: str) -> None:
    if data.get(source) is not None:
        lo, hi = data.pop(source)
        data[low_key] = lo
        data[high_key] = hi
    elif source in data:
        data.pop(source)


def _copy_mapped_values(source: dict[str, Any], destination: dict[str, Any], mapping: dict[str, str]) -> None:
    for src, dst in mapping.items():
        if src in source:
            destination[dst] = source[src]


def _section_mapping(
    data: dict[str, Any],
    section: str,
    mapping: dict[str, str],
    extra_keys: tuple[str, ...] = (),
) -> dict[str, Any]:
    """Pop a nested config section and return its flattened values.

    A key that is not part of the section mapping is an error. Dropping an
    unrecognised key silently would leave the user believing a setting took
    effect when it never reached the design.
    """
    raw = data.pop(section, None)
    if raw is None:
        return {}
    if not isinstance(raw, dict):
        raise ConfigError(f"Config section '{section}' must be a mapping of settings.")
    allowed = set(mapping) | set(extra_keys)
    unknown = sorted(set(raw) - allowed)
    if unknown:
        raise ConfigError(
            f"Unknown key(s) in config section '{section}': {', '.join(unknown)}. "
            f"Supported keys: {', '.join(sorted(allowed))}."
        )
    flattened: dict[str, Any] = {}
    _copy_mapped_values(raw, flattened, mapping)
    return flattened


def _build_chemistry(values: dict[str, Any]) -> ChemistryConfig:
    unknown = sorted(set(values) - set(ChemistryConfig.__dataclass_fields__))
    if unknown:
        raise ConfigError(
            f"Unknown key(s) in config section 'chemistry': {', '.join(unknown)}. "
            f"Supported keys: {', '.join(sorted(ChemistryConfig.__dataclass_fields__))}."
        )
    return ChemistryConfig(**values)


def normalize_config_keys(data: dict[str, Any]) -> dict[str, Any]:
    normalized = dict(data)
    if isinstance(normalized.get("chemistry"), dict):
        normalized["chemistry"] = _build_chemistry(normalized["chemistry"])
    if "target_amplicon_size" in normalized:
        normalized["target_amplicon_size"] = _normalize_target_amplicon_size(normalized["target_amplicon_size"])
    _apply_range_alias(normalized, "allowed_amplicon_size_range", "min_amplicon_size", "max_amplicon_size")
    _apply_range_alias(normalized, "amplicon_size_range", "min_amplicon_size", "max_amplicon_size")
    _apply_range_alias(normalized, "end_amplicon_size_range", "end_min_amplicon_size", "end_max_amplicon_size")
    _apply_range_alias(normalized, "primer_length_range", "min_primer_length", "max_primer_length")
    _apply_range_alias(normalized, "primer_tm_range", "min_primer_tm", "max_primer_tm")
    _apply_range_alias(normalized, "optimal_primer_tm", "optimal_tm_low", "optimal_tm_high")
    _apply_range_alias(normalized, "primer_gc_range", "min_primer_gc", "max_primer_gc")
    _apply_range_alias(normalized, "optimal_primer_gc", "optimal_gc_low", "optimal_gc_high")
    if normalized.get("min_per_base_coverage") is not None:
        normalized["min_coverage"] = normalized.pop("min_per_base_coverage")
    elif "min_per_base_coverage" in normalized:
        normalized.pop("min_per_base_coverage")
    normalized.update(_flatten_nested_config(normalized))
    return normalized


def _flatten_nested_config(data: dict[str, Any]) -> dict[str, Any]:
    flattened: dict[str, Any] = {}

    amplicon_raw = data.get("amplicon_design")
    flattened.update(
        _section_mapping(
            data,
            "amplicon_design",
            {
                "target_amplicon_size": "target_amplicon_size",
                "fallback_target_amplicon_size": "fallback_target_amplicon_size",
                "min_per_base_coverage": "min_coverage",
                "allow_3prime_terminal_skip": "allow_3prime_terminal_skip",
                "max_3prime_terminal_skip": "max_3prime_terminal_skip",
            },
            extra_keys=("allowed_amplicon_size_range", "end_amplicon_size_range"),
        )
    )
    if isinstance(amplicon_raw, dict):
        if amplicon_raw.get("allowed_amplicon_size_range") is not None:
            lo, hi = amplicon_raw["allowed_amplicon_size_range"]
            flattened["min_amplicon_size"] = lo
            flattened["max_amplicon_size"] = hi
        if amplicon_raw.get("end_amplicon_size_range") is not None:
            lo, hi = amplicon_raw["end_amplicon_size_range"]
            flattened["end_min_amplicon_size"] = lo
            flattened["end_max_amplicon_size"] = hi

    flattened.update(
        _section_mapping(
            data,
            "primer_length",
            {
                "min": "min_primer_length",
                "opt": "preferred_primer_length",
                "max": "max_primer_length",
                "relaxed_min": "relaxed_min_primer_length",
                "relaxed_max": "relaxed_max_primer_length",
            },
        )
    )

    flattened.update(
        _section_mapping(
            data,
            "primer_gc",
            {
                "min": "min_primer_gc",
                "opt_min": "optimal_gc_low",
                "opt_max": "optimal_gc_high",
                "max": "max_primer_gc",
            },
        )
    )

    flattened.update(
        _section_mapping(
            data,
            "primer_tm",
            {
                "min": "min_primer_tm",
                "opt_min": "optimal_tm_low",
                "opt_max": "optimal_tm_high",
                "max": "max_primer_tm",
            },
        )
    )

    flattened.update(
        _section_mapping(
            data,
            "primer_pair_tm_difference",
            {
                "preferred_max": "max_tm_difference",
                "relaxed_max": "relaxed_max_tm_difference",
            },
        )
    )

    gc_clamp_raw = data.get("gc_clamp")
    flattened.update(
        _section_mapping(
            data,
            "gc_clamp",
            {
                "prefer": "prefer_gc_clamp",
                "last_n_bases": "gc_clamp_last_n_bases",
                "min_gc_in_last_n": "gc_clamp_min_gc",
                "max_gc_in_last_n": "gc_clamp_max_gc",
            },
            extra_keys=("do_not_require", "require"),
        )
    )
    if isinstance(gc_clamp_raw, dict):
        if "do_not_require" in gc_clamp_raw:
            flattened["require_gc_clamp"] = not bool(gc_clamp_raw["do_not_require"])
        if "require" in gc_clamp_raw:
            flattened["require_gc_clamp"] = bool(gc_clamp_raw["require"])

    flattened.update(_section_mapping(data, "homopolymer", {"max_length": "max_homopolymer_length"}))
    flattened.update(_section_mapping(data, "ambiguous_bases", {"allow": "allow_ambiguous_primers"}))
    flattened.update(_section_mapping(data, "duplicate_primers", {"allow": "allow_duplicate_primers"}))

    flattened.update(
        _section_mapping(
            data,
            "specificity",
            {
                "three_prime_seed_length": "specificity_3prime_seed_length",
                "fail_on_3prime_seed_multi_bind": "fail_on_3prime_seed_multi_bind",
            },
        )
    )

    flattened.update(
        _section_mapping(
            data,
            "pooling",
            {
                "min_pools": "min_primer_pools",
                "max_pools": "max_primer_pools",
                "overlap_conflict_bp": "pool_overlap_conflict_bp",
                "shared_primer_conflict": "pool_shared_primer_conflict",
            },
        )
    )

    flattened.update(
        _section_mapping(
            data,
            "guide",
            {
                "primer_set": "guide_primer_set",
                "primer_format": "guide_primer_format",
                "max_shift": "guide_max_shift",
                "initial_shift": "guide_initial_shift",
                "keep_valid_exact": "guide_keep_valid_exact",
            },
        )
    )

    thermodynamics_mapping = {
        name: name
        for name in DesignConfig.__dataclass_fields__
        if name.startswith(("max_self_", "max_pair_", "max_hairpin_", "max_end_", "wt_", "pair_wt_"))
    }
    flattened.update(_section_mapping(data, "thermodynamics", thermodynamics_mapping))

    chemistry = data.pop("chemistry", None)
    if isinstance(chemistry, dict):
        flattened["chemistry"] = _build_chemistry(chemistry)
    elif isinstance(chemistry, ChemistryConfig):
        flattened["chemistry"] = chemistry
    elif chemistry is not None:
        raise ConfigError("Config section 'chemistry' must be a mapping of settings.")

    if "target_amplicon_size" in flattened:
        flattened["target_amplicon_size"] = _normalize_target_amplicon_size(flattened["target_amplicon_size"])
    return flattened


def build_config(file_data: dict[str, Any] | None = None, overrides: dict[str, Any] | None = None) -> DesignConfig:
    file_values = normalize_config_keys(file_data or {})
    override_values = {key: value for key, value in normalize_config_keys(overrides or {}).items() if value is not None}
    preset_name = str(override_values.get("preset") or file_values.get("preset") or DEFAULT_PRESET)
    if preset_name not in PRESETS:
        raise ConfigError(f"Unknown preset '{preset_name}'. Available presets: {', '.join(sorted(PRESETS))}.")
    values: dict[str, Any] = dict(PRESETS[preset_name])
    values["preset"] = preset_name
    values.update(file_values)
    values.update(override_values)
    for key in ("fasta", "outdir", "guide_primer_set"):
        if key in values and values[key] is not None:
            values[key] = Path(values[key])
    if isinstance(values.get("chemistry"), ChemistryConfig):
        values["chemistry"] = ChemistryConfig(**asdict(values["chemistry"]))
    elif isinstance(values.get("chemistry"), dict):
        values["chemistry"] = ChemistryConfig(**values["chemistry"])
    valid_fields = set(DesignConfig.__dataclass_fields__)
    unknown = sorted(set(values) - valid_fields)
    if unknown:
        raise ConfigError(f"Unknown configuration field(s): {', '.join(unknown)}")
    config = DesignConfig(**values)
    config.validate()
    return config
