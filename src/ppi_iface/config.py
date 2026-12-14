"""Immutable configuration objects for the pilot.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

Every tunable that changes a produced artifact lives here so that a run is
fully described by the dataclasses serialized into
``data_derived/reports/run_config.json``.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

__all__ = [
    "FeatureConfig",
    "FilterConfig",
    "PathConfig",
    "SerializationConfig",
    "SplitConfig",
]

GAS_CONSTANT_KCAL: float = 0.0019872041  # kcal mol^-1 K^-1


@dataclass(frozen=True)
class PathConfig:
    """Filesystem layout. Data roots are passed in, never hardcoded in scripts."""

    skempi_csv: Path
    pdb_dir: Path
    out_dir: Path
    mmseqs_bin: Path | None = None

    def derived(self, *parts: str) -> Path:
        path = self.out_dir.joinpath(*parts)
        path.parent.mkdir(parents=True, exist_ok=True)
        return path


@dataclass(frozen=True)
class FilterConfig:
    """SKEMPI row-level inclusion rules. All are mutation-independent."""

    require_single_point: bool = True
    require_both_affinities: bool = True
    require_temperature: bool = True
    default_temperature_k: float = 298.0
    min_temperature_k: float = 270.0
    max_temperature_k: float = 340.0
    drop_duplicate_measurements: bool = True


@dataclass(frozen=True)
class FeatureConfig:
    """Interface geometry extraction.

    ``anchor_min_delta_sasa`` is the only residue-selection criterion and is
    purely geometric: no hotspot or ddG annotation is consulted anywhere.
    """

    sasa_n_points: int = 100
    sasa_probe_radius: float = 1.40
    anchor_min_delta_sasa: float = 1.0
    knn: int = 8
    neighbor_max_distance: float = 12.0
    distance_bin: float = 0.5
    angle_bin: float = 5.0
    dihedral_bin: float = 10.0
    contact_atom_cutoff: float = 5.0
    exclude_sequence_adjacent: bool = True
    sequence_adjacent_window: int = 1
    salt_bridge_cutoff: float = 4.0
    hbond_cutoff: float = 3.5
    # A heavy-atom pair closer than this is a covalent bond or a clash, not a
    # hydrogen bond.  Without the floor, an S-S bond at 2.03 A satisfies the
    # 3.5 A criterion and is reported as a hydrogen bond.
    hbond_min_distance: float = 2.2
    hydrophobic_cutoff: float = 4.5
    # Disulfide: SG-SG. 2.05 A is the textbook S-S bond length; 2.5 A admits
    # strained geometry and modest coordinate error without admitting a
    # non-bonded pair.
    disulfide_cutoff: float = 2.5
    # Metal coordination shells are 1.9-2.6 A; 2.8 A allows for resolution.
    metal_coordination_cutoff: float = 2.8
    # Ring-centroid separation for stacking, and the two inter-plane angle
    # windows: face-to-face (parallel or offset) and edge-to-face (T-shaped).
    pi_stacking_centroid_cutoff: float = 5.5
    pi_stacking_parallel_angle: float = 30.0
    pi_stacking_tshaped_angle: float = 60.0
    float_precision: int = 2


@dataclass(frozen=True)
class SplitConfig:
    """Cluster-based cross-validation.

    Clustering runs on concatenated chain sequences of the whole complex, not
    on complex names: name-level splitting is the practice criticised by
    Maechler et al. (MLSB 2025) and is not offered here.
    """

    # 0.99 is carried alongside the four required thresholds so the cluster
    # curve can be compared point by point with the published one.
    identity_thresholds: tuple[float, ...] = (0.60, 0.80, 0.95, 0.99, 1.00)
    # Calibrated against Maechler et al. (MLSB 2025): over a 4x3 grid of
    # coverage and coverage mode, -c 0.7 --cov-mode 1 reproduces their cluster
    # curve most closely (total absolute deviation 19 clusters over five
    # thresholds).  cov-mode 1 scores coverage of the target sequence, which is
    # the semantics CD-HIT uses, and they used CD-HIT.  The grid is in
    # reports/cluster_calibration.tsv.
    coverage: float = 0.70
    cov_mode: int = 1
    n_folds: int = 10


@dataclass(frozen=True)
class SerializationConfig:
    """Prompt rendering."""

    max_anchors: int = 16
    formats: tuple[str, ...] = ("markdown_kv", "yaml", "flat_table", "nested_json")
    control_arms: tuple[str, ...] = (
        "sequence_only",
        "aggregate_scalars",
        "distance_shuffled",
    )
    field_order_variants: tuple[str, ...] = ("canonical", "shuffled")
    shuffle_seed: int = 1234
    record_count_caps: tuple[int, ...] = (8, 16, 32, 0)
    tokenizer_encodings: tuple[str, ...] = ("cl100k_base", "o200k_base")
