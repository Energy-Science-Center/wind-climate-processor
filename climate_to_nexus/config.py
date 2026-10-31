"""Pipeline settings: read once from the playlist TOML, checked, and passed to every stage.

Every setting is required unless its field has a default here. Unknown keys raise, so a misspelt or
renamed key fails at the start instead of being ignored.
"""

import tomllib
from dataclasses import dataclass, fields
from pathlib import Path
from typing import Any

from climate_to_nexus.constants import CAPACITY_FACTOR_TEMP_FOLDER_NAME, CF_COMPRESSION_THRESHOLD, CLIMATE_WIND_VARIABLE

# Sections other tools read from the same playlist; the pipeline ignores them.
OTHER_TOOL_SECTIONS = {"small_dataset", "test_region"}


@dataclass(frozen=True)
class RunFlags:
    """Which stages run (one flag per module of the climate_to_nexus package)."""

    observations: bool
    downscaling: bool
    downscaling_validation: bool
    capacity_factors: bool
    turbine_placement: bool
    node_aggregation: bool
    nexuse_export: bool


@dataclass(frozen=True)
class ProcessingSettings:
    """Model choices shared by the stages."""

    climate_model: str  # short name of the regional climate model, e.g. "CNRM-ALADIN63"; one model per run
    rcps: list[str]
    reference_years: list[int]  # first and last climate model year of the pooled QDM reference
    n_percentiles: int  # percentile levels of the pooled QDM between 1 % and 99 %
    turbine_type: str  # windpowerlib name of the power curve, e.g. "E-92/2350"
    turbine_capacity_mw: float  # rated power of one turbine (MW)
    strgrid: str  # grid version of the Nexus-E nodes, e.g. "strgrid2040"
    single_mask: bool  # true: only the first placement mask (alphabetical)
    placement_cf_threshold: float  # minimum mean capacity factor of a turbine site (0-1)
    placement_min_distance_m: float  # minimum distance between two turbines (m)
    cf_cap: float  # upper limit of the mean CF of a pixel (0-1); must exceed CF_COMPRESSION_THRESHOLD
    windtopo_full_year: bool  # false: Stage 0 reads only the first WindTopo TIF (6 hours)
    recompute_cached_files: bool  # true: recompute files that stages otherwise reuse when they exist
    placement_masks: tuple[str, ...] = ()  # mask names to use; empty: every mask in placement_masks_dir


@dataclass(frozen=True)
class PathSettings:
    """Input and output locations; relative paths are relative to the repository root."""

    strgrid_dir: Path
    placement_masks_dir: Path
    gens_template: Path
    municipalities_shp: Path
    climate_3h_11km_dir: Path
    wind_historical_tif_dir: Path
    windtopo_mask: Path
    dem_dir: Path  # folder of the Copernicus GLO-30 DEM tiles
    elevation_tif: Path  # Stage 0 output: mean elevation (m) per WindTopo pixel
    cf_cap_scale_tif: Path  # Stage 0 output: cf_cap_scale (0-1) per WindTopo pixel
    wind_historical_nc_dir: Path
    downscaling_validation_dir: Path
    wind_downscaled_dir: Path
    wind_capacity_factor_dir: Path
    capacity_factor_mean_tif_dir: Path
    turbine_placement_validation_dir: Path
    node_nc_validation_dir: Path
    turbine_placement_geojson_dir: Path
    node_nc_dir: Path
    nexuse_csv_dir: Path
    wind_atlas_cf_tif: Path | None = None  # optional: placement on the Swiss Wind Atlas CF instead of the climate CF


@dataclass(frozen=True)
class PerformanceSettings:
    """Parallelism and memory settings; they do not change results."""

    dask_threads: int  # threads of the Dask computations in Stages 2 and 4


@dataclass(frozen=True)
class CostSettings:
    """Cost data of the Nexus-E generators."""

    data_dir: Path
    cost_scenario: str  # Low | Reference | High


@dataclass(frozen=True)
class PipelineConfig:
    """All settings of one pipeline run."""

    run: RunFlags
    processing: ProcessingSettings
    paths: PathSettings
    performance: PerformanceSettings
    costs: CostSettings
    year_map: dict[str, dict[int, int]]  # rcp -> {nexus_year: climate_year}
    year_source_override: dict[str, dict[int, int]]  # rcp -> {nexus_year: climate_year}, replaces year_map entries

    @property
    def strgrid_year(self) -> str:
        """Year of the strgrid version, e.g. "2040"."""
        return self.processing.strgrid.removeprefix("strgrid")

    @property
    def strgrid_folder(self) -> Path:
        """Folder of the strgrid version below strgrid_dir."""
        return self.paths.strgrid_dir / f"strgrid{self.strgrid_year}"

    @property
    def node_codes_file(self) -> Path:
        """nodeCodes Excel file of the strgrid version."""
        return self.strgrid_folder / f"nodeCodes_strgrid{self.strgrid_year}.xlsx"

    @property
    def voronoi_shp_dir(self) -> Path:
        """Folder with the Voronoi shapefile of the strgrid nodes."""
        return self.strgrid_folder / f"strgrid{self.strgrid_year}_shp"

    def get_climate_file(self, rcp: str) -> Path:
        """Return the 3-hourly 11 km file of the climate model and RCP; raise unless exactly one file matches."""
        pattern = f"{CLIMATE_WIND_VARIABLE}_*{self.processing.climate_model}_*_{rcp}.nc"
        matches = sorted(self.paths.climate_3h_11km_dir.glob(pattern))
        if len(matches) != 1:
            raise FileNotFoundError(
                f"Expected exactly one file matching {pattern} in {self.paths.climate_3h_11km_dir}, found {len(matches)}")
        return matches[0]

    @property
    def model_target_dir(self) -> Path:
        """Stage 1 hourly model wind (simp) of the climate model; the WindTopo files stay in wind_historical_nc_dir."""
        return self.paths.wind_historical_nc_dir / self.processing.climate_model

    @property
    def wind_downscaled_output_dir(self) -> Path:
        """Stage 1 downscaled wind, one subfolder per climate model."""
        return self.paths.wind_downscaled_dir / self.processing.climate_model

    @property
    def downscaling_validation_output_dir(self) -> Path:
        """Stage 1.1 diagnostics, one subfolder per climate model."""
        return self.paths.downscaling_validation_dir / self.processing.climate_model

    @property
    def capacity_factor_year_dir(self) -> Path:
        """Stage 2 per-year capacity factor files; read by Stages 3 and 4, can be deleted after a run."""
        return self.paths.wind_capacity_factor_dir / self.processing.climate_model / CAPACITY_FACTOR_TEMP_FOLDER_NAME

    @property
    def capacity_factor_mean_tif_output_dir(self) -> Path:
        """Mean capacity factor GeoTIFFs of Stages 3 and 4, one subfolder per climate model."""
        return self.paths.capacity_factor_mean_tif_dir / self.processing.climate_model

    @property
    def turbine_placement_geojson_output_dir(self) -> Path:
        """Stage 3 placement GeoJSONs, one subfolder per climate model."""
        return self.paths.turbine_placement_geojson_dir / self.processing.climate_model

    @property
    def turbine_placement_validation_output_dir(self) -> Path:
        """Stage 3 validation files, one subfolder per climate model."""
        return self.paths.turbine_placement_validation_dir / self.processing.climate_model

    @property
    def node_nc_output_dir(self) -> Path:
        """Stage 4 NetCDFs; one subfolder per climate model and strgrid so runs never overwrite each other."""
        return self.paths.node_nc_dir / self.processing.climate_model / self.processing.strgrid

    @property
    def node_nc_validation_output_dir(self) -> Path:
        """Stage 4 summary Excel, one subfolder per climate model and strgrid."""
        return self.paths.node_nc_validation_dir / self.processing.climate_model / self.processing.strgrid

    @property
    def nexuse_csv_output_dir(self) -> Path:
        """Stage 5 profiles.csv and gens.csv, one subfolder per climate model and strgrid."""
        return self.paths.nexuse_csv_dir / self.processing.climate_model / self.processing.strgrid

    def get_year_map(self, rcp: str) -> dict[int, int]:
        """Return {nexus_year: climate_year} of one RCP; year_source_override replaces entries of year_map."""
        override = self.year_source_override.get(rcp, {})
        return {nexus_year: override.get(nexus_year, climate_year) for nexus_year, climate_year in self.year_map[rcp].items()}

    def get_climate_years(self, rcp: str) -> list[int]:
        """Return the sorted climate years used by one RCP (year_source_override applied)."""
        return sorted(set(self.get_year_map(rcp).values()))


def _get_section(section_name: str, values: dict[str, Any], settings_class: type) -> Any:
    """Build one settings dataclass; raise on unknown or missing keys."""
    known = {field.name for field in fields(settings_class)}
    unknown = sorted(set(values) - known)
    if unknown:
        raise ValueError(f"Unknown key(s) in [{section_name}]: {unknown}. Allowed: {sorted(known)}")
    try:
        return settings_class(**values)
    except TypeError as error:
        raise ValueError(f"[{section_name}] is incomplete: {error}") from None


def _get_year_tables(values: dict[str, dict[str, int]]) -> dict[str, dict[int, int]]:
    """Return the TOML year tables with integer keys: {rcp: {nexus_year: climate_year}}."""
    return {rcp: {int(nexus_year): int(climate_year) for nexus_year, climate_year in years.items()}
            for rcp, years in values.items()}


def get_config(values: dict[str, Any]) -> PipelineConfig:
    """Return the checked PipelineConfig of a parsed playlist TOML."""
    allowed_sections = {"run", "processing", "paths", "performance", "costs", "year_map",
                        "year_source_override"} | OTHER_TOOL_SECTIONS
    unknown_sections = sorted(set(values) - allowed_sections)
    if unknown_sections:
        raise ValueError(f"Unknown section(s): {unknown_sections}. Allowed: {sorted(allowed_sections)}")

    paths = {key: (Path(value) if value is not None else None) for key, value in values.get("paths", {}).items()}
    processing = dict(values.get("processing", {}))
    if "placement_masks" in processing:
        processing["placement_masks"] = tuple(processing["placement_masks"])
    costs = dict(values.get("costs", {}))
    if "data_dir" in costs:
        costs["data_dir"] = Path(costs["data_dir"])
    config = PipelineConfig(
        run=_get_section("run", values.get("run", {}), RunFlags),
        processing=_get_section("processing", processing, ProcessingSettings),
        paths=_get_section("paths", paths, PathSettings),
        performance=_get_section("performance", values.get("performance", {}), PerformanceSettings),
        costs=_get_section("costs", costs, CostSettings),
        year_map=_get_year_tables(values.get("year_map", {})),
        year_source_override=_get_year_tables(values.get("year_source_override", {})),
    )
    check_config(config)
    return config


def check_config(config: PipelineConfig) -> None:
    """Raise if settings that depend on each other do not fit together."""
    missing_year_maps = [rcp for rcp in config.processing.rcps if rcp not in config.year_map]
    if missing_year_maps:
        raise ValueError(f"[year_map] has no table for: {missing_year_maps}")
    if len(config.processing.reference_years) != 2 or \
            config.processing.reference_years[0] > config.processing.reference_years[1]:
        raise ValueError(f"reference_years must be [first, last], got {config.processing.reference_years}")
    if config.processing.cf_cap <= CF_COMPRESSION_THRESHOLD:
        raise ValueError(f"cf_cap = {config.processing.cf_cap} must be above the compression threshold "
                         f"{CF_COMPRESSION_THRESHOLD}")
    if config.performance.dask_threads < 1:
        raise ValueError("dask_threads must be at least 1")
    if not config.processing.strgrid.startswith("strgrid"):
        raise ValueError(f"strgrid must look like 'strgrid2040', got '{config.processing.strgrid}'")


def read_config(path: Path) -> PipelineConfig:
    """Read and check a playlist TOML."""
    with open(path, "rb") as toml_file:
        return get_config(tomllib.load(toml_file))
