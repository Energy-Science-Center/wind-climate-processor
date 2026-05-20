import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
import rasterio
from rasterio.transform import xy as rasterio_xy

RCP26 = "data/2_intermediate_files/wind/climate_cf_mean/climate_cf_mean_rcp26_resampled.tif"
RCP85 = "data/2_intermediate_files/wind/climate_cf_mean/climate_cf_mean_rcp85_resampled.tif"
OUT_SVG = "data/2_intermediate_files/wind/climate_cf_mean/cf_comparison_zoom.svg"

BINS = [0.12, 0.15, 0.20, 0.25, 0.30]

# Zoom region (lon, lat)
LON_MIN, LON_MAX = 6.1, 6.5
LAT_MIN, LAT_MAX = 46.3, 46.8

try:
    import matplotlib.colormaps as _cmaps
    _viridis = _cmaps["viridis"]
except ImportError:
    import matplotlib.cm as _cm
    _viridis = _cm.get_cmap("viridis")

COLORS = [_viridis(v) for v in [0.1, 0.3, 0.55, 0.75, 0.95]]
BELOW_COLOR = "#aaaaaa"
NO_DATA_COLOR = "#ffffff"


def read_raster_zoomed(path):
    with rasterio.open(path) as src:
        data = src.read(1).astype(float)
        nodata = src.nodata
        transform = src.transform
        height, width = data.shape
        rows = np.arange(height)
        cols = np.arange(width)
        lons, _ = rasterio_xy(transform, np.zeros(len(cols), dtype=int), cols)
        _, lats = rasterio_xy(transform, rows, np.zeros(len(rows), dtype=int))
        lons = np.array(lons)
        lats = np.array(lats)

    if nodata is not None:
        data[data == nodata] = np.nan

    col_mask = (lons >= LON_MIN) & (lons <= LON_MAX)
    row_mask = (lats >= LAT_MIN) & (lats <= LAT_MAX)
    data_crop = data[np.ix_(row_mask, col_mask)]
    lons_crop = lons[col_mask]
    lats_crop = lats[row_mask]
    return data_crop, lons_crop, lats_crop


def classify(data):
    cls = np.full(data.shape, np.nan)
    has = ~np.isnan(data)
    cls[has & (data < 0.12)] = 1
    for i, (lo, hi) in enumerate(zip(BINS[:-1], BINS[1:]), start=2):
        cls[has & (data >= lo) & (data < hi)] = i
    cls[has & (data >= 0.30)] = 6
    return cls


def make_cmap_norm():
    color_list = [NO_DATA_COLOR, BELOW_COLOR] + COLORS  # 7 entries
    cmap = mcolors.ListedColormap(color_list)
    bounds = [-0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5]
    norm = mcolors.BoundaryNorm(bounds, cmap.N)
    return cmap, norm


def make_legend():
    labels = [
        "No data",
        "< 0.12 (below threshold)",
        "0.12 – 0.15",
        "0.15 – 0.20",
        "0.20 – 0.25",
        "0.25 – 0.30",
        "≥ 0.30",
    ]
    all_colors = [NO_DATA_COLOR, BELOW_COLOR] + COLORS
    return [
        mpatches.Patch(facecolor=c, edgecolor="grey", linewidth=0.5, label=l)
        for c, l in zip(all_colors, labels)
    ]


def main():
    print("Loading rasters…")
    data26, lons26, lats26 = read_raster_zoomed(RCP26)
    data85, lons85, lats85 = read_raster_zoomed(RCP85)
    cls26 = classify(data26)
    cls85 = classify(data85)
    print("Done. Plotting…")

    cmap, norm = make_cmap_norm()
    patches = make_legend()

    fig, axes = plt.subplots(1, 2, figsize=(14, 8))

    for ax, cls, lons, lats, title in [
        (axes[0], cls26, lons26, lats26, "RCP 2.6"),
        (axes[1], cls85, lons85, lats85, "RCP 8.5"),
    ]:
        extent = [lons.min(), lons.max(), lats.min(), lats.max()]
        ax.imshow(
            cls,
            origin="upper",
            extent=extent,
            cmap=cmap,
            norm=norm,
            interpolation="nearest",
            aspect="equal",
        )
        ax.set_xlim(LON_MIN, LON_MAX)
        ax.set_ylim(LAT_MIN, LAT_MAX)
        ax.set_title(title, fontsize=13, pad=8)
        ax.set_xlabel("Longitude", fontsize=10)
        ax.set_ylabel("Latitude", fontsize=10)
        ax.tick_params(labelsize=8)
        ax.grid(False)
        for spine in ax.spines.values():
            spine.set_linewidth(0.5)

    fig.legend(
        handles=patches,
        loc="lower center",
        ncol=4,
        frameon=False,
        fontsize=9,
        bbox_to_anchor=(0.5, -0.02),
    )
    fig.suptitle("Climate Capacity Factor Mean – Zoomed Region", fontsize=14, y=1.01)
    plt.tight_layout()
    plt.savefig(OUT_SVG, format="svg", bbox_inches="tight")
    print(f"Saved: {OUT_SVG}")


if __name__ == "__main__":
    main()
