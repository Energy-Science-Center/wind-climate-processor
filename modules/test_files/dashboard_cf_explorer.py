"""
Interactive dashboard to explore climate capacity factor rasters.
Run from repo root:
    python modules/test_files/dashboard_cf_explorer.py
Then open http://127.0.0.1:8050 in your browser.

Requires: dash, plotly, rasterio, numpy
    pip install dash plotly rasterio numpy
"""

from pathlib import Path
import numpy as np
import rasterio
from rasterio.transform import xy
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import dash
from dash import dcc, html, Input, Output, State

# ---------------------------------------------------------------------------
# Paths (relative to repo root)
# ---------------------------------------------------------------------------
REPO_ROOT = Path(__file__).parents[2]
PATHS = {
    "rcp26": REPO_ROOT / "data/2_intermediate_files/wind/climate_cf_mean/climate_cf_mean_rcp26_resampled.tif",
    "rcp85": REPO_ROOT / "data/2_intermediate_files/wind/climate_cf_mean/climate_cf_mean_rcp85_resampled.tif",
}

# ---------------------------------------------------------------------------
# Classification
# ---------------------------------------------------------------------------
BINS = [0.12, 0.15, 0.20, 0.25, 0.30]
LABELS = [
    "No data",
    "< 0.12",
    "0.12 – 0.15",
    "0.15 – 0.20",
    "0.20 – 0.25",
    "0.25 – 0.30",
    "≥ 0.30",
]

# Discrete colors: white, grey, then 5 viridis steps
try:
    import matplotlib.colormaps as _cmaps
    _viridis = _cmaps["viridis"]
except ImportError:  # matplotlib < 3.5
    import matplotlib.cm as _cm
    _viridis = _cm.get_cmap("viridis")

def _to_hex(rgba):
    r, g, b, _ = (int(v * 255) for v in rgba)
    return f"#{r:02x}{g:02x}{b:02x}"

COLORS_HEX = [
    "#ffffff",  # 0 nodata
    "#aaaaaa",  # 1 below threshold
    _to_hex(_viridis(0.10)),  # 2  0.12-0.15
    _to_hex(_viridis(0.30)),  # 3  0.15-0.20
    _to_hex(_viridis(0.55)),  # 4  0.20-0.25
    _to_hex(_viridis(0.75)),  # 5  0.25-0.30
    _to_hex(_viridis(0.95)),  # 6  >=0.30
]

# Build plotly discrete colorscale
N_CLASSES = len(COLORS_HEX)  # 7
COLORSCALE = []
for i, c in enumerate(COLORS_HEX):
    COLORSCALE.append([i / N_CLASSES, c])
    COLORSCALE.append([(i + 1) / N_CLASSES, c])


def classify(data: np.ndarray) -> np.ndarray:
    cls = np.full(data.shape, np.nan)
    has = ~np.isnan(data)
    cls[has & (data < 0.12)] = 1
    for i, (lo, hi) in enumerate(zip(BINS[:-1], BINS[1:]), start=2):
        cls[has & (data >= lo) & (data < hi)] = i
    cls[has & (data >= 0.30)] = 6
    return cls


# ---------------------------------------------------------------------------
# Load rasters at startup (downsample for speed; full array kept for zoom)
# ---------------------------------------------------------------------------
STEP = 3  # reduce to ~1333×585 for initial render; still sharp enough


def load_raster(path, step=STEP):
    with rasterio.open(path) as src:
        data = src.read(1).astype(float)
        nodata = src.nodata
        transform = src.transform
        height, width = data.shape
        rows = np.arange(0, height, step)
        cols = np.arange(0, width, step)
        lons, _ = xy(transform, np.zeros(len(cols), dtype=int), cols)
        _, lats = xy(transform, rows, np.zeros(len(rows), dtype=int))
        lons = np.array(lons)
        lats = np.array(lats)
    if nodata is not None:
        data[data == nodata] = np.nan
    data_ds = data[::step, ::step]
    return data_ds, lons, lats


print("Loading rasters…")
DATA = {k: load_raster(v) for k, v in PATHS.items()}
CLS = {k: classify(arr) for k, (arr, _, _) in DATA.items()}
print("Done.")

# ---------------------------------------------------------------------------
# Helper to build a heatmap trace
# ---------------------------------------------------------------------------

def make_trace(key, lons, lats):
    arr, _, _ = DATA[key]
    cls = CLS[key]
    return go.Heatmap(
        z=cls,
        x=lons,
        y=lats,
        zmin=0,
        zmax=N_CLASSES - 1,
        colorscale=COLORSCALE,
        showscale=False,
        customdata=arr,
        hovertemplate=(
            "Lon: %{x:.4f}<br>"
            "Lat: %{y:.4f}<br>"
            "CF: %{customdata:.4f}<extra></extra>"
        ),
        name=key,
    )


def make_legend_traces():
    """Invisible scatter traces that act as a legend."""
    traces = []
    for i, (label, color) in enumerate(zip(LABELS, COLORS_HEX)):
        traces.append(go.Scatter(
            x=[None], y=[None],
            mode="markers",
            marker=dict(size=12, color=color, symbol="square",
                        line=dict(width=0.5, color="grey")),
            name=label,
            showlegend=True,
        ))
    return traces


# ---------------------------------------------------------------------------
# Dash app
# ---------------------------------------------------------------------------
app = dash.Dash(__name__)
app.title = "CF Mean Explorer"

app.layout = html.Div([
    html.H2("Climate Capacity Factor Mean Explorer", style={"margin": "12px 0 4px 12px"}),

    html.Div([
        html.Label("Scenario:", style={"fontWeight": "bold", "marginRight": 8}),
        dcc.RadioItems(
            id="scenario",
            options=[
                {"label": "RCP 2.6", "value": "rcp26"},
                {"label": "RCP 8.5", "value": "rcp85"},
                {"label": "Side by side", "value": "both"},
            ],
            value="both",
            inline=True,
            style={"display": "inline-block"},
        ),
    ], style={"margin": "0 12px 8px 12px"}),

    dcc.Graph(
        id="map",
        style={"height": "80vh"},
        config={"scrollZoom": True, "displayModeBar": True},
    ),
    dcc.Store(id="zoom-store", data={}),
], style={"fontFamily": "sans-serif"})


@app.callback(Output("zoom-store", "data"),
              Input("map", "relayoutData"),
              prevent_initial_call=True)
def store_zoom(relayout):
    if not relayout:
        return dash.no_update
    # Reset on autorange (double-click)
    if any("autorange" in k for k in relayout):
        return {}
    xr = [None, None]
    yr = [None, None]
    for k, v in relayout.items():
        if "xaxis" in k and "range[0]" in k:
            xr[0] = v
        elif "xaxis" in k and "range[1]" in k:
            xr[1] = v
        elif "yaxis" in k and "range[0]" in k:
            yr[0] = v
        elif "yaxis" in k and "range[1]" in k:
            yr[1] = v
    if xr[0] is not None and yr[0] is not None:
        return {"xrange": xr, "yrange": yr}
    return dash.no_update


@app.callback(Output("map", "figure"), Input("scenario", "value"), State("zoom-store", "data"))
def update_figure(scenario, zoom):
    _, lons26, lats26 = DATA["rcp26"]
    _, lons85, lats85 = DATA["rcp85"]

    if scenario == "both":
        fig = make_subplots(
            rows=1, cols=2,
            subplot_titles=["RCP 2.6", "RCP 8.5"],
            shared_yaxes=True,
            horizontal_spacing=0.02,
        )
        fig.add_trace(make_trace("rcp26", lons26, lats26), row=1, col=1)
        fig.add_trace(make_trace("rcp85", lons85, lats85), row=1, col=2)
        for tr in make_legend_traces():
            fig.add_trace(tr, row=1, col=1)
        fig.update_layout(legend=dict(
            orientation="h", y=-0.08, x=0.5, xanchor="center"
        ))
    else:
        lons = lons26 if scenario == "rcp26" else lons85
        lats = lats26 if scenario == "rcp26" else lats85
        fig = go.Figure()
        fig.add_trace(make_trace(scenario, lons, lats))
        for tr in make_legend_traces():
            fig.add_trace(tr)
        fig.update_layout(legend=dict(
            orientation="h", y=-0.08, x=0.5, xanchor="center"
        ))
        title = "RCP 2.6" if scenario == "rcp26" else "RCP 8.5"
        fig.update_layout(title=title)

    fig.update_layout(
        margin=dict(l=10, r=10, t=40, b=80),
        plot_bgcolor="white",
        paper_bgcolor="white",
        yaxis=dict(scaleanchor="x", scaleratio=1),
    )
    fig.update_xaxes(title_text="Longitude")
    fig.update_yaxes(title_text="Latitude")
    if zoom:
        xrange = zoom.get("xrange")
        yrange = zoom.get("yrange")
        if xrange and yrange:
            fig.update_xaxes(range=xrange)
            fig.update_yaxes(range=yrange)
    return fig


if __name__ == "__main__":
    app.run(debug=False, port=8053)
