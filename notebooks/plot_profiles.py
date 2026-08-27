"""
Plot time--depth sections (Hovmoller diagrams) for MOM6-style ocean output.

Each dataset is expected to have:
    dims  : time (cftime), z_l (depth, positive down)
    vars  : thetao / so / sigma2  with dims (time, z_l)
            mlotst_max            with dims (time,)   -> overlaid as a line
"""

import numpy as np
import matplotlib.pyplot as plt
from mom6_tools.m6toolbox import weighted_temporal_mean

# Nice defaults per variable (name shown on the colorbar, units, colormap).
VAR_META = {
    "thetao": dict(name="Potential temperature", units="\u00b0C",        cmap="RdYlBu_r"),
    "so":     dict(name="Salinity",              units="psu",            cmap="viridis"),
    "sigma2": dict(name="Potential density \u03c3\u2082",
                   units="kg m$^{-3}$", cmap="cividis"),
}


def _decimal_years(times):
    """Convert a 1-D array of cftime datetime objects to decimal years.

    Calendar-agnostic (works for noleap, 360_day, gregorian, ...): for each
    timestamp it measures how far through *its own* year it sits by dividing
    two timedeltas, which is exact regardless of days-per-year.
    """
    out = np.empty(len(times), dtype="float64")
    for i, t in enumerate(times):
        start = t.__class__(t.year, 1, 1)
        end = t.__class__(t.year + 1, 1, 1)
        out[i] = t.year + (t - start) / (end - start)
    return out


def plot_profiles(datasets, var, labels=None, depth_max=None,
                        cmap=None, robust=True, vmin=None, vmax=None,
                        figsize=None, mld_color="k"):
    """Plot a variable as time--depth sections for several datasets.

    Parameters
    ----------
    datasets : sequence of xarray.Dataset
        Each must contain `var`, `mlotst_max`, and coords `time`, `z_l`.
    var : {"thetao", "so", "sigma2"} or any (time, z_l) variable name.
    labels : list of str, optional
        Panel titles, one per dataset. Defaults to "Dataset 1", ...
    depth_max : float, optional
        Deepest depth (m) to show. Default = full column. Use e.g. 1000 to
        zoom on the upper ocean where the mixed layer lives.
    cmap : str, optional
        Override the default colormap for `var`.
    robust : bool
        If True (default), color limits use the 2nd/98th percentiles across
        all panels (ignores outliers). Ignored if vmin/vmax are given.
    vmin, vmax : float, optional
        Explicit shared color limits.
    figsize : (w, h), optional
    mld_color : color for the mlotst_max overlay line.

    Returns
    -------
    fig, axes
    """
    datasets = list(datasets)
    n = len(datasets)
    meta = VAR_META.get(var, dict(name=var, units="", cmap="viridis"))
    cmap = cmap or meta["cmap"]

    # Shared color scale across every panel for a fair comparison. When
    # depth_max is set, only the retained depth range feeds the limits, so the
    # colormap is optimised for what you actually see rather than the deep column.
    def _values_in_range(ds):
        da = ds[var]
        if depth_max is not None:
            da = da.sel(z_l=slice(None, depth_max))
        return np.ravel(np.asarray(da.values))

    if vmin is None or vmax is None:
        allvals = np.concatenate([_values_in_range(ds) for ds in datasets])
        allvals = allvals[np.isfinite(allvals)]
        if robust:
            lo, hi = np.percentile(allvals, [2, 98])
        else:
            lo, hi = allvals.min(), allvals.max()
        vmin = lo if vmin is None else vmin
        vmax = hi if vmax is None else vmax

    if labels is None:
        labels = [f"Dataset {i + 1}" for i in range(n)]
    if figsize is None:
        figsize = (11, 2.6 * n)

    fig, axes = plt.subplots(n, 1, figsize=figsize, sharex=True, sharey=True,
                             constrained_layout=True)
    if n == 1:
        axes = np.array([axes])

    pcm = None
    for ax, ds, lab in zip(axes, datasets, labels):
        years = _decimal_years(ds["time"].values)
        z = np.asarray(ds["z_l"].values)
        # pcolormesh wants C shaped (depth, time)
        data = ds[var].transpose("z_l", "time").values

        pcm = ax.pcolormesh(years, z, data, cmap=cmap,
                            vmin=vmin, vmax=vmax, shading="auto")

        # Mixed-layer depth overlaid on the same depth axis.
        ax.plot(years, np.asarray(ds["mlotst_max"].values),
                color=mld_color, lw=1.1, label="Max MLD (mlotst_max)")

        ax.set_ylabel("Depth (m)")
        ax.set_title(lab, loc="left", fontsize=10, fontweight="bold")

    # y-axis: deepest at the bottom, surface (0) at the top. sharey=True means
    # setting one axis sets them all, so do it once.
    zmax = max(np.asarray(ds["z_l"].values).max() for ds in datasets)
    bottom = depth_max if depth_max is not None else zmax
    axes[0].set_ylim(bottom, 0)

    axes[0].legend(loc="lower right", fontsize=8, framealpha=0.9)
    axes[-1].set_xlabel("Time (years)")

    label = f"{meta['name']} ({meta['units']})" if meta["units"] else meta["name"]
    cbar = fig.colorbar(pcm, ax=list(axes), shrink=0.9, pad=0.02, extend="both")
    cbar.set_label(label)

    return fig, axes
