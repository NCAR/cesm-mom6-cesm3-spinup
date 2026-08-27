"""
Create a topography edits netCDF file to eliminate velocity truncation errors.

Strategy:
  For each truncation hotspot, identify the (i,j) cell pair where a large
  depth difference creates vanishingly thin layers at depth.  Then shallow
  the deeper cell to match its shallower neighbour, closing the thin channel.

  We combine hotspots from cases 376, 379, G018, and G020 into a single edits file.
"""

import re, sys
import numpy as np
import netCDF4 as nc

# ── Configuration ──────────────────────────────────────────────────────────
topo_file = '/glade/campaign/cesm/cesmdata/inputdata/ocn/mom/tx2_3v3/ocean_topo_tx2_3v3_260305.nc'
# Case label -> rundir path
cases = {
    '376': '/glade/derecho/scratch/hannay/b.e30_alpha09d_m.B1850C_MTso_Gris_Marbl.ne30_t233_wgx3.376/run',
    '379': '/glade/derecho/scratch/hannay/b.e30_alpha09d_m.B1850C_MTso_Gris_Marbl.ne30_t233_wgx3.379/run',
    'G018': '/glade/derecho/scratch/gmarques/g.e30_a09a.GJRAv4.TL319_t233_wgx3_hycom1_N75.2026.018/run',
    'G020': '/glade/derecho/scratch/gmarques/g.e30_a09a.GJRAv4.TL319_t233_wgx3_hycom1_N75.2026.020/run',
}
out_file = '/glade/campaign/cgd/oce/projects/CESM-MOM6/diagnostics/cesm_mom6_progress/cesm3/cochairs_12August2026/notebooks/topo_edits_truncations.nc'

# ── Load topography ───────────────────────────────────────────────────────
print("Loading topography ...")
ds = nc.Dataset(topo_file)
depth = np.array(ds.variables['depth'][:], dtype=float)  # (ny, nx)
geolon = np.array(ds.variables['x'][:], dtype=float)
geolat = np.array(ds.variables['y'][:], dtype=float)
ny, nx = depth.shape
print(f"  Grid: nx={nx}, ny={ny}")
ds.close()

# Replace NaN with 0 for land
depth = np.where(np.isnan(depth), 0.0, depth)

# ── Parse truncation files ────────────────────────────────────────────────
header_re = re.compile(
    r'Time\s+(\d+)\s+(\d+)\s+([\d.]+)\s+'
    r'([UV])-velocity violation at\s+(\d+):\s+(\d+),\s+(\d+)\s+'
    r'\(\s*([-\d.]+)\s+E\s+([-\d.]+)\s+N\)\s+'
    r'Layers\s+(\d+)\s+to\s+(\d+)\.\s+dt\s*=\s*([\d.]+)'
)

def _parse_line_floats(lines, label):
    for line in lines:
        idx = line.find(label)
        if idx >= 0:
            after = line[idx + len(label):]
            return [float(x) for x in re.findall(
                r'[-+]?\d+\.?\d*E[+-]\d+|[-+]?\d+\.?\d+', after)]
    return []

def parse_truncation_file(filepath):
    with open(filepath) as f:
        lines = f.readlines()
    records = []
    i = 0
    while i < len(lines):
        m = header_re.search(lines[i])
        if not m:
            i += 1
            continue
        lon = float(m.group(8))
        if lon < -180:
            lon += 360
        rec = {
            'component': m.group(4),
            'lon': lon,
            'lat': float(m.group(9)),
        }
        i += 1
        block = []
        while i < len(lines) and '----------' not in lines[i]:
            block.append(lines[i])
            i += 1
        d = _parse_line_floats(block, 'D:')
        rec['depth_minus'] = d[0] if len(d) >= 1 else np.nan
        rec['depth_plus'] = d[1] if len(d) >= 2 else np.nan
        records.append(rec)
    return records

print("Parsing truncation files ...")
all_locs = {}  # (lon, lat) -> list of records
for case_label, rundir in cases.items():
    for comp in ['U', 'V']:
        recs = parse_truncation_file(f'{rundir}/{comp}_velocity_truncations')
        for r in recs:
            key = (r['lon'], r['lat'])
            if key not in all_locs:
                all_locs[key] = []
            all_locs[key].append(r)
    print(f"  Case {case_label}: parsed")

# Count events per location
loc_counts = {k: len(v) for k, v in all_locs.items()}
print(f"  {len(loc_counts)} unique truncation locations across all cases")

# ── Map lon/lat to nearest global (i,j) ───────────────────────────────────
def find_nearest_ij(lon_target, lat_target, geolon, geolat):
    """Find the nearest (j, i) index for a given lon/lat on the grid."""
    # Handle longitude wrapping
    dlon = geolon - lon_target
    # Wrap to [-180, 180]
    dlon = np.where(dlon > 180, dlon - 360, dlon)
    dlon = np.where(dlon < -180, dlon + 360, dlon)
    dlat = geolat - lat_target
    dist2 = dlon**2 + dlat**2
    idx = np.unravel_index(np.nanargmin(dist2), dist2.shape)
    return idx  # (j, i) in numpy order

# ── Identify cells that need editing ──────────────────────────────────────
# For each hotspot, find the cell and its neighbours, look for the depth
# step that creates thin layers, and propose an edit.

print("\nAnalyzing hotspot locations ...")

edits = {}  # (j, i) -> new_depth  (using max depth = shallowest proposal)

# Process all locations with >= 3 events (to avoid noise)
significant_locs = [(k, v) for k, v in loc_counts.items() if v >= 3]
significant_locs.sort(key=lambda x: -x[1])

print(f"  {len(significant_locs)} locations with >= 3 events")

for (lon, lat), count in significant_locs:
    j, i = find_nearest_ij(lon, lat, geolon, geolat)
    recs = all_locs[(lon, lat)]
    comp = recs[0]['component']

    # Get the depth at this cell and its relevant neighbours
    d_center = depth[j, i]

    # For U-velocity, the stencil is in the x-direction (i-1, i+1)
    # For V-velocity, the stencil is in the y-direction (j-1, j+1)
    # But the D- and D+ from the file tell us the depths on both sides

    # Get median D- and D+ from the truncation records
    d_minus_vals = [r['depth_minus'] for r in recs if not np.isnan(r['depth_minus'])]
    d_plus_vals = [r['depth_plus'] for r in recs if not np.isnan(r['depth_plus'])]
    d_minus = np.median(d_minus_vals) if d_minus_vals else np.nan
    d_plus = np.median(d_plus_vals) if d_plus_vals else np.nan

    if np.isnan(d_minus) or np.isnan(d_plus):
        continue

    # The truncation occurs because there's a depth step.
    # Strategy: make the deeper cell match the shallower one.
    d_shallow = min(d_minus, d_plus)
    d_deep = max(d_minus, d_plus)
    d_diff = d_deep - d_shallow

    if d_diff < 5:
        # Depth difference too small to be the cause; skip
        continue

    # Find which neighbour cell is deeper
    if comp == 'U':
        # Check i-1 and i+1
        im1 = (i - 1) % nx
        ip1 = (i + 1) % nx
        neighbours = [
            (j, im1, depth[j, im1]),
            (j, ip1, depth[j, ip1]),
        ]
    else:  # V
        # Check j-1 and j+1
        jm1 = max(j - 1, 0)
        jp1 = min(j + 1, ny - 1)
        neighbours = [
            (jm1, i, depth[jm1, i]),
            (jp1, i, depth[jp1, i]),
        ]

    # Also include the center cell
    all_cells = [(j, i, d_center)] + neighbours

    # Find the deepest cell
    deepest = max(all_cells, key=lambda x: x[2])
    shallowest_of_rest = min([c for c in all_cells if c != deepest], key=lambda x: x[2])

    # Only edit if the difference is significant
    if deepest[2] - shallowest_of_rest[2] < 5:
        continue

    jd, id_ = deepest[0], deepest[1]
    # New depth = match the shallower of the two sides
    new_depth = shallowest_of_rest[2]

    # Only propose if we're actually making it shallower
    if new_depth >= depth[jd, id_]:
        continue

    key = (jd, id_)
    if key in edits:
        # Take the shallowest proposal (most conservative)
        edits[key] = min(edits[key], new_depth)
    else:
        edits[key] = new_depth

print(f"\n  {len(edits)} cells identified for editing")

# ── Print proposed edits ──────────────────────────────────────────────────
print(f"\n{'='*90}")
print(f"Proposed topography edits")
print(f"{'='*90}")
print(f"{'j':>5s} {'i':>5s}  {'lon':>8s} {'lat':>8s}  {'old_depth':>10s} {'new_depth':>10s} {'change':>8s}")
print(f"{'-'*5} {'-'*5}  {'-'*8} {'-'*8}  {'-'*10} {'-'*10} {'-'*8}")

for (j, i), new_d in sorted(edits.items()):
    old_d = depth[j, i]
    lon_cell = geolon[j, i]
    lat_cell = geolat[j, i]
    print(f"{j:5d} {i:5d}  {lon_cell:8.2f} {lat_cell:8.2f}  {old_d:10.1f} {new_d:10.1f} {new_d-old_d:8.1f}")

# ── Write netCDF edits file ───────────────────────────────────────────────
print(f"\nWriting edits to: {out_file}")

n_edits = len(edits)
# Convert to 1-based indices for the edits file (Fortran convention)
i_edits = []
j_edits = []
z_edits = []

for (j, i), new_d in sorted(edits.items()):
    i_edits.append(i + 1)  # 1-based
    j_edits.append(j + 1)  # 1-based
    z_edits.append(-new_d)  # negative = below sea level

ds_out = nc.Dataset(out_file, 'w', format='NETCDF4')
ds_out.createDimension('nEdits', None)  # unlimited

v_i = ds_out.createVariable('iEdit', 'i4', ('nEdits',))
v_i.long_name = 'i-index of edited data'
v_i[:] = np.array(i_edits)

v_j = ds_out.createVariable('jEdit', 'i4', ('nEdits',))
v_j.long_name = 'j-index of edited data'
v_j[:] = np.array(j_edits)

v_z = ds_out.createVariable('zEdit', 'f8', ('nEdits',))
v_z.long_name = 'New value of data'
v_z.units = 'meters'
v_z[:] = np.array(z_edits)

v_ni = ds_out.createVariable('ni', 'i4')
v_ni.long_name = 'The size of the i-dimension of the dataset these edits apply to'
v_ni[:] = nx

v_nj = ds_out.createVariable('nj', 'i4')
v_nj.long_name = 'The size of the j-dimension of the dataset these edits apply to'
v_nj[:] = ny

from datetime import datetime
ds_out.history = f'Created {datetime.now().strftime("%Y-%m-%d %H:%M:%S")} to fix velocity truncation errors in cases 376, 379, G018, G020'
ds_out.source_topography = topo_file
ds_out.strategy = 'Shallow deeper cell to match shallower neighbour at truncation hotspots'

ds_out.close()
print(f"Done. {n_edits} edits written.")

# ── Verify ────────────────────────────────────────────────────────────────
print("\nVerification (ncdump):")
import subprocess
subprocess.run(['ncdump', out_file], check=True)
