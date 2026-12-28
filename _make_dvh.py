# -*- coding: utf-8 -*-
"""
Compute DVH (dose-volume histograms) from the dose grid + ROI contours and
attach them to the RTDOSE as a ``DVHSequence``.

DVH parameters (bin size, cumulative/differential, ...) are read from the
Pinnacle ``plan.Pinnacle`` ``DVHGroup`` block and then adapted to the actual
dose range (the max-dose override is only a display hint and must not clip the
real dose).
"""

import os
import re

import numpy as np
from pydicom.dataset import Dataset
from pydicom.sequence import Sequence

from _make_rtstruct import parse_pois, parse_rois


def parse_dvh_params(plan_dir):
    """Read DVHGroup parameters from ``plan.Pinnacle``.

    Returns a dict with keys: bin_size_cgy, num_bins, max_dose_cgy (None if
    unset), auto_max, auto_bin, cumulative.
    """
    defaults = {
        "bin_size_cgy": 1,
        "num_bins": 6997,
        "max_dose_cgy": None,
        "auto_max": True,
        "auto_bin": False,
        "cumulative": True,
    }
    path = os.path.join(plan_dir, "plan.Pinnacle")
    if not os.path.exists(path):
        return defaults
    text = open(path, "rb").read().decode("latin-1")

    def gint(key, d):
        m = re.search(re.escape(key) + r"\s*=\s*(\d+)", text)
        return int(m.group(1)) if m else d

    return {
        "bin_size_cgy": gint("BinSizeP", 1) or 1,
        "num_bins": gint("NumberOfBinsP", 6997),
        "max_dose_cgy": gint("MaxDoseOverride", 0) or None,
        "auto_max": bool(gint("AutoComputeMaxDose", 1)),
        "auto_bin": bool(gint("AutoComputeBinSize", 0)),
        "cumulative": bool(gint("CumulativeY", 1)),
    }


def _points_in_polygon(x, y, poly):
    """Vectorized ray-casting. ``poly`` is an (n, 2) array of (x, y) vertices."""
    n = len(poly)
    inside = np.zeros(len(x), dtype=bool)
    j = n - 1
    for i in range(n):
        xi, yi = poly[i]
        xj, yj = poly[j]
        cond = ((yi > y) != (yj > y)) & \
               (x < (xj - xi) * (y - yi) / (yj - yi + 1e-30) + xi)
        inside ^= cond
        j = i
    return inside


def rasterize_roi(curves, dims, origin, voxel):
    """Rasterize a ROI's curves into a bool mask ``[x, y, z]``.

    The dose grid is indexed ``[x, y, z]`` where (Pinnacle binary convention)
      x = Pinnacle X (ascending),
      y = (dim_y-1) - Pinnacle Y (descending / flipped),
      z = Pinnacle Z (ascending).
    """
    dim_x, dim_y, dim_z = dims
    ox, oy, oz = origin
    vx, vy, vz = voxel
    mask = np.zeros((dim_x, dim_y, dim_z), dtype=bool)

    for curve in curves:
        if len(curve) < 3:
            continue
        pts = np.asarray(curve, dtype=float)  # (n, 3) in Pinnacle cm
        z_idx = int(round((pts[0, 2] - oz) / vz))
        if not (0 <= z_idx < dim_z):
            continue
        px = (pts[:, 0] - ox) / vx
        py = (pts[:, 1] - oy) / vy
        py = (dim_y - 1) - py  # flip y to the dose-grid convention
        poly = np.column_stack([px, py])

        x0 = max(0, int(np.floor(poly[:, 0].min())))
        x1 = min(dim_x - 1, int(np.ceil(poly[:, 0].max())))
        y0 = max(0, int(np.floor(poly[:, 1].min())))
        y1 = min(dim_y - 1, int(np.ceil(poly[:, 1].max())))
        if x1 < x0 or y1 < y0:
            continue

        xidx = np.arange(x0, x1 + 1)
        yidx = np.arange(y0, y1 + 1)
        xs, ys = np.meshgrid(xidx + 0.5, yidx + 0.5)  # voxel centres
        inside = _points_in_polygon(xs.ravel(), ys.ravel(), poly)
        inside = inside.reshape(len(yidx), len(xidx))
        mask[xidx[None, :], yidx[:, None], z_idx] |= inside

    return mask


def _fmt_ds(v):
    return f"{v:.10g}"


def _compute_dvh_item(dose_xyz, mask, params, voxel_volume_cm3, roi_number):
    """Compute one DVH item (cumulative by default)."""
    d = dose_xyz[mask]
    if d.size == 0:
        return None

    min_gy = float(d.min())
    max_gy = float(d.max())
    mean_gy = float(d.mean())

    bin_size = params["bin_size_cgy"] or 1
    dose_cgy = d * 100.0

    # max dose: ensure the histogram covers the real dose (override must not clip)
    actual_max_cgy = int(np.ceil(dose_cgy.max()))
    override = params["max_dose_cgy"] or 0
    dvh_max_cgy = max(actual_max_cgy, override)

    # Cap the number of bins so DVHData stays well under the DICOM 64 kB element
    # limit (a 1 cGy bin over a ~70 Gy range would otherwise be too large).
    MAX_BINS = 1000
    if dvh_max_cgy / bin_size > MAX_BINS:
        bin_size = max(1, int(np.ceil(dvh_max_cgy / MAX_BINS)))
    dvh_max_cgy = int(np.ceil(dvh_max_cgy / bin_size) * bin_size)

    bin_idx = np.floor(dose_cgy / bin_size).astype(np.int64)
    n_bins = int(dvh_max_cgy // bin_size) + 1
    counts = np.bincount(bin_idx, minlength=n_bins)
    cum = np.cumsum(counts[::-1])[::-1]  # number of voxels with bin_idx >= i
    volume = cum * voxel_volume_cm3

    item = Dataset()
    item.DVHType = "CUMULATIVE" if params["cumulative"] else "DIFFERENTIAL"
    item.DoseUnits = "GY"
    item.DoseType = "PHYSICAL"
    item.DVHDoseScaling = "0.01"  # DVHData dose values are in cGy
    item.DVHVolumeUnits = "CM3"

    data = []
    for i in range(n_bins):
        data.append(str(i * bin_size))      # dose (cGy)
        data.append(_fmt_ds(volume[i]))      # volume (cm^3)
    item.DVHData = data
    item.DVHNumberOfBins = str(n_bins)
    item.DVHMinimumDose = _fmt_ds(min_gy)
    item.DVHMaximumDose = _fmt_ds(max_gy)
    item.DVHMeanDose = _fmt_ds(mean_gy)

    ref = Dataset()
    ref.ReferencedROINumber = str(roi_number)
    # DVH ROI Contribution Type (3004,0062), Type 1: the ROI is included in the DVH
    ref.DVHROIContributionType = "INCLUDED"
    item.DVHReferencedROISequence = Sequence([ref])
    return item


def build_dvh_sequence(plan_dir, dose_xyz, trial):
    """Build a DVHSequence for all contour ROIs.

    ``dose_xyz`` is the 3D physical dose ``[x, y, z]`` (Pinnacle coords, Gy).
    Returns a ``Sequence`` (or ``None`` if there are no contours / no params).
    """
    params = parse_dvh_params(plan_dir)
    pois = parse_pois(os.path.join(plan_dir, "plan.Points"))
    rois = parse_rois(os.path.join(plan_dir, "plan.roi"))
    if not rois:
        return None

    dims = (trial["dim_x"], trial["dim_y"], trial["dim_z"])
    origin = (trial["origin_x"], trial["origin_y"], trial["origin_z"])
    voxel = (trial["voxel_x"], trial["voxel_y"], trial["voxel_z"])
    voxel_volume_cm3 = trial["voxel_x"] * trial["voxel_y"] * trial["voxel_z"]

    items = []
    n_markers = len(pois)
    for i, roi in enumerate(rois):
        if not roi["curves"]:
            continue
        mask = rasterize_roi(roi["curves"], dims, origin, voxel)
        item = _compute_dvh_item(dose_xyz, mask, params, voxel_volume_cm3,
                                 roi_number=n_markers + i + 1)
        if item is not None:
            items.append(item)

    return Sequence(items) if items else None
