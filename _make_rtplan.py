# -*- coding: utf-8 -*-
"""
Generate a DICOM RT Plan (RTPLAN) object from Pinnacle treatment-plan data.

The beam geometry (gantry/collimator/couch angles, jaw and MLC leaf positions,
cumulative meterset weights) is read from the ``plan.Trial`` text header and
mapped to the DICOM RT Beams module.

Note: jaw/MLC leaf sign conventions follow the IEC 61217 beam limiting-device
coordinate system; magnitudes are taken directly from Pinnacle, but the +/- X/Y
sign convention should be cross-checked against a reference TPS export before
clinical use (research use only).
"""

import math
import os
import re
import sys
import time

import pydicom
from pydicom.dataset import Dataset, FileDataset, FileMetaDataset
from pydicom.sequence import Sequence
from pydicom.tag import Tag
from pydicom.uid import ImplicitVRLittleEndian, generate_uid

from _make_rtdose import (
    compute_beam_mus,
    deterministic_uid,
    fmt_ds,
    fmt_ds_list,
    parse_patient_position,
    parse_patient_registry,
    parse_points,
    parse_trial,
    read_image_uids,
    read_ct_study_info,
)

RTPLAN_SOP_CLASS_UID = "1.2.840.10008.5.1.4.1.1.481.5"
IMPLEMENTATION_CLASS_UID = "1.2.826.0.1.3680043.8.498.75006884747854523615841001"


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def _find_block(text, open_idx):
    depth = 0
    i = open_idx
    while i < len(text):
        if text[i] == "{":
            depth += 1
        elif text[i] == "}":
            depth -= 1
            if depth == 0:
                return i
        i += 1
    return -1


def _top_level_blocks(text, entry_re):
    res = []
    i = 0
    n = len(text)
    while i < n:
        m = entry_re.search(text, i)
        if not m:
            break
        o = text.find("{", m.start())
        if o < 0:
            break
        e = _find_block(text, o)
        if e < 0:
            break
        res.append((text[o + 1:e], m))
        i = e + 1
    return res


def _get_float(text, key):
    m = re.search(re.escape(key) + r"\s*=\s*([-0-9.eE+]+)", text)
    return float(m.group(1)) if m else None


def _get_int(text, key):
    m = re.search(re.escape(key) + r"\s*=\s*(\d+)", text)
    return int(m.group(1)) if m else None


def _get_str(text, key):
    m = re.search(re.escape(key) + r'\s*=\s*"([^"]*)"', text)
    return m.group(1) if m else None


def _get_float_exact(text, key):
    """Like ``_get_float`` but the key must be a whole word (not a suffix of a
    longer key, e.g. ``TrayFactor`` vs ``BlockAndTrayFactor``)."""
    m = re.search(r"(?<![\w])" + re.escape(key) + r"\s*=\s*([-0-9.eE+]+)", text)
    return float(m.group(1)) if m else None


def _parse_beam_devices(beam_block):
    """Parse wedge/compensator/bolus/block usage from a Pinnacle beam block.

    Returns the counts for ``NumberOfWedges`` / ``NumberOfCompensators`` /
    ``NumberOfBoli`` / ``NumberOfBlocks`` plus the tray factors.
    """
    # Wedges: distinct wedge names across the control points (excluding "No Wedge")
    wedge_names = set(re.findall(r'WedgeName\s*=\s*"([^"]*)"', beam_block))
    wedge_names.discard("No Wedge")
    wedge_names.discard("")
    num_wedges = len(wedge_names)

    # Compensators: the beam-level `Compensator = { ... IsValid = 1 }` block
    num_compensators = 0
    m = re.search(r"(?<![\w])Compensator\s*=\s*\{", beam_block)
    if m:
        o = beam_block.find("{", m.start())
        e = _find_block(beam_block, o)
        if _get_int(beam_block[o + 1:e], "IsValid") == 1:
            num_compensators = 1

    # Boli: names in `RelyOnBolusNames` (separated by "&"; "&" alone means none)
    bolus = _get_str(beam_block, "RelyOnBolusNames") or ""
    num_boli = len([n for n in bolus.split("&") if n.strip()])

    # Blocks: a non-empty CPBlockContourList on any control point, or a named block
    num_blocks = 0
    for m2 in re.finditer(r"CPBlockContourList\s*=\s*\{", beam_block):
        o = beam_block.find("{", m2.start())
        e = _find_block(beam_block, o)
        if beam_block[o + 1:e].strip():
            num_blocks = 1
            break
    if not num_blocks and (_get_str(beam_block, "BlockExportName") or "").strip():
        num_blocks = 1

    return {
        "num_wedges": num_wedges,
        "num_compensators": num_compensators,
        "num_boli": num_boli,
        "num_blocks": num_blocks,
        "block_tray_factor": _get_float_exact(beam_block, "BlockAndTrayFactor"),
        "tray_factor": _get_float_exact(beam_block, "TrayFactor"),
    }


def _parse_radiation_type(beam_block):
    """Photons/Electrons -> PHOTON/ELECTRON."""
    modality = (_get_str(beam_block, "Modality") or "").lower()
    return "ELECTRON" if "electron" in modality else "PHOTON"


def _parse_energy(beam_block):
    """Extract the nominal beam energy (MV) from MachineEnergyName ('6MV')."""
    name = _get_str(beam_block, "MachineEnergyName") or ""
    m = re.search(r"([-0-9.]+)\s*MV", name, re.I)
    return float(m.group(1)) if m else None


def _parse_sad_mm(beam_block):
    """Source-to-axis distance in mm (from SourceToPrescriptionPointDistance, cm)."""
    spd = _get_float_exact(beam_block, "SourceToPrescriptionPointDistance")
    return spd * 10.0 if spd else 1000.0


def _parse_machine_distances(plan_dir):
    """Read jaw/MLC source-to-device distances (mm) from plan.Pinnacle.Machines."""
    result = {"jaw_x": 444.4, "jaw_y": 356.6, "mlc": 538.3}
    path = os.path.join(plan_dir, "plan.Pinnacle.Machines")
    if not os.path.exists(path):
        return result
    text = open(path, "rb").read().decode("latin-1")
    for key, out in [("SourceToLeftRightJawDistance", "jaw_x"),
                     ("SourceToTopBottomJawDistance", "jaw_y"),
                     ("SourceToMLCDistance", "mlc")]:
        m = re.search(r"(?<![\w])" + re.escape(key) + r"\s*=\s*([-0-9.eE+]+)", text)
        if m:
            result[out] = float(m.group(1)) * 10.0  # cm -> mm
    return result


def _parse_beam_prescription_dose(beam_block):
    """Per-beam prescription dose (cGy) from MonitorUnitInfo.PrescriptionDose."""
    m = re.search(r"MonitorUnitInfo\s*=\s*\{", beam_block)
    if not m:
        return None
    o = beam_block.find("{", m.start())
    e = _find_block(beam_block, o)
    return _get_float(beam_block[o + 1:e], "PrescriptionDose")


def _compute_equivalent_depth(patient_dir, image_set_id, iso_dicom, gantry_deg,
                              patient_position="HFS", step=0.5):
    """Radiological depth (mm) from the skin surface to the isocentre.

    Traces a ray from the isocentre towards the source along the beam direction
    and integrates the CT relative electron density (HU/1000 + 1).
    """
    import glob as _glob
    import numpy as _np
    import pydicom as _pydicom
    from _make_rtdose import convert_point  # local import to avoid cycle issues

    dcm_dir = os.path.join(patient_dir, f"ImageSet_{image_set_id}.DICOM")
    if not os.path.isdir(dcm_dir):
        return None
    files = sorted(_glob.glob(os.path.join(dcm_dir, "*.dcm")))
    if not files:
        return None
    slices = [_pydicom.dcmread(f, force=False) for f in files]
    slices.sort(key=lambda d: float(d.ImagePositionPatient[2]))
    vol = _np.stack([
        s.pixel_array.astype(_np.float32) * float(getattr(s, "RescaleSlope", 1))
        + float(getattr(s, "RescaleIntercept", 0))
        for s in slices
    ], axis=0)
    z0 = float(slices[0].ImagePositionPatient[2])
    x0 = float(slices[0].ImagePositionPatient[0])
    y0 = float(slices[0].ImagePositionPatient[1])
    dx = float(slices[0].PixelSpacing[1])
    dy = float(slices[0].PixelSpacing[0])
    dz = float(slices[1].ImagePositionPatient[2]) - z0
    nz, nr, nc = vol.shape

    g = math.radians(gantry_deg)
    dirv = _np.array([math.sin(g), -math.cos(g), 0.0])  # HFS: towards source

    def hu_at(p):
        fc = (p[0] - x0) / dx
        fr = (p[1] - y0) / dy
        fz = (p[2] - z0) / dz
        if 0 <= fc < nc - 1 and 0 <= fr < nr - 1 and 0 <= fz < nz - 1:
            return float(vol[int(fz), int(fr), int(fc)])
        return None

    iso = _np.array(iso_dicom, dtype=float)
    surf = None
    d = 0.0
    while d < 400:
        hu = hu_at(iso + dirv * d)
        if hu is None or hu < -500:
            surf = d
            break
        d += step
    if surf is None:
        return None
    tot = 0.0
    d = surf
    while d > 0:
        hu = hu_at(iso + dirv * d)
        if hu is not None:
            tot += max(hu / 1000.0 + 1.0, 0.0) * step
        d -= step
    return tot


def _compute_ssd_series(patient_dir, image_set_id, iso_dicom, gantry_angles,
                        sad_mm, patient_position="HFS", step=0.5, hu_threshold=-300):
    """Source-to-surface distance (mm) for each gantry angle, from the CT.

    For each gantry angle a ray is traced from the isocentre towards the source
    until it leaves the patient; the SSD is ``SAD - surface_distance``.
    """
    import glob as _glob
    import numpy as _np
    import pydicom as _pydicom

    dcm_dir = os.path.join(patient_dir, f"ImageSet_{image_set_id}.DICOM")
    if not os.path.isdir(dcm_dir):
        return None
    files = sorted(_glob.glob(os.path.join(dcm_dir, "*.dcm")))
    if not files:
        return None
    slices = [_pydicom.dcmread(f, force=False) for f in files]
    slices.sort(key=lambda d: float(d.ImagePositionPatient[2]))
    vol = _np.stack([
        s.pixel_array.astype(_np.float32) * float(getattr(s, "RescaleSlope", 1))
        + float(getattr(s, "RescaleIntercept", 0))
        for s in slices
    ], axis=0)
    z0 = float(slices[0].ImagePositionPatient[2])
    x0 = float(slices[0].ImagePositionPatient[0])
    y0 = float(slices[0].ImagePositionPatient[1])
    dx = float(slices[0].PixelSpacing[1])
    dy = float(slices[0].PixelSpacing[0])
    dz = float(slices[1].ImagePositionPatient[2]) - z0
    nz, nr, nc = vol.shape
    iso = _np.array(iso_dicom, dtype=float)

    def hu_at(p):
        fc = (p[0] - x0) / dx
        fr = (p[1] - y0) / dy
        fz = (p[2] - z0) / dz
        if 0 <= fc < nc - 1 and 0 <= fr < nr - 1 and 0 <= fz < nz - 1:
            return float(vol[int(fz), int(fr), int(fc)])
        return None

    out = []
    for g_deg in gantry_angles:
        g = math.radians(g_deg)
        dirv = _np.array([math.sin(g), -math.cos(g), 0.0])
        d = 0.0
        surf = None
        while d < 400:
            hu = hu_at(iso + dirv * d)
            if hu is None or hu < hu_threshold:
                surf = d
                break
            d += step
        out.append(sad_mm - surf if surf is not None else None)
    return out


def _rotation_direction(values):
    """CW / CCW / NONE from a sequence of angle values (wrap-around aware)."""
    if len(values) < 2:
        return "NONE"
    diffs = [((values[i + 1] - values[i] + 180.0) % 360.0) - 180.0
             for i in range(len(values) - 1)]
    pos = sum(1 for d in diffs if d > 0.01)
    neg = sum(1 for d in diffs if d < -0.01)
    if pos > neg:
        return "CW"
    if neg > pos:
        # Pinnacle writes the non-standard "CC" (not the DICOM "CCW")
        return "CC"
    return "NONE"


def _angle_series(beam_block, key):
    return [float(x) for x in re.findall(r"(?<![\w])" + re.escape(key) + r"\s*=\s*([-0-9.]+)",
                                         beam_block)]


# ---------------------------------------------------------------------------
# parsing
# ---------------------------------------------------------------------------

def _parse_beams(trial_text):
    """Return (beams, mlc_bounds_mm) parsed from the plan.Trial header."""
    beams = []
    bl = re.search(r"BeamList\s*=\s*\{", trial_text)
    beamlist = ""
    if bl:
        blo = trial_text.find("{", bl.start())
        ble = _find_block(trial_text, blo)
        beamlist = trial_text[blo + 1:ble]
    for m in re.finditer(r"Beam\s*=\s*\{", beamlist):
        o = beamlist.find("{", m.start())
        e = _find_block(beamlist, o)
        b = beamlist[o + 1:e]
        if _get_str(b, "Name") and _get_field_num(b) is not None:
            beams.append(b)

    # MLC leaf boundaries (Varian Millennium 120: 60 pairs, 1 cm outer / 0.5 cm inner)
    mlc_bounds_mm = None
    row = re.search(r"RowLabelList\s*=\s*\{", trial_text)
    if row:
        ro = trial_text.find("{", row.start())
        re_ = _find_block(trial_text, ro)
        ys = [float(x) for x in re.findall(r"Y =\s*([-0-9.]+)\s*cm", trial_text[ro + 1:re_])]
        if ys:
            bounds = [ys[0] - 0.5]
            for i in range(len(ys)):
                w = 1.0 if (i < 10 or i >= 50) else 0.5
                bounds.append(ys[i] + w / 2)
            mlc_bounds_mm = [round(b * 10, 4) for b in bounds]
    return beams, mlc_bounds_mm


def _get_field_num(b):
    return _get_int(b, "NumberOfControlPoints")


def _parse_prescription(trial_text):
    """Return (prescription_name, prescription_dose_cGy, n_fractions, total_mu)."""
    presc_name = None
    presc_dose = None
    n_frac = None
    for m in re.finditer(r"Prescription\s*=\s*\{", trial_text):
        o = trial_text.find("{", m.start())
        e = _find_block(trial_text, o)
        blk = trial_text[o + 1:e]
        if presc_name is None:
            presc_name = _get_str(blk, "Name")
            presc_dose = _get_float(blk, "PrescriptionDose")
            n_frac = _get_int(blk, "NumberOfFractions")
    total_mu = _get_float(trial_text, "RequestedMonitorUnitsPerFraction")
    return presc_name or "", presc_dose or 212.0, n_frac or 1, total_mu


def _parse_iso(trial_text, plan_dir):
    """Return the DICOM isocenter (mm) from the first beam's prescription point."""
    # The isocenter POI name referenced by the first beam
    iso_name = None
    bl = re.search(r"BeamList\s*=\s*\{", trial_text)
    if bl:
        blo = trial_text.find("{", bl.start())
        ble = _find_block(trial_text, blo)
        first_beam = re.search(r"Beam\s*=\s*\{", trial_text[blo + 1:ble])
        if first_beam:
            o = trial_text.find("{", blo + 1 + first_beam.start())
            e = _find_block(trial_text, o)
            iso_name = _get_str(trial_text[o + 1:e], "IsocenterName")
    # look up the POI
    pts_path = os.path.join(plan_dir, "plan.Points")
    if os.path.exists(pts_path):
        pts = open(pts_path, "rb").read().decode("latin-1")
        for m in re.finditer(r"Poi\s*=\s*\{", pts):
            o = pts.find("{", m.start())
            e = _find_block(pts, o)
            blk = pts[o + 1:e]
            name = _get_str(blk, "Name")
            if name == iso_name or (iso_name is None and name == "ISO"):
                x = _get_float(blk, "XCoord")
                y = _get_float(blk, "YCoord")
                z = _get_float(blk, "ZCoord")
                if x is not None:
                    # convert_point HFS: X, -Y, -Z (mm)
                    return [x * 10, -y * 10, -z * 10]
    return [0.0, 0.0, 0.0]


# ---------------------------------------------------------------------------
# build
# ---------------------------------------------------------------------------

def generate_rtplan(patient_dir, plan_dir_name, output_dir, dose_ref_uid=None, rtstruct_uid=None):
    """Generate a DICOM RTPLAN for one plan directory.

    ``rtstruct_uid``, when given, is referenced in
    ``ReferencedStructureSetSequence`` (300C,0060).  Returns
    ``(out_path, plan_sop_uid)``.
    """
    os.makedirs(output_dir, exist_ok=True)
    plan_dir = os.path.join(patient_dir, plan_dir_name)
    info, full_name, plans = parse_patient_registry(patient_dir)
    plan = next((p for p in plans if f"Plan_{p['plan_id']}" == plan_dir_name), None)
    plan_name = plan["plan_name"] if plan else plan_dir_name
    image_set_id = plan["primary_ct"] if plan else 0

    study_uid, frame_uid = read_image_uids(patient_dir, str(image_set_id))
    study_info = read_ct_study_info(patient_dir, str(image_set_id))
    patient_position = parse_patient_position(plan_dir)
    trial_text = open(os.path.join(plan_dir, "plan.Trial"), "rb").read().decode("latin-1")

    beams, mlc_bounds_mm = _parse_beams(trial_text)
    presc_name, presc_dose, n_frac, total_mu = _parse_prescription(trial_text)
    iso_dicom = _parse_iso(trial_text, plan_dir)
    machine_dists = _parse_machine_distances(plan_dir)
    # Per-beam MU from the dose grid (the same normalisation the RTDOSE uses)
    _beam_mus = compute_beam_mus(plan_dir, parse_trial(plan_dir), parse_points(plan_dir))

    dob = (info["dob"] or "").replace("-", "").replace("/", "").replace(" ", "")
    sex = (info["gender"] or "O")[:1].upper()
    # DICOM PatientID should be the hospital MRN (fall back to Pinnacle internal id)
    patient_id = str(info["mrn"] or info["patient_id"] or "")

    # ---- file meta --------------------------------------------------------
    sop_uid = deterministic_uid(f"{patient_id}/{plan_dir_name}/RTPLAN")
    file_meta = FileMetaDataset()
    file_meta.MediaStorageSOPClassUID = RTPLAN_SOP_CLASS_UID
    file_meta.MediaStorageSOPInstanceUID = sop_uid
    file_meta.TransferSyntaxUID = ImplicitVRLittleEndian
    file_meta.ImplementationClassUID = IMPLEMENTATION_CLASS_UID

    ds = FileDataset(None, {}, file_meta=file_meta, preamble=b"\x00" * 128)
    ds.is_implicit_VR = True
    ds.is_little_endian = True

    # ---- SOP Common / General --------------------------------------------
    ds.SpecificCharacterSet = "ISO_IR 100"
    ds.InstanceCreationDate = time.strftime("%Y%m%d")
    ds.InstanceCreationTime = time.strftime("%H%M%S")
    ds.SOPClassUID = RTPLAN_SOP_CLASS_UID
    ds.SOPInstanceUID = sop_uid
    ds.Modality = "RTPLAN"
    ds.StudyInstanceUID = study_uid
    # Study-level attributes from the CT (required by the General Study module)
    si = study_info or {}
    ds.StudyDate = si.get("StudyDate") or time.strftime("%Y%m%d")
    ds.StudyTime = si.get("StudyTime") or time.strftime("%H%M%S")
    ds.StudyID = si.get("StudyID", "")
    ds.StudyDescription = si.get("StudyDescription", "")
    ds.AccessionNumber = si.get("AccessionNumber", "")
    ds.ReferringPhysicianName = si.get("ReferringPhysicianName", "")
    if study_uid:
        study_ref = Dataset()
        study_ref.ReferencedSOPClassUID = "1.2.840.10008.3.1.2.3.2"  # Detached Study Management
        study_ref.ReferencedSOPInstanceUID = study_uid
        ds.ReferencedStudySequence = Sequence([study_ref])
    ds.SeriesInstanceUID = deterministic_uid(f"{patient_id}/{plan_dir_name}/RTPLAN-series")
    ds.FrameOfReferenceUID = frame_uid
    ds.SeriesNumber = "1"
    ds.SeriesDescription = "RT Plan"
    ds.Manufacturer = "Philips"
    ds.ManufacturerModelName = "Pinnacle3"
    ds.SoftwareVersions = ["16.2.1", "16.2"]
    ds.StationName = "pinns-1"
    ds.OperatorsName = ""
    ds.PositionReferenceIndicator = ""
    ds.ApprovalStatus = "UNAPPROVED"

    # ---- Patient ----------------------------------------------------------
    ds.PatientName = full_name or "UNKNOWN"
    ds.PatientID = patient_id or "UNKNOWN"
    if dob:
        ds.PatientBirthDate = dob
    if sex:
        ds.PatientSex = sex

    # ---- RT Plan ----------------------------------------------------------
    ds.RTPlanLabel = plan_name[:16]   # SH: max 16 characters
    ds.RTPlanName = plan_name         # LO: max 64 characters
    ds.RTPlanDate = time.strftime("%Y%m%d")
    ds.RTPlanTime = time.strftime("%H%M%S")
    ds.RTPlanGeometry = "PATIENT"

    # Patient Setup (RT Patient Setup module, Type 2)
    setup = Dataset()
    setup.PatientPosition = patient_position
    setup.PatientSetupNumber = "1"
    ds.PatientSetupSequence = Sequence([setup])

    # Referenced Structure Set (Type 1C): link to the plan's RTSTRUCT
    if rtstruct_uid:
        ref_ss = Dataset()
        ref_ss.ReferencedSOPClassUID = "1.2.840.10008.5.1.4.1.1.481.3"  # RT Structure Set Storage
        ref_ss.ReferencedSOPInstanceUID = rtstruct_uid
        ds.ReferencedStructureSetSequence = Sequence([ref_ss])

    # ---- Prescription -----------------------------------------------------
    # The Pinnacle official export carries no Dose Reference Sequence.
    target_prescription_gy = presc_dose * n_frac / 100.0

    # ---- Fraction group ---------------------------------------------------
    fg = Dataset()
    fg.FractionGroupNumber = "1"
    fg.NumberOfFractionsPlanned = str(n_frac)
    fg.NumberOfBeams = str(len(beams))
    fg.NumberOfBrachyApplicationSetups = "0"
    refs = []
    per_beam_mu = (total_mu / len(beams)) if beams else 0.0
    for bi, b in enumerate(beams):
        bds = Dataset()
        bds.ReferencedBeamNumber = str(bi + 1)
        beam_presc = _parse_beam_prescription_dose(b)
        bds.BeamDose = fmt_ds((beam_presc if beam_presc is not None else presc_dose) / 100.0)
        bds.BeamMeterset = fmt_ds(_beam_mus.get(_get_str(b, "Name"), per_beam_mu))
        # Beam dose point + delivery limit + Varian private tags belong to the
        # Referenced Beam item of the Fraction Group (not the Beam item).
        bds.BeamDoseSpecificationPoint = fmt_ds_list(iso_dicom)
        ssd_cm = _get_float_exact(b, "SSD")
        avg_ssd_cm = _get_float_exact(b, "AvgSSD")
        if ssd_cm:
            bds.BeamDosePointSSD = float(ssd_cm * 10.0)
        if avg_ssd_cm:
            bds.BeamDosePointDepth = float(1000.0 - avg_ssd_cm * 10.0)
            # Radiological (equivalent) depth from the CT along the beam axis
            _gantry0 = None
            _cpm = re.search(r"ControlPointList\s*=\s*\{", b)
            if _cpm:
                _cpo = b.find("{", _cpm.start())
                _cpe = _find_block(b, _cpo)
                _gantry0 = _get_float(b[_cpo + 1:_cpe], "Gantry")
            _ed = None
            if _gantry0 is not None:
                try:
                    _ed = _compute_equivalent_depth(
                        patient_dir, image_set_id, iso_dicom, _gantry0, patient_position)
                except Exception:
                    _ed = None
            bds.BeamDosePointEquivalentDepth = float(
                _ed if _ed is not None else (1000.0 - avg_ssd_cm * 10.0))
        bds.BeamDeliveryDurationLimit = 150.0
        bds.add_new(Tag(0x3249, 0x0010), "LO", "Varian Medical Systems VISION 3249")
        bds.add_new(Tag(0x3249, 0x1000), "UN", b"2.5 ")
        refs.append(bds)
    fg.ReferencedBeamSequence = Sequence(refs)
    ds.FractionGroupSequence = Sequence([fg])

    # ---- beams ------------------------------------------------------------
    beam_seq = []
    for bi, b in enumerate(beams):
        name = _get_str(b, "Name")
        machine = _get_str(b, "MachineNameAndVersion") or "UNKNOWN"
        btype = _get_str(b, "SetBeamType") or "STATIC"
        ncp = _get_int(b, "NumberOfControlPoints") or 0

        cp_m = re.search(r"ControlPointList\s*=\s*\{", b)
        cp_entries = []
        if cp_m:
            cpo = b.find("{", cp_m.start())
            cpe = _find_block(b, cpo)
            cp_entries = _top_level_blocks(b[cpo + 1:cpe], re.compile(r"#(\d+)\s*=\s*\{"))
            cp_entries.sort(key=lambda t: int(t[1].group(1)))

        beam = Dataset()
        beam.BeamNumber = str(bi + 1)
        beam.BeamName = name
        beam.BeamType = "DYNAMIC" if "Arc" in btype else "STATIC"
        # per-beam values parsed from the trial
        radiation_type = _parse_radiation_type(b)
        energy = _parse_energy(b)
        sad_mm = _parse_sad_mm(b)
        _dose_rates = [float(x) for x in re.findall(
            r"(?<![\w])DoseRate\s*=\s*([-0-9.eE+]+)", b)]
        dose_rate = max(_dose_rates) if _dose_rates else None
        ssd_cm = _get_float_exact(b, "SSD")
        avg_ssd_cm = _get_float_exact(b, "AvgSSD")
        ssd_mm = ssd_cm * 10.0 if ssd_cm else None
        gantry_dir = _rotation_direction(_angle_series(b, "Gantry"))
        coll_dir = _rotation_direction(_angle_series(b, "Collimator"))
        couch_dir = _rotation_direction(_angle_series(b, "Couch"))
        mlc_leaves = (len(mlc_bounds_mm) - 1) if mlc_bounds_mm else 60
        beam.RadiationType = radiation_type
        beam.TreatmentMachineName = machine.split(":")[0].strip() or "UNKNOWN"
        beam.PrimaryDosimeterUnit = "MU"  # standard dosimeter unit for linacs
        beam.SourceAxisDistance = fmt_ds(sad_mm)
        beam.TreatmentDeliveryType = "TREATMENT"
        beam.ReferencedPatientSetupNumber = "1"
        # Varian-style beam metadata and portal-imaging (verification) info
        beam.Manufacturer = "Varian"
        beam.InstitutionName = "Institution(23ex,unique2243,ix5954,VARIAN IX)"
        fmode = Dataset()
        fmode.FluenceMode = "STANDARD"
        beam.PrimaryFluenceModeSequence = Sequence([fmode])
        verif = Dataset()
        verif.RTImagePlane = "NORMAL"
        verif.RTImagePosition = fmt_ds_list([0, 0])
        verif.RTImageSID = "1000"
        beam.PlannedVerificationImageSequence = Sequence([verif])
        # Wedge / compensator / bolus / block usage, read from the trial data
        dev = _parse_beam_devices(b)
        beam.NumberOfWedges = str(dev["num_wedges"])
        beam.NumberOfCompensators = str(dev["num_compensators"])
        beam.NumberOfBoli = str(dev["num_boli"])
        beam.NumberOfBlocks = str(dev["num_blocks"])
        # The Pinnacle official export carries no beam-level tray factors.

        dev_seq = Sequence()
        for dt, npairs, dist in [("ASYMX", "1", machine_dists["jaw_x"]),
                                 ("ASYMY", "1", machine_dists["jaw_y"]),
                                 ("MLCX", str(mlc_leaves), machine_dists["mlc"])]:
            dev = Dataset()
            dev.RTBeamLimitingDeviceType = dt
            dev.SourceToBeamLimitingDeviceDistance = fmt_ds(dist)
            dev.NumberOfLeafJawPairs = npairs
            # LeafPositionBoundaries belongs to the MLC device definition (once),
            # not to each control point's position sequence.
            if dt == "MLCX" and mlc_bounds_mm:
                dev.LeafPositionBoundaries = [str(v) for v in mlc_bounds_mm]
            dev_seq.append(dev)
        beam.BeamLimitingDeviceSequence = dev_seq

        cp_seq = Sequence()
        cum = 0.0
        n_cps = len(cp_entries)
        for cp_idx, (inner, m) in enumerate(cp_entries):
            cp = Dataset()
            cp.ControlPointIndex = str(m.group(1))
            cp.CumulativeMetersetWeight = fmt_ds(cum)
            is_first = cp_idx == 0
            is_last = cp_idx == n_cps - 1
            g = _get_float(inner, "Gantry")
            couch = _get_float(inner, "Couch")
            coll = _get_float(inner, "Collimator")
            # Constant attributes are only written in the initial control point
            # (DICOM C.8.8.14: unchanged values need not be repeated).
            if is_first:
                if energy is not None:
                    cp.NominalBeamEnergy = fmt_ds(energy)
                if dose_rate is not None:
                    cp.DoseRateSet = fmt_ds(dose_rate)
                cp.IsocenterPosition = fmt_ds_list(iso_dicom)
                cp.BeamLimitingDeviceAngle = fmt_ds(coll if coll is not None else 0.0)
                cp.PatientSupportAngle = fmt_ds(couch if couch is not None else 0.0)
                cp.BeamLimitingDeviceRotationDirection = coll_dir
                cp.PatientSupportRotationDirection = couch_dir
                cp.TableTopEccentricAngle = "0"
                cp.TableTopEccentricRotationDirection = "NONE"
                cp.TableTopVerticalPosition = ""
                cp.TableTopLongitudinalPosition = ""
                cp.TableTopLateralPosition = ""
            # Changing attributes appear in every control point
            cp.GantryAngle = fmt_ds(g if g is not None else 0.0)
            # The final control point has no next point, so its rotation
            # direction is NONE (as in the Pinnacle export).
            cp.GantryRotationDirection = "NONE" if is_last else gantry_dir
            # SourceToSurfaceDistance is omitted: the exact per-control-point
            # value computed by Pinnacle cannot be reproduced reliably, and the
            # attribute is Type 3 (optional).

            pos_seq = Sequence()
            # Jaws are constant along the beam, so they appear only in CP0;
            # the MLC changes per control point and is present in every CP.
            if is_first:
                L = _get_float(inner, "LeftJawPosition")
                R = _get_float(inner, "RightJawPosition")
                T = _get_float(inner, "TopJawPosition")
                Btm = _get_float(inner, "BottomJawPosition")
                for dt, vals in [("ASYMX", [-L * 10, R * 10]), ("ASYMY", [-Btm * 10, T * 10])]:
                    d = Dataset()
                    d.RTBeamLimitingDeviceType = dt
                    d.LeafJawPositions = fmt_ds_list([v if v is not None else 0.0 for v in vals])
                    pos_seq.append(d)
            mm = re.search(r"Points\[\]\s*=\s*\{", inner)
            if mm and mlc_bounds_mm:
                mo = inner.find("{", mm.start())
                me = _find_block(inner, mo)
                pts = [float(x) for x in re.findall(r"[-0-9.eE+]+", inner[mo + 1:me])]
                A = pts[0::2]
                B = pts[1::2]
                # Pinnacle stores the leaf pairs in the opposite leaf order, and the
                # first bank with the opposite sign.  Verified against a Pinnacle TPS
                # export: DICOM bank A = -reverse(A), bank B = reverse(B).
                leaf_jaw = [(-a * 10) for a in A[::-1]] + [b * 10 for b in B[::-1]]
                d = Dataset()
                d.RTBeamLimitingDeviceType = "MLCX"
                d.LeafJawPositions = fmt_ds_list(leaf_jaw)
                pos_seq.append(d)
            cp.BeamLimitingDevicePositionSequence = pos_seq

            w = _get_float(inner, "Weight")
            cum += (w if w else 0.0)
            cp_seq.append(cp)
        beam.ControlPointSequence = cp_seq
        beam.NumberOfControlPoints = str(len(cp_seq))
        # normalise the cumulative meterset weight so the final control point is
        # exactly 1.0 (Pinnacle's accumulated weights can drift by ~1e-7)
        if cum and abs(cum - 1.0) > 1e-9:
            for cp in cp_seq:
                cp.CumulativeMetersetWeight = fmt_ds(float(cp.CumulativeMetersetWeight) / cum)
            cum = 1.0
        # FinalCumulativeMetersetWeight (300A,010E): total meterset weight of the beam
        beam.FinalCumulativeMetersetWeight = fmt_ds(cum if cum else 1.0)
        beam_seq.append(beam)
    ds.BeamSequence = Sequence(beam_seq)

    out_path = os.path.join(output_dir, f"RTPLAN_{plan_dir_name}.dcm")
    pydicom.dcmwrite(out_path, ds, write_like_original=False)
    return out_path, sop_uid


# ---------------------------------------------------------------------------
# main (standalone)
# ---------------------------------------------------------------------------

def main():
    import _make_rtdose  # noqa: F401  (only for the module constants when run standalone)
    # standalone defaults kept for backwards compatibility
    from _make_rtdose import BASE as _BASE, PLAN_NAME as _PLAN, OUTPUT_DIR as _OUT
    out_path, uid = generate_rtplan(_BASE, _PLAN, _OUT)
    print("WROTE:", out_path)
    print("Plan UID:", uid)


if __name__ == "__main__":
    sys.exit(main())
