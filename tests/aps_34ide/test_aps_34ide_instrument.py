import numpy as np
import pytest

from cohere_beamlines.aps_34ide import instrument
from cohere_beamlines.aps_34ide import instr_schema
from cohere_beamlines.aps_34ide.diffractometers import Diffractometer

HC = 12.398419843320026        # keV * Angstrom


def _scans(scans_dirs):
    return [[scan for scan, _ in scan_range] for scan_range in scans_dirs]


def _reference_q(aps34ide, px, py, energy):
    """
    LaueGo pixel2XYZ written out independently: XYZ = rho(R) . (xd + P), beam along +Z. Returns q in 1/Angstrom.
    """
    R = np.asarray(aps34ide.DET_R, dtype=float)
    angle = np.linalg.norm(R)
    k = R / angle
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    rho = np.eye(3) + np.sin(angle) * K + (1 - np.cos(angle)) * K @ K
    xd = np.array([(px - 0.5 * (1028 - 1)) * 77.1 / 1028, (py - 0.5 * (1062 - 1)) * 79.65 / 1062, 0.0])
    xyz = rho @ (xd + np.asarray(aps34ide.DET_P))
    return 2 * np.pi * energy / HC * (xyz / np.linalg.norm(xyz) - np.array([0.0, 0.0, 1.0]))


@pytest.fixture
def full(data_dir, aps34ide):
    i = aps34ide.make_instr(data_dir, '279728')
    return i, i.parse_metadata(279728)['scanmot_posns']


@pytest.fixture
def quarter(data_dir, aps34ide):
    i = aps34ide.make_instr(data_dir, '279781')
    return i, i.parse_metadata(279781)['scanmot_posns']


# ---------------------------------------------------------------------------------- create_instr, finding scans

def test_aps_34ide_create_instr_uses_the_only_detector(data_dir, aps34ide):
    i = aps34ide.make_instr(data_dir, '279781')
    assert type(i.det_obj).__name__ == 'Detector_34ideEiger2'
    assert i.scan_ranges == [[279781, 279781]]


def test_aps_34ide_create_instr_scan_ranges(data_dir, aps34ide):
    i = aps34ide.make_instr(data_dir, '279781-279782, 279728', config={'separate_scans': True})
    assert i.scan_ranges == [[279781, 279782], [279728, 279728]]


def test_aps_34ide_create_instr_checks_data_dir(tmp_path, aps34ide):
    with pytest.raises(ValueError, match='does not exist'):
        aps34ide.make_instr(str(tmp_path / 'missing'), '1')


def test_aps_34ide_datainfo4scans(data_dir, aps34ide):
    assert _scans(aps34ide.make_instr(data_dir, '279781-279782').datainfo4scans()) == [[279781, 279782]]
    i = aps34ide.make_instr(data_dir, '279781-279783', prep={'exclude_scans': [279783]})
    assert _scans(i.datainfo4scans()) == [[279781, 279782]]


def test_aps_34ide_frames_of_another_scan_are_caught_before_output(data_dir, aps34ide):
    with pytest.raises(ValueError, match='belongs to scan 279784'):
        aps34ide.make_instr(data_dir, '279783').datainfo4scans()


def test_aps_34ide_scans_with_different_saved_areas_are_not_combined(data_dir, aps34ide):
    with pytest.raises(ValueError, match='different detector areas'):
        aps34ide.make_instr(data_dir, '279728,279781').datainfo4scans()
    # separate scans are fine
    i = aps34ide.make_instr(data_dir, '279728,279781', config={'separate_scans': True})
    assert _scans(i.datainfo4scans()) == [[279728], [279781]]
    # multipeak adds the scans of each range: a range mixing areas fails, separate ranges are fine
    with pytest.raises(ValueError, match='different detector areas'):
        aps34ide.make_instr(data_dir, '279728-279781', config={'multipeak': True}).datainfo4scans()
    aps34ide.make_instr(data_dir, '279728,279781', config={'multipeak': True}).datainfo4scans()


# ------------------------------------------------------------------------------------------------------- metadata

def test_aps_34ide_parse_metadata(data_dir, aps34ide):
    i = aps34ide.make_instr(data_dir, '279781')
    p = i.parse_metadata(279781)
    assert p['scanmot'] == Diffractometer.energymot_mne == 'monoE'
    assert p['detector'] == '34ideEiger2'
    assert len(p['scanmot_posns']) == 5 and p['energy'] == p['scanmot_posns'][0]
    assert p['scan_step'] == pytest.approx(np.median(np.diff(p['scanmot_posns'])))
    assert p['th'] == pytest.approx(aps34ide.KHOZU_TILT)
    # callers change the dictionary they get; the cached metadata must not change
    p['energy'] = -1.0
    p['scanmot_posns'][:] = 0
    q = i.parse_metadata(279781)
    assert q['energy'] > 0 and q['scanmot_posns'].min() > 0


def test_aps_34ide_parse_metadata_constant_energy(data_dir, aps34ide):
    p = aps34ide.make_instr(data_dir, '279785').parse_metadata(279785)
    assert 'scanmot' not in p and 'scanmot_posns' not in p and 'energy' in p


def test_aps_34ide_parse_metadata_missing_scan(data_dir, aps34ide):
    assert aps34ide.make_instr(data_dir, '279781').parse_metadata(279999) == {}


def test_aps_34ide_parse_metadata_like_the_gui(data_dir):
    # the GUIs build the instrument without a detector and ask for the first scan's metadata
    i = instrument.Instrument_aps_34ide(None, Diffractometer(), {'config': {}, 'config_instr': {'data_dir': data_dir}})
    p = i.parse_metadata(279728)
    keys = {f['key'] for section in instr_schema.INSTR_FIELDS.values() for f in section}
    assert set(p) - {'scanmot_posns'} <= keys
    assert {'det_R', 'det_P', 'data_dir', 'detector'} <= keys


# ------------------------------------------------------------------------------------------------------- geometry

def test_aps_34ide_rotation_matrix(aps34ide):
    rho = instrument.rotation_matrix(aps34ide.DET_R)
    assert np.allclose(rho @ rho.T, np.eye(3))
    assert np.isclose(np.linalg.det(rho), 1.0)
    assert np.allclose(rho @ np.asarray(aps34ide.DET_R), aps34ide.DET_R)        # the axis is unchanged
    assert np.allclose(instrument.rotation_matrix([0, 0, np.pi / 2]) @ [1, 0, 0], [0, 1, 0])
    assert np.allclose(instrument.rotation_matrix([0, 0, 0]), np.eye(3))


def test_aps_34ide_calibration_geometry(aps34ide):
    geo = instrument.LaueGoDetectorGeometry(aps34ide.DET_R, aps34ide.DET_P, (1028, 1062), (77.1, 79.65))
    normal = geo.rho @ np.array([0, 0, 1.0])
    assert np.isclose(np.degrees(np.arccos(normal[2])), 36.55, atol=0.01)        # detector normal 36.6 deg from beam
    corners = [np.degrees(np.arccos(geo.directions([x], [y])[0, 0, 2])) for x in (0, 1027) for y in (0, 1061)]
    assert 33.9 < min(corners) < 34.1 and 56.2 < max(corners) < 56.4            # 2theta covered: 34 - 56 deg


def test_aps_34ide_pixelQ_matches_reference_mapping(full, aps34ide):
    i, energies = full
    q = i.get_pixelQ([323, 853, 0], 279728)                                     # 1/nm
    assert np.allclose(q / 10.0, _reference_q(aps34ide, 323, 853, energies[0]), rtol=1e-12, atol=1e-12)


def test_aps_34ide_au111_regression(full):
    # brightest pixel of crys_001.h5 (scan 279728, x=323, y=853, 8.1518 keV): Au(111), a = 4.0782 A
    i, _ = full
    d = 2 * np.pi / np.linalg.norm(i.get_pixelQ([323, 853, 0], 279728)) * 10.0          # Angstrom
    assert d == pytest.approx(2.3312, abs=5e-4)
    assert abs(d / (4.0782 / np.sqrt(3)) - 1) < 0.011


def test_aps_34ide_pixelQ_uses_saved_area_and_frame_energy(quarter, aps34ide):
    i, energies = quarter
    q = i.get_pixelQ([120, 53, 2], 279781)                                      # relative pixel in the quarter
    assert np.allclose(q / 10.0, _reference_q(aps34ide, 634, 584, energies[2]))


def test_aps_34ide_rsm(quarter):
    i, energies = quarter
    rsm = i.get_RSM(279781)
    assert rsm.shape == (514, 531, 5, 3)                                        # (x, y, frames, 3), 1/nm
    assert np.allclose(rsm[120, 53, 2], i.get_pixelQ([120, 53, 2], 279781))
    assert np.allclose(rsm[7, 9, 4] / rsm[7, 9, 0], energies[4] / energies[0])  # fixed pixel: q scales with E


def test_aps_34ide_rsm_uses_the_requested_scan(data_dir, aps34ide):
    # cohere loads all scans first, then asks for geometry: the last loaded scan must not decide the area
    i = aps34ide.make_instr(data_dir, '279728,279781', config={'separate_scans': True})
    for scan_range in i.datainfo4scans():
        for _, folder in scan_range:
            i.get_scan_array(folder)
    assert i.get_RSM(279728).shape == (1028, 1062, 3, 3)


def test_aps_34ide_geometry(full, aps34ide):
    i, energies = full
    Trecip, Tdir, Q, ki, kf = i.get_geometry([323, 853, 0], 279728, {'config_data': {'binning': [1, 1, 1]}})
    ref = lambda px, py: _reference_q(aps34ide, px, py, energies[0])
    assert np.allclose(Tdir.T @ Trecip, 2 * np.pi * np.eye(3))                  # reciprocal bases
    assert np.allclose(Q, kf - ki)
    assert np.allclose(Q, ref(323, 853))                                        # Q at the maximum, 1/Angstrom
    assert np.isclose(np.linalg.norm(ki), 2 * np.pi * energies[0] / HC)
    assert np.isclose(np.linalg.norm(kf), np.linalg.norm(ki))
    # columns: q step of one pixel along x, one along y (1/nm) ...
    assert np.allclose(Trecip[:, 0], (ref(324, 853) - ref(323, 853)) * 10)
    assert np.allclose(Trecip[:, 1], (ref(323, 854) - ref(323, 853)) * 10)
    # ... and of one energy step: along Q, |dq| / |q| = dE / E
    c = Trecip[:, 2]
    assert abs(c @ Q) / np.linalg.norm(c) / np.linalg.norm(Q) > 0.999999
    assert np.isclose(np.linalg.norm(c) / 10.0 / np.linalg.norm(Q), 0.01 / energies[0])


def test_aps_34ide_geometry_binning_and_xtal(full):
    i, _ = full
    Trecip = i.get_geometry([323, 853, 0], 279728, {})[0]
    binned = i.get_geometry([323, 853, 0], 279728, {'config_data': {'binning': [2, 3, 4]}})[0]
    assert np.allclose(binned, Trecip * np.array([2, 3, 4]))
    B, none = i.get_geometry([323, 853, 0], 279728, {}, xtal=True)
    assert none is None and np.allclose(B, Trecip)


def test_aps_34ide_geometry_without_maximum(quarter):
    i, _ = quarter
    Trecip, Tdir, Q, ki, kf = i.get_geometry(None, 279781, {})
    assert np.all(np.isfinite(Tdir))


def test_aps_34ide_geometry_uses_median_energy_step(quarter):
    # scan 279781 has a lagging frame: the step is the median spacing, not (last - first) / (n - 1)
    i, energies = quarter
    Trecip, _, Q, _, _ = i.get_geometry([120, 53, 1], 279781, {})
    step = np.median(np.diff(energies))
    assert np.isclose(np.linalg.norm(Trecip[:, 2]) / 10.0 / np.linalg.norm(Q), step / energies[1])


def test_aps_34ide_geometry_falls_back_to_a_readable_scan(data_dir, aps34ide):
    # postprocessing asks for the last configured scan; 279790 has no folder
    i = aps34ide.make_instr(data_dir, '279781-279790', need_det=False)
    expected = i.get_geometry([120, 53, 1], 279781, {})
    fallback = i.get_geometry([120, 53, 1], 279790, {})
    for a, b in zip(expected, fallback):
        assert np.allclose(a, b)


def test_aps_34ide_geometry_errors(data_dir, full, aps34ide):
    i, _ = full
    with pytest.raises(ValueError, match='has 3 frames'):
        i.get_pixelQ([1, 1, 9], 279728)
    with pytest.raises(NotImplementedError):
        i.get_q2(279728, 'all', None)
    with pytest.raises(ValueError, match='det_R and det_P'):
        aps34ide.make_instr(data_dir, '279728', calibration=False).get_pixelQ([1, 1, 0], 279728)
    with pytest.raises(ValueError, match='only energy scans'):
        aps34ide.make_instr(data_dir, '279785').get_RSM(279785)
