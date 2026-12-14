import os

import numpy as np
import pytest

from cohere_beamlines.aps_34ide import detectors


def _detector(data_dir, **params):
    return detectors.create_detector('34ideEiger2', {'data_dir': data_dir, **params})


def test_aps_34ide_frame_files_numeric_order_and_ignored_files(tmp_path):
    folder = tmp_path / 'AuSTO1_1'
    folder.mkdir()
    for name in ('crys_010.h5', 'crys_002.h5', 'crys_001.h5', 'crys_000001.tif', '._crys_001.h5', 'notes.txt'):
        (folder / name).write_bytes(b'')
    names = [os.path.basename(f) for f in detectors.frame_files(str(folder))]
    assert names == ['crys_001.h5', 'crys_002.h5', 'crys_010.h5']


def test_aps_34ide_scan_dirs_ranges(tmp_path, aps34ide):
    for scan in (101, 102, 105, 110):
        aps34ide.make_scan(tmp_path, scan, aps34ide.energy_scan(8.0, 2), aps34ide.QUARTER_AREA, extras=False)

    def found(ranges, **kw):
        return [[s for s, _ in r] for r in detectors.scan_dirs(str(tmp_path), ranges, **kw)]

    assert found([[101, 101]]) == [[101]]
    assert found([[100, 105]]) == [[101, 102, 105]]
    assert found([[100, 102], [105, 120]]) == [[101, 102], [105, 110]]
    # a range with no folder must not swallow the first scan of the next range
    assert found([[90, 100], [105, 105]]) == [[105]]
    assert found([[101, 110]], exclude_scans=[102]) == [[101, 105, 110]]
    assert found([[101, 110]], min_frames=3) == []


def test_aps_34ide_scan_dirs_min_frames_counts_only_h5(tmp_path, aps34ide):
    aps34ide.make_scan(tmp_path, 7, aps34ide.energy_scan(8.0, 2), aps34ide.QUARTER_AREA, extras=True)
    assert detectors.scan_dirs(str(tmp_path), [[7, 7]], min_frames=3) == []
    assert [s for s, _ in detectors.scan_dirs(str(tmp_path), [[7, 7]], min_frames=2)[0]] == [7]


def test_aps_34ide_get_scan_array_full_frame(data_dir):
    import h5py
    d = _detector(data_dir)
    folder = os.path.join(data_dir, 'AuSTO1_279728')
    data, offset = d.get_scan_array(folder)
    assert data.shape == (1028, 1062, 3)                # (x, y, frames): frames are transposed from (y, x)
    assert data.dtype == np.float64
    assert offset == [0, 0]
    assert data.min() >= 0                              # gap and bad pixels (-1) are zeroed
    with h5py.File(detectors.frame_files(folder)[1], 'r') as f:
        raw = f['entry1/data/data'][()]
    assert np.array_equal(data[..., 1], np.where(raw.T < 0, 0, raw.T))


def test_aps_34ide_get_scan_array_saved_area(data_dir, aps34ide):
    d = _detector(data_dir)
    data, _ = d.get_scan_array(os.path.join(data_dir, 'AuSTO1_279781'))
    assert data.shape == (514, 531, 5)
    assert tuple(d.det_roi) == aps34ide.QUARTER_AREA
    assert d.get_det_roi() == [514, 1028, 531, 1062]              # absolute [x start, x end, y start, y end]
    assert d.get_realpixelpos([10, 20]) == [524, 551]             # relative to the saved area -> absolute


def test_aps_34ide_saved_area_follows_the_scan(data_dir, aps34ide):
    d = _detector(data_dir)
    d.get_scan_array(os.path.join(data_dir, 'AuSTO1_279781'))
    d.get_scan_array(os.path.join(data_dir, 'AuSTO1_279728'))
    assert tuple(d.det_roi) == aps34ide.FULL_AREA


def test_aps_34ide_max_crop(tmp_path, aps34ide):
    folder = tmp_path / 'AuSTO1_8'
    folder.mkdir()
    rng = np.random.default_rng(0)
    for i in range(1, 4):
        frame = rng.poisson(0.2, size=(531, 514)).astype(np.int32)      # stored (y, x)
        # Bragg peak centred at x=250, y=260, a few pixels wide (a single bright pixel counts as a hot pixel)
        yy, xx = np.mgrid[-3:4, -3:4]
        frame[257:264, 247:254] += (1000 * i * np.exp(-(xx ** 2 + yy ** 2) / 2.0)).astype(np.int32)
        aps34ide.write_frame(str(folder / f'crys_{i:03d}.h5'), 8, 8.0 + 0.01 * i, aps34ide.QUARTER_AREA,
                             frame=frame, rng=rng)
    data, offset = _detector(str(tmp_path), max_crop=[64, 64]).get_scan_array(str(folder))
    assert data.shape == (64, 64, 3)
    assert offset == [250 - 32, 260 - 32]                                # crop centred on the peak
    assert data[32, 32, 2] == data.max()


def test_aps_34ide_saved_area_changed_during_scan(tmp_path, aps34ide):
    folder, _ = aps34ide.make_scan(tmp_path, 9, aps34ide.energy_scan(8.0, 2), aps34ide.QUARTER_AREA, extras=False)
    aps34ide.write_frame(os.path.join(folder, 'crys_003.h5'), 9, 8.02, aps34ide.FULL_AREA)
    with pytest.raises(ValueError, match='saved detector area'):
        _detector(str(tmp_path)).get_scan_array(folder)


def test_aps_34ide_folder_without_frames(tmp_path):
    folder = tmp_path / 'AuSTO1_5'
    folder.mkdir()
    (folder / 'crys_000001.tif').write_bytes(b'')
    with pytest.raises(ValueError, match='no .h5 frame files'):
        _detector(str(tmp_path)).get_scan_array(str(folder))


def test_aps_34ide_darkfield(data_dir, tmp_path):
    tifffile = pytest.importorskip('tifffile')
    # a beam-off frame of the full detector, stored (y, x) like an ImageJ image; one hot pixel at x=600, y=700
    dark = np.zeros((1062, 1028), dtype=np.float32)
    dark[700, 600] = 5
    tifffile.imwrite(str(tmp_path / 'dark.tif'), dark)
    d = _detector(data_dir, darkfield_filename=str(tmp_path / 'dark.tif'))
    data, _ = d.get_scan_array(os.path.join(data_dir, 'AuSTO1_279781'))
    assert np.all(data[600 - 514, 700 - 531, :] == 0)

    tifffile.imwrite(str(tmp_path / 'dark_quarter.tif'), dark[531:, 514:])
    with pytest.raises(ValueError, match='full-detector frame'):
        _detector(data_dir, darkfield_filename=str(tmp_path / 'dark_quarter.tif'))


def test_aps_34ide_check_mandatory_params(tmp_path):
    detectors.check_mandatory_params('34ideEiger2', {'data_dir': str(tmp_path)})
    with pytest.raises(ValueError, match='data_dir'):
        detectors.check_mandatory_params('34ideEiger2', {})
    with pytest.raises(ValueError, match='does not exist'):
        detectors.check_mandatory_params('34ideEiger2', {'data_dir': str(tmp_path / 'missing')})
    with pytest.raises(ValueError, match='darkfield'):
        detectors.check_mandatory_params('34ideEiger2',
                                         {'data_dir': str(tmp_path), 'darkfield_filename': 'missing.tif'})


def test_aps_34ide_create_detector_returns_requested_detector(tmp_path):
    d = detectors.create_detector('34ideEiger2', {'data_dir': str(tmp_path)})
    assert isinstance(d, detectors.Detector_34ideEiger2)
    assert d.name == '34ideEiger2' and d.dims == (1028, 1062) and d.pixel == (75.0e-6, 75.0e-6)
