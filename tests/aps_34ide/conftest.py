"""
Shared fixtures for the aps_34ide tests.

The tests build small synthetic 34-ID-E scans: one folder per scan, named <sample>_<scan number>, holding one
areaDetector NeXus file per frame with the entries aps_34ide reads. No beamline data is needed.
The helpers are given to the tests through the fixture `aps34ide`.
"""

import os
from types import SimpleNamespace

import numpy as np
import pytest

h5py = pytest.importorskip('h5py')

# full EIGER2 CdTe 1M detector (x, y) and the LaueGo calibration of aps_34ide/configuration/config_instr
FULL_AREA = (0, 1028, 0, 1062)                 # (x0, n_x, y0, n_y)
QUARTER_AREA = (514, 514, 531, 531)            # bottom-right quarter, as saved in scan 279781
DET_R = [0.0846661637, -0.979882, -2.97815313]
DET_P = [-21.057, -28.164, 194.656]
KHOZU_TILT = 27.99848
E_CRYS_001 = 8.151835407158702                 # energy of frame 1 of scan 279728 (keV)


def make_frame(area, rng, background=0.2):
    """Frame stored as the beamline stores it: (n_y, n_x) int32, gap rows/columns and a bad pixel set to -1."""
    x0, nx, y0, ny = area
    frame = rng.poisson(background, size=(ny, nx)).astype(np.int32)
    ys = np.arange(y0, y0 + ny)
    xs = np.arange(x0, x0 + nx)
    frame[(ys >= 512) & (ys <= 549), :] = -1          # gap between the two modules
    frame[:, (xs >= 513) & (xs <= 514)] = -1          # chip gap
    frame[ny // 3, nx // 3] = -1                      # a bad pixel
    return frame


def write_frame(path, scan, energy, area=FULL_AREA, frame=None, tilt=KHOZU_TILT, rng=None):
    """Writes one frame file with the entries aps_34ide reads."""
    if frame is None:
        frame = make_frame(area, rng if rng is not None else np.random.default_rng(0))
    x0, nx, y0, ny = area
    with h5py.File(path, 'w') as f:
        f['entry1/data/data'] = frame
        f['entry1/scanNum'] = np.array([scan], dtype=np.int32)
        f['entry1/sample/incident_energy'] = np.array([energy])
        f['entry1/sample/Khozu/tilt'] = np.array([tilt])
        for key, value in (('startx', x0), ('sizex', nx), ('starty', y0), ('sizey', ny), ('Nx', 1028), ('Ny', 1062)):
            f[f'entry1/detector/{key}'] = np.array([value], dtype=np.int32)
    return frame


def make_scan(data_dir, scan, energies, area=FULL_AREA, sample='AuSTO1', scan_in_files=None, extras=True, seed=0):
    """
    Creates <data_dir>/<sample>_<scan>/crys_001.h5 ... one file per energy (keV). Returns the folder and the raw
    frames. scan_in_files writes another scan number into the files (a reused folder). extras adds the files a real
    folder holds that must be ignored: .tif copies and a macOS '._' file.
    """
    folder = os.path.join(str(data_dir), f'{sample}_{scan}')
    os.makedirs(folder, exist_ok=True)
    rng = np.random.default_rng(seed)
    frames = []
    for i, energy in enumerate(energies, 1):
        frames.append(write_frame(os.path.join(folder, f'crys_{i:03d}.h5'),
                                  scan if scan_in_files is None else scan_in_files, energy, area, rng=rng))
        if extras:
            with open(os.path.join(folder, f'crys_{i:06d}.tif'), 'wb') as f:
                f.write(b'not read')
    if extras:
        with open(os.path.join(folder, '._crys_001.h5'), 'wb') as f:
            f.write(b'\x00\x05\x16\x07 AppleDouble')
    return folder, frames


def energy_scan(e0, n, step=0.01):
    return [e0 + i * step for i in range(n)]


def make_instr(data_dir, scan, config=None, instr=None, prep=None, need_det=True, calibration=True):
    """Builds the instrument the way cohere-ui does: create_instr(conf_maps, need_det=...)."""
    from cohere_beamlines.aps_34ide import instrument
    config_instr = {'data_dir': data_dir}
    if calibration:
        config_instr.update({'det_R': DET_R, 'det_P': DET_P})
    config_instr.update(instr or {})
    configs = {'config': {'scan': scan, **(config or {})}, 'config_instr': config_instr}
    if prep is not None:
        configs['config_prep'] = prep
    return instrument.create_instr(configs, need_det=need_det)


@pytest.fixture(scope='session')
def aps34ide():
    """Constants and helper functions of these tests."""
    return SimpleNamespace(FULL_AREA=FULL_AREA, QUARTER_AREA=QUARTER_AREA, DET_R=DET_R, DET_P=DET_P,
                           KHOZU_TILT=KHOZU_TILT, E_CRYS_001=E_CRYS_001, make_frame=make_frame,
                           write_frame=write_frame, make_scan=make_scan, energy_scan=energy_scan,
                           make_instr=make_instr)


@pytest.fixture(scope='session')
def data_dir(tmp_path_factory):
    """
    A data folder with:
      279728  full detector, 3 frames from the energy of crys_001.h5
      279781  bottom-right quarter, 5 frames, frame 3 lags (as early 34-ID-E scans did)
      279782  same quarter, 3 frames
      279783  folder named 279783 holding frames of scan 279784
      279785  constant energy (not an energy scan)
    """
    d = tmp_path_factory.mktemp('aps34ide_data')
    make_scan(d, 279728, energy_scan(E_CRYS_001, 3), FULL_AREA, seed=1)
    make_scan(d, 279781, [7.8423, 7.8523, 7.8628, 7.8683, 7.8823], QUARTER_AREA, seed=2)
    make_scan(d, 279782, energy_scan(7.90, 3), QUARTER_AREA, seed=3)
    make_scan(d, 279783, energy_scan(7.90, 2), QUARTER_AREA, scan_in_files=279784, seed=4)
    make_scan(d, 279785, [7.9, 7.9, 7.9], QUARTER_AREA, seed=5)
    return str(d)
