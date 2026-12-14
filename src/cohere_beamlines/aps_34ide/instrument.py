# #########################################################################
# Copyright (c) , UChicago Argonne, LLC. All rights reserved.             #
#                                                                         #
# See LICENSE file.                                                       #
# #########################################################################
"""
Instrument for APS 34-ID-E (aps_34ide), adapted from aps_34idc/instrument.py.

Differences from 34-ID-C:
  * there is no SPEC file; metadata comes from the per-frame .h5 files of each scan;
  * scans are energy scans (scan motor = Diffractometer.energymot_name): sample and detector do not move,
    each frame has its own energy;
  * the detector geometry is the LaueGo detector calibration (det_R, det_P in config_instr) instead of
    diffractometer arm angles, and q is computed directly from it (no xrayutilities detector model);
  * the saved detector area changes per scan, so it is looked up for the scan being processed.
"""

import os
import numpy as np
import h5py
from cohere_beamlines.aps_34ide.diffractometers import Diffractometer
import cohere_beamlines.aps_34ide.detectors as det
from cohere_beamlines.common.instr import Instrument

HC = 12.398419843320026     # h * c in keV * Angstrom


def energy_factor(energy):
    """
    Factor converting an energy value to eV, using the same rule as Instrument.convert_energy:
    values below 1000 are taken as keV, otherwise as eV.
    """
    return 1000 if np.floor(np.log10(energy)) < 3 else 1


def rotation_matrix(rvec):
    """
    Rotation matrix of a rotation vector (unit axis times angle in radians), as LaueGo defines det_R.
    """
    rvec = np.asarray(rvec, dtype=float)
    angle = np.linalg.norm(rvec)
    if angle == 0:
        return np.eye(3)
    k = rvec / angle
    K = np.array([[0.0, -k[2], k[1]], [k[2], 0.0, -k[0]], [-k[1], k[0], 0.0]])
    return np.eye(3) + np.sin(angle) * K + (1.0 - np.cos(angle)) * (K @ K)


class LaueGoDetectorGeometry:
    """
    Maps detector pixels to lab positions with a LaueGo detector calibration.

    Lab frame: LaueGo beam line coordinates, Z along the beam (downstream), Y up.
    A pixel (px, py) of the full, unbinned detector (0-based; px counts along x / Nx, py along y / Ny) is at
        XYZ = rho(R) . (xd + P),   xd = ((px - (Nx-1)/2) * sizeX/Nx,  (py - (Ny-1)/2) * sizeY/Ny,  0)
    i.e. the detector is translated by P (mm) in its own frame and then rotated by R.
    """

    def __init__(self, R, P, n_pixels, size_mm, incident=(0, 0, 1)):
        self.rho = rotation_matrix(R)
        self.P = np.asarray(P, dtype=float)
        self.n = np.asarray(n_pixels, dtype=float)
        self.pitch = np.asarray(size_mm, dtype=float) / self.n
        self.ki_hat = np.asarray(incident, dtype=float) / np.linalg.norm(incident)

    def directions(self, px, py):
        """
        Unit vectors from the sample to the pixels. px, py: 1D sequences -> array (len(px), len(py), 3).
        """
        xd = (np.asarray(px, dtype=float) - 0.5 * (self.n[0] - 1)) * self.pitch[0] + self.P[0]
        yd = (np.asarray(py, dtype=float) - 0.5 * (self.n[1] - 1)) * self.pitch[1] + self.P[1]
        X, Y = np.meshgrid(xd, yd, indexing='ij')
        v = np.stack([X, Y, np.full_like(X, self.P[2])], axis=-1) @ self.rho.T
        return v / np.linalg.norm(v, axis=-1, keepdims=True)

    def q(self, px, py, energy_kev):
        """
        Scattering vector q = k (kf_hat - ki_hat) in 1/Angstrom, array (len(px), len(py), 3).
        """
        k = 2.0 * np.pi * energy_kev / HC
        return k * (self.directions(px, py) - self.ki_hat)


class Instrument_aps_34ide(Instrument):
    """
      This class encapsulates instruments: diffractometer and detector used for that experiment.
      It provides interface to get the classes encapsulating the diffractometer and detector.
    """
    # locations inside the areaDetector NeXus .h5 frame files
    h5_energy_path = 'entry1/sample/incident_energy'    # keV
    h5_scannum_path = 'entry1/scanNum'
    # energies that differ by less than this (keV) count as unchanged, i.e. readback jitter, not an energy scan
    energy_scan_tolerance = 0.001

    def __init__(self, det_obj, diff_obj, conf_params):
        """
        Constructor

        :param det_obj: detector object, can be None
        :param diff_obj: diffractometer object, can be None
        """
        super(Instrument_aps_34ide, self).__init__(det_obj, diff_obj, conf_params)
        self._metadata_cache = {}

    def _config_instr(self):
        return (self.conf_params or {}).get('config_instr', None) or {}

    def _scan_frame_files(self, scan, data_dir=None):
        """
        Returns the ordered .h5 frame files of the scan, or None if they cannot be found.
        """
        if data_dir is None:
            data_dir = self._config_instr().get('data_dir', None)
        if data_dir is None and self.det_obj is not None:
            data_dir = self.det_obj.data_dir
        if data_dir is None or not os.path.isdir(data_dir):
            print(f'data_dir {data_dir} not configured or does not exist')
            return None
        found = det.scan_dirs(data_dir, [[scan, scan]])
        if len(found) == 0:
            print(f'No data directory found for scan {scan} in {data_dir}')
            return None
        files = det.frame_files(found[0][0][1])
        if len(files) == 0:
            print(f'No .h5 frame files found in {found[0][0][1]}')
            return None
        return files

    def _use_scan(self, scan):
        """
        The detector object is shared by all scans, but the saved detector area differs per scan.
        Sets the detector area of the given scan before geometry is calculated for it.
        """
        if self.det_obj is None:
            return
        files = self._scan_frame_files(scan)
        if files is not None:
            self.det_obj.set_scan_det_roi(files[0])

    def parse_metadata(self, scan, **kwargs):
        """
        Reads parameters for given scan from the .h5 frame files of that scan.
        Values not recorded in the files (e.g. detector distance) are expected in config_instr,
        which overrides anything parsed here.

        Parameters
        ----------
        scan : int
            scan number to use to recover the saved measurements
        kwargs : data_dir can be given; by default it is taken from config_instr

        Returns
        -------
        metadata
        """
        if scan is None:
            return {}
        scan = int(scan)
        data_dir = kwargs.get('data_dir', None)
        key = (scan, data_dir)
        if key not in self._metadata_cache:
            self._metadata_cache[key] = self._read_metadata(scan, data_dir)
        # return a copy: callers add to and convert the dictionary
        params = dict(self._metadata_cache[key])
        if 'scanmot_posns' in params:
            params['scanmot_posns'] = params['scanmot_posns'].copy()
        return params

    def _read_metadata(self, scan, data_dir):
        params = {}
        files = self._scan_frame_files(scan, data_dir)
        if files is None:
            return params

        # the detector object was created for this experiment, so its name is known
        if self.det_obj is not None:
            params['detector'] = self.det_obj.name

        # energy of every frame; also check every frame really belongs to this scan,
        # because a folder can hold frames of another scan if it was not renamed
        energies = []
        for fn in files:
            with h5py.File(fn, 'r') as f:
                file_scan = int(f[self.h5_scannum_path][0])
                if file_scan != scan:
                    msg = f'{fn} belongs to scan {file_scan}, not to scan {scan}. Was the folder name reused?'
                    raise ValueError(msg)
                energies.append(float(f[self.h5_energy_path][0]))
        energies = np.array(energies)

        params['energy'] = energies[0]          # energy at the start of the scan
        # it is an energy scan if the energy changes across the scan. Only then are the energies the scan
        # positions; the files hold no per-frame angle positions, so other scans are not supported.
        if len(energies) > 1 and np.ptp(energies) > self.energy_scan_tolerance:
            params['scanmot'] = self.diff_obj.energymot_name
            params['scanmot_posns'] = energies      # energy of each frame (keV)
            # typical spacing between neighbouring frames; the median ignores a single lagging point
            params['scan_step'] = float(np.median(np.diff(energies)))
        else:
            print(f'Energy does not change in scan {scan}: it is not an energy scan, '
                  f'and only energy scans are supported for 34-ID-E')

        # sample axes recorded in the .h5 files (for information; energy scans do not need them for geometry)
        axes = dict(zip(self.diff_obj.sampleaxes_mne, self.diff_obj.sampleaxes_name))
        with h5py.File(files[0], 'r') as f:
            for mne, h5_path in axes.items():
                if isinstance(h5_path, str) and len(h5_path) > 0 and h5_path in f:
                    params[mne] = float(f[h5_path][0])

        return params

    def datainfo4scans(self):
        """
        Finds existing sub-directories in data_dir that correspond to given scans and scan ranges.
        Parameters
        ----------
        Returns
        -------
        list
        """
        if not self.scan_ranges:
            return []
        scans_dirs = self.det_obj.dirs4scans(self.scan_ranges)
        # check before cohere reads and saves any data
        self._check_scan_numbers(scans_dirs)
        self._check_combinable(scans_dirs)
        return scans_dirs

    def _check_scan_numbers(self, scans_dirs):
        """
        A folder can hold frames of another scan if it was not renamed. Every frame must record the scan
        number of its folder.
        """
        for scan_range in scans_dirs:
            for scan, scan_dir in scan_range:
                for fn in det.frame_files(scan_dir):
                    with h5py.File(fn, 'r') as f:
                        file_scan = int(f[self.h5_scannum_path][0])
                    if file_scan != scan:
                        msg = (f'{fn} belongs to scan {file_scan}, not to scan {scan}. Was the folder name '
                               f'reused? Move the frames to their own folder or add {scan} to exclude_scans.')
                        raise ValueError(msg)

    def _check_combinable(self, scans_dirs):
        """
        Scans that cohere adds together must cover the same detector area; otherwise their arrays have
        different shapes and describe different detector pixels.
        """
        config = (self.conf_params or {}).get('config', {}) or {}
        if config.get('separate_scans', False):
            return
        # separate scan ranges and multipeak both add the scans of each range together
        if config.get('separate_scan_ranges', False) or config.get('multipeak', False):
            groups = scans_dirs
        else:
            groups = [[sd for scan_range in scans_dirs for sd in scan_range]]
        for group in groups:
            if len(group) < 2:
                continue
            rois = {}
            for scan, scan_dir in group:
                files = det.frame_files(scan_dir)
                if len(files) > 0:
                    rois[scan] = self.det_obj.read_det_roi(files[0])
            if len(set(rois.values())) > 1:
                msg = ('Scans to be combined saved different detector areas (x0, n_x, y0, n_y): ' +
                       ', '.join(f'{s}: {r}' for s, r in rois.items()) +
                       '. Combine only scans with the same saved area, or set separate_scans = True.')
                raise ValueError(msg)

    def get_q2(self, scan, slices, roi, geo=False):
        """
        Not used for 34-ID-E: the geometry is computed from the LaueGo detector calibration in get_RSM,
        get_pixelQ and get_geometry.
        """
        raise NotImplementedError('34-ID-E geometry is computed from det_R/det_P; see get_RSM, get_pixelQ '
                                  'and get_geometry')

    def _scan_geometry(self, scan):
        """
        Returns the detector geometry, the per-frame energies (keV) and the typical energy step (keV) of the scan.
        """
        diff = self.diff_obj
        params = self.parse_metadata(scan)
        # override with config params if any
        params.update(self._config_instr())
        if str(params.get('scanmot', '')).strip() != diff.energymot_name:
            msg = (f'scan {scan}: only energy scans (scanmot = "{diff.energymot_name}") are supported for 34-ID-E; '
                   f'the .h5 files hold no per-frame positions of other motors')
            raise ValueError(msg)
        energies = params.get('scanmot_posns', None)
        if energies is None or len(energies) < 2:
            raise ValueError(f'scan {scan}: per-frame energies are not available')
        energies = np.asarray(energies, dtype=float)
        energies = energies * energy_factor(np.max(energies)) / 1000.0      # keV
        # typical spacing between neighbouring frames; the median ignores a single lagging point
        step = float(np.median(np.diff(energies)))

        R = params.get('det_R', None)
        P = params.get('det_P', None)
        if R is None or P is None or len(R) != 3 or len(P) != 3:
            raise ValueError('det_R and det_P (LaueGo detector calibration: rotation vector in radians, '
                             'translation in mm) must be configured in config_instr')
        detector = self.det_obj
        size_mm = np.asarray(detector.dims, dtype=float) * np.asarray(detector.pixel, dtype=float) * 1000.0
        geometry = LaueGoDetectorGeometry(R, P, detector.dims, size_mm, diff.incidentaxis)
        return geometry, energies, step

    @staticmethod
    def _frame_index(frame, energies, scan):
        frame = int(frame)
        if not 0 <= frame < len(energies):
            raise ValueError(f'frame {frame} requested, but scan {scan} has {len(energies)} frames')
        return frame

    def _readable_scan(self, scan):
        """
        True if the scan's folder exists and its frames carry the energies of an energy scan.
        """
        try:
            return 'scanmot_posns' in self.parse_metadata(scan)
        except ValueError:
            return False

    def get_RSM(self, scan):
        """
        Returns q of every pixel of the scan's saved detector area for every frame, in the lab frame,
        in 1/nm, array of shape (n_x, n_y, n_frames, 3).
        """
        self._use_scan(scan)
        geometry, energies, _ = self._scan_geometry(scan)
        x0, x1, y0, y1 = self.det_obj.get_det_roi()
        dirs = geometry.directions(np.arange(x0, x1), np.arange(y0, y1)) - geometry.ki_hat    # (n_x, n_y, 3)
        k = 2.0 * np.pi * energies / HC * 10.0                                                 # 1/nm
        return dirs[:, :, None, :] * k[None, None, :, None]

    def get_pixelQ(self, pixel, scan):
        """
        Returns q (lab frame, 1/nm) of a pixel [x, y, frame]; x, y relative to the saved area, as cohere reports.
        """
        self._use_scan(scan)
        geometry, energies, _ = self._scan_geometry(scan)
        frame = self._frame_index(pixel[2], energies, scan)
        px, py = self.det_obj.get_realpixelpos(pixel[:2])
        return geometry.q([px], [py], energies[frame])[0, 0] * 10.0

    def get_geometry(self, max_ind, scan, conf_params, **kwargs):
        """
        Calculates geometry for given scan, at the intensity maximum max_ind = [x, y, frame] (x, y relative to the
        saved detector area, as cohere reports it).

        Returns (Trecip, Tdir, Q, ki, kf), as the base Instrument does: columns of Trecip are the q steps (1/nm,
        lab frame) of one array step along x, y and the frame (energy) axis, times binning; Tdir is the matching
        real space basis (nm); Q = kf - ki, ki and kf are in 1/Angstrom, with kf pointing at the maximum.
        With xtal=True returns (Trecip, None).

        For combined scans cohere's postprocessing asks for the LAST configured scan number. That folder may
        be missing or excluded at 34-ID-E (there is no SPEC file holding every scan), so the first readable
        scan of the configured ranges is used instead; it is also the scan max_ind was found in.
        """
        if not self._readable_scan(scan):
            candidates = [s for r in (self.scan_ranges or []) for s in range(r[0], r[-1] + 1) if s != scan]
            fallback = next((s for s in candidates if self._readable_scan(s)), None)
            if fallback is None:
                raise ValueError(f'cannot calculate geometry: metadata of scan {scan} cannot be read, '
                                 f'and no other configured scan is readable')
            print(f'Metadata of scan {scan} cannot be read; geometry is calculated with scan {fallback}')
            scan = fallback
        self._use_scan(scan)
        geometry, energies, step = self._scan_geometry(scan)

        binning = [1, 1, 1]
        if conf_params is not None and 'config_data' in conf_params:
            binning = conf_params['config_data'].get('binning', [1, 1, 1])

        if max_ind is not None:
            px, py = self.det_obj.get_realpixelpos(max_ind[:2])
            frame = self._frame_index(max_ind[2], energies, scan)
        else:
            # no intensity maximum known: use the centre of the saved detector area and the first frame
            x0, x1, y0, y1 = self.det_obj.get_det_roi()
            px, py = (x0 + x1 - 1) // 2, (y0 + y1 - 1) // 2
            frame = 0
            print(f'no intensity maximum given; geometry calculated at pixel ({px}, {py}) of frame 0')
        energy = energies[frame]

        q0 = geometry.q([px], [py], energy)[0, 0]
        Astar = (geometry.q([px + 1], [py], energy)[0, 0] - q0) * binning[0] * 10.0     # 1/nm
        Bstar = (geometry.q([px], [py + 1], energy)[0, 0] - q0) * binning[1] * 10.0
        Cstar = (geometry.q([px], [py], energy + step)[0, 0] - q0) * binning[2] * 10.0

        Trecip = np.zeros((3, 3))
        Trecip[:, 0] = Astar
        Trecip[:, 1] = Bstar
        Trecip[:, 2] = Cstar
        if kwargs.get('xtal', False):
            # the sample does not rotate, so the crystal frame is the lab frame
            return Trecip, None

        denom = np.dot(Astar, np.cross(Bstar, Cstar))
        A = 2 * np.pi * np.cross(Bstar, Cstar) / denom
        B = 2 * np.pi * np.cross(Cstar, Astar) / denom
        C = 2 * np.pi * np.cross(Astar, Bstar) / denom
        Tdir = np.array((A, B, C)).transpose()

        k = 2.0 * np.pi * energy / HC                       # 1/Angstrom
        ki = k * geometry.ki_hat
        kf = k * geometry.directions([px], [py])[0, 0]
        myq = kf - ki
        return (Trecip, Tdir, myq, ki, kf)


def create_instr(configs, **kwargs):
    """
    Build factory for the Instrument class.

    Parameters
    ----------
    configs : dict
        the parameters parsed from config file

    Returns
    -------
    Object
        Instrument object
    """
    diff_obj = Diffractometer()
    scan_ranges = None
    main_config_params = configs['config']
    instr_config_params = configs.get('config_instr', {}) or {}

    # parse scans to be saved in instrument object
    scan = main_config_params.get('scan', None)
    if 'config_mp' in configs:
        scan = configs['config_mp'].get('scan', None)
    if scan is not None:
        # 'scan' is configured as string. It can be a single scan, range, or combination separated by comma.
        # Parse the scan into list of scan ranges, defined by starting scan, and ending scan, inclusive.
        # The single scan has range defined as the same starting and ending scan.
        scan_ranges = []
        scan_units = [u for u in str(scan).replace(' ', '').split(',')]
        for u in scan_units:
            if '-' in u:
                r = u.split('-')
                scan_ranges.append([int(r[0]), int(r[1])])
            else:
                scan_ranges.append([int(u), int(u)])

    det_params = dict(instr_config_params)
    if 'config_prep' in configs:
        det_params.update(configs['config_prep'])

    # get detector name; there is no SPEC file to parse it from. If only one detector is defined, use it.
    detector = det_params.get('detector', None)
    if detector is None and len(det.dets) == 1:
        detector = next(iter(det.dets))
    if detector is None:
        raise ValueError('detector name not configured')

    need_det = kwargs.get('need_det', False)
    if need_det:
        # check only if detector is created for reading data
        # check for parameters, it will raise exception if failed
        det.check_mandatory_params(detector, det_params)

    det_obj = det.create_detector(detector, det_params)
    if det_obj is None:
        msg = f'failed create {detector} detector'
        raise ValueError(msg)

    instr = Instrument_aps_34ide(det_obj, diff_obj, configs)
    instr.scan_ranges = scan_ranges

    return instr
