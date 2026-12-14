# #########################################################################
# Copyright (c) , UChicago Argonne, LLC. All rights reserved.             #
#                                                                         #
# See LICENSE file.                                                       #
# #########################################################################
"""
Detectors for APS 34-ID-E (aps_34ide), adapted from aps_34idc/detectors.py.

Data layout at 34-ID-E:
    <data_dir>/<sample>_<scan number>/crys_001.h5, crys_002.h5, ...
Every .h5 file is an areaDetector NeXus file holding ONE frame (entry1/data/data) and the
metadata of that frame, including the detector area that was saved (entry1/detector/
startx, sizex, starty, sizey). The saved area can change from scan to scan.

Axis convention: cohere's read_tif/save_tif transpose images, so cohere frames are indexed
[x, y] (axis 0 = detector column x, axis 1 = detector row y). The .h5 frames are stored
[y, x] and are transposed on reading to follow the same convention. All detector areas
below are therefore in (x, y) order.
"""

import numpy as np
import os
import re
import h5py
try:
    import hdf5plugin  # noqa: F401  registers compression filters in case frames are compressed
except ImportError:
    pass
import cohere_core.utilities as ut
from cohere_beamlines.common.det import Detector
from abc import abstractmethod


def frame_files(scan_dir):
    """
    Returns the .h5 frame files of a scan directory, ordered by frame number.
    The detector and the instrument both use this function, so they always agree on frame order.

    :param scan_dir: directory with the frame files of one scan
    :return: list of full file paths, ordered by frame number
    """
    slices_files = {}
    for file_name in os.listdir(scan_dir):
        # skip hidden files, e.g. macOS '._crys_001.h5' metadata files on non-Mac drives
        if file_name.startswith('.'):
            continue
        # only .h5 files are used; the .tif copies in the same folder are skipped.
        # splitext removes the extension whatever its length ('.h5' is 3 characters, not 4)
        fnbase, ext = os.path.splitext(file_name)
        if ext != '.h5':
            continue
        # the file names end with the frame number, e.g. crys_001.h5 -> 1
        last_digits = re.search(r'\d+$', fnbase)
        if last_digits is not None:
            slices_files[int(last_digits.group())] = ut.join(scan_dir, file_name)
    return [slices_files[k] for k in sorted(slices_files.keys())]


def scan_dirs(data_dir, scans, min_frames=0, exclude_scans=()):
    """
    Finds directories with data that correspond to given scans or scan ranges.
    The scan number is the number at the end of the directory name, e.g. AuSTO1_279781 -> 279781.

    :param data_dir: directory holding one sub-directory per scan
    :param scans: list of sub-lists defining scan ranges, ordered. For single scan a range has the same
        scan as beginning and end.
        one scan example:
        scans : [[279781, 279781]]
        returns : [[(279781, f'{data_dir}/AuSTO1_279781')]]
    :param min_frames: scans with fewer .h5 frame files are skipped
    :param exclude_scans: scans to skip
    :return: list of sub-lists, each sublist containing tuples with the input scans and corresponding data
        directories within scan ranges. Empty sub-lists are removed.
    """
    # create empty results list that allocates a sub-list for each scan range
    scans_dirs_ranges = [[] for _ in range(len(scans))]
    if len(scans) == 0:
        return []
    sr_idx = 0

    # check for directories; note: they are visited in name order, which matches scan order only if
    # all folders in data_dir share the same sample prefix
    for scandir in sorted(os.listdir(data_dir)):
        scandir_full = ut.join(data_dir, scandir)
        if not os.path.isdir(scandir_full):
            continue
        last_digits = re.search(r'\d+$', scandir)
        if last_digits is None:
            continue
        scan = int(last_digits.group())
        # move past ranges that end before this scan, then test this scan against the current range
        # (the original code advanced one range without re-testing the scan, which could drop it)
        while sr_idx < len(scans) and scan > scans[sr_idx][-1]:
            sr_idx += 1
        if sr_idx >= len(scans):
            break
        if scan < scans[sr_idx][0]:
            continue
        # scan within range; before adding scan check if there is enough data files.
        # count the frames the same way they are read (only .h5 frames, no .tif copies or hidden files)
        n_frames = len(frame_files(scandir_full))
        if n_frames >= min_frames and scan not in exclude_scans:
            scans_dirs_ranges[sr_idx].append((scan, scandir_full))

    # remove empty sub-lists
    return [e for e in scans_dirs_ranges if len(e) > 0]


class aps34eDetector(Detector):
    """
    Abstract class representing a 34-ID-E detector.
    """

    def __init__(self, params):
        super(aps34eDetector, self).__init__(params)

    def dirs4scans(self, scans):
        """
        Finds directories with data that correspond to given scans or scan ranges. See scan_dirs().
        """
        return scan_dirs(self.data_dir, scans, self.min_frames, self.exclude_scans)

    def frame_files(self, scan_dir):
        return frame_files(scan_dir)

    def get_scan_array(self, scan_info):
        """
        Reads/loads raw data file and applies correction.

        Reads raw data from a directory. The directory name is scan_info. The raw data is in form of 2D
        frames, one frame per .h5 file. The frames are read, corrected and stacked into 3D data.

        :param scan_info: directory where the detector to retrieve data for a scan
        :return: corrected data array of shape (x, y, frames), and offset of the returned array
            within the saved detector area
        """
        files = frame_files(scan_info)
        if len(files) == 0:
            raise ValueError(f'no .h5 frame files found in {scan_info}')

        # the saved detector area can change from scan to scan, so take it from the first frame of this scan.
        # If the file does not record it, the configured (or default) det_roi is kept.
        self.set_scan_det_roi(files[0])
        ordered_slices = [self.correct_frame(f) for f in files]

        data = np.stack(ordered_slices, axis=-1)
        offset = [0, 0]

        if self.roi is not None:
            data, offset = self.get_roi_slice(data)

        if self.max_crop is not None:
            data, offset = self.get_max_crop_slice(data, offset)

        return data, offset

    def set_scan_det_roi(self, filename):
        """
        Sets det_roi to the detector area saved in the given frame file, if the file records it.
        """
        scan_roi = self.read_det_roi(filename)
        if scan_roi is not None:
            self.det_roi = scan_roi

    @abstractmethod
    def read_det_roi(self, filename):
        """
        Returns the detector area saved in the frame file as (x0, n_x, y0, n_y), or None.
        """

    @abstractmethod
    def check_mandatory_params(self, params):
        """
        checks if all mandatory parameters are in params.

        :params: parameters needed to create detector
        :return: message indicating problem or empty message if all is ok
        """

    @abstractmethod
    def correct_frame(self, frame):
        """
        Applies the correction for detector.

        :param frame: 2D raw data file representing a frame
        :return: corrected frame
        """


class Detector_34ideEiger2(aps34eDetector):
    """
    Subclass of Detector. Encapsulates "34ideEiger2" detector: Dectris EIGER2 CdTe 1M at 34-ID-E.
    Frames are read from areaDetector NeXus .h5 files, one frame per file, and transposed to (x, y).
    """
    name = "34ideEiger2"
    dims = (1028, 1062)                  # full detector (x, y), h5 entry1/detector/Nx, Ny
    det_roi = (0, 1028, 0, 1062)         # saved area (x0, n_x, y0, n_y). Full detector by default;
                                         # replaced for each scan by the area recorded in its .h5 files
    pixel = (75.0e-6, 75.0e-6)           # EIGER2 pixel size in meters; with dims gives the 77.1 x 79.65 mm
                                         # detector size used by the LaueGo geometry (instrument.py)
    # The detector position and orientation come from the LaueGo calibration (det_R, det_P in config_instr).
    # beam_zero is not used by the 34-ID-E geometry; the parent class requires the attribute.
    beam_zero = [dims[0] // 2, dims[1] // 2]
    # locations inside the areaDetector NeXus .h5 file
    h5_data_path = 'entry1/data/data'
    h5_detector_path = 'entry1/detector'

    def __init__(self, params):
        super(Detector_34ideEiger2, self).__init__(params)
        self.data_dir = params.get('data_dir', None)
        # a configured det_roi (x0, n_x, y0, n_y) is only a fallback for files that do not record the saved area
        if 'det_roi' in params:
            self.det_roi = tuple(params.get('det_roi'))
        # Optional: a beam-off (dark) frame of the full detector; pixels counting more than 1 in it are zeroed.
        # ut.read_tif transposes, so the darkfield is (x, y) like the frames.
        # It is kept in its own attribute because the parent's get_roi_slice crops self.darkfield in place,
        # which would break the next scan if that scan saved a different detector area.
        self.darkfield_full = None
        if params.get('darkfield_filename'):
            self.darkfield_full = ut.read_tif(params.get('darkfield_filename'))
            if self.darkfield_full.shape != tuple(self.dims):
                msg = (f'darkfield {params["darkfield_filename"]} has shape {self.darkfield_full.shape} (x, y); '
                       f'it must be a full-detector frame {tuple(self.dims)}. A copy of a frame from a scan that '
                       f'saved only part of the detector cannot be used.')
                raise ValueError(msg)

    def _roi_from_h5(self, h5file):
        """
        Returns the saved detector area recorded in an open .h5 file as (x0, n_x, y0, n_y),
        or None if the file does not record it.
        """
        try:
            d = h5file[self.h5_detector_path]
            return (int(d['startx'][0]), int(d['sizex'][0]), int(d['starty'][0]), int(d['sizey'][0]))
        except KeyError:
            return None

    def read_det_roi(self, filename):
        with h5py.File(filename, 'r') as f:
            return self._roi_from_h5(f)

    def correct_frame(self, filename):
        """
        Reads raw frame from a .h5 file, and applies correction for 34ideEiger2 detector, i.e. zeroes the
        gap and bad pixels, and optionally the hot pixels found in the darkfield.
        Parameters
        ----------
        filename : str
            frame data file name
        Returns
        -------
        frame : ndarray
            frame after correction, indexed (x, y)
        """
        with h5py.File(filename, 'r') as f:
            frame = f[self.h5_data_path][()].T      # stored (y, x); cohere uses (x, y)
            frame_roi = self._roi_from_h5(f)

        # every frame of a scan must cover the same detector area as the first frame
        if frame_roi is not None and tuple(frame_roi) != tuple(self.det_roi[:4]):
            msg = (f'{filename}: saved detector area {frame_roi} differs from {tuple(self.det_roi[:4])} '
                   f'in the first frame of this scan. Was the save ROI changed during the scan?')
            raise ValueError(msg)
        if frame.shape != (self.det_roi[1], self.det_roi[3]):
            msg = f'{filename}: frame shape {frame.shape} does not match det_roi {tuple(self.det_roi[:4])}'
            raise ValueError(msg)

        # the Eiger marks gap and bad pixels with the largest value, which reads as -1 in int32
        frame = np.where(frame < 0, 0, frame).astype(np.float64)

        if self.darkfield_full is not None:
            roislice1 = slice(self.det_roi[0], self.det_roi[0] + self.det_roi[1])
            roislice2 = slice(self.det_roi[2], self.det_roi[2] + self.det_roi[3])
            frame = np.where(self.darkfield_full[roislice1, roislice2] > 1, 0.0, frame)

        return frame

    def get_det_roi(self):
        """
        Returns the saved detector area in the format xrayutilities expects for init_area/area:
        [x_start, x_end, y_start, y_end] in absolute detector pixels (end exclusive).
        """
        x0, nx, y0, ny = self.det_roi[:4]
        return [x0, x0 + nx, y0, y0 + ny]

    def get_realpixelpos(self, rawpixel):
        """
        Maps a pixel relative to the saved area (as cohere reports it, roi/max_crop offset already added)
        to absolute detector coordinates (x, y).
        """
        return [rawpixel[0] + self.det_roi[0], rawpixel[1] + self.det_roi[2]]

    @staticmethod
    def check_mandatory_params(params):
        """
        For the 34ideEiger2 detector the data directory is mandatory. The darkfield file is optional,
        but must exist if configured.

        :return: message indicating problem or empty message if all is ok
        """
        if 'data_dir' not in params:
            msg = 'data_dir parameter not configured, mandatory for 34ideEiger2 detector.'
            raise ValueError(msg)
        data_dir = params['data_dir']
        if not os.path.isdir(data_dir):
            msg = f'data_dir directory {data_dir} does not exist.'
            raise ValueError(msg)
        if params.get('darkfield_filename') and not os.path.isfile(params['darkfield_filename']):
            msg = f'darkfield_filename file {params["darkfield_filename"]} does not exist.'
            raise ValueError(msg)


dets = {detector.name: detector for detector in aps34eDetector.__subclasses__()}


def create_detector(det_name, params):
    return dets[det_name](params)


def check_mandatory_params(det_name, params):
    return dets[det_name].check_mandatory_params(params)
