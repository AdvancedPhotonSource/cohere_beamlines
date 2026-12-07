from abc import ABC, abstractmethod
import pandas as pd
import numpy as np
import math as m
import xrayutilities.experiment as xuexp
import xrayutilities.utilities_noconf as xutilnoconf

class Instrument(ABC):
    """
      This class encapsulates istruments: diffractometer and detector used for that experiment.
      It provides interface to get the classes encapsulating the diffractometer and detector.
    """

    def __init__(self, det_obj, diff_obj, conf_params):
        """
        Constructor

        :param det_obj: detector object, can be None
        :param diff_obj: diffractometer object, can be None
        """
        self.det_obj = det_obj
        self.diff_obj = diff_obj
        self.conf_params = conf_params


    @abstractmethod
    def datainfo4scans(self):
        pass


    def convert_units(self, params):
        """
        Converts to metric units. May be overridden.
        :return:
        """
        return params


    def get_scan_array(self, scan_dir):
        return self.det_obj.get_scan_array(scan_dir)


    @abstractmethod
    def parse_metadata(self, scan):
        pass


    def check_params(self, params, slices):
        if 'detector' not in params:
            msg = 'detector name not parsed from metadata and not configured'
            print(msg)
            raise KeyError(msg)
        if self.diff_obj.detectordist_mne not in params:
            msg = f'{self.diff_obj.detectordist_mne} not parsed from metadata and not configured'
            print(msg)
            raise KeyError(msg)
        if 'scanmot' not in params:
            msg = f'scanmot not parsed from metadata and not configured'
            print(msg)
            raise KeyError(msg)
        if 'energy' not in params:
            msg = 'energy not parsed from metadata and not configured'
            print(msg)
            raise KeyError(msg)
        # if slices is None:
        #     if 'scanmot_posns' not in params:
        #         print('scanmot_posns not parsed from metadata, for geometry will use scanmot if configured')
        for ax in self.diff_obj.sampleaxes_mne:
            if ax != params['scanmot']:
                if ax not in params:
                    msg = f'{ax} not parsed from metadata and not configured'
                    print(msg)
                    raise KeyError(msg)
        for ax in self.diff_obj.detectoraxes_mne:
            if ax not in params:
                msg = f'{ax} not parsed from metadata and not configured'
                print(msg)
                raise KeyError(msg)


    def convert_energy(self, params, energy_scan):
        energy = params['energy']
        if energy <= 0:
            raise ValueError('energy must be positive')
        enfix = 1
        if m.floor(m.log10(energy)) < 3:
            enfix = 1000
        params['energy'] = energy * enfix  # x-ray energy in eV
        if energy_scan:
            if 'scan_step' in params:
                params['scan_step'] = params['scan_step'] * enfix
            if 'scanmot_posns' in params:
                params['scanmot_posns'] = params['scanmot_posns'] * enfix
        return params


    def get_q2(self, scan, slices, roi, geo=False):
        """
        Returns q2 associated with the area on detector pointed by roi for requested slices.

        :param scan: int, scan number
        :param conf_params: conf_params dict
        :param slices: a slice number that of q2
                        or 'all' for all slices
        :param roi: list defining roi (start, end, start, end)
        :param det: detector object
        :return: array, q2
        """
        det = self.det_obj
        diff = self.diff_obj

        params = self.parse_metadata(scan)
        # override with config params if any
        params.update(self.conf_params['config_instr'])
        # exception is raised if missing parameter
        self.check_params(params, slices)
        # converting units for each beamline in beamline function
        params = self.convert_units(params)
        scanmot = params['scanmot'].strip()

        # check if this is energy scan
        energy_scan = False
        try:
            if scanmot == params[self.diff_obj.energymot_mne]:
                energy_scan = True
        except:
            # It will raise exception if beamline does not have defined energymot_mne
            pass

        # converting energy is the same for all beamlines
        params = self.convert_energy(params, energy_scan)
        energy = params['energy']
        if energy_scan:
            scanen = np.array((energy, energy + params['scan_step']))
        else:
            scanen = np.array((energy,))

        if slices is None:
            if 'scanmot' in params and 'scan_step' in params:
                scanmot_arr = np.array([params[scanmot], params[scanmot] + params['scan_step']])
            else:
                raise ValueError('missing scanmot or scan_step parameter')
        else:
            # define scan_mot array for the slices
            scanmot_posns = params['scanmot_posns']
            if slices == 'all': # calculating RSM
                scanmot_arr = np.array(scanmot_posns)
            elif not geo:  # calculating PixelQ
                scanmot_arr = np.array(scanmot_posns[slices])
            else:  # calculate geometry using metadata
                if 'scan_step' in params:
                    scanmot_arr = np.array([scanmot_posns[slices], scanmot_posns[slices] + params['scan_step']])
                else:
                    scanmot_arr = np.array([scanmot_posns[slices], scanmot_posns[slices+1]])

        args = []
        for sa in diff.sampleaxes_mne:
            if sa == params['scanmot']:
                args.append(scanmot_arr)
            else:
                args.append(params[sa])
        for da in diff.detectoraxes_mne:
            args.append(params[da])

        qc = xuexp.QConversion(diff.sampleaxes, diff.detectoraxes, diff.incidentaxis, en=scanen)
        # This is line from code in xrautilities.
        # self._area_roi = kwargs.get("roi", [0, self._area_Nch1, 0, self._area_Nch2])
        # The parameters 0, 0, will be overridden by roi.
        qc.init_area(det.pixelorientation[0], det.pixelorientation[1],
                     det.get_beamzero()[0], det.get_beamzero()[1],
                     0, 0,  # the values are ignored if roi is given
                     distance=params[diff.detectordist_mne],
                     pwidth1=det.pixel[0], pwidth2=det.pixel[1],
                     roi=roi)

        # q2 will always be (3,N,detroi1,detroi3) (vec, scanarr, Npx, Npy)
        q2 = np.squeeze(np.array(qc.area(*args, deg=True)))
        return q2, qc, params


    def get_pixelQ(self, pixel, scan):
        """
        Gets the Q value for a given pixel and slice in scan.

        :param pixel: tuple, (px, py) pixel coordinates
        :param scan: int, scan number
        :return: tuple, (qx, qy, qz) in inverse nm
        """
        # realpixelpos needs to correct for the relative pixel position in the roi.
        realpix = self.det_obj.get_realpixelpos(pixel)
        # xrayuntilties needs (start, end, start, end) so convert to that.
        roi = [realpix[0], realpix[0] + 1, realpix[1], realpix[1] + 1]
        slices = pixel[2]  # q2 vector for slice with max intensity
        q2, qc, params = self.get_q2(scan, slices, roi)

        # get the scan motor position corresponding to pixelQ
        params[params['scanmot']] = params['scanmot_posns'][pixel[2]]
        # transform to lab coords from sample reference frame
        q3 = qc.transformSample2Lab(q2, *[params[x] for x in self.diff_obj.sampleaxes_mne]) * 10.0  # convert to inverse nm.
        return q3


    def get_RSM(self, scan):
        det_roi = self.det_obj.get_det_roi()
        slices = 'all'  # q2 vector for all slices

        q2, qc, params = self.get_q2(scan, slices, det_roi)

        # TODO it expects single value for all sampleaxes motors, but scan motor will have many positions
        # for now set the scanmotor position to one in the middle
        middle_slice = params['scanmot_posns'].shape[0] // 2
        params[params['scanmot']] = params['scanmot_posns'][middle_slice]
        # transform to lab coords from sample reference frame
        q3 = qc.transformSample2Lab(q2.transpose(1, 2, 3, 0),
                                    *[params[x] for x in self.diff_obj.sampleaxes_mne]) * 10.0  # convert to inverse nm.

        return q3.transpose(1, 2, 0,
                            3)  # in order to match tiff in paraview.  Since paraview does not transpose on read the way we do.


    def get_geometry(self, max_ind, scan, conf_params, **kwargs):
        """
        Calculates geometry based on diffractometer and detector attributes and experiment parameters for given scan.

        Typically, the metadata such as detector axes, sample axes, camera distance, energy are parsed in a method
        specific to the beamline. The parsed values can be overridden by configuration.

        :param shape: tuple, shape of array
        :param scan: scan the geometry is calculated for
        :param conf_params: configuration parameters
        :return: tuple, geometry information
        """
        diff = self.diff_obj
        if 'config_data' in conf_params:
            binning = conf_params['config_data'].get('binning', [1,1,1])
        else:
            binning = [1,1,1]

        if max_ind is not None:
            roi = [max_ind[0] - 1, max_ind[0] + 1,
                   max_ind[1] - 1, max_ind[1] + 1]
            slices = max_ind[2]
        else:
            # The roi should be position of max intensity in raw data array. Choose arbitrary the beamzero.
            roi = [self.det_obj.get_beamzero()[0] - 1, self.det_obj.get_beamzero()[0] + 1,
                   self.det_obj.get_beamzero()[1] - 1, self.det_obj.get_beamzero()[1] + 1]
            slices = None

        q2, qc, params = self.get_q2(scan, slices, roi, True)

        Astar = (q2[:, 0, 1, 0] - q2[:, 0, 0, 0]) * binning[0]
        Bstar = (q2[:, 0, 0, 1] - q2[:, 0, 0, 0]) * binning[1]
        Cstar = (q2[:, 1, 0, 0] - q2[:, 0, 0, 0]) * binning[2]

        xtal = kwargs.get('xtal', False)
        if xtal:
            Trecip_cryst = np.zeros(9)
            Trecip_cryst = np.reshape(Trecip_cryst, (3,3), copy=False)
            Trecip_cryst[:, 0] = Astar * 10
            Trecip_cryst[:, 1] = Bstar * 10
            Trecip_cryst[:, 2] = Cstar * 10
            return Trecip_cryst, None

        if 'scanmot_posns' in params and slices is not None:
            # get the scan motor position corresponding to max intensity
            params[params['scanmot']] = params['scanmot_posns'][slices]
        # else:
            # the scanmot position is configured

        # transform to lab coords from sample reference frame
        Astar = qc.transformSample2Lab(Astar, *[params[x] for x in diff.sampleaxes_mne]) * 10.0  # convert to inverse nm.
        Bstar = qc.transformSample2Lab(Bstar, *[params[x] for x in diff.sampleaxes_mne]) * 10.0
        Cstar = qc.transformSample2Lab(Cstar, *[params[x] for x in diff.sampleaxes_mne]) * 10.0

        denom = np.dot(Astar, np.cross(Bstar, Cstar))
        A = 2 * m.pi * np.cross(Bstar, Cstar) / denom
        B = 2 * m.pi * np.cross(Cstar, Astar) / denom
        C = 2 * m.pi * np.cross(Astar, Bstar) / denom

        Trecip = np.zeros(9)
        Trecip.shape = (3, 3)
        Trecip[:, 0] = Astar
        Trecip[:, 1] = Bstar
        Trecip[:, 2] = Cstar

        Tdir = np.zeros(9)
        Tdir.shape = (3, 3)
        Tdir = np.array((A, B, C)).transpose()

        wl = xutilnoconf.en2lam(params['energy'])
        kf = qc.getDetectorPos(*[params[x] for x in diff.detectoraxes_mne],
                               deg=True)  # return in meters.  Not K as docs say.
        kf_hat = kf / np.linalg.norm(kf)
        ki = diff.incidentaxis
        ki_hat = ki / np.linalg.norm(ki)
        ki = 2 * np.pi / wl * ki_hat
        kf = 2 * np.pi / wl * kf_hat
        myq = kf - ki

        return (Trecip, Tdir, myq, ki, kf)
