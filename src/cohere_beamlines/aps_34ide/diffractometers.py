# #########################################################################
# Copyright (c) , UChicago Argonne, LLC. All rights reserved.             #
#                                                                         #
# See LICENSE file.                                                       #
# #########################################################################

from typing import NamedTuple


class Diffractometer(NamedTuple):
    """
    Encapsulates "34ide" diffractometer.

    The detector geometry is not described by rotation axes here: it is the LaueGo detector calibration,
    det_R (rotation vector, radians) and det_P (translation, mm), configured in config_instr.
    Lab frame: LaueGo beam line coordinates, Z along the beam (downstream), Y up.

    34-ID-E scans are energy scans: the sample and the detector do not move, so sample rotation axes do not
    enter the geometry. *_name entries are paths inside the frame .h5 files; the Khozu tilt is read for
    information only.
    """
    incidentaxis = (0, 0, 1)                         # beam direction in the lab frame
    sampleaxes_name = ('entry1/sample/Khozu/tilt',)  # logbook: "HP-ROT"
    sampleaxes_mne = ('th',)
    energymot_name = 'entry1/sample/incident_energy'  # where the frame energy (keV) is stored in the .h5 files
    energymot_mne = 'monoE'                           # scan motor key (scanmot) of energy scans
