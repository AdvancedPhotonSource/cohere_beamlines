"""aps_34ide (APS 34-ID-E) InstrTab schema.

Format reference: aps_34idc/instr_schema.py. This schema is read by
  * cohere-ui Jupyter GUI (jupyter_gui/header/beamlines.py::load_instr_schema,
    jupyter_gui/tabs/instr.py) to render the Instrument form,
  * this package's Qt beam_tabs.py, which builds its widgets from INSTR_FIELDS,
  * cohere_core config_verifier.verify_types (beam_tabs.save_conf and
    cohere_ui/api/common.py) to type-check conf/config_instr.

Rules that follow from those consumers:
  * Every 'key' must be a key that Instrument_aps_34ide.parse_metadata()
    returns, or that instrument.py / detectors.py read from config_instr.
  * Only verifier-known types are used: 'str', 'int', 'float', 'bool', 'list',
    'dict', 'file', 'dir', 'choice'. ('text' would raise NotImplementedError in
    config_verifier.check_type.)
  * Numeric fields declare alt_types=['int'] because check_type('float') is a
    strict isinstance(float) test and users often type "200" instead of "200.0".
  * 'choices' are plain strings: validate_choice does `value in choices`, so
    (display, key) tuples would fail verification.

Sections:
  'general' - user-managed. The Jupyter GUI never overwrites these on a
              re-parse; beam_tabs saves them whenever they are set.
  'spec'    - values parse_metadata() reads from the scan's .h5 files.
              Shown in blue in the Qt GUI and only saved to config_instr when
              the user edits them (an override).

The detector geometry is NOT in the 34-ID-E .h5 files: it is the LaueGo detector
calibration, det_R (rotation vector, radians) and det_P (translation, mm), in
'general', entered by the user. Write their elements as floats (e.g. 194.0): a
list mixing floats and ints fails verification.
"""

INSTR_FIELDS = {
    'general': [
        {
            'key': 'data_dir', 'label': 'data directory', 'type': 'dir',
            'description': 'Directory that holds one folder per scan, named '
                           '<sample>_<scan number>, each with one areaDetector '
                           'NeXus file per frame (crys_001.h5, crys_002.h5, ...).',
        },
        {
            'key': 'darkfield_filename', 'label': 'darkfield / mask file',
            'type': 'file',
            'description': 'Optional. Extra bad-pixel mask. EIGER gap and bad '
                           'pixels (-1 in the frames) are masked without it.',
        },
        {
            'key': 'detector', 'label': 'detector', 'type': 'choice',
            'auto_choices': 'detector',
            'description': 'Detector class name from aps_34ide/detectors.py '
                           '(Dectris EIGER2 CdTe 1M).',
        },
        {
            'key': 'det_R', 'label': 'detector rotation R', 'unit': 'rad',
            'type': 'list', 'element_type': 'float', 'alt_element_types': ['int'],
            'placeholder': 'e.g. [0.0846661637, -0.979882, -2.97815313]',
            'description': 'LaueGo detector calibration: rotation vector (axis times '
                           'angle, radians). Not stored in the .h5 files.',
        },
        {
            'key': 'det_P', 'label': 'detector translation P', 'unit': 'mm',
            'type': 'list', 'element_type': 'float', 'alt_element_types': ['int'],
            'placeholder': 'e.g. [-21.057, -28.164, 194.656]',
            'description': 'LaueGo detector calibration: translation of the detector '
                           '(mm), applied before the rotation; P[2] is the perpendicular '
                           'sample-detector distance. Not stored in the .h5 files.',
        },
        {
            'key': 'det_roi', 'label': 'detector area (det_roi)',
            'type': 'list', 'element_type': 'int',
            'placeholder': 'optional, e.g. [0, 1028, 0, 1062]',
            'description': 'Optional fallback [x0, width, y0, height], used only for '
                           'files that do not record the saved area. Normally read '
                           'per scan from entry1/detector/{startx,sizex,starty,sizey}.',
        },
        {
            'key': 'lattice', 'label': 'crystal lattice', 'type': 'choice',
            'choices': ['fcc', 'bcc', 'sc', 'diamond'],
            'description': 'Cubic lattice of the crystal, used by the postprocess module to '
                           'name the reflection {hkl} in visualization_results.xlsx.',
        },
        {
            'key': 'lattice_a', 'label': 'lattice constant', 'unit': 'Angstrom',
            'type': 'float', 'alt_types': ['int'],
            'placeholder': 'e.g. 4.0782 (gold)',
            'description': 'Cubic lattice constant, used by the postprocess module for the '
                           'reflection {hkl} and its expected d-spacing.',
        },
        {
            'key': 'grain_amp_threshold', 'label': 'grain amplitude threshold',
            'type': 'float', 'alt_types': ['int'],
            'placeholder': 'e.g. 0.3',
            'description': 'The crystal is where the reconstructed amplitude exceeds this '
                           'fraction of its maximum; used for the grain size in '
                           'visualization_results.xlsx.',
        },
    ],
    'spec': [
        {
            'key': 'energy', 'label': 'energy', 'unit': 'keV',
            'type': 'float', 'alt_types': ['int'],
            'description': 'Incident energy of the first frame, from '
                           'entry1/sample/incident_energy. Values below 1000 '
                           'are treated as keV, otherwise eV.',
        },
        {
            'key': 'scanmot', 'label': 'scan motor', 'type': 'choice',
            'choices': ['monoE'],
            'description': "Motor stepped during the scan. Only energy scans "
                           "('monoE') are supported: the .h5 files hold no "
                           "per-frame positions of other motors.",
        },
        {
            'key': 'scan_step', 'label': 'scan step', 'unit': 'keV',
            'type': 'float', 'alt_types': ['int'],
            'description': 'Energy step between frames (10 eV = 0.01). For energy '
                           'scans the geometry uses the spacing of the per-frame '
                           'energies read from the files.',
        },
        {
            'key': 'th', 'label': 'theta', 'unit': 'deg',
            'type': 'float', 'alt_types': ['int'],
            'description': 'Sample rotation, from entry1/sample/Khozu/tilt '
                           '(about 28 deg). For information only: energy scans do '
                           'not rotate the sample, so it is not used in the geometry.',
        },
    ],
}

# Keys in 'general' whose change makes the GUI re-run parse_metadata.
SPEC_DRIVERS = ('data_dir',)


def get_config_schema():
    return INSTR_FIELDS
