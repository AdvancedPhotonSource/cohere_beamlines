"""
Creates cohere experiments for APS 34-ID-E (aps_34ide) data from a settings folder.

Workflow (entry point that can be added to pyproject [project.scripts]:
    aps_34ide_setup = "cohere_beamlines.aps_34ide.experiment_setup:main"):

1. Once per beamtime, create a settings folder of config files:

       python -m cohere_beamlines.aps_34ide.experiment_setup --init_settings SETTINGS_DIR --data_dir DATA_DIR
              [--detector NAME] [--darkfield FILE] [--det_R RX RY RZ] [--det_P PX PY PZ]

   It holds config_instr, config_rec, config_disp, config_prep and config_data, with working values: the
   reconstruction choices in config_rec are processing "auto", device [0], 1 reconstruction and cohere's default
   algorithm sequence.

2. Optionally edit the files in SETTINGS_DIR.

3. For each scan, create an experiment:

       python -m cohere_beamlines.aps_34ide.experiment_setup WORKING_DIR --settings SETTINGS_DIR --scan SCAN
              [--experiment_id ID] [--separate_scans] [--overwrite]

   The settings are checked first; the experiment gets a new conf/config and copies of the settings files.

Differences from aps_34idc/experiment_setup.py:
  * the metadata driver is data_dir (scan folders <sample>_<scan> with one .h5 per frame), not a SPEC file;
  * there is no darkfield/whitefield lookup by date;
  * the configuration lives in a settings folder that is reused for every experiment;
  * the detector geometry (LaueGo calibration det_R, det_P), which is not in the .h5 files, is in config_instr.
"""

import os
import re
import glob
import math
import argparse
from shutil import copy
from pathlib import Path

BEAMLINE = 'aps_34ide'
# must equal the .name of the EIGER2 CdTe 1M class in aps_34ide/detectors.py
DEFAULT_DETECTOR = '34ideEiger2'
SCAN_DIR_RE = re.compile(r'^(?P<sample>.*)_(?P<scan>\d+)$')

SETTINGS_FILES = ('config_instr', 'config_rec', 'config_disp', 'config_prep', 'config_data')
REQUIRED_SETTINGS_FILES = ('config_instr', 'config_rec', 'config_disp')
PROCESSING_CHOICES = ('cp', 'torch', 'np', 'auto')
ALGORITHMS = ('ER', 'HIO', 'RAAR', 'SF')
# values written into config_rec by --init_settings; users change them in the settings folder if they want
REC_DEFAULTS = {
    'processing': '"auto"',                                  # cupy (GPU) if available, then torch, then numpy (CPU)
    'device': '[0]',                                         # first GPU (in a Slurm GPU job: the allocated one)
    'reconstructions': '1',
    'algorithm_sequence': '"3*(20*ER+180*HIO)+20*ER"',       # cohere's default, 620 iterations
}


# crop around the Bragg peak written into config_prep by --init_settings: the Eiger frame is 1028 x 1062 pixels
# (or a quarter of it), far larger than the diffraction of one crystal
DEFAULT_MAX_CROP = '[128, 128]'
# intensity threshold estimated per scan: background median + BACKGROUND_SIGMAS * sqrt(median), at least
# MIN_THRESHOLD (cohere's own floor). cohere's auto threshold formula was tuned for 34-ID-C and gives about 2 counts
# for 34-ID-E data, far below the ~11 counts per voxel background of 5 s exposures.
BACKGROUND_SIGMAS = 5
MIN_THRESHOLD = 2.0


def find_scans(data_dir, sample=None):
    """Returns sorted list of (sample, scan) for folders in data_dir named <sample>_<scan>."""
    found = []
    for name in sorted(os.listdir(data_dir)):
        m = SCAN_DIR_RE.match(name)
        if m is None or not os.path.isdir(os.path.join(data_dir, name)):
            continue
        if sample is not None and m.group('sample') != sample:
            continue
        found.append((m.group('sample'), int(m.group('scan'))))
    return sorted(found, key=lambda e: e[1])


def template_dir():
    """cohere-defaults directory of a cohere-ui source checkout, or None."""
    try:
        import cohere_ui
    except ImportError:
        return None
    d = os.path.join(Path(cohere_ui.__file__).parents[2], 'cohere-defaults')
    return d if os.path.isdir(d) else None


def beamline_template_dir():
    """This package's configuration templates."""
    import cohere_beamlines
    return os.path.join(Path(cohere_beamlines.__file__).parents[0], BEAMLINE, 'configuration')


def converter_version():
    """cohere-ui's current config-format version (5 at the time of writing), or 5 if cohere-ui is not installed."""
    try:
        import cohere_ui.api.convertconfig as conv
        return conv.get_version()
    except Exception:
        return 5


def set_param(filedata, key, value):
    """
    Replaces the first 'key = ...' line in a config file text, also when it is commented out ('//key = ...'),
    so the value stays at its documented position; appends the line if the key is not present.
    """
    line = f'{key} = {value}'
    pattern = re.compile(rf'^[ \t]*(//[ \t]*)?{re.escape(key)}[ \t]*=.*$', re.MULTILINE)
    if pattern.search(filedata):
        return pattern.sub(lambda m: line, filedata, count=1)
    return filedata.rstrip('\n') + '\n' + line + '\n'


def scan_folder(data_dir, scan):
    """Folder of the given scan number (the trailing number of the folder name), or None."""
    for name in sorted(os.listdir(data_dir)):
        m = SCAN_DIR_RE.match(name)
        if m is not None and int(m.group('scan')) == int(scan) and os.path.isdir(os.path.join(data_dir, name)):
            return os.path.join(data_dir, name)
    return None


def estimate_background(scan_dir, every=8):
    """
    Median counts per pixel in every 'every'-th frame of a scan, gap and bad pixels (-1) excluded.
    The Bragg peak covers a tiny part of the frames, so the median is the background level.
    """
    import numpy as np
    import h5py
    files = sorted(f for f in glob.glob(os.path.join(scan_dir, '*.h5')) if not os.path.basename(f).startswith('.'))
    values = []
    for fn in files[::every]:
        with h5py.File(fn, 'r') as f:
            frame = f['entry1/data/data'][()]
        values.append(frame[frame >= 0].ravel())
    if len(values) == 0:
        return None
    return float(np.median(np.concatenate(values)))


def suggested_threshold(background):
    return round(max(MIN_THRESHOLD, background + BACKGROUND_SIGMAS * math.sqrt(max(background, 0.0))), 1)


def read_config(path):
    """Reads a cohere config file with cohere's own reader."""
    import cohere_core.utilities as ut
    return ut.read_config(path)


# ----------------------------------------------------------------------------------------------- settings folder

def init_settings(settings_dir, data_dir, detector=DEFAULT_DETECTOR, darkfield=None, overrides=None):
    """
    Creates a settings folder with config_instr, config_rec, config_disp, config_prep and config_data, with working
    values (the reconstruction choices in config_rec from REC_DEFAULTS). An existing, non-empty folder is not touched.
    """
    settings_dir = os.path.abspath(os.path.expanduser(settings_dir))
    data_dir = os.path.abspath(os.path.expanduser(data_dir)).replace(os.sep, '/')
    if os.path.isdir(settings_dir) and len(os.listdir(settings_dir)) > 0:
        raise ValueError(f'{settings_dir} already exists and is not empty; edit its files, or choose a new folder')
    if not os.path.isdir(data_dir):
        raise ValueError(f'data_dir {data_dir} does not exist')
    if darkfield is not None and not os.path.isfile(darkfield):
        raise ValueError(f'darkfield file {darkfield} does not exist')
    os.makedirs(settings_dir, exist_ok=True)
    templ = beamline_template_dir()

    # config_instr: data folder, detector, calibration
    with open(os.path.join(templ, 'config_instr'), 'r') as f:
        instr = f.read()
    instr = instr.replace('__DATA_DIR__', data_dir)
    instr = instr.replace('__DETECTOR__', detector)
    if darkfield:
        instr = instr.replace('__DARKFIELD__', os.path.abspath(darkfield).replace(os.sep, '/'))
    else:
        instr = instr.replace('darkfield_filename = "__DARKFIELD__"', '//darkfield_filename = ""')
    for key, value in (overrides or {}).items():
        if value is not None:
            instr = set_param(instr, key, value)
    with open(os.path.join(settings_dir, 'config_instr'), 'w') as f:
        f.write(instr)

    # config_rec: working values for the main reconstruction choices
    with open(os.path.join(templ, 'config_rec'), 'r') as f:
        rec = f.read()
    for key, value in REC_DEFAULTS.items():
        rec = set_param(rec, key, value)
    with open(os.path.join(settings_dir, 'config_rec'), 'w') as f:
        f.write(rec)

    # config_disp: results_dir is set for each experiment when it is created
    with open(os.path.join(templ, 'config_disp'), 'r') as f:
        disp = f.read()
    disp = re.sub(r'^results_dir[ \t]*=.*$', lambda m: '//results_dir = "set automatically for each experiment"',
                  disp, count=1, flags=re.MULTILINE)
    with open(os.path.join(settings_dir, 'config_disp'), 'w') as f:
        f.write(disp)

    # config_prep and config_data: cohere-ui's defaults, with a crop around the Bragg peak
    created = ['config_instr', 'config_rec', 'config_disp']
    cohere_templ = template_dir()
    if cohere_templ is not None:
        for name in ('config_prep', 'config_data'):
            copy(os.path.join(cohere_templ, name), os.path.join(settings_dir, name))
            created.append(name)
        with open(os.path.join(settings_dir, 'config_prep'), 'r') as f:
            prep = f.read()
        prep = set_param(prep, 'max_crop', DEFAULT_MAX_CROP)
        with open(os.path.join(settings_dir, 'config_prep'), 'w') as f:
            f.write(prep)
    else:
        print('cohere-ui cohere-defaults templates not found; config_prep and config_data not created '
              '(copy them from cohere-ui/cohere-defaults into the settings folder)')
    return settings_dir, created


def check_settings(settings_dir):
    """
    Checks a settings folder. Returns a list of problems; empty if experiments can be created from it.
    """
    problems = []
    for name in REQUIRED_SETTINGS_FILES:
        if not os.path.isfile(os.path.join(settings_dir, name)):
            problems.append(f'{name} is missing in {settings_dir}')
    if len(problems) > 0:
        return problems

    try:
        rec = read_config(os.path.join(settings_dir, 'config_rec'))
    except Exception as e:
        return [f'config_rec cannot be read: {e}']
    processing = rec.get('processing', None)
    if processing not in PROCESSING_CHOICES:
        problems.append(f'config_rec: processing must be one of {PROCESSING_CHOICES}, got {processing!r}')
    device = rec.get('device', None)
    if processing == 'np':
        pass                                                 # numpy runs on the CPU; device is not used
    else:
        if device is None:
            problems.append('config_rec: device must be set, e.g. [0] or "all" (delete the line only for processing "np")')
        elif device != 'all' and not (isinstance(device, (list, dict)) and len(device) > 0):
            problems.append(f'config_rec: device must be a list of GPU ids or "all", got {device!r}')
    reconstructions = rec.get('reconstructions', None)
    if not isinstance(reconstructions, int) or isinstance(reconstructions, bool) or reconstructions < 1:
        problems.append(f'config_rec: reconstructions must be a positive integer, got {reconstructions!r}')
    algorithm = rec.get('algorithm_sequence', None)
    if not isinstance(algorithm, str) or not any(a in algorithm for a in ALGORITHMS):
        problems.append(f'config_rec: algorithm_sequence must be a cohere sequence such as '
                        f'"3*(20*ER+180*HIO)+20*ER", got {algorithm!r}')

    try:
        instr = read_config(os.path.join(settings_dir, 'config_instr'))
    except Exception as e:
        return problems + [f'config_instr cannot be read: {e}']
    data_dir = instr.get('data_dir', None)
    if not isinstance(data_dir, str) or not os.path.isdir(data_dir):
        problems.append(f'config_instr: data_dir {data_dir!r} does not exist')
    for key in ('det_R', 'det_P'):
        value = instr.get(key, None)
        if not (isinstance(value, list) and len(value) == 3 and
                all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in value)):
            problems.append(f'config_instr: {key} must be a list of 3 numbers (LaueGo calibration), got {value!r}')
    darkfield = instr.get('darkfield_filename', None)
    if darkfield and not os.path.isfile(darkfield):
        problems.append(f'config_instr: darkfield_filename {darkfield} does not exist')
    # optional crystal settings used by the postprocess module
    lattice = instr.get('lattice', None)
    if lattice is not None and lattice not in ('fcc', 'bcc', 'sc', 'diamond'):
        problems.append(f'config_instr: lattice must be "fcc", "bcc", "sc" or "diamond", got {lattice!r}')
    for key, low, high in (('lattice_a', 0.0, None), ('grain_amp_threshold', 0.0, 1.0)):
        value = instr.get(key, None)
        if value is None:
            continue
        if not (isinstance(value, (int, float)) and not isinstance(value, bool) and value > low and
                (high is None or value < high)):
            limits = f'between {low:g} and {high:g}' if high is not None else f'greater than {low:g}'
            problems.append(f'config_instr: {key} must be a number {limits}, got {value!r}')

    try:
        disp = read_config(os.path.join(settings_dir, 'config_disp'))
    except Exception as e:
        return problems + [f'config_disp cannot be read: {e}']
    if disp.get('compute_strain', False) and disp.get('Bragg_displacement', None) is None:
        problems.append('config_disp: compute_strain needs Bragg_displacement (e.g. "Q")')
    return problems


# ----------------------------------------------------------------------------------------------- experiments

def create_experiment(working_dir, settings_dir, scan=None, experiment_id=None, separate_scans=False,
                      overwrite=False):
    """
    Creates <working_dir>/<experiment_id>_<scan>/conf with a new config and copies of the settings files.
    Returns the experiment directory.
    """
    working_dir = os.path.abspath(os.path.expanduser(working_dir)).replace(os.sep, '/')
    settings_dir = os.path.abspath(os.path.expanduser(settings_dir))
    if not os.path.isdir(settings_dir):
        raise ValueError(f'settings folder {settings_dir} does not exist; create it with --init_settings')
    problems = check_settings(settings_dir)
    if len(problems) > 0:
        raise ValueError(f'fix the settings in {settings_dir} first:\n  ' + '\n  '.join(problems))
    data_dir = read_config(os.path.join(settings_dir, 'config_instr'))['data_dir']

    scans = find_scans(data_dir)
    if scan is None:
        if len(scans) == 0:
            raise ValueError(f'no <sample>_<scan> folders found in {data_dir}')
        sample, scan_no = scans[0]
        scan = str(scan_no)
        print(f'scan not given, using first scan found: {scan}')
    else:
        # cohere-ui names experiment directories without spaces in the scan
        scan = str(scan).replace(' ', '')
        first = int(scan.split(',')[0].split('-')[0])
        sample = next((s for s, n in scans if n == first), None)
        if sample is None:
            print(f'Warning: no folder for scan {first} in {data_dir}')
    if sample and len([s for s, _ in scans if s != sample]) > 0:
        print(f'Warning: {data_dir} also holds folders of other samples; scan ranges are matched by '
              f'scan number only and folders are visited in name order')
    if experiment_id is None:
        experiment_id = sample if sample else 'exp'

    experiment_dir = os.path.join(working_dir, f'{experiment_id}_{scan}').replace(os.sep, '/')
    confdir = os.path.join(experiment_dir, 'conf')
    if os.path.isdir(confdir) and len(os.listdir(confdir)) > 0 and not overwrite:
        raise ValueError(f'{experiment_dir} already exists; use --overwrite to replace its configuration')
    os.makedirs(confdir, exist_ok=True)

    # main config
    cohere_templ = template_dir()
    if cohere_templ is not None:
        with open(os.path.join(cohere_templ, 'config'), 'r') as f:
            config = f.read()
        config = config.replace('ANLDIR', working_dir)
    else:
        config = ''
    config = set_param(config, 'working_dir', f'"{working_dir}"')
    config = set_param(config, 'experiment_id', f'"{experiment_id}"')
    config = set_param(config, 'scan', f'"{scan}"')
    config = set_param(config, 'beamline', f'"{BEAMLINE}"')
    if separate_scans:
        config = set_param(config, 'separate_scans', 'True')
    # cohere-ui's config-format stamp: without it (or with an older number) cohere-ui rewrites the configs as if
    # they were in an old format, e.g. moving config_prep 'roi' to config_instr. Use cohere-ui's own number.
    config = set_param(config, 'converter_ver', str(converter_version()))
    with open(os.path.join(confdir, 'config'), 'w') as f:
        f.write(config)

    # copies of the settings, so the experiment records exactly what it was created with
    for name in SETTINGS_FILES:
        src = os.path.join(settings_dir, name)
        if os.path.isfile(src):
            copy(src, os.path.join(confdir, name))
        elif name not in REQUIRED_SETTINGS_FILES:
            print(f'{name} not in the settings folder; the experiment will not have it')
    with open(os.path.join(confdir, 'config_disp'), 'r') as f:
        disp = f.read()
    disp = set_param(disp, 'results_dir', f'"{experiment_dir}/results_phasing"')
    with open(os.path.join(confdir, 'config_disp'), 'w') as f:
        f.write(disp)

    # intensity threshold from the scan's own background, unless the settings choose one explicitly
    data_file = os.path.join(confdir, 'config_data')
    first_dir = scan_folder(data_dir, scan.split(',')[0].split('-')[0])
    if os.path.isfile(data_file) and first_dir is not None:
        background = estimate_background(first_dir)
        data_conf = read_config(data_file)
        if background is not None and data_conf.get('auto_intensity_threshold', False):
            threshold = suggested_threshold(background)
            with open(data_file, 'r') as f:
                data_text = f.read()
            data_text = set_param(data_text, 'auto_intensity_threshold', 'False')
            data_text = set_param(data_text, 'intensity_threshold', str(threshold))
            with open(data_file, 'w') as f:
                f.write(data_text)
            print(f'config_data: background {background:g} counts per pixel in scan {os.path.basename(first_dir)}; '
                  f'intensity_threshold set to {threshold} (instead of cohere\'s auto threshold)')
        elif background is not None:
            print(f'config_data: intensity_threshold {data_conf.get("intensity_threshold")} from the settings '
                  f'(background {background:g} counts per pixel, suggested {suggested_threshold(background)})')

    rec = read_config(os.path.join(confdir, 'config_rec'))
    n = rec.get('reconstructions')
    device = '' if rec.get('processing') == 'np' else f", device {rec.get('device')}"
    print(f"config_rec: processing {rec.get('processing')}{device}, {n} reconstruction{'s' if n != 1 else ''}, "
          f"algorithm {rec.get('algorithm_sequence')}")
    return experiment_dir


def main():
    parser = argparse.ArgumentParser(
        description='create cohere experiments for APS 34-ID-E data from a settings folder',
        epilog='1) once: --init_settings SETTINGS_DIR --data_dir DATA_DIR;  2) optionally edit the files in SETTINGS_DIR;  '
               '3) per scan: WORKING_DIR --settings SETTINGS_DIR --scan SCAN')
    parser.add_argument("working_dir", nargs='?', help="directory where the experiment is created")

    init = parser.add_argument_group('create a settings folder (once per beamtime)')
    init.add_argument("--init_settings", metavar='SETTINGS_DIR', help="settings folder to create")
    init.add_argument("--data_dir", help="directory with <sample>_<scan> folders of .h5 frames")
    init.add_argument("--detector", default=DEFAULT_DETECTOR, help="detector name")
    init.add_argument("--darkfield", help="optional darkfield file")
    init.add_argument("--det_R", type=float, nargs=3, metavar=('RX', 'RY', 'RZ'),
                      help="LaueGo detector rotation vector (radians); default: value in the template")
    init.add_argument("--det_P", type=float, nargs=3, metavar=('PX', 'PY', 'PZ'),
                      help="LaueGo detector translation (mm); default: value in the template")

    exp = parser.add_argument_group('create an experiment from a settings folder')
    exp.add_argument("--settings", metavar='SETTINGS_DIR', help="settings folder to use")
    exp.add_argument("--scan", help="scan, scan range or list, e.g. 279781 or 279781-279785; "
                                    "default: the first scan folder found")
    exp.add_argument("--experiment_id", help="experiment id; default: sample prefix of the scan folder")
    exp.add_argument("--separate_scans", action='store_true', help="process every scan of --scan on its own")
    exp.add_argument("--overwrite", action='store_true', help="replace the configuration of an existing experiment")
    args = parser.parse_args()

    if args.init_settings is not None:
        if args.settings is not None or args.working_dir is not None:
            parser.error('--init_settings creates a settings folder; do not combine it with WORKING_DIR or --settings')
        if args.data_dir is None:
            parser.error('--init_settings needs --data_dir')
        overrides = {k: (None if getattr(args, k) is None else str([float(v) for v in getattr(args, k)]))
                     for k in ('det_R', 'det_P')}
        try:
            settings_dir, created = init_settings(args.init_settings, args.data_dir, detector=args.detector,
                                                  darkfield=args.darkfield, overrides=overrides)
        except ValueError as e:
            parser.error(str(e))
        print(f'settings folder created: {settings_dir} ({", ".join(created)})')
        print('config_rec: processing "auto", device [0], 1 reconstruction, algorithm 3*(20*ER+180*HIO)+20*ER '
              '(edit the settings files to change them)')
        print('next: create an experiment with:\n  python -m cohere_beamlines.aps_34ide.experiment_setup WORKING_DIR '
              f'--settings {settings_dir} --scan SCAN')
        return

    if args.settings is None or args.working_dir is None:
        parser.error('give WORKING_DIR and --settings SETTINGS_DIR to create an experiment, '
                     'or --init_settings SETTINGS_DIR --data_dir DATA_DIR to create a settings folder')
    try:
        exp_dir = create_experiment(args.working_dir, args.settings, scan=args.scan,
                                    experiment_id=args.experiment_id, separate_scans=args.separate_scans,
                                    overwrite=args.overwrite)
    except ValueError as e:
        parser.error(str(e))
    print(f'experiment created in {exp_dir}')


if __name__ == "__main__":
    main()
