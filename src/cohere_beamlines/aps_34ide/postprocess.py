# #########################################################################
# Copyright (c) , UChicago Argonne, LLC. All rights reserved.             #
#                                                                         #
# See LICENSE file.                                                       #
# #########################################################################
"""
cohere-ui's beamline_postprocess, plus crystal information in visualization_results.xlsx.

    python -m cohere_beamlines.aps_34ide.postprocess EXPERIMENT_DIR [--rec_id ID] [--no_verify] [--table_only]

First runs cohere-ui's beamline_postprocess (the .vts files and visualization_results.xlsx, one row per
reconstruction). Then adds these columns to every row of visualization_results.xlsx:

    d (A)                       d-spacing of the measured Bragg peak, 2 pi / |Q| (Q at the intensity maximum)
    2theta (deg)                scattering angle between ki and kf
    hkl                         reflection family {hkl} whose d is closest to the measured d, for the cubic
                                lattice set in config_instr (lattice, lattice_a)
    h2+k2+l2, d hkl (A), d - d hkl (%)
                                that reflection, its d from lattice_a, and the relative difference of the measured d
    grain volume (nm3)          volume of the reconstruction's support
    grain diameter (nm)         diameter of a sphere with that volume
    grain size (nm)             extent of the crystal (amplitude above grain_amp_threshold of its maximum) along its
                                three principal axes, smallest first
    voxel (nm)                  real-space step of one array voxel along x, y and the energy axis

With --table_only the columns are added to an existing visualization_results.xlsx without rerunning
beamline_postprocess. The hkl is a family: without the crystal orientation the signs and order of h, k, l are not known.
"""

import os
import argparse
import itertools
import numpy as np

# reflection conditions of the cubic lattices
LATTICES = {
    'sc': lambda h, k, l: True,
    'bcc': lambda h, k, l: (h + k + l) % 2 == 0,
    'fcc': lambda h, k, l: h % 2 == k % 2 == l % 2,
    'diamond': lambda h, k, l: h % 2 == k % 2 == l % 2 and (h % 2 == 1 or (h + k + l) % 4 == 0),
}


def index_cubic(d, a, lattice, max_index=6):
    """
    Returns (h, k, l), h^2+k^2+l^2, d_hkl of the allowed reflection of a cubic lattice (lattice constant a, same unit
    as d) whose d-spacing is closest to d. h >= k >= l >= 0, so it stands for the family {hkl}.
    """
    allowed = LATTICES[lattice]
    best = None
    for h, k, l in itertools.product(range(max_index + 1), repeat=3):
        if not (h >= k >= l) or h == 0 or not allowed(h, k, l):
            continue
        n = h * h + k * k + l * l
        d_hkl = a / np.sqrt(n)
        if best is None or abs(d - d_hkl) < abs(d - best[2]):
            best = ((h, k, l), n, d_hkl)
    return best


def grain_size(image, support, steps, threshold):
    """
    Size of the reconstructed crystal. steps: 3x3, column k is the real-space step (nm) of one voxel along array axis k.
    Returns support volume (nm3), equivalent-sphere diameter (nm), and the extents (nm, smallest first) along the
    principal axes of the voxels whose amplitude is above threshold times the maximum amplitude inside the support.
    """
    sup = support > 0
    voxel_volume = abs(np.linalg.det(steps))
    volume = float(sup.sum() * voxel_volume)
    diameter = float((6.0 * volume / np.pi) ** (1.0 / 3.0))
    amp = np.abs(image)
    crystal = sup & (amp > threshold * amp[sup].max())
    xyz = np.array(np.nonzero(crystal)).T.astype(float) @ steps.T
    xyz -= xyz.mean(axis=0)
    _, axes = np.linalg.eigh(np.cov(xyz.T))
    proj = xyz @ axes
    extents = sorted(float(e) for e in proj.max(axis=0) - proj.min(axis=0))
    return volume, diameter, extents


def read_configs(experiment_dir):
    import cohere_core.utilities as ut
    maps = {}
    for name in ('config', 'config_instr', 'config_data', 'config_disp', 'config_prep'):
        path = os.path.join(experiment_dir, 'conf', name)
        if os.path.isfile(path):
            maps[name] = ut.read_config(path)
    return maps


def scan_and_max_ind(experiment_dir, res_dir, config):
    """
    The scan and intensity maximum cohere-ui's beamline_postprocess uses for the geometry of a results folder:
    the scan_<n> folder for separate scans, otherwise the last configured scan; the maximum from preprocess.xlsx.
    """
    import pandas as pd
    separate = config.get('separate_scans', False) or config.get('separate_scan_ranges', False)
    if separate:
        parts = res_dir.replace(os.sep, '/').split('/')
        scan_part = next(p for p in reversed(parts) if p.startswith('scan'))
        scan = int(scan_part.split('_')[-1].split('-')[-1])
        # results may be nested (scan_<n>/results_phasing/0, ...): preprocessed_data is in the scan_<n> folder
        scan_dir = res_dir[:res_dir.replace(os.sep, '/').rfind(scan_part) + len(scan_part)]
        prep_dir = os.path.join(scan_dir, 'preprocessed_data')
    else:
        scan = int(str(config['scan']).replace(' ', '').split(',')[-1].split('-')[-1])
        prep_dir = os.path.join(experiment_dir, 'preprocessed_data')
    max_ind = None
    info = os.path.join(prep_dir, 'preprocess.xlsx')
    if os.path.isfile(info):
        row = pd.read_excel(info, nrows=2).iloc[0]
        max_ind = [int(row['max ind (x)']), int(row['max ind (y)']), int(row['max ind frame'])]
    return scan, max_ind


def add_crystal_info(experiment_dir):
    """Adds d, hkl and grain size columns to <experiment_dir>/visualization_results.xlsx (see module docstring)."""
    import pandas as pd
    import cohere_beamlines.aps_34ide.instrument as ins

    table = os.path.join(experiment_dir, 'visualization_results.xlsx')
    if not os.path.isfile(table):
        raise FileNotFoundError(f'{table} not found: run beamline_postprocess first (or this script without --table_only)')
    df = pd.read_excel(table)
    maps = read_configs(experiment_dir)
    config, instr_conf = maps['config'], maps.get('config_instr', {})

    lattice = instr_conf.get('lattice', None)
    lattice_a = instr_conf.get('lattice_a', None)
    if lattice is not None and lattice not in LATTICES:
        raise ValueError(f'config_instr: lattice must be one of {sorted(LATTICES)}, got {lattice!r}')
    if lattice is None or lattice_a is None:
        print('config_instr has no lattice / lattice_a: the hkl columns are left empty')
    threshold = float(instr_conf.get('grain_amp_threshold', 0.3))

    instr = ins.create_instr(maps)
    new_rows = []
    for _, row in df.iterrows():
        res_dir = str(row['res_dir'])
        scan, max_ind = scan_and_max_ind(experiment_dir, res_dir, config)
        Trecip, Tdir, Q, ki, kf = instr.get_geometry(max_ind, scan, maps)
        d = 2.0 * np.pi / np.linalg.norm(Q)                                  # Angstrom (Q in 1/Angstrom)
        two_theta = np.degrees(np.arccos(np.dot(ki, kf) / np.linalg.norm(ki) / np.linalg.norm(kf)))
        new = {'d (A)': round(float(d), 5), '2theta (deg)': round(float(two_theta), 3)}
        if lattice is not None and lattice_a is not None:
            (h, k, l), n, d_hkl = index_cubic(d, float(lattice_a), lattice)
            new.update({'hkl': f'{{{h}{k}{l}}}', 'h2+k2+l2': n, 'd hkl (A)': round(float(d_hkl), 5),
                        'd - d hkl (%)': round(float(100.0 * (d - d_hkl) / d_hkl), 3)})
        else:
            new.update({'hkl': '', 'h2+k2+l2': '', 'd hkl (A)': '', 'd - d hkl (%)': ''})

        image = np.load(os.path.join(res_dir, 'image.npy'))
        support = np.load(os.path.join(res_dir, 'support.npy'))
        steps = np.asarray(Tdir) / np.array(image.shape)[None, :]            # nm per voxel along each array axis
        volume, diameter, extents = grain_size(image, support, steps, threshold)
        new.update({'grain volume (nm3)': round(volume), 'grain diameter (nm)': round(diameter, 1),
                    f'grain size (nm, amplitude > {threshold:g})': ' x '.join(f'{e:.0f}' for e in extents),
                    'voxel (nm)': ' / '.join(f'{v:.2f}' for v in np.linalg.norm(steps, axis=0))})
        new_rows.append(new)

    extra = pd.DataFrame(new_rows, index=df.index)
    df = pd.concat([df.drop(columns=[c for c in extra.columns if c in df.columns]), extra], axis=1)
    df.to_excel(table, index=False)
    return df


def main():
    parser = argparse.ArgumentParser(description='beamline_postprocess plus d, hkl and grain size in '
                                                 'visualization_results.xlsx')
    parser.add_argument('experiment_dir', help='experiment directory')
    parser.add_argument('--rec_id', help='reconstruction id, passed to beamline_postprocess')
    parser.add_argument('--no_verify', action='store_true', help='passed to beamline_postprocess')
    parser.add_argument('--table_only', action='store_true',
                        help='only add the columns to an existing visualization_results.xlsx')
    args = parser.parse_args()
    exp = os.path.abspath(args.experiment_dir)
    if not args.table_only:
        from cohere_ui.beamline_postprocess import handle_visualization
        handle_visualization(exp, rec_id=args.rec_id, no_verify=args.no_verify, debug=False)
    df = add_crystal_info(exp)
    cols = [c for c in df.columns if c not in ('res_dir', 'Ki', 'Kf', 'Q', 'image com')]
    print(df[cols].to_string(index=False))
    print(f'columns added to {os.path.join(exp, "visualization_results.xlsx")}')


if __name__ == '__main__':
    main()
