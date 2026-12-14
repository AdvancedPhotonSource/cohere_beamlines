# #########################################################################
# Copyright (c) , UChicago Argonne, LLC. All rights reserved.             #
#                                                                         #
# See LICENSE file.                                                       #
# #########################################################################
"""
Overview figure of 34-ID-E energy-scan experiments, one row per experiment:

    data at peak frame (log) | counts per frame vs keV | amplitude y-E | amplitude x-E | amplitude x-y | phase x-y

The data columns use the experiment's preprocessed data (preprocessed_data/prep_data.tif) and the frame energies from
the scan's .h5 files; the other columns use the reconstruction (results_phasing/.../image.npy and support.npy).
Slices go through the centre of the support and are shown in array (detector pixel, frame) coordinates.

    python -m cohere_beamlines.aps_34ide.plot_scans EXPERIMENT_DIR [EXPERIMENT_DIR ...] [-o overview.png]
           [--half_width 25] [--title TEXT]

With several reconstructions (results_phasing/0, 1, ...) the one with the lowest chi is shown.
"""

import os
import glob
import ast
import argparse
import numpy as np


def read_config(path):
    import cohere_core.utilities as ut
    return ut.read_config(path)


def frame_energies(experiment_dir):
    """Energy (keV) of each frame of the experiment's first scan, from the .h5 files; None if not available."""
    import h5py
    import cohere_beamlines.aps_34ide.detectors as det
    try:
        config = read_config(os.path.join(experiment_dir, 'conf', 'config'))
        instr = read_config(os.path.join(experiment_dir, 'conf', 'config_instr'))
        scan = int(str(config['scan']).replace(' ', '').split(',')[0].split('-')[0])
        found = det.scan_dirs(instr['data_dir'], [[scan, scan]])
        files = det.frame_files(found[0][0][1])
    except Exception:
        return None
    energies = []
    for fn in files:
        with h5py.File(fn, 'r') as f:
            energies.append(float(f['entry1/sample/incident_energy'][0]))
    return np.array(energies)


def best_reconstruction(experiment_dir):
    """(image, support, chi, folder) of the lowest-chi reconstruction in results_phasing; None if there is none."""
    best = None
    for img_file in glob.glob(os.path.join(experiment_dir, 'results_phasing', '**', 'image.npy'), recursive=True):
        folder = os.path.dirname(img_file)
        chi = np.inf
        metrics = os.path.join(folder, 'metrics.txt')
        if os.path.isfile(metrics):
            try:
                chi = float(ast.literal_eval(open(metrics).read()).get('chi', np.inf))
            except Exception:
                pass
        if best is None or chi < best[2]:
            best = (img_file, os.path.join(folder, 'support.npy'), chi, folder)
    if best is None:
        return None
    return np.load(best[0]), np.load(best[1]) > 0, best[2], best[3]


def crop2d(arr, center, half):
    """Square window of +-half around center (2 values), padded with zeros at the edges."""
    out = np.zeros((2 * half, 2 * half), dtype=arr.dtype)
    lo = [int(c) - half for c in center]
    src = tuple(slice(max(l, 0), min(l + 2 * half, n)) for l, n in zip(lo, arr.shape))
    dst = tuple(slice(s.start - l, s.stop - l) for s, l in zip(src, lo))
    out[dst] = arr[src]
    return out


def settings_summary(experiment_dir):
    try:
        prep = read_config(os.path.join(experiment_dir, 'conf', 'config_prep'))
        rec = read_config(os.path.join(experiment_dir, 'conf', 'config_rec'))
        data = read_config(os.path.join(experiment_dir, 'conf', 'config_data'))
    except Exception:
        return ''
    crop = prep.get('max_crop', None)
    thr = 'auto' if data.get('auto_intensity_threshold', False) else data.get('intensity_threshold')
    n = rec.get('reconstructions', 1)
    return (f"max_crop {crop[0] if crop else 'none'}, intensity threshold {thr}, {rec.get('algorithm_sequence')}, "
            f"{n} random start{'s' if n != 1 else ''}")


def plot(experiment_dirs, out, half=25, title=None):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import tifffile

    rows = len(experiment_dirs)
    fig, axes = plt.subplots(rows, 6, figsize=(20, 3.2 * rows), squeeze=False)
    cols = ('data at peak frame (log)', 'counts per frame vs keV', 'amplitude, y-E plane', 'amplitude, x-E plane',
            'amplitude, x-y plane', 'phase (mean removed), x-y plane')
    for j, name in enumerate(cols):
        axes[0, j].set_title(name)

    summaries = []
    for i, exp in enumerate(experiment_dirs):
        exp = os.path.abspath(os.path.expanduser(exp))
        ax = axes[i]
        try:
            scan = read_config(os.path.join(exp, 'conf', 'config'))['scan']
        except Exception:
            scan = os.path.basename(exp)
        ax[0].set_ylabel(f'scan {scan}', fontsize=12)
        summaries.append(settings_summary(exp))

        # measured data: saved as (frame, y, x); cohere arrays are (x, y, frame)
        prep_file = os.path.join(exp, 'preprocessed_data', 'prep_data.tif')
        if os.path.isfile(prep_file):
            data = np.transpose(tifffile.imread(prep_file).astype(float), (2, 1, 0))
            peak = np.unravel_index(np.argmax(data), data.shape)
            ax[0].imshow(np.log10(np.clip(data[:, :, peak[2]], 0, None) + 1).T, cmap='magma')
            counts = data.sum(axis=(0, 1))
            energies = frame_energies(exp)
            if energies is not None and len(energies) == len(counts):
                ax[1].plot(energies, counts, '.-', ms=3)
            else:
                ax[1].plot(counts, '.-', ms=3)
                ax[1].set_xlabel('frame')
        else:
            ax[0].text(0.5, 0.5, 'no prep_data.tif', ha='center', transform=ax[0].transAxes)

        # reconstruction
        rec = best_reconstruction(exp)
        if rec is None:
            ax[2].text(0.5, 0.5, 'no reconstruction', ha='center', transform=ax[2].transAxes)
            continue
        img, sup, chi, folder = rec
        amp = np.abs(img)
        c = np.round(np.argwhere(sup).mean(axis=0)).astype(int) if sup.any() else np.array(img.shape) // 2
        ax[2].imshow(crop2d(amp[c[0], :, :], (c[1], c[2]), half), cmap='gray')          # y (rows) - E (columns)
        ax[3].imshow(crop2d(amp[:, c[1], :], (c[0], c[2]), half).T, cmap='gray')        # x (columns) - E (rows)
        ax[4].imshow(crop2d(amp[:, :, c[2]], (c[0], c[1]), half).T, cmap='gray')        # x (columns) - y (rows)
        mean_phase = np.angle(img[sup].sum()) if sup.any() else 0.0
        phase = np.angle(img * np.exp(-1j * mean_phase))
        phase = np.where(sup, phase, np.nan)
        ax[5].imshow(crop2d(phase[:, :, c[2]], (c[0], c[1]), half).T, cmap='twilight', vmin=-np.pi, vmax=np.pi)
        label = os.path.relpath(folder, os.path.join(exp, 'results_phasing'))
        ax[5].text(1.02, 0.5, f'chi {chi:.4f}' + ('' if label == '.' else f'\nrun {label}'), rotation=90,
                   va='center', transform=ax[5].transAxes, fontsize=8)

    if title is None:
        common = set(summaries)
        title = '34-ID-E energy scans' + (f': {summaries[0]}' if len(common) == 1 and summaries[0] else '')
    fig.suptitle(title, fontsize=13)
    fig.tight_layout()
    fig.savefig(out, dpi=90)
    return out


def main():
    parser = argparse.ArgumentParser(description='overview figure of 34-ID-E energy-scan experiments')
    parser.add_argument('experiment_dirs', nargs='+', help='experiment folders, one row each')
    parser.add_argument('-o', '--output', default='overview.png', help='output image file (default overview.png)')
    parser.add_argument('--half_width', type=int, default=25, help='half width of the reconstruction panels (voxels)')
    parser.add_argument('--title', help='figure title; default: the settings, if all experiments share them')
    args = parser.parse_args()
    print('saved', plot(args.experiment_dirs, args.output, half=args.half_width, title=args.title))


if __name__ == '__main__':
    main()
