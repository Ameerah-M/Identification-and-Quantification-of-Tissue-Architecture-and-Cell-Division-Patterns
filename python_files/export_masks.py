"""
export_masks.py
---------------
Convert Cellpose _seg.npy files into plain _masks.npy files that MATLAB can
read directly via readNPY.

Two ways to use it:

1. From the command line (batch, manual):
       python export_masks.py --input_dir /path/to/seg --output_dir /path/to/out

2. From MATLAB via py.importlib (used by exportMasks.m):
       out = py.export_masks.export_masks_matlab(input_dir, output_dir)
   Returns a Python dict with keys:
       'converted'  : number of files successfully converted
       'skipped'    : number of files skipped due to errors
       'files'      : list of output _masks.npy paths written
       'details'    : list of "basename -> outname (N labels)" strings

Output:
    For each *_seg.npy file, writes a corresponding *_masks.npy file containing
    only the 2D uint16 mask array (shape: H x W, values 0=background, 1..N=labels).
"""

import numpy as np
import os
import argparse
import glob


def export_masks(input_dir, output_dir):
    """Core conversion. Returns a summary dict."""
    os.makedirs(output_dir, exist_ok=True)
    seg_files = sorted(glob.glob(os.path.join(input_dir, '*_seg.npy')))

    summary = {
        'converted': 0,
        'skipped':   0,
        'files':     [],
        'details':   [],
    }

    if not seg_files:
        print(f"No _seg.npy files found in {input_dir}")
        return summary

    for seg_path in seg_files:
        basename = os.path.basename(seg_path)
        out_name = basename.replace('_seg.npy', '_masks.npy')
        out_path = os.path.join(output_dir, out_name)

        try:
            data  = np.load(seg_path, allow_pickle=True).item()
            masks = data['masks'].astype(np.uint16)   # H x W, labels 1..N
            np.save(out_path, masks)
            n_labels = int(masks.max())
            detail = f"{basename}  ->  {out_name}  ({n_labels} labels)"
            print(f"  {detail}")
            summary['converted'] += 1
            summary['files'].append(out_path)
            summary['details'].append(detail)
        except Exception as e:
            detail = f"ERROR processing {basename}: {e}"
            print(f"  {detail}")
            summary['skipped'] += 1
            summary['details'].append(detail)

    print(f"\nDone: {summary['converted']} converted, {summary['skipped']} skipped.")
    return summary


def export_masks_matlab(input_dir, output_dir):
    """
    MATLAB-friendly entry point.

    MATLAB passes strings (char arrays) which arrive here as Python str.
    Returns the same summary dict as export_masks(); MATLAB reads it as a
    py.dict and converts the fields it needs.
    """
    input_dir  = str(input_dir)
    output_dir = str(output_dir)
    return export_masks(input_dir, output_dir)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--input_dir',  required=True, help='Folder containing *_seg.npy files')
    parser.add_argument('--output_dir', required=True, help='Folder to write *_masks.npy files')
    args = parser.parse_args()
    export_masks(args.input_dir, args.output_dir)
