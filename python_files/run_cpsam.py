#!/usr/bin/env python
# coding: utf-8

import os
import inspect
import numpy as np
from cellpose import models, utils as cputils
from cellpose.io import imread
from cellpose import io as cpio
from skimage.measure import regionprops

SCRIPT_VERSION = "main_07"

def run_cpsam(image_path, diameter=0, flow_threshold=0.4,
              cellprob_threshold=0.0, use_gpu=True, model_name='cpsam',
              output_dir=None, output_basename=None):
    """Segment one image with Cellpose and save a _seg.npy mask.

    output_basename : str, optional
        Base name for the output files, WITHOUT any suffix or extension.
        When given, files are written as '<output_basename>_seg.npy' and
        '<output_basename>_measurements.csv'.

        This exists so a caller that already knows the canonical ImageID can
        impose it directly. The default name embeds the model label, which
        differs between channels — so the two channels of one acquisition
        would otherwise produce names that never match each other.
    """

    print(f"run_cpsam.py {SCRIPT_VERSION} loaded from: {__file__}")

    image_path = str(image_path)
    model_name = str(model_name)

    if not os.path.exists(image_path):
        raise FileNotFoundError(
            f"\n\nImage not found at:\n  {image_path}\n\n"
            f"Files in folder: {os.listdir(os.path.dirname(image_path))}"
        )

    # ── Load image ─────────────────────────────────────────────────
    img = imread(image_path)

    # ── Run Cellpose ───────────────────────────────────────────────
    model = models.CellposeModel(gpu=use_gpu, pretrained_model=model_name)

    masks, flows, styles = model.eval(
        img,
        diameter=diameter,
        flow_threshold=flow_threshold,
        cellprob_threshold=cellprob_threshold
    )

    # ── Resolve save directory ─────────────────────────────────────
    # Use output_dir if provided by MATLAB; otherwise save alongside the image
    model_label = os.path.basename(model_name)
    image_base  = os.path.splitext(os.path.basename(image_path))[0]
    save_dir    = str(output_dir) if output_dir is not None else os.path.dirname(image_path)
    os.makedirs(save_dir, exist_ok=True)

    # Caller-supplied base name wins. Otherwise fall back to the historic
    # '<image>_<model>' form, which keeps standalone use unchanged.
    if output_basename is not None and str(output_basename).strip():
        out_base = str(output_basename)
    else:
        out_base = f'{image_base}_{model_label}'

    # ── Save masks as a Cellpose _seg.npy ──────────────────────────
    # The seg file carries masks, outlines and flows, so it can be reopened
    # in the Cellpose GUI for manual correction. A plain array saved under
    # the same name would look identical to the pipeline but be useless for
    # inspection or correction — hence the full structure below.
    #
    # Cellpose's own writer is tried first; if this version's signature does
    # not match, the same structure is written directly.
    #
    # masks_flows_to_seg derives the output name from file_names via
    # os.path.splitext, which splits at the LAST dot. The stub below carries
    # a placeholder '.tif' so that base names containing dots — as Leica
    # exports do, e.g. 'sample.lif - Image008 - Z=0 T=0' — are not truncated.
    # The stub is only ever a name; no such file is created. Because the
    # writer also stores it as the 'filename' key, that key is corrected to
    # the real image path afterwards.
    seg_stub = os.path.join(save_dir, out_base + '.tif')
    seg_path = os.path.join(save_dir, out_base + '_seg.npy')

    diam_used = diameter if diameter and diameter > 0 else 30.0

    # The signature of masks_flows_to_seg has changed repeatedly across
    # Cellpose releases — 'diams', 'channels' and others come and go. Rather
    # than guessing, inspect what this installation accepts and pass only
    # those arguments.
    try:
        sig_params = inspect.signature(cpio.masks_flows_to_seg).parameters
    except (TypeError, ValueError):
        sig_params = {}

    seg_kwargs = {}
    if 'diams' in sig_params:
        seg_kwargs['diams'] = diam_used
    elif 'diameter' in sig_params:
        seg_kwargs['diameter'] = diam_used
    if 'channels' in sig_params:
        seg_kwargs['channels'] = None

    wrote_seg = False
    try:
        cpio.masks_flows_to_seg(img, masks, flows, seg_stub, **seg_kwargs)
        wrote_seg = os.path.exists(seg_path)
    except Exception as e:
        print(f"NOTE: cpio.masks_flows_to_seg({', '.join(seg_kwargs)}) failed: {e}")
        print(f"      accepted parameters: {list(sig_params)}")

    if not wrote_seg:
        # Write the seg dict directly, using the key names the Cellpose GUI
        # reads. This keeps the file openable for manual curation even when
        # the library's writer cannot be called on this version.
        print("      writing the seg dict directly instead.")
        try:
            outlines = cputils.masks_to_outlines(masks)
        except Exception:
            outlines = np.zeros_like(masks, dtype=bool)

        n_masks = int(masks.max())
        seg_data = {
            'masks':       masks.astype(np.uint16),
            'outlines':    outlines.astype(np.uint16),
            'flows':       flows,
            'img':         img,
            'filename':    image_path,
            'chan_choose': [0, 0],
            'ismanual':    np.zeros(n_masks, dtype=bool),
            'est_diam':    diam_used,
            'diameter':    diam_used,
            'model':       model_label,
            'flow_threshold':     flow_threshold,
            'cellprob_threshold': cellprob_threshold,
        }
        np.save(seg_path, seg_data, allow_pickle=True)

    if not os.path.exists(seg_path):
        raise FileNotFoundError(
            f"Expected a seg file at:\n  {seg_path}\n"
            f"Files now in {save_dir}: {os.listdir(save_dir)}"
        )

    # Repair the 'filename' key.
    #
    # masks_flows_to_seg records whatever was passed as file_names, which is
    # the placeholder stub used to protect dotted base names from splitext.
    # That stub does not exist on disk, and the Cellpose GUI reads this key
    # to locate the image when a seg file is opened — so without this the
    # file loads no image and appears broken.
    try:
        dat = np.load(seg_path, allow_pickle=True).item()
        dat['filename'] = os.path.abspath(image_path)
        np.save(seg_path, dat, allow_pickle=True)
    except Exception as e:
        print(f"WARNING: could not set 'filename' in the seg file ({e}).")
        print("         It may not open in the Cellpose GUI.")

    print(f"Seg file saved to: {seg_path}")
    print(f"Cells found: {int(masks.max())}")

    # ── Measure cells using skimage ────────────────────────────────
    if img.ndim == 3:
        gray = img.mean(axis=2).astype(np.float32)
    else:
        gray = img.astype(np.float32)

    props = regionprops(masks, intensity_image=gray)
    num_cells = len(props)
    print(f"Measuring {num_cells} cells...")

    cell_ids         = np.array([p.label          for p in props], dtype=np.float64)
    areas            = np.array([p.area           for p in props], dtype=np.float64)
    perimeters       = np.array([p.perimeter      for p in props], dtype=np.float64)
    eccentricities   = np.array([p.eccentricity   for p in props], dtype=np.float64)
    mean_intensities = np.array([p.mean_intensity for p in props], dtype=np.float64)
    centroid_x       = np.array([p.centroid[1]    for p in props], dtype=np.float64)
    centroid_y       = np.array([p.centroid[0]    for p in props], dtype=np.float64)

    # ── Save measurements CSV ──────────────────────────────────────
    csv_path = os.path.join(save_dir, f'{out_base}_measurements.csv')
    header   = 'CellID,Area,Perimeter,Eccentricity,MeanIntensity,Centroid_X,Centroid_Y'
    data     = np.column_stack([cell_ids, areas, perimeters,
                                eccentricities, mean_intensities,
                                centroid_x, centroid_y])
    np.savetxt(csv_path, data, delimiter=',', header=header, comments='')
    print(f"Measurements saved to: {csv_path}")

    return seg_path, csv_path
