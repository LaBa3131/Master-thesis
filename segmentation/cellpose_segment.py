#!/usr/bin/env python3
"""Run Cellpose segmentation for one image and write a deterministic mask file.

Usage:
    python cellpose_segment.py --input in.tif --output mask.tif --model cyto2
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import tifffile
from cellpose import io, models


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Segment one image with Cellpose.")
    parser.add_argument("--input", required=True, help="Path to input image.")
    parser.add_argument("--output", required=True, help="Path to output mask TIFF.")
    parser.add_argument("--model", default="cyto2", help="Cellpose model type.")
    parser.add_argument("--diameter", type=float, default=None, help="Cell diameter; None means auto.")
    parser.add_argument(
        "--channels",
        nargs=2,
        type=int,
        default=[0, 0],
        metavar=("CHAN", "NUC"),
        help="Cellpose channels pair, e.g. 0 0 for grayscale (deprecated in v4+).",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()

    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    image = io.imread(args.input)

    gpu = True  # Cellpose will auto-detect and use available GPU
    model = models.CellposeModel(model_type=args.model, gpu=gpu)

    diameter = args.diameter if args.diameter and args.diameter > 0 else None

    result = model.eval(
        image,
        diameter=diameter,
        channels=args.channels,
    )
    masks = result[0]

    tifffile.imwrite(output_path, np.asarray(masks, dtype=np.uint16))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
