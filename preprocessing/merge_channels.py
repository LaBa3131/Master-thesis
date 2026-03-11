#!/usr/bin/env python3
"""
Merge DAPI (ch00) and astrocyte signal (ch01) into 2-channel TIF files
for easier visualization in Cellpose GUI
"""

import os
import re
import numpy as np
import tifffile
from pathlib import Path

# Configuration
RAW_DIR = Path("/Volumes/Lars/Quantification/25.02.26/GPER/CTRL")
OUTPUT_DIR = Path("/Users/larsbalmer/Documents/GitHub/data/merged")
OUTPUT_DIR.mkdir(exist_ok=True, parents=True)
CLEAN_OUTPUT_FIRST = True


def pair_key(path):
    """Create a pairing key from full filename, ignoring only the channel number."""
    # Remove the channel part (_ch02 or _ch03) from the filename
    m = re.match(r"^(.+)_ch0[0-9]+(.tif)$", path.name)
    if not m:
        return None
    return f"{m.group(1)}"  # Just the part before _ch0X

def find_channel_pairs(directory):
    """Find matching ch02+ch03 pairs only (ignore old ch00/ch01)"""
    pairs = []

    # Process each timestep subfolder separately
    for timepoint_dir in sorted(directory.glob("*")):
        if not timepoint_dir.is_dir():
            continue
            
        ch02_map = {}
        ch03_map = {}

        for f in sorted(timepoint_dir.glob("*_ch02.tif")):
            k = pair_key(f)
            if k:
                ch02_map[k] = f
        
        for f in sorted(timepoint_dir.glob("*_ch03.tif")):
            k = pair_key(f)
            if k:
                ch03_map[k] = f

        # Match pairs within this timepoint
        all_keys = sorted(set(ch02_map) & set(ch03_map))
        for k in all_keys:
            pairs.append((ch02_map[k], ch03_map[k]))

    return pairs

def merge_channels(dapi_path, signal_path, output_path):
    """Merge DAPI and signal into 2-channel composite"""
    try:
        # Read images
        dapi = tifffile.imread(dapi_path)
        signal = tifffile.imread(signal_path)
        
        # Ensure same dimensions
        if dapi.shape != signal.shape:
            print(f"Warning: Size mismatch {dapi_path.name} vs {signal_path.name}")
            return False
        
        # Create 2-channel stack: [channel, height, width]
        # Channel 0 = DAPI (for nuclear reference)
        # Channel 1 = Signal (for segmentation)
        merged = np.stack([dapi, signal], axis=0)
        
        # Save as multi-channel TIF
        tifffile.imwrite(output_path, merged, photometric='minisblack')
        return True
    except Exception as e:
        print(f"✗ Error processing {signal_path.name}: {e}")
        return False

def main():
    print("Merging DAPI and astrocyte channels...")
    print(f"Input directory: {RAW_DIR}")
    print(f"Output directory: {OUTPUT_DIR}")
    print()
    
    if CLEAN_OUTPUT_FIRST:
        old = list(OUTPUT_DIR.glob("*.tif"))
        for f in old:
            f.unlink()
        print(f"Removed {len(old)} old merged files from output folder")
        print()

    # Find all matching pairs
    pairs = find_channel_pairs(RAW_DIR)
    print(f"Found {len(pairs)} channel pairs to merge")
    print()
    
    if not pairs:
        print("No matching ch02/ch03 pairs found. Check filenames.")
        return
    
    # Merge each pair
    success_count = 0
    for dapi_path, signal_path in pairs:
        timepoint = signal_path.parent.name
        output_name = (
            signal_path.name
            .replace("ch03", "merged")
            .replace("ch01", "merged")
            .replace("_merged.tif", f"_{timepoint}_merged.tif")
        )
        output_path = OUTPUT_DIR / output_name
        
        if merge_channels(dapi_path, signal_path, output_path):
            success_count += 1
            print(f"✓ {output_name}")
    
    print()
    print(f"✅ Successfully merged {success_count}/{len(pairs)} image pairs")
    print(f"📁 Merged images saved to: {OUTPUT_DIR}")
    print()
    print("Next steps:")
    print("1. In Cellpose GUI: File → Open Image")
    print(f"2. Navigate to {OUTPUT_DIR}")
    print("3. Load merged images")
    print("4. Set 'chan to segment' = 1 (astrocytes)")
    print("5. Set 'chan2 (optional)' = 0 (DAPI for reference)")

if __name__ == "__main__":
    main()
