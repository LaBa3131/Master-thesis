#!/bin/bash
# Generate masks for a small merged-image subset used for training review.

set -euo pipefail

# Activate Python environment
source /Users/larsbalmer/Documents/GitHub/.venv/bin/activate

# Directories
MERGED_DIR="/Users/larsbalmer/Documents/GitHub/data/merged"
SUBSET_DIR="/Users/larsbalmer/Documents/GitHub/data/training_subset"
MASKS_DIR="/Users/larsbalmer/Documents/GitHub/data/masks"
IMAGE_FILTER="*_merged.tif"
MODEL_NAME="cyto"
DIAMETER="30"
SUBSET_SIZE="15"

# Create directories
mkdir -p "$SUBSET_DIR"
mkdir -p "$MASKS_DIR"

# Prepare a clean training subset from merged images.
find "$SUBSET_DIR" -type f -name "*.tif" -delete
find "$MERGED_DIR" -type f -name "$IMAGE_FILTER" | sort | head -n "$SUBSET_SIZE" | while read -r f; do
    cp "$f" "$SUBSET_DIR/"
done

IMG_COUNT=$(find "$SUBSET_DIR" -type f -name "$IMAGE_FILTER" | wc -l | tr -d ' ')
if [ "$IMG_COUNT" -eq 0 ]; then
    echo "No merged images found in $MERGED_DIR"
    exit 1
fi

echo "=========================================="
echo "Cellpose Mask Generation - Training Subset"
echo "=========================================="
echo ""
echo "Processing $IMG_COUNT images for training review"
echo "Source directory: $MERGED_DIR"
echo "Subset directory: $SUBSET_DIR"
echo "Masks directory: $MASKS_DIR"
echo ""
echo "Image filter: $IMAGE_FILTER"
echo "Model: $MODEL_NAME"
echo "Diameter: $DIAMETER pixels"
echo ""
echo "This will take approximately 2-3 hours."
echo "=========================================="
echo ""

# Run Cellpose on subset
python -m cellpose \
    --dir "$SUBSET_DIR" \
    --pretrained_model "$MODEL_NAME" \
    --diameter "$DIAMETER" \
    --save_tif \
    --no_npy \
    --verbose

MASK_COUNT=$(find "$SUBSET_DIR" -type f -name "*_cp_masks.tif" | wc -l | tr -d ' ')

echo ""
echo "=========================================="
echo "DONE!"
echo "=========================================="
echo ""
echo "Generated $MASK_COUNT mask files in: $SUBSET_DIR"
echo ""

# Copy generated masks to masks directory for manual correction/training workflow
find "$SUBSET_DIR" -type f -name "*_cp_masks.tif" -exec cp -f {} "$MASKS_DIR/" \;

COPIED_COUNT=$(find "$MASKS_DIR" -maxdepth 1 -type f -name "*_cp_masks.tif" | wc -l | tr -d ' ')

echo "Copied masks into: $MASKS_DIR"
echo "Masks currently available there: $COPIED_COUNT"
echo ""

echo "Next steps:"
echo "1. Open images in ImageJ from: $SUBSET_DIR"
echo "2. Check masks in: $SUBSET_DIR (files ending with _cp_masks.tif)"
echo "3. Correct any mistakes in ImageJ"
echo "4. Save corrected masks in: $MASKS_DIR"
echo "5. Run: bash train_model.sh"
echo ""
