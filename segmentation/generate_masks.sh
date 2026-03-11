#!/bin/bash
# Generate cell masks for merged TIFF images with Cellpose.

set -euo pipefail

# Activate Python environment
source /Users/larsbalmer/Documents/GitHub/.venv/bin/activate

# Directories
MERGED_DIR="/Users/larsbalmer/Documents/GitHub/data/merged"
MASKS_DIR="/Users/larsbalmer/Documents/GitHub/data/masks"
IMAGE_FILTER="_merged.tif"
MODEL_NAME="cyto"
DIAMETER="30"
RUN_DIR=$(mktemp -d)

cleanup() {
    rm -rf "$RUN_DIR"
}

trap cleanup EXIT

# Create masks directory if it doesn't exist
mkdir -p "$MASKS_DIR"

IMG_COUNT=$(find "$MERGED_DIR" -type f -name "*${IMAGE_FILTER}" | wc -l | tr -d ' ')
if [ "$IMG_COUNT" -eq 0 ]; then
    echo "No merged images found in $MERGED_DIR"
    exit 1
fi

while IFS= read -r -d '' image_path; do
    ln -s "$image_path" "$RUN_DIR/$(basename "$image_path")"
done < <(find "$MERGED_DIR" -type f -name "*${IMAGE_FILTER}" -print0)

echo "=========================================="
echo "Cellpose Mask Generation"
echo "=========================================="
echo ""
echo "Processing $IMG_COUNT merged images"
echo "Working directory: $MERGED_DIR"
echo "Output directory: $MASKS_DIR"
echo "Staging directory: $RUN_DIR"
echo ""
echo "Image filter: *${IMAGE_FILTER}"
echo "Model: $MODEL_NAME"
echo "Diameter: $DIAMETER pixels"
echo ""
echo "=========================================="
echo "Generating masks... This may take a while on CPU."
echo "=========================================="
echo ""

# Run Cellpose in CLI mode
# Run Cellpose on a temporary directory containing only merged-image symlinks.
# Save masks directly into data/masks instead of next to the merged images.
python -m cellpose \
    --dir "$RUN_DIR" \
    --pretrained_model "$MODEL_NAME" \
    --diameter "$DIAMETER" \
    --save_tif \
    --savedir "$MASKS_DIR" \
    --no_npy \
    --verbose

MASK_COUNT=$(find "$MASKS_DIR" -maxdepth 1 -type f -name "*_cp_masks.tif" | wc -l | tr -d ' ')

echo ""
echo "=========================================="
echo "DONE!"
echo "=========================================="
echo ""
echo "Generated $MASK_COUNT mask files in:"
echo "$MASKS_DIR"
echo ""
echo "Next steps:"
echo "1. Open the merged images in $MERGED_DIR and the masks in $MASKS_DIR in ImageJ/Fiji"
echo "2. Check if masks look correct (each cell should be numbered)"
echo "3. If masks need correction, use ImageJ to edit them"
echo "4. Save corrected masks in: $MASKS_DIR"
echo "5. Run train_model.sh when ready"
echo ""
