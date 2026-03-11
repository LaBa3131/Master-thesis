#!/bin/bash
# Simple script to train custom Cellpose model

# Activate Python environment
source /Users/larsbalmer/Documents/GitHub/.venv/bin/activate

# Directories
MERGED_DIR="/Users/larsbalmer/Documents/GitHub/data/merged"
MASKS_DIR="/Users/larsbalmer/Documents/GitHub/data/masks"
MODELS_DIR="/Users/larsbalmer/Documents/GitHub/data/models"

# Create models directory if it doesn't exist
mkdir -p "$MODELS_DIR"

echo "=========================================="
echo "Cellpose Model Training"
echo "=========================================="
echo ""
echo "Images directory: $MERGED_DIR"
echo "Masks directory: $MASKS_DIR"
echo "Output directory: $MODELS_DIR"
echo ""

# Count images and masks
IMG_COUNT=$(ls "$MERGED_DIR"/*.tif 2>/dev/null | wc -l)
MASK_COUNT=$(ls "$MASKS_DIR"/*_masks.tif 2>/dev/null | wc -l)

echo "Found $IMG_COUNT images"
echo "Found $MASK_COUNT masks"
echo ""

if [ "$MASK_COUNT" -lt 10 ]; then
    echo "WARNING: You need at least 10-15 corrected masks for training!"
    echo "Current masks: $MASK_COUNT"
    echo ""
    echo "Please:"
    echo "1. Run generate_masks.sh first"
    echo "2. Correct at least 10-15 masks in ImageJ"
    echo "3. Move corrected masks to $MASKS_DIR"
    echo ""
    read -p "Press Enter to exit..."
    exit 1
fi

echo "=========================================="
echo "Starting training..."
echo "This will take 10-30 minutes depending on mask count."
echo "=========================================="
echo ""

# Train model
python -m cellpose \
    --train \
    --dir "$MERGED_DIR" \
    --mask_filter "_masks" \
    --pretrained_model cyto3 \
    --chan 0 \
    --chan2 1 \
    --n_epochs 100 \
    --learning_rate 0.1 \
    --weight_decay 0.0001 \
    --batch_size 8

echo ""
echo "=========================================="
echo "TRAINING COMPLETE!"
echo "=========================================="
echo ""
echo "Your custom model is saved in:"
echo "$MODELS_DIR"
echo ""
echo "You can now use this model for your analysis!"
echo ""
