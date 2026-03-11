#!/bin/bash

# Cellpose Training Data Setup Script
# This script prepares images for Cellpose training and launches the GUI for mask correction

set -e  # Exit on error

# Configuration
WORK_DIR="/Users/larsbalmer/cell_training"
RAW_DIR="$WORK_DIR/raw"
MASKS_DIR="$WORK_DIR/masks"
BACKUP_DIR="$WORK_DIR/backup"

# Navigate to working directory
echo "Navigating to working directory: $WORK_DIR"
cd "$WORK_DIR" || exit 1

# Create folder structure
echo "Creating directory structure..."
mkdir -p "$RAW_DIR" "$MASKS_DIR" "$BACKUP_DIR"

# Move images from Training folder if it exists
if [ -d "Training" ]; then
    echo "Moving images from Training folder to raw/..."
    mv Training/*.tif "$RAW_DIR/" 2>/dev/null || echo "No files to move from Training folder"
fi

# Check if there are any .tif files to process
if ! ls "$RAW_DIR"/*.tif 1> /dev/null 2>&1; then
    echo "Error: No .tif files found in $RAW_DIR"
    exit 1
fi

# Backup original images
echo "Creating backup of original images..."
cp "$RAW_DIR"/*.tif "$BACKUP_DIR/"

# Clean up filenames (replace spaces and '+' with underscores)
echo "Cleaning up filenames..."
cd "$RAW_DIR" || exit 1
for f in *.tif; do
    [ -f "$f" ] || continue
    newname=$(echo "$f" | sed 's/[ +]/_/g')
    if [ "$f" != "$newname" ]; then
        mv "$f" "$newname"
    fi
done

echo "✅ Images prepared and filenames cleaned:"
ls -1 *.tif

# Launch Cellpose GUI
echo ""
echo "📌 Launching Cellpose GUI..."
echo "   Instructions: Use the GUI to correct/create masks for your training images"
echo "   Save masks with '_masks' suffix when done"
echo ""
python3 -m cellpose

# After GUI correction: Move masks to masks/ folder
echo ""
echo "📌 Please ensure all masks are saved in the GUI before continuing."
read -p "Press Enter once all masks have been saved..."

if ls *_masks.tif 1> /dev/null 2>&1; then
    echo "Moving masks to $MASKS_DIR..."
    mv *_masks.tif "$MASKS_DIR/"
    echo "✅ Masks successfully moved to masks/ folder"
    echo "✅ Setup complete! Ready for training."
else
    echo "⚠️  No masks found. Please save masks in the GUI with '_masks' suffix."
    exit 1
fi


from cellpose import models

# Download cytoplasm and nuclei models
models.CellposeModel(model_type='cyto')
models.CellposeModel(model_type='nuclei')




