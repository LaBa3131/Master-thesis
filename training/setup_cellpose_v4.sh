#!/bin/bash

# Cellpose Training Data Setup Script
# This script prepares images for Cellpose training and launches the GUI for mask correction
#
# Usage: bash setup_cellpose_V4.sh [SIGNAL_SOURCE]
#   SIGNAL_SOURCE: 488, 647, or gray (default)
#
# Training image recommendations:
#   - Minimum: 5-10 diverse images
#   - Good starting point: 15-20 images (default)
#   - Better results: 30-50 images
#   - Professional: 100+ images

set -e  # Exit on error

# Configuration
WORK_DIR="/Users/larsbalmer/cell_training"
RAW_DIR="$WORK_DIR/raw"
MASKS_DIR="$WORK_DIR/masks"
BACKUP_DIR="$WORK_DIR/backup"
BACKUP_MODE="none"  # none | once | always

# Cellpose defaults for human astrocytes (20x objective)
# Signal channel presets:
# - "488" -> green channel (2)
# - "647" -> red channel (1)
# - "gray" -> grayscale/white rendering (0)
MODEL_TYPE="cyto3"
DIAMETER="30"
SIGNAL_SOURCE="${1:-gray}"
NUCLEAR_CHANNEL="0"
FLOW_THRESHOLD="0.4"
CELLPROB_THRESHOLD="0.5"
USE_GPU="true"
RUN_INITIAL_SEGMENTATION="false"

# Training subset selection
# Set to a number (e.g., 15) to randomly select that many images for training
# Set to "all" to use all images
NUM_TRAINING_IMAGES="15"
RESTORE_EXCLUDED_FIRST="true"

# Navigate to working directory
echo "Navigating to working directory: $WORK_DIR"
cd "$WORK_DIR" || exit 1

# Choose Python executable (prefer local project venv if available)
if [ -x "/Users/larsbalmer/Documents/GitHub/.venv/bin/python" ]; then
    PYTHON_BIN="/Users/larsbalmer/Documents/GitHub/.venv/bin/python"
else
    PYTHON_BIN="python3"
fi
echo "Using Python: $PYTHON_BIN"

# Preflight checks to avoid cryptic command-not-found failures
if ! command -v "$PYTHON_BIN" >/dev/null 2>&1; then
    echo "Error: Python executable not available: $PYTHON_BIN"
    exit 127
fi
if ! "$PYTHON_BIN" -c "import cellpose" >/dev/null 2>&1; then
    echo "Error: Python package 'cellpose' is not installed in this environment."
    echo "Install with: $PYTHON_BIN -m pip install cellpose"
    exit 127
fi

# Resolve Cellpose channel from your biological channel choice
case "$SIGNAL_SOURCE" in
    488)
        CHANNEL="2"
        ;;
    647)
        CHANNEL="1"
        ;;
    gray|grey)
        CHANNEL="0"
        ;;
    *)
        echo "Error: SIGNAL_SOURCE must be one of: 488, 647, gray"
        exit 1
        ;;
esac

echo "Using signal source '$SIGNAL_SOURCE' -> Cellpose channel $CHANNEL"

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

# Backup original images (optional)
if [ "$BACKUP_MODE" = "always" ]; then
    echo "Creating backup of original images (always mode)..."
    cp "$RAW_DIR"/*.tif "$BACKUP_DIR/"
elif [ "$BACKUP_MODE" = "once" ]; then
    shopt -s nullglob
    existing_backups=( "$BACKUP_DIR"/*.tif )
    if [ ${#existing_backups[@]} -eq 0 ]; then
        echo "Creating backup of original images (once mode)..."
        cp "$RAW_DIR"/*.tif "$BACKUP_DIR/"
    else
        echo "Backup already exists (once mode), skipping copy."
    fi
else
    echo "Backup disabled (BACKUP_MODE=$BACKUP_MODE)."
fi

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

echo "✅ Images prepared and filenames cleaned"

# Restore excluded files from previous runs so selection always starts from full set
if [ "$RESTORE_EXCLUDED_FIRST" = "true" ] && [ -d ../excluded_images ]; then
    shopt -s nullglob
    excluded_tifs=( ../excluded_images/*.tif )
    if [ ${#excluded_tifs[@]} -gt 0 ]; then
        echo "Restoring ${#excluded_tifs[@]} previously excluded files..."
        mv ../excluded_images/*.tif .
    fi
fi

# Select random subset for training if configured
if [ "$NUM_TRAINING_IMAGES" != "all" ]; then
    # Build unique field IDs from phalloidin channel files and keep channel pairs together.
    # Example: sample_ch01_2.tif -> field ID "sample"
    field_ids=()
    while IFS= read -r line; do
        [ -n "$line" ] && field_ids+=("$line")
    done < <(ls -1 *_ch01*.tif 2>/dev/null | sed -E 's/_ch01.*$//' | sort -u)
    total_fields=${#field_ids[@]}

    if [ "$total_fields" -eq 0 ]; then
        echo "Error: No ch01 files found in $RAW_DIR"
        exit 1
    fi

    if [ "$total_fields" -le "$NUM_TRAINING_IMAGES" ]; then
        echo "Found $total_fields fields (using all for training)"
    else
        echo "Found $total_fields fields, randomly selecting $NUM_TRAINING_IMAGES while keeping channel pairs..."
        mkdir -p ../excluded_images

        keep_file=$(mktemp)
        printf "%s\n" "${field_ids[@]}" | sort -R | head -n "$NUM_TRAINING_IMAGES" > "$keep_file"

        shopt -s nullglob
        for img in *.tif; do
            field_id=$(echo "$img" | sed -E 's/_ch[0-9][0-9].*$//')
            if ! grep -Fxq "$field_id" "$keep_file"; then
                mv "$img" ../excluded_images/
            fi
        done

        rm -f "$keep_file"
        remaining=$(ls -1 *.tif 2>/dev/null | wc -l | tr -d ' ')
        echo "✅ Selected $NUM_TRAINING_IMAGES fields ($remaining files) for training"
        echo "   (Unselected files moved to excluded_images/ folder)"
    fi
fi

echo ""
echo "Training images:"
ls -1 *.tif | head -20
echo ""

# Choose default GUI image directory.
# Prefer merged 2-channel overlays (DAPI+signal) when available.
GUI_IMAGE_DIR="$RAW_DIR"
if [ -d "$RAW_DIR/merged" ] && ls "$RAW_DIR/merged"/*.tif 1> /dev/null 2>&1; then
    GUI_IMAGE_DIR="$RAW_DIR/merged"
fi

# Launch Cellpose GUI
echo ""
echo "📌 Launching Cellpose GUI..."
echo "   Your images are in: $GUI_IMAGE_DIR"
echo "   Instructions:"
echo "   1. In GUI, use File -> Open Image to load images from $GUI_IMAGE_DIR"
if [ "$GUI_IMAGE_DIR" = "$RAW_DIR/merged" ]; then
    echo "   2. Set 'chan to segment' = 1 (signal)"
    echo "   3. Set 'chan2 (optional)' = 0 (DAPI reference)"
    echo "   4. Draw/correct masks for 10-20 representative images"
    echo "   5. Save with File -> Save masks"
else
    echo "   2. Set channels to 'gray' or 'grayscale' in the left panel"
    echo "   3. Draw/correct masks for 10-20 representative images"
    echo "   4. Save with File -> Save masks"
fi
echo ""

# Launch GUI and let user manually load images
cd "$GUI_IMAGE_DIR"

# For macOS: unset any conflicting Qt variables and let Qt auto-detect plugins
unset QT_QPA_PLATFORM_PLUGIN_PATH
unset QT_PLUGIN_PATH

"$PYTHON_BIN" -m cellpose

# After GUI correction: Move masks to masks/ folder
echo ""
echo "📌 Please ensure all masks are saved in the GUI before continuing."
read -p "Press Enter once all masks have been saved..."

shopt -s nullglob
mask_files=( *_masks.tif *_cp_masks.tif merged/*_masks.tif merged/*_cp_masks.tif )

if [ ${#mask_files[@]} -gt 0 ]; then
    echo "Moving masks to $MASKS_DIR..."
    for m in "${mask_files[@]}"; do
        mv "$m" "$MASKS_DIR/"
    done
    echo "✅ Masks successfully moved to masks/ folder"
    echo "✅ Setup complete! Ready for training."
else
    echo "⚠️  No masks found. Save masks in the GUI and try again."
    echo "   Accepted names include '*_masks.tif' and '*_cp_masks.tif' in raw/ or raw/merged/."
    exit 1
fi




