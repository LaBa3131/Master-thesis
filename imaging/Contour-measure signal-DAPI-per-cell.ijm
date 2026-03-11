/*
 * ============================================================================
 * ASTROCYTE SINGLE-CELL ANALYSIS MACRO
 * ============================================================================
 * 
 * PURPOSE:
 *   Segments individual astrocytes from phalloidin staining and measures
 *   target protein (GPER/ER Receptor or Amyloid) intensity with proper
 *   background correction and size-normalized metrics
 *
 * OUTPUT:
 *   One row per cell with scientifically sound measurements:
 *   - Mean_intensity_BG_corrected: Background-corrected mean fluorescence
 *   - Cell_Area_um2: Cell size (for reference)
 *   - Total_Signal_BG_corrected: Integrated density
 *   - Image_ID, Cell_ID, Target_Protein: Identifiers
 *
 * KEY FEATURES:
 *   - Per-image background measurement (user-defined ROI)
 *   - Size filtering: prevents fragments and merged cells
 *   - Background-corrected intensity (camera offset removed)
 *   - Size-independent metrics (no IntDen inflation from large cells)
 *   - Validation overlays for quality control
 *
 * WORKFLOW:
 *   1. User selects image folder and assigns channels
 *   2. User draws background ROI to measure camera offset
 *   3. Preview segmentation on first image for QA
 *   4. Batch process all images:
 *      a) Segment cells from phalloidin (outline channel)
 *      b) Measure intensity in each cell
 *      c) Apply background correction
 *      d) Create validation overlay
 * ============================================================================
 */

// ============================================================================
// SETUP & INITIALIZATION
// ============================================================================

Tstart = getTime();

// Close any open images and results
if (nImages > 0) run("Close All");
if (isOpen("Results")) { selectWindow("Results"); close("Results"); }
print("\\Clear");
roiManager("reset");

// Set ImageJ processing options
run("Options...", "iterations=1 count=1 black edm=32-bit");

// ============================================================================
// HELPER FUNCTIONS
// ============================================================================

// Keep only .tif/.tiff files from file list
function filterImages(list) {
    good = newArray();
    for (j = 0; j < list.length; j++) {
        if (endsWith(list[j], ".tif") || endsWith(list[j], ".tiff"))
            good = Array.concat(good, list[j]);
    }
    return good;
}

// Extract numeric Image ID from filename (e.g., "Image 10_ch00.tif" → "10")
function extractImageID(filename) {
    start = indexOf(filename, "Image ");
    if (start >= 0) {
        start = start + 6;
        end = start;
        while (end < filename.length) {
            char = substring(filename, end, end+1);
            if (char >= "0" && char <= "9") end++;
            else break;
        }
        if (end > start) return substring(filename, start, end);
    }
    return "";
}

// Check if value exists in array
function arrayContains(arr, value) {
    for (k = 0; k < arr.length; k++)
        if (arr[k] == value) return true;
    return false;
}

// ============================================================================
// USER INPUT: FOLDER & CHANNEL ASSIGNMENT
// ============================================================================

openfolder = getDirectory("Choose your image folder");
setBatchMode(0); // Turn off batch mode for dialogs

// Create output folder for validation overlays
output_folder = openfolder + "Validation_Overlays_PerCell" + File.separator;
if (!File.exists(output_folder)) {
    File.makeDirectory(output_folder);
}
print("Output folder: " + output_folder);

// Dialog: Ask user which channels contain what
Dialog.create("Channel Assignment & Background");
Dialog.addString("Channel of interest ('ch02' or 'ch03'):", "ch01");
Dialog.addString("DAPI channel (e.g., 'ch00', 'ch01'):", "ch03");
Dialog.addString("Outline channel - phalloidin (e.g., 'ch00', 'ch01'):", "ch02");
Dialog.addChoice("Target protein:", newArray("Amyloid", "ER Receptor"));
Dialog.addString("Python executable (Cellpose env):", "/Library/Frameworks/Python.framework/Versions/3.12/bin/python3");
Dialog.addString("Cellpose runner script path:", "/Users/larsbalmer/Documents/GitHub/cellpose_segment.py");
Dialog.addString("Cellpose model:", "cyto");
Dialog.addString("Cellpose diameter (0=auto, try 40-50):", "45");
Dialog.addString("Minimum ROI size (pixels²) to exclude fragments:", "300");
Dialog.addMessage("\n--- Background Measurement ---");
Dialog.addCheckbox("Measure background from ROI drawn on first image?", true);
Dialog.addCheckbox("Show Cellpose overlay preview for first image?", true);
Dialog.show();

channel_pattern = Dialog.getString();
dapi_pattern = Dialog.getString();
outline_pattern = Dialog.getString();
target_protein = Dialog.getChoice();
python_executable = Dialog.getString();
cellpose_script = Dialog.getString();
cellpose_model = Dialog.getString();
cellpose_diameter = parseFloat(Dialog.getString());
min_roi_size = parseFloat(Dialog.getString());
measure_bg_roi = Dialog.getCheckbox();
show_cellpose_preview = Dialog.getCheckbox();

// Validate Cellpose runner script exists before processing
if (!File.exists(cellpose_script)) {
    exit("Cellpose script not found: " + cellpose_script + "\nMake sure the path is correct in the dialog.");
}

// ============================================================================
// SEGMENTATION PARAMETERS
// ============================================================================

// Background subtraction rolling ball radius (pixels)
outline_bg = 25;  // Lower value preserves finer protrusions
dapi_bg = 300;

// Set channel background based on target protein
if (target_protein == "Amyloid") {
    channel_bg = 800;
} else {
    channel_bg = 1000;
}

// Cell size filtering (pixels²) - exclude fragments and merged cells
min_cell_size = 200;  // Capture cells with thin protrusions
max_cell_size = 15000;  // Increased to accommodate cells with extensive processes

// Thresholding method for cell segmentation (Triangle works well for dim cells)
outline_threshold_method = "Triangle";

// Thresholding method for protein signal within cells
morphology_threshold_method = "Triangle";

// ============================================================================
// FILE ORGANIZATION: SORT BY CHANNEL
// ============================================================================

allImages = filterImages(getFileList(openfolder));

// Arrays to hold filenames for each channel
channel_images = newArray();
dapi_images = newArray();
outline_images = newArray();
unique_ids = newArray();

// Categorize files by channel pattern
for (i = 0; i < allImages.length; i++) {
    filename = allImages[i];
    imageID = extractImageID(filename);
    
    if (indexOf(filename, channel_pattern) >= 0) {
        channel_images = Array.concat(channel_images, filename);
        if (imageID != "" && !arrayContains(unique_ids, imageID))
            unique_ids = Array.concat(unique_ids, imageID);
    } else if (indexOf(filename, dapi_pattern) >= 0) {
        dapi_images = Array.concat(dapi_images, filename);
    } else if (indexOf(filename, outline_pattern) >= 0) {
        outline_images = Array.concat(outline_images, filename);
    }
}

// Verify we found the same number of each channel
print("Files found - Target: " + channel_images.length + 
      " | DAPI: " + dapi_images.length + 
      " | Outline: " + outline_images.length);

if (channel_images.length != dapi_images.length || 
    channel_images.length != outline_images.length) {
    exit("Error: Mismatched number of files per channel!");
}

// Sort image IDs numerically
unique_ids_numeric = newArray(unique_ids.length);
for (i = 0; i < unique_ids.length; i++)
    unique_ids_numeric[i] = parseInt(unique_ids[i]);
Array.sort(unique_ids_numeric);

unique_ids = newArray(unique_ids_numeric.length);
for (i = 0; i < unique_ids_numeric.length; i++)
    unique_ids[i] = "" + unique_ids_numeric[i];

print("Processing " + unique_ids.length + " unique images");
print("Output: ONE ROW PER CELL\n");
print("Threshold pre-preview disabled; Cellpose overlays will be generated directly.");

// ============================================================================
// BACKGROUND MEASUREMENT (Optional)
// ============================================================================

bg_intensity = 0;

if (measure_bg_roi && channel_images.length > 0) {
    print("Opening first channel image for background measurement...");
    open(openfolder + channel_images[0]);
    // CRITICAL: Measure background on RAW image BEFORE any processing
    run("Set Scale...", "distance=1 known=0.325 unit=um");
    
    waitForUser("Background Measurement",
                "Draw a small ROI in a cell-free background area.\n" +
                "Measure on RAW unprocessed image.\n" +
                "Then click OK to measure background intensity.");
    
    if (selectionType() != -1) {
        getRawStatistics(nPixels, mean, min, max, std, histogram);
        bg_intensity = mean;
        print("Background intensity measured (raw): " + bg_intensity);
    } else {
        print("Warning: No ROI drawn. Background correction will be skipped.");
        bg_intensity = 0;
    }
    
    close();
    setBatchMode(1);
} else {
    setBatchMode(1);
    print("Background correction disabled.");
}

// ============================================================================
// BATCH PROCESSING: ANALYZE ALL IMAGES
// ============================================================================

setBatchMode(1); // Enable batch mode for speed
print("Starting batch processing with Cellpose model: " + cellpose_model);

// Temporary directory for per-image Cellpose I/O
// Use system temp to avoid write issues on mounted image folders.
cellpose_temp_dir = getDirectory("temp");
if (cellpose_temp_dir == "" || startsWith(cellpose_temp_dir, "null")) {
    cellpose_temp_dir = openfolder;
}
print("Cellpose temp directory: " + cellpose_temp_dir);

for (i = 0; i < unique_ids.length; i++) {
    imageID = unique_ids[i];
    
    // Find matching files for this image ID
    outline_file = "";
    channel_file = "";
    dapi_file = "";
    
    for (j = 0; j < outline_images.length; j++)
        if (indexOf(outline_images[j], "Image " + imageID + "_") >= 0) {
            outline_file = outline_images[j];
            break;
        }
    
    for (j = 0; j < channel_images.length; j++)
        if (indexOf(channel_images[j], "Image " + imageID + "_") >= 0) {
            channel_file = channel_images[j];
            break;
        }
    
    for (j = 0; j < dapi_images.length; j++)
        if (indexOf(dapi_images[j], "Image " + imageID + "_") >= 0) {
            dapi_file = dapi_images[j];
            break;
        }
    
    if (outline_file == "" || channel_file == "" || dapi_file == "")
        continue;
    
    print("Image " + imageID + ": Processing...");
    
    // ========== STEP 1: DAPI Normalization Factor ==========
    // Measure whole-image DAPI intensity for normalization
    
    open(openfolder + dapi_file);
    run("Subtract Background...", "rolling=" + dapi_bg);
    setOption("ScaleConversions", true);
    run("Set Scale...", "distance=1 known=0.325 unit=um");
    getRawStatistics(nPixels, mean, min, max, std, histogram);
    dapi_mean_intensity = mean;
    close();
    
    // ========== STEP 2: CELL SEGMENTATION ==========
    // Segment individual astrocytes using Cellpose (deep learning)
    
    open(openfolder + outline_file);
    outline_image = getImageID();
    
    // Preprocess: mild smoothing to preserve membrane protrusions
    run("Median...", "radius=2");
    run("Enhance Contrast", "saturated=0.35");
    
    // Save preprocessed file for Cellpose
    temp_file = cellpose_temp_dir + "Image_" + imageID + "_cellpose_input.tif";
    saveAs("Tiff", temp_file);
    close();
    
    // Call Cellpose via Python script with explicit input/output paths
    cellpose_output = cellpose_temp_dir + "Image_" + imageID + "_cellpose_mask.tif";
    diameter_arg = "";
    if (cellpose_diameter > 0) {
        diameter_arg = " --diameter " + cellpose_diameter;
    }
    cellpose_cmd = python_executable + " " + cellpose_script + " --input " + temp_file + " --output " + cellpose_output + " --model " + cellpose_model + diameter_arg;
    print("Running Cellpose segmentation (diameter=" + cellpose_diameter + ")...");
    print("Command: " + cellpose_cmd);
    exec(cellpose_cmd);
    
    // Load the Cellpose output mask
    if (File.exists(cellpose_output)) {
        open(cellpose_output);
        label_image = getImageID();
        
        // Convert label image to ROIs using built-in ImageJ commands (no plugins required)
        selectImage(label_image);
        run("16-bit");
        getStatistics(area, mean, min, max);
        
        // Clear ROI Manager before adding new ROIs
        roiManager("reset");
        
        // For each label value (cell), create an ROI and filter by size to reject fragments
        for (label_val = 1; label_val <= max; label_val++) {
            selectImage(label_image);
            setThreshold(label_val, label_val);
            run("Create Selection");
            if (selectionType() != -1) {
                // Get selection bounds to estimate area
                getSelectionBounds(x, y, w, h);
                roi_area_estimate = w * h;
                // Only keep ROIs above minimum size threshold
                if (roi_area_estimate >= min_roi_size) {
                    roiManager("Add");
                }
            }
        }
        
        num_cells = roiManager("count");
        print("  Cellpose found " + num_cells + " cells");
        
        close();
        
        // Clean up temp files
        File.delete(temp_file);
        if (File.exists(cellpose_output)) File.delete(cellpose_output);
    } else {
        print("  Error: Cellpose output not found");
        print("  Make sure Cellpose is installed and Python path is correct");
        num_cells = 0;
    }
    
    if (num_cells == 0) {
        print("  Warning: No cells detected");
        continue;
    }
    
    // ========== STEP 3: INTENSITY MEASUREMENT ==========
    // Measure target protein intensity in each detected cell
    
    open(openfolder + channel_file);
    channel_image = getImageID();
    run("16-bit");
    // NO rolling ball subtraction here - only numeric background correction
    setOption("ScaleConversions", true);
    run("Set Scale...", "distance=1 known=0.325 unit=um");
    
    // Process each cell
    for (cell_idx = 0; cell_idx < num_cells; cell_idx++) {
        selectImage(channel_image);
        roiManager("Select", cell_idx);
        
        // Measure raw intensity in cell ROI
        run("Set Measurements...", "area mean integrated display redirect=None decimal=2");
        run("Measure");
        row = nResults - 1;
        
        // ========== STORE RESULTS ==========
        cell_area = getResult("Area", row);
        channel_mean = getResult("Mean", row);
        channel_integrated = getResult("IntDen", row);
        
        // Background correction: subtract camera offset
        mean_intensity_corrected = channel_mean - bg_intensity;
        
        // CRITICAL: Keep cells even with low signal for complete analysis
        // User can filter by signal intensity in post-processing if needed
        // Only skip cells with negative corrected intensity (artifacts)
        if (mean_intensity_corrected < 0) {
            mean_intensity_corrected = 0;  // Set to zero instead of skipping
        }
        
        // ========== CALCULATE PERCENT CLUSTERING ==========
        // Measure what % of cell shows signal above threshold (punctate distribution)
        selectImage(channel_image);
        roiManager("Select", cell_idx);
        run("Duplicate...", "title=Cell_" + cell_idx + "_mask");
        setAutoThreshold(morphology_threshold_method + " dark");
        run("Convert to Mask");
        
        // Measure fraction of white pixels in binary mask
        selectWindow("Cell_" + cell_idx + "_mask");
        roiManager("Select", cell_idx);
        getRawStatistics(nPixels, mean_mask);
        // Binary mask: mean_mask = (white_pixels * 255) / total_pixels
        // So: fraction_white = mean_mask / 255
        percent_clustering = (mean_mask / 255) * 100;
        
        close();
        
        // Store identifiers
        setResult("Image_ID", row, imageID);
        setResult("Cell_ID", row, cell_idx + 1);
        setResult("Target_Protein", row, target_protein);
        
        // Store scientifically sound metrics
        setResult("Mean_intensity_BG_corrected", row, mean_intensity_corrected);
        setResult("Cell_Area_um2", row, cell_area);
        setResult("Total_Signal_BG_corrected", row, (channel_integrated - (cell_area * bg_intensity)));
        setResult("Percent_Clustering", row, percent_clustering);  // % of cell showing punctate signal
        
        // DAPI-normalized intensity (primary metric for cross-experiment comparison)
        if (dapi_mean_intensity > 0) {
            setResult("Mean_DAPI_normalized", row, mean_intensity_corrected / dapi_mean_intensity);
        } else {
            setResult("Mean_DAPI_normalized", row, 0);  // Fallback if DAPI measurement failed
        }
        
        updateResults();
    }
    
    // ========== STEP 4: CREATE VALIDATION OVERLAY ==========
    // Display overlay with yellow outlines around cells
    open(openfolder + outline_file);
    
    // Convert to RGB so yellow lines will be visible
    if (bitDepth() != 24) {
        run("RGB Color");
    }
    
    run("Enhance Contrast", "saturated=0.35");
    
    // Prepare overlay
    run("Overlay Options...", "stroke=yellow width=3 fill=none");
    
    // Draw each detected cell ROI
    for (cell_idx = 0; cell_idx < num_cells; cell_idx++) {
        roiManager("Select", cell_idx);
        Overlay.addSelection;
    }
    
    // Draw cell numbers
    setFont("SansSerif", 16, "bold");
    setColor(255, 255, 0);  // Yellow
    for (cell_idx = 0; cell_idx < num_cells; cell_idx++) {
        roiManager("Select", cell_idx);
        getSelectionBounds(x, y, w, h);
        drawString("" + (cell_idx+1), x + w/2, y + h/2);
    }

    // Save validation overlay to Desktop (avoids mounted drive write issues)
    desktop_folder = getDirectory("home") + "Desktop/Cellpose_Overlays/";
    if (!File.exists(desktop_folder)) {
        File.makeDirectory(desktop_folder);
    }
    saveAs("PNG", desktop_folder + "Image_" + imageID + "_cellpose_overlay.png");
    
    // Optional interactive preview: only first image, based on user setting
    if (show_cellpose_preview && i == 0) {
        setBatchMode(0);
        waitForUser("Cellpose Preview", "Image " + imageID + ": " + num_cells + " cells detected (yellow outlines).\nOverlay also saved to Validation_Overlays_PerCell.\nClick OK to continue batch.");
        setBatchMode(1);
    }
    
    // Close the overlay display and clean up
    close();
    
    selectImage(channel_image);
    close();
    roiManager("reset");
}

// ============================================================================
// FINALIZE & SAVE RESULTS
// ============================================================================

roiManager("reset");
close("*");

selectWindow("Results");
saveAs("text");

Tend = getTime();
elapsed = (Tend - Tstart) / 1000;

print("\n=== ANALYSIS COMPLETE ===");
print("Total cells analyzed: " + nResults);
print("Time elapsed: " + elapsed + " seconds");
print("\n=== OUTPUT METRICS ===");
print("Mean_DAPI_normalized: PRIMARY METRIC for cross-experiment comparison");
print("  → Background-corrected mean intensity normalized to DAPI");
print("  → Use this for comparing across different timepoints/experiments");
print("Mean_intensity_BG_corrected: Background-corrected mean fluorescence (raw)");
print("  → For within-experiment comparisons if needed");
print("Percent_Clustering: % of cell area showing punctate signal above threshold");
print("  → Indicates GPER clustering/distribution pattern");
print("Cell_Area_um2: Cell size in square micrometers");
print("Total_Signal_BG_corrected: Integrated density corrected for background");
print("\nRecommended for your analysis:");
print("  - Cross-experiment comparison: Mean_DAPI_normalized (DEFAULT)");
print("  - Clustering analysis: Percent_Clustering");
print("  - Within-experiment only: Mean_intensity_BG_corrected");
