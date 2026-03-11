// 1- Scale the file : scaling size of pixels in real life
// 2- Subtract the background
// 3- Threshold the image
// 4- Define measurements
// 5- Measure intensity

// tidy up screen
Tstart = getTime();
if (nImages > 0) run("Close All");
if (isOpen("Results")) { selectWindow("Results"); close("Results"); }
print("\\Clear");
roiManager("reset");
run("Options...", "iterations=1 count=1 black edm=32-bit");

// helper: keep only tif/tiff
function filterImages(list) {
    good = newArray();
    for (j = 0; j < list.length; j++) {
        name = list[j];
        if (endsWith(name, ".tif") || endsWith(name, ".tiff")) good = Array.concat(good, name);
    }
    return good;
}

// Helper function to check if array contains value
function arrayContains(arr, value) {
    for (k = 0; k < arr.length; k++) {
        if (arr[k] == value) return true;
    }
    return false;
}

// Helper function to extract channel tag like "ch00" from filename
function extractChannelTag(filename) {
    for (p = 0; p < filename.length - 3; p++) {
        if (substring(filename, p, p + 2) == "ch") {
            d1 = substring(filename, p + 2, p + 3);
            d2 = substring(filename, p + 3, p + 4);
            if (d1 >= "0" && d1 <= "9" && d2 >= "0" && d2 <= "9") {
                return "ch" + d1 + d2;
            }
        }
    }
    return "";
}

// file opening
openfolder = getDirectory("Choose your image folder");

// Turn off batch mode for preview/dialogs, we'll enable it for processing
setBatchMode(0);

// Create output folder for validation images
output_folder = openfolder + "Validation_Overlays/";
File.makeDirectory(output_folder);

allImages = filterImages(getFileList(openfolder));

// Get channel numbers from user
channel_options = newArray();
for (i = 0; i < allImages.length; i++) {
    tag = extractChannelTag(allImages[i]);
    if (tag != "" && !arrayContains(channel_options, tag)) {
        channel_options = Array.concat(channel_options, tag);
    }
}
Array.sort(channel_options);
use_channel_choices = (channel_options.length > 0);

Dialog.create("Channel Assignment");
if (use_channel_choices) {
    Dialog.addChoice("Channel of interest:", channel_options, channel_options[0]);
    Dialog.addChoice("DAPI channel:", channel_options, channel_options[0]);
    Dialog.addChoice("Outline channel (phalloidin):", channel_options, channel_options[0]);
} else {
    Dialog.addString("Channel of interest ('ch02' or 'ch03'):", "");
    Dialog.addString("DAPI channel (e.g., 'ch00', 'ch01'):", "ch00");
    Dialog.addString("Outline channel (phalloidin) (e.g., 'ch00', 'ch01'):", "ch01");
}
Dialog.addChoice("Target protein:", newArray("Amyloid", "ER Receptor"));
Dialog.show();

if (use_channel_choices) {
    channel_pattern = Dialog.getChoice();
    dapi_pattern = Dialog.getChoice();
    outline_pattern = Dialog.getChoice();
} else {
    channel_pattern = Dialog.getString();
    dapi_pattern = Dialog.getString();
    outline_pattern = Dialog.getString();
}
target_protein = Dialog.getChoice();

// Set thresholding parameters
// NOTE: Thresholding is applied ONLY for morphological analysis and % area
// Intensity measurements (Mean, IntDen) are performed on background-corrected raw images
if (target_protein == "Amyloid") {
    channel_bg = 800;
    dapi_bg = 300;
} else {
    // ER Receptor / GPER
    channel_bg = 1000;
    dapi_bg = 300;
}

// Outline ROI creation uses stable method (Otsu) - NOT user selectable
outline_threshold_method = "Otsu";
outline_bg = 500;

// Channel analysis uses Triangle for morphology/% area only
morphology_threshold_method = "Triangle";

// Create associative arrays to group images by Image ID
channel_images = newArray();
dapi_images = newArray();
outline_images = newArray();
image_ids = newArray();

// Helper function to extract Image ID from filename
function extractImageID(filename) {
    // Looks for "Image XX" pattern in filename
    start = indexOf(filename, "Image ");
    if (start >= 0) {
        start = start + 6; // length of "Image "
        end = start;
        while (end < filename.length) {
            char = substring(filename, end, end+1);
            if (char == "0" || char == "1" || char == "2" || char == "3" || char == "4" || char == "5" || char == "6" || char == "7" || char == "8" || char == "9") {
                end++;
            } else {
                break;
            }
        }
        if (end > start) {
            return substring(filename, start, end);
        }
    }
    return "";
}

// Sort images by channel and image ID
unique_ids = newArray();
for (i = 0; i < allImages.length; i++) {
    filename = allImages[i];
    imageID = extractImageID(filename);
    
    if (indexOf(filename, channel_pattern) >= 0) {
        channel_images = Array.concat(channel_images, filename);
        // Add to unique IDs list if not already there
        if (imageID != "" && !arrayContains(unique_ids, imageID)) {
            unique_ids = Array.concat(unique_ids, imageID);
        }
    } else if (indexOf(filename, dapi_pattern) >= 0) {
        dapi_images = Array.concat(dapi_images, filename);
    } else if (indexOf(filename, outline_pattern) >= 0) {
        outline_images = Array.concat(outline_images, filename);
    }
}

print("Number of channel files found (" + channel_pattern + "):", channel_images.length);
print("Number of DAPI files found (" + dapi_pattern + "):", dapi_images.length);
print("Number of outline files found (" + outline_pattern + "):", outline_images.length);

// Validate equal counts
if (channel_images.length != dapi_images.length || channel_images.length != outline_images.length) {
    exit("Error: Different numbers of files found for each channel!");
}

// Convert string IDs to numbers for proper numeric sorting
unique_ids_numeric = newArray(unique_ids.length);
for (i = 0; i < unique_ids.length; i++) {
    unique_ids_numeric[i] = parseInt(unique_ids[i]);
}
Array.sort(unique_ids_numeric);

// Convert back to strings for matching
unique_ids_sorted = newArray(unique_ids_numeric.length);
for (i = 0; i < unique_ids_numeric.length; i++) {
    unique_ids_sorted[i] = "" + unique_ids_numeric[i];
}
unique_ids = unique_ids_sorted;

print("Processing " + unique_ids.length + " unique images in order: " + String.join(unique_ids, ", "));

// PREVIEW MODE: Show outline detection on first image
print("Analysis Parameters:");
print("  Outline threshold: " + outline_threshold_method);
print("  Morphology threshold: " + morphology_threshold_method);
print("  Target protein: " + target_protein);

// Find first outline file for preview
preview_outline = "";
for (i = 0; i < outline_images.length; i++) {
    if (outline_images.length > 0) {
        preview_outline = outline_images[0];
        break;
    }
}

if (preview_outline != "") {
    print("Opening preview of cell border detection...");
    open(openfolder + preview_outline);
    run("Duplicate...", "title=PreviewOriginal");
    selectWindow(preview_outline);
    run("Subtract Background...", "rolling=" + outline_bg);
    setAutoThreshold(outline_threshold_method + " dark");
    run("Convert to Mask");
    run("Fill Holes");
    run("Create Selection");
    
    // Show overlay on original image
    selectWindow("PreviewOriginal");
    run("Restore Selection");
    run("RGB Color");
    setColor(255, 0, 0);
    Roi.setStrokeWidth(2);
    run("Draw", "slice");
    run("Select None");
    
    waitForUser("Preview Cell Borders", "Check if cell borders are correctly detected.\nRed outline = detected cell boundary (with holes filled)\nClick OK to continue processing all images.");
    close("*");
}

// Enable batch mode for faster processing
setBatchMode(1);

// Process images in matched groups
for (i = 0; i < unique_ids.length; i++) {
    
    // Get the image ID
    imageID = unique_ids[i];
    
    // Find matching files
    outline_file = "";
    channel_file = "";
    dapi_file = "";
    
    for (j = 0; j < outline_images.length; j++) {
        if (indexOf(outline_images[j], "Image " + imageID + "_") >= 0) {
            outline_file = outline_images[j];
            break;
        }
    }
    
    for (j = 0; j < channel_images.length; j++) {
        if (indexOf(channel_images[j], "Image " + imageID + "_") >= 0) {
            channel_file = channel_images[j];
            break;
        }
    }
    
    for (j = 0; j < dapi_images.length; j++) {
        if (indexOf(dapi_images[j], "Image " + imageID + "_") >= 0) {
            dapi_file = dapi_images[j];
            break;
        }
    }
    
    // Only process if all three files were found
    if (outline_file != "" && channel_file != "" && dapi_file != "") {
        print("Processing Image " + imageID + "...");
        
        // DAPI FIRST - to get normalization factor and count nuclei before measuring channel
        open(openfolder + dapi_file);
        if (nImages == 0) exit("Could not open DAPI: " + dapi_file);
        run("Subtract Background...", "rolling=" + dapi_bg);
        setOption("ScaleConversions", true);
        run("Set Scale...", "distance=1 known=0.325 unit=um");
        
        // Get mean intensity of DAPI for normalization
        getRawStatistics(nPixels, mean, min, max, std, histogram);
        dapi_mean_intensity = mean;
        
        // Count nuclei - save current results, count, then restore
        if (isOpen("Results")) {
            IJ.renameResults("Results", "Temp_Results");
        }
        setAutoThreshold("Otsu dark");
        run("Analyze Particles...", "size=15-Infinity circularity=0.20-1.00 show=Nothing");
        cell_count = nResults;
        if (isOpen("Results")) {
            selectWindow("Results");
            run("Close");
        }
        if (isOpen("Temp_Results")) {
            IJ.renameResults("Temp_Results", "Results");
        }
        
        close(); // Close the DAPI image
        
        // outline - create stable ROI using Otsu threshold
        open(openfolder + outline_file);
    outline_image = getImageID();
    if (nImages == 0) exit("Could not open outline: " + outline_file);
    run("Subtract Background...", "rolling=" + outline_bg);
    setAutoThreshold(outline_threshold_method + " dark");
    run("Convert to Mask");
    run("Fill Holes");
    run("Create Selection");
    run("ROI Manager...");
    roiManager("Add");
    selectImage(outline_image);
    close();

    // channel of interest - MEASURE RAW INTENSITY (no thresholding for IntDen)
    open(openfolder + channel_file);
    channel_image = getImageID();
    if (nImages == 0) exit("Could not open channel: " + channel_file);
    run("16-bit");
    run("Subtract Background...", "rolling=" + channel_bg);
    setOption("ScaleConversions", true);
    run("Set Scale...", "distance=1 known=0.325 unit=um");
    
    // Step 1: Measure raw intensity (Mean and IntDen) within outline ROI
    selectImage(channel_image);
    roiManager("Select", 0);
    run("Set Measurements...", "area mean integrated perimeter shape limit display redirect=None decimal=2");
    run("Measure");
    
    // Get the row we just created
    main_row = nResults - 1;
    
    // Get outline ROI area from the measurement we just made (it's already there)
    outline_roi_area = getResult("Area", main_row);
    
    // Step 2: Create thresholded binary mask to identify receptor-positive pixels
    selectImage(channel_image);
    run("Duplicate...", "title=Threshold_mask_" + imageID);
    setAutoThreshold(morphology_threshold_method + " dark");
    run("Convert to Mask");
    
    // Step 3: Measure white pixel area within outline ROI (= receptor-positive area)
    roiManager("Select", 0);
    getRawStatistics(nPixels, mean);
    // In a binary image, mean = fraction of white pixels (255) / 255
    // So white pixel fraction = mean / 255
    // White pixel area = total pixels × white fraction × pixel area
    List.setMeasurements;
    pixel_width = List.getValue("Width");
    pixel_height = List.getValue("Height");
    white_fraction = mean / 255;
    thresholded_area = outline_roi_area * white_fraction;
    
    // Step 4: Calculate true %Area
    percent_area = (thresholded_area / outline_roi_area) * 100;
    
    // Store %Area in the original measurement row
    setResult("Percent_Area", main_row, percent_area);
    
    // Clean up mask image
    selectWindow("Threshold_mask_" + imageID);
    close();
    
    // Log analysis parameters to results
    if (nResults > 0) {
        row = nResults - 1;
        setResult("Outline_Threshold", row, outline_threshold_method);
        setResult("Morphology_Threshold", row, morphology_threshold_method);
        setResult("Target_Protein", row, target_protein);
    }    
    // Extract and calculate morphological parameters from thresholded image
    if (nResults > 0) {
        row = nResults - 1;
        
        // Add Image ID and cell count to results
        setResult("Image_ID", row, imageID);
        setResult("Cell_Count", row, cell_count);
        
        // Get intensity measurements (already measured from raw image above)
        channel_mean = getResult("Mean", row);
        channel_integrated = getResult("IntDen", row);
        normalized_mean = channel_mean / dapi_mean_intensity;
        normalized_integrated = channel_integrated / dapi_mean_intensity;
        
        setResult("Channel_mean_normalized", row, normalized_mean);
        setResult("Channel_IntDen_normalized", row, normalized_integrated);
        
        // Calculate per-cell measurements
        if (cell_count > 0) {
            setResult("Mean_per_cell", row, channel_mean / cell_count);
            setResult("IntDen_per_cell", row, channel_integrated / cell_count);
        }
        
        // Get morphological measurements from raw image (before thresholding)
        circularity = getResult("Circ.", row);
        area = getResult("Area", row);
        perimeter = getResult("Perim.", row);
        aspect_ratio = getResult("AR", row);
        solidity = getResult("Solidity", row);
        std_dev = getResult("StdDev", row);
        
        // Calculate form factor (measure of cell complexity)
        // Form Factor = 4π * Area / Perimeter²
        // Value closer to 1 = more circular, lower = more branched/complex
        if (perimeter > 0) {
            form_factor = (4 * PI * area) / (perimeter * perimeter);
            setResult("Form_Factor", row, form_factor);
        }
    }
    
    // Create overlay for validation
    selectImage(1);
    run("Copy");
    newImage("Overlay_" + imageID, "RGB", getWidth(), getHeight(), 1);
    run("Paste");
    roiManager("Select", 0);
    setColor(255, 0, 0);
    run("Draw", "slice");
    saveAs("Tiff", output_folder + "Overlay_Image_" + imageID + ".tif");
    close();
    
    // Close DAPI processing (already closed above, this is just cleanup)
    // Already removed - DAPI was processed and closed at beginning

    updateResults();
    close("*");
    roiManager("reset");
    }
}

roiManager("reset");
close("*");
selectWindow("Results");
saveAs("text");
