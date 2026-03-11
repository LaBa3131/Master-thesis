# Easy Cellpose Training Workflow

This guide matches the current scripts in this repository.

## Paths Used by the Scripts

- Merged images: `/Users/larsbalmer/Documents/GitHub/data/merged`
- Auto-generated masks: `/Users/larsbalmer/Documents/GitHub/data/masks`
- Training subset images (optional): `/Users/larsbalmer/Documents/GitHub/data/training_subset`
- Trained models: `/Users/larsbalmer/Documents/GitHub/data/models`

## Step 1: Generate Initial Masks

From terminal:

```bash
cd ~/Documents/GitHub
bash segmentation/generate_masks.sh
```

What this does:

- Reads merged images from `data/merged`.
- Runs Cellpose (`cyto`, diameter `30`).
- Writes masks as `*_cp_masks.tif` into `data/masks`.

If you only want a quick subset pass first:

```bash
cd ~/Documents/GitHub
bash segmentation/generate_masks_subset.sh
```

## Step 2: Review and Correct Masks in ImageJ/Fiji

1. Open merged image(s) from `data/merged`.
2. Open matching mask(s) from `data/masks`.
3. Correct segmentation errors as needed.
4. Save corrected masks in `data/masks`.

Important for training compatibility:

- The training script currently looks for masks ending with `_masks.tif`.
- If your corrected files still end in `_cp_masks.tif`, save/rename corrected copies to `_masks.tif` before training.

## Step 3: Train a Custom Model

```bash
cd ~/Documents/GitHub
bash training/train_model.sh
```

The script trains from:

- Images: `data/merged`
- Masks: `data/masks` (expects `*_masks.tif`)

Model output is saved under:

- `data/models`

## Quick Troubleshooting

- No masks created:
  - Check merged images exist in `data/merged`.
  - Confirm the venv is available at `.venv`.
- Training says too few masks:
  - Ensure at least 10 corrected masks exist in `data/masks`.
  - Ensure corrected files use `_masks.tif` suffix.
