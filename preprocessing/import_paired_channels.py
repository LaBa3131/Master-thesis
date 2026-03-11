#!/usr/bin/env python3
"""Import paired ch00/ch01 TIFF files from multiple source folders into one RAW folder.

Why this script:
- Prevent filename collisions when aggregating files from many folders.
- Keep only correctly paired channel files.
- Add a source prefix so names stay unique and traceable.
"""

from pathlib import Path
import re
import shutil

# Edit these source folders as needed.
SOURCE_DIRS = [
    Path("/Volumes/Lars/Quantification/25.02.26"),
]

DEST_RAW_DIR = Path("/Users/larsbalmer/Documents/GitHub/data/raw")
RECURSIVE = True
COPY_FILES = True  # True=copy, False=move
DRY_RUN = False  # True=preview only, False=actually copy/move files

CHANNEL_RE = re.compile(r"^(.*)_ch([0-3])(.*)$", re.IGNORECASE)


def source_tag(path: Path) -> str:
    tag = re.sub(r"[^A-Za-z0-9]+", "_", path.name).strip("_")
    return tag or "src"


def pair_key(path: Path):
    m = CHANNEL_RE.match(path.stem)
    if not m:
        return None
    prefix, ch, suffix = m.groups()
    # key ignores channel but preserves replicate suffix
    return f"{prefix}__{suffix}"


def channel_info(path: Path):
    m = CHANNEL_RE.match(path.stem)
    if not m:
        return None
    prefix, ch, suffix = m.groups()
    return prefix, f"ch0{ch}", suffix


def iter_tifs(src: Path):
    if RECURSIVE:
        return src.rglob("*.tif")
    return src.glob("*.tif")


def unique_destination(path: Path) -> Path:
    if not path.exists():
        return path
    i = 2
    while True:
        candidate = path.with_name(f"{path.stem}__dup{i}{path.suffix}")
        if not candidate.exists():
            return candidate
        i += 1


def main():
    DEST_RAW_DIR.mkdir(parents=True, exist_ok=True)

    total_pairs = 0
    imported_files = 0

    for src in SOURCE_DIRS:
        if not src.exists():
            print(f"Skip missing source: {src}")
            continue

        files = sorted(iter_tifs(src))
        by_key = {}
        for f in files:
            key = pair_key(f)
            if key is None:
                continue
            by_key.setdefault(key, {})
            info = channel_info(f)
            if info is None:
                continue
            _, ch, _ = info
            by_key[key][ch] = f

        tag = source_tag(src)
        src_pairs = 0
        for key, channels in by_key.items():
            if "ch00" not in channels or "ch01" not in channels:
                continue

            for ch in ("ch00", "ch01"):
                f = channels[ch]
                info = channel_info(f)
                if info is None:
                    continue
                prefix, _, suffix = info
                suffix_part = suffix if suffix else ""
                out_name = f"{tag}__{prefix}_{ch}{suffix_part}.tif"
                out_path = unique_destination(DEST_RAW_DIR / out_name)
                
                if DRY_RUN:
                    print(f"  [DRY-RUN] would copy: {f.name} -> {out_path.name}")
                else:
                    if COPY_FILES:
                        shutil.copy2(f, out_path)
                    else:
                        shutil.move(f, out_path)
                imported_files += 1

            src_pairs += 1

        total_pairs += src_pairs
        print(f"{src}: imported {src_pairs} complete pairs")

    print()
    mode_str = "DRY-RUN (no files copied)" if DRY_RUN else "COMPLETED"
    print(f"{mode_str}. Found {total_pairs} pairs ({imported_files} files) across all sources.")
    if not DRY_RUN:
        print(f"Imported into: {DEST_RAW_DIR}")
        print("Next: run merge_channels.py to create merged overlays.")
    else:
        print(f"Set DRY_RUN = False to actually import files into {DEST_RAW_DIR}")


if __name__ == "__main__":
    main()
