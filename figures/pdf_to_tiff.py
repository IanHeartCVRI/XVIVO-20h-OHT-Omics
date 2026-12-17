# ============================================================
# MULTIPLE PDF → INDIVIDUAL TIFF CONVERTER
# 1200 DPI | LOSSLESS LZW | GOOGLE COLAB
# ============================================================

!pip -q install pymupdf pillow pandas

import fitz
import io
import os
import gc
import re
import zipfile
import pandas as pd

from pathlib import Path
from PIL import Image
from google.colab import files

# ============================================================
# SETTINGS
# ============================================================

DPI = 1200

TIFF_COMPRESSION = "tiff_lzw"

OUTPUT_DIR = Path("TIFF_1200DPI")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

ZIP_NAME = "All_Figures_1200DPI_TIFF.zip"

# Safety limit: large poster-sized PDFs can require many GB
# of RAM when rendered at 1200 DPI.
MAX_PIXELS = 350_000_000

# ============================================================
# UPLOAD MULTIPLE PDF FILES
# ============================================================

print("=" * 65)
print("1200 DPI PDF → TIFF CONVERTER")
print("=" * 65)

print("\nUpload one or more PDF files.")
print("You can select multiple files simultaneously.\n")

uploaded = files.upload()

pdf_files = [
    filename
    for filename in uploaded.keys()
    if filename.lower().endswith(".pdf")
]

if not pdf_files:
    raise ValueError("No PDF files were uploaded.")

print(f"\nDetected {len(pdf_files)} PDF files.")

# ============================================================
# HELPER FUNCTIONS
# ============================================================

def safe_filename(name):
    """
    Remove characters that may cause filename problems.
    """
    name = re.sub(r'[<>:"/\\|?*]', "_", name)
    name = name.strip().strip(".")
    return name or "Untitled"


def unique_folder(base_dir, folder_name):
    """
    Avoid overwriting output from similarly named PDFs.
    """
    candidate = base_dir / folder_name
    counter = 2

    while candidate.exists():
        candidate = base_dir / f"{folder_name}_{counter}"
        counter += 1

    candidate.mkdir(parents=True)

    return candidate


# ============================================================
# CONVERT PDF FILES
# ============================================================

conversion_report = []

total_pages = 0
converted_pages = 0
skipped_pages = 0

for pdf_index, pdf_filename in enumerate(pdf_files, start=1):

    print("\n" + "=" * 65)
    print(
        f"Processing PDF {pdf_index}/{len(pdf_files)}: "
        f"{pdf_filename}"
    )
    print("=" * 65)

    pdf_path = Path(pdf_filename)

    folder_name = safe_filename(pdf_path.stem)

    pdf_output_dir = unique_folder(
        OUTPUT_DIR,
        folder_name
    )

    try:
        document = fitz.open(pdf_path)

    except Exception as error:
        print(f"ERROR opening PDF: {error}")
        continue

    page_count = len(document)

    total_pages += page_count

    print(f"Pages detected: {page_count}")

    for page_index in range(page_count):

        page_number = page_index + 1

        print(
            f"\nRendering page {page_number}/{page_count} "
            f"at {DPI} DPI..."
        )

        page = document.load_page(page_index)

        # PDF dimensions are expressed in points.
        # 72 points = 1 inch.

        width_inches = page.rect.width / 72
        height_inches = page.rect.height / 72

        expected_width = round(width_inches * DPI)
        expected_height = round(height_inches * DPI)

        expected_pixels = expected_width * expected_height

        print(
            f"Physical dimensions: "
            f"{width_inches:.2f} × "
            f"{height_inches:.2f} inches"
        )

        print(
            f"Expected image dimensions: "
            f"{expected_width:,} × "
            f"{expected_height:,} pixels"
        )

        # ----------------------------------------------------
        # MEMORY SAFETY CHECK
        # ----------------------------------------------------

        if expected_pixels > MAX_PIXELS:

            print(
                "WARNING: This page exceeds the configured "
                "memory safety limit."
            )

            print(
                f"Pixels required: {expected_pixels:,}"
            )

            print("Skipping page to avoid exhausting RAM.")

            skipped_pages += 1

            conversion_report.append({
                "Source_PDF": pdf_filename,
                "Page": page_number,
                "DPI": DPI,
                "Width_inches": width_inches,
                "Height_inches": height_inches,
                "Width_pixels": expected_width,
                "Height_pixels": expected_height,
                "Status": "Skipped - memory limit",
                "Output_File": ""
            })

            continue

        # ----------------------------------------------------
        # RENDER PDF AT 1200 DPI
        # ----------------------------------------------------

        try:

            pix = page.get_pixmap(
                dpi=DPI,
                colorspace=fitz.csRGB,
                alpha=False
            )

            image = Image.frombytes(
                "RGB",
                (pix.width, pix.height),
                pix.samples
            )

            # ------------------------------------------------
            # SAVE TIFF
            # ------------------------------------------------

            output_filename = (
                f"{folder_name}_Page_{page_number:02d}.tiff"
            )

            output_path = (
                pdf_output_dir / output_filename
            )

            image.save(
                output_path,
                format="TIFF",
                compression=TIFF_COMPRESSION,
                dpi=(DPI, DPI)
            )

            file_size_mb = (
                output_path.stat().st_size / (1024 ** 2)
            )

            print("Successfully saved:")
            print(output_path)

            print(
                f"Resolution: "
                f"{pix.width:,} × "
                f"{pix.height:,} pixels"
            )

            print(
                f"File size: {file_size_mb:.2f} MB"
            )

            converted_pages += 1

            conversion_report.append({
                "Source_PDF": pdf_filename,
                "Page": page_number,
                "DPI": DPI,
                "Width_inches": width_inches,
                "Height_inches": height_inches,
                "Width_pixels": pix.width,
                "Height_pixels": pix.height,
                "File_Size_MB": round(file_size_mb, 2),
                "Compression": "Lossless LZW",
                "Status": "Converted",
                "Output_File": str(output_path)
            })

            # ------------------------------------------------
            # FREE MEMORY
            # ------------------------------------------------

            del image
            del pix

            gc.collect()

        except Exception as error:

            print(
                f"ERROR converting page {page_number}: "
                f"{error}"
            )

            skipped_pages += 1

            conversion_report.append({
                "Source_PDF": pdf_filename,
                "Page": page_number,
                "DPI": DPI,
                "Status": f"Error: {error}",
                "Output_File": ""
            })

    document.close()

# ============================================================
# EXPORT CONVERSION REPORT
# ============================================================

report_df = pd.DataFrame(conversion_report)

report_path = OUTPUT_DIR / "Conversion_Report.csv"

report_df.to_csv(
    report_path,
    index=False
)

print("\nConversion report saved.")

# ============================================================
# CREATE ZIP ARCHIVE
# ============================================================

print("\nCreating ZIP archive...")

with zipfile.ZipFile(
    ZIP_NAME,
    "w",
    compression=zipfile.ZIP_DEFLATED,
    compresslevel=6
) as archive:

    for file_path in OUTPUT_DIR.rglob("*"):

        if file_path.is_file():

            archive.write(
                file_path,
                arcname=file_path.relative_to(OUTPUT_DIR)
            )

print("\nZIP archive created successfully.")

# ============================================================
# SUMMARY
# ============================================================

print("\n" + "=" * 65)
print("CONVERSION COMPLETE")
print("=" * 65)

print(f"PDF files uploaded: {len(pdf_files)}")
print(f"Total PDF pages: {total_pages}")
print(f"Successfully converted: {converted_pages}")
print(f"Skipped/failed: {skipped_pages}")
print(f"Resolution: {DPI} DPI")
print("TIFF compression: Lossless LZW")

zip_size_mb = (
    Path(ZIP_NAME).stat().st_size / (1024 ** 2)
)

print(f"ZIP file size: {zip_size_mb:.2f} MB")

# ============================================================
# DOWNLOAD
# ============================================================

print("\nDownloading ZIP archive...")

files.download(ZIP_NAME)
