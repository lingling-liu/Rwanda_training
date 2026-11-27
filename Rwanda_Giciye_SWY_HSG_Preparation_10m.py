
"""
Rwanda Giciye InVEST SWY - Prepare Hydrologic Soil Groups

Adapted from Uganda InVEST SWY HSG workflow.

Source:
    NatCap Data Hub HYSOGs250m reclassified raster

Reference:
    Giciye_WorldCover2021_10m_final.tif

Study area:
    Giciye watershed, Rwanda (194.59 km2)

Processing:
    1. Reproject HSG raster to EPSG:32735
    2. Align exactly with Giciye 10 m LULC
    3. Use nearest-neighbor resampling
    4. Preserve categorical values 1, 2, 3, 4
    5. Preserve NoData = 255
    6. Mask HSG outside valid LULC
    7. Verify grid, CRS, and soil classes
    8. Check missing HSG pixels by LULC class

Output:
    Giciye_HSG_10m_aligned.tif
"""

from pathlib import Path
from osgeo import gdal, osr
import numpy as np

gdal.UseExceptions()

# ==========================================
# 1. INPUT AND OUTPUT PATHS
# ==========================================

source_path = Path(
    r"C:\Users\liu02034\Downloads"
    r"\HYSOGs250m_Soil_Groups_reclassified.tif"
)

reference_path = Path(
    r"C:\Rwanda\inputs"
    r"\Giciye_WorldCover2021_10m_final.tif"
)

output_dir = Path(
    r"C:\Rwanda\inputs\SWY\HSG"
)

output_dir.mkdir(parents=True, exist_ok=True)

output_path = output_dir / (
    "Giciye_HSG_10m_aligned.tif"
)

# ==========================================
# 2. CHECK INPUT FILES
# ==========================================

for path in [source_path, reference_path]:
    if not path.exists():
        raise FileNotFoundError(path)

source = gdal.Open(str(source_path))
ref = gdal.Open(str(reference_path))

if source.RasterCount != 1:
    raise ValueError(
        "Expected a single-band HSG raster."
    )

if ref.RasterCount != 1:
    raise ValueError(
        "Expected a single-band LULC raster."
    )

source_band = source.GetRasterBand(1)
source_nodata = source_band.GetNoDataValue()

print("=" * 55)
print("RWANDA GICIYE SWY HSG PREPARATION")
print("=" * 55)

print("Source:", source_path)
print("Source NoData:", source_nodata)
print(
    "Source datatype:",
    gdal.GetDataTypeName(source_band.DataType)
)

if source_nodata != 255:
    raise ValueError(
        "Expected source NoData = 255. "
        "Inspect the downloaded raster."
    )

# ==========================================
# 3. READ LULC REFERENCE GRID
# ==========================================

gt = ref.GetGeoTransform()
projection = ref.GetProjection()

width = ref.RasterXSize
height = ref.RasterYSize

if abs(gt[2]) > 1e-10 or abs(gt[4]) > 1e-10:
    raise ValueError(
        "Reference raster must be north-up."
    )

# Verify expected CRS
ref_srs = osr.SpatialReference()
ref_srs.ImportFromWkt(projection)

target_srs = osr.SpatialReference()
target_srs.ImportFromEPSG(32735)

if not ref_srs.IsSame(target_srs):
    raise ValueError(
        "Reference LULC must use EPSG:32735."
    )

# Verify expected 10 m resolution
if not (
    np.isclose(gt[1], 10)
    and np.isclose(gt[5], -10)
):
    raise ValueError(
        "Reference LULC must have 10 m pixels."
    )

xmin = gt[0]
ymax = gt[3]
xmax = xmin + width * gt[1]
ymin = ymax + height * gt[5]

lulc_band = ref.GetRasterBand(1)
lulc_nodata = lulc_band.GetNoDataValue()

print("\nReference LULC:", reference_path)
print("Target CRS: EPSG:32735")
print("Pixel size:", (gt[1], gt[5]))
print("Dimensions:", width, "x", height)
print("Bounds:", xmin, ymin, xmax, ymax)
print("Reference LULC NoData:", lulc_nodata)

# ==========================================
# 4. REPROJECT AND ALIGN SOIL GROUPS
# ==========================================

print("\nReprojecting HSG to LULC grid...")

options = gdal.WarpOptions(
    format="GTiff",
    dstSRS=projection,
    outputBounds=(xmin, ymin, xmax, ymax),
    width=width,
    height=height,
    resampleAlg=gdal.GRA_NearestNeighbour,
    srcNodata=255,
    dstNodata=255,
    outputType=gdal.GDT_Byte,
    creationOptions=[
        "COMPRESS=LZW",
        "TILED=YES",
        "BIGTIFF=IF_SAFER"
    ],
    multithread=True,
    warpMemoryLimit=256
)

result = gdal.Warp(
    str(output_path),
    source,
    options=options
)

if result is None:
    raise RuntimeError("GDAL Warp failed.")

result.FlushCache()
result = None
source_band = None
source = None

print("Saved:", output_path)

# ==========================================
# 5. VERIFY SPATIAL ALIGNMENT
# ==========================================

print("\n" + "=" * 55)
print("VERIFYING HSG ALIGNMENT")
print("=" * 55)

ds = gdal.Open(
    str(output_path),
    gdal.GA_Update
)

same_size = (
    ds.RasterXSize == width
    and ds.RasterYSize == height
)

same_grid = np.allclose(
    ds.GetGeoTransform(),
    gt,
    rtol=0,
    atol=1e-6
)

hsg_srs = osr.SpatialReference()
hsg_srs.ImportFromWkt(ds.GetProjection())

same_projection = bool(
    hsg_srs.IsSame(ref_srs)
)

print("Same dimensions:", same_size)
print("Same pixel grid:", same_grid)
print("Same CRS:", same_projection)

if not all([
    same_size,
    same_grid,
    same_projection
]):
    raise RuntimeError(
        "HSG raster does not match LULC grid."
    )

# ==========================================
# 6. MASK AND CHECK HSG COVERAGE
# ==========================================

print("\n" + "=" * 55)
print("CHECKING HSG CLASSES AND COVERAGE")
print("=" * 55)

band = ds.GetRasterBand(1)
lulc_mask_band = lulc_band.GetMaskBand()

valid_classes = {1, 2, 3, 4}

lulc_classes = [
    10, 20, 30, 40, 50, 60, 80, 90
]

counts = {
    i: 0 for i in [1, 2, 3, 4, 255]
}

lulc_counts = {
    i: 0 for i in lulc_classes
}

missing_by_lulc = {
    i: 0 for i in lulc_classes
}

invalid_values = set()
unexpected_lulc = set()

missing_inside_lulc = 0
valid_lulc_pixels = 0

block_size = 1024

for y in range(0, height, block_size):

    rows = min(block_size, height - y)

    for x in range(0, width, block_size):

        cols = min(block_size, width - x)

        soil = band.ReadAsArray(
            x, y, cols, rows
        )

        lulc = lulc_band.ReadAsArray(
            x, y, cols, rows
        )

        lulc_mask = lulc_mask_band.ReadAsArray(
            x, y, cols, rows
        )

        # Respect the reference raster mask.
        # Value 0 is outside the study area.
        lulc_valid = (
            (lulc_mask != 0)
            & (lulc != 0)
        )

        # Check unexpected valid LULC classes.
        observed_lulc = np.unique(
            lulc[lulc_valid]
        )

        unexpected_lulc.update(
            int(v) for v in observed_lulc
            if v not in lulc_classes
        )

        # Mask HSG outside valid LULC.
        soil[~lulc_valid] = 255

        band.WriteArray(soil, x, y)

        # Count HSG classes.
        values, frequencies = np.unique(
            soil, return_counts=True
        )

        for value, frequency in zip(
            values, frequencies
        ):
            value = int(value)

            if value in counts:
                counts[value] += int(frequency)
            else:
                invalid_values.add(value)

        # Identify missing soil information.
        missing = (
            lulc_valid & (soil == 255)
        )

        valid_lulc_pixels += int(
            np.count_nonzero(lulc_valid)
        )

        missing_inside_lulc += int(
            np.count_nonzero(missing)
        )

        # Summarize missing HSG by LULC class.
        for code in lulc_classes:

            class_mask = (
                lulc_valid & (lulc == code)
            )

            lulc_counts[code] += int(
                np.count_nonzero(class_mask)
            )

            missing_by_lulc[code] += int(
                np.count_nonzero(
                    missing & class_mask
                )
            )

band.SetNoDataValue(255)
band.FlushCache()
ds.FlushCache()

# ==========================================
# 7. REPORT HSG CLASS STATISTICS
# ==========================================

print("\nHSG pixel counts:")

soil_names = {
    1: "Group A",
    2: "Group B",
    3: "Group C",
    4: "Group D",
    255: "NoData"
}

pixel_area_ha = abs(gt[1] * gt[5]) / 10000

for value, count in counts.items():

    area_ha = count * pixel_area_ha

    print(
        f"  {value} ({soil_names[value]}): "
        f"{count:,} pixels | "
        f"{area_ha:,.2f} ha"
    )

print("Unexpected HSG values:", invalid_values)
print("Unexpected LULC values:", unexpected_lulc)

print(
    "\nValid LULC pixels:",
    f"{valid_lulc_pixels:,}"
)

print(
    "Valid LULC area (km2):",
    f"{valid_lulc_pixels * pixel_area_ha / 100:,.4f}"
)

print(
    "Missing HSG inside valid LULC:",
    f"{missing_inside_lulc:,}"
)

if valid_lulc_pixels > 0:

    missing_pct = (
        100 * missing_inside_lulc
        / valid_lulc_pixels
    )

    print(
        f"Missing HSG coverage: "
        f"{missing_pct:.4f}%"
    )

# ==========================================
# 8. REPORT MISSING HSG BY LULC CLASS
# ==========================================

print("\n" + "=" * 55)
print("MISSING HSG BY LAND-COVER CLASS")
print("=" * 55)

lulc_names = {
    10: "Tree cover",
    20: "Shrubland",
    30: "Grassland",
    40: "Cropland",
    50: "Built-up",
    60: "Bare/sparse vegetation",
    80: "Permanent water",
    90: "Herbaceous wetland"
}

for code in lulc_classes:

    total = lulc_counts[code]
    missing = missing_by_lulc[code]

    pct = (
        100 * missing / total
        if total > 0 else 0
    )

    print(
        f"{code} - {lulc_names[code]}: "
        f"{missing:,} missing / "
        f"{total:,} pixels "
        f"({pct:.4f}%)"
    )

# ==========================================
# 9. FINAL SUMMARY
# ==========================================

band = None
lulc_mask_band = None
lulc_band = None

ds = None
ref = None

print("\n" + "=" * 55)
print("GICIYE SWY HSG PROCESSING COMPLETE")
print("=" * 55)

print("Output:", output_path)
print("Target CRS: EPSG:32735")
print("Target pixel size: 10 m")
print("Resampling: Nearest Neighbor")
print("Valid soil classes: 1, 2, 3, 4")
print("NoData: 255")

if invalid_values or unexpected_lulc:

    print(
        "WARNING: Unexpected raster classes "
        "detected."
    )

elif valid_lulc_pixels == 0:

    print(
        "WARNING: No valid LULC pixels found."
    )

elif missing_inside_lulc > 0:

    print(
        "WARNING: Some valid LULC pixels "
        "have missing HSG data."
    )

else:

    print(
        "SUCCESS: HSG classes, grid, and "
        "coverage checks passed."
    )
