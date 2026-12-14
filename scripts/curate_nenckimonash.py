#!/usr/bin/env python3
"""Curate tpl-NenckiMonash (Nencki-Monash Template of the Marmoset Cortex) for TemplateFlow 2.0.

Reproducibly builds the TemplateFlow 2.0 dataset directory from the three official archives
hosted at https://www.marmosetbrain.org/nencki_monash_template:
  1. Nencki_Monash_main_template_files.zip (CC-BY-4.0, updated 2025-06-24)
  2. Nencki_Monash_probability_maps.zip    (CC-BY-SA-4.0)
  3. Nencki_Monash_surfaces_in_gifti_format.zip (CC-BY-SA-4.0)

The combined dataset is licensed under CC-BY-SA-4.0 (the strictest applicable SPDX license
across the three upstream archives).

Curation actions:
- Verifies SHA-256 checksums of all three upstream ZIP archives when provided.
- Reorients all volumetric NIfTI images from LPI to canonical RAS+ (nibabel
  as_closest_canonical), preserving world coordinates (verified against the GIFTI
  midthickness surface) and setting sform_code=5, qform_code=5, and mm units.
- Stores registered Liu et al. (2020) FA and MD templates as zero-preserving scaled int16
  (scl_inter=0.0, exact zero background, <0.002% max quantization error, TF709 clean).
- Derives unscaled uint8 left-hemisphere brain mask (FA > 0) and cortical gray-matter
  ribbon mask (maximum-probability cortical parcellation > 0).
- Stores the 116-area Paxinos et al. (2012) maximum-probability parcellation as unscaled
  int16 (TF715), casts the corresponding cortical surface labels.lh.label.gii from
  NIFTI_TYPE_UINT8 to NIFTI_TYPE_INT32 (TF716), and writes an exact 116-row BIDS lookup
  table with hex colors and abbreviations.
- Writes all 116 non-empty cytoarchitectural probability maps losslessly as RAS+ uint8
  volumes with scl_slope=0.01, scl_inter=0.0 (exact [0.00, 1.00] probabilities), using
  BIDS-compliant label entities (replacing '-' with '+' in A1+2, A29a+c, PGa+IPa).
- Includes left-hemisphere midthickness and flat GIFTI surfaces and cortical thickness
  (.shape.gii with NIFTI_INTENT_SHAPE).
- Omits the 50 um Nissl/intensity histology volumes, RGB FOD DEC volume, and volumetric
  cortical thickness/confidence maps because no corresponding TemplateFlow 2.0 suffixes exist
  yet; documents all omissions cleanly in README.md.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
import shutil
import zipfile
from pathlib import Path

import nibabel as nb
import numpy as np

ARCHIVE_SHA256 = {
    "main_template_files.zip": "54cc296b785d93f74129d1aae20a2aaf84bdc38cd86187a21c88e3bae76c9614",
    "probability_maps.zip": "ebf6d188cd306bf101e793e31b079e1c5fa6289c177b4953808f9f854e6f9797",
    "surfaces.zip": "f834971c4d99917ba5670d8c6788ead1733ed3aa2a088f225248aad112b22fd4",
}

LICENSE_PROVENANCE_NOTE = """\


UPSTREAM ARCHIVE LICENSE PROVENANCE

This TemplateFlow dataset integrates files from three official archives distributed by the
Marmoset Brain Connectivity Atlas (https://www.marmosetbrain.org/nencki_monash_template;
Majka et al., 2021, NeuroImage 226:117625, https://doi.org/10.1016/j.neuroimage.2020.117625):

1. Nencki_Monash_main_template_files.zip: embedded license.txt (dated 2025-06-24) declares
   Creative Commons Attribution 4.0 International (CC-BY-4.0).
2. Nencki_Monash_probability_maps.zip: embedded license.txt (dated 2020-09-03) declares
   Creative Commons Attribution-ShareAlike 4.0 International (CC-BY-SA-4.0).
3. Nencki_Monash_surfaces_in_gifti_format.zip: embedded license.txt (dated 2020-09-03)
   declares Creative Commons Attribution-ShareAlike 4.0 International (CC-BY-SA-4.0).

Because CC-BY-4.0 is one-way compatible with CC-BY-SA-4.0, this combined TemplateFlow
distribution is licensed under CC-BY-SA-4.0. Please attribute the Marmoset Brain
Connectivity Atlas (https://www.marmosetbrain.org/nencki_monash_template) and cite
Majka et al. (2021) and Liu et al. (2020) as recorded in template_description.json.
"""


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_nifti_raw_scaled(
    raw_data: np.ndarray,
    affine: np.ndarray,
    dst: Path,
    dtype: np.dtype,
    slope: float = 1.0,
    inter: float = 0.0,
    compresslevel: int = 6,
) -> nb.Nifti1Image:
    """Write a canonical RAS+ NIfTI-1 (.nii.gz) with exact stored raw integer values and scl_slope/inter."""
    ax = "".join(nb.aff2axcodes(affine))
    if ax != "RAS":
        raise ValueError(f"Expected RAS affine for {dst}, got {ax}")
    raw = np.asarray(raw_data, dtype=dtype)
    aff = np.asarray(affine, dtype=np.float64)

    hdr = nb.Nifti1Header()
    hdr.set_data_shape(raw.shape)
    hdr.set_data_dtype(dtype)
    hdr.set_xyzt_units("mm")
    hdr.set_sform(aff, code=5)
    hdr.set_qform(aff, code=5)
    hdr.set_slope_inter(slope, inter)
    hdr["vox_offset"] = 352.0

    dst.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(dst, "wb", compresslevel=compresslevel) as gz:
        hdr.write_to(gz)
        # NIfTI-1 header is 348 bytes; write_to emits 348 + 4 zero extension bytes = 352 bytes
        pos = gz.tell()
        if pos == 348:
            gz.write(b"\x00\x00\x00\x00")
            pos = gz.tell()
        if pos != 352:
            raise RuntimeError(f"Unexpected NIfTI header byte count {pos} (expected 352)")
        gz.write(np.asfortranarray(raw, dtype=hdr.get_data_dtype()).tobytes(order="F"))

    return nb.load(dst)


def write_float_as_zero_preserving_int16(src: Path, dst: Path) -> tuple[nb.Nifti1Image, np.ndarray, float]:
    """Reorient a float NIfTI volume to RAS+ and store as int16 with scl_inter=0.0 (exact zero)."""
    can = nb.as_closest_canonical(nb.load(src))
    data = np.asanyarray(can.dataobj, dtype=np.float64)
    if not np.all(np.isfinite(data)):
        raise ValueError(f"Non-finite values in {src}")
    max_abs = float(np.max(np.abs(data)))
    if max_abs == 0.0:
        raise ValueError(f"Constant zero image: {src}")
    slope = max_abs / 32767.0
    q = np.clip(np.rint(data / slope), -32767, 32767).astype(np.int16)
    img = write_nifti_raw_scaled(q, can.affine, dst, np.dtype("<i2"), slope=slope, inter=0.0)
    reconstructed = q.astype(np.float64) * np.float32(slope)
    max_err = float(np.max(np.abs(reconstructed - data)))
    return img, data, max_err


def write_tsv_raw(path: Path, columns: list[str], rows: list[list[str]]) -> None:
    lines = ["\t".join(columns)]
    for r in rows:
        lines.append("\t".join(str(v) for v in r))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_json(path: Path, obj: dict) -> None:
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def parse_atlas_labels(path: Path) -> dict[int, tuple[str, str]]:
    """Parse ITK-SNAP atlas_labels.txt into {index: (full_name, #rrggbb)}."""
    out: dict[int, tuple[str, str]] = {}
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            m = re.match(r'^(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+\S+\s+\S+\s+\S+\s+"(.+)"$', line)
            if not m:
                raise ValueError(f"Unparseable line in {path}: {line!r}")
            idx = int(m.group(1))
            r, g, b = int(m.group(2)), int(m.group(3)), int(m.group(4))
            out[idx] = (m.group(5).strip(), f"#{r:02x}{g:02x}{b:02x}")
    return out


def sanitize_bids_label(abbr: str) -> str:
    """Convert upstream area abbreviation to valid TemplateFlow label entity ([a-zA-Z0-9+]+)."""
    cleaned = abbr.replace("-", "+")
    if not re.match(r"^[A-Za-z0-9+]+$", cleaned):
        raise ValueError(f"Invalid BIDS label entity from abbreviation {abbr!r}: {cleaned!r}")
    return cleaned


def convert_label_gifti_to_int32(src: Path, dst: Path, active_ids: set[int]) -> None:
    """Cast GIFTI .label.gii DataArray from UINT8 to INT32 (TF716) and prune unused labeltable rows."""
    g = nb.load(src)
    if len(g.darrays) != 1:
        raise ValueError(f"Expected 1 DataArray in {src}, found {len(g.darrays)}")
    src_da = g.darrays[0]
    vals = np.asarray(src_da.data, dtype=np.int32)
    unique_nz = set(int(v) for v in np.unique(vals)) - {0}
    if unique_nz != active_ids:
        raise ValueError(f"Surface labels mismatch volume labels: diff={unique_nz ^ active_ids}")

    new_da = nb.gifti.GiftiDataArray(
        data=vals,
        intent="NIFTI_INTENT_LABEL",
        datatype="NIFTI_TYPE_INT32",
        encoding=src_da.encoding,
        endian=src_da.endian,
        meta=nb.gifti.GiftiMetaData(dict(src_da.meta)),
    )

    new_lt = nb.gifti.GiftiLabelTable()
    for lbl in g.labeltable.labels:
        if lbl.key == 0 or lbl.key in active_ids:
            new_lbl = nb.gifti.GiftiLabel(
                key=int(lbl.key),
                red=float(lbl.red),
                green=float(lbl.green),
                blue=float(lbl.blue),
                alpha=float(lbl.alpha),
            )
            new_lbl.label = lbl.label
            new_lt.labels.append(new_lbl)

    out_g = nb.gifti.GiftiImage(
        darrays=[new_da],
        labeltable=new_lt,
        meta=nb.gifti.GiftiMetaData(dict(g.meta)),
    )
    nb.save(out_g, dst)


def convert_thickness_gifti_to_shape(src: Path, dst: Path) -> None:
    """Write thickness.lh.func.gii as a .shape.gii with NIFTI_INTENT_SHAPE."""
    g = nb.load(src)
    if len(g.darrays) != 1:
        raise ValueError(f"Expected 1 DataArray in {src}, found {len(g.darrays)}")
    src_da = g.darrays[0]
    vals = np.asarray(src_da.data, dtype=np.float32)
    new_da = nb.gifti.GiftiDataArray(
        data=vals,
        intent="NIFTI_INTENT_SHAPE",
        datatype="NIFTI_TYPE_FLOAT32",
        encoding=src_da.encoding,
        endian=src_da.endian,
        meta=nb.gifti.GiftiMetaData(dict(src_da.meta)),
    )
    out_g = nb.gifti.GiftiImage(
        darrays=[new_da],
        meta=nb.gifti.GiftiMetaData(dict(g.meta)),
    )
    nb.save(out_g, dst)


def build_docs(out_dir: Path, ccbysa_text_path: Path) -> None:
    # 1. LICENSE (CC-BY-SA-4.0 verbatim + upstream per-archive provenance)
    ccbysa_text = ccbysa_text_path.read_text(encoding="utf-8").strip()
    if not ccbysa_text.startswith("SPDX-License-Identifier:"):
        ccbysa_text = "SPDX-License-Identifier: CC-BY-SA-4.0\n\n" + ccbysa_text
    (out_dir / "LICENSE").write_text(ccbysa_text + LICENSE_PROVENANCE_NOTE, encoding="utf-8")

    # 2. docs/atlases/Paxinos2012.md
    atlas_doc_dir = out_dir / "docs" / "atlases"
    atlas_doc_dir.mkdir(parents=True, exist_ok=True)
    (atlas_doc_dir / "Paxinos2012.md").write_text(
        """\
# Paxinos 2012 cytoarchitectural cortical parcellation in Nencki-Monash space

The Nencki-Monash marmoset template (Majka et al., 2021) defines a probabilistic and
maximum-probability parcellation of 116 cytoarchitectural areas of the left cerebral cortex
of the common marmoset (*Callithrix jacchus*), following the nomenclature and histological
criteria of Paxinos et al. (2012).

## Methods

Majka et al. (2021) reconstructed 20 young-adult marmoset left hemispheres from Nissl-stained
serial coronal sections, delineated all 116 cortical areas in each individual brain according
to Paxinos et al. (2012), and co-registered both cortical morphology and area boundaries into
a population average template at ~50 um isotropic resolution. Probabilistic maps quantify the
inter-individual frequency (0 to 100%, stored in `[0, 1]` here) of each cytoarchitectural
area across the 20 brains. A streamline-based maximum-probability cortical parcellation was
derived on both the 3D voxel grid (`res-1`) and the 39,173-vertex midthickness surface.

## Files

- `tpl-NenckiMonash_hemi-L_atlas-Paxinos2012_res-1_dseg.nii.gz`: unscaled `int16`
  maximum-probability cortical parcellation on the 50 um left-hemisphere RAS+ grid
  (`405 x 699 x 449`, 116 active labels, indices 1 to 135).
- `tpl-NenckiMonash_hemi-L_atlas-Paxinos2012_dseg.label.gii`: matching 116-area parcellation
  on the 39,173-vertex left-hemisphere midthickness surface, converted from upstream `UINT8`
  to GIFTI-standard `NIFTI_TYPE_INT32` (`TF716`).
- `tpl-NenckiMonash_hemi-L_atlas-Paxinos2012_dseg.tsv`: lookup table (`index`, `name`,
  `abbreviation`, `color`) containing the exact 116 active cortical areas shared by the volume
  and surface parcellations. Twenty-three empty higher-level grouping entries present in
  upstream `atlas_labels.txt` (with zero voxels and zero vertices) are omitted so every row
  corresponds to labeled anatomy.
- `tpl-NenckiMonash_hemi-L_atlas-Paxinos2012_res-1_label-<Area>_probseg.nii.gz` (116 files):
  per-area probabilistic localization maps stored losslessly as `uint8` (`0..100`) with
  `scl_slope = 0.01` and `scl_inter = 0.0` (exact `[0.00, 1.00]` probability values). Three
  upstream abbreviations containing hyphens are encoded with `+` to satisfy BIDS entity syntax:
  `A1-2` -> `label-A1+2`, `A29a-c` -> `label-A29a+c`, and `PGa-IPa` -> `label-PGa+IPa`.

## License

`CC-BY-SA-4.0`, matching the embedded `license.txt` of `Nencki_Monash_probability_maps.zip`
and `Nencki_Monash_surfaces_in_gifti_format.zip` (while `Nencki_Monash_main_template_files.zip`
carries `CC-BY-4.0`).

## References

- Majka P, Bednarek S, Chan JM, Jermakow N, Liu C, Saworska G, Worthy KH, Silva AC, Wójcik DK,
  Rosa MG (2021). Histology-Based Average Template of the Marmoset Cortex With Probabilistic
  Localization of Cytoarchitectural Areas. NeuroImage 226:117625.
  https://doi.org/10.1016/j.neuroimage.2020.117625
- Paxinos G, Watson C, Petrides M, Rosa M, Tokuno H (2012). The Marmoset Brain in Stereotaxic
  Coordinates. San Diego: Academic Press / Elsevier.
""",
        encoding="utf-8",
    )

    # 3. README.md
    (out_dir / "README.md").write_text(
        """\
# Nencki-Monash Template of the Marmoset Cortex (`tpl-NenckiMonash`)

The Nencki-Monash (NM) template (Majka et al., 2021) is a histology-based population average
of the left cerebral hemisphere of the common marmoset (*Callithrix jacchus*), built from
3D reconstructions of Nissl-stained serial histological sections of 20 young-adult brains at
approximately 50 um isotropic resolution. It provides stereotaxic cortical geometry, a
probabilistic 116-area Paxinos et al. (2012) cytoarchitectural parcellation, a left-hemisphere
cortical midthickness surface and flatmap, cortical thickness, and co-registered diffusion MRI
(FA and MD) templates from Liu et al. (2020).

## Methods

Majka et al. (2021) reconstructed 20 young-adult marmoset left hemispheres from Nissl-stained
sections, manually delineated 116 cortical areas per brain using Paxinos et al. (2012)
criteria, and combined morphological and cytoarchitectural boundary constraints to build an
average stereotaxic template (`405 x 699 x 449`, voxel size `0.04889 x 0.04929 x 0.049` mm).
Diffusion MRI maps (fractional anisotropy `FA` and mean diffusivity `MD`) from the Marmoset
Brain Mapping v2 template (Liu et al., 2020; co-authored by Liu C and Silva AC) were
nonlinearly registered to the Nencki-Monash template space and distributed directly inside the
official Nencki-Monash main archive.

## Curation notes

- Source archives (downloaded from https://www.marmosetbrain.org/nencki_monash_template):
  - `Nencki_Monash_main_template_files.zip` (SHA-256
    `54cc296b785d93f74129d1aae20a2aaf84bdc38cd86187a21c88e3bae76c9614`, embedded `license.txt`
    dated 2025-06-24 declaring `CC-BY-4.0`).
  - `Nencki_Monash_probability_maps.zip` (SHA-256
    `ebf6d188cd306bf101e793e31b079e1c5fa6289c177b4953808f9f854e6f9797`, embedded `license.txt`
    dated 2020-09-03 declaring `CC-BY-SA-4.0`).
  - `Nencki_Monash_surfaces_in_gifti_format.zip` (SHA-256
    `f834971c4d99917ba5670d8c6788ead1733ed3aa2a088f225248aad112b22fd4`, embedded `license.txt`
    dated 2020-09-03 declaring `CC-BY-SA-4.0`).
- Orientation and headers: All upstream NIfTI volumes are stored in `LPI` orientation with
  `sform_code = 0, qform_code = 1`. Every volume was reoriented to canonical `RAS+` with
  `nibabel.as_closest_canonical()`, setting `sform_code = 5`, `qform_code = 5`, and `mm` units.
  World-coordinate invariance was verified directly against `midthickness.lh.surf.gii`
  (vertices `[-10.78.. -0.38, -10.95..19.22, 1.03..17.43]` mm lie centered inside the `RAS+`
  cortical ribbon bounding box `[-11.70..0.32, -11.28..19.82, 0.41..18.25]` mm).
- Storage precision: `FA` and `MD` (originally `float64`) are stored as zero-preserving scaled
  `int16` (`scl_inter = 0.0`, exact zero background, max rounding error `< 2e-5` for `FA` and
  `< 2e-8` for `MD`). All 116 probability maps are stored losslessly as `uint8` (`0..100`) with
  `scl_slope = 0.01, scl_inter = 0.0`. `dseg` is unscaled `int16`; masks are unscaled `uint8`;
  surface `dseg.label.gii` is cast from `UINT8` to `INT32` (`TF716`).
- Omitted upstream files (pending future TemplateFlow suffix extensions):
  - `average_nissl.nii.gz` (5D RGB uint8 Nissl histology reconstruction) and
    `average_intensity.nii.gz` (grayscale histology intensity): omitted because TemplateFlow
    2.0 `suffixes.yaml` does not yet define a microscopy/`Nissl` volume suffix.
  - `average_template_FOD_dec.nii.gz` (4D RGB directionally encoded fiber orientation
    distribution): omitted because no RGB DEC FOD suffix exists.
  - Volumetric cortical thickness/depth/confidence maps (`full_thickness.nii.gz`,
    `thickness.nii.gz`, `normalized_thickness.nii.gz`,
    `segmentation_confidence_streamlines.nii.gz`) and auxiliary surface `.func.gii` overlays
    (`confidence`, `image`, `mean_intensity`, `label_count`, `label_count_5`, `nih2_atlas`,
    `nih2_atlas_mean`): omitted because no corresponding TemplateFlow 2.0 suffixes exist
    (cortical thickness is provided on the midthickness surface as `thickness.shape.gii`).

| Files | Content |
|---|---|
| `hemi-L_res-1_FA.nii.gz` | Co-registered Liu et al. (2020) fractional anisotropy map (~50 um, scaled `int16`) |
| `hemi-L_res-1_MD.nii.gz` | Co-registered Liu et al. (2020) mean diffusivity map (~50 um, scaled `int16`) |
| `hemi-L_res-1_desc-brain_mask.nii.gz` | Left-hemisphere brain mask derived from `FA > 0` (23,708,702 voxels) |
| `hemi-L_res-1_desc-GM_mask.nii.gz` | Left cortical gray-matter sheet mask derived from `dseg > 0` (12,682,568 voxels) |
| `hemi-L_atlas-Paxinos2012_res-1_dseg.nii.gz` | Maximum-probability 116-area Paxinos cortical parcellation (`int16`) |
| `hemi-L_atlas-Paxinos2012_dseg.label.gii` | Surface 116-area Paxinos cortical parcellation (`INT32`, 39,173 vertices) |
| `hemi-L_atlas-Paxinos2012_dseg.tsv` | Lookup table for all 116 active areas (`index`, `name`, `abbreviation`, `color`) |
| `hemi-L_atlas-Paxinos2012_res-1_label-<Area>_probseg.nii.gz` | 116 per-area cortical probability maps (`[0, 1]`, lossless scaled `uint8`) |
| `hemi-L_midthickness.surf.gii` | Left-hemisphere cortical midthickness mesh (39,173 vertices, 78,016 faces) |
| `hemi-L_flat.surf.gii` | Left-hemisphere flattened cortical surface (39,173 vertices, 77,677 faces) |
| `hemi-L_thickness.shape.gii` | Vertex-wise cortical thickness in millimeters (`NIFTI_INTENT_SHAPE`) |

## License

This TemplateFlow dataset is distributed under **`CC-BY-SA-4.0`** (see `LICENSE`), honoring
the strictest SPDX license embedded across the three official upstream archives
(`Nencki_Monash_main_template_files.zip` carries `CC-BY-4.0` as of 2025-06-24;
`Nencki_Monash_probability_maps.zip` and `Nencki_Monash_surfaces_in_gifti_format.zip` carry
`CC-BY-SA-4.0`).

## References

- Majka P, Bednarek S, Chan JM, Jermakow N, Liu C, Saworska G, Worthy KH, Silva AC, Wójcik DK,
  Rosa MG (2021). Histology-Based Average Template of the Marmoset Cortex With Probabilistic
  Localization of Cytoarchitectural Areas. NeuroImage 226:117625.
  https://doi.org/10.1016/j.neuroimage.2020.117625
- Liu C, Ye FQ, Newman JD, Szczupak D, Tian X, Yen CC-C, Majka P, Glen D, Rosa MGP, Leopold DA,
  Silva AC (2020). A resource for the detailed 3D mapping of white matter pathways in the
  marmoset brain. Nature Neuroscience 23(2):271-280. https://doi.org/10.1038/s41593-019-0575-0
- Paxinos G, Watson C, Petrides M, Rosa M, Tokuno H (2012). The Marmoset Brain in Stereotaxic
  Coordinates. San Diego: Academic Press / Elsevier.
""",
        encoding="utf-8",
    )

    # 4. CHANGES
    (out_dir / "CHANGES").write_text(
        """\
2.0.0 2026-12-14
  - Initial TemplateFlow 2.0 curation of the Nencki-Monash marmoset cortical template
    (`tpl-NenckiMonash`, addressing templateflow/templateflow#124).
  - Reoriented all 50 um left-hemisphere volumes from LPI to canonical RAS+ (sform=qform=5, mm).
  - Added co-registered Liu et al. (2020) FA and MD templates (zero-preserving scaled int16),
    derived brain and cortical GM masks (uint8), 116-area Paxinos2012 maximum-probability
    parcellation (int16 volume + INT32 GIFTI label surface + BIDS TSV), all 116 per-area
    probability maps (lossless uint8 with scl_slope=0.01), midthickness and flat GIFTI
    surfaces, and cortical thickness (.shape.gii).
  - Licensed combined distribution under CC-BY-SA-4.0 (honoring embedded CC-BY-SA-4.0 on
    probability_maps.zip and surfaces.zip alongside CC-BY-4.0 on main_template_files.zip).
""",
        encoding="utf-8",
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--downloads-dir", type=Path, required=True, help="Directory holding Nencki ZIPs / unpacked subdirs")
    parser.add_argument("--ccbysa-text", type=Path, required=True, help="Path to SPDX CC-BY-SA-4.0 license text")
    parser.add_argument("--output-dir", type=Path, required=True, help="Target tpl-NenckiMonash directory")
    parser.add_argument("--skip-checksum", action="store_true", help="Skip SHA-256 verification of source ZIPs")
    args = parser.parse_args()

    dl = args.downloads_dir
    if not args.skip_checksum:
        for zname, expected in ARCHIVE_SHA256.items():
            zp = dl / zname
            if not zp.exists():
                raise FileNotFoundError(f"Missing expected archive {zp}")
            digest = sha256_file(zp)
            if digest != expected:
                raise ValueError(f"SHA-256 mismatch for {zname}: {digest} != {expected}")
            print(f"Verified SHA-256 of {zname}: {digest}")

    main_dir = dl / "main"
    prob_dir = dl / "probmaps"
    surf_dir = dl / "surfaces"
    for zname, target in [
        ("main_template_files.zip", main_dir),
        ("probability_maps.zip", prob_dir),
        ("surfaces.zip", surf_dir),
    ]:
        if not target.exists():
            target.mkdir(parents=True, exist_ok=True)
            with zipfile.ZipFile(dl / zname) as zf:
                zf.extractall(target)

    out_dir = args.output_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. FA and MD anatomical/diffusion volumes (zero-preserving scaled int16, RAS+)
    fa_img, fa_data, fa_err = write_float_as_zero_preserving_int16(
        main_dir / "average_template_FA.nii.gz",
        out_dir / "tpl-NenckiMonash_hemi-L_res-1_FA.nii.gz",
    )
    print(f"Wrote FA (max_err={fa_err:.3e})")

    md_img, _, md_err = write_float_as_zero_preserving_int16(
        main_dir / "average_template_MD.nii.gz",
        out_dir / "tpl-NenckiMonash_hemi-L_res-1_MD.nii.gz",
    )
    print(f"Wrote MD (max_err={md_err:.3e})")

    res_meta = {
        "1": {
            "zooms": [round(float(z), 6) for z in fa_img.header.get_zooms()[:3]],
            "shape": [int(s) for s in fa_img.shape[:3]],
            "origin": [round(float(x), 6) for x in fa_img.affine[:3, 3]],
        }
    }

    # 2. Masks: desc-brain_mask (FA > 0) and desc-GM_mask (maxprob cortical dseg > 0)
    brain_mask = (fa_data > 0).astype(np.uint8)
    write_nifti_raw_scaled(
        brain_mask,
        fa_img.affine,
        out_dir / "tpl-NenckiMonash_hemi-L_res-1_desc-brain_mask.nii.gz",
        np.dtype(np.uint8),
        slope=1.0,
        inter=0.0,
    )
    del fa_data, brain_mask

    maxprob_can = nb.as_closest_canonical(
        nb.load(main_dir / "maximum_probability_segmentation_streamlines.nii.gz")
    )
    maxprob_data = np.rint(np.asanyarray(maxprob_can.dataobj)).astype(np.int16)
    active_ids = set(int(v) for v in np.unique(maxprob_data)) - {0}
    if len(active_ids) != 116:
        raise ValueError(f"Expected 116 active cortical areas, found {len(active_ids)}")

    gm_mask = (maxprob_data > 0).astype(np.uint8)
    write_nifti_raw_scaled(
        gm_mask,
        maxprob_can.affine,
        out_dir / "tpl-NenckiMonash_hemi-L_res-1_desc-GM_mask.nii.gz",
        np.dtype(np.uint8),
        slope=1.0,
        inter=0.0,
    )
    del gm_mask

    # 3. Maximum-probability parcellation volume (unscaled int16)
    write_nifti_raw_scaled(
        maxprob_data,
        maxprob_can.affine,
        out_dir / "tpl-NenckiMonash_hemi-L_atlas-Paxinos2012_res-1_dseg.nii.gz",
        np.dtype("<i2"),
        slope=1.0,
        inter=0.0,
    )
    del maxprob_data

    # 4. All 116 non-empty per-area probability maps (lossless uint8, scl_slope=0.01, scl_inter=0.0)
    atlas_labels = parse_atlas_labels(main_dir / "atlas_labels.txt")
    abbr_by_id: dict[int, str] = {}
    prob_count = 0
    for pfile in sorted(prob_dir.glob("probability_map_*.nii.gz")):
        m = re.match(r"probability_map_(\d+)_(.+)\.nii\.gz$", pfile.name)
        if not m:
            continue
        idx, abbr = int(m.group(1)), m.group(2)
        if idx not in active_ids:
            continue
        abbr_by_id[idx] = abbr
        can = nb.as_closest_canonical(nb.load(pfile))
        raw_u8 = np.asanyarray(can.dataobj).astype(np.uint8)
        if int(raw_u8.max()) == 0 or int(raw_u8.max()) > 100:
            raise ValueError(f"Unexpected probability range in {pfile.name}: [0, {raw_u8.max()}]")
        clean_label = sanitize_bids_label(abbr)
        dst = (
            out_dir
            / f"tpl-NenckiMonash_hemi-L_atlas-Paxinos2012_res-1_label-{clean_label}_probseg.nii.gz"
        )
        write_nifti_raw_scaled(raw_u8, can.affine, dst, np.dtype(np.uint8), slope=0.01, inter=0.0)
        prob_count += 1

    if prob_count != 116 or set(abbr_by_id) != active_ids:
        raise ValueError(f"Expected 116 probmaps matching active_ids, wrote {prob_count}")
    print(f"Wrote {prob_count} lossless scaled-uint8 cortical probability maps.")

    # 5. Lookup table for atlas-Paxinos2012 (exact 116 active rows)
    tsv_rows = []
    for idx in sorted(active_ids):
        full_name, hex_color = atlas_labels[idx]
        tsv_rows.append([str(idx), full_name, abbr_by_id[idx], hex_color])
    write_tsv_raw(
        out_dir / "tpl-NenckiMonash_hemi-L_atlas-Paxinos2012_dseg.tsv",
        ["index", "name", "abbreviation", "color"],
        tsv_rows,
    )

    # 6. Cortical surfaces & surface scalar/label files
    shutil.copy2(
        surf_dir / "midthickness.lh.surf.gii",
        out_dir / "tpl-NenckiMonash_hemi-L_midthickness.surf.gii",
    )
    shutil.copy2(
        surf_dir / "flatmap.lh.surf.gii",
        out_dir / "tpl-NenckiMonash_hemi-L_flat.surf.gii",
    )
    convert_thickness_gifti_to_shape(
        surf_dir / "thickness.lh.func.gii",
        out_dir / "tpl-NenckiMonash_hemi-L_thickness.shape.gii",
    )
    convert_label_gifti_to_int32(
        surf_dir / "labels.lh.label.gii",
        out_dir / "tpl-NenckiMonash_hemi-L_atlas-Paxinos2012_dseg.label.gii",
        active_ids,
    )
    print("Wrote GIFTI surfaces, thickness.shape.gii, and INT32 dseg.label.gii.")

    # 7. template_description.json
    authors = [
        "Majka P",
        "Bednarek S",
        "Chan JM",
        "Jermakow N",
        "Liu C",
        "Saworska G",
        "Worthy KH",
        "Silva AC",
        "Wójcik DK",
        "Rosa MG",
    ]
    template_desc = {
        "Authors": authors,
        "BIDSVersion": "1.11.0",
        "Curators": ["Devenyi GA"],
        "Funding": [
            "NHMRC APP1122220",
            "NCN 2019/35/D/NZ4/03031",
            "NCBR ERA-NET-NEURON/17/2017",
            "ARC CE140100007",
        ],
        "Identifier": "NenckiMonash",
        "License": "CC-BY-SA-4.0",
        "Name": "Nencki-Monash Template of the Marmoset Cortex",
        "ReferencesAndLinks": [
            "https://doi.org/10.1016/j.neuroimage.2020.117625",
            "https://doi.org/10.1038/s41593-019-0575-0",
            "https://www.marmosetbrain.org/nencki_monash_template",
        ],
        "Species": "Callithrix jacchus",
        "TemplateFlowVersion": "2.0.0",
        "res": res_meta,
    }
    write_json(out_dir / "template_description.json", template_desc)

    # 8. Atlas description JSON and atlases.tsv
    atlas_desc = {
        "Name": "Paxinos 2012 cytoarchitectural parcellation of the marmoset cortex (Nencki-Monash)",
        "License": "CC-BY-SA-4.0",
        "Description": (
            "Probabilistic and maximum-probability parcellation of 116 cytoarchitectural areas "
            "of the marmoset left cerebral cortex (Paxinos et al., 2012 nomenclature), derived "
            "from Nissl-stained histological reconstructions of 20 young-adult brains."
        ),
        "Authors": authors,
        "Curators": ["Devenyi GA"],
        "ReferencesAndLinks": [
            "https://doi.org/10.1016/j.neuroimage.2020.117625",
            "https://www.marmosetbrain.org/nencki_monash_template",
        ],
    }
    write_json(out_dir / "atlas-Paxinos2012_description.json", atlas_desc)

    write_tsv_raw(
        out_dir / "tpl-NenckiMonash_atlases.tsv",
        [
            "atlas_id",
            "name",
            "license",
            "description",
            "authors",
            "curators",
            "references_and_links",
            "readme",
        ],
        [
            [
                "atlas-Paxinos2012",
                atlas_desc["Name"],
                atlas_desc["License"],
                atlas_desc["Description"],
                json.dumps(atlas_desc["Authors"], ensure_ascii=False),
                json.dumps(atlas_desc["Curators"], ensure_ascii=False),
                json.dumps(atlas_desc["ReferencesAndLinks"], ensure_ascii=False),
                "docs/atlases/Paxinos2012.md",
            ]
        ],
    )

    # 9. LICENSE, README.md, CHANGES, docs/atlases/Paxinos2012.md
    build_docs(out_dir, args.ccbysa_text)
    print(f"Curated tpl-NenckiMonash cleanly in {out_dir}")


if __name__ == "__main__":
    main()
