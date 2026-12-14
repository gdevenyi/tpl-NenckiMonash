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
