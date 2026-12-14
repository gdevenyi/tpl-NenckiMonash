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
