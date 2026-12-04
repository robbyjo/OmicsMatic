# Render protein structures and segment AlphaFold models with ChimeraX

The `chimerax` command runs UCSF ChimeraX 1.6.1, the version reported in the human low-density lipoprotein (LDL) study. It renders a protein cartoon, optionally overlays a cryo-EM density surface in the deposited coordinate frame, and exports Cα positions and sampled densities. A separate operation assigns domains from an AlphaFold predicted aligned error (PAE) matrix and colors the model by domain. [Human LDL study](https://doi.org/10.1038/s41586-024-08467-w) · [ChimeraX methods](https://doi.org/10.1002/pro.4792)

## Render a deposited map and model

```sh
java -jar omicsmatic.jar chimerax --method scene --structure 9EA7.cif.gz \
  --map emd_47801.map.gz --level 0.182 --width 800 --height 600 --out primary-ldl
```

The EMDB entry specifies 0.182 as the primary map's author contour. Supply a different level when appropriate for another map. If the level is omitted, the runtime chooses its usual contour and writes the value and its source to `results/summary.json`. Omit `--map` for a model-only view. The program accepts local PDB or mmCIF coordinates and MRC/CCP4 density maps, including their gzip-compressed forms. Allow space for a temporary decompressed copy of each compressed input. [EMD-47801](https://www.ebi.ac.uk/emdb/EMD-47801) · [PDB 9EA7](https://www.rcsb.org/structure/9EA7)

The output includes an offscreen PNG and a residue table keyed by author chain, residue number and insertion code. Density is linearly interpolated at the protein Cα position. Missing Cα atoms and positions outside the grid have `NA` density. This operation uses the supplied coordinates as deposited. Reproducing a particular published camera angle requires the original camera settings.

## Cluster a prediction by PAE

```sh
java -jar omicsmatic.jar chimerax --method domains --structure mttp.pdb \
  --pae mttp-pae.json --cutoff 5 --resolution 0.5 --min-size 10 --out human-mttp
```

Provide an AlphaFold error JSON from the same prediction as the coordinates. The version-specific graph uses the smaller directional PAE for each distinct residue pair. The cutoff controls which pairs are connected, resolution controls community detection, and minimum size controls which domains receive labels. `domains.tsv` gives sizes, and `residues.tsv` preserves unassigned residues. The example uses a public human microsomal triglyceride transfer protein prediction. [AF-P55157-F1](https://alphafold.ebi.ac.uk/entry/P55157)

## Verified study outputs

The primary (9EA7) and alternative (9EAG) models each supplied 4,526 Cα positions. The truncated model (9E9R) supplied 3,715. Across the three maps the largest absolute density difference from independent Gemmi interpolation was 1.03 × 10⁻⁵ map units. On the 894-residue MTTP control, the default PAE settings assigned 882 and 12 residues to two domains. A second profile with a 3 Å cutoff, resolution 1 and minimum size 20 assigned five domains and left 37 residues unassigned. An independent NetworkX comparison matched every residue assignment in both profiles. The six images and their source tables can be restored from the pinned result archive. [Study comparisons](literature/chimerax/QUALIFICATION.json) · [Restore commands](literature/chimerax/REFERENCE-GCS.json)

## Installation, skips and study limits

- **Exit 3 means the analysis was skipped.** Select a licensed private ChimeraX 1.6.1 launcher with `--executable`. Install missing offscreen libraries or select their directory with `--library-dir`. The Ubuntu 24.04 host used UCSF's unmodified Ubuntu 22.04 build with `libglu1-mesa`, `libegl1`, `libopengl0` and `libosmesa6` in a separate account-private directory. The default launcher on that host is `$HOME/.local/opt/omicsmatic/chimerax/1.6.1/usr/lib/ucsf-chimerax/bin/ChimeraX`. Keep the licensed distribution on an authorized system. [UCSF downloads](https://www.rbvi.ucsf.edu/chimerax/older_releases.html) · [License](https://github.com/RBVI/ChimeraX/blob/develop/License.md)
- **Exit 2 means the analysis failed.** Check stderr, `WARNINGS.md` and `ChimeraX.log` when present. Check the input format, match the PAE to the model and retry into a new output directory. A missing completion marker, invalid image or failed runtime check prevents publication of partial results.
- **The apoB PAE segmentation in Extended Data Fig. 9c remains unverified.** The authors describe a selected ColabFold prediction covering residues 1–1820. They deposited refined structures and density maps. Their original prediction-error matrix and session were unavailable from those deposits. The MTTP example validates the computation with its own prediction and matrix. [Study results and checks](literature/chimerax/QUALIFICATION.json)
- The source comparison covers the primary, alternative and truncated human apoB structures and the three public density maps. Restore exact versions of the public inputs with the GCS manifest. The study's molecular dynamics refinement and its other packages remain separate workflows. [Checksums and recovery commands](literature/chimerax/REFERENCE-GCS.json)
