# Digital Reconstructed Radiographs from 3D CT and DSA

This Python tutorial uses CPU-based cone-beam forward projection to generate 2D X-ray views from a 3D volume. It projects a head CT from eight angles and compares projections of a 3D angiogram with measured frontal and lateral digital subtraction angiography (DSA).

## Setup

Run these commands from the repository root.

```bash
cd DRR_projection
python -m pip install -r requirements.txt
```

## Example data

| Input | Public source | Save as |
| --- | --- | --- |
| TotalSegmentator head CT, case s1194 | [Head CT](https://huggingface.co/datasets/MedOtter/totalsegmentator-organs/resolve/main/s1194/ct.nii.gz) | `data/head_ct.nii.gz` |
| Ljubljana 3D DSA, subject01, in the xvr release | [3D DSA volume](https://huggingface.co/datasets/eigenvivek/xvr-data/resolve/main/ljubljana/subject01/volume.nii.gz) | `data/subject01/volume.nii.gz` |
| Measured frontal DSA | [Frontal DICOM](https://huggingface.co/datasets/eigenvivek/xvr-data/resolve/main/ljubljana/subject01/xrays/frontal.dcm) | `data/subject01/xrays/frontal.dcm` |
| Measured lateral DSA | [Lateral DICOM](https://huggingface.co/datasets/eigenvivek/xvr-data/resolve/main/ljubljana/subject01/xrays/lateral.dcm) | `data/subject01/xrays/lateral.dcm` |

The included [reference geometry](reference_geometry.json) supplies the released source–detector geometry and poses for the two measured DSA views.

## Run

```bash
python drr_demo.py
```

If the data is elsewhere, use `python drr_demo.py --ct PATH_TO_HEAD_CT --dsa-dir PATH_TO_SUBJECT01`. The inputs use NIfTI for the 3D volumes and DICOM for the two measured views. No GPU is required.

The script writes the following outputs.

| Output | What it contains |
| --- | --- |
| `results/ct_angle_drr.tif` | Eight views of the head CT, spaced 45° apart |
| `results/dsa_angle_drr.tif` | Eight views of the 3D DSA |
| `results/figures/` | CT attenuation and transmission, parallel versus cone beam, magnification, and the frontal/lateral DSA comparison |
| `results/projections.npz` | Projection arrays and processed measured DSA images |
| `results/metrics.json` | Integrator check, projected widths, and image-level normalized cross-correlation |

In the DSA overlay, red shows the simulated projection over the cyan measured image. The script uses the supplied poses for the comparison.

## References

- TotalSegmentator head CT data. [Dataset](https://doi.org/10.5281/zenodo.6802613)
- Ljubljana 3D–2D cerebral angiography. [Dataset](https://lit.fe.uni-lj.si/en/research/resources/3D-2D-GS-CA/)
- Gopalakrishnan et al., *Rapid patient-specific neural networks for X-ray to volume registration*. [Paper](https://doi.org/10.1038/s41586-026-11045-x) · [xvr code](https://github.com/eigenvivek/xvr)
