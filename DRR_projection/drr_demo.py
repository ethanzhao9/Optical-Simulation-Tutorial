"""Generate DRRs from real head CT and 3D DSA on a CPU.

Run from any directory. Default inputs are stored under the tutorial's data directory.
Dependencies: numpy, scipy, nibabel, pydicom, matplotlib, tifffile.
All distances use millimetres, and all 3D points use centered RAS coordinates.
"""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import nibabel as nib
import numpy as np
import pydicom
import tifffile
from scipy.ndimage import map_coordinates


HERE = Path(__file__).resolve().parent
DEFAULT_DATA = HERE / "data"
MU_WATER = 0.020  # mm^-1, illustrative monoenergetic approximation


def load_volume(path):
    image = nib.load(path)
    volume = np.ascontiguousarray(image.get_fdata(dtype=np.float32))
    affine = image.affine.copy()
    center = affine[:3, :3] @ ((np.array(volume.shape) - 1) / 2) + affine[:3, 3]
    # Match the centered coordinate convention used by the reference poses.
    affine[:3, 3] -= center
    return volume, affine


def hu_to_mu(hu, mu_water=MU_WATER):
    """Approximate linear attenuation from HU at a fixed effective energy."""
    return np.maximum(0, mu_water * (1 + hu / 1000)).astype(np.float32)


def crop_nonzero(volume, affine, padding=2):
    """Crop empty margins, maintaining the original world coordinates."""
    support = np.nonzero(volume)
    low = np.maximum([a.min() for a in support] - np.array([padding] * 3), 0)
    high = np.minimum([a.max() for a in support] + np.array([padding + 1] * 3), volume.shape)
    crop = volume[tuple(slice(a, b) for a, b in zip(low, high))]
    cropped_affine = affine.copy()
    cropped_affine[:3, 3] += affine[:3, :3] @ low
    return np.ascontiguousarray(crop), cropped_affine


def detector_grid(height, width, pitch_x, pitch_y=None):
    pitch_y = pitch_x if pitch_y is None else pitch_y
    u = (np.arange(width) - (width - 1) / 2) * pitch_x
    v = ((height - 1) / 2 - np.arange(height)) * pitch_y
    return np.meshgrid(u, v)


def camera_rays(angle_deg, shape, pitch, sod, sdd, parallel=False):
    """Return source and end points for every ray, in world coordinates.

    0 degrees: source along +Y; 90 degrees: source along -X.
    The rotation axis is +Z. At all angles the image vertical is +Z.
    For parallel projection, pitch denotes the ray spacing at the isocenter.
    """
    height, width = shape
    angle = np.deg2rad(angle_deg)
    outward = np.array([-np.sin(angle), np.cos(angle), 0.0])
    right = np.array([np.cos(angle), np.sin(angle), 0.0])
    up = np.array([0.0, 0.0, 1.0])
    u, v = detector_grid(height, width, pitch)
    plane = u[..., None] * right + v[..., None] * up
    if parallel:
        origins = plane + outward * sod
        targets = plane - outward * (sdd - sod)
    else:
        origins = np.broadcast_to(outward * sod, plane.shape)
        targets = plane - outward * (sdd - sod)
    return origins, targets


def reference_rays(record, downsample=4):
    """Decode the supplied xvr reference pose and original detector geometry."""
    K = record["intrinsics"]
    height = K["height"] // downsample
    width = K["width"] // downsample
    u, v = detector_grid(height, width, K["delx"] * downsample, K["dely"] * downsample)
    # Match DiffDRR 0.6.0 and xvr's rendering convention: AP reorientation,
    # X axis not reversed, and negate the stored horizontal principal-point
    # offset when constructing physical detector coordinates (xvr Register).
    ap = np.array([[1, 0, 0, 0], [0, 0, -1, 0], [0, 1, 0, 0], [0, 0, 0, 1]])
    transform = np.asarray(record["pose"], dtype=np.float64) @ ap
    detector = np.stack([u - K["x0"], v + K["y0"], np.full_like(u, K["sdd"])], axis=-1)
    source = transform[:3, 3]
    target = detector @ transform[:3, :3].T + source
    return np.broadcast_to(source, target.shape), target


def ray_box_intersection(origins, directions, ray_lengths, shape):
    """Intersect rays with the voxel grid in index coordinates, in mm."""
    start = np.zeros(len(origins), dtype=np.float32)
    end = ray_lengths.astype(np.float32, copy=True)
    valid = np.ones(len(origins), dtype=bool)
    for axis, size in enumerate(shape):
        origin = origins[:, axis]
        direction = directions[:, axis]
        parallel = np.abs(direction) < 1e-10
        valid &= ~parallel | ((origin >= -0.5) & (origin <= size - 0.5))
        safe_direction = np.where(parallel, 1.0, direction)
        a = (-0.5 - origin) / safe_direction
        b = (size - 0.5 - origin) / safe_direction
        start = np.maximum(start, np.where(parallel, -np.inf, np.minimum(a, b)))
        end = np.minimum(end, np.where(parallel, np.inf, np.maximum(a, b)))
    return start, end, valid & (end > start)


def project(volume, affine, origins, targets, step_mm=0.75, batch_size=1536):
    """Approximate the line integral with midpoint sampling and trilinear interpolation.

    Each ray is clipped to the image box. Integration lengths are measured in
    world millimetres even when the voxel spacing is anisotropic.
    """
    shape = targets.shape[:2]
    sources = origins.reshape(-1, 3)
    endpoints = targets.reshape(-1, 3)
    inverse = np.linalg.inv(affine).astype(np.float32)
    output = np.zeros(len(sources), dtype=np.float32)
    for first in range(0, len(sources), batch_size):
        last = min(first + batch_size, len(sources))
        source = sources[first:last].astype(np.float32)
        vector = endpoints[first:last].astype(np.float32) - source
        lengths = np.linalg.norm(vector, axis=1)
        if np.any(lengths <= 0):
            raise ValueError("Ray source and endpoint must be distinct.")
        unit_direction = vector / lengths[:, None]
        index_origins = source @ inverse[:3, :3].T + inverse[:3, 3]
        index_directions = unit_direction @ inverse[:3, :3].T
        enter, leave, hit = ray_box_intersection(
            index_origins, index_directions, lengths, volume.shape
        )
        if not hit.any():
            continue
        distance = leave[hit] - enter[hit]
        count = max(1, int(np.ceil(distance.max() / step_mm)))
        fraction = (np.arange(count, dtype=np.float32) + 0.5) / count
        positions = enter[hit, None] + distance[:, None] * fraction[None, :]
        sample_coords = (
            index_origins[hit, :, None]
            + index_directions[hit, :, None] * positions[:, None, :]
        )
        values = map_coordinates(
            volume, sample_coords.transpose(1, 0, 2),
            order=1, mode="grid-constant", cval=0, prefilter=False,
        )
        output[first:last][hit] = values.sum(axis=-1) * distance / count
    return output.reshape(shape)


def render(volume, affine, angle, shape=(320, 320), pitch=1.35, sod=750, sdd=1000,
           step=0.75, parallel=False):
    origins, targets = camera_rays(angle, shape, pitch, sod, sdd, parallel)
    return project(volume, affine, origins, targets, step_mm=step)


def display_scale(image, percentile=99.5):
    positive = image[image > 0]
    upper = np.percentile(positive, percentile) if positive.size else 1.0
    return np.clip(image / max(upper, 1e-8), 0, 1)


def draw_image(ax, image, title, *, vmax=None, cmap="gray", vmin=0, normalized=False,
               aspect="equal", origin="upper"):
    ax.imshow(display_scale(image) if normalized else image, cmap=cmap,
              vmin=vmin, vmax=1 if normalized else vmax, aspect=aspect,
              origin=origin, interpolation="nearest")
    ax.set_title(title, fontsize=12, pad=9)
    ax.set_axis_off()


def save_figure(fig, folder, filename):
    fig.savefig(folder / filename, dpi=180, bbox_inches="tight", pad_inches=0.14, facecolor="white")
    plt.close(fig)


def draw_dsa_comparison(axes, measured, simulated, view):
    """Show the image pair and a red DRR over a muted cyan measured image."""
    sim_display = display_scale(simulated) ** 0.65
    real_display = display_scale(measured, percentile=99.7) ** 0.65
    draw_image(axes[0], real_display, f"Measured · {view}", vmax=1)
    draw_image(axes[1], sim_display, "Reference-pose DRR", vmax=1)

    cyan = real_display[..., None] * np.array([0.02, 0.72, 0.8])
    red = np.array([1.0, 0.15, 0.09])
    red_alpha = (0.96 * sim_display ** 0.60)[..., None]
    overlay = (1 - red_alpha) * cyan + red_alpha * red
    axes[2].imshow(overlay, interpolation="nearest")
    axes[2].set_title("Overlay · red DRR on cyan measured", fontsize=11)
    axes[2].set_axis_off()


def ncc(a, b):
    a = a.astype(np.float64) - np.mean(a)
    b = b.astype(np.float64) - np.mean(b)
    return float(np.sum(a * b) / np.sqrt(np.sum(a * a) * np.sum(b * b)))


def real_dsa(path, downsample=4):
    """Convert released DICOM dark-vessel intensities into a bright-vessel display."""
    image = pydicom.dcmread(path).pixel_array.astype(np.float32)
    # Reproduce the xvr-style log display after background subtraction.
    values = (image - image.min()) / (image.max() - image.min())
    bins = np.bincount(image.astype(np.int64).ravel())
    mode = (bins.argmax() - image.min()) / (image.max() - image.min())
    values = np.clip(values - mode, -1, 0) + 1
    absorption = np.log(2.0) - np.log1p(values)
    h, w = absorption.shape
    return absorption.reshape(h // downsample, downsample, w // downsample, downsample).mean((1, 3))


def verify_integrator():
    """A 20-mm uniform slab gives an analytical line integral of 0.4."""
    test = np.zeros((40, 40, 40), dtype=np.float32)
    test[:, 10:30, :] = MU_WATER
    affine = np.eye(4)
    affine[:3, 3] = -19.5
    source = np.array([[[0., 100., 0.]]])
    target = np.array([[[0., -100., 0.]]])
    result = float(project(test, affine, source, target, step_mm=0.1)[0, 0])
    expected = 20 * MU_WATER
    assert abs(result - expected) < 1e-3, (result, expected)
    return {"slab_expected": expected, "slab_simulated": result}


def write_stack(path, frames, pitch_mm):
    tifffile.imwrite(path, np.stack(frames).astype(np.float32), imagej=True,
                     photometric="minisblack", resolution=(1 / pitch_mm, 1 / pitch_mm),
                     metadata={"axes": "ZYX", "unit": "mm"})


def draw_geometry(ax, parallel):
    source_x, detector_x = 0., 10.
    isocenter_x = 7.5
    ax.add_patch(plt.Rectangle((isocenter_x - 1.1, -1.5), 2.2, 3.0,
                              facecolor="#e4edf3", edgecolor="#42667c", lw=1.5))
    for dy in np.linspace(-3, 3, 7):
        end_y = dy * 0.75 if parallel else dy
        start_y = end_y if parallel else 0
        ax.plot([source_x, detector_x], [start_y, end_y], color="#d67930", alpha=0.8, lw=1.05)
    ax.plot([detector_x, detector_x], [-3.4, 3.4], color="#274e72", lw=4)
    ax.plot([0, 10], [0, 0], color="#526171", lw=0.8, ls="--", zorder=0)
    if not parallel:
        ax.scatter([0], [0], s=40, color="#d67930", zorder=6)
    ax.text(isocenter_x, 2.9, "Volume", ha="center", fontsize=10, color="#284052")
    ax.text(10, -3.85, "Detector", ha="center", fontsize=9, color="#284052")
    ax.text(0, -3.85, "Parallel rays" if parallel else "Point source", ha="center", fontsize=9)
    ax.set(xlim=(-1.1, 11.1), ylim=(-4.1, 4.1), aspect="equal")
    ax.axis("off")
    ax.set_title("Parallel beam" if parallel else "Cone beam", fontsize=13)


def simulate(ct_file, dsa_dir, geometry_file, out):
    figures = out / "figures"
    figures.mkdir(parents=True, exist_ok=True)
    arrays = {}
    metrics = verify_integrator()
    print("Analytical slab test:", metrics, flush=True)

    ct, ct_affine = load_volume(ct_file)
    ct_spacing = np.linalg.norm(ct_affine[:3, :3], axis=0)
    mu = hu_to_mu(ct)
    metrics["ct"] = {"shape_xyz": list(ct.shape), "spacing_mm": ct_spacing.tolist(),
                     "hu_min": float(ct.min()), "hu_max": float(ct.max())}
    pitch = 1.35
    print("Experiment 1: CT attenuation and transmission", flush=True)
    cone = render(mu, ct_affine, 0, pitch=pitch)
    transmission = np.exp(-cone)
    arrays.update(ct_line_integral=cone, ct_transmission=transmission)
    fig, ax = plt.subplots(1, 5, figsize=(16, 4.2), layout="constrained")
    mid = np.array(ct.shape) // 2
    for a, slice_data, title in [
        (ax[0], ct[:, :, mid[2]].T, "Axial CT"),
        (ax[1], ct[:, mid[1], :].T, "Coronal CT"),
        (ax[2], ct[mid[0], :, :].T, "Sagittal CT"),
    ]:
        draw_image(a, slice_data, title, vmin=-150, vmax=1000, origin="lower")
    draw_image(ax[3], cone, "Line integral  p", vmax=cone.max())
    draw_image(ax[4], transmission, "Transmission  I / I0", vmax=1)
    save_figure(fig, figures, "01_ct_attenuation.png")
    metrics["ct"].update(central_ray_integral=float(cone[159:161, 159:161].mean()),
                         central_ray_transmission=float(transmission[159:161, 159:161].mean()))

    print("Experiment 2: parallel vs. cone beam", flush=True)
    parallel_pitch = pitch * 750 / 1000
    parallel = render(mu, ct_affine, 0, pitch=parallel_pitch, parallel=True)
    arrays["ct_parallel"] = parallel
    fig, ax = plt.subplots(2, 3, figsize=(11, 7.5), layout="constrained")
    draw_geometry(ax[0, 0], parallel=True)
    draw_geometry(ax[0, 1], parallel=False)
    ax[0, 2].axis("off")
    ax[0, 2].text(0.06, 0.76, "Same pixel spacing\nat the isocenter", fontsize=15, weight="bold", va="top")
    ax[0, 2].text(0.06, 0.52, "Parallel: 1.0125 mm\nCone: 1.35 mm detector\nSID = 1000 mm\nSOD = 750 mm", fontsize=11, va="top", linespacing=1.6)
    upper = max(parallel.max(), cone.max())
    draw_image(ax[1, 0], parallel, "Parallel projection", vmax=upper)
    draw_image(ax[1, 1], cone, "Cone projection", vmax=upper)
    diff = cone - parallel
    limits = np.percentile(np.abs(diff), 99.5)
    artist = ax[1, 2].imshow(diff, cmap="RdBu_r", vmin=-limits, vmax=limits)
    ax[1, 2].set_title("Cone − parallel", fontsize=12)
    ax[1, 2].set_axis_off()
    fig.colorbar(artist, ax=ax[1, 2], shrink=.8, label="Difference in p")
    save_figure(fig, figures, "02_parallel_vs_cone.png")
    metrics["parallel_cone_ncc"] = ncc(parallel, cone)

    print("Experiment 3: C-arm angle and magnification", flush=True)
    angles = [0, 45, 90, 135, 180, 225, 270, 315]
    ct_angles = [cone if angle == 0 else render(mu, ct_affine, angle, pitch=pitch) for angle in angles]
    arrays["ct_angle_deg"] = np.asarray(angles)
    arrays["ct_angle_integrals"] = np.stack(ct_angles)
    fig, axes = plt.subplots(2, 4, figsize=(13, 7.2), layout="constrained")
    upper = max(a.max() for a in ct_angles)
    for ax, angle, image in zip(axes.flat, angles, ct_angles):
        draw_image(ax, image, f"{angle}°", vmax=upper)
    save_figure(fig, figures, "03_ct_angles.png")
    write_stack(out / "ct_angle_drr.tif", ct_angles, pitch)

    sods = [600, 750, 850]
    distances = [render(mu, ct_affine, 0, pitch=pitch, sod=sod) if sod != 750 else cone for sod in sods]
    arrays["ct_sod_mm"] = np.asarray(sods)
    arrays["ct_distance_integrals"] = np.stack(distances)
    fig, axes = plt.subplots(1, 3, figsize=(10.6, 4), layout="constrained")
    upper = max(a.max() for a in distances)
    widths = []
    for ax, sod, image in zip(axes, sods, distances):
        m = 1000 / sod
        draw_image(ax, image, f"SOD = {sod} mm  |  M = {m:.2f}×", vmax=upper)
        # Width in pixels of the attenuation support at one fixed row.
        occupied = np.flatnonzero(image[image.shape[0] // 2] > 0.5)
        widths.append(int(occupied[-1] - occupied[0] + 1) if occupied.size else 0)
    save_figure(fig, figures, "04_magnification.png")
    metrics["magnification"] = [{"sod_mm": sod, "sdd_mm": 1000, "isocenter_M": 1000/sod,
                                  "central_row_width_px_at_p_gt_0_5": width}
                                 for sod, width in zip(sods, widths)]

    print("Experiment 4: 3D DSA data", flush=True)
    dsa, dsa_affine = load_volume(dsa_dir / "volume.nii.gz")
    metrics["dsa"] = {"shape_xyz": list(dsa.shape),
                      "spacing_mm": np.linalg.norm(dsa_affine[:3, :3], axis=0).tolist(),
                      "nonzero_fraction": float(np.count_nonzero(dsa) / dsa.size),
                      "nonzero_min": float(dsa[dsa > 0].min()), "max": float(dsa.max())}
    # For subtraction angiography, values are uncalibrated positive contrast.
    # Normalize them as relative contrast coefficients, not CT Hounsfield units.
    dsa = np.maximum(dsa, 0)
    dsa /= dsa.max()
    cropped_dsa, cropped_affine = crop_nonzero(dsa, dsa_affine)
    dsa_angles = [render(cropped_dsa, cropped_affine, angle, shape=(320, 320),
                         pitch=1.1, sod=750, sdd=1200, step=.30) for angle in angles]
    arrays["dsa_angle_deg"] = np.asarray(angles)
    arrays["dsa_angle_integrals"] = np.stack(dsa_angles)
    fig, axes = plt.subplots(2, 3, figsize=(10.8, 7.2), layout="constrained")
    draw_image(axes[0, 0], dsa.max(axis=1).T[::-1, ::-1], "3D DSA · coronal MIP", normalized=True)
    draw_image(axes[0, 1], dsa.max(axis=0).T[::-1], "3D DSA · sagittal MIP", normalized=True)
    draw_image(axes[0, 2], dsa.max(axis=2).T, "3D DSA · axial MIP", normalized=True)
    vmax = np.percentile(np.concatenate([dsa_angles[i][dsa_angles[i] > 0] for i in [0, 1, 2]]), 99.5)
    for ax, idx in zip(axes[1], [0, 1, 2]):
        # Shared square-root display window to reveal thinner branches.
        display = np.sqrt(np.clip(dsa_angles[idx] / vmax, 0, 1))
        draw_image(ax, display, f"Ray integral · {angles[idx]}°", vmax=1)
    save_figure(fig, figures, "05_dsa_angle_projections.png")
    write_stack(out / "dsa_angle_drr.tif", dsa_angles, 1.1)
    del dsa

    print("Experiment 5: reference-pose DRR vs. acquired DSA", flush=True)
    geometry = json.loads(geometry_file.read_text(encoding="utf-8"))["views"]
    fig, axes = plt.subplots(2, 3, figsize=(12, 7.4), layout="constrained")
    metrics["real_dsa_comparison"] = {}
    for position, view in enumerate(["frontal", "lateral"]):
        origins, targets = reference_rays(geometry[view])
        simulated = project(cropped_dsa, cropped_affine, origins, targets, step_mm=.25)
        real = real_dsa(dsa_dir / "xrays" / f"{view}.dcm")
        assert simulated.shape == real.shape
        arrays.update({f"{view}_real_dsa": real, f"{view}_reference_drr": simulated})
        draw_dsa_comparison(axes[position], real, simulated, view)
        K = geometry[view]["intrinsics"]
        metrics["real_dsa_comparison"][view] = {
            "width": int(real.shape[1]), "height": int(real.shape[0]),
            "sdd_mm": K["sdd"], "native_pitch_mm": K["delx"],
            "render_pitch_mm": K["delx"] * 4, "full_image_ncc": ncc(real, simulated),
        }
        print(view, metrics["real_dsa_comparison"][view], flush=True)
    save_figure(fig, figures, "06_real_dsa_comparison.png")
    np.savez_compressed(out / "projections.npz", **arrays)
    (out / "metrics.json").write_text(json.dumps(metrics, indent=2), encoding="utf-8")
    print("Completed:", out, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ct", type=Path, default=DEFAULT_DATA / "head_ct.nii.gz")
    parser.add_argument("--dsa-dir", type=Path, default=DEFAULT_DATA / "subject01")
    parser.add_argument("--geometry", type=Path, default=HERE / "reference_geometry.json")
    parser.add_argument("--out", type=Path, default=HERE / "results")
    args = parser.parse_args()
    simulate(args.ct, args.dsa_dir, args.geometry, args.out)


if __name__ == "__main__":
    main()
