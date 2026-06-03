from __future__ import annotations

import argparse
import os
from pathlib import Path

mpl_cache = Path(".matplotlib-cache").resolve()
xdg_cache = Path(".cache").resolve()
mpl_cache.mkdir(parents=True, exist_ok=True)
xdg_cache.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(mpl_cache))
os.environ.setdefault("XDG_CACHE_HOME", str(xdg_cache))

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np

from fpm.config import FPMConfig
from fpm.fft import crop_centered, fft2c, ifft2c, write_centered
from fpm.forward import simulate_low_res_images
from fpm.led import center_out_order, filter_valid_leds, make_led_array
from fpm.object import make_complex_object
from fpm.optics import make_circular_pupil
from fpm.reconstruct import initialize_object


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Visualize the FPM phase stitching process.")
    parser.add_argument("--led-size", type=int, default=7, help="Square LED array size, for example 7 means 7x7.")
    parser.add_argument("--iterations", type=int, default=2, help="Number of FPM iterations to visualize.")
    parser.add_argument("--object-step", type=float, default=FPMConfig.object_step, help="Object spectrum update step.")
    parser.add_argument(
        "--object-mode",
        choices=["spotted_phase", "smooth_phase", "pure_amplitude"],
        default=FPMConfig.object_mode,
        help="Synthetic object type.",
    )
    parser.add_argument("--output-dir", type=Path, default=Path("outputs/phase_stitching"))
    return parser.parse_args()


def checkpoint_steps(led_count: int, iterations: int) -> list[int]:
    total = led_count * iterations
    candidates = [
        0,
        1,
        max(2, led_count // 8),
        max(3, led_count // 4),
        max(4, led_count // 2),
        led_count,
        total,
    ]
    return sorted({step for step in candidates if 0 <= step <= total})


def add_pupil_to_coverage(
    coverage: np.ndarray,
    pupil: np.ndarray,
    center_y: int,
    center_x: int,
) -> None:
    half = pupil.shape[0] // 2
    y0, y1 = center_y - half, center_y + half
    x0, x1 = center_x - half, center_x + half
    coverage[y0:y1, x0:x1] += (np.abs(pupil) > 0).astype(np.float64)


def capture_snapshot(
    snapshots: list[dict[str, object]],
    step: int,
    spectrum_est: np.ndarray,
    coverage: np.ndarray,
    covered_centers: list[tuple[int, int]],
    led_count: int,
    current_intensity: np.ndarray | None,
    current_led: tuple[int, int] | None,
) -> None:
    spatial_phase = np.angle(ifft2c(spectrum_est))
    fourier_phase = np.angle(spectrum_est)
    fourier_phase_masked = np.where(coverage > 0, fourier_phase, np.nan)
    if step == 0:
        label = "init"
    elif step < led_count:
        label = f"{step} LED"
    elif step == led_count:
        label = "1 iter"
    else:
        label = f"{step // led_count} iter"

    snapshots.append(
        {
            "step": step,
            "label": label,
            "coverage": coverage.copy(),
            "covered_centers": list(covered_centers),
            "current_intensity": None if current_intensity is None else current_intensity.copy(),
            "current_led": current_led,
            "fourier_phase": fourier_phase_masked,
            "spatial_phase": spatial_phase,
        }
    )


def run_phase_stitching(config: FPMConfig) -> tuple[list[dict[str, object]], np.ndarray]:
    object_hr, _, phase_gt = make_complex_object(config)
    pupil = make_circular_pupil(config)
    leds = filter_valid_leds(make_led_array(config), config)
    images_lr = simulate_low_res_images(object_hr, pupil, leds, config)

    object_est = initialize_object(images_lr, leds, config)
    spectrum_est = fft2c(object_est)
    coverage = np.zeros((config.hr_size, config.hr_size), dtype=np.float64)
    covered_centers: list[tuple[int, int]] = []

    order = center_out_order(leds)
    center = config.hr_size // 2
    pupil_abs2 = np.abs(pupil) ** 2
    pupil_update = np.conj(pupil) / (pupil_abs2 + config.epsilon)

    checkpoints = checkpoint_steps(len(order), config.iterations)
    snapshots: list[dict[str, object]] = []
    if 0 in checkpoints:
        capture_snapshot(snapshots, 0, spectrum_est, coverage, covered_centers, len(order), None, None)

    update_step = 0
    for _ in range(config.iterations):
        for idx in order:
            led = leds[idx]
            cy = center + led.shift_y
            cx = center + led.shift_x

            patch = crop_centered(spectrum_est, cy, cx, config.lr_size)
            low_spectrum = patch * pupil
            low_field = ifft2c(low_spectrum)
            measured_amp = np.sqrt(np.maximum(images_lr[idx], 0.0))
            low_field_updated = measured_amp * np.exp(1j * np.angle(low_field))
            low_spectrum_updated = fft2c(low_field_updated)
            patch_updated = patch + config.object_step * pupil_update * (low_spectrum_updated - low_spectrum)
            write_centered(spectrum_est, patch_updated, cy, cx)

            update_step += 1
            add_pupil_to_coverage(coverage, pupil, cy, cx)
            covered_centers.append((led.shift_x, led.shift_y))
            if update_step in checkpoints:
                capture_snapshot(
                    snapshots,
                    update_step,
                    spectrum_est,
                    coverage,
                    covered_centers,
                    len(order),
                    images_lr[idx],
                    (led.row, led.col),
                )

    return snapshots, phase_gt


def save_process_figure(
    snapshots: list[dict[str, object]],
    phase_gt: np.ndarray,
    config: FPMConfig,
    output_dir: Path,
) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    cols = len(snapshots)
    fig, axes = plt.subplots(5, cols, figsize=(2.75 * cols, 11.0), dpi=180)
    phase_cmap = plt.get_cmap("twilight").copy()
    phase_cmap.set_bad(color="black")
    phase_vmin, phase_vmax = np.percentile(phase_gt, [1.0, 99.0])
    if phase_vmax - phase_vmin < 1e-6:
        phase_vmin, phase_vmax = -0.1, 0.1

    for col, snapshot in enumerate(snapshots):
        label = str(snapshot["label"])
        coverage = snapshot["coverage"]
        current_intensity = snapshot["current_intensity"]
        current_led = snapshot["current_led"]
        fourier_phase = snapshot["fourier_phase"]
        spatial_phase = snapshot["spatial_phase"]

        draw_led_array_axis(axes[0, col], current_led, config)
        axes[0, col].set_title(label)

        draw_frequency_coverage_axis(axes[1, col], coverage, config)

        draw_intensity_axis(axes[2, col], current_intensity)

        axes[3, col].imshow(fourier_phase, cmap=phase_cmap, vmin=-np.pi, vmax=np.pi)
        axes[3, col].axis("off")

        axes[4, col].imshow(spatial_phase, cmap="twilight", vmin=phase_vmin, vmax=phase_vmax)
        axes[4, col].axis("off")

    row_labels = ["LED\narray", "Frequency\ncoverage", "Current LR\nintensity", "Fourier\nphase", "Spatial\nphase"]
    for row, row_label in enumerate(row_labels):
        axes[row, 0].text(
            -0.12,
            0.5,
            row_label,
            transform=axes[row, 0].transAxes,
            rotation=90,
            va="center",
            ha="center",
            fontsize=11,
        )

    fig.suptitle(
        f"FPM Phase Stitching Process ({config.led_rows}x{config.led_cols} LEDs, "
        f"{config.iterations} iterations, {config.object_mode})",
        fontsize=15,
    )
    fig.subplots_adjust(left=0.035, right=0.995, bottom=0.02, top=0.91, wspace=0.08, hspace=0.08)
    fig.savefig(output_dir / "phase_stitching_process.png")
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(7.5, 3.5), dpi=180)
    axes[0].imshow(phase_gt, cmap="twilight", vmin=phase_vmin, vmax=phase_vmax)
    axes[0].set_title("Ground truth phase")
    axes[0].axis("off")
    axes[1].imshow(snapshots[-1]["spatial_phase"], cmap="twilight", vmin=phase_vmin, vmax=phase_vmax)
    axes[1].set_title("Final reconstructed phase")
    axes[1].axis("off")
    fig.tight_layout()
    fig.savefig(output_dir / "phase_truth_vs_reconstruction.png")
    plt.close(fig)


def draw_led_array_axis(ax: plt.Axes, current_led: object, config: FPMConfig) -> None:
    ax.set_facecolor("#101010")
    xs: list[int] = []
    ys: list[int] = []
    colors: list[str] = []
    sizes: list[int] = []

    for row in range(config.led_rows):
        for col in range(config.led_cols):
            xs.append(col)
            ys.append(config.led_rows - 1 - row)
            if current_led == (row, col):
                colors.append("#ffd54a")
                sizes.append(90)
            else:
                colors.append("#6d737c")
                sizes.append(40)

    ax.scatter(xs, ys, s=sizes, c=colors, marker="o", edgecolors="white", linewidths=0.45)
    ax.set_xlim(-0.8, config.led_cols - 0.2)
    ax.set_ylim(-0.8, config.led_rows - 0.2)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.axis("off")


def draw_intensity_axis(ax: plt.Axes, intensity: object) -> None:
    if intensity is None:
        ax.imshow(np.zeros((2, 2)), cmap="gray", vmin=0, vmax=1)
        ax.axis("off")
        return

    intensity_array = np.asarray(intensity, dtype=np.float64)
    display = np.sqrt(np.maximum(intensity_array, 0.0))
    lo, hi = np.percentile(display, [1.0, 99.5])
    display = np.clip((display - lo) / (hi - lo + 1e-12), 0.0, 1.0)
    ax.imshow(display, cmap="gray")
    ax.axis("off")


def draw_frequency_coverage_axis(ax: plt.Axes, coverage: np.ndarray, config: FPMConfig) -> None:
    limit = config.hr_size // 2
    coverage_display = np.log1p(np.asarray(coverage, dtype=np.float64))
    ax.imshow(
        coverage_display,
        extent=(-limit, limit, -limit, limit),
        origin="lower",
        cmap="magma",
        vmin=0,
        vmax=max(float(np.max(coverage_display)), 1e-12),
    )
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(-limit, limit)
    ax.set_ylim(-limit, limit)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.axis("off")


def main() -> None:
    args = parse_args()
    config = FPMConfig(
        led_rows=args.led_size,
        led_cols=args.led_size,
        iterations=args.iterations,
        object_step=args.object_step,
        object_mode=args.object_mode,
        output_dir=args.output_dir,
    )
    config.validate()

    print(f"Visualizing phase stitching for {config.led_rows}x{config.led_cols} LEDs...")
    snapshots, phase_gt = run_phase_stitching(config)
    save_process_figure(snapshots, phase_gt, config, args.output_dir)
    print(f"Saved phase stitching figure to {args.output_dir / 'phase_stitching_process.png'}")
    print(f"Saved phase comparison figure to {args.output_dir / 'phase_truth_vs_reconstruction.png'}")


if __name__ == "__main__":
    main()
