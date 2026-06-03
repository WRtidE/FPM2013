from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # 使用非交互式后端，避免显示窗口

import matplotlib.pyplot as plt
import numpy as np

from .config import FPMConfig
from .led import LEDInfo


def ensure_output_dirs(config: FPMConfig) -> tuple[Path, Path]:
    """确保输出目录（figures 和 data）存在，不存在则创建。

    Args:
        config: FPM 配置。

    Returns:
        (figures 目录, data 目录) 路径对。
    """
    figures = config.output_dir / "figures"
    data = config.output_dir / "data"
    figures.mkdir(parents=True, exist_ok=True)
    data.mkdir(parents=True, exist_ok=True)
    return figures, data


def _save_image(array: np.ndarray, path: Path, cmap: str = "gray", title: str | None = None) -> None:
    """保存单张图像到文件。

    Args:
        array: 图像数组。
        path: 保存路径。
        cmap: 颜色映射。
        title: 图像标题（可选）。
    """
    plt.figure(figsize=(5, 5), dpi=160)
    plt.imshow(array, cmap=cmap)
    plt.axis("off")
    if title:
        plt.title(title)
    plt.tight_layout(pad=0)
    plt.savefig(path, bbox_inches="tight", pad_inches=0.02)
    plt.close()


def normalize_display(image: np.ndarray, low: float = 1.0, high: float = 99.0) -> np.ndarray:
    """百分位归一化：将图像缩放到 [0,1]，裁掉异常值。

    Args:
        image: 输入图像。
        low: 下分位数百分位（默认 1%）。
        high: 上分位数百分位（默认 99%）。

    Returns:
        归一化后的图像。
    """
    image = np.asarray(image, dtype=np.float64)
    lo, hi = np.percentile(image, [low, high])
    return np.clip((image - lo) / (hi - lo + 1e-12), 0.0, 1.0)


def save_results(
    object_truth: np.ndarray,
    amplitude_truth: np.ndarray,
    phase_truth: np.ndarray,
    images_lr: np.ndarray,
    object_rec: np.ndarray,
    pupil: np.ndarray,
    leds: list[LEDInfo],
    history: dict[str, list[float]],
    config: FPMConfig,
) -> None:
    """保存仿真结果：NPZ 数据文件 + 可视化图像。

    保存内容：
    - NPZ：真值、LR 图像、重建结果、光瞳、误差曲线、LED 偏移。
    - PNG：振幅真值、相位真值、中心 LR、暗场 LR、重建振幅、
      重建相位、重建频谱、傅立叶覆盖图、收敛曲线。

    Args:
        object_truth: 真实复振幅物体。
        amplitude_truth: 真实振幅。
        phase_truth: 真实相位。
        images_lr: 低分辨率图像序列。
        object_rec: 重建复振幅物体。
        pupil: 光瞳函数。
        leds: LED 信息列表。
        history: 误差历史记录。
        config: FPM 配置。
    """
    figures, data = ensure_output_dirs(config)
    # 保存数值数据
    np.savez_compressed(
        data / "fpm_simulation.npz",
        object_truth=object_truth,
        amplitude_truth=amplitude_truth,
        phase_truth=phase_truth,
        images_lr=images_lr,
        object_rec=object_rec,
        pupil=pupil,
        errors=np.asarray(history["relative_amplitude_error"]),
        led_shifts=np.asarray([[led.shift_y, led.shift_x] for led in leds]),
    )

    # 确定中心 LED 和最远 LED
    center_idx = min(range(len(leds)), key=lambda idx: leds[idx].shift_x**2 + leds[idx].shift_y**2)
    dark_idx = max(range(len(leds)), key=lambda idx: leds[idx].shift_x**2 + leds[idx].shift_y**2)

    rec_amp = normalize_display(np.abs(object_rec))

    # 保存各类可视化图像
    _save_image(amplitude_truth, figures / "object_amplitude_gt.png", "gray", "Ground truth amplitude")
    _save_image(phase_truth, figures / "object_phase_gt.png", "twilight", "Ground truth phase")
    _save_image(images_lr[center_idx], figures / "central_lr.png", "gray", "Center LED image")
    _save_image(images_lr[dark_idx], figures / "darkfield_lr.png", "gray", "High-angle LED image")
    _save_image(rec_amp, figures / "reconstruction_amplitude.png", "gray", "Reconstructed amplitude")
    _save_image(np.angle(object_rec), figures / "reconstruction_phase.png", "twilight", "Reconstructed phase")
    _save_image(np.log1p(np.abs(np.fft.fftshift(np.fft.fft2(object_rec)))), figures / "reconstruction_spectrum.png", "magma", "Spectrum")

    save_coverage(figures / "fourier_coverage.png", leds, config)
    save_error_curve(figures / "error_curve.png", history)


def save_coverage(path: Path, leds: list[LEDInfo], config: FPMConfig) -> None:
    """绘制并保存傅立叶覆盖图：每个 LED 对应的光瞳在频谱中的位置。

    Args:
        path: 保存路径。
        leds: LED 信息列表。
        config: FPM 配置。
    """
    fig, ax = plt.subplots(figsize=(6, 6), dpi=160)
    pupil_radius = (config.na_obj / config.wavelength_um) / config.df_hr
    for led in leds:
        circle = plt.Circle((led.shift_x, led.shift_y), pupil_radius, fill=False, alpha=0.35, linewidth=0.8)
        ax.add_patch(circle)
    limit = config.hr_size // 2
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(-limit, limit)
    ax.set_ylim(-limit, limit)
    ax.set_xlabel("Frequency shift x [pixels]")
    ax.set_ylabel("Frequency shift y [pixels]")
    ax.set_title("Fourier coverage")
    ax.grid(True, alpha=0.25)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def save_error_curve(path: Path, history: dict[str, list[float]]) -> None:
    """绘制并保存 FPM 迭代收敛曲线。

    Args:
        path: 保存路径。
        history: 误差历史记录。
    """
    fig, ax = plt.subplots(figsize=(6, 4), dpi=160)
    errors = history["relative_amplitude_error"]
    ax.plot(np.arange(1, len(errors) + 1), errors, marker="o", linewidth=1.5, markersize=3)
    ax.set_xlabel("Iteration")
    ax.set_ylabel("Relative amplitude error")
    ax.set_title("FPM convergence")
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
