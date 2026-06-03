"""LED 阵列尺寸对比脚本：用不同大小的 LED 阵列分别运行 FPM 仿真，
对比重建质量（振幅/相位 RMSE）和傅立叶覆盖范围。

用法示例：
    python compare_led_sizes.py
    python compare_led_sizes.py --sizes 3x3 5x5 7x7 9x9
    python compare_led_sizes.py --object-mode pure_amplitude --output-dir outputs/pure_amp
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path

# 设置 matplotlib 缓存目录到当前项目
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
from fpm.forward import simulate_low_res_images
from fpm.led import filter_valid_leds, make_led_array
from fpm.metrics import amplitude_rmse, phase_rmse
from fpm.object import make_complex_object
from fpm.optics import make_circular_pupil
from fpm.reconstruct import reconstruct_fpm
from fpm.visualize import normalize_display, save_results


def parse_size(text: str) -> tuple[int, int]:
    """解析 '3x3' 或 '3*3' 格式的尺寸字符串为 (rows, cols) 元组。"""
    normalized = text.lower().replace("*", "x")
    parts = normalized.split("x")
    if len(parts) != 2:
        raise argparse.ArgumentTypeError("尺寸格式必须为 9x9。")
    rows, cols = int(parts[0]), int(parts[1])
    if rows <= 0 or cols <= 0:
        raise argparse.ArgumentTypeError("LED 行数和列数必须为正数。")
    return rows, cols


def parse_args() -> argparse.Namespace:
    """解析命令行参数。"""
    parser = argparse.ArgumentParser(description="对比不同 LED 阵列尺寸的 FPM 重建质量。")
    parser.add_argument(
        "--sizes",
        nargs="+",
        type=parse_size,
        default=[(3, 3), (9, 9), (15, 15)],
        help="LED 阵列尺寸列表，例如：--sizes 3x3 9x9 15x15",
    )
    parser.add_argument("--iterations", type=int, default=30, help="每种尺寸的 FPM 迭代次数。")
    parser.add_argument("--object-step", type=float, default=FPMConfig.object_step, help="频谱更新步长。")
    parser.add_argument("--output-dir", type=Path, default=Path("outputs/led_size_comparison"))
    parser.add_argument(
        "--object-mode",
        choices=["spotted_phase", "smooth_phase", "pure_amplitude"],
        default=FPMConfig.object_mode,
        help="合成物体类型。",
    )
    return parser.parse_args()


def run_one(rows: int, cols: int, iterations: int, output_root: Path, object_mode: str, object_step: float) -> dict[str, object]:
    """运行单个 LED 尺寸的完整 FPM 仿真。

    Args:
        rows: LED 行数。
        cols: LED 列数。
        iterations: 迭代次数。
        output_root: 输出根目录。
        object_mode: 合成物体类型。

    Returns:
        包含重建结果和指标的字典。
    """
    label = f"{rows}x{cols}"
    config = FPMConfig(
        led_rows=rows,
        led_cols=cols,
        iterations=iterations,
        object_step=object_step,
        object_mode=object_mode,
        output_dir=output_root / f"led_{label}",
    )
    config.validate()

    # 仿真流程
    object_hr, amplitude_gt, phase_gt = make_complex_object(config)
    pupil = make_circular_pupil(config)
    leds = filter_valid_leds(make_led_array(config), config)
    images_lr = simulate_low_res_images(object_hr, pupil, leds, config)
    object_rec, history = reconstruct_fpm(images_lr, pupil, leds, config)

    amp_error = amplitude_rmse(object_rec, amplitude_gt)
    ph_error = phase_rmse(object_rec, phase_gt)
    save_results(
        object_truth=object_hr,
        amplitude_truth=amplitude_gt,
        phase_truth=phase_gt,
        images_lr=images_lr,
        object_rec=object_rec,
        pupil=pupil,
        leds=leds,
        history=history,
        config=config,
    )

    center_idx = min(range(len(leds)), key=lambda idx: leds[idx].shift_x**2 + leds[idx].shift_y**2)
    rec_amp = normalize_display(np.abs(object_rec))
    rec_phase = np.angle(object_rec)
    return {
        "label": label,
        "config": config,
        "leds": leds,
        "led_count": len(leds),
        "images_lr": images_lr,
        "central_lr": images_lr[center_idx],
        "object_rec": object_rec,
        "rec_amp": rec_amp,
        "rec_phase": rec_phase,
        "history": history,
        "amplitude_rmse": amp_error,
        "phase_rmse": ph_error,
        "final_error": history["relative_amplitude_error"][-1],
        "synthetic_na": config.synthetic_na,
        "max_illumination_na": config.max_illumination_na,
        "object_mode": config.object_mode,
    }


def save_metrics(results: list[dict[str, object]], path: Path) -> None:
    """将各尺寸的指标保存为 CSV 文件。

    Args:
        results: 各尺寸的仿真结果列表。
        path: CSV 文件保存路径。
    """
    lines = [
        "led_size,led_count,max_illumination_na,synthetic_na,final_relative_amplitude_error,amplitude_rmse,phase_rmse_rad"
    ]
    for result in results:
        lines.append(
            ",".join(
                [
                    str(result["label"]),
                    str(result["led_count"]),
                    f"{result['max_illumination_na']:.6f}",
                    f"{result['synthetic_na']:.6f}",
                    f"{result['final_error']:.8f}",
                    f"{result['amplitude_rmse']:.8f}",
                    f"{result['phase_rmse']:.8f}",
                ]
            )
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def save_comparison_figure(results: list[dict[str, object]], output_root: Path) -> None:
    """生成并保存对比图：每行一种 LED 尺寸，列依次为傅立叶覆盖图、
    中心 LR 图像、重建振幅、重建相位、收敛曲线。

    Args:
        results: 各尺寸的仿真结果列表。
        output_root: 输出目录。
    """
    rows = len(results)
    fig, axes = plt.subplots(rows, 5, figsize=(16, 3.4 * rows), dpi=170)
    if rows == 1:
        axes = np.expand_dims(axes, axis=0)

    for row, result in enumerate(results):
        label = result["label"]
        final_error = float(result["final_error"])
        amp_rmse = float(result["amplitude_rmse"])
        phase_rmse = float(result["phase_rmse"])
        synthetic_na = float(result["synthetic_na"])

        # 傅立叶覆盖图
        draw_coverage_axis(axes[row, 0], result["leds"], result["config"])
        axes[row, 0].set_title(f"{label} coverage")

        # 中心 LR 图像
        axes[row, 1].imshow(result["central_lr"], cmap="gray")
        axes[row, 1].set_title("Center LR")

        # 重建振幅
        axes[row, 2].imshow(result["rec_amp"], cmap="gray")
        axes[row, 2].set_title(f"Amplitude\nRMSE {amp_rmse:.3f}")

        # 重建相位
        axes[row, 3].imshow(result["rec_phase"], cmap="twilight")
        axes[row, 3].set_title(f"Phase\nRMSE {phase_rmse:.3f} rad")

        # 收敛曲线
        errors = result["history"]["relative_amplitude_error"]
        axes[row, 4].plot(np.arange(1, len(errors) + 1), errors, linewidth=1.6)
        axes[row, 4].set_title(f"Error {final_error:.2e}\nSyn NA {synthetic_na:.3f}")
        axes[row, 4].set_xlabel("Iteration")
        axes[row, 4].set_ylabel("Rel. amp. error")
        axes[row, 4].grid(True, alpha=0.3)

        for col in range(1, 4):
            axes[row, col].axis("off")

    object_mode = results[0]["object_mode"] if results else ""
    fig.suptitle(f"LED Array Size Comparison ({object_mode})", fontsize=16)
    fig.tight_layout(rect=(0, 0, 1, 0.975))
    fig.savefig(output_root / "led_size_comparison.png")
    plt.close(fig)


def draw_coverage_axis(ax: plt.Axes, leds: object, config: object) -> None:
    """在给定的 Axes 上绘制傅立叶覆盖图（各 LED 对应的光瞳圆）。

    Args:
        ax: matplotlib Axes 对象。
        leds: LED 信息列表。
        config: FPM 配置。
    """
    pupil_radius = (config.na_obj / config.wavelength_um) / config.df_hr
    for led in leds:
        circle = plt.Circle((led.shift_x, led.shift_y), pupil_radius, fill=False, alpha=0.42, linewidth=0.8)
        ax.add_patch(circle)
    limit = config.hr_size // 2
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(-limit, limit)
    ax.set_ylim(-limit, limit)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.grid(True, alpha=0.2)


def main() -> None:
    """主函数：遍历各 LED 尺寸运行仿真，保存结果和对比图。"""
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    results = []
    for rows, cols in args.sizes:
        print(f"正在运行 {rows}x{cols} LED 阵列...")
        result = run_one(rows, cols, args.iterations, args.output_dir, args.object_mode, args.object_step)
        results.append(result)
        print(
            f"  LEDs: {result['led_count']}, "
            f"Syn NA: {result['synthetic_na']:.3f}, "
            f"Amp RMSE: {result['amplitude_rmse']:.4f}, "
            f"Phase RMSE: {result['phase_rmse']:.4f} rad"
        )

    save_metrics(results, args.output_dir / "metrics.csv")
    save_comparison_figure(results, args.output_dir)
    print(f"对比图已保存至 {args.output_dir / 'led_size_comparison.png'}")
    print(f"指标已保存至 {args.output_dir / 'metrics.csv'}")


if __name__ == "__main__":
    main()
