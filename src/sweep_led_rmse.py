"""LED 阵列尺寸 RMSE 扫描脚本：遍历不同大小的方形 LED 阵列，
绘制振幅/相位 RMSE 随 LED 尺寸和合成 NA 的变化曲线。

用法示例：
    python sweep_led_rmse.py
    python sweep_led_rmse.py --start 1 --end 9 --odd-only
    python sweep_led_rmse.py --start 3 --end 15 --step 2 --iterations 50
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


def parse_args() -> argparse.Namespace:
    """解析命令行参数。"""
    parser = argparse.ArgumentParser(description="扫描方形 LED 阵列尺寸并绘制重建 RMSE 曲线。")
    parser.add_argument("--start", type=int, default=1, help="起始方形 LED 尺寸。")
    parser.add_argument("--end", type=int, default=15, help="终止方形 LED 尺寸（含）。")
    parser.add_argument("--step", type=int, default=1, help="尺寸步长。")
    parser.add_argument("--iterations", type=int, default=30, help="每种 LED 尺寸的 FPM 迭代次数。")
    parser.add_argument("--object-step", type=float, default=FPMConfig.object_step, help="频谱更新步长。")
    parser.add_argument("--odd-only", action="store_true", help="仅评估奇数 LED 尺寸。")
    parser.add_argument(
        "--object-mode",
        choices=["spotted_phase", "smooth_phase", "pure_amplitude"],
        default=FPMConfig.object_mode,
        help="合成物体类型。",
    )
    parser.add_argument("--output-dir", type=Path, default=Path("outputs/rmse_sweep_1_15"))
    return parser.parse_args()


def make_sizes(start: int, end: int, step: int, odd_only: bool) -> list[int]:
    """生成要扫描的 LED 尺寸列表。

    Args:
        start: 起始尺寸。
        end: 终止尺寸。
        step: 步长。
        odd_only: 是否仅保留奇数。

    Returns:
        尺寸列表。

    Raises:
        ValueError: 参数不合法。
    """
    if start <= 0 or end <= 0 or step <= 0:
        raise ValueError("start、end 和 step 必须为正数。")
    if start > end:
        raise ValueError("start 不能大于 end。")
    sizes = list(range(start, end + 1, step))
    if odd_only:
        sizes = [size for size in sizes if size % 2 == 1]
    return sizes


def run_size(size: int, iterations: int, object_mode: str, object_step: float) -> dict[str, float | int | str]:
    """运行单个 LED 尺寸的 FPM 仿真并返回指标。

    Args:
        size: 方形 LED 阵列边长。
        iterations: FPM 迭代次数。
        object_mode: 合成物体类型。

    Returns:
        包含各项指标的字典。
    """
    config = FPMConfig(
        led_rows=size,
        led_cols=size,
        iterations=iterations,
        object_step=object_step,
        object_mode=object_mode,
    )
    config.validate()

    object_hr, amplitude_gt, phase_gt = make_complex_object(config)
    pupil = make_circular_pupil(config)
    leds = filter_valid_leds(make_led_array(config), config)
    images_lr = simulate_low_res_images(object_hr, pupil, leds, config)
    object_rec, history = reconstruct_fpm(images_lr, pupil, leds, config)

    return {
        "led_size": size,
        "led_count": len(leds),
        "max_illumination_na": config.max_illumination_na,
        "synthetic_na": config.synthetic_na,
        "final_relative_amplitude_error": history["relative_amplitude_error"][-1],
        "amplitude_rmse": amplitude_rmse(object_rec, amplitude_gt),
        "phase_rmse_rad": phase_rmse(object_rec, phase_gt),
        "object_mode": object_mode,
    }


def save_metrics(results: list[dict[str, float | int | str]], path: Path) -> None:
    """将扫描结果保存为 CSV 文件。

    Args:
        results: 扫描结果列表。
        path: CSV 保存路径。
    """
    header = [
        "led_size",
        "led_count",
        "max_illumination_na",
        "synthetic_na",
        "final_relative_amplitude_error",
        "amplitude_rmse",
        "phase_rmse_rad",
        "object_mode",
    ]
    lines = [",".join(header)]
    for result in results:
        lines.append(
            ",".join(
                [
                    str(result["led_size"]),
                    str(result["led_count"]),
                    f"{float(result['max_illumination_na']):.8f}",
                    f"{float(result['synthetic_na']):.8f}",
                    f"{float(result['final_relative_amplitude_error']):.10f}",
                    f"{float(result['amplitude_rmse']):.10f}",
                    f"{float(result['phase_rmse_rad']):.10f}",
                    str(result["object_mode"]),
                ]
            )
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def save_curve(results: list[dict[str, float | int | str]], path: Path) -> None:
    """绘制并保存 RMSE 随 LED 尺寸变化的双面板曲线图。

    左图：振幅 RMSE；右图：相位 RMSE。
    上方次 x 轴标注对应的合成 NA 值。

    Args:
        results: 扫描结果列表。
        path: 图像保存路径。
    """
    sizes = np.asarray([result["led_size"] for result in results], dtype=np.float64)
    led_counts = np.asarray([result["led_count"] for result in results], dtype=np.float64)
    amp_rmse = np.asarray([result["amplitude_rmse"] for result in results], dtype=np.float64)
    phase_rmse = np.asarray([result["phase_rmse_rad"] for result in results], dtype=np.float64)
    synthetic_na = np.asarray([result["synthetic_na"] for result in results], dtype=np.float64)
    object_mode = results[0]["object_mode"] if results else ""

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), dpi=180)
    # 左图：振幅 RMSE
    axes[0].plot(sizes, amp_rmse, marker="o", linewidth=1.8)
    axes[0].set_xlabel("LED array size, N x N")
    axes[0].set_ylabel("Amplitude RMSE")
    axes[0].set_title("Amplitude reconstruction error")
    axes[0].grid(True, alpha=0.3)

    # 右图：相位 RMSE
    axes[1].plot(sizes, phase_rmse, marker="o", linewidth=1.8, color="tab:purple")
    axes[1].set_xlabel("LED array size, N x N")
    axes[1].set_ylabel("Phase RMSE [rad]")
    axes[1].set_title("Phase reconstruction error")
    axes[1].grid(True, alpha=0.3)

    # 添加上方次 x 轴标注合成 NA
    for ax in axes:
        ax.set_xticks(sizes)
        top = ax.twiny()
        top.set_xlim(ax.get_xlim())
        top.set_xticks(sizes)
        top.set_xticklabels([f"{na:.2f}" for na in synthetic_na], rotation=45, ha="left")
        top.set_xlabel("Synthetic NA")

    fig.suptitle(f"RMSE vs LED Array Size ({object_mode}, {int(led_counts[0])}-{int(led_counts[-1])} LEDs)")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def main() -> None:
    """主函数：遍历 LED 尺寸，运行仿真，保存结果。"""
    args = parse_args()
    sizes = make_sizes(args.start, args.end, args.step, args.odd_only)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    results = []
    for size in sizes:
        print(f"正在运行 {size}x{size}...")
        result = run_size(size, args.iterations, args.object_mode, args.object_step)
        results.append(result)
        print(
            f"  LED 数: {result['led_count']}, "
            f"合成 NA: {result['synthetic_na']:.3f}, "
            f"振幅 RMSE: {result['amplitude_rmse']:.4f}, "
            f"相位 RMSE: {result['phase_rmse_rad']:.4f} rad"
        )

    save_metrics(results, args.output_dir / "rmse_metrics.csv")
    save_curve(results, args.output_dir / "rmse_curve.png")
    print(f"指标已保存至 {args.output_dir / 'rmse_metrics.csv'}")
    print(f"RMSE 曲线已保存至 {args.output_dir / 'rmse_curve.png'}")


if __name__ == "__main__":
    main()
