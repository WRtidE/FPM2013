"""FPM 仿真主脚本：运行一次完整的 FPM 前向成像 + 迭代重建流程。

用法示例：
    python run_simulation.py
    python run_simulation.py --led-rows 9 --led-cols 9 --iterations 50
    python run_simulation.py --object-mode pure_amplitude
"""

from __future__ import annotations

import os
import argparse
from pathlib import Path

# 设置 matplotlib 缓存目录到当前项目，避免写到家目录造成权限问题
mpl_cache = Path(".matplotlib-cache").resolve()
xdg_cache = Path(".cache").resolve()
mpl_cache.mkdir(parents=True, exist_ok=True)
xdg_cache.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(mpl_cache))
os.environ.setdefault("XDG_CACHE_HOME", str(xdg_cache))

from fpm.config import FPMConfig
from fpm.forward import simulate_low_res_images
from fpm.led import filter_valid_leds, make_led_array
from fpm.metrics import amplitude_rmse, phase_rmse
from fpm.object import make_complex_object
from fpm.optics import make_circular_pupil
from fpm.reconstruct import reconstruct_fpm
from fpm.visualize import save_results


def parse_args() -> argparse.Namespace:
    """解析命令行参数。"""
    parser = argparse.ArgumentParser(description="运行傅立叶叠层显微成像仿真。")
    parser.add_argument("--led-rows", type=int, default=FPMConfig.led_rows, help="LED 阵列行数。")
    parser.add_argument("--led-cols", type=int, default=FPMConfig.led_cols, help="LED 阵列列数。")
    parser.add_argument("--led-pitch-mm", type=float, default=FPMConfig.led_pitch_mm, help="LED 间距（毫米）。")
    parser.add_argument(
        "--led-distance-mm",
        type=float,
        default=FPMConfig.led_distance_mm,
        help="LED 阵列到样品的距离（毫米）。",
    )
    parser.add_argument("--iterations", type=int, default=FPMConfig.iterations, help="FPM 迭代次数。")
    parser.add_argument("--object-step", type=float, default=FPMConfig.object_step, help="频谱更新步长。")
    parser.add_argument("--hr-size", type=int, default=FPMConfig.hr_size, help="高分辨率网格尺寸。")
    parser.add_argument("--lr-size", type=int, default=FPMConfig.lr_size, help="低分辨率图像尺寸。")
    parser.add_argument("--na-obj", type=float, default=FPMConfig.na_obj, help="物镜数值孔径。")
    parser.add_argument("--wavelength-um", type=float, default=FPMConfig.wavelength_um, help="照明波长（微米）。")
    parser.add_argument(
        "--object-mode",
        choices=["spotted_phase", "smooth_phase", "pure_amplitude"],
        default=FPMConfig.object_mode,
        help="合成物体类型。",
    )
    parser.add_argument("--output-dir", type=Path, default=FPMConfig.output_dir, help="输出目录。")
    return parser.parse_args()


def make_config(args: argparse.Namespace) -> FPMConfig:
    """从命令行参数构建 FPM 配置。"""
    return FPMConfig(
        wavelength_um=args.wavelength_um,
        na_obj=args.na_obj,
        hr_size=args.hr_size,
        lr_size=args.lr_size,
        led_rows=args.led_rows,
        led_cols=args.led_cols,
        led_pitch_mm=args.led_pitch_mm,
        led_distance_mm=args.led_distance_mm,
        iterations=args.iterations,
        object_step=args.object_step,
        object_mode=args.object_mode,
        output_dir=args.output_dir,
    )


def main() -> None:
    """主函数：依次执行物体生成、前向成像、迭代重建和结果保存。"""
    args = parse_args()
    config = make_config(args)
    config.validate()

    print("FPM 仿真")
    print(f"高分辨率尺寸: {config.hr_size} x {config.hr_size}")
    print(f"低分辨率尺寸: {config.lr_size} x {config.lr_size}")
    print(f"LED 阵列: {config.led_rows} x {config.led_cols}")
    print(f"物镜 NA: {config.na_obj:.3f}")
    print(f"最大照明 NA: {config.max_illumination_na:.3f}")
    print(f"合成 NA: {config.synthetic_na:.3f}")
    print(f"HR 像素尺寸: {config.dx_hr_um:.4f} um")
    print(f"物体模式: {config.object_mode}")
    print(f"更新步长: {config.object_step}")

    # 生成合成物体
    object_hr, amplitude_gt, phase_gt = make_complex_object(config)
    # 生成光瞳函数
    pupil = make_circular_pupil(config)
    # 生成 LED 阵列并过滤有效 LED
    leds_all = make_led_array(config)
    leds = filter_valid_leds(leds_all, config)
    if len(leds) != len(leds_all):
        print(f"使用 {len(leds)} 个有效 LED（共 {len(leds_all)} 个）。")
    else:
        print(f"使用全部 {len(leds)} 个 LED。")

    # 生成低分辨率图像序列
    print("正在生成低分辨率图像序列...")
    images_lr = simulate_low_res_images(object_hr, pupil, leds, config)
    print(f"图像序列形状: {images_lr.shape}")

    # FPM 迭代重建
    print("正在重建...")
    object_rec, history = reconstruct_fpm(images_lr, pupil, leds, config)

    # 计算误差指标
    amp_error = amplitude_rmse(object_rec, amplitude_gt)
    ph_error = phase_rmse(object_rec, phase_gt)
    print(f"最终相对振幅误差: {history['relative_amplitude_error'][-1]:.6f}")
    print(f"振幅 RMSE: {amp_error:.6f}")
    print(f"相位 RMSE: {ph_error:.6f} rad")

    # 保存结果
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
    print(f"图像已保存至 {config.output_dir / 'figures'}")
    print(f"数据已保存至 {config.output_dir / 'data' / 'fpm_simulation.npz'}")


if __name__ == "__main__":
    main()
