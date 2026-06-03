from __future__ import annotations

import numpy as np
from scipy.ndimage import zoom

from .config import FPMConfig
from .fft import crop_centered, fft2c, ifft2c, write_centered
from .led import LEDInfo, center_out_order


def initialize_object(images_lr: np.ndarray, leds: list[LEDInfo], config: FPMConfig) -> np.ndarray:
    """用中心 LED 的低分辨率图像初始化高分辨率物体估计。

    将中心 LR 图像的振幅开方后上采样到 HR 尺寸，
    作为迭代重建的初始猜测（相位初始化为零）。

    Args:
        images_lr: 低分辨率图像序列。
        leds: LED 信息列表。
        config: FPM 配置。

    Returns:
        初始化的高分辨率复振幅物体（纯实数，相位为零）。
    """
    # 找到最靠近中心的 LED（偏移量最小）
    center_idx = min(range(len(leds)), key=lambda idx: leds[idx].shift_x**2 + leds[idx].shift_y**2)
    # 中心 LR 图像振幅（开方得振幅）
    amp_lr = np.sqrt(np.maximum(images_lr[center_idx], 0.0))
    # 双线性插值上采样至 HR 尺寸
    amp_hr = zoom(amp_lr, config.upsample_factor, order=1)
    amp_hr = amp_hr[: config.hr_size, : config.hr_size]
    amp_hr /= np.max(amp_hr) + config.epsilon
    return amp_hr.astype(np.complex128)


def reconstruct_fpm(
    images_lr: np.ndarray,
    pupil: np.ndarray,
    leds: list[LEDInfo],
    config: FPMConfig,
) -> tuple[np.ndarray, dict[str, list[float]]]:
    """FPM 迭代重建算法（基于 Ptychography 的交替投影法）。

    算法流程：
    1. 用中心 LED 图像初始化高分辨率物体估计。
    2. 按从中心向外的顺序遍历每个 LED：
       a. 从 HR 频谱中裁剪出对应角度的子区域。
       b. 乘以光瞳函数得到 LR 频谱，IFFT 得到 LR 复振幅。
       c. 用测量强度替换振幅，保留相位。
       d. FFT 回频谱域，更新子区域频谱。
       e. 将更新后的子区域写回 HR 频谱。
    3. 重复迭代直到收敛。

    Args:
        images_lr: 低分辨率图像序列。
        pupil: 光瞳函数。
        leds: 有效的 LED 信息列表。
        config: FPM 配置。

    Returns:
        (重建的复振幅物体, 误差历史记录) 二元组。
    """
    # 初始化物体估计
    object_est = initialize_object(images_lr, leds, config)
    spectrum_est = fft2c(object_est)
    center = config.hr_size // 2
    # 从中心向外的 LED 访问顺序
    order = center_out_order(leds)
    # 预计算光瞳模平方和更新系数
    pupil_abs2 = np.abs(pupil) ** 2
    pupil_update = np.conj(pupil) / (pupil_abs2 + config.epsilon)
    history = {"relative_amplitude_error": []}

    for _ in range(config.iterations):
        error_num = 0.0
        error_den = 0.0
        for idx in order:
            led = leds[idx]
            # 计算频谱裁剪中心
            cy = center + led.shift_y
            cx = center + led.shift_x
            # 从 HR 频谱中裁剪子区域
            patch = crop_centered(spectrum_est, cy, cx, config.lr_size)
            # 乘以光瞳得到 LR 频谱，IFFT 得到 LR 复振幅
            low_spectrum = patch * pupil
            low_field = ifft2c(low_spectrum)

            # 测量振幅（来自真实 LR 图像）与当前估计振幅
            measured_amp = np.sqrt(np.maximum(images_lr[idx], 0.0))
            estimated_amp = np.abs(low_field)
            # 振幅替换：保留估计的相位，替换为测量的振幅
            low_field_updated = measured_amp * np.exp(1j * np.angle(low_field))
            low_spectrum_updated = fft2c(low_field_updated)

            # 频谱子区域更新（带步长控制的梯度下降）
            patch_updated = patch + config.object_step * pupil_update * (low_spectrum_updated - low_spectrum)
            # 将更新后的子区域写回 HR 频谱
            write_centered(spectrum_est, patch_updated, cy, cx)

            # 累积误差统计
            error_num += float(np.sum((measured_amp - estimated_amp) ** 2))
            error_den += float(np.sum(measured_amp**2))

        # 记录本轮迭代的相对振幅误差
        history["relative_amplitude_error"].append(error_num / (error_den + config.epsilon))

    # IFFT 得到重建的复振幅物体
    object_rec = ifft2c(spectrum_est)
    return object_rec, history
