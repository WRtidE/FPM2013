from __future__ import annotations

import numpy as np

from .config import FPMConfig
from .fft import crop_centered, fft2c, ifft2c
from .led import LEDInfo


def simulate_low_res_images(
    object_hr: np.ndarray,
    pupil: np.ndarray,
    leds: list[LEDInfo],
    config: FPMConfig,
) -> np.ndarray:
    """模拟 FPM 前向成像过程：生成不同 LED 照明下的低分辨率图像序列。

    对每个 LED：
    1. 从物体频谱中按 LED 偏移量裁剪出对应子区域。
    2. 乘以光瞳函数（模拟物镜低通滤波）。
    3. IFFT 得到低分辨率复振幅场。
    4. 取模平方得到强度图像。

    Args:
        object_hr: 高分辨率复振幅物体。
        pupil: 光瞳函数（低分辨率尺寸）。
        leds: LED 信息列表。
        config: FPM 配置。

    Returns:
        归一化后的低分辨率图像序列，形状 (N_leds, lr_size, lr_size)。
    """
    object_spectrum = fft2c(object_hr)
    center = config.hr_size // 2
    images = []
    for led in leds:
        # 计算该 LED 对应的频谱中心偏移位置
        cy = center + led.shift_y
        cx = center + led.shift_x
        # 从物体频谱中裁剪 LR 尺寸的子区域
        patch = crop_centered(object_spectrum, cy, cx, config.lr_size)
        # 乘以光瞳函数后做 IFFT 得到低分辨率复振幅
        field = ifft2c(patch * pupil)
        # 取强度（模平方）
        intensity = np.abs(field) ** 2
        images.append(intensity)

    # 归一化至 [0, 1]
    images_lr = np.asarray(images, dtype=np.float64)
    images_lr /= np.max(images_lr) + config.epsilon
    return images_lr
