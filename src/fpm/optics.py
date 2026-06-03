from __future__ import annotations

import numpy as np

from .config import FPMConfig


def make_circular_pupil(config: FPMConfig) -> np.ndarray:
    """生成圆形光瞳函数（相干传递函数，CTF）。

    光瞳是一个低通滤波器，截止频率由物镜 NA 和波长决定：f_cutoff = NA_obj / λ。
    在低分辨率网格上生成，与 LR 图像尺寸一致。

    Args:
        config: FPM 配置。

    Returns:
        复数值光瞳函数数组，形状 (lr_size, lr_size)，通带内为 1，阻带为 0。
    """
    n = config.lr_size
    # 低分辨率网格的空间频率轴
    fx = (np.arange(n) - n // 2) * config.df_hr
    fy = (np.arange(n) - n // 2) * config.df_hr
    fxx, fyy = np.meshgrid(fx, fy)
    # 截止频率
    cutoff = config.na_obj / config.wavelength_um
    # 圆形区域内的点为 1（通带），外为 0（阻带）
    pupil = (fxx**2 + fyy**2 <= cutoff**2).astype(np.complex128)
    return pupil
