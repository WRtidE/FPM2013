from __future__ import annotations

import numpy as np

from .config import FPMConfig


def make_complex_object(config: FPMConfig) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """生成合成的复振幅物体（振幅 + 相位），用于仿真验证。

    振幅包含条纹、环和遮挡等结构特征。
    相位支持三种模式：
    - spotted_phase: 平滑背景 + 随机高斯斑点（默认）。
    - smooth_phase: 仅平滑正弦相位变化。
    - pure_amplitude: 纯振幅物体（相位为零）。

    Args:
        config: FPM 配置。

    Returns:
        (复振幅物体, 振幅真值, 相位真值) 三元组。
    """
    rng = np.random.default_rng(config.random_seed)
    n = config.hr_size
    # 归一化坐标网格 [-1, 1]
    y, x = np.mgrid[-1.0:1.0:complex(n), -1.0:1.0:complex(n)]
    r = np.sqrt(x**2 + y**2)

    # 振幅结构：斜条纹 + 竖条纹 + 同心环
    bars_x = 0.5 * (1.0 + np.sign(np.sin(80.0 * x + 18.0 * y)))
    bars_y = 0.5 * (1.0 + np.sign(np.sin(95.0 * y)))
    rings = 0.5 * (1.0 + np.sin(120.0 * r**1.15))

    amplitude = 0.58 + 0.18 * bars_x + 0.13 * bars_y + 0.10 * rings
    # 添加中心暗遮挡和侧边暗点
    amplitude *= 1.0 - 0.18 * (r < 0.28)
    amplitude *= 1.0 - 0.12 * ((x + 0.35) ** 2 + (y - 0.25) ** 2 < 0.12**2)

    if config.object_mode == "pure_amplitude":
        # 纯振幅物体：相位为零
        phase = np.zeros_like(amplitude)
    else:
        # 平滑相位背景
        phase = 0.45 * np.sin(9.0 * x + 3.0 * y) + 0.30 * np.cos(13.0 * y)
        if config.object_mode == "spotted_phase":
            # 叠加随机高斯斑点
            for _ in range(24):
                cx, cy = rng.uniform(-0.82, 0.82, size=2)
                sigma = rng.uniform(0.025, 0.07)
                height = rng.uniform(-0.9, 1.0)
                phase += height * np.exp(-((x - cx) ** 2 + (y - cy) ** 2) / (2.0 * sigma**2))

    amplitude = np.clip(amplitude, 0.05, 1.0)
    phase = np.clip(phase, -np.pi, np.pi)
    # 合成复振幅：A * exp(j*φ)
    obj = amplitude * np.exp(1j * phase)
    return obj.astype(np.complex128), amplitude, phase
