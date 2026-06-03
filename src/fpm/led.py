from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .config import FPMConfig


@dataclass(frozen=True)
class LEDInfo:
    """单个 LED 的几何与频移信息（不可变）。

    Attributes:
        row: LED 在阵列中的行索引。
        col: LED 在阵列中的列索引。
        x_mm: LED 相对中心的 x 偏移（毫米）。
        y_mm: LED 相对中心的 y 偏移（毫米）。
        na_illum: 该 LED 对应的照明数值孔径。
        shift_y: 频谱中 y 方向的像素偏移量。
        shift_x: 频谱中 x 方向的像素偏移量。
    """

    row: int
    col: int
    x_mm: float
    y_mm: float
    na_illum: float
    shift_y: int
    shift_x: int


def make_led_array(config: FPMConfig) -> list[LEDInfo]:
    """根据配置生成 LED 阵列，计算每个 LED 的位置、照明 NA 和频谱偏移量。

    核心原理：倾斜照明使物体频谱在傅立叶面发生平移，
    平移量与入射角（LED 位置决定）成正比。

    Args:
        config: FPM 配置。

    Returns:
        LEDInfo 列表，按行优先排列。
    """
    leds: list[LEDInfo] = []
    row_center = (config.led_rows - 1) / 2.0
    col_center = (config.led_cols - 1) / 2.0

    for row in range(config.led_rows):
        for col in range(config.led_cols):
            # LED 物理坐标（毫米），原点在阵列中心
            x_mm = (col - col_center) * config.led_pitch_mm
            y_mm = (row - row_center) * config.led_pitch_mm
            # LED 到样品的三维距离
            distance = (x_mm**2 + y_mm**2 + config.led_distance_mm**2) ** 0.5
            # 入射角的正弦分量
            sin_x = x_mm / distance
            sin_y = y_mm / distance
            # 空间频率偏移量（1/微米）
            fx = sin_x / config.wavelength_um
            fy = sin_y / config.wavelength_um
            # 转换为像素单位的频谱偏移量
            shift_x = int(np.rint(fx / config.df_hr))
            shift_y = int(np.rint(fy / config.df_hr))
            # 照明 NA
            na_illum = (sin_x**2 + sin_y**2) ** 0.5
            leds.append(
                LEDInfo(
                    row=row,
                    col=col,
                    x_mm=x_mm,
                    y_mm=y_mm,
                    na_illum=na_illum,
                    shift_y=shift_y,
                    shift_x=shift_x,
                )
            )
    return leds


def filter_valid_leds(leds: list[LEDInfo], config: FPMConfig) -> list[LEDInfo]:
    """过滤掉频谱裁剪区域超出高分辨率网格边界的 LED。

    只有裁剪窗口完全落在 HR 频谱内的 LED 才有效。

    Args:
        leds: LED 信息列表。
        config: FPM 配置。

    Returns:
        有效的 LED 信息列表。
    """
    center = config.hr_size // 2
    half = config.lr_size // 2
    valid = []
    for led in leds:
        cy = center + led.shift_y
        cx = center + led.shift_x
        if cy - half >= 0 and cx - half >= 0 and cy + half <= config.hr_size and cx + half <= config.hr_size:
            valid.append(led)
    return valid


def center_out_order(leds: list[LEDInfo]) -> list[int]:
    """生成从中心向外（按偏移量从小到大）的 LED 访问顺序索引。

    在 FPM 重建中，通常从中心 LED 开始迭代以加速收敛。

    Args:
        leds: LED 信息列表。

    Returns:
        按中心由近到远排序的索引列表。
    """
    return sorted(
        range(len(leds)),
        key=lambda idx: (leds[idx].shift_y**2 + leds[idx].shift_x**2, leds[idx].row, leds[idx].col),
    )
