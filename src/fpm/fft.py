from __future__ import annotations

import numpy as np


def fft2c(image: np.ndarray) -> np.ndarray:
    """二维居中 FFT：先 FFT 再 fftshift，使零频位于中心。"""
    return np.fft.fftshift(np.fft.fft2(image))


def ifft2c(spectrum: np.ndarray) -> np.ndarray:
    """二维居中 IFFT：先 ifftshift 再 IFFT，是 fft2c 的逆操作。"""
    return np.fft.ifft2(np.fft.ifftshift(spectrum))


def crop_centered(spectrum: np.ndarray, center_y: int, center_x: int, size: int) -> np.ndarray:
    """从频谱中以 (center_y, center_x) 为中心裁剪出 size×size 的区域。

    Args:
        spectrum: 高分辨率频谱数组。
        center_y: 裁剪中心 y 坐标（像素）。
        center_x: 裁剪中心 x 坐标（像素）。
        size: 裁剪区域尺寸（正方形边长）。

    Returns:
        裁剪出的频谱子区域副本。

    Raises:
        ValueError: 裁剪区域超出频谱边界。
    """
    half = size // 2
    y0, y1 = center_y - half, center_y + half
    x0, x1 = center_x - half, center_x + half
    if y0 < 0 or x0 < 0 or y1 > spectrum.shape[0] or x1 > spectrum.shape[1]:
        raise ValueError("裁剪区域超出频谱边界。")
    return spectrum[y0:y1, x0:x1].copy()


def write_centered(
    spectrum: np.ndarray,
    patch: np.ndarray,
    center_y: int,
    center_x: int,
) -> None:
    """将频谱子区域写回到以 (center_y, center_x) 为中心的位置（原地修改）。

    Args:
        spectrum: 高分辨率频谱数组（原地修改）。
        patch: 要写回的频谱子区域。
        center_y: 写回中心 y 坐标。
        center_x: 写回中心 x 坐标。
    """
    half_y = patch.shape[0] // 2
    half_x = patch.shape[1] // 2
    spectrum[
        center_y - half_y : center_y + half_y,
        center_x - half_x : center_x + half_x,
    ] = patch
