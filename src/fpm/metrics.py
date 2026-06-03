from __future__ import annotations

import numpy as np


def amplitude_rmse(rec: np.ndarray, truth: np.ndarray) -> float:
    """计算重建振幅与真实振幅之间的 RMSE（均方根误差）。

    两者均先归一化到 [0,1] 再比较。

    Args:
        rec: 重建的复振幅物体。
        truth: 真实的振幅数组。

    Returns:
        归一化振幅 RMSE。
    """
    rec_amp = np.abs(rec)
    rec_amp = rec_amp / (np.max(rec_amp) + 1e-12)
    truth_amp = truth / (np.max(truth) + 1e-12)
    return float(np.sqrt(np.mean((rec_amp - truth_amp) ** 2)))


def phase_rmse(rec: np.ndarray, truth_phase: np.ndarray) -> float:
    """计算重建相位与真实相位之间的 RMSE（弧度）。

    相位差使用复数指数方法处理相位环绕问题，并减去均值以消除全局相位偏移。

    Args:
        rec: 重建的复振幅物体。
        truth_phase: 真实的相位数组（弧度）。

    Returns:
        相位 RMSE（弧度）。
    """
    rec_phase = np.angle(rec)
    # 用复数指数计算相位差，正确处理 -π 到 π 的环绕
    diff = np.angle(np.exp(1j * (rec_phase - truth_phase)))
    # 减去全局相位偏移
    diff = diff - np.mean(diff)
    return float(np.sqrt(np.mean(diff**2)))
