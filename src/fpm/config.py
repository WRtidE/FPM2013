from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class FPMConfig:
    """FPM 仿真配置（不可变数据类）。

    Attributes:
        wavelength_um: 照明波长，单位微米，默认 0.532（绿光）。
        na_obj: 物镜数值孔径。
        hr_size: 高分辨率图像网格尺寸（像素）。
        lr_size: 低分辨率图像网格尺寸（像素）。
        led_rows: LED 阵列行数。
        led_cols: LED 阵列列数。
        led_pitch_mm: LED 间距，单位毫米。
        led_distance_mm: LED 阵列到样品的距离，单位毫米。
        iterations: FPM 重建迭代次数。
        object_step: 更新步长（梯度下降步长因子）。
        epsilon: 防止除零的小常数。
        random_seed: 随机种子，确保可复现。
        object_mode: 合成物体类型（spotted_phase / smooth_phase / pure_amplitude）。
        output_dir: 输出目录。
    """

    wavelength_um: float = 0.532
    na_obj: float = 0.08
    hr_size: int = 512
    lr_size: int = 128
    led_rows: int = 15
    led_cols: int = 15
    led_pitch_mm: float = 4.0
    led_distance_mm: float = 80.0
    iterations: int = 30
    object_step: float = 0.8
    epsilon: float = 1e-8
    random_seed: int = 7
    object_mode: str = "spotted_phase"
    output_dir: Path = Path("outputs")

    @property
    def upsample_factor(self) -> int:
        """上采样因子 = 高分辨率尺寸 / 低分辨率尺寸。"""
        return self.hr_size // self.lr_size

    @property
    def max_led_offset_mm(self) -> float:
        """最远 LED 到中心的偏移距离（毫米）。"""
        row_half = (self.led_rows - 1) * 0.5 * self.led_pitch_mm
        col_half = (self.led_cols - 1) * 0.5 * self.led_pitch_mm
        return (row_half**2 + col_half**2) ** 0.5

    @property
    def max_illumination_na(self) -> float:
        """最大照明数值孔径（NA_illum），由最边缘 LED 决定。"""
        r = self.max_led_offset_mm
        z = self.led_distance_mm
        return r / (r**2 + z**2) ** 0.5

    @property
    def synthetic_na(self) -> float:
        """合成数值孔径 = NA_obj + NA_illum。"""
        return self.na_obj + self.max_illumination_na

    @property
    def dx_hr_um(self) -> float:
        """高分辨率网格的像素尺寸（微米），由合成 NA 决定。"""
        return self.wavelength_um / (2.0 * self.synthetic_na)

    @property
    def df_hr(self) -> float:
        """高分辨率网格的频率分辨率（1/微米）。"""
        return 1.0 / (self.hr_size * self.dx_hr_um)

    def validate(self) -> None:
        """验证配置参数合法性，不合法时抛出 ValueError。"""
        if self.hr_size <= 0 or self.lr_size <= 0:
            raise ValueError("hr_size 和 lr_size 必须为正数。")
        if self.hr_size % self.lr_size != 0:
            raise ValueError("hr_size 必须是 lr_size 的整数倍。")
        if self.lr_size % 2 != 0 or self.hr_size % 2 != 0:
            raise ValueError("hr_size 和 lr_size 应为偶数。")
        if self.led_rows <= 0 or self.led_cols <= 0:
            raise ValueError("led_rows 和 led_cols 必须为正数。")
        if self.led_pitch_mm <= 0 or self.led_distance_mm <= 0:
            raise ValueError("LED 间距和距离必须为正数。")
        if self.na_obj <= 0 or self.wavelength_um <= 0:
            raise ValueError("物镜 NA 和波长必须为正数。")
        if self.iterations <= 0:
            raise ValueError("迭代次数必须为正数。")
        if self.object_step <= 0:
            raise ValueError("object_step 必须为正数。")
        if self.object_mode not in {"spotted_phase", "smooth_phase", "pure_amplitude"}:
            raise ValueError("object_mode 必须为 spotted_phase、smooth_phase 或 pure_amplitude。")
