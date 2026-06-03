# Fourier Ptychographic Microscopy Simulation

本项目用于复现 Zheng 等 2013 年 Fourier ptychographic microscopy 论文的核心算法闭环：复样品生成、LED 阵列角度照明、低分辨率图像栈仿真、频域迭代拼接和高分辨率振幅/相位恢复。

## 算法概览

FPM 的目标是用多张低分辨率强度图恢复一个高分辨率复样品：

```text
高分辨率复样品
  -> 不同 LED 角度照明
  -> 低 NA pupil 截取不同频谱子区域
  -> 生成多张低分辨率强度图
  -> 迭代振幅替换和频域写回
  -> 重建高分辨率振幅与相位
```

当前代码采用 shifted FFT 约定，高分辨率频谱中心在数组中央。每个 LED 对应一个频域偏移，低 NA 物镜的圆形 pupil 会截取一个 `lr_size x lr_size` 子频谱。正向仿真只保留强度：

```text
I_i = |ifft2(P * crop(FFT(object), LED_shift_i))|^2
```

重建时，算法对每个 LED 重复三件事：

```text
1. 从当前高分辨率频谱中裁剪该 LED 对应的子频谱
2. 反变换到低分辨率场，用实测 sqrt(I_i) 替换振幅，保留估计相位
3. 再变回频域，将修正后的子频谱写回高分辨率频谱
```

LED 阵列越大，最大照明角越大，合成 NA 越高，频谱覆盖越宽。通常振幅 RMSE 会随 LED 阵列增大而下降；相位 RMSE 也会总体改善，但会受相位结构、初始化、pupil 模型和 LED 几何影响。

更完整的数学模型和当前代码实现细节见 [FPM_算法仿真设计文档.md](FPM_算法仿真设计文档.md) 的 `8.5 当前代码实现详解`。如果想按论文概念逐文件读代码，见 [论文与代码对照讲解.md](论文与代码对照讲解.md)。

## 运行

使用已有的 `lensless` conda 环境：

```bash
conda run -n lensless python src/run_simulation.py
```

更改 LED 阵列大小，例如快速运行 `9 x 9`：

```bash
conda run -n lensless python src/run_simulation.py --led-rows 9 --led-cols 9
```

运行更大的 `21 x 21` 阵列：

```bash
conda run -n lensless python src/run_simulation.py --led-rows 21 --led-cols 21
```

按论文式 LED 几何运行 `32 x 32` 阵列：

```bash
conda run -n lensless python src/run_simulation.py \
  --led-rows 32 \
  --led-cols 32 \
  --led-pitch-mm 4.0 \
  --led-distance-mm 80.0 \
  --na-obj 0.08 \
  --iterations 2 \
  --object-step 0.5 \
  --output-dir outputs/paper_32x32_iter2
```

在当前理想仿真中，32x32 的损失通常 1-2 轮就明显收敛；继续迭代主要是细修，也可能放大部分高角度条纹伪影。

使用纯振幅样品，便于排查相位斑点是否造成伪影：

```bash
conda run -n lensless python src/run_simulation.py --object-mode pure_amplitude
```

也可以同时调整 LED 几何和迭代次数：

```bash
conda run -n lensless python src/run_simulation.py \
  --led-rows 17 \
  --led-cols 17 \
  --led-pitch-mm 4.0 \
  --led-distance-mm 80.0 \
  --iterations 40 \
  --object-step 0.5
```

输出位置：

- `outputs/figures/`：真值、低分辨率图、重建图、频谱覆盖和误差曲线；
- `outputs/data/fpm_simulation.npz`：仿真数据和重建结果。

## LED 阵列对比

生成 `3x3 / 9x9 / 15x15` 三组默认对比：

```bash
conda run -n lensless python src/compare_led_sizes.py
```

生成纯振幅样品的三组对比：

```bash
conda run -n lensless python src/compare_led_sizes.py \
  --object-mode pure_amplitude \
  --output-dir outputs/led_size_comparison_pure_amplitude
```

自定义对比尺寸：

```bash
conda run -n lensless python src/compare_led_sizes.py --sizes 5x5 11x11 21x21
```

扫描 `1x1` 到 `15x15` 的 RMSE 曲线：

```bash
conda run -n lensless python src/sweep_led_rmse.py \
  --start 1 \
  --end 15 \
  --output-dir outputs/rmse_sweep_1_15
```

只扫描常用的奇数 LED 阵列：

```bash
conda run -n lensless python src/sweep_led_rmse.py \
  --start 1 \
  --end 15 \
  --odd-only \
  --output-dir outputs/rmse_sweep_1_15_odd
```

可视化相位拼接过程，推荐用 `7x7` 展示：

```bash
conda run -n lensless python src/visualize_phase_stitching.py \
  --led-size 7 \
  --iterations 60 \
  --object-step 0.5 \
  --output-dir outputs/phase_stitching_7x7_better
```

`7x7` 的覆盖图和强度图更容易看清“逐步拼接”的过程。`15x15` 频谱覆盖更大，但当前基础算法没有 pupil/LED 校正，长迭代后相位图里会有更多高角度伪影，不如 `7x7` 适合做过程演示。

若想查看更大频谱覆盖，可以运行：

```bash
conda run -n lensless python src/visualize_phase_stitching.py \
  --led-size 32 \
  --iterations 2 \
  --object-step 0.5 \
  --output-dir outputs/phase_stitching_32x32_iter2
```

输出图：

- `phase_stitching_process.png`：圆形 LED 阵列、频谱覆盖、当前 LED 低分辨率强度图、傅里叶相位、空间相位随 LED 更新逐步变化；
- `phase_truth_vs_reconstruction.png`：真值相位和最终重建相位对比。

注意：第一行的圆点表示 LED 阵列，黄色圆点是当前点亮的 LED。第二行表示低 NA 物镜的圆形 pupil 在傅里叶域中的累计覆盖，不是 LED 光斑。LED 在当前模型中近似为斜入射平面波；多个圆形 pupil 的中心排成方阵，所以累计覆盖的整体外轮廓会偏方。

## 当前默认配置

- 波长：0.532 um
- 物镜 NA：0.08
- 高分辨率网格：512 x 512
- 低分辨率图像：128 x 128
- LED 阵列：15 x 15
- LED 间距：4 mm
- LED 距样品：80 mm
- 迭代次数：30

## 可调参数

运行 `python src/run_simulation.py --help` 可查看全部参数。常用参数：

- `--led-rows`：LED 行数；
- `--led-cols`：LED 列数；
- `--led-pitch-mm`：LED 间距；
- `--led-distance-mm`：LED 到样品距离；
- `--iterations`：重建迭代次数；
- `--object-step`：频谱更新步长，较小值通常更稳但收敛更慢；
- `--hr-size`：高分辨率网格尺寸；
- `--lr-size`：低分辨率图像尺寸；
- `--na-obj`：物镜 NA；
- `--wavelength-um`：波长。
- `--object-mode`：样品类型，可选 `spotted_phase`、`smooth_phase`、`pure_amplitude`。
- `--output-dir`：输出目录。

更多设计说明见 [FPM_算法仿真设计文档.md](FPM_算法仿真设计文档.md)。
