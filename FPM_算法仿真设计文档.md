# Fourier Ptychographic Microscopy 算法仿真设计文档

版本：v0.1  
对象论文：Guoan Zheng, Roarke Horstmeyer, Changhuei Yang, "Wide-field, high-resolution Fourier ptychographic microscopy", Nature Photonics, 2013.  
本地论文：`Zheng 等 - 2013 - Wide-field, high-resolution Fourier ptychographic microscopy.pdf`

## 1. 仿真目标

本项目目标是复现 Fourier Ptychographic Microscopy, FPM 的核心算法流程：

1. 构造一个高分辨率复振幅样品：
   \[
   O(x,y)=A(x,y)\exp(j\phi(x,y))
   \]
2. 用 LED 阵列产生不同角度的平面波照明。
3. 对每个 LED，模拟低 NA 物镜采集到的低分辨率强度图。
4. 仅使用这些低分辨率强度图，迭代恢复高分辨率复振幅图像。
5. 输出并评价：
   - 低分辨率明场图像；
   - 合成高分辨率振幅；
   - 合成高分辨率相位；
   - 重建误差曲线；
   - 频谱覆盖图。

第一版不追求复现论文中的真实组织切片 gigapixel 数据，而是复现其物理模型和相位恢复算法。论文实验级复现需要真实 LED 标定、显微镜参数、相机参数和原始采集图像栈。

## 2. 论文方法概括

FPM 的核心思想是：低 NA 物镜保证大视场，但单张图像分辨率低；不同角度照明会把样品频谱的不同区域搬移到物镜孔径内。采集多张角度变化的低分辨率强度图后，在傅里叶域将这些重叠子频谱迭代拼接，最终得到宽视场、高分辨率、包含相位信息的复样品图像。

论文报告了一个显微镜原型，可实现约 0.78 um 分辨率、约 120 mm^2 视场，以及 632 nm 下约 0.3 mm 的分辨率不变景深。该结论可作为最终高级仿真的参考目标，但第一版算法仿真采用更小的矩阵尺寸。

## 3. 仿真范围

### 3.1 第一阶段：基础闭环仿真

必须实现：

- 单色相干照明；
- 薄样品复振幅模型；
- LED 阵列角度照明；
- 圆形低 NA pupil；
- 多张低分辨率强度图生成；
- Fourier ptychography 迭代重建；
- 振幅、相位、误差和频谱覆盖可视化。

### 3.2 第二阶段：接近论文实验

可选扩展：

- LED 强度不均匀；
- Poisson 噪声、Gaussian 读出噪声；
- pupil 像差；
- pupil 同步恢复，类似 EPRY/FPM wavefront correction；
- 多波长彩色 FPM；
- 离焦传播和数字重聚焦；
- LED 位置误差校正；
- 大视场分块重建。

## 4. 物理模型

### 4.1 样品模型

高分辨率样品为二维复透射函数：

\[
O(x,y)=A(x,y)\exp(j\phi(x,y))
\]

其中：

- \(A(x,y)\)：振幅透过率，范围建议为 `[0, 1]`；
- \(\phi(x,y)\)：相位延迟，单位 rad；
- \(O(x,y)\)：待恢复复样品。

第一版可使用以下合成样品：

- 振幅：USAF 分辨率板、随机纹理、自然图像灰度图；
- 相位：平滑随机相位、Shepp-Logan phantom、细胞状相位图；
- 复样品：`object = amplitude * exp(1j * phase)`。

### 4.2 LED 斜入射照明

第 \(i\) 个 LED 位于：

\[
(x_i,y_i,z_i)
\]

其中 \(z_i\) 是 LED 到样品平面的距离。照明波矢为：

\[
k_{x,i}=k_0 \frac{x_i}{\sqrt{x_i^2+y_i^2+z_i^2}}
\]

\[
k_{y,i}=k_0 \frac{y_i}{\sqrt{x_i^2+y_i^2+z_i^2}}
\]

\[
k_0=\frac{2\pi}{\lambda}
\]

对应照明 NA：

\[
NA_{illum,i}=\sqrt{
\left(\frac{x_i}{\sqrt{x_i^2+y_i^2+z_i^2}}\right)^2+
\left(\frac{y_i}{\sqrt{x_i^2+y_i^2+z_i^2}}\right)^2
}
\]

合成 NA 近似为：

\[
NA_{syn}=NA_{obj}+\max_i(NA_{illum,i})
\]

### 4.3 频域成像模型

在斜入射照明下，样品频谱被平移。低 NA 物镜 pupil 只截取其中一个子区域：

\[
\Psi_i(k_x,k_y)=P(k_x,k_y)\,O(k_x-k_{x,i},k_y-k_{y,i})
\]

低分辨率复场：

\[
\psi_i(x,y)=\mathcal{F}^{-1}\{\Psi_i(k_x,k_y)\}
\]

相机只能测量强度：

\[
I_i(x,y)=|\psi_i(x,y)|^2
\]

仿真生成的数据就是所有 LED 对应的 \(I_i\)。

### 4.4 Pupil 函数

基础圆形 pupil：

\[
P(k_x,k_y)=
\begin{cases}
1,& \sqrt{k_x^2+k_y^2}\leq k_0 NA_{obj} \\
0,& otherwise
\end{cases}
\]

带像差时：

\[
P(k_x,k_y)=A_p(k_x,k_y)\exp(jW(k_x,k_y))
\]

其中 \(W\) 可由 defocus、astigmatism、coma 等 Zernike 项构造。第一版先使用无像差 pupil。

## 5. 推荐仿真参数

### 5.1 快速验证参数

| 参数 | 推荐值 | 说明 |
|---|---:|---|
| 波长 `lambda` | 0.532 um | 单色绿光 |
| 物镜 NA `NA_obj` | 0.08 | 对应低分辨率大视场物镜 |
| 合成 NA `NA_syn` | 0.3-0.5 | 由 LED 最大角度决定 |
| 高分辨率网格 | 512 x 512 | 第一版容易跑通 |
| 低分辨率图像 | 128 x 128 | 放大倍率因子 4 |
| LED 阵列 | 15 x 15 或 21 x 21 | 先用较小阵列 |
| LED 间距 | 4 mm | 参考常见 LED array 设置 |
| LED 到样品距离 | 80 mm | 参考论文级设置 |
| 迭代次数 | 10-50 | 第一版通常 20 次可观察收敛 |
| 频谱重叠率 | > 60% | 过低会导致重建不稳定 |

### 5.2 论文参考参数

论文原型使用 LED 阵列和低 NA 物镜，通过多角度照明扩展系统频谱覆盖，最终得到宽视场高分辨率复图像。公开摘要中报告的关键结果包括：

- 分辨率约 0.78 um；
- 视场约 120 mm^2；
- 632 nm 下分辨率不变景深约 0.3 mm；
- 输出为 gigapixel 彩色组织切片图像。

这些参数可作为高级版本目标，不建议作为第一版矩阵规模。

## 6. 采样设计

### 6.1 高分辨率像素尺寸

高分辨率像素尺寸应满足：

\[
\Delta x_{HR} \leq \frac{\lambda}{2 NA_{syn}}
\]

例如：

- \(\lambda=0.532\,um\)
- \(NA_{syn}=0.5\)

则：

\[
\Delta x_{HR}\leq0.532\,um
\]

### 6.2 低分辨率像素尺寸

低分辨率图像对应低 NA 物镜采样：

\[
\Delta x_{LR} = r \Delta x_{HR}
\]

其中 \(r\) 为上采样倍率，例如 4。若 HR 为 512 x 512，LR 为 128 x 128，则 \(r=4\)。

### 6.3 频域索引映射

LED 角度对应的频域偏移需要映射到离散频谱索引：

\[
\Delta u_i = round\left(\frac{k_{x,i}}{2\pi \Delta f_x}\right)
\]

\[
\Delta v_i = round\left(\frac{k_{y,i}}{2\pi \Delta f_y}\right)
\]

其中：

\[
\Delta f_x=\frac{1}{N_{HR}\Delta x_{HR}}
\]

实现时也可以用归一化空间频率：

\[
f_{x,i}=\frac{1}{\lambda}\frac{x_i}{\sqrt{x_i^2+y_i^2+z_i^2}}
\]

\[
\Delta u_i=round(f_{x,i}/\Delta f_x)
\]

## 7. 数据生成流程

输入：

- 高分辨率复样品 `object_hr`；
- pupil `P`；
- LED 频域偏移列表 `led_shifts`；
- 低分辨率尺寸 `lr_size`。

对每个 LED：

1. 计算样品频谱：
   \[
   O_f=\mathcal{F}\{O\}
   \]
2. 根据 LED 偏移裁剪一个低 NA 子频谱：
   \[
   O_{sub,i}=crop(O_f, center+\Delta_i, lr\_size)
   \]
3. 乘以 pupil：
   \[
   \Psi_i=P O_{sub,i}
   \]
4. 反傅里叶变换得到低分辨率复场：
   \[
   \psi_i=\mathcal{F}^{-1}\{\Psi_i\}
   \]
5. 生成强度图：
   \[
   I_i=|\psi_i|^2
   \]
6. 可选加入噪声：
   \[
   I_i^{noise}=Poisson(I_i \cdot photons)/photons + N(0,\sigma^2)
   \]

输出：

- `images_lr`: shape = `[num_leds, Ny_lr, Nx_lr]`
- `led_shifts`: shape = `[num_leds, 2]`
- `pupil`: shape = `[Ny_lr, Nx_lr]`
- `metadata`: wavelength, NA, pixel size, LED geometry

## 8. 重建算法

### 8.1 初始化

基础初始化方式：

1. 取中心 LED 明场图：
   \[
   I_0
   \]
2. 振幅初始化：
   \[
   A_0=resize(\sqrt{I_0}, HR\_size)
   \]
3. 相位初始化为 0：
   \[
   O^{(0)}=A_0\exp(j0)
   \]

也可以使用所有低分辨率图像的均值初始化振幅。

### 8.2 单次 LED 更新

对于当前估计 \(O^{(t)}\)：

1. 计算高分辨率频谱：
   \[
   O_f^{(t)}=\mathcal{F}\{O^{(t)}\}
   \]
2. 按 LED 偏移取子频谱：
   \[
   O_{sub}^{(t)}=crop(O_f^{(t)}, center+\Delta_i)
   \]
3. 经过 pupil：
   \[
   \Psi^{(t)}=P O_{sub}^{(t)}
   \]
4. 反变换得到估计低分辨率复场：
   \[
   \psi^{(t)}=\mathcal{F}^{-1}\{\Psi^{(t)}\}
   \]
5. 用实测强度替换振幅，保留相位：
   \[
   \psi'=\sqrt{I_i}\exp(j\angle\psi^{(t)})
   \]
6. 回到频域：
   \[
   \Psi'=\mathcal{F}\{\psi'\}
   \]
7. 更新子频谱：
   \[
   O_{sub}^{new}=O_{sub}^{(t)}+
   \alpha\frac{P^*}{|P|^2+\epsilon}
   (\Psi'-\Psi^{(t)})
   \]
8. 将 \(O_{sub}^{new}\) 写回高分辨率频谱对应位置。

其中：

- \(\alpha\)：对象更新步长，建议 `0.5-1.0`；
- \(\epsilon\)：防止除零，建议 `1e-8`；
- `P*` 是 pupil 的复共轭。

### 8.3 LED 更新顺序

推荐从中心 LED 开始，由低角度到高角度螺旋式更新：

1. 中心明场；
2. 近轴 LED；
3. 更高角度暗场 LED。

这样通常比随机顺序更稳。

### 8.4 收敛指标

每轮迭代后计算：

\[
error=\frac{\sum_i ||\sqrt{I_i}-|\psi_i^{est}|||_2^2}
{\sum_i ||\sqrt{I_i}||_2^2}
\]

若有仿真真值，可额外计算：

- 振幅 RMSE；
- 相位 RMSE，注意相位常数偏移；
- 频谱相对误差；
- SSIM 或 PSNR。

### 8.5 当前代码实现详解

本项目当前实现的是基础版 Fourier ptychographic microscopy 闭环。它不包含真实相机噪声、pupil 像差校正、LED 位置校正和曝光补偿，重点是把 FPM 的正向成像和相位恢复主循环跑通。

核心入口：

- 单次仿真：`src/run_simulation.py`
- 多 LED 尺寸对比：`src/compare_led_sizes.py`
- RMSE 曲线扫描：`src/sweep_led_rmse.py`
- 核心包：`src/fpm/`

#### 8.5.1 参数配置

所有基础参数集中在 `src/fpm/config.py` 的 `FPMConfig`：

```python
wavelength_um = 0.532
na_obj = 0.08
hr_size = 512
lr_size = 128
led_rows = 15
led_cols = 15
led_pitch_mm = 4.0
led_distance_mm = 80.0
iterations = 30
object_step = 0.8
object_mode = "spotted_phase"
```

其中：

- `hr_size` 是高分辨率复样品和重建结果的尺寸；
- `lr_size` 是每张相机低分辨率图像尺寸；
- `upsample_factor = hr_size / lr_size`，当前默认是 4；
- `led_rows` 和 `led_cols` 决定 LED 图像数量；
- `object_step` 是频域对象更新步长；
- `object_mode` 控制样品类型。

当前支持三种样品：

| 参数 | 含义 | 用途 |
|---|---|---|
| `spotted_phase` | 振幅结构 + 平滑相位 + 随机相位斑点 | 默认模式，能测试相位恢复 |
| `smooth_phase` | 振幅结构 + 平滑相位 | 减少随机相位斑点 |
| `pure_amplitude` | 只有振幅，相位为 0 | 排查相位斑点和相位-振幅串扰 |

#### 8.5.2 高分辨率采样和合成 NA

代码中先由 LED 几何估算最大照明 NA：

\[
NA_{illum,max}=\frac{r_{max}}{\sqrt{r_{max}^2+z^2}}
\]

再得到合成 NA：

\[
NA_{syn}=NA_{obj}+NA_{illum,max}
\]

高分辨率采样间隔取：

\[
\Delta x_{HR}=\frac{\lambda}{2NA_{syn}}
\]

这意味着 LED 阵列越大，最大照明角越大，`dx_hr_um` 会变小，理论可恢复的空间频率范围也更大。

需要注意：这是一种方便仿真的自适应采样设置。若要严格比较不同 LED 阵列下同一个固定物理视场，应进一步固定 `dx_hr_um` 和视场大小，而不是让它随 `NA_syn` 变化。

#### 8.5.3 样品生成

`src/fpm/object.py` 生成复样品：

\[
O(x,y)=A(x,y)\exp(j\phi(x,y))
\]

当前振幅由条纹、环纹和两个暗区域组成，用来提供丰富高频结构。默认相位包含平滑正弦背景和 24 个随机 Gaussian 相位斑点。

这也是之前观察到“原振幅图看不出来的黑斑”的原因：这些斑点本来在相位中，不在振幅真值中。LED 阵列变大后相位结构被恢复出来，也可能通过算法串扰出现在振幅重建图中。

#### 8.5.4 LED 坐标和频域偏移

`src/fpm/led.py` 负责生成 LED 阵列。第 `row, col` 个 LED 的物理坐标为：

\[
x=(col-c_x)p
\]

\[
y=(row-c_y)p
\]

其中 \(p\) 是 LED 间距，\(c_x,c_y\) 是阵列中心坐标。

LED 斜入射的归一化空间频率为：

\[
f_x=\frac{1}{\lambda}\frac{x}{\sqrt{x^2+y^2+z^2}}
\]

\[
f_y=\frac{1}{\lambda}\frac{y}{\sqrt{x^2+y^2+z^2}}
\]

离散频谱偏移为：

\[
shift_x=round(f_x/\Delta f)
\]

\[
shift_y=round(f_y/\Delta f)
\]

代码约定：

- `shift_x` 对应图像列方向；
- `shift_y` 对应图像行方向；
- 高分辨率频谱已经 `fftshift`，频谱中心在数组中央；
- LED 对应的子频谱中心为 `(center_y + shift_y, center_x + shift_x)`。

`filter_valid_leds` 会过滤掉裁剪窗口越界的 LED。当前默认参数下 `15x15` 全部 225 个 LED 都有效。

#### 8.5.5 Pupil 生成

`src/fpm/optics.py` 生成圆形 pupil。pupil 尺寸等于 `lr_size x lr_size`，表示低 NA 物镜一次只能通过这么大的频域子孔径。

截止频率为：

\[
f_c=\frac{NA_{obj}}{\lambda}
\]

圆形 pupil 定义为：

\[
P(f_x,f_y)=1,\quad f_x^2+f_y^2 \leq f_c^2
\]

当前 pupil 是理想二值圆孔，没有相位像差。实际系统中 pupil 边缘、离焦、球差和 LED 位置误差都会影响重建质量。

#### 8.5.6 正向成像

`src/fpm/forward.py` 根据真值样品生成低分辨率强度图像栈。

流程是：

1. 对高分辨率样品做中心化 FFT：

   \[
   O_f=\mathcal{F}\{O\}
   \]

2. 对每个 LED，根据频域偏移裁剪子频谱：

   \[
   O_{sub,i}=crop(O_f, center+\Delta_i)
   \]

3. 乘以 pupil：

   \[
   \Psi_i=P O_{sub,i}
   \]

4. 反变换到低分辨率复场：

   \[
   \psi_i=\mathcal{F}^{-1}\{\Psi_i\}
   \]

5. 相机只记录强度：

   \[
   I_i=|\psi_i|^2
   \]

6. 所有强度图统一除以全局最大值，得到 `images_lr`。

输出图像栈尺寸为：

```text
images_lr.shape = [LED数量, lr_size, lr_size]
```

例如：

- `3x3`：`[9, 128, 128]`
- `5x5`：`[25, 128, 128]`
- `15x15`：`[225, 128, 128]`

#### 8.5.7 重建初始化

`src/fpm/reconstruct.py` 先找到频移最小的 LED 作为中心明场图。初始化对象为：

\[
O^{(0)}=resize(\sqrt{I_{center}})\exp(j0)
\]

也就是：

- 用中心低分辨率强度图的平方根作为振幅；
- 上采样到 `hr_size x hr_size`；
- 初始相位设为 0。

如果 LED 阵列是奇数尺寸，通常存在真正中心 LED。若 LED 阵列是偶数尺寸，则没有严格中心 LED，代码会选频移最小的 LED。这也是偶数阵列相位 RMSE 曲线可能出现异常点的原因之一。

#### 8.5.8 迭代重建主循环

每一轮迭代中，代码按照 LED 频移从小到大更新，也就是从近轴 LED 到高角度 LED。对第 \(i\) 个 LED：

1. 从当前高分辨率频谱估计中裁剪子频谱：

   \[
   O_{sub}^{(t)}=crop(O_f^{(t)}, center+\Delta_i)
   \]

2. 通过 pupil 得到当前低分辨率频谱估计：

   \[
   \Psi^{(t)}=P O_{sub}^{(t)}
   \]

3. 反变换得到低分辨率复场估计：

   \[
   \psi^{(t)}=\mathcal{F}^{-1}\{\Psi^{(t)}\}
   \]

4. 做振幅替换：

   \[
   \psi'=\sqrt{I_i}\exp(j\angle\psi^{(t)})
   \]

   这一步是相位恢复的核心：保留当前估计的相位，强制其振幅满足相机测量值。

5. 将替换后的低分辨率场变回频域：

   \[
   \Psi'=\mathcal{F}\{\psi'\}
   \]

6. 更新高分辨率子频谱：

   \[
   O_{sub}^{new}
   =
   O_{sub}^{(t)}
   +
   \alpha
   \frac{P^*}{|P|^2+\epsilon}
   \left(\Psi'-\Psi^{(t)}\right)
   \]

7. 把更新后的子频谱写回高分辨率频谱。

这个过程等价于：每张低分辨率图像给高分辨率频谱中的一个圆形区域施加约束；由于相邻圆盘有重叠，重叠区域不断传递相位信息，最终全局频谱逐渐自洽。

#### 8.5.9 为什么 LED 阵列越大分辨率越高

每个 LED 对应一个频域圆盘。中心 LED 只采集低频；离轴 LED 会把样品高频搬移到物镜 pupil 内。LED 阵列越大，最大照明角越大，频谱圆盘覆盖越外侧：

\[
NA_{syn}=NA_{obj}+NA_{illum,max}
\]

理论分辨率近似提升为：

\[
\Delta x \approx \frac{\lambda}{2NA_{syn}}
\]

因此：

- `1x1` 接近普通低 NA 明场成像；
- `3x3` 有少量频域扩展；
- `9x9` 可恢复更多纹理和相位；
- `15x15` 覆盖更大频带，振幅 RMSE 明显下降。

但更大的 LED 阵列也会更依赖模型准确性。当前基础算法没有 pupil correction 和 LED correction，因此高角度 LED 也更容易带来条纹、振铃和相位-振幅串扰。

#### 8.5.10 RMSE 的计算方式

振幅 RMSE 在 `src/fpm/metrics.py` 中计算。它先把重建振幅和真值振幅分别归一化到自身最大值，再计算均方根误差：

\[
RMSE_A=
\sqrt{
\frac{1}{N}
\sum
\left(
\frac{|O_{rec}|}{\max |O_{rec}|}
-
\frac{A_{gt}}{\max A_{gt}}
\right)^2
}
\]

相位 RMSE 先计算包裹相位差：

\[
\Delta\phi=angle(\exp(j(\phi_{rec}-\phi_{gt})))
\]

再去掉平均偏移：

\[
\Delta\phi'=\Delta\phi-mean(\Delta\phi)
\]

最后计算：

\[
RMSE_\phi=\sqrt{mean((\Delta\phi')^2)}
\]

这样做是因为相位恢复存在全局常数相位不确定性。

#### 8.5.11 显示归一化和评价指标的区别

PNG 图像只是为了显示，不用于计算 RMSE。

当前振幅显示统一使用 1%-99% 分位数归一化：

```python
lo, hi = percentile(image, [1, 99])
display = clip((image - lo) / (hi - lo), 0, 1)
```

这样可以避免极少数亮点把整张图压暗。它只影响 `reconstruction_amplitude.png` 和对比图里的视觉亮度，不影响：

- `object_rec`
- `fpm_simulation.npz`
- `amplitude_rmse`
- `phase_rmse`
- `error_curve`

因此，定量评价应看 CSV 或 `.npz` 数据，视觉比较应确保所有图用同一显示归一化。

#### 8.5.12 当前脚本对应关系

| 脚本 | 功能 | 典型输出 |
|---|---|---|
| `src/run_simulation.py` | 跑一组指定参数 | `outputs/figures`, `outputs/data/fpm_simulation.npz` |
| `src/compare_led_sizes.py` | 对比多个 LED 尺寸 | `led_size_comparison.png`, `metrics.csv` |
| `src/sweep_led_rmse.py` | 扫描 LED 尺寸并画 RMSE 曲线 | `rmse_curve.png`, `rmse_metrics.csv` |

常用命令：

```bash
conda run -n lensless python src/run_simulation.py --led-rows 15 --led-cols 15
```

```bash
conda run -n lensless python src/compare_led_sizes.py --sizes 3x3 5x5 9x9
```

```bash
conda run -n lensless python src/sweep_led_rmse.py --start 1 --end 15 --odd-only
```

## 9. 建议代码结构

```text
.
├── FPM_算法仿真设计文档.md
├── README.md
├── requirements.txt
├── src/
│   ├── fpm/
│   │   ├── __init__.py
│   │   ├── config.py
│   │   ├── object.py
│   │   ├── led.py
│   │   ├── optics.py
│   │   ├── forward.py
│   │   ├── reconstruct.py
│   │   ├── metrics.py
│   │   └── visualize.py
│   └── run_simulation.py
├── outputs/
│   ├── images_lr/
│   ├── reconstruction/
│   └── figures/
└── tests/
    ├── test_led.py
    ├── test_forward.py
    └── test_reconstruct.py
```

### 9.1 模块职责

| 模块 | 职责 |
|---|---|
| `config.py` | 参数集中管理 |
| `object.py` | 构造振幅、相位和复样品 |
| `led.py` | LED 坐标、照明 NA、频域偏移 |
| `optics.py` | pupil、像差、频域网格 |
| `forward.py` | 生成低分辨率强度图 |
| `reconstruct.py` | FPM 迭代重建 |
| `metrics.py` | 误差、RMSE、PSNR |
| `visualize.py` | 振幅、相位、频谱、曲线绘图 |

## 10. 第一版实现里程碑

### M1：基础对象和频域工具

验收标准：

- 能生成 512 x 512 复样品；
- 能生成圆形 pupil；
- 能画出 pupil 和样品频谱。

### M2：LED 阵列和频谱覆盖

验收标准：

- 能生成 15 x 15 LED 坐标；
- 能计算每个 LED 的频域偏移；
- 能画出所有 pupil 圆盘在频域的覆盖图；
- 覆盖范围对应 \(NA_{syn}\)。

### M3：正向成像仿真

验收标准：

- 能生成 `[225, 128, 128]` 的低分辨率强度图；
- 中心 LED 图像为低通模糊版本；
- 高角度 LED 图像呈暗场/边缘增强特征；
- 所有强度非负，无 NaN。

### M4：FPM 重建

验收标准：

- 20 次迭代内误差下降；
- 重建振幅比中心低分辨率图更清晰；
- 相位图能恢复出主要结构；
- 输出 `amplitude.png`, `phase.png`, `error_curve.png`, `spectrum.png`。

### M5：鲁棒性扩展

验收标准：

- 加入可控噪声后仍可重建；
- 支持不同 LED 阵列尺寸；
- 支持不同 pupil NA；
- 有基础单元测试。

## 11. 关键实现注意事项

### 11.1 FFT 归一化

必须统一 FFT 约定。建议所有正反变换使用 NumPy 默认：

```python
np.fft.fft2
np.fft.ifft2
np.fft.fftshift
np.fft.ifftshift
```

裁剪和写回频谱时，要明确频谱中心是否已经 `fftshift`。建议内部统一使用 shift 后的频谱，中心点在数组中央。

### 11.2 坐标方向

图像数组通常是 `[row, col] = [y, x]`，LED 坐标通常是 `[x, y]`。实现时建议统一约定：

- `shift_x` 对应列方向；
- `shift_y` 对应行方向；
- 裁剪索引用 `[cy + shift_y, cx + shift_x]`。

### 11.3 边界检查

所有 LED 的子频谱裁剪窗口必须位于 HR 频谱范围内。若越界，需要：

- 减小 LED 最大角度；
- 增大 HR 网格；
- 减小 LR 子频谱尺寸；
- 或 padding HR 频谱。

第一版建议直接筛掉越界 LED。

### 11.4 频谱重叠

FPM 依赖相邻低 NA 子频谱之间有足够重叠。若 LED 间距太大、距离太近或 NA 太小，会导致频谱圆盘重叠不足，重建发散或出现伪影。

经验建议：

- 频谱圆盘相邻中心距小于 pupil 直径的 40%；
- 或者重叠率大于约 60%；
- 先用 15 x 15 小角度阵列验证，再逐步加大最大 NA。

### 11.5 相位评价

恢复的相位存在全局常数偏移，因此相位误差不能直接相减。应先去除平均偏移：

\[
\phi_{err} = wrap(\phi_{rec} - \phi_{gt} - mean(\phi_{rec}-\phi_{gt}))
\]

然后再计算 RMSE。

## 12. 推荐默认配置

```python
config = {
    "wavelength_um": 0.532,
    "na_obj": 0.08,
    "hr_size": 512,
    "lr_size": 128,
    "upsample_factor": 4,
    "led_rows": 15,
    "led_cols": 15,
    "led_pitch_mm": 4.0,
    "led_distance_mm": 80.0,
    "iterations": 30,
    "object_step": 0.8,
    "epsilon": 1e-8,
    "noise": {
        "enabled": false,
        "photons": 10000,
        "read_noise_sigma": 0.0
    }
}
```

## 13. 输出图像规范

建议每次运行生成：

| 文件 | 内容 |
|---|---|
| `outputs/figures/object_amplitude_gt.png` | 真值振幅 |
| `outputs/figures/object_phase_gt.png` | 真值相位 |
| `outputs/figures/central_lr.png` | 中心 LED 低分辨率图 |
| `outputs/figures/darkfield_lr.png` | 高角度 LED 图 |
| `outputs/figures/fourier_coverage.png` | 频谱覆盖 |
| `outputs/figures/reconstruction_amplitude.png` | 重建振幅 |
| `outputs/figures/reconstruction_phase.png` | 重建相位 |
| `outputs/figures/error_curve.png` | 收敛曲线 |

## 14. 最小可行伪代码

```python
object_hr = make_complex_object(config)
pupil = make_circular_pupil(config)
leds = make_led_array(config)
led_shifts = compute_frequency_shifts(leds, config)

images_lr = simulate_low_res_images(
    object_hr=object_hr,
    pupil=pupil,
    led_shifts=led_shifts,
    config=config,
)

object_rec, history = reconstruct_fpm(
    images_lr=images_lr,
    pupil=pupil,
    led_shifts=led_shifts,
    config=config,
)

save_figures(object_hr, images_lr, object_rec, history, config)
```

## 15. 测试计划

### 15.1 单元测试

- `test_led_center_shift_is_zero`：中心 LED 频移应为 0；
- `test_pupil_binary_support`：基础 pupil 只能含 0 和 1；
- `test_forward_intensity_nonnegative`：仿真强度图非负；
- `test_crop_writeback_consistency`：频谱裁剪写回位置正确；
- `test_reconstruction_error_decreases`：无噪声情况下误差应下降。

### 15.2 视觉测试

- 中心 LED 图像应是低通模糊图；
- 离轴 LED 图像应包含更多高频边缘；
- 频谱覆盖图应呈 LED 阵列对应的圆盘网格；
- 重建振幅边缘应比中心低分辨率图清晰；
- 相位图不应是随机噪声。

## 16. 常见问题

### 16.1 重建完全不收敛

优先检查：

- LED 频域偏移方向是否写反；
- `fftshift/ifftshift` 是否混用；
- 子频谱裁剪中心是否正确；
- pupil 尺寸是否等于 LR 图像尺寸；
- LED 频谱圆盘是否有足够重叠；
- 强度图是否需要归一化。

### 16.2 重建图像位置翻转或旋转

通常是 `x/y`、`row/col`、FFT shift 约定不一致。建议先用只有一个亮点或简单条纹的样品测试方向。

### 16.3 相位恢复看起来不对

检查：

- 是否用 `sqrt(I)` 替换振幅，而不是直接用 `I`；
- 相位显示是否做了 unwrap 或限定到 `[-pi, pi]`；
- 是否去掉了全局相位偏移；
- LED 阵列是否提供足够角度多样性。

### 16.4 高频伪影明显

可能原因：

- LED 间隔过大，频谱重叠不足；
- 更新步长过大；
- 高角度暗场图信噪比太低；
- pupil 边缘太硬，可尝试 apodization；
- 需要加入 pupil correction。

## 17. 参考来源

1. Zheng, G., Horstmeyer, R., Yang, C. "Wide-field, high-resolution Fourier ptychographic microscopy." Nature Photonics 7, 739-745 (2013). DOI: https://doi.org/10.1038/nphoton.2013.187
2. arXiv 页面：`https://arxiv.org/abs/1405.0226`。该页面摘要说明 FPM 通过多角度低分辨率强度图在傅里叶空间迭代拼接，生成宽视场、高分辨率复样品图像，并报告 0.78 um 分辨率、约 120 mm^2 视场和 0.3 mm 景深。
3. PMC 页面：`https://pmc.ncbi.nlm.nih.gov/articles/PMC4169052/`。该页面为论文开放版本入口。

论文概念和本项目代码的逐项对照见：`论文与代码对照讲解.md`。

## 18. 下一步建议

下一步可以直接实现 M1-M4。为了降低调试难度，第一轮建议固定：

- `hr_size = 512`
- `lr_size = 128`
- `LED = 15 x 15`
- `NA_obj = 0.08`
- `wavelength = 0.532 um`
- 无噪声、无像差

等无噪声闭环跑通后，再加入噪声、pupil 像差和 LED 位置误差。
