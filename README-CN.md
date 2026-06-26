# Mini Optical Fiber Communication（迷你光纤通信）

**从零开始、零依赖的 C 语言实现**，涵盖光纤通信理论、系统设计与物理层建模。每个模块对应大学课程与行业标准（ITU-T、IEEE），将教科书中的物理模型 — 从非线性薛定谔方程（NLSE）到相干检测算法 — 转化为可运行的 C 代码。

## 子模块总览

| 子模块 | 主题 | 参考课程 |
|-----------|--------|-------------|
| [mini-optical-fiber](mini-optical-fiber/) | NLSE / 分步傅里叶法、色散、非线性效应（SPM/XPM/FWM）、调制格式（OOK/QPSK/QAM）、链路预算、误码率估计 | Stanford EE 247, Agrawal |
| [mini-coherent-detection](mini-coherent-detection/) | 星座图映射与解映射、IQ 不平衡补偿、载波相位估计、偏振跟踪、频率恢复 | Stanford EE 247, Kikuchi (JLT 2016) |
| [mini-optical-amplifier](mini-optical-amplifier/) | EDFA（Giles 模型）、拉曼放大器、SOA、ASE 噪声建模、DWDM 级联放大链 | Stanford EE 247, Desurvire |
| [mini-wdm-system](mini-wdm-system/) | ITU-T G.694.1 DWDM / G.694.2 CWDM 波分网格、AWG 设计、FBG 滤波器、复用/解复用器光谱模型、OSNR / Q 因子、RWA 算法 | Stanford EE 247, ITU-T G.694.1 |
| [mini-optical-network](mini-optical-network/) | PON（GPON/EPON/XGS-PON）、路由与波长分配（RWA）、网络保护（APS/UPSR/BLSR）、OADM/ROADM、链路预算 | Stanford EE 347, Ramaswami |
| [mini-optical-source-detector](mini-optical-source-detector/) | 激光二极管速率方程、LED / SLED、PIN / APD 光电探测器、调制格式、偏置控制 | Stanford EE 247, Coldren |
| [mini-photonic-integration](mini-photonic-integration/) | 耦合模理论、传输矩阵法（TMM）、S 参数、光子集成设计综合、数值建模 | UCSB ECE 228A, Okamoto |
| [mini-visible-light-comm](mini-visible-light-comm/) | VLC LOS/NLOS 信道、OOK / PPM / VPPM 调制、DCO-OFDM / ACO-OFDM、LED / PD 模型、MIMO-VLC、色移键控（CSK） | IEEE 802.15.7, Haas (Edinburgh) |

## 设计理念

- **零外部依赖** — 纯 C（C99/C11），仅使用 `libc` 和 `libm`
- **模块自包含** — 每个目录自带 `Makefile`、`include/`、`src/`、`examples/`、`demos/`、`tests/`
- **物理到代码的映射** — 每个模块直接实现教科书公式（Agrawal、Keiser、Ramaswami），具备可追溯的引用
- **实用演示程序** — 链路预算计算器、误码率瀑布曲线、星座图可视化、WDM 波分网格规划器等

## 构建方式

每个模块相互独立。进入模块目录后运行：

```bash
cd mini-optical-fiber
make all    # 构建全部
make test   # 运行测试
```

需要 **GCC** 和 **GNU Make**。

## 项目结构

```
mini-optical-fiber-comm/
├── mini-optical-fiber/              # 光纤传播、调制、器件、系统设计
├── mini-coherent-detection/         # 相干接收机 DSP 链路
├── mini-optical-amplifier/          # EDFA、拉曼、SOA 放大器模型
├── mini-wdm-system/                 # WDM 波分网格、AWG、FBG、复用/解复用器、链路预算
├── mini-optical-network/            # PON 接入网、RWA、保护倒换、ROADM
├── mini-optical-source-detector/    # 激光二极管、LED、PIN、APD 模型
├── mini-photonic-integration/       # 耦合模理论、TMM、光子集成设计
└── mini-visible-light-comm/         # VLC 信道、OFDM、MIMO-VLC、色移键控
```

## 许可证

MIT
