<p align="left">
  <a href="./README.md">首页</a>
</p>

## Lamarck &nbsp; &nbsp; &nbsp; 2026-10-08
#### 该文档用于在 236server 上部署 GROMACS
---

本次部署走 conda-forge 预编译二进制而非源码编译，原因见下。

## 01  前置检查

GROMACS 2026.4 官方安装指南的硬性要求：cmake ≥ 3.28、CUDA toolkit ≥ 12.1、gcc ≥ 11（C++17）。

```bash
nvidia-smi | head -12
nvcc --version
gcc --version
```

236server 实测：

| 项   | 实测                                  | 源码编译要求 |      |
| :--- | :------------------------------------ | :----------- | :--- |
| 驱动 | 570.133.07                            | —            | ✓    |
| nvcc | release 11.8                          | ≥ 12.1       | ✗    |
| gcc  | 14.2.0（conda-forge，来自 base 环境） | ≥ 11         | ✓    |

`nvidia-smi` 右上角的 `CUDA Version: 12.8` 是**驱动能支持的上限**，不是已安装的工具链版本，与 `nvcc` 报的 11.8 是两回事，不能混为一谈。

nvcc 11.8 低于源码编译要求的 12.1，改走 conda-forge 预编译二进制。

## 02  在 conda-forge 中找 gromacs 包

```bash
conda search -c conda-forge gromacs=2026.3
```

六个变体的取舍：

| build                                     | 取舍                                                             |
| :---------------------------------------- | :--------------------------------------------------------------- |
| **`nompi_cuda_h39c90b0_0`**               | ✅ 混合精度 + CUDA + thread-MPI，单机用这个                       |
| `mpi_openmpi_cuda_*`                      | openmpi 为跨节点准备，单机内部 thread-MPI 已够，引入只增加出错面 |
| `nompi_dblprec_*` `mpi_openmpi_dblprec_*` | 双精度，且不能用 GPU，见下                                       |
| `nompi_h26635d9_100`                      | 纯 CPU 版                                                        |

**关于精度**：GROMACS 默认用混合精度——坐标、速度、受力走 32 位，能量求和、位力、约束这些容易累积舍入误差的操作走 64 位。混合精度可以用 GPU 加速。GROMACS 也支持纯双精度，精度理论上更好，但 GROMACS 的 GPU kernel 只有单精度实现，开双精度会在 cmake 阶段直接报错（`CUDA acceleration is not available in double precision`），只能纯 CPU 跑，成本高出几十倍。所以常规模拟一律用混合精度。

## 03  创建环境

```bash
conda create -n lmk_Gromacs -c conda-forge gromacs=2026.3=nompi_cuda_h39c90b0_0 -y
```

钉死完整 build string，保证日后重装或换机器拿到的是同一个二进制。

**体积**：下载约 2.2 GB。GROMACS 本体只有 60 MB，其余全部是 `cuda-toolkit` 元包拉来的 CUDA 全家桶（`libcublas` 446 MB、`nsight-compute` 319 MB、`libcusolver`、`libnpp`、`cuda-nvvp` 等）。

副产品：这套 `cuda-toolkit` 里带有完整的 nvcc 12.9，在 01 步骤中卡住源码编译的 CUDA 门槛，在本环境内部已不存在。

## 04  验收 `gmx -version`

```bash
conda activate lmk_Gromacs
which gmx
gmx -version
```

`which gmx` 指向 `.../lmk_Gromacs/bin.AVX2_256/gmx`

必须确认的字段：

| 字段                           | 本机实测           | 含义                                                                                    |
| :----------------------------- | :----------------- | :-------------------------------------------------------------------------------------- |
| `GROMACS version`              | 2026.3-conda_forge |                                                                                         |
| `Precision`                    | mixed              | 混合精度，不是误装的双精度版                                                            |
| `MPI library`                  | thread_mpi         | 单机内部多线程，无需 openmpi                                                            |
| `SIMD instructions`            | **AVX2_256**       | Zen 2 该吃到的档位。若显示 SSE2 说明选路出错，CPU 性能会打折                            |
| `GPU support`                  | **CUDA**           | 变体装对了                                                                              |
| `CUDA targets`                 | 含 `86-real`       | 3080Ti/3090 为 sm_86，有原生 cubin，启动时不需 JIT 编译 PTX                             |
| `CUDA driver` / `CUDA runtime` | 12.80 / 12.90      | 运行时比驱动新一个小版本，靠 CUDA minor version 兼容性运行（12.x 要求驱动 ≥ 525.60.13） |

## 05  GPU 实跑验证

`gmx -version` 只证明二进制能加载 CUDA 库，**不能证明 kernel 在卡上执行得起来**。用自带的预平衡水搭一个最小体系补上这一步，零下载。

```bash
mkdir -p /data/lmk/gromacs_inputs /data/lmk/gromacs_outputs
cd /data/lmk/gromacs_outputs
```

`topol` = topology。它只描述"体系由什么组成、相互之间怎么作用"，不含任何坐标——坐标在 `.gro` 里。

最小拓扑 `topol.top`，分子数留空交给 solvate 填：

```bash
cat > topol.top << 'EOF'
#include "oplsaa.ff/forcefield.itp"
#include "oplsaa.ff/spc.itp"

[ system ]
water box

[ molecules ]
EOF
```

文件内容逐行含义（`.top` 的注释符是 `;`，`#` 留给 `#include` 这类预处理指令）：

```
#include "oplsaa.ff/forcefield.itp"   ; 引入 OPLS-AA 力场参数表：原子类型、LJ 参数、键长键角、组合规则
#include "oplsaa.ff/spc.itp"          ; 引入 SPC 水模型，规定一个水分子有哪些原子、各自带多少电荷，以及分子几何怎么约束。

[ system ]
water box                             ; 体系名，盒子尺寸由下一步 gmx solvate 的 -box 5 5 5 指定

[ molecules ]                         ; 分子种类与数量；此处留空，由 gmx solvate 回填为 "SOL  4055"
```

填一个 5 × 5 × 5 nm³ 的纯水盒：

```bash
gmx solvate -cs spc216.gro -box 5 5 5 -o water.gro -p topol.top    # 得到 4055 个水分子 / 12165 原子
```

命令逐项含义：

```
gmx solvate           # 子命令：往盒子里填溶剂，这里是填纯水
  -cs spc216.gro      # 溶剂坐标模板，自带的 216 个水分子小盒；坐标来自它，参数来自上面 include 的 spc.itp
  -box 5 5 5          # 目标盒子边长，x / y / z 三个方向，单位 nm
  -o water.gro        # 输出坐标：每个原子的位置 + 盒子尺寸
  -p topol.top        # 更新拓扑：把实际填入的水分子数写进上面留空的 [ molecules ]
```

`gmx solvate` 是按几何位置把小水盒复制、拼接起来的，填完盒子先做一步能量最小化：把 `water.gro` 里的初始坐标稍微调整一下，刚性的 SPC 水靠平移和转动来错开彼此。

能量最小化（EM = Energy Minimization）参数 `em.mdp`：

```bash
cat > em.mdp << 'EOF'
integrator    = steep
emtol         = 1000.0
emstep        = 0.01
nsteps        = 5000
cutoff-scheme = Verlet
coulombtype   = PME
rcoulomb      = 1.0
rvdw          = 1.0
EOF
```

文件内容逐行含义：

```
integrator    = steep      ; 最陡下降法找低能构型，不是 MD，没有时间概念
emtol         = 1000.0     ; 最大受力降到此值 (kJ/mol/nm) 以下即收敛
emstep        = 0.01       ; 初始步长 (nm)；迈太大解不出 SETTLE 时会自动退回减半
nsteps        = 5000       ; 步数上限；本例 17 步就收敛了，远用不到

cutoff-scheme = Verlet     ; 邻居列表方案，GPU 加速必须用它
coulombtype   = PME        ; 长程静电用 Particle Mesh Ewald，周期性体系的标准做法
rcoulomb      = 1.0        ; 静电实空间截断 (nm)
rvdw          = 1.0        ; 范德华截断 (nm)
                           ; ↑ 这四条必须与 md.mdp 一致，否则两步算的是不同的势能面
```

```bash
gmx grompp -f em.mdp -c water.gro -p topol.top -o em.tpr
gmx mdrun -deffnm em -ntmpi 1 -ntomp 8 -nb cpu
```

这四个扩展名到这一步正好聚齐，先厘清：

| 扩展名 | 内容                                             |
| :----- | :----------------------------------------------- |
| `.top` | 拓扑：体系组成与相互作用，**不含坐标**           |
| `.mdp` | 参数：怎么跑；**只被 grompp 读，mdrun 不读**     |
| `.gro` | 坐标 + 盒子尺寸，**不含相互作用信息**            |
| `.tpr` | 上面三者编译后的二进制产物，`gmx dump -s` 可查看 |

`grompp` 把三份输入编译成一个 `.tpr`，三进一出：

| 参数           | 喂进去的东西             |
| :------------- | :----------------------- |
| `-f em.mdp`    | 怎么跑（参数）           |
| `-c water.gro` | 在哪儿（坐标）           |
| `-p topol.top` | 有什么（拓扑）           |
| `-o em.tpr`    | 编译产物，二进制、自包含 |

`mdrun` 拿 `.tpr` 去跑：

| 参数         | 含义                                                                                                             |
| :----------- | :--------------------------------------------------------------------------------------------------------------- |
| `-deffnm em` | default filename，一次性把所有文件选项的基名设为 `em`：读 `em.tpr`，写 `em.log` / `em.edr` / `em.gro` / `em.trr` |
| `-ntmpi 1`   | thread-MPI 的 rank 数                                                                                            |
| `-ntomp 8`   | 每个 rank 的 OpenMP 线程数；与上一行相乘 = 实际占用 8 个核                                                       |
| `-nb cpu`    | 非键相互作用在 CPU 上算，不用 GPU                                                                                |

这步用 `-nb cpu`：GPU 路径尚未验证，先用已知可靠的 CPU 把体系准备好。

收敛于 17 步，`Maximum force` 降到 352（< emtol 1000），势能由 −7.33e4 降到 **−1.8047e5 kJ/mol**。

> EM 过程中出现 `can not be settled` 是正常的，步长迈大了会自动缩步重试。

正式 MD 的参数文件 `md.mdp`：这段模拟跑 **20 ps**（10000 步 × 2 fs），温度锁在 300 K、盒子体积不变 —— 这种固定住粒子数 N、体积 V、温度 T 的跑法叫 **NVT 系综**。

关于时间单位。
- ps 皮秒，1 ps = 10⁻¹² s。
- fs 飞秒，1 fs = 10⁻¹⁵ s。

```bash
cat > md.mdp << 'EOF'
integrator         = md
nsteps             = 10000
dt                 = 0.002
cutoff-scheme      = Verlet
coulombtype        = PME
rcoulomb           = 1.0
rvdw               = 1.0
tcoupl             = v-rescale
tc-grps            = System
tau-t              = 0.1
ref-t              = 300
constraints        = h-bonds
gen-vel            = yes
gen-temp           = 300
nstxout-compressed = 1000
EOF
```

文件内容逐行含义：

```
integrator         = md        ; leap-frog 积分器，常规 MD
nsteps             = 10000     ; 10000 × 2 fs = 20 ps
dt                 = 0.002     ; 步长 (ps)，即 2 fs；靠下面的 h-bonds 约束才敢用这么大

cutoff-scheme      = Verlet    ; ↓ 这四条与 em.mdp 完全一致
coulombtype        = PME
rcoulomb           = 1.0
rvdw               = 1.0

tcoupl             = v-rescale ; 恒温器：带随机项的速度标度，能给出正确的正则系综
tc-grps            = System    ; 整个体系作为一个控温组
tau-t              = 0.1       ; 控温耦合时间常数 (ps)，越小控得越紧
ref-t              = 300       ; 目标温度 (K)
constraints        = h-bonds   ; 约束含氢的键，去掉体系里最快的那层振动
gen-vel            = yes       ; 从 Maxwell 分布生成初速度（最小化后的构型速度为零）
gen-temp           = 300       ; 生成初速度所用的温度 (K)
nstxout-compressed = 1000      ; 每 1000 步存一帧到 .xtc，这个值直接决定轨迹体积
                               ; 没有 pcoupl → NVT 系综，盒子体积固定不变
```

```bash
export CUDA_DEVICE_ORDER=PCI_BUS_ID    # 本机必须，否则 CUDA 按性能重排卡号
export CUDA_VISIBLE_DEVICES=3

gmx grompp -f md.mdp -c em.gro -p topol.top -o md.tpr
gmx mdrun -deffnm md -ntmpi 1 -ntomp 8 -nb gpu -pme gpu
```

**验收**

mdrun 开头应出现 GPU 任务分配，这才是 kernel 真的在卡上跑的证据：

```
1 GPU selected for this run.
Mapping of GPU IDs to the 2 GPU tasks in the 1 rank on this node:
  PP:0,PME:0
```

末尾性能（单张 3090，12165 原子纯水）：

```
Performance:     1611.165 ns/day      0.107 ms/step
```

纯水是 MD 里最便宜的体系，没有键合项、水分子内部用 SETTLE 解析求解，这个数不能当作预期。溶剂化的抗体-抗原复合物（十万原子量级、带完整蛋白拓扑）在同一张卡上约为每天一两百 ns，差一个数量级。

体系物理上是否正常，要看系综量而不是"没崩"：

```bash
echo -e "Temperature\nPressure\nPotential\n" | gmx energy -f md.edr -o md_energy.xvg
```

| 量          | 实测                      | 判断                                                                                                       |
| :---------- | :------------------------ | :--------------------------------------------------------------------------------------------------------- |
| Potential   | −167398 kJ/mol            | 每分子 −41.3，SPC 水 300 K 的文献值约 −41.5                                                                |
| Temperature | 299.695 ± 0.4 K           | 恒温器工作正常                                                                                             |
| Pressure    | 49.6 ± 22 bar（RMSD 314） | 水的体积模量约 22000 bar，50 bar 仅对应 0.2% 的密度偏差；小盒子瞬时压强涨落本就是几百 bar 量级，只看平均值 |

##### [GROMACS 官方文档](https://manual.gromacs.org/current/) &nbsp;|&nbsp; [安装指南](https://manual.gromacs.org/current/install-guide/index.html) &nbsp;|&nbsp; [conda-forge feedstock](https://github.com/conda-forge/gromacs-feedstock)
