<p align="left">
  <a href="./README.md">首页</a>
</p>

## Lamarck &nbsp; &nbsp; &nbsp; 2026-12-10
#### 该文档用于记录 236server 上跑 GROMACS 的命令
---

GROMACS 的命令之间是前后依赖的，上一条的产物就是下一条的输入，完整链条见下：

```
pdb2gmx → editconf → solvate → genion → EM → NVT → NPT → 成品 MD → 分析
```

示例体系为 1AKI（鸡蛋清溶菌酶，129 残基），MD 领域的标准入门体系。

*环境 & 路径*
```bash
conda activate lmk_Gromacs
```

*输入输出路径*
```bash
输入目录: /data/lmk/gromacs_inputs      # 原始 PDB
输出目录: /data/lmk/gromacs_outputs     # 全部中间产物与结果，命令都在此目录下执行
```

*GPU选择*
```bash
export CUDA_DEVICE_ORDER=PCI_BUS_ID
export CUDA_VISIBLE_DEVICES=3
```

---

## 一、体系准备

> **01  pdb2gmx —— 从 PDB 生成拓扑**

**输入**：`1AKI_clean.pdb`
**输出**：`1AKI_processed.gro`（补氢后的坐标）、`topol.top`（拓扑）、`posre.itp`（位置约束）

取 PDB 并去掉晶体水（X 射线能解出水分子位置），后面 `solvate` 会自己填一整盒，所以把 PDB 里面的水先去掉：

```bash
cd /data/lmk/gromacs_inputs
wget https://files.rcsb.org/download/1AKI.pdb
grep -v HOH 1AKI.pdb > /data/lmk/gromacs_outputs/1AKI_clean.pdb
```

`pdb2gmx` 是从"一张结构图"到"一个能算物理的体系"的那道桥，它做四件事：补上所有氢原子、给每个原子分配力场原子类型、建出全部键与键角二面角、生成位置约束文件。
```bash
cd /data/lmk/gromacs_outputs
gmx pdb2gmx -f 1AKI_clean.pdb -o 1AKI_processed.gro -water spce
```

命令逐项含义：

```
gmx pdb2gmx                 # 子命令：从结构文件生成拓扑
  -f 1AKI_clean.pdb         # 输入结构
  -o 1AKI_processed.gro     # 输出坐标，补氢之后
  -water spce               # 水模型，与所选力场配套
```

这条命令是**交互式**的，会列出力场清单等待输入编号，本次选 **17（OPLS-AA/L）**，与 `-water spce` 配套。

**验收**  四个互相独立的读数：

| 读数           | 本次实测      | 判据                    |
| :------------- | :------------ | :---------------------- |
| 残基数         | 129 residues  | 溶菌酶就是 129 个残基   |
| `Total mass`   | 14313 a.m.u.  | 溶菌酶分子量约 14.3 kDa |
| 二硫键         | 自动连上 4 对 | 溶菌酶以 4 对二硫键著称 |
| `Total charge` | **8.000 e**   | **必须是整数**          |

最后一条是通用体检项：完整残基的电荷在力场里总凑成整数，**非整数电荷说明有东西不对**（残基被截断、原子缺失、非标准残基被误认）。这个 +8 后面 `genion` 要用来决定加几个 Cl⁻。

另外补氢使原子数从 1001 涨到 1960，多出的 959 个全是氢。

**产物**

| 文件                 | 内容                                                                      |
| :------------------- | :------------------------------------------------------------------------ |
| `1AKI_processed.gro` | 补氢后的坐标 + 盒子尺寸                                                   |
| `topol.top`          | 拓扑，本例 18408 行；格式见 [Gromacs_Format.md](./Gromacs_Format.md)      |
| `posre.itp`          | 位置约束，只约束重原子；由 `.mdp` 的 `define = -DPOSRES` 激活，NVT/NPT 用 |

`topol.top` 末尾的 `[ molecules ]` 此时只有蛋白一行，接下来 `solvate` 和 `genion` 会往这一段追加水和离子。

<br>

> **02  editconf —— 定义周期性盒子**

**输入**：`1AKI_processed.gro`
**输出**：`1AKI_newbox.gro`

MD 用周期性边界条件，盒子在三个方向无限复制，分子跑出一侧会从对侧回来。好处是用几千个水分子就能模拟出"无限大溶液"，没有人为的真空界面；代价是蛋白可能会看到自己的副本，与副本发生相互作用。

官方参考手册给出的尺寸要求：**盒子边长 ≥ 蛋白在该方向的长度 + 2 × Rc**（Rc 为截断半径），即溶质四周至少留一个截断半径的水层。本例 `rvdw` / `rcoulomb` 均为 1.0 nm，故取 `-d 1.0`。

```bash
gmx editconf -f 1AKI_processed.gro -o 1AKI_newbox.gro -c -d 1.0 -bt cubic
```

命令逐项含义：

```
gmx editconf                 # 子命令：改坐标文件的盒子与摆放，不碰拓扑
  -f 1AKI_processed.gro      # 输入结构
  -o 1AKI_newbox.gro         # 输出结构
  -c                         # 把溶质放到盒子正中
  -d 1.0                     # 溶质到盒子边界至少 1.0 nm
  -bt cubic                  # 盒子形状
```

**`-bt` 的取舍**：球形蛋白用 `dodecahedron` 更优。同样的镜像间距下，菱形十二面体体积只有立方体的 71%，**省约 29% 算力**，物理完全等价。本例为对照教程用 `cubic`。

**验收**

```
system size :  3.817  4.234  3.454 (nm)    ← 各轴向实际跨度
diameter    :  5.010               (nm)    ← 任意两原子间最大距离
new box     :  7.010  7.010  7.010 (nm)
new center  :  3.505  3.505  3.505 (nm)    ← 正好是边长的一半，居中成功
box volume  :  123.38 → 344.48     (nm³)
```

`7.010 = 5.010 + 2 × 1.0`，`-d` 是加在 **diameter** 上而不是各轴跨度上。因为蛋白在模拟中会转动，盒子却是固定的，按最长的对角线定边长才能保证**任何朝向下**都满足尺寸要求。

<br>

> **03  solvate —— 填水**

**输入**：`1AKI_newbox.gro`
**输出**：`1AKI_solv.gro`，并更新 `topol.top`

```bash
gmx solvate -cp 1AKI_newbox.gro -cs spc216.gro -o 1AKI_solv.gro -p topol.top
```

命令逐项含义：

```
gmx solvate
  -cp 1AKI_newbox.gro        # 溶质坐标；盒子沿用此文件里的，故不需要 -box
  -cs spc216.gro             # 溶剂模板，自带的 216 个水分子小盒
  -o 1AKI_solv.gro           # 输出
  -p topol.top               # 回填水分子数到 [ molecules ]
```

`solvate` 先把水铺满整个盒子，再把重叠的扣掉，输出里是两类：

```
Removed 5451 solvent atoms due to solvent-solvent overlap   ← 小水盒拼接缝处
Removed 1869 solvent atoms due to solute-solvent overlap    ← 撞到蛋白，共 623 个水分子
```

第二类就是给蛋白"挖洞"。注意删除判据用的是**按原子名猜的范德华半径**（运行时有 WARNING 说明），所以挖得很粗糙，近接触依然存在，这是后面必须做能量最小化的原因。

**验收**

| 读数   | 本次实测    | 判据                             |
| :----- | :---------- | :------------------------------- |
| 原子数 | 33892       | 1960（蛋白）+ 31932（水）        |
| 残基数 | 10773       | 129（蛋白）+ 10644（水）         |
| 体积   | 344.484 nm³ | 与 `editconf` 定的一致           |
| 密度   | 997.935 g/l | 接近水的实验密度，说明盒子填满了 |

`[ molecules ]` 此时为两行，顺序须与坐标文件一致（蛋白在前、水在后）。

<br>

> **04  genion —— 中和净电荷**

**输入**：`ions.tpr`
**输出**：`1AKI_solv_ions.gro`，并更新 `topol.top`

`pdb2gmx` 报的 `Total charge 8.000 e` 要在这一步处理掉，需要加反离子中和。

`genion` 不接受 `.gro` 而要 `.tpr`，因为它需要知道哪些原子属于同一个水分子才能整体替换（genion 每放入一个离子，就移走一整个水分子），所以先编一个 tpr：

```bash
cat > em.mdp << 'EOF'
integrator    = steep
emtol         = 1000.0
emstep        = 0.01
nsteps        = 50000
cutoff-scheme = Verlet
coulombtype   = PME
rcoulomb      = 1.0
rvdw          = 1.0
EOF

gmx grompp -f em.mdp -c 1AKI_solv.gro -p topol.top -o ions.tpr -maxwarn 1
```

此处的 `em.mdp` 与下一步能量最小化共用一份。`genion` 只从 tpr 里读拓扑和坐标，mdp 中的积分参数它不看。

> **关于 `-maxwarn 1`**：不加这个 flag，`grompp` 会因为一条 WARNING 直接中止。

```bash
gmx genion -s ions.tpr -o 1AKI_solv_ions.gro -p topol.top -pname NA -nname CL -neutral
```

命令逐项含义：

```
gmx genion
  -s ions.tpr                # 输入 tpr
  -o 1AKI_solv_ions.gro      # 输出坐标
  -p topol.top               # 更新 [ molecules ]
  -pname NA                  # 正离子名
  -nname CL                  # 负离子名
  -neutral                   # 只加到电中性为止，不额外加盐
```

这条命令是**交互式**的，会列出 index group 问你替换哪一组，选 **`SOL`**。

**验收**

```
Will try to add 0 NA ions and 8 CL ions.      ← -neutral 据 +8 算出来的
Replacing 8 solute molecules ... by 0 NA and 8 CL ions.

[ molecules ]
Protein_chain_A     1
SOL         10636                              ← 10644 − 8
CL               8
```

至此体系搭建完毕：蛋白 + 水 + 反离子，净电荷为零。

---

## 二、能量最小化与平衡

这部分的目的是把体系交到成品 MD 手上时各项都已就位：能量上没有坏接触（EM）、温度到 300 K（NVT）、密度物理正确（NPT）。**蛋白全程被位置约束钉住**，直到第 08 步才松开。

> **05  EM —— 能量最小化**

**输入**：`1AKI_solv_ions.gro`
**输出**：`em.gro`

`em.mdp` 在上一步已经建好，两处共用。坏接触有三个来源：`solvate` 按猜的半径挖洞、`genion` 直接替换水的位置、以及 `pdb2gmx` 按几何规则摆的 959 个氢。第三个遍布整个蛋白，是这一步的主要对象。

此时 `.mdp` 里没有 `define = -DPOSRES`，蛋白是自由的 —— EM 阶段就该如此，要让整个体系落到一个合理的局部极小。

```bash
gmx grompp -f em.mdp -c 1AKI_solv_ions.gro -p topol.top -o em.tpr
gmx mdrun -v -deffnm em -ntmpi 1 -ntomp 8 -nb gpu
```

`-v` 逐步打印 Fmax，否则屏幕上几分钟没有任何输出。

**验收**

| 读数               | 本次实测                                | 判据                                      |
| :----------------- | :-------------------------------------- | :---------------------------------------- |
| 收敛               | `converged to Fmax < 1000 in 855 steps` | 必须是 converged，不能是 did not converge |
| `Potential Energy` | **−5.8698e+05** kJ/mol                  | 大负数                                    |
| `Maximum force`    | 944                                     | < `emtol`                                 |
| `Norm of force`    | 21.2                                    | 比 Fmax 小两个数量级，说明只剩个别原子紧  |

写出的 `em.gro` 是全程**能量最低的那一份**（日志里的 `writing lowest energy coordinates`），不是最后一步的坐标。

<br>

> **06  NVT —— 恒温平衡**

**输入**：`em.gro`
**输出**：`nvt.gro`、`nvt.cpt`

EM 之后温度是 0 K，所有原子静止。这一步生成初速度并升到 300 K，盒子体积固定。

```bash
cat > nvt.mdp << 'EOF'
define                  = -DPOSRES      ; 启用 posre.itp，钉住蛋白重原子

integrator              = md
nsteps                  = 50000         ; 50000 × 2 fs = 100 ps
dt                      = 0.002

cutoff-scheme           = Verlet
coulombtype             = PME
rcoulomb                = 1.0
rvdw                    = 1.0
DispCorr                = EnerPres      ; 补偿 rvdw 截断之外丢掉的色散吸引

constraints             = h-bonds
continuation            = no            ; EM 之后第一段动力学，起始坐标要先施加约束

tcoupl                  = V-rescale
tc-grps                 = Protein Non-Protein
tau-t                   = 0.1     0.1
ref-t                   = 300     300

pcoupl                  = no            ; NVT：不控压，体积固定

gen-vel                 = yes
gen-temp                = 300
gen-seed                = -1

nstxout-compressed      = 500
nstenergy               = 500
nstlog                  = 500
EOF

gmx grompp -f nvt.mdp -c em.gro -r em.gro -p topol.top -o nvt.tpr
gmx mdrun -deffnm nvt -ntmpi 1 -ntomp 8 -nb gpu
```

`-r em.gro` 是 `define = -DPOSRES` 带来的，指定位置约束"钉到哪里"的参考坐标，不给会报错。

**为什么要钉住蛋白**：EM 之后水的排布仍是 `solvate` 按几何堆出来的，表面氢键网络没形成。接下来 100 ps 里水会剧烈重排，这个冲击足以把刚最小化好的结构推乱。先固定蛋白，让水自己安顿好。`posre.itp` 只收录重原子，补的氢是自由的。

**为什么控温要分两组**：GROMACS 建议把蛋白质分为一组，把水和离子放在另一组。分组的用处是让恒温器分别根据两组的动能调节温度，避免在某些情况下出现全体系平均温度达标，水偏热、蛋白质偏冷的现象。

**验收**

```bash
echo -e "Temperature\nT-Protein\nT-non-Protein\n" | gmx energy -f nvt.edr -b 20 -o temp.xvg
```

| 项              | 公式 `T√(2/N_df)` | 本次实测（20–100 ps） |
| :-------------- | :---------------- | :-------------------- |
| `Temperature`   | 1.62 K            | 299.949，RMSD 1.82    |
| `T-Protein`     | 6.05 K            | 299.452，RMSD 5.92    |
| `T-non-Protein` | 1.68 K            | 299.987,  RMSD 1.71   |

三个平均值都应落在 300 K 附近。**`T-Protein` 与 `T-non-Protein` 之差只有 0.4 K，在噪声量级内** —— 真出了 hot solvent/cold solute 的话这个差会是 10–20 K。

> **`-b 20` 不是可选的。** 不掐掉前 20 ps 的话三项 RMSD 分别是 3.09 / 6.87 / 2.98，普遍虚高一倍，漂移也翻倍。**统计之前必须扔掉平衡段**，判断方法就是用不同 `-b` 值算两遍看统计量稳不稳定。这条对后面所有分析都成立。

<br>

> **07  NPT —— 恒压平衡**

**输入**：`nvt.gro` + `nvt.cpt`
**输出**：`npt.gro`、`npt.cpt`

NVT 之后盒子体积还是 `editconf` 画的那个数，密度是 `solvate` 按几何堆出来的。这一步开启压力耦合，让盒子缩放到 1 bar 对应的体积。

```bash
cat > npt.mdp << 'EOF'
define                  = -DPOSRES      ; 保持：蛋白仍然钉住

integrator              = md
nsteps                  = 50000         ; 100 ps
dt                      = 0.002

cutoff-scheme           = Verlet
coulombtype             = PME
rcoulomb                = 1.0
rvdw                    = 1.0
DispCorr                = EnerPres

constraints             = h-bonds
continuation            = yes           ; 接着 NVT 跑，起始坐标已满足约束

tcoupl                  = V-rescale
tc-grps                 = Protein Non-Protein
tau-t                   = 0.1     0.1
ref-t                   = 300     300

pcoupl                  = C-rescale     ; 开启压力耦合
pcoupltype              = isotropic     ; 各向同性，盒子三方向等比缩放
tau-p                   = 2.0           ; 压力耦合时间常数 (ps)，比 tau-t 大一个数量级
ref-p                   = 1.0           ; 目标压强 (bar)
compressibility         = 4.5e-5        ; 水的等温压缩率 (bar⁻¹)
refcoord-scaling        = com           ; 盒子缩放时，位置约束的参考坐标跟着缩放

gen-vel                 = no            ; 速度从 NVT 继承

nstxout-compressed      = 500
nstenergy               = 500
nstlog                  = 500
EOF

gmx grompp -f npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top -o npt.tpr
gmx mdrun -deffnm npt -ntmpi 1 -ntomp 8 -nb gpu
```

`-t nvt.cpt` 是新的。checkpoint 里存着速度和恒温器的内部状态，这样 NPT 才是真正"接着"NVT 跑；`-c` 只给坐标。

**压浴选 `C-rescale` 而不是 `Parrinello-Rahman`**，是因为我们正是从一个压强未受控的 NVT 状态过来的。对比 C-rescale，手册中提到："including a stochastic term to **enforce correct volume fluctuations** ... It can be used for **both equilibration and production**."

`refcoord-scaling = com` 在位置约束和压力耦合同时存在时必须设：盒子缩放时所有坐标都变，参考坐标不跟着缩放的话弹簧会把原子往已经不对的位置拽。

**验收**

```bash
echo -e "Density\nPressure\nVolume\n" | gmx energy -f npt.edr -b 20 -o npt_check.xvg
```

| 项         | 本次实测（20–100 ps）        | 判据                                |
| :--------- | :--------------------------- | :---------------------------------- |
| `Density`  | **1018.75** kg/m³，漂移 1.48 | 关键是漂移要小                      |
| `Volume`   | 336.115 nm³（原 344.484）    | 缩了 2.4%，压浴确实在工作           |
| `Pressure` | −25.0 ± 6 bar，RMSD 150.67   | 只要没系统性偏出几百 bar 即可（压强在 MD 里难收敛） |

---

## 三、成品 MD

> **08  成品 MD**

**输入**：`npt.gro` + `npt.cpt`
**输出**：`md.xtc`（轨迹）、`md.edr`（能量）、`md.gro`（末帧构型）

只有一个关键改动，但它是整个流程的转折点：**删掉 `define = -DPOSRES`，松开蛋白**。前三步一直把它钉着是为了溶剂就位；现在溶剂环境已经物理正确，蛋白才被允许自由运动。**从这里开始产生的轨迹才是能拿去分析的数据。**

```bash
cat > md.mdp << 'EOF'
integrator              = md            ; 无 define 行：蛋白自由
nsteps                  = 500000        ; 500000 × 2 fs = 1 ns
dt                      = 0.002

cutoff-scheme           = Verlet
coulombtype             = PME
rcoulomb                = 1.0
rvdw                    = 1.0
DispCorr                = EnerPres

constraints             = h-bonds
continuation            = yes

tcoupl                  = V-rescale
tc-grps                 = Protein Non-Protein
tau-t                   = 0.1     0.1
ref-t                   = 300     300

pcoupl                  = C-rescale
pcoupltype              = isotropic
tau-p                   = 2.0
ref-p                   = 1.0
compressibility         = 4.5e-5
                                        ; 无 refcoord-scaling：没有位置约束了

gen-vel                 = no

nstxout-compressed      = 1000          ; 每 2 ps 存一帧，1 ns 共 500 帧
nstenergy               = 1000
nstlog                  = 1000
EOF

gmx grompp -f md.mdp -c npt.gro -t npt.cpt -p topol.top -o md.tpr
gmx mdrun -deffnm md -ntmpi 1 -ntomp 8 -nb gpu
```

`-r` 没了，因为不再有位置约束。

`nstxout-compressed` 直接决定轨迹体积，是长轨迹最需要权衡的参数：本例 1 ns 存 500 帧产生 86 MB；真实的 100 ns 抗体复合物按同样密度会是几十 GB。

**本例 1 ns 只用于把流程走通并供分析命令练手。真做研究至少是 100 ns × 3 条独立重复** —— 单条轨迹只是一个样本，结论需要重复实验支撑。

**性能参考**（33876 原子，单卡，`-ntmpi 1 -ntomp 8 -nb gpu`）

| 阶段    | 3080Ti | 3090 | 说明                   |
| :------ | :----- | :--- | :--------------------- |
| NVT     | 697    | 787  | 有位置约束             |
| NPT     | 584    | 672  | 再加压力耦合的位力计算 |
| 成品 MD | 694    | 750  | 位置约束已移除         |

按 3090 的数字外推，十万原子量级的抗体-抗原复合物约 **250 ns/day**，一条 100 ns 轨迹 10 小时。

---

## 四、分析

分析命令大多是交互式的，需要选 index group。顺序上：先做 PBC 修正，再核验盒子是否够大，最后才算结构量。

> **09  trjconv —— PBC 修正**
>
> Periodic Boundary Conditions（周期性边界条件）

**输入**：`md.xtc` + `md.tpr`
**输出**：`md_noPBC.xtc`

模拟时分子会扩散，原子越过盒子边界时 PBC 把它从对面绕回来，于是轨迹里出现两种畸变：**分子被切开**（蛋白一半在盒子左边、一半在右边），以及**坐标跳变**（某原子上一帧 x=0.1，下一帧 x=6.9）。

`-pbc mol` 按质心把每个分子整体放回盒子（分子因此保持完整），`-center` 则逐帧将蛋白质的几何中心移动至模拟盒子的中心

```bash
gmx trjconv -s md.tpr -f md.xtc -o md_noPBC.xtc -pbc mol -center
```

会问两次，是两个不同的问题：

1. `Select group for centering` → **`Protein`**，用哪个组定中心
2. `Select group for output` → **`System`**，输出哪些原子

<br>

> **10  gmx mindist —— 核验盒子是否够大**

**输入**：`md.tpr` + **`md.xtc`**（原始轨迹，不是修正后的）
**输出**：`mindist.xvg`

`-pi` 计算蛋白与自己最近的那个**周期性镜像**之间的距离，盒子定小了蛋白会和自己的副本相互作用，在三维空间中，中心盒子周围有 26 个平移对称形成的邻接盒子。

```bash
gmx mindist -s md.tpr -f md.xtc -pi -od mindist.xvg
```

选 `Protein`。输出五列：

| 列   | 图例       | 含义                               |
| :--- | :--------- | :--------------------------------- |
| 1    | —          | 时间 (ps)                          |
| 2    | `min per.` | **最小周期性镜像距离，判据看这列** |
| 3    | `max int.` | 所选组自身的最大内部距离           |
| 4–6  | `box1/2/3` | 三个方向的盒子边长                 |

**判据**：第 2 列应始终 > **2 × rvdw**。本例 rvdw = 1.0 nm，安全线即 2.0 nm。

| 读数             | 本次实测          | 判断                |
| :--------------- | :---------------- | :------------------ |
| 最小镜像距离     | 最小 **2.794** nm | 高出安全线 0.794 nm |
| 低于 2×rvdw 的帧 | **0 / 501**       | 通过                |

<br>

> **11  gmx rms —— 骨架 RMSD**

**输入**：`md.tpr` + `md_noPBC.xtc`
**输出**：`rmsd.xvg`

计算蛋白质主链相对于初始结构的 RMSD 随时间的变化，评估其构象稳定性

```bash
gmx rms -s md.tpr -f md_noPBC.xtc -o rmsd.xvg -tu ns
```

也问两次，**两次都选 `Backbone`**：

1. `Select group for least squares fit` → 用哪些原子做叠合
2. `Select group for RMSD calculation` → 对哪些原子算偏差

**验收**

| 读数 | 本次实测 |
| :--- | :------- |
| 平均 | 0.099 nm |
| 最大 | 0.129 nm |
| 末帧 | 0.101 nm |

溶菌酶是紧实球状蛋白，骨架 RMSD 稳定在 0.10 nm（1 Å）量级属正常。**但光看平均值不够，要确认它走平了**：

```
0.0–0.1 ns   0.0754   ← 上升段
0.1–0.2 ns   0.1021
0.2–0.3 ns   0.1102   峰值
0.3–1.0 ns   在 0.094 – 0.107 之间振荡
```

前 0.1–0.2 ns 是弛豫，之后平稳。

##### [GROMACS 官方文档](https://manual.gromacs.org/current/) &nbsp;|&nbsp; [gmx grompp](https://manual.gromacs.org/current/onlinehelp/gmx-grompp.html) &nbsp;|&nbsp; [gmx mdrun](https://manual.gromacs.org/current/onlinehelp/gmx-mdrun.html) &nbsp;|&nbsp; [gmx trjconv](https://manual.gromacs.org/current/onlinehelp/gmx-trjconv.html) &nbsp;|&nbsp; [gmx mindist](https://manual.gromacs.org/current/onlinehelp/gmx-mindist.html) &nbsp;|&nbsp; [gmx rms](https://manual.gromacs.org/current/onlinehelp/gmx-rms.html) &nbsp;|&nbsp; [mdp options](https://manual.gromacs.org/current/user-guide/mdp-options.html)
