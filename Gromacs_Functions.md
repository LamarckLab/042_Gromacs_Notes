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

`pdb2gmx` 是从"一张结构图"到"一个能算物理的体系"的那道桥，它做四件事：补上所有氢原子、给每个原子分配力场原子类型、按残基模板建出全部键与键角二面角、生成位置约束文件。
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

##### [GROMACS 官方文档](https://manual.gromacs.org/current/) &nbsp;|&nbsp; [gmx pdb2gmx](https://manual.gromacs.org/current/onlinehelp/gmx-pdb2gmx.html) &nbsp;|&nbsp; [gmx editconf](https://manual.gromacs.org/current/onlinehelp/gmx-editconf.html) &nbsp;|&nbsp; [gmx solvate](https://manual.gromacs.org/current/onlinehelp/gmx-solvate.html) &nbsp;|&nbsp; [gmx genion](https://manual.gromacs.org/current/onlinehelp/gmx-genion.html)
