<p align="left">
  <a href="./README.md">首页</a>
</p>

## Lamarck &nbsp; &nbsp; &nbsp; 2026-12-10
#### 该文档为 GROMACS 各类文件的格式参考
---

## topol.top

拓扑文件。描述体系由什么组成、相互之间怎么作用，不含坐标。注释符为 `;`，`#` 留给 `#include` 一类预处理指令。

原子编号在每个 `[ moleculetype ]` 内部局部计数，均从 1 开始。

### `[ moleculetype ]`

```
; Name            nrexcl
Protein_chain_A     3
```

| 字段     | 含义                                      |
| :------- | :---------------------------------------- |
| `Name`   | 分子名，须与 `[ molecules ]` 中的引用一致 |
| `nrexcl` | 排除相隔 N 根键以内原子之间的常规非键作用 |

蛋白为 3，水为 2。

### `[ atoms ]`

```
;   nr       type  resnr residue  atom   cgnr     charge       mass  typeB    chargeB      massB
     1   opls_287      1    LYS      N      1       -0.3    14.0027
```

| 列   | 字段      | 含义                                                  |
| :--- | :-------- | :---------------------------------------------------- |
| 1    | `nr`      | 原子序号，number 的缩写                               |
| 2    | `type`    | 力场原子类型，查 `ffnonbonded.itp` 得 σ、ε 与键合类型 |
| 3    | `resnr`   | 残基编号                                              |
| 4    | `residue` | 残基名                                                |
| 5    | `atom`    | 原子名                                                |
| 6    | `cgnr`    | 电荷组号                                              |
| 7    | `charge`  | 部分电荷，e                                           |
| 8    | `mass`    | 质量，a.m.u.                                          |
| 9    | `typeB`   | B 态原子类型，自由能计算用，常规模拟留空              |
| 10   | `chargeB` | B 态电荷                                              |
| 11   | `massB`   | B 态质量                                              |

`pdb2gmx` 在每个残基前插入一行注释，格式为：

```
; residue   1 LYS rtp LYSH q +2.0
```

`rtp` 后为所用的 `.rtp` 残基模板名，`q` 为该残基净电荷。

### 键合各段

四段的共同点：参数列 `c0 c1 c2 …` 留空，由 `grompp` 按原子类型从力场文件查得。

| 段              | 列                            | 参数来源                          |
| :-------------- | :---------------------------- | :-------------------------------- |
| `[ bonds ]`     | `ai aj funct [c0 c1 c2 c3]`   | `ffbonded.itp` 的 `[ bondtypes ]` |
| `[ pairs ]`     | `ai aj funct [c0 c1 c2 c3]`   | 1-4 作用，按 `fudge` 系数折扣     |
| `[ angles ]`    | `ai aj ak funct [c0 …]`       | `[ angletypes ]`                  |
| `[ dihedrals ]` | `ai aj ak al funct [c0 … c5]` | `[ dihedraltypes ]`               |

参数查找链，以 `[ bonds ]` 的 `1 2 1` 为例：

```
topol.top         原子 1 → opls_287              原子 2 → opls_290
ffnonbonded.itp   opls_287 第二列为键合类型 N3   opls_290 → H3
ffbonded.itp      [ bondtypes ]  H3  N3  1  0.10100  363171.2
                                           ↑ b0(nm)  ↑ kb(kJ/mol/nm²)
```

### `[ system ]` 与 `[ molecules ]`

```
[ system ]
; Name
LYSOZYME

[ molecules ]
; Compound        #mols
Protein_chain_A     1
```

`[ system ]` 为体系名，取自 PDB 标题。`[ molecules ]` 每行为一种分子及其数量，顺序须与坐标文件中的出现顺序一致。

##### [GROMACS 官方文档](https://manual.gromacs.org/current/) &nbsp;|&nbsp; [Topology file format](https://manual.gromacs.org/current/reference-manual/topologies/topology-file-formats.html)
