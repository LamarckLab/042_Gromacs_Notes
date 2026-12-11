<h1 align="center">🧬 Gromacs 部署与功能测试笔记</h1>

<p align="center"><em>—— 2026.10.08</em></p>

<p align="center">
  <img src="https://img.shields.io/badge/Tool-GROMACS-blue?style=flat-square" />
  <img src="https://img.shields.io/badge/Field-Molecular%20Dynamics-orange?style=flat-square" />
  <img src="https://img.shields.io/badge/Platform-Linux-555?style=flat-square" />
  <img src="https://img.shields.io/badge/Status-In%20Progress-yellow?style=flat-square" />
</p>

---

## 内容索引

| 文档                                               | 说明                                                                                                   |
| :------------------------------------------------- | :------------------------------------------------------------------------------------------------------ |
| [Gromacs_Setup.md](./Gromacs_Setup.md)             | 在 236server 上部署 GROMACS：前置检查、conda 变体选择、建环境、`gmx -version` 逐字段验收、GPU 实跑验证 |
| [Gromacs_Functions.md](./Gromacs_Functions.md)     | 按流水线阶段记录命令：pdb2gmx → editconf → solvate → genion → EM → NVT → NPT → 成品 MD → 分析          |
| [Gromacs_Format.md](./Gromacs_Format.md)           | 各类文件的格式参考：`.top` 的三层结构、各段的列与函数类型、参数查找链                                  |
| [input_data/](./input_data/)                       | 各功能测试用输入文件                                                                                   |

---

##### [GROMACS 官方文档](https://manual.gromacs.org/current/) &nbsp;|&nbsp; [安装指南](https://manual.gromacs.org/current/install-guide/index.html) &nbsp;|&nbsp; [源码仓库](https://gitlab.com/gromacs/gromacs)
