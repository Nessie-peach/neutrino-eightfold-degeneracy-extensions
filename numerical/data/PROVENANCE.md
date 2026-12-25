# PREM 数据来源与格式

- 文件：`prem_obspy_92fd028.nd`
- 来源：ObsPy 仓库 `obspy/taup/data/prem.nd`，固定提交 `92fd0283a2a4af909d072afc774d45663187ed0c`（2015-12-02）
- 下载地址：`https://raw.githubusercontent.com/obspy/obspy/92fd0283a2a4af909d072afc774d45663187ed0c/obspy/taup/data/prem.nd`
- 获取日期：2026-12-19
- SHA-256：`efd8960973133957f14fad0f98e993e0e9236b045d20dda6be61e4bb73917f45`
- 文献：A. M. Dziewonski, D. L. Anderson, "Preliminary reference Earth model", Phys. Earth Planet. Inter. 25 (1981) 297–356.

表格共 91 行，含 `mantle`、`outer-core`、`inner-core` 分段标记。数据列依次为深度（km）、P 波速度（km/s）、S 波速度（km/s）、密度（g/cm³）、Qκ、Qμ；本项目的 `prem_model.py` 读取第 1 列与第 4 列，按层内线性插值，并在重复深度处保持分段到下一深度层。

弦几何与电子分数约定属于本项目声明的建模约定，并非 ObsPy 文件内容：弦两端位于半径 6371 km 球面，路径中点离地心最近；基准取 $Y_e=0.5$，另给出按 Table IV 校准的统一有效 $Y_e=0.494026$ 敏感性检查。
