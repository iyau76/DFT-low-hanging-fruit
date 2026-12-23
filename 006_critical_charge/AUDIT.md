# 复核要点

- 证据来源为原项目 dft/threshold_upper/trial_100.json。程序直接应用 Laguerre 递推，逐项核对存档的两个二次型。基组外误差由全空间残差控制。脚本不读取预先算好的临界区间。
- [Hill 1977](https://doi.org/10.1103/PhysRevLett.38.643)用于正指数计数。[Hundertmark、Jex 与 Lange](https://arxiv.org/abs/1908.04883)及其文献涉及阈值态存在与衰减。谱计数、阈值本征态存在、加权乘子极限、距离坐标链式法则和积分恒等式需要人工核验。
- [Estienne 等 2014](https://doi.org/10.1103/PhysRevLett.112.173001)是数值参照。比对数值位数不能建立严格下界。本条未主张首次或最窄区间。
- 攻击点之一是连续谱边缘的试探态可混入一个极远电子。仅有加权误差不足以控制普通归一化。正文使用截断的平方根距离乘子，再以中心化的一阶矩控制交叉项。
- 攻击点之二是输入 JSON 中的 H、V 可能与 trial 不相符。二者只用于一致性检验。主结果从新算的 h、v 导出。区间常数的严格不等式由有理数比较决定。
- 分数权积分的整数变换令每个系数携带 $q^{2(M-i-j-k)}$，其中 $q=3,2$，$M=103$。每个变换轴补偿相应级差，未变换的轴按单位权恢复。平方根一律向上取整。详细的坐标算符见 portable/README.md，主证书用了更紧的立方根有理上界。
- 便携版供单独复现 [Left to Solve 题目](https://lefttosolve.com/physics/p/two-electron-atom-critical-nuclear-charge) 的较宽区间。尚未向平台提交。
