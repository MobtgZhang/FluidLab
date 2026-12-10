# FL11 · Rayleigh–Bénard 对流

`run_fluidlab('rayleigh_benard')` 使用扩散尺度、周期 x、上下恒温无滑移边界，底壁温度 1、顶壁 0。默认 `Ra=1000`、`Pr=1`，在 `1-y` 上叠加确定性扰动。设 `cfg.experiment.perturbation=0` 时，导热态应维持零速度且三项 Nu 为 1。短时图集输出瞬时 Nu，统计稳态 Nu 研究需更长时间和网格检查。
