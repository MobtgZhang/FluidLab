# FL10 · 染料与粒子输运

`run_fluidlab('smoke_transport')` 在周期方形域用恒定速度输运 Gaussian 染料，加入常系数标量扩散与无质量粒子。对比 `upwind`、`muscl`、`semi_lagrangian`、`bfecc` 的质量和峰值变化。半拉格朗日及 BFECC 的质量误差与极值变化直接从输出诊断读取。
