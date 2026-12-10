# 可复现动画帧

`make gallery` 生成 Taylor–Green、阶梯圆柱、双剪切层和染料的 PNG 帧。各序列使用共同的色标。完整物理采样时间位于 `results/gallery/` 的检查点。展示帧率可独立设置。

```sh
ffmpeg -framerate 12 -i gallery/animations/taylor_green/frame_%06d.png \
  -vf 'scale=trunc(iw/2)*2:trunc(ih/2)*2' -c:v libx264 -pix_fmt yuv420p results/taylor_green.mp4
```
