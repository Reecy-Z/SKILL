# Complex 3D Viewer

技能入口：[SKILL.md](SKILL.md)。

使用已打包的 Plotly 分子渲染器，在浏览器中旋转、缩放和检查分子及过渡金属配合物；支持单结构、多个结构对比、紧凑视图、聊天内嵌 HTML 片段和独立 HTML 文件。

## 安装和依赖

将完整 `complex-3d-viewer` 目录放入个人技能目录，例如 `~/.agents/skills/`。脚本按自身位置读取 `assets/`，不依赖原始 TMC-Lewis-Structure 项目。

- 生成 HTML：仅需 Python 标准库，无需安装 Python Plotly、RDKit 或 Lewis 引擎。
- 浏览器显示：默认加载 Plotly 2.27.0 CDN 和可选字体，需要网络。
- 离线页面：通过 `--plotly-js` 指定可信的本地 Plotly JS，生成时嵌入 HTML；不自动下载该依赖。

## XYZ 文件

从已安装的技能目录运行：

```bash
python scripts/render_complex.py \
  --xyz /path/to/complex.xyz \
  --output /path/to/complex.html
```

输入必须是单帧 XYZ，包含原子数、注释行和全部坐标行。保留显式 H 及原子顺序，坐标单位为 Å。XYZ 不含键信息，因此默认只显示原子，不根据距离猜测成键。

## 显式键与配位箭头

提供经过确认的 viewer JSON，通过 `--payload` 读取：

```bash
python scripts/render_complex.py \
  --payload /path/to/view.json --compact \
  --output /path/to/complex.html
```

JSON 的 `atoms`、`coords`、`bonds` 和 `dative_bonds` 格式见 [SKILL.md](SKILL.md)。索引为零基，显示编号为一基。配位箭头保留给定的 donor→acceptor 方向；不把有向 TMC-BE 直接解释为普通键级矩阵，也不重新推断化学状态。

## 对比、内嵌和离线

重复 `--xyz` 或 `--payload` 可生成对比页面，各面板独立旋转；不自动对齐或同步相机。

```bash
python scripts/render_complex.py \
  --xyz /path/to/R.xyz --xyz /path/to/P.xyz \
  --output /path/to/comparison.html
```

`--inline` 输出紧凑聊天 HTML 片段，需由支持内嵌可视化的聊天环境展示。`--compact` 输出完整独立文档的紧凑布局。

```bash
python scripts/render_complex.py \
  --payload /path/to/view.json \
  --plotly-js /path/to/plotly.min.js \
  --output /path/to/offline.html
```

离线 Plotly bundle 通常超过聊天片段的 1 MB 限制，应生成独立文档。此技能支持交互显示和静态图导出，不实现 GIF 或轨迹播放。

打包时保留了原渲染脚本和三个 HTML 模板；仅将技能中的示例调用路径改为相对路径。
