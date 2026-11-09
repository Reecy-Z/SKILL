# SKILL

可复用的 Codex SKILL 集合。每个技能放在独立目录中，包含自己的 `SKILL.md`、配套脚本、资源和使用说明，可按需安装。

## 技能目录

| SKILL | 功能 | 使用说明 |
|---|---|---|
| [chemical-mechanism-pairs-optimized](chemical-mechanism-pairs-optimized/SKILL.md) | 来源审阅、完整 pathway 补齐、受约束 g-xTB 端点恢复与 LMDB 发布；内置 Lewis 引擎与数据 | [规范入口](chemical-mechanism-pairs-optimized/SKILL.md) |
| [complex-3d-viewer](complex-3d-viewer/SKILL.md) | 分子和过渡金属配合物的交互式 3D 显示，支持 XYZ、显式共价键/配位箭头、结构对比及 HTML 输出 | [使用与依赖](complex-3d-viewer/README.md) |

## 安装

下载本仓库：

```bash
git clone https://github.com/Reecy-Z/SKILL.git
mkdir -p ~/.agents/skills
```

按需复制一个技能，例如 3D viewer：

```bash
cp -R SKILL/complex-3d-viewer ~/.agents/skills/
```

也可以安装仓库中所有包含 `SKILL.md` 的技能目录：

```bash
for skill in SKILL/*; do
  if [ -f "$skill/SKILL.md" ]; then
    cp -R "$skill" ~/.agents/skills/
  fi
done
```

上述命令适用于 Linux/macOS 和 Windows WSL。更新已有同名技能时，使用新版本完整替换技能目录，避免残留已移除的旧文件。个人技能目录与发现规则见 [Codex 官方文档](https://learn.chatgpt.com/docs/build-skills)；若安装后未显示，重新打开会话或重启 Codex。

依赖按技能分别配置：机理提取技能提供 `requirements.txt`，规范及命令从其 `SKILL.md` 进入；3D viewer 的使用与依赖见其 README。每项机理规则集中在对应的权威文档，首页仅提供入口。

## 调用

在 Codex 对话中明确指定技能，例如：

```text
使用 $complex-3d-viewer，把这个 XYZ 显示为可旋转的 3D 结构。
```

```text
使用 $chemical-mechanism-pairs-optimized，先检查环境，再处理指定论文。
TS 入库并关联 R/P，保留全部未入库候选及原因，输出到新目录。
```

论文、结构数据、输出路径、模型和并发数等任务设置需在当前电脑的对话中指定。

## 仓库结构

```text
SKILL/
├── README.md
├── SKILL_CONTENTS.sha256
├── chemical-mechanism-pairs-optimized/
│   ├── SKILL.md
│   ├── requirements.txt
│   ├── agents/
│   ├── references/
│   ├── scripts/
│   └── tests/
└── complex-3d-viewer/
    ├── SKILL.md
    ├── README.md
    ├── agents/
    ├── assets/
    └── scripts/
```

后续新增技能继续采用独立目录，并在首页目录表中增加入口。`SKILL_CONTENTS.sha256` 覆盖仓库内所有技能文件，可在仓库根目录使用 `sha256sum -c SKILL_CONTENTS.sha256` 核对；Python 缓存、论文、LMDB 和任务输出不纳入技能源码。
