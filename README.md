# Chemical Mechanism Pairs — Optimized

从化学论文和 Supporting Information 提取有来源证据的反应 pair，保存 TMC-BE、R/P 三维结构、真实 TS、细分步骤标签、电荷、多重度及来源，导出 LMDB。

技能入口：[chemical-mechanism-pairs-optimized/SKILL.md](chemical-mechanism-pairs-optimized/SKILL.md)。

## 安装到另一台电脑

```bash
git clone https://github.com/Reecy-Z/SKILL.git
mkdir -p ~/.agents/skills
cp -R SKILL/chemical-mechanism-pairs-optimized ~/.agents/skills/
```

上述命令适用于 Linux/macOS，以及 Windows 的 WSL 环境。若已经安装同名技能，请先保留旧版本，再替换或更新。当前 Codex 的个人技能目录见[官方安装说明](https://learn.chatgpt.com/docs/build-skills)。如果技能尚未显示，重新打开会话或重启 Codex。

然后在 Codex 中明确调用：

```text
使用 $chemical-mechanism-pairs-optimized。
先检查依赖及本机路径，再选一篇具有完整 R/TS/P 的文献验证。
保留全部真实 TS 和 R/P 关联，缺失坐标明确标记，不生成 TS。
输出到新目录，保留所有未入库候选及原因。
```

论文路径、输出目录、模型、并发数，以及未报告电荷/多重度时的处理规则，需在新电脑的任务中明确指定；不会从原电脑的聊天记录自动继承。

## 运行依赖

按实际执行阶段配置依赖，不需要仅为阅读技能就安装全部计算软件。

| 阶段 | 主要依赖 |
|---|---|
| 当前结构导出、合并及校验 | Python、NumPy、RDKit、LMDB |
| 完整结构处理/TMC-BE | SciPy、threadpoolctl、PuLP/CBC，以及外部 Lewis-ILP 引擎 |
| PDF 提取与图像检查 | Poppler，例如 `pdftotext`、`pdftoppm` |
| DOC/XLS 转换 | LibreOffice，按材料格式需要配置 |
| OCR | Tesseract，按材料需要配置 |
| 新建 R/P 的结构资格化或优化 | 经过实际功能验证的 xTB 可执行文件 |

可以在独立 Python 环境中安装主要 Python 包：

```bash
python -m pip install numpy scipy rdkit lmdb threadpoolctl pulp
```

安装 Python 包不能替代对 CBC 求解器、xTB 和材料转换工具的实际可用性检查。

### 外部 Lewis 引擎与路径

本仓库是 SKILL 本体，不包含目录外的完整 `TMC-Lewis-Structure` 项目。完整的 TMC-BE 处理需要另外配置该引擎及其配套数据文件，例如 `ccdc_covalent_radii.json` 和 `tm_nonmetal_bond_limits.json`。

当前主适配器 `scripts/lewis_adapter.py` 保留原电脑的默认引擎路径。迁移后请在支持该参数的生产命令中使用 `--engine /本机路径/Lewis-engine-ILP.py`，Python API 则传入 `engine_path`；同样应指定本机的 xTB 可执行文件。文档中的原电脑路径不是其他电脑的安装要求。

## 当前默认数据导出流程

先按 [TS/结构输入规范](chemical-mechanism-pairs-optimized/references/source-ts-storage.md)准备经过原文审查的当前输入，随后执行：

```bash
cd chemical-mechanism-pairs-optimized
python scripts/structure_release/export.py --input input.json --output NEW_PAPER_RELEASE

# 多个文献结果需要合并时执行：
python scripts/structure_release/combine.py --releases RELEASE_A RELEASE_B --output NEW_COLLECTION

# 在最终选定的 release 上独立校验一次：
python scripts/structure_release/validate.py --release FINAL_RELEASE --report NEW_REPORT.json
```

导出不能代替原文机理审查和必要的结构资格化。保存原始、真实提取的 TS，不生成、插值、优化或补齐缺失 TS；每个 TS 需保留其实际来源以及 R/P 关联。

## 仓库内容

```text
chemical-mechanism-pairs-optimized/
├── SKILL.md       # 技能入口
├── agents/        # Codex 界面元数据
├── references/    # 科学规范、输入规范与操作参考
├── scripts/       # 解析、结构处理、导出、合并及校验工具
└── tests/         # 已有回归测试
```

当前默认发布接口为 `scripts/structure_release/`。其他已有版本目录保持原样，是否使用由对应科学工作流决定。

本仓库不包含 Houk/Lin/Lan 论文、LMDB、工作目录中的专项竞争路线审查或图去重脚本，也不包含聊天中的任务状态。`SKILL_CONTENTS.sha256` 可用于核对上传的技能源码；Python 缓存文件未纳入版本控制。

## 验证打包与相对路径

在安装了所需 Python 包的环境中：

```bash
python -m unittest discover -s chemical-mechanism-pairs-optimized/tests \
  -p test_structure_release.py -v
```

该测试使用临时的合成软件测试数据，检查导出/合并、真实字段保留规则、TS 关联、缺失 TS 标记和不可覆盖行为；它不代表对新论文的科学验证。
