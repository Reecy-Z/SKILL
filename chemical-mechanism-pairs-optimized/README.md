# Chemical Mechanism Pairs — Optimized

从化学论文和 Supporting Information 提取有来源证据的反应 pair，保存 TMC-BE、R/P 三维结构、真实 TS、细分步骤标签、电荷、多重度及来源，导出 LMDB。

技能入口：[chemical-mechanism-pairs-optimized/SKILL.md](SKILL.md)。

## 安装到另一台电脑

```bash
git clone https://github.com/Reecy-Z/SKILL.git
mkdir -p ~/.agents/skills
cp -R SKILL/chemical-mechanism-pairs-optimized ~/.agents/skills/
python -m pip install -r ~/.agents/skills/chemical-mechanism-pairs-optimized/requirements.txt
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
| 完整结构处理/TMC-BE | SciPy、threadpoolctl、PuLP/CBC；Lewis-ILP 引擎与数据已内置 |
| PDF 提取与图像检查 | Poppler，例如 `pdftotext`、`pdftoppm` |
| DOC/XLS 转换 | LibreOffice，按材料格式需要配置 |
| OCR | Tesseract，按材料需要配置 |
| 新建 R/P 的结构资格化或优化 | 经过实际功能验证的 xTB 可执行文件 |

可以在独立 Python 环境中安装主要 Python 包：

```bash
python -m pip install -r ~/.agents/skills/chemical-mechanism-pairs-optimized/requirements.txt
```

安装 Python 包不能替代对 CBC 求解器、xTB 和材料转换工具的实际可用性检查。

### 内置 Lewis 引擎与路径

以下文件随技能一起复制，运行不再依赖原电脑的 `TMC-Lewis-Structure` 目录：

```text
scripts/lewis_engine/
├── Lewis-engine-ILP.py
├── ccdc_covalent_radii.json
└── tm_nonmetal_bond_limits.json
```

适配器通过 `Path(__file__)` 定位内置引擎，引擎按自己的文件位置读取两个 JSON。移动、重命名 SKILL 目录，或从其他工作目录调用，都不需要修改默认路径。需要替换引擎时，仍可使用 `--engine /自定义路径/Lewis-engine-ILP.py` 或 Python 的 `engine_path`。

内置一份当前 Lewis 引擎与数据，支持标准模型，以及有来源证据约束的 C/S 单自由基与指定金属氧化态。默认闭壳层调用保留原有求解规则。PuLP 使用经过验证的 3.3.2 版本；CBC 可执行文件由运行环境提供，不复制原电脑的求解器二进制。验证环境为 Python 3.11，支持 Linux/macOS 的 POSIX 运行方式及 Windows WSL；不声称支持原生 Windows。

xTB 和文献转换工具仍需要安装。常用 xTB 入口会从 PATH 或当前 Python 环境查找可执行文件，也可通过 `XTB_EXECUTABLE` 或生产命令的 `--xtb-executable` 明确指定；自旋筛查保留用户主目录下已验证的官方 xTB 缓存优先级。

## 当前默认数据导出流程

以下示例从仓库根目录开始，先进入技能目录。

先按 [TS/结构输入规范](references/source-ts-storage.md)准备经过原文审查的当前输入，随后执行：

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
├── requirements.txt  # Python 依赖
├── agents/        # Codex 界面元数据
├── references/    # 科学规范、输入规范与操作参考
├── scripts/       # 解析、结构处理、导出、合并及校验工具
└── tests/         # 已有回归测试
```

当前默认发布接口为 `scripts/structure_release/`。解析与计算工具统一位于 `scripts/`；标准适配器与来源审查适配器共用一份相对路径定位的 Lewis 引擎。仅保留当前工具，不包含历史版本目录、旧格式导出器和文献专项排障脚本。

本仓库不包含 Houk/Lin/Lan 论文、LMDB、工作目录中的专项竞争路线审查或图去重脚本，也不包含聊天中的任务状态。`SKILL_CONTENTS.sha256` 可用于核对上传的技能源码；Python 缓存文件未纳入版本控制。

## 验证打包与相对路径

在安装了所需 Python 包且 CBC 可运行的环境中，从仓库根目录执行：

```bash
python -m unittest discover -s chemical-mechanism-pairs-optimized/tests \
  -p test_portable_lewis.py -v
python -m unittest discover -s chemical-mechanism-pairs-optimized/tests \
  -p test_organic_be.py -v
python -m unittest discover -s chemical-mechanism-pairs-optimized/tests \
  -p test_structure_release.py -v
```

这些测试在临时目录中实际运行 Lewis/CBC，检查金属配位、显式H与电子守恒；将整个 SKILL 复制到含空格的新目录，并从无关工作目录的新 Python 进程调用默认引擎，比较完整 TMC-BE 和配位结果。导出测试还检查合并、TS 关联、缺失 TS 标记和不可覆盖行为。测试结构与 TS 软件夹具不作为新论文的科学验证。
