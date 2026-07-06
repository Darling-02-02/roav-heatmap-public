from __future__ import annotations

import csv
import math
import random
import zipfile
from dataclasses import dataclass
from pathlib import Path
from xml.etree import ElementTree as ET
from xml.sax.saxutils import escape

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap, ListedColormap, LogNorm, Normalize
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Patch
import numpy as np


ROOT = Path(__file__).resolve().parents[1]
INPUT_XLSX = ROOT / "ROAV_1.xlsx"
TEMPLATE_CSV = ROOT / "data" / "relative_content_template.csv"
OUTPUT_DIR = ROOT / "outputs"
RELATIVE_CSV = OUTPUT_DIR / "roac_demo_values.csv"
ZSCORE_XLSX = OUTPUT_DIR / "roac_zscore_values.xlsx"
HEATMAP_PNG = OUTPUT_DIR / "roac_heatmap_demo.png"
HEATMAP_SVG = OUTPUT_DIR / "roac_heatmap_demo.svg"

RELATIVE_SHEET_INDEX = 2
GRID_COLOR = "#F5F5F5"
TIMES_FONT = Path(r"C:\Windows\Fonts\times.ttf")
SIMSUN_FONT = Path(r"C:\Windows\Fonts\simsun.ttc")


@dataclass
class RelativeContentDataset:
    compounds: list[str]
    classes: list[str]
    samples: list[str]
    values: np.ndarray


def font_prop(font_path: Path, size: int, fallback_family: str) -> FontProperties:
    if font_path.exists():
        return FontProperties(fname=str(font_path), size=size)
    return FontProperties(family=fallback_family, size=size)


TIMES_AXIS = font_prop(TIMES_FONT, 12, "Times New Roman")
TIMES_SMALL = font_prop(TIMES_FONT, 10, "Times New Roman")
TIMES_TINY = font_prop(TIMES_FONT, 9, "Times New Roman")
SIMSUN_SMALL = font_prop(SIMSUN_FONT, 11, "SimSun")
SIMSUN_LEGEND = font_prop(SIMSUN_FONT, 10, "SimSun")


def col_to_number(cell_ref: str) -> tuple[int, int]:
    col = 0
    row_text = ""
    for char in cell_ref:
        if char.isalpha():
            col = col * 26 + ord(char.upper()) - 64
        elif char.isdigit():
            row_text += char
    return int(row_text), col


def read_sheet_values(path: Path, sheet_index: int) -> dict[tuple[int, int], str]:
    ns = {"a": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    sheet_path = f"xl/worksheets/sheet{sheet_index}.xml"
    with zipfile.ZipFile(path) as zf:
        if sheet_path not in zf.namelist():
            raise FileNotFoundError(f"未找到工作表: {sheet_path}")

        shared: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in root.findall("a:si", ns):
                shared.append("".join(t.text or "" for t in si.findall(".//a:t", ns)))

        sheet = ET.fromstring(zf.read(sheet_path))
        values: dict[tuple[int, int], str] = {}
        for cell in sheet.findall(".//a:c", ns):
            row, col = col_to_number(cell.attrib["r"])
            cell_type = cell.attrib.get("t")
            value_node = cell.find("a:v", ns)
            inline_node = cell.find("a:is", ns)
            value = ""
            if cell_type == "s" and value_node is not None:
                value = shared[int(value_node.text or "0")]
            elif cell_type == "inlineStr" and inline_node is not None:
                value = "".join(t.text or "" for t in inline_node.findall(".//a:t", ns))
            elif value_node is not None:
                value = value_node.text or ""
            if value != "":
                values[(row, col)] = value
        return values


def load_relative_layout() -> tuple[list[str], list[str], list[str]]:
    if not INPUT_XLSX.exists():
        return load_template_layout()

    values = read_sheet_values(INPUT_XLSX, RELATIVE_SHEET_INDEX)
    if not values:
        raise ValueError("相对含量工作表为空。")

    samples = [values[(1, col)].strip() for col in range(3, 7) if values.get((1, col), "").strip()]
    compounds: list[str] = []
    classes: list[str] = []
    row = 2
    while values.get((row, 1), "").strip():
        compounds.append(values[(row, 1)].strip())
        classes.append(values.get((row, 2), "未分类").strip() or "未分类")
        row += 1

    if not compounds:
        raise ValueError("未在相对含量工作表中识别到化合物行。")
    if not samples:
        raise ValueError("未在相对含量工作表中识别到样本列。")
    return compounds, classes, samples


def load_template_layout() -> tuple[list[str], list[str], list[str]]:
    if not TEMPLATE_CSV.exists():
        raise FileNotFoundError(f"未找到 demo 布局文件: {TEMPLATE_CSV}")

    with TEMPLATE_CSV.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.reader(fh)
        rows = list(reader)

    if len(rows) < 2 or len(rows[0]) < 3:
        raise ValueError("demo 布局 CSV 至少需要包含表头和一行化合物。")

    samples = [value.strip() for value in rows[0][2:] if value.strip()]
    compounds: list[str] = []
    classes: list[str] = []
    for row in rows[1:]:
        if len(row) < 2 or not row[0].strip():
            continue
        compounds.append(row[0].strip())
        classes.append(row[1].strip() or "未分类")

    if not compounds:
        raise ValueError("demo 布局 CSV 未识别到化合物行。")
    if not samples:
        raise ValueError("demo 布局 CSV 未识别到样本列。")
    return compounds, classes, samples


def simulate_relative_content(compounds: list[str], classes: list[str], samples: list[str]) -> np.ndarray:
    """Generate reproducible relative-content values aligned to the ROAV compound rows."""
    random.seed(20260706)
    values = np.zeros((len(compounds), len(samples)), dtype=float)
    class_scale = {"香味": 1.15, "刺鼻味": 0.85}

    for i, cls in enumerate(classes):
        base = random.uniform(math.log10(0.2), math.log10(8.0))
        trend = random.uniform(-0.16, 0.18)
        peak_col = random.randrange(len(samples))
        for j in range(len(samples)):
            peak = 0.22 * math.exp(-((j - peak_col) ** 2) / 1.8)
            noise = random.uniform(-0.10, 0.10)
            value = 10 ** (base + trend * j + peak + noise)
            values[i, j] = value * class_scale.get(cls, 1.0)

    row_totals = values.sum(axis=0, keepdims=True)
    return values / row_totals * 100


def row_zscore(values: np.ndarray) -> np.ndarray:
    """Row-wise Z-score: (x - row arithmetic mean) / STDEV.S(row)."""
    if values.shape[1] < 2:
        return np.zeros_like(values, dtype=float)
    mean = values.mean(axis=1, keepdims=True)
    std = values.std(axis=1, ddof=1, keepdims=True)
    std[std == 0] = 1
    return (values - mean) / std


def write_relative_csv(dataset: RelativeContentDataset) -> None:
    with RELATIVE_CSV.open("w", encoding="utf-8-sig", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["化合物名称", "分类", *dataset.samples])
        for compound, cls, row in zip(dataset.compounds, dataset.classes, dataset.values):
            writer.writerow([compound, cls, *[f"{value:.6g}" for value in row]])


def cell_ref(row: int, col: int) -> str:
    letters = ""
    while col:
        col, rem = divmod(col - 1, 26)
        letters = chr(65 + rem) + letters
    return f"{letters}{row}"


def sheet_xml(rows: list[list[str | float]]) -> str:
    xml_rows: list[str] = []
    for r_idx, row in enumerate(rows, start=1):
        cells: list[str] = []
        for c_idx, value in enumerate(row, start=1):
            ref = cell_ref(r_idx, c_idx)
            if isinstance(value, (int, float, np.floating)):
                cells.append(f'<c r="{ref}"><v>{float(value):.6g}</v></c>')
            else:
                cells.append(f'<c r="{ref}" t="inlineStr"><is><t>{escape(str(value))}</t></is></c>')
        xml_rows.append(f'<row r="{r_idx}">{"".join(cells)}</row>')
    return (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
        f'<sheetData>{"".join(xml_rows)}</sheetData>'
        '</worksheet>'
    )


def write_zscore_xlsx(dataset: RelativeContentDataset) -> None:
    z = row_zscore(dataset.values)
    raw_rows: list[list[str | float]] = [["化合物名称", "分类", *dataset.samples]]
    z_rows: list[list[str | float]] = [["化合物名称", "分类", *dataset.samples]]
    for compound, cls, raw_row, z_row in zip(dataset.compounds, dataset.classes, dataset.values, z):
        raw_rows.append([compound, cls, *[float(x) for x in raw_row]])
        z_rows.append([compound, cls, *[float(x) for x in z_row]])

    content_types = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
  <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
  <Default Extension="xml" ContentType="application/xml"/>
  <Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>
  <Override PartName="/xl/worksheets/sheet1.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>
  <Override PartName="/xl/worksheets/sheet2.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>
  <Override PartName="/docProps/core.xml" ContentType="application/vnd.openxmlformats-package.core-properties+xml"/>
  <Override PartName="/docProps/app.xml" ContentType="application/vnd.openxmlformats-officedocument.extended-properties+xml"/>
</Types>"""
    root_rels = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>
</Relationships>"""
    workbook = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">
  <sheets>
    <sheet name="Relative_content" sheetId="1" r:id="rId1"/>
    <sheet name="Z_score" sheetId="2" r:id="rId2"/>
  </sheets>
</workbook>"""
    workbook_rels = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet1.xml"/>
  <Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet2.xml"/>
</Relationships>"""
    app = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Properties xmlns="http://schemas.openxmlformats.org/officeDocument/2006/extended-properties"><Application>Python</Application></Properties>"""
    core = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<cp:coreProperties xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/core-properties" xmlns:dc="http://purl.org/dc/elements/1.1/"><dc:title>Relative content Z-score values</dc:title></cp:coreProperties>"""

    with zipfile.ZipFile(ZSCORE_XLSX, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("[Content_Types].xml", content_types)
        zf.writestr("_rels/.rels", root_rels)
        zf.writestr("xl/workbook.xml", workbook)
        zf.writestr("xl/_rels/workbook.xml.rels", workbook_rels)
        zf.writestr("xl/worksheets/sheet1.xml", sheet_xml(raw_rows))
        zf.writestr("xl/worksheets/sheet2.xml", sheet_xml(z_rows))
        zf.writestr("docProps/app.xml", app)
        zf.writestr("docProps/core.xml", core)


def add_cell_grid(ax: plt.Axes, n_rows: int, n_cols: int) -> None:
    ax.set_xticks(np.arange(-0.5, n_cols, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, n_rows, 1), minor=True)
    ax.grid(which="minor", color=GRID_COLOR, linestyle="-", linewidth=0.5)
    ax.tick_params(which="minor", bottom=False, left=False)


def configure_matplotlib() -> None:
    mpl.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Times New Roman", "Times", "DejaVu Serif"],
        "font.size": 12,
        "font.weight": "normal",
        "axes.unicode_minus": False,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "figure.dpi": 150,
        "savefig.dpi": 600,
    })


def plot_heatmap(dataset: RelativeContentDataset) -> None:
    order = sorted(range(len(dataset.compounds)), key=lambda i: (dataset.classes[i], dataset.compounds[i]))
    compounds = [dataset.compounds[i] for i in order]
    classes = [dataset.classes[i] for i in order]
    values = dataset.values[order, :]
    z = row_zscore(values)
    n_rows, n_cols = z.shape

    class_names = list(dict.fromkeys(classes))
    class_colors = {
        "香味": "#6CBEF1",
        "刺鼻味": "#BBD768",
    }
    fallback = ["#7F7F7F", "#59A14F", "#B07AA1", "#9C755F"]
    for idx, name in enumerate(class_names):
        class_colors.setdefault(name, fallback[idx % len(fallback)])

    roav_cmap = LinearSegmentedColormap.from_list(
        "roav_colorbar_only",
        ["#EEF3F7", "#C8D7B8", "#B5CD9B", "#8EC253", "#589A0D"],
    )
    z_cmap = LinearSegmentedColormap.from_list(
        "relative_content_zscore",
        ["#2F6B9A", "#9DB7C9", "#FFFFFF", "#D7A18B", "#B55243"],
    )

    configure_matplotlib()
    fig_height = max(5.2, 1.0 + n_rows * 0.28)
    fig = plt.figure(figsize=(8.9, fig_height), constrained_layout=False)

    roav_cb_ax = fig.add_axes([0.060, 0.28, 0.014, 0.52])
    ax_cat = fig.add_axes([0.132, 0.20, 0.026, 0.68])
    ax_z = fig.add_axes([0.159, 0.20, 0.580, 0.68])
    ax_names = fig.add_axes([0.762, 0.20, 0.145, 0.68])

    roav_sm = mpl.cm.ScalarMappable(norm=LogNorm(vmin=0.1, vmax=100), cmap=roav_cmap)
    roav_sm.set_array([])
    roav_cb = fig.colorbar(roav_sm, cax=roav_cb_ax)
    roav_cb.outline.set_visible(False)
    roav_cb.set_label("ROAV", fontproperties=TIMES_SMALL, labelpad=7)
    roav_cb.ax.set_yticks([0.1, 1, 100])
    roav_cb.ax.set_yticklabels(["0.1", "1", "100"], fontproperties=TIMES_TINY)
    roav_cb.ax.yaxis.set_ticks_position("left")
    roav_cb.ax.yaxis.set_label_position("left")
    roav_cb.ax.minorticks_off()
    roav_cb.ax.tick_params(which="major", length=3, width=0.5, direction="out")

    connector_ax = fig.add_axes([0, 0, 1, 1], zorder=0)
    connector_ax.axis("off")
    connector_color = "#8A8A8A"
    roav_x1 = 0.074
    cat_x0 = 0.132
    roav_one_y = 0.28 + 0.52 * float(LogNorm(vmin=0.1, vmax=100)(1))
    connector_specs = (
        (roav_one_y, 0.20),
        (0.80, 0.88),
    )
    for roav_y, cat_y in connector_specs:
        connector_ax.plot(
            [roav_x1, cat_x0],
            [roav_y, cat_y],
            color=connector_color,
            linewidth=0.6,
            transform=fig.transFigure,
            clip_on=False,
        )

    class_index = np.array([class_names.index(cls) for cls in classes]).reshape(-1, 1)
    ax_cat.imshow(
        class_index,
        aspect="auto",
        cmap=ListedColormap([class_colors[name] for name in class_names]),
        norm=BoundaryNorm(np.arange(len(class_names) + 1) - 0.5, len(class_names)),
    )
    ax_cat.set_xticks([])
    ax_cat.set_yticks([])
    for spine in ax_cat.spines.values():
        spine.set_visible(False)

    z_im = ax_z.imshow(z, aspect="auto", cmap=z_cmap, vmin=-2, vmax=2)
    ax_z.set_xticks(np.arange(n_cols))
    ax_z.set_xticklabels(dataset.samples, fontproperties=TIMES_AXIS)
    ax_z.set_yticks(np.arange(n_rows))
    ax_z.set_yticklabels([])
    ax_z.tick_params(length=0)
    add_cell_grid(ax_z, n_rows, n_cols)
    for spine in ax_z.spines.values():
        spine.set_linewidth(0.4)
        spine.set_color("#BDBDBD")

    start = 0
    while start < len(classes):
        end = start
        while end + 1 < len(classes) and classes[end + 1] == classes[start]:
            end += 1
        if end < len(classes) - 1:
            ax_cat.axhline(end + 0.5, color="#6F6F6F", linewidth=0.7)
            ax_z.axhline(end + 0.5, color="#6F6F6F", linewidth=0.7)
        start = end + 1

    ax_names.set_xlim(0, 1)
    ax_names.set_ylim(n_rows - 0.5, -0.5)
    ax_names.axis("off")
    for y, compound in enumerate(compounds):
        ax_names.text(0.0, y, compound, ha="left", va="center", fontproperties=SIMSUN_SMALL, color="#222222")

    z_cb_ax = fig.add_axes([0.948, 0.44, 0.014, 0.38])
    z_cb = fig.colorbar(z_im, cax=z_cb_ax)
    z_cb.outline.set_visible(False)
    z_cb.ax.set_title("Z-score", fontproperties=TIMES_SMALL, pad=6)
    z_cb.ax.tick_params(length=2, width=0.5)
    for tick in z_cb.ax.get_yticklabels():
        tick.set_fontproperties(TIMES_TINY)

    handles = [Patch(facecolor=class_colors[name], edgecolor="none", label=name) for name in class_names]
    class_legend_ax = fig.add_axes([0.919, 0.235, 0.090, 0.115])
    class_legend_ax.axis("off")
    legend = class_legend_ax.legend(
        handles=handles,
        title="类别",
        loc="upper center",
        bbox_to_anchor=(0.5, 1.0),
        ncol=1,
        frameon=False,
        handlelength=1.1,
        handleheight=0.7,
        prop=SIMSUN_LEGEND,
    )
    legend.get_title().set_fontproperties(SIMSUN_LEGEND)

    fig.savefig(HEATMAP_PNG, bbox_inches="tight")
    fig.savefig(HEATMAP_SVG, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    OUTPUT_DIR.mkdir(exist_ok=True)
    compounds, classes, samples = load_relative_layout()
    values = simulate_relative_content(compounds, classes, samples)
    dataset = RelativeContentDataset(compounds, classes, samples, values)
    write_relative_csv(dataset)
    write_zscore_xlsx(dataset)
    plot_heatmap(dataset)
    z = row_zscore(values)
    print(f"input={INPUT_XLSX}")
    print(f"sheet_index={RELATIVE_SHEET_INDEX}")
    print(f"relative_csv={RELATIVE_CSV}")
    print(f"zscore_xlsx={ZSCORE_XLSX}")
    print(f"heatmap_png={HEATMAP_PNG}")
    print(f"heatmap_svg={HEATMAP_SVG}")
    print(f"rows={len(compounds)} samples={len(samples)} relative_min={values.min():.3f} relative_max={values.max():.3f}")
    print(f"zscore_min={z.min():.3f} zscore_max={z.max():.3f}")


if __name__ == "__main__":
    main()
