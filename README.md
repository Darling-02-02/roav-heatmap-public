# ROAV Relative-Content Z-score Heatmap

Python scripts for drawing a publication-style heatmap from relative-content data.

The plotting workflow reads an Excel workbook, calculates row-wise Z-scores from the
relative-content sheet, and exports PNG/SVG figures plus source-value tables.

## What Is Included

- `scripts/plot_roac_heatmap.py` — formal plotting script for real data.
- `scripts/plot_roac_heatmap_demo.py` — demo plotting script that generates reproducible mock values from the private workbook layout or the public CSV template.
- `data/relative_content_template.csv` — public data-format template only.
- `data/README.md` — input-table format notes.

Real experimental data and generated outputs are intentionally excluded from the public repository.

## Input Format

The formal script expects an Excel workbook with a relative-content worksheet.
By default it reads:

- file: `ROAV_1.xlsx`
- worksheet index: `2`
- row `1`: sample names
- column `A`: compound name
- column `B`: category
- column `C` onward: relative-content numeric values

Example columns:

```text
化合物名称,分类,0d,2d,4d,6d
```

Use `data/relative_content_template.csv` as the format reference when preparing your
own Excel workbook.

## Z-score Formula

For each compound row, Z-score is calculated from relative-content values as:

```text
Z = (x - row arithmetic mean) / STDEV.S(row)
```

This is row-wise standardization. It uses sample standard deviation, equivalent to
Excel `STDEV.S` or NumPy `std(..., ddof=1)`.

## Usage

Install dependencies:

```powershell
pip install -r requirements.txt
```

Run with the default input name:

```powershell
python scripts\plot_roac_heatmap.py
```

Run with a specific workbook:

```powershell
python scripts\plot_roac_heatmap.py --input path\to\your_data.xlsx
```

Run the demo without private data:

```powershell
python scripts\plot_roac_heatmap_demo.py
```

Change output prefix:

```powershell
python scripts\plot_roac_heatmap.py --input path\to\your_data.xlsx --prefix roav_final
```

Default outputs are written to `outputs/`:

- `roac_heatmap.png`
- `roac_heatmap.svg`
- `roac_heatmap_values.csv`
- `roac_heatmap_zscore_values.xlsx`

## Notes

- The main heatmap shows row-wise Z-score from relative content.
- The ROAV heatmap is not drawn.
- A standalone ROAV colorbar is retained for visual reference, with tick labels `0.1`, `1`, and `100`.
- Chinese text uses SimSun when available; English and numbers use Times New Roman when available.
