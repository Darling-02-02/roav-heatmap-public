# ROAV Relative-Content Z-score Heatmap Usage

## Formal Script

Use the formal script for real data:

```powershell
python scripts\plot_roac_heatmap.py --input ROAV_1.xlsx
```

By default, the script reads the second worksheet as the relative-content table.

## Expected Excel Format

| Position | Meaning |
|---|---|
| Row 1 | Sample names |
| Column A | Compound name |
| Column B | Category, for example `香味` or `刺鼻味` |
| Column C onward | Relative-content numeric values |

The public repository does not include real data. Use `data/relative_content_template.csv`
as the table-shape reference when preparing a private Excel workbook.

## Z-score Calculation

The heatmap uses row-wise Z-score from relative content:

```text
Z = (x - row arithmetic mean) / STDEV.S(row)
```

This means each compound is standardized independently across samples/time points.

## Output Files

With the default prefix, outputs are written to `outputs/`:

| File | Content |
|---|---|
| `roac_heatmap.png` | Raster heatmap |
| `roac_heatmap.svg` | Editable vector heatmap |
| `roac_heatmap_values.csv` | Parsed relative-content values |
| `roac_heatmap_zscore_values.xlsx` | Relative-content and row-wise Z-score tables |

Change the prefix with:

```powershell
python scripts\plot_roac_heatmap.py --input ROAV_1.xlsx --prefix roav_final
```

## Plot Logic

- The main heatmap shows row-wise Z-score from relative-content values.
- The original ROAV heatmap is not drawn.
- A standalone ROAV colorbar is retained on the left with tick labels `0.1`, `1`, and `100`.
- Two connector lines link the ROAV colorbar to the category annotation strip.
- The category legend title is `类别`.
- The Z-score colorbar label is horizontal at the top of the colorbar.
- Chinese text uses SimSun when available; English and numbers use Times New Roman when available.
