# Data Format

Do not place real experimental data in the public repository.

Prepare a private Excel workbook using this structure:

| Column | Meaning |
|---|---|
| A | Compound name |
| B | Category, for example `香味` or `刺鼻味` |
| C onward | Relative-content values for each sample/time point |

The first row must contain headers. Example:

```text
化合物名称,分类,0d,2d,4d,6d
Compound_1,香味,12.3,10.5,8.7,9.1
Compound_2,刺鼻味,2.4,3.8,5.1,4.6
```

The formal plotting script reads an Excel workbook, not this CSV directly. The CSV file
in this folder is only a public template for the expected table shape.
