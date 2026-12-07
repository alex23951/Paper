"""Convert Diagnosis.xlsx to the row-list JSON score_zheng.py reads:
rows[0] = {column letter: header}, rows[1:] = {column letter: value}, blank cells omitted."""
import json, sys
from openpyxl import load_workbook
from openpyxl.utils import get_column_letter

wb = load_workbook(sys.argv[1], read_only=True, data_only=True)
ws = wb.worksheets[0]
out = []
for i, row in enumerate(ws.iter_rows(values_only=True)):
    d = {}
    for j, v in enumerate(row):
        if v is None or (isinstance(v, str) and v.strip() == ""):
            continue
        if isinstance(v, float) and v.is_integer():
            v = int(v)
        if j == 0 and i > 0:
            v = str(v)
        d[get_column_letter(j + 1)] = v
    if d:
        out.append(d)
json.dump(out, open(sys.argv[2], "w"))
print(len(out) - 1, "rows; header", out[0])
