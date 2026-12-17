#!/usr/bin/env python3
"""Recreate Supplementary Table S1 with consistent, content-aware vertical spacing.
Input: Cardiac_Cell_Type_Marker_Panel_NEJM.xlsx
Outputs: Cardiac_Cell_Type_Marker_Panel_NEJM_Spaced_1200dpi.png/.pdf
Run: pip install matplotlib
"""
from pathlib import Path
import textwrap
import matplotlib.pyplot as plt
import zipfile
import xml.etree.ElementTree as ET

INPUT = Path('Cardiac_Cell_Type_Marker_Panel_NEJM.xlsx')
if not INPUT.exists():
    INPUT = Path('/mnt/data/Cardiac_Cell_Type_Marker_Panel_NEJM.xlsx')
OUT = INPUT.parent
# Read XLSX directly using Python's standard library (no artifact_tool required).
# Supports the inline strings and numeric cells in the supplied workbook.
ns = {'x': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
rows = [[None] * 5 for _ in range(15)]
with zipfile.ZipFile(INPUT) as archive:
    root = ET.fromstring(archive.read('xl/worksheets/sheet1.xml'))
    for cell in root.findall('.//x:sheetData/x:row/x:c', ns):
        ref = cell.attrib['r']
        col = ord(ref[0]) - ord('A')
        row = int(ref[1:]) - 1
        if not (0 <= row < 15 and 0 <= col < 5):
            continue
        if cell.attrib.get('t') == 'inlineStr':
            rows[row][col] = ''.join(t.text or '' for t in cell.findall('.//x:t', ns))
        else:
            v = cell.find('x:v', ns)
            if v is not None and v.text is not None:
                rows[row][col] = float(v.text) if '.' in v.text else int(v.text)
records = rows[3:11]
title = str(rows[0][0])
footnote = str(rows[13][0])

# All spacing is specified in figure-relative coordinates; modify these
# three values to make the table more/less compact without changing its style.
MIN_ROW_HEIGHT = 0.068
EXTRA_LINE_HEIGHT = 0.024
BODY_FONT = 9.0

# Preserve the five-column, black-rule, no-vertical-gridline NEJM design.
fig = plt.figure(figsize=(16.5, 8.2), facecolor='white')
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
left, right = 0.025, 0.975
# Cell population | mapped genes | No. | unmapped genes | No.
x = [0.025, 0.232, 0.710, 0.780, 0.936]

def draw(xp, yp, value, *, size=BODY_FONT, weight='normal', color='#111111', va='center', ha='left'):
    ax.text(xp, yp, str(value), transform=ax.transAxes, ha=ha, va=va,
            fontsize=size, fontfamily='DejaVu Sans', fontweight=weight,
            color=color, linespacing=1.25)

def wrap_markers(value, max_chars):
    value = str(value or '—')
    if value == '—': return ['—']
    genes = [g.strip() for g in value.split(',')]
    lines, current = [], ''
    for gene in genes:
        proposal = gene if not current else current + ', ' + gene
        if current and len(proposal) > max_chars:
            lines.append(current + ',')
            current = gene
        else:
            current = proposal
    if current: lines.append(current)
    return lines

def line(y, width=1.0):
    ax.plot([left,right],[y,y], color='#222222', lw=width, transform=ax.transAxes, clip_on=False)

draw(left, .956, title, size=15.2, weight='bold')
draw(left, .908, 'Exploratory bulk RNA-seq cell-type-associated transcriptional signatures', size=10.5, color='#555555')
line(.868, 1.4)
draw(x[0], .831, 'Cell Population', weight='bold', size=9.6)
draw(x[1], .831, 'Mapped Marker Genes', weight='bold', size=9.6)
draw(x[2], .831, 'No.', weight='bold', size=9.6)
draw(x[3], .831, 'Unmapped Genes', weight='bold', size=9.6)
draw(x[4], .831, 'No.', weight='bold', size=9.6)
line(.797, 0.9)

# Fit all rows into the original table region with consistent padding.
prepared = []
for pop, mapped, nmap, unmapped, nunmap in records:
    a = wrap_markers(mapped, 67)
    b = wrap_markers(unmapped, 21)
    p = textwrap.wrap(str(pop), 23)
    n = max(len(a), len(b), len(p))
    prepared.append((p, a, nmap, b, nunmap, n))

weights = [MIN_ROW_HEIGHT + EXTRA_LINE_HEIGHT*(r[5]-1) for r in prepared]
usable = .797 - .226
scale = usable/sum(weights)
y = .797
for p, a, nmap, b, nunmap, n in prepared:
    h = (MIN_ROW_HEIGHT + EXTRA_LINE_HEIGHT*(n-1))*scale
    center = y-h/2
    for col, lines in [(x[0],p),(x[1],a),(x[3],b)]:
        # Center text block vertically in row; no text can spill into another row.
        line_gap = min(.022, h/(len(lines)+.6))
        first = center + (len(lines)-1)*line_gap/2
        for j, txt in enumerate(lines):
            draw(col, first-j*line_gap, txt)
    draw(x[2], center, nmap)
    draw(x[4], center, nunmap)
    y -= h
line(y, 1.0)
total_y = y-.043
draw(x[0], total_y, 'Total', weight='bold', size=10)
draw(x[2], total_y, rows[11][2], weight='bold', size=10)
draw(x[4], total_y, rows[11][4], weight='bold', size=10)
line(total_y-.036, 1.1)

# Keep original footnote text; wrap at figure width.
foot = textwrap.fill(footnote, width=220)
draw(left, .105, foot, size=8.1, color='#444444', va='top')

stem = OUT/'Cardiac_Cell_Type_Marker_Panel_NEJM_Spaced'
fig.savefig(str(stem)+'_1200dpi.png', dpi=1200, facecolor='white')
fig.savefig(str(stem)+'.pdf', facecolor='white')
plt.close(fig)
print('Saved:', str(stem)+'_1200dpi.png', 'and', str(stem)+'.pdf')
