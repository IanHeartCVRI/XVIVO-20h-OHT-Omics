# Google Colab — Annotated paired RNA/protein log2FC heatmap
# Input: Integrated_Gene_Protein_Table.csv (from original integrated analysis),
# OR 04_Paired_RNA_Protein_Heatmap_Genes.csv, OR original output ZIP.
# Recreates original top-50 selection and DejaVu Sans font.
%pip -q install pandas numpy matplotlib seaborn openpyxl reportlab

from pathlib import Path
import zipfile, shutil
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from google.colab import files
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

ROOT=Path('/content/paired_significance_input'); ROOT.mkdir(exist_ok=True)
OUT=Path('/content/HOPE_Paired_Significance'); OUT.mkdir(exist_ok=True)
TOP=50
FDR=0.05
plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'ps.fonttype':42,'figure.dpi':120})

print('Upload Integrated_Gene_Protein_Table.csv, 04_Paired_RNA_Protein_Heatmap_Genes.csv, or your integrated-analysis ZIP.')
uploaded=files.upload()
for name, content in uploaded.items():
    p=ROOT/Path(name).name
    p.write_bytes(content)
    if p.suffix.lower()=='.zip':
        with zipfile.ZipFile(p) as z:
            for info in z.infolist():
                dest=(ROOT/info.filename).resolve()
                if not str(dest).startswith(str(ROOT.resolve())+'/') and dest!=ROOT.resolve():
                    raise ValueError('Unsafe ZIP member path: '+info.filename)
            z.extractall(ROOT)

candidates=list(ROOT.rglob('*.csv'))
priority=['04_Paired_RNA_Protein_Heatmap_Genes.csv','Integrated_Gene_Protein_Table.csv']
chosen=None
for filename in priority:
    matches=[p for p in candidates if p.name.lower()==filename.lower()]
    if matches:
        chosen=matches[0];break
if chosen is None:
    for p in candidates:
        try:
            cols=set(pd.read_csv(p,nrows=0).columns)
            if {'Gene','RNA_log2FC','Protein_log2FC','RNA_FDR','Protein_FDR'}.issubset(cols):
                chosen=p;break
        except Exception: pass
if chosen is None:
    raise FileNotFoundError('No gene-level integrated results with both RNA_FDR and Protein_FDR found. Upload Integrated_Gene_Protein_Table.csv from the original integrated-analysis output. The heatmap image alone does not contain FDR values.')
print('Using:',chosen)
df=pd.read_csv(chosen)
required=['Gene','RNA_log2FC','Protein_log2FC','RNA_FDR','Protein_FDR']
missing=[c for c in required if c not in df.columns]
if missing: raise ValueError(f'Missing columns: {missing}')
for c in required[1:]: df[c]=pd.to_numeric(df[c],errors='coerce')
df['Gene']=df['Gene'].astype(str).str.strip()
df=df[df.Gene.ne('') & df.RNA_log2FC.notna() & df.Protein_log2FC.notna()].copy()
if df.Gene.duplicated().any():
    raise ValueError('Duplicate Gene rows detected. Use the deduplicated Integrated_Gene_Protein_Table.csv.')
# Preserve the original heatmap ordering and top 50, if already provided the heatmap-specific CSV.
is_heatmap_file=chosen.name.lower()=='04_paired_rna_protein_heatmap_genes.csv'
if not is_heatmap_file:
    df=df[df.RNA_FDR.lt(FDR) | df.Protein_FDR.lt(FDR)].copy()
    df['priority']=df[['RNA_FDR','Protein_FDR']].min(axis=1).fillna(1)
    df=df.sort_values(['priority','Gene']).head(TOP).copy()
else:
    df=df.head(TOP).copy()
if df.empty: raise ValueError('No significant genes at FDR < 0.05 in either omics layer.')

def stars(q):
    if pd.isna(q): return 'NA'  # not tested/unknown, not nonsignificant
    if q < .001: return '***'
    if q < .01: return '**'
    if q < .05: return '*'
    return ''

for layer in ['RNA','Protein']:
    df[f'{layer}_stars']=df[f'{layer}_FDR'].map(stars)
    df[f'{layer}_significant']=df[f'{layer}_FDR'].lt(FDR)
df['Significance_Class']=np.select(
    [df.RNA_significant & df.Protein_significant,
     df.RNA_significant & ~df.Protein_significant,
     ~df.RNA_significant & df.Protein_significant],
    ['Both','RNA only','Protein only'],default='Neither')
df.to_csv(OUT/'Paired_RNA_Protein_Significance_Annotated.csv',index=False)

mat=df.set_index('Gene')[['RNA_log2FC','Protein_log2FC']]
annotations=df.set_index('Gene')[['RNA_stars','Protein_stars']].to_numpy(dtype=str)
# The original figure uses the 95th percentile for symmetric color limits.
bound=max(1,float(np.nanquantile(np.abs(mat.to_numpy()),.95)))
fig,ax=plt.subplots(figsize=(6.5,max(5,len(mat)*.27)))
sns.heatmap(mat,cmap='RdBu_r',center=0,vmin=-bound,vmax=bound,
            linewidths=.2,annot=annotations,fmt='',
            annot_kws={'fontsize':9,'fontweight':'normal','fontfamily':'DejaVu Sans'},
            cbar_kws={'label':'log2FC'},ax=ax)
ax.set_title('Paired RNA–protein log2FC | FDR < 0.05 in ≥1 layer',fontweight='normal')
ax.set_ylabel('Gene');ax.set_xlabel('')
ax.set_xticklabels(ax.get_xticklabels(),rotation=0)
ax.set_yticklabels(ax.get_yticklabels(),rotation=0)
fig.text(.12,.005,'* FDR < 0.05     ** FDR < 0.01     *** FDR < 0.001     NA = unavailable',
         ha='left',fontsize=8,fontfamily='DejaVu Sans')
fig.tight_layout(rect=[0,.02,1,1])
for ext in ('pdf','svg','png'):
    fig.savefig(OUT/f'04_Paired_RNA_Protein_Heatmap_SIGNIFICANCE.{ext}',
                dpi=600 if ext=='png' else 300,bbox_inches='tight')
plt.show();plt.close(fig)
# ---------------- NEJM-inspired integrated gene/protein results table ----------------
# Includes exactly the genes in the heatmap, in the same order.
# The numeric FDR and significance symbols are separate columns.
# Missing FDR is shown as N/A rather than as nonsignificant.
NAVY='17324D'; NAVY2='284B63'; LIGHT='F1F5F9'; WHITE='FFFFFF'
RED='A83835'; BLUE='24658A'; BORDER='D9E2EA'; INK='263746'

def significance_label(q):
    if pd.isna(q): return 'N/A'
    if q < 0.001: return '***'
    if q < 0.01: return '**'
    if q < 0.05: return '*'
    return 'NS'

def format_fdr(q):
    if pd.isna(q): return None
    return float(q)

wb=Workbook()
ws=wb.active
ws.title='RNA Protein Comparison'
ws.sheet_view.showGridLines=False
ws.merge_cells('A1:H1')
ws['A1']='INTEGRATED TRANSCRIPTOMIC–PROTEOMIC COMPARISON'
ws['A1'].font=Font(name='Arial',size=15,bold=True,color=WHITE)
ws['A1'].fill=PatternFill('solid',fgColor=NAVY)
ws['A1'].alignment=Alignment(vertical='center')
ws.row_dimensions[1].height=32
ws.merge_cells('A2:H2')
ws['A2']='HOPE20h versus pooled 4h comparator | genes displayed in paired heatmap'
ws['A2'].font=Font(name='Arial',size=10,italic=True,color=NAVY2)
ws.row_dimensions[2].height=23
ws.merge_cells('B4:D4'); ws['B4']='RNA-seq'
ws.merge_cells('E4:G4'); ws['E4']='Proteomics'
for col in ['A4','B4','E4','H4']:
    ws[col].fill=PatternFill('solid',fgColor=NAVY2)
    ws[col].font=Font(name='Arial',bold=True,color=WHITE,size=10)
    ws[col].alignment=Alignment(horizontal='center')
for row in ws['A4:H4']:
    for cell in row:
        cell.fill=PatternFill('solid',fgColor=NAVY2)
headers=['Gene','log2FC','FDR','Significance','log2FC','FDR','Significance','Evidence class']
for j,header in enumerate(headers,1):
    cell=ws.cell(5,j,header)
    cell.fill=PatternFill('solid',fgColor=NAVY)
    cell.font=Font(name='Arial',size=10,bold=True,color=WHITE)
    cell.alignment=Alignment(horizontal='center',vertical='center',wrap_text=True)
ws.row_dimensions[5].height=30
for i,(_,r) in enumerate(df.iterrows(),start=6):
    vals=[r.Gene,float(r.RNA_log2FC),format_fdr(r.RNA_FDR),significance_label(r.RNA_FDR),
          float(r.Protein_log2FC),format_fdr(r.Protein_FDR),significance_label(r.Protein_FDR),r.Significance_Class]
    for j,value in enumerate(vals,1):
        c=ws.cell(i,j,value)
        c.fill=PatternFill('solid',fgColor=WHITE if i%2==0 else LIGHT)
        c.font=Font(name='Arial',size=10,color=INK,bold=(j==1))
        c.alignment=Alignment(horizontal='left' if j in (1,8) else 'center',vertical='center')
        c.border=Border(bottom=Side(style='hair',color=BORDER))
        if j in (2,5):
            c.number_format='+0.00;-0.00;0.00'
            c.font=Font(name='Arial',size=10,bold=True,color=RED if value>0 else BLUE if value<0 else INK)
        elif j in (3,6) and value is not None:
            c.number_format='0.0000E+00' if value<0.0001 else '0.0000'
        elif j in (4,7) and value not in ('NS','N/A'):
            c.font=Font(name='Arial',size=11,bold=True,color=RED)
    ws.row_dimensions[i].height=21
widths={'A':17,'B':13,'C':14,'D':17,'E':13,'F':14,'G':17,'H':19}
for col,width in widths.items(): ws.column_dimensions[col].width=width
ws.freeze_panes='B6'
ws.auto_filter.ref=f'A5:H{5+len(df)}'
notes=wb.create_sheet('Methods & Legend')
notes.sheet_view.showGridLines=False
notes.column_dimensions['A'].width=31
notes.column_dimensions['B'].width=105
note_rows=[
    ('Comparison','HOPE20h versus pooled SCS4h + HOPE4h; positive log2FC indicates higher in HOPE20h, provided the input uses this orientation.'),
    ('Selection','Same genes and ordering as annotated paired heatmap; selected when FDR < 0.05 in at least one layer.'),
    ('Significance','* FDR < 0.05; ** FDR < 0.01; *** FDR < 0.001; NS = tested, FDR >= 0.05; N/A = unavailable.'),
    ('FDR','Adjusted P value supplied by original analysis; no new statistical tests performed.'),
    ('Color','Red log2FC = increased in HOPE20h; blue log2FC = decreased in HOPE20h.'),
    ('Evidence class','Both = significant in both; RNA only / Protein only = significant in one layer.'),
    ('Important','Significance in at least one layer does not establish significance in both layers or direct causal regulation.'),
]
for i,(label,description) in enumerate(note_rows,1):
    notes.cell(i,1,label).font=Font(name='Arial',bold=True,color=NAVY)
    notes.cell(i,2,description).font=Font(name='Arial',color=INK)
    notes.cell(i,2).alignment=Alignment(wrap_text=True,vertical='top')
    notes.row_dimensions[i].height=34
xlsx_path=OUT/'Paired_RNA_Protein_NEJM_Table.xlsx'
wb.save(xlsx_path)
# Flat, reproducible companion table in the same order.
table=df[['Gene','RNA_log2FC','RNA_FDR','RNA_stars','Protein_log2FC','Protein_FDR','Protein_stars','Significance_Class']].copy()
table['RNA_stars']=table['RNA_FDR'].map(significance_label)
table['Protein_stars']=table['Protein_FDR'].map(significance_label)
table.rename(columns={'RNA_stars':'RNA_Significance','Protein_stars':'Protein_Significance'},inplace=True)
table.to_csv(OUT/'Paired_RNA_Protein_NEJM_Table.csv',index=False)
print('Created NEJM-style Excel table:',xlsx_path)


# ---------------- JOURNAL-STYLE PDF TABLE (matches Significant_LR_Pairs_NEJM.pdf) ----------------
# White page, black section rules, gray alternating rows, bold significant
# results, and NO navy title bands. Table is generated from the exact heatmap rows.
from reportlab.platypus import SimpleDocTemplate, Paragraph, Table, TableStyle, Spacer, KeepTogether
from reportlab.lib import colors
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.enums import TA_LEFT, TA_RIGHT
from reportlab.lib.pagesizes import letter
from reportlab.lib.units import inch

PDF_PATH=OUT/'Paired_RNA_Protein_NEJM_Table.pdf'
PDF_PAGE_WIDTH, PDF_PAGE_HEIGHT = letter
pdf=SimpleDocTemplate(str(PDF_PATH),pagesize=letter,
                      leftMargin=39,rightMargin=39,topMargin=35,bottomMargin=38,
                      title='Paired RNA–protein comparison',author='HOPE preservation analysis')
S_TITLE=ParagraphStyle('title',fontName='Helvetica-Bold',fontSize=14.2,leading=17.5,textColor=colors.HexColor('#222222'),spaceAfter=5)
S_SUB=ParagraphStyle('subtitle',fontName='Helvetica',fontSize=9.2,leading=12.5,textColor=colors.HexColor('#303030'),spaceAfter=9)
S_NOTE=ParagraphStyle('note',fontName='Helvetica',fontSize=7.4,leading=10.5,textColor=colors.HexColor('#333333'))
S_SMALL=ParagraphStyle('small',fontName='Helvetica',fontSize=7.8,leading=10)
S_BOLD=ParagraphStyle('smallbold',parent=S_SMALL,fontName='Helvetica-Bold')
# ReportLab Paragraph objects ignore TableStyle ALIGN. Set numeric text
# alignment in the ParagraphStyle itself to match right-aligned headers.
S_NUM=ParagraphStyle('num',parent=S_SMALL,alignment=TA_RIGHT)
S_NUM_BOLD=ParagraphStyle('num_bold',parent=S_BOLD,alignment=TA_RIGHT)

def ptext(value,bold=False,numeric=False):
    style = (S_NUM_BOLD if bold else S_NUM) if numeric else (S_BOLD if bold else S_SMALL)
    return Paragraph(str(value),style)

def fdr_text(value):
    if pd.isna(value): return '—'
    if value == 0: return '&lt;0.001' # finite precision/underflow: never report exact P=0
    if value < 0.001: return '&lt;0.001'
    if value < 0.01: return f'{value:.4f}'
    return f'{value:.3f}'

def fc_text(value):
    return '—' if pd.isna(value) else f'{value:+.2f}'

# Two group headings, one for each omics layer, with FDR directly adjacent.
# All values in a row are aligned across the RNA and protein measurements.
rows=[['Gene','RNA log2FC','RNA FDR','Protein log2FC','Protein FDR']]
for _,r in df.iterrows():
    rs=bool(r.RNA_significant); ps=bool(r.Protein_significant)
    rows.append([ptext(r.Gene,rs or ps),ptext(fc_text(r.RNA_log2FC),rs,numeric=True),
                 ptext(fdr_text(r.RNA_FDR),rs,numeric=True),ptext(fc_text(r.Protein_log2FC),ps,numeric=True),
                 ptext(fdr_text(r.Protein_FDR),ps,numeric=True)])

widths=[116,100,86,120,86]
t=Table(rows,colWidths=widths,repeatRows=1,hAlign='LEFT',rowHeights=[20]+[17.2]*len(df))
styles=[('FONTNAME',(0,0),(-1,0),'Helvetica-Bold'),
        ('FONTSIZE',(0,0),(-1,0),8.6),
        ('TEXTCOLOR',(0,0),(-1,-1),colors.HexColor('#272727')),
        ('ALIGN',(1,0),(-1,-1),'RIGHT'),
        ('VALIGN',(0,0),(-1,-1),'MIDDLE'),
        ('LEFTPADDING',(0,0),(-1,-1),6),
        ('RIGHTPADDING',(0,0),(-1,-1),6),
        ('TOPPADDING',(0,0),(-1,-1),2),
        ('BOTTOMPADDING',(0,0),(-1,-1),2),
        ('LINEABOVE',(0,0),(-1,0),0.8,colors.HexColor('#555555')),
        ('LINEBELOW',(0,0),(-1,0),0.8,colors.HexColor('#555555')),
        ('LINEBELOW',(0,-1),(-1,-1),0.8,colors.HexColor('#777777'))]
for ix in range(1,len(rows)):
    if ix % 2 == 1:
        styles.append(('BACKGROUND',(0,ix),(-1,ix),colors.HexColor('#F0F1F2')))
t.setStyle(TableStyle(styles))
story=[Paragraph('Paired RNA–Protein Expression',S_TITLE),
       Paragraph('HOPE20h vs. pooled 4h preservation (SCS4h + HOPE4h)',S_SUB),
       Paragraph('Genes with FDR &lt; 0.05 in at least one omics layer',S_NOTE),
       Spacer(1,8),t,Spacer(1,10),
       Paragraph('Bold indicates FDR &lt; 0.05 in the corresponding RNA or protein layer; gene names are bold when either layer is significant.',S_NOTE),
       Paragraph('— indicates unavailable FDR. Values &lt;0.001 are shown at the reporting limit. Positive log2FC indicates greater abundance in HOPE20h, assuming the input contrast uses that orientation.',S_NOTE),
       Paragraph('Significance in one layer does not imply significance in the other.',S_NOTE)]
pdf.build(story)
print('Created reference-style journal PDF:',PDF_PATH)

print('Significance categories:',df.Significance_Class.value_counts().to_dict())
zip_path=Path('/content/HOPE_Paired_RNA_Protein_Significance.zip')
with zipfile.ZipFile(zip_path,'w',zipfile.ZIP_DEFLATED) as z:
    for p in OUT.iterdir(): z.write(p,arcname=p.name)
files.download(str(zip_path))
