# Google Colab: Visualize outputs from HOPE_Drug_AutoScreen_Colab.py
# Upload HOPE_Drug_AutoScreen.zip OR its constituent CSVs.
!pip -q install pandas numpy matplotlib seaborn networkx scipy

import io, re, zipfile, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import networkx as nx
from scipy.stats import spearmanr
from google.colab import files
warnings.filterwarnings('ignore', category=FutureWarning)

OUT=Path('/content/HOPE_Drug_Visualizations'); OUT.mkdir(parents=True,exist_ok=True)
BLUE='#477CA8'; RED='#BC5D60'; NAVY='#18334D'; GOLD='#B58C45'; GREY='#9CA8B3'; WHITE='#FFFFFF'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none'})

def save(fig,stem):
    fig.savefig(OUT/f'{stem}.pdf',bbox_inches='tight')
    fig.savefig(OUT/f'{stem}.svg',bbox_inches='tight')
    fig.savefig(OUT/f'{stem}.png',dpi=600,bbox_inches='tight')
    plt.close(fig)

def load_csv(folder,name):
    p=folder/name
    if not p.exists(): return pd.DataFrame()
    try: return pd.read_csv(p,low_memory=False)
    except pd.errors.EmptyDataError: return pd.DataFrame()

def present(df,cols): return not df.empty and set(cols).issubset(df.columns)

def placeholder(ax,title,reason):
    ax.set_title(title,loc='left',fontweight='bold',color=NAVY)
    ax.text(.5,.5,reason,transform=ax.transAxes,ha='center',va='center',color='#66788A',fontsize=10,wrap=True)
    ax.set_xticks([]); ax.set_yticks([])
    for spine in ax.spines.values(): spine.set_visible(False)

print('Upload HOPE_Drug_AutoScreen.zip OR individual CSV files from the previous pipeline.')
uploaded=files.upload()
INPUT=Path('/content/HOPE_Drug_Viz_Input'); INPUT.mkdir(parents=True,exist_ok=True)
for filename,data in uploaded.items():
    if filename.lower().endswith('.zip'):
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            for item in z.infolist():
                if item.is_dir() or not item.filename.lower().endswith('.csv'): continue
                # Discard directories, avoiding unsafe extraction paths.
                (INPUT/Path(item.filename).name).write_bytes(z.read(item))
    elif filename.lower().endswith('.csv'):
        (INPUT/Path(filename).name).write_bytes(data)

match=load_csv(INPUT,'Directional_Matching_Results.csv')
genes=load_csv(INPUT,'Directional_Matching_Genes.csv')
tri=load_csv(INPUT,'Drug_Gene_Triangulation.csv')
dgi=load_csv(INPUT,'DGIdb_Interactions.csv')
chem=load_csv(INPUT,'ChEMBL_Mechanisms.csv')
meta=load_csv(INPUT,'LINCS_Signature_Metadata.csv')
assoc=load_csv(INPUT,'Drug_Gene_Associations.csv')
log=load_csv(INPUT,'Retrieval_Log.csv')
# Optional biological pathway results from a separate enrichment pipeline.
pathways=load_csv(INPUT,'Drug_Pathway_Enrichment.csv')
print('Loaded:',{name:len(df) for name,df in [('Directional results',match),('Directional genes',genes),('Triangulation',tri),('DGIdb',dgi),('ChEMBL',chem),('LINCS metadata',meta),('Associations',assoc),('Pathways',pathways)]})

# A. Directional signature plot. No invented confidence intervals.
fig,ax=plt.subplots(figsize=(10,max(4,min(15,2.5+0.35*len(match)))))
if present(match,['Drug','Signature_ID','Spearman_Rho']):
    d=match.copy(); d['Spearman_Rho']=pd.to_numeric(d.Spearman_Rho,errors='coerce'); d=d.dropna(subset=['Spearman_Rho']).sort_values('Spearman_Rho')
    if len(d):
        d['Label']=d.apply(lambda r:f"{str(r.Drug).title()} | {str(r.get('Cell_Line','?'))[:12]} | {str(r.Signature_ID)[:10]}",axis=1)
        y=np.arange(len(d)); ax.barh(y,d.Spearman_Rho,color=[RED if v>=0 else BLUE for v in d.Spearman_Rho],height=.7)
        ax.set_yticks(y,d.Label); ax.axvline(0,color=NAVY,lw=.9); ax.set_xlim(-1,1)
        ax.set_xlabel('Spearman ρ: HOPE20h Wald statistic vs signed drug score')
        ax.set_title('A  Drug-signature directional matching',loc='left',fontweight='bold',color=NAVY)
        ax.text(.01,-.14,'Negative: reversal    |    Positive: mimicry. Correlations are exploratory; no CI inferred.',transform=ax.transAxes,color='#5B6B79',fontsize=8)
    else: placeholder(ax,'A  Drug-signature directional matching','No valid signature correlations')
else: placeholder(ax,'A  Drug-signature directional matching','No usable LINCS signatures were retrieved')
save(fig,'A_Directional_Matching')

# B. Evidence heatmap. Missing source coverage is NA, not false.
fig,ax=plt.subplots(figsize=(11,8))
if present(tri,['Drug','Gene','DSigDB_Association','DGIdb_Interaction','LINCS_Measured']):
    t=tri.copy(); t['RNA_FDR']=pd.to_numeric(t.get('RNA_FDR',np.nan),errors='coerce')
    t['Evidence_Layers']=pd.to_numeric(t.get('Evidence_Layers',0),errors='coerce').fillna(0)
    t=t.sort_values(['Evidence_Layers','RNA_FDR'],ascending=[False,True]).drop_duplicates(['Drug','Gene']).head(35)
    labels=t['Drug'].astype(str).str.title()+'  |  '+t['Gene'].astype(str)
    evidence=t[['DSigDB_Association','DGIdb_Interaction','LINCS_Measured']].copy()
    for c in evidence: evidence[c]=evidence[c].astype(str).str.lower().map({'true':1,'false':0,'1':1,'0':0})
    evidence.index=labels
    if len(evidence):
        sns.heatmap(evidence.astype(float),ax=ax,cmap=sns.color_palette([WHITE,NAVY],as_cmap=True),vmin=0,vmax=1,cbar=False,linewidths=.5,linecolor='#DCE4EA')
        ax.set_xticklabels(['DSigDB association','DGIdb interaction','LINCS measured'],rotation=25,ha='right')
        ax.set_ylabel(''); ax.set_xlabel('')
        ax.set_title('B  Gene-level evidence coverage (top 35)',loc='left',fontweight='bold',color=NAVY)
        ax.text(0,-.18,'DGIdb interaction ≠ verified direct target. Absence of a database hit is not biological absence.',transform=ax.transAxes,fontsize=8,color='#5B6B79')
    else: placeholder(ax,'B  Evidence coverage','No gene-level evidence rows')
else: placeholder(ax,'B  Evidence coverage','Triangulation file absent or missing expected columns')
save(fig,'B_Evidence_Heatmap')

# C. Drug–gene evidence network. This is NOT a pathway network unless true pathway annotations are supplied.
fig,ax=plt.subplots(figsize=(12,9))
if present(tri,['Drug','Gene','DSigDB_Association','DGIdb_Interaction','LINCS_Measured']):
    t=tri.copy(); t['Evidence_Layers']=pd.to_numeric(t.get('Evidence_Layers',0),errors='coerce').fillna(0)
    t['RNA_FDR']=pd.to_numeric(t.get('RNA_FDR',np.nan),errors='coerce')
    t=t.sort_values(['Evidence_Layers','RNA_FDR'],ascending=[False,True]).drop_duplicates(['Drug','Gene'])
    t=t.groupby('Drug',group_keys=False).head(20)
    G=nx.Graph()
    for drug in sorted(t.Drug.dropna().unique()): G.add_node('drug:'+str(drug),kind='drug',label=str(drug).title())
    for _,r in t.iterrows():
        dn='drug:'+str(r.Drug); gn='gene:'+str(r.Gene)
        G.add_node(gn,kind='gene',label=str(r.Gene)); G.add_edge(dn,gn)
    if G.number_of_edges():
        pos=nx.spring_layout(G,seed=17,k=1.0/max(1,np.sqrt(G.number_of_nodes())))
        colors=[RED if G.nodes[n]['kind']=='drug' else BLUE for n in G.nodes]
        sizes=[1900 if G.nodes[n]['kind']=='drug' else 240 for n in G.nodes]
        nx.draw_networkx_edges(G,pos,ax=ax,alpha=.25,width=1)
        nx.draw_networkx_nodes(G,pos,ax=ax,node_color=colors,node_size=sizes,edgecolors=WHITE,linewidths=.8)
        nx.draw_networkx_labels(G,pos,ax=ax,labels={n:G.nodes[n]['label'] for n in G.nodes},font_size=7,font_color=NAVY)
        ax.set_axis_off(); ax.set_title('C  Drug–gene evidence network',loc='left',fontweight='bold',color=NAVY)
        ax.text(.02,.01,'Edges: reported gene association/interaction/measurement; not necessarily direct binding.',transform=ax.transAxes,fontsize=8,color='#5B6B79')
    else: placeholder(ax,'C  Drug–gene network','No available gene-level associations')
else: placeholder(ax,'C  Drug–gene network','Triangulation data unavailable')
save(fig,'C_Drug_Gene_Network')

# D. RNA versus drug signature scatterplots; one panel per top matched signature.
fig,axes=plt.subplots(1,2,figsize=(12,5)); axes=np.atleast_1d(axes)
if present(genes,['Drug','Signature_ID','RNA_Wald','Drug_Score']):
    g=genes.copy(); g['RNA_Wald']=pd.to_numeric(g.RNA_Wald,errors='coerce'); g['Drug_Score']=pd.to_numeric(g.Drug_Score,errors='coerce')
    for ax,drug in zip(axes,['iloprost','pantothenic acid']):
        sub=g[g.Drug.astype(str).str.lower()==drug].copy()
        if not sub.empty:
            preferred=None
            if present(match,['Drug','Signature_ID','Matched_Genes']):
                mm=match[match.Drug.astype(str).str.lower()==drug].copy()
                if len(mm):
                    mm['Matched_Genes']=pd.to_numeric(mm.Matched_Genes,errors='coerce')
                    preferred=str(mm.sort_values('Matched_Genes',ascending=False).iloc[0].Signature_ID)
            sid=preferred if preferred is not None else str(sub.Signature_ID.iloc[0])
            sub=sub[sub.Signature_ID.astype(str)==sid].dropna(subset=['RNA_Wald','Drug_Score'])
            if len(sub)>2:
                rho=spearmanr(sub.RNA_Wald,sub.Drug_Score).statistic
                ax.scatter(sub.RNA_Wald,sub.Drug_Score,s=13,alpha=.55,color=RED if rho>=0 else BLUE)
                ax.axhline(0,color=GREY,lw=.7); ax.axvline(0,color=GREY,lw=.7)
                ax.set_title(f'{drug.title()} | ρ={rho:.2f} | n={len(sub)}',color=NAVY)
                ax.set_xlabel('HOPE20h RNA Wald statistic'); ax.set_ylabel('LINCS signed drug score')
                continue
        placeholder(ax,drug.title(),'No usable paired gene-level signature')
else:
    for ax,drug in zip(axes,['Iloprost','Pantothenic acid']): placeholder(ax,drug,'No usable LINCS gene-level signatures')
fig.suptitle('D  RNA versus drug-perturbation scores',fontweight='bold',color=NAVY,y=1.03)
save(fig,'D_RNA_Drug_Scatter')

# E. True biological pathway enrichment only if a pathway table is supplied.
fig,axes=plt.subplots(1,2,figsize=(13,6)); axes=np.atleast_1d(axes)
if present(pathways,['Drug','Pathway','FDR']):
    p=pathways.copy(); p['FDR']=pd.to_numeric(p.FDR,errors='coerce')
    for ax,drug in zip(axes,['Iloprost','Pantothenic acid']):
        sub=p[p.Drug.astype(str).str.lower()==drug.lower()].dropna(subset=['FDR']).sort_values('FDR').head(10)
        if len(sub):
            sub=sub.iloc[::-1].copy(); labels=sub.Pathway.astype(str).str.split('::').str[-1].str.slice(0,55)
            scores=-np.log10(sub.FDR.clip(lower=1e-300)); ax.scatter(scores,np.arange(len(sub)),s=55,color=BLUE if drug=='Iloprost' else RED)
            ax.set_yticks(np.arange(len(sub)),labels); ax.set_xlabel('-log10(pathway FDR)'); ax.axvline(-np.log10(.05),color=GREY,ls='--',lw=.8)
            ax.set_title(drug,color=NAVY)
        else: placeholder(ax,drug,'No pathway enrichment records')
else:
    for ax,drug in zip(axes,['Iloprost','Pantothenic acid']):
        placeholder(ax,drug,'No biological pathway table in original pipeline.\nDSigDB chemical terms are not pathway annotations.')
fig.suptitle('E  Biological pathway enrichment (optional)',fontweight='bold',color=NAVY,y=1.03)
save(fig,'E_Pathway_Enrichment')

# F. Compact composite overview, generated directly from data (not from saved raster images).
fig,axes=plt.subplots(2,2,figsize=(15,11))
# F1 signature summary
ax=axes[0,0]
if present(match,['Drug','Spearman_Rho']):
    m=match.copy(); m['Spearman_Rho']=pd.to_numeric(m.Spearman_Rho,errors='coerce'); m=m.dropna(subset=['Spearman_Rho'])
    if len(m):
        for i,drug in enumerate(['iloprost','pantothenic acid']):
            vals=m[m.Drug.astype(str).str.lower()==drug].Spearman_Rho
            if len(vals): ax.scatter(np.full(len(vals),i)+np.random.default_rng(i).uniform(-.1,.1,len(vals)),vals,s=36,color=[BLUE,RED][i],alpha=.8)
        ax.set_xticks([0,1],['Iloprost','Pantothenic acid']); ax.axhline(0,color=GREY,lw=.8); ax.set_ylabel('Spearman ρ'); ax.set_ylim(-1,1)
        ax.set_title('A  Directional matching',loc='left',fontweight='bold',color=NAVY)
    else: placeholder(ax,'A  Directional matching','No valid signatures')
else: placeholder(ax,'A  Directional matching','No usable LINCS signatures')
# F2 evidence coverage counts
ax=axes[0,1]
if present(tri,['Drug','DSigDB_Association','DGIdb_Interaction','LINCS_Measured']):
    categories=['DSigDB_Association','DGIdb_Interaction','LINCS_Measured']; drugs=['iloprost','pantothenic acid']
    x=np.arange(2); w=.23
    for k,col in enumerate(categories):
        counts=[]
        for drug in drugs:
            vals=tri.loc[tri.Drug.astype(str).str.lower()==drug,col].astype(str).str.lower().isin(['true','1'])
            counts.append(int(vals.sum()))
        ax.bar(x+(k-1)*w,counts,w,label=col.replace('_',' '),color=[BLUE,GOLD,RED][k])
    ax.set_xticks(x,['Iloprost','Pantothenic acid']); ax.set_ylabel('Gene records'); ax.legend(fontsize=7,frameon=False)
    ax.set_title('B  Evidence coverage',loc='left',fontweight='bold',color=NAVY)
else: placeholder(ax,'B  Evidence coverage','No triangulation records')
# F3 RNA direction distribution for associated genes
ax=axes[1,0]
if present(tri,['Drug','DSigDB_Association','RNA_log2FC']):
    t=tri.copy(); t['RNA_log2FC']=pd.to_numeric(t.RNA_log2FC,errors='coerce')
    for i,drug in enumerate(['iloprost','pantothenic acid']):
        sub=t[(t.Drug.astype(str).str.lower()==drug)&t.DSigDB_Association.astype(str).str.lower().isin(['true','1'])].dropna(subset=['RNA_log2FC'])
        if len(sub):
            ax.scatter(np.full(len(sub),i)+np.random.default_rng(i+4).uniform(-.16,.16,len(sub)),sub.RNA_log2FC,s=13,alpha=.55,color=[BLUE,RED][i])
    ax.set_xticks([0,1],['Iloprost','Pantothenic acid']); ax.axhline(0,color=GREY,lw=.8); ax.set_ylabel('HOPE20h RNA log2FC')
    ax.set_title('C  Associated RNA gene changes',loc='left',fontweight='bold',color=NAVY)
else: placeholder(ax,'C  Associated RNA gene changes','No mapped RNA associations')
# F4 database retrieval coverage
ax=axes[1,1]
counts=[len(dgi),len(chem),len(meta),len(match)]
ax.barh(['DGIdb interactions','ChEMBL mechanisms','LINCS metadata','Usable LINCS matches'],counts,color=[BLUE,GOLD,GREY,RED])
ax.invert_yaxis(); ax.set_xlabel('Retrieved records'); ax.set_title('D  Database retrieval coverage',loc='left',fontweight='bold',color=NAVY)
fig.suptitle('HOPE20h drug discovery | Iloprost and pantothenic acid',fontsize=16,fontweight='bold',color=NAVY,y=.995)
fig.text(.5,.005,'Exploratory analysis; database association ≠ direct binding; mimicry ≠ benefit.',ha='center',fontsize=9,color='#66788A')
fig.tight_layout(rect=[0,.025,1,.96])
save(fig,'F_Composite_Drug_Discovery')

# Save inventory for reproducibility.
inventory=pd.DataFrame([{'File':name,'Rows':len(df),'Columns':'; '.join(df.columns.astype(str))} for name,df in [('Directional_Matching_Results.csv',match),('Directional_Matching_Genes.csv',genes),('Drug_Gene_Triangulation.csv',tri),('DGIdb_Interactions.csv',dgi),('ChEMBL_Mechanisms.csv',chem),('LINCS_Signature_Metadata.csv',meta),('Drug_Gene_Associations.csv',assoc),('Drug_Pathway_Enrichment.csv',pathways)]])
inventory.to_csv(OUT/'Input_Data_Inventory.csv',index=False)
if not log.empty: log.to_csv(OUT/'Retrieval_Log_Copy.csv',index=False)
zip_path=Path('/content/HOPE_Drug_Visualizations.zip')
with zipfile.ZipFile(zip_path,'w',zipfile.ZIP_DEFLATED) as z:
    for f in sorted(OUT.iterdir()):
        if f.is_file(): z.write(f,f.name)
print('\nFigures generated in',OUT)
print('Archive:',zip_path)
files.download(str(zip_path))
