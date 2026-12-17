#!/usr/bin/env python3
"""Complete leading-edge RNA–protein integration. Colab or local Python.
Upload: GSEA_LEADING_EDGE_GENES(1).csv + Integrated_Gene_Protein_Table.csv.
NO preselected pathways or hardcoded biological results. The summary figure is selected
by significance and coverage, not by manually chosen biological categories.
"""
from pathlib import Path
import sys, subprocess, re, zipfile, json
for package in ['pandas','numpy','matplotlib','scipy']:
    try: __import__(package)
    except ImportError: subprocess.check_call([sys.executable,'-m','pip','install','-q',package])
import pandas as pd, numpy as np, matplotlib.pyplot as plt
from scipy.stats import fisher_exact

PATHWAY_FDR=0.05
GENE_FDR=0.05
TOP_FIGURE_PATHWAYS=12  # display only, not analytical restriction
MIN_MATCHED_PROTEINS_FOR_FIGURE=5
DPI=600
OUTPUT=Path('/content/HOPE_Leading_Edge_Protein_Integration') if Path('/content').exists() else Path.cwd()/'HOPE_Leading_Edge_Protein_Integration'
OUTPUT.mkdir(parents=True,exist_ok=True)

def locate_files():
    roots=[Path.cwd(),Path('/content'),Path('/mnt/data')]
    def scan():
        ps=[]
        for root in roots:
            if root.exists(): ps.extend(p for p in root.glob('*.csv') if p.is_file())
        lead=next((p for p in ps if 'gsea_leading_edge_genes' in p.name.lower()),None)
        matched=next((p for p in ps if 'integrated_gene_protein_table' in p.name.lower()),None)
        return lead,matched
    lead,matched=scan()
    if lead is None or matched is None:
        try:
            from google.colab import files
            print('Upload BOTH GSEA_LEADING_EDGE_GENES.csv and Integrated_Gene_Protein_Table.csv')
            files.upload()
            lead,matched=scan()
        except ImportError: pass
    if lead is None or matched is None:
        raise FileNotFoundError('Both GSEA_LEADING_EDGE_GENES.csv and Integrated_Gene_Protein_Table.csv are required.')
    return lead,matched

def clean_symbol(s):
    return s.astype('string').str.strip().str.upper()

def qnum(s):
    return pd.to_numeric(s,errors='coerce')

def main():
    lp,mp=locate_files()
    le=pd.read_csv(lp,low_memory=False)
    integ=pd.read_csv(mp,low_memory=False)
    required_le={'Comparison','Library','Pathway','Gene','NES','FDR'}
    required_i={'Gene','RNA_log2FC','RNA_FDR','Protein_log2FC','Protein_FDR'}
    if required_le-set(le):raise ValueError(f'Leading edge missing {required_le-set(le)}')
    if required_i-set(integ):raise ValueError(f'Integrated table missing {required_i-set(integ)}')
    for col in ['NES','FDR']:le[col]=qnum(le[col])
    for col in ['RNA_log2FC','RNA_FDR','Protein_log2FC','Protein_FDR']:integ[col]=qnum(integ[col])
    le['Gene']=clean_symbol(le['Gene']);integ['Gene']=clean_symbol(integ['Gene'])
    le=le[le.Gene.notna() & le.Gene.ne('')].drop_duplicates(['Comparison','Library','Pathway','Gene']).copy()
    sig=le[le.FDR.lt(PATHWAY_FDR)].copy()
    if sig.empty:raise ValueError('No significant pathways at selected pathway FDR.')

    # A symbol may map to multiple Ensembl IDs/protein groups. Never silently
    # pick the most significant row; retain only unambiguous gene-level mappings.
    counts=integ.groupby('Gene',dropna=True).size()
    ambiguous=set(counts[counts>1].index)
    for col in ['Symbol_ambiguous','Accession_like']:
        if col in integ:
            flag=integ[col].astype(str).str.strip().str.lower().isin(['true','1','yes'])
            ambiguous.update(integ.loc[flag,'Gene'].dropna().tolist())
    clean=integ[~integ.Gene.isin(ambiguous)].drop_duplicates('Gene').copy()
    clean['RNA_DEG']=clean.RNA_FDR.lt(GENE_FDR) & clean.RNA_FDR.notna()
    clean['Protein_DEG']=clean.Protein_FDR.lt(GENE_FDR) & clean.Protein_FDR.notna()
    clean['RNA_Tested']=clean.RNA_FDR.notna()
    clean['Protein_Tested']=clean.Protein_FDR.notna()
    clean['Same_Direction']=(np.sign(clean.RNA_log2FC)==np.sign(clean.Protein_log2FC)) & clean.RNA_log2FC.ne(0) & clean.Protein_log2FC.ne(0)

    # Source dataset comparison must be explicitly checked: the integrated
    # table has no comparison column. Default to its intended Clinical contrast.
    # No HOPE20h_vs_HOPE4h DEG claims are generated from the Clinical table.
    target='HOPE20h_vs_Clinical'
    choices=sorted(sig.Comparison.dropna().unique())
    if target not in choices:
        raise ValueError(f'Expected {target} in leading-edge CSV; found {choices}. Set target explicitly after checking contrast.')
    sig=sig[sig.Comparison.eq(target)].copy()
    joined=sig.merge(clean[['Gene','RNA_log2FC','RNA_FDR','Protein_log2FC','Protein_FDR','RNA_DEG','Protein_DEG','RNA_Tested','Protein_Tested','Same_Direction']],on='Gene',how='left',validate='many_to_one',indicator=True)
    joined['Mapping_Status']=np.select([joined.Gene.isin(ambiguous),joined['_merge'].eq('both')],['Ambiguous symbol','Matched'],default='No unambiguous match')
    joined['Both_DEG']=joined.RNA_DEG.eq(True) & joined.Protein_DEG.eq(True)
    joined['Both_DEG_Concordant']=joined.Both_DEG & joined.Same_Direction.eq(True)
    joined['Both_DEG_Discordant']=joined.Both_DEG & joined.Same_Direction.eq(False)
    joined['Protein_DEG_Concordant']=joined.Protein_DEG.eq(True) & joined.Same_Direction.eq(True)
    joined['Protein_DEG_Discordant']=joined.Protein_DEG.eq(True) & joined.Same_Direction.eq(False)
    joined['Protein_Nonsignificant']=joined.Protein_Tested.eq(True) & ~joined.Protein_DEG.eq(True)
    joined['Protein_Unassessed']=~joined.Protein_Tested.eq(True)
    joined['RNA_Leading_Edge_DEG']=joined.RNA_DEG.eq(True)
    joined.drop(columns=['_merge']).to_csv(OUTPUT/'01_All_Significant_RNA_Leading_Edge_Genes_Protein_Annotated.csv',index=False)

    cols=['Comparison','Library','Pathway']
    def summarise(g):
        x=g[g.Mapping_Status.eq('Matched')]
        n=len(g);m=len(x)
        return pd.Series({
            'RNA_NES':g.NES.iloc[0],'RNA_Pathway_FDR':g.FDR.iloc[0],
            'Leading_Edge_Genes':n,'Matched_Proteins':m,
            'Match_Fraction':m/n if n else np.nan,
            'RNA_Leading_Edge_DEGs':int(g.RNA_Leading_Edge_DEG.sum()),
            'Protein_DEGs':int(g.Protein_DEG.eq(True).sum()),
            'Protein_DEGs_Concordant':int(g.Protein_DEG_Concordant.sum()),
            'Protein_DEGs_Discordant':int(g.Protein_DEG_Discordant.sum()),
            'Both_DEGs':int(g.Both_DEG.sum()),
            'Both_DEGs_Concordant':int(g.Both_DEG_Concordant.sum()),
            'Both_DEGs_Discordant':int(g.Both_DEG_Discordant.sum()),
            'Matched_Protein_Nonsignificant':int(g.Protein_Nonsignificant.sum()),
            'Protein_Unassessed':int(g.Protein_Unassessed.sum()),
            'Mean_Protein_log2FC_Matched':x.Protein_log2FC.mean(),
            'Median_Protein_log2FC_Matched':x.Protein_log2FC.median(),
            'Protein_DEG_Genes':'; '.join(sorted(g.loc[g.Protein_DEG.eq(True),'Gene'].unique())),
            'Both_DEG_Genes':'; '.join(sorted(g.loc[g.Both_DEG,'Gene'].unique()))})
    summary=joined.groupby(cols,sort=False,dropna=False).apply(summarise,include_groups=False).reset_index()

    # Fisher's exact test: protein DEG enrichment in pathway leading edge versus
    # all uniquely matched proteins. Exploratory: pathway tests are dependent.
    universe=set(clean.loc[clean.Protein_Tested,'Gene'])
    hits=set(clean.loc[clean.Protein_DEG & clean.Protein_Tested,'Gene'])
    rows=[]
    for _,r in summary.iterrows():
        g=joined[(joined.Comparison==r.Comparison)&(joined.Library==r.Library)&(joined.Pathway==r.Pathway)]
        a=set(g.Gene)&universe
        k=len(a&hits); b=len(a)-k;c=len(hits-a);d=len(universe-a)-c
        odds,p=fisher_exact([[k,b],[c,d]],alternative='greater') if min(k,b,c,d)>=0 and len(a)>0 else (np.nan,np.nan)
        rows.append((odds,p))
    summary['Protein_DEG_Enrichment_OR']=[x[0] for x in rows]
    summary['Protein_DEG_Enrichment_p']=[x[1] for x in rows]
    from statsmodels.stats.multitest import multipletests
    valid=summary.Protein_DEG_Enrichment_p.notna()
    summary['Protein_DEG_Enrichment_BH_FDR']=np.nan
    if valid.any():summary.loc[valid,'Protein_DEG_Enrichment_BH_FDR']=multipletests(summary.loc[valid,'Protein_DEG_Enrichment_p'],method='fdr_bh')[1]
    summary=summary.sort_values(['RNA_Pathway_FDR','Matched_Proteins'],ascending=[True,False])
    summary.to_csv(OUTPUT/'02_All_Pathways_Protein_Support_Summary.csv',index=False)

    # Redundancy-aware descriptive gene recurrence; no hardcoded gene list.
    recur=joined.groupby('Gene').agg(
        Significant_RNA_Pathways=('Pathway','nunique'),
        RNA_Leading_Edge_DEG=('RNA_Leading_Edge_DEG','max'),
        Protein_DEG=('Protein_DEG','max'),
        Protein_DEG_Concordant=('Protein_DEG_Concordant','max'),
        Protein_DEG_Discordant=('Protein_DEG_Discordant','max'),
        RNA_log2FC=('RNA_log2FC','first'),Protein_log2FC=('Protein_log2FC','first'),
        RNA_FDR=('RNA_FDR','first'),Protein_FDR=('Protein_FDR','first'),
        Mapping_Status=('Mapping_Status','first')
    ).reset_index().sort_values(['Significant_RNA_Pathways','Gene'],ascending=[False,True])
    recur.to_csv(OUTPUT/'03_Leading_Edge_Gene_Recurrence_With_Protein_Support.csv',index=False)

    # Publication compact figure: pathway ordering by FDR, with a coverage
    # requirement for display only. All results remain in full CSV.
    display=summary[summary.Matched_Proteins.ge(MIN_MATCHED_PROTEINS_FOR_FIGURE)].head(TOP_FIGURE_PATHWAYS).copy()
    if display.empty:display=summary.head(TOP_FIGURE_PATHWAYS).copy()
    display=display.iloc[::-1]
    labels=[re.sub(r'\s*\((?:GO:|R-HSA-)[^)]*\)','',str(s),flags=re.I) for s in display.Pathway]
    labels=[(s[:51]+'…') if len(s)>52 else s for s in labels]
    y=np.arange(len(display))
    a=display.Protein_DEGs_Concordant.to_numpy(float)
    b=display.Protein_DEGs_Discordant.to_numpy(float)
    c=display.Matched_Protein_Nonsignificant.to_numpy(float)
    fig,ax=plt.subplots(figsize=(11,max(4.5,.47*len(display)+1.4)))
    ax.barh(y,a,color='#477F9D',label='Protein FDR < 0.05, concordant direction')
    ax.barh(y,b,left=a,color='#B96D67',label='Protein FDR < 0.05, discordant direction')
    ax.barh(y,c,left=a+b,color='#CFD4D8',label='Protein FDR ≥ 0.05')
    ax.set_yticks(y,labels);ax.set_xlabel('Number of leading-edge genes with quantified proteins')
    ax.set_title('Protein-level support for significant RNA GSEA leading edges',fontsize=12)
    ax.spines[['top','right']].set_visible(False)
    ax.legend(loc='lower center',bbox_to_anchor=(.5,-.23),ncol=1,frameon=False,fontsize=8)
    fig.tight_layout();fig.subplots_adjust(bottom=.22,left=.42)
    fig.savefig(OUTPUT/'04_Compact_Leading_Edge_Protein_Support.png',dpi=DPI,bbox_inches='tight')
    fig.savefig(OUTPUT/'04_Compact_Leading_Edge_Protein_Support.pdf',bbox_inches='tight')
    plt.close(fig)

    # A second figure ranks pathways by number of both-layer DEGs.
    top=summary.sort_values(['Both_DEGs','RNA_Pathway_FDR'],ascending=[False,True]).head(TOP_FIGURE_PATHWAYS).iloc[::-1]
    labels=[re.sub(r'\s*\((?:GO:|R-HSA-)[^)]*\)','',str(s),flags=re.I) for s in top.Pathway]
    labels=[(s[:51]+'…') if len(s)>52 else s for s in labels]
    fig,ax=plt.subplots(figsize=(11,max(4.5,.47*len(top)+1.4)))
    yy=np.arange(len(top));ca=top.Both_DEGs_Concordant.to_numpy(float);di=top.Both_DEGs_Discordant.to_numpy(float)
    ax.barh(yy,ca,color='#477F9D',label='Both FDR < 0.05, concordant')
    ax.barh(yy,di,left=ca,color='#B96D67',label='Both FDR < 0.05, discordant')
    ax.set_yticks(yy,labels);ax.set_xlabel('Leading-edge genes significant in BOTH RNA and protein')
    ax.set_title('Cross-omics statistically supported leading-edge genes',fontsize=12)
    ax.spines[['top','right']].set_visible(False);ax.legend(loc='lower center',bbox_to_anchor=(.5,-.22),frameon=False)
    fig.tight_layout();fig.subplots_adjust(bottom=.20,left=.42)
    fig.savefig(OUTPUT/'05_Both_Layer_Significant_Leading_Edge.png',dpi=DPI,bbox_inches='tight')
    fig.savefig(OUTPUT/'05_Both_Layer_Significant_Leading_Edge.pdf',bbox_inches='tight')
    plt.close(fig)

    methodology={
      'input_leading_edge':lp.name,'input_integrated':mp.name,'comparison':target,
      'pathway_fdr_threshold':PATHWAY_FDR,'gene_fdr_threshold':GENE_FDR,
      'pathways_analyzed':int(len(summary)),'leading_edge_memberships':int(len(joined)),
      'matched_unique_symbols':int(len(clean)),'ambiguous_symbols_excluded':int(len(ambiguous)),
      'figure_limit_only':TOP_FIGURE_PATHWAYS,
      'notes':['RNA GSEA pathways filtered at FDR<0.05.','No pathways or genes preselected for analysis.',
               'Protein significance uses original protein FDR; RNA significance uses original RNA FDR.',
               'Direction concordance is based on RNA and protein log2FC, not RNA NES.',
               'Unmapped and ambiguous symbols are excluded from inferential matched-protein denominator.',
               'Fisher enrichment is exploratory; gene sets overlap and protein missingness may be nonrandom.',
               'A gene significant in protein only is NOT called significant in both.',
               'RNA GSEA contrast must match the integrated RNA/protein table.']}
    (OUTPUT/'06_Methods_and_Settings.json').write_text(json.dumps(methodology,indent=2))
    archive=OUTPUT.parent/'HOPE_Leading_Edge_Protein_Integration_Results.zip'
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
        for p in OUTPUT.iterdir():z.write(p,arcname=p.name)
    print('Done:',archive,'\n',json.dumps({k:methodology[k] for k in ['pathways_analyzed','leading_edge_memberships','matched_unique_symbols']},indent=2))
    try:
        from google.colab import files
        files.download(str(archive))
    except ImportError: pass

if __name__=='__main__':main()
