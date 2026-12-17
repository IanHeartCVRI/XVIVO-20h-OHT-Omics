#!/usr/bin/env python3
"""RNA GSEA leading-edge / matched-protein directional concordance.
Google Colab or local Python. No preselected gene/pathway results.
Inputs: GSEA_LEADING_EDGE_GENES*.csv and Integrated_Gene_Protein_Table.csv.
Outputs: all-pathway CSV, annotated gene-pathway CSV, gene-level summary, figures, ZIP.
"""
import sys, subprocess, importlib.util
for package in ['numpy','pandas','matplotlib']:
    if importlib.util.find_spec(package) is None:
        subprocess.check_call([sys.executable,'-m','pip','install','-q',package])
import re, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# Analysis choices; not results
COMPARISON = 'HOPE20h_vs_Clinical' # only comparison matched to uploaded RNA/protein table
PATHWAY_FDR = 0.05
RNA_FDR = 0.05
PROTEIN_FDR = 0.05
MIN_MATCHED_FOR_PLOT = 5
TOP_PATHWAYS = 18  # display limit only; all results exported
# Optional thematic figure is LABELLED AS KEYWORD-SELECTED, not unbiased discovery.
THEME_PATTERN = r'oxidative phosphorylation|fatty acid|respirat|mitochondri|tca|citric acid|ribosom|translat|inflamm|complement|coagulat'
OUTPUT = Path('/content/HOPE_Leading_Edge_Concordance') if Path('/content').exists() else Path.cwd()/'HOPE_Leading_Edge_Concordance'
OUTPUT.mkdir(parents=True,exist_ok=True)


def inputs():
    roots=[Path('/content'),Path.cwd(),Path('/mnt/data')]
    def discover():
        candidates=[]
        for root in roots:
            if root.exists(): candidates += list(root.glob('*.csv'))
        leading=next((p for p in candidates if 'gsea_leading_edge_genes' in p.name.lower()),None)
        integrated=next((p for p in candidates if 'integrated_gene_protein_table' in p.name.lower()),None)
        return leading,integrated
    leading,integrated=discover()
    if not (leading and integrated):
        try:
            from google.colab import files
            print('Upload GSEA_LEADING_EDGE_GENES(1).csv and Integrated_Gene_Protein_Table.csv')
            files.upload()
            leading,integrated=discover()
        except ImportError: pass
    if not (leading and integrated):
        raise FileNotFoundError('Both leading-edge and integrated RNA-protein CSVs are required.')
    return leading,integrated


def savefig(fig,stem):
    fig.savefig(OUTPUT/f'{stem}.png',dpi=600,bbox_inches='tight',facecolor='white')
    fig.savefig(OUTPUT/f'{stem}.pdf',bbox_inches='tight',facecolor='white')
    plt.close(fig)


def wilson(k,n,z=1.96):
    if not n: return (np.nan,np.nan)
    p=k/n; denom=1+z*z/n
    mid=(p+z*z/(2*n))/denom
    half=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/denom
    return mid-half,mid+half


def draw(df,stem,title):
    if df.empty: return
    df=df.sort_values(['Pct_Concordant_All_Quantified','N_Matched_Proteins'],ascending=[True,False]).copy()
    fig,ax=plt.subplots(figsize=(10,max(4.8,.43*len(df)+1.4)))
    y=np.arange(len(df))
    conc=df.Pct_Concordant_All_Quantified.to_numpy(float)
    disc=df.Pct_Discordant_All_Quantified.to_numpy(float)
    ax.barh(y,conc,color='#4D829F',label='Concordant direction')
    ax.barh(y,disc,left=conc,color='#BD756E',label='Discordant direction')
    ax.set_yticks(y,labels=[re.sub(r'\s*\((GO:|R-HSA-).*','',x)[:68] for x in df.Pathway])
    ax.set_xlim(0,112);ax.set_xticks([0,25,50,75,100]);ax.set_xticklabels(['0%','25%','50%','75%','100%'])
    for yi,n in zip(y,df.N_Matched_Proteins):ax.text(101,yi,f'n={int(n)}',va='center',fontsize=8)
    ax.set_xlabel('Percentage of quantified leading-edge proteins')
    ax.set_title(title,fontsize=11,pad=14)
    ax.spines[['top','right']].set_visible(False)
    ax.legend(loc='lower center',bbox_to_anchor=(.5,-.25),ncol=2,frameon=False,fontsize=9)
    fig.tight_layout();savefig(fig,stem)


def main():
    lead_path,integrated_path=inputs()
    le=pd.read_csv(lead_path)
    tab=pd.read_csv(integrated_path)
    required_le={'Comparison','Library','Pathway','Gene','NES','FDR'}
    required_tab={'Gene','RNA_log2FC','Protein_log2FC','RNA_FDR','Protein_FDR'}
    assert required_le.issubset(le),f'Leading-edge columns missing: {required_le-set(le)}'
    assert required_tab.issubset(tab),f'Integrated columns missing: {required_tab-set(tab)}'
    le=le.loc[le.Comparison.eq(COMPARISON)].copy()
    if le.empty:raise ValueError(f'No leading-edge records for {COMPARISON}')
    for c in ['NES','FDR']:le[c]=pd.to_numeric(le[c],errors='coerce')
    le=le.loc[le.FDR.lt(PATHWAY_FDR)].copy()
    le.Gene=le.Gene.astype('string').str.strip().str.upper()
    le=le.dropna(subset=['Gene']).drop_duplicates(['Library','Pathway','Gene'])
    tab=tab.copy();tab.Gene=tab.Gene.astype('string').str.strip().str.upper()
    for c in ['RNA_log2FC','Protein_log2FC','RNA_FDR','Protein_FDR']:
        tab[c]=pd.to_numeric(tab[c],errors='coerce')
    # Do not silently multiply-map a gene to multiple proteins.
    if tab.Gene.duplicated().any():
        duplicated=tab.loc[tab.Gene.duplicated(keep=False)].sort_values('Gene')
        duplicated.to_csv(OUTPUT/'Ambiguous_Matched_Genes_Excluded.csv',index=False)
        tab=tab.loc[~tab.Gene.isin(duplicated.Gene)].copy()
    if 'Symbol_ambiguous' in tab:
        tab=tab.loc[~tab.Symbol_ambiguous.fillna(False).astype(bool)]
    if 'Accession_like' in tab:
        tab=tab.loc[~tab.Accession_like.fillna(False).astype(bool)]
    tab=tab.drop_duplicates('Gene')
    # No statistical filtering before direction comparison.
    merged=le.merge(tab,on='Gene',how='left',indicator=True,validate='many_to_one')
    merged['Matched_Protein']=merged['_merge'].eq('both') & merged.Protein_log2FC.notna() & merged.RNA_log2FC.notna()
    merged['RNA_Significant']=merged.RNA_FDR.lt(RNA_FDR)
    merged['Protein_Significant']=merged.Protein_FDR.lt(PROTEIN_FDR)
    # Exclude exactly-zero fold changes from directional denominators (report them separately).
    merged['Direction_Assessable']=merged.Matched_Protein & merged.RNA_log2FC.ne(0) & merged.Protein_log2FC.ne(0)
    merged['Direction_Concordant']=merged.Direction_Assessable & (np.sign(merged.RNA_log2FC)==np.sign(merged.Protein_log2FC))
    merged['Direction_Discordant']=merged.Direction_Assessable & (np.sign(merged.RNA_log2FC)!=np.sign(merged.Protein_log2FC))
    merged['Both_Significant']=merged.RNA_Significant & merged.Protein_Significant & merged.Matched_Protein
    merged['Protein_Sig_Concordant']=merged.Protein_Significant & merged.Direction_Concordant
    merged['Protein_Sig_Discordant']=merged.Protein_Significant & merged.Direction_Discordant
    merged['Both_Sig_Concordant']=merged.Both_Significant & merged.Direction_Concordant
    merged['Both_Sig_Discordant']=merged.Both_Significant & merged.Direction_Discordant
    merged.to_csv(OUTPUT/'All_Leading_Edge_Gene_Protein_Annotations.csv',index=False)

    rows=[]
    for (lib,pathway),g in merged.groupby(['Library','Pathway'],sort=False):
        n=int(g.Matched_Protein.sum()); d=int(g.Direction_Assessable.sum())
        c=int(g.Direction_Concordant.sum()); x=int(g.Direction_Discordant.sum())
        lo,hi=wilson(c,d)
        rows.append(dict(Library=lib,Pathway=pathway,RNA_NES=g.NES.iloc[0],RNA_Pathway_FDR=g.FDR.iloc[0],
                         N_Leading_Edge_Genes=len(g),N_Matched_Proteins=n,N_Direction_Assessable=d,
                         N_Concordant=c,N_Discordant=x,N_Zero_FC=n-d,
                         Pct_Concordant_All_Quantified=100*c/n if n else np.nan,
                         Pct_Discordant_All_Quantified=100*x/n if n else np.nan,
                         Pct_Concordant_Assessable=100*c/d if d else np.nan,
                         Wilson95_Lower_Descriptive=lo,Wilson95_Upper_Descriptive=hi,
                         N_Protein_Significant=int((g.Matched_Protein & g.Protein_Significant).sum()),
                         N_Protein_Sig_Concordant=int(g.Protein_Sig_Concordant.sum()),
                         N_Protein_Sig_Discordant=int(g.Protein_Sig_Discordant.sum()),
                         N_Both_Significant=int(g.Both_Significant.sum()),
                         N_Both_Sig_Concordant=int(g.Both_Sig_Concordant.sum()),
                         N_Both_Sig_Discordant=int(g.Both_Sig_Discordant.sum()),
                         Concordant_Genes=';'.join(g.loc[g.Direction_Concordant,'Gene']),
                         Discordant_Genes=';'.join(g.loc[g.Direction_Discordant,'Gene'])))
    summary=pd.DataFrame(rows).sort_values(['N_Matched_Proteins','Pathway'],ascending=[False,True])
    summary.to_csv(OUTPUT/'ALL_Significant_Pathway_Directional_Concordance.csv',index=False)
    # Per-gene table avoids double counting genes repeated in overlapping pathways.
    unique=merged.loc[merged.Matched_Protein].drop_duplicates('Gene').copy()
    unique['N_Significant_RNA_Pathways']=unique.Gene.map(merged.groupby('Gene')[['Library','Pathway']].size())
    unique.to_csv(OUTPUT/'UNIQUE_Matched_Leading_Edge_Genes.csv',index=False)
    eligible=summary.loc[summary.N_Matched_Proteins.ge(MIN_MATCHED_FOR_PLOT)].copy()
    draw(eligible.nlargest(TOP_PATHWAYS,'N_Matched_Proteins'),'01_Top_Pathways_Directional_Concordance',
         'Leading-edge RNA–protein direction agreement | highest protein coverage')
    thematic=eligible.loc[eligible.Pathway.str.contains(THEME_PATTERN,case=False,regex=True,na=False)]
    draw(thematic.nlargest(TOP_PATHWAYS,'N_Matched_Proteins'),'02_Exploratory_Biological_Themes',
         'Exploratory keyword-selected pathways | directional concordance')
    # Summary of unique genes, not pathway memberships.
    overall={'unique_matched_leading_edge_genes':len(unique),
             'unique_direction_assessable':int(unique.Direction_Assessable.sum()),
             'unique_concordant':int(unique.Direction_Concordant.sum()),
             'unique_discordant':int(unique.Direction_Discordant.sum()),
             'unique_protein_significant':int(unique.Protein_Significant.sum()),
             'unique_both_significant':int(unique.Both_Significant.sum()),
             'significant_rna_pathways':len(summary),
             'leading_edge_gene_pathway_memberships':len(merged)}
    (OUTPUT/'Summary.json').write_text(json.dumps(overall,indent=2))
    (OUTPUT/'Methods_and_Cautions.txt').write_text(
        'Input: significant RNA GSEA leading-edge genes for HOPE20h_vs_Clinical, joined by exact uppercase gene symbol to matched RNA/protein differential-abundance table. '
        'Only RNA pathways with original FDR<0.05 are included. Concordance is sign(RNA log2FC)==sign(protein log2FC), '
        'regardless of individual-gene/protein FDR. The primary bar-chart denominator is all matched proteins with finite log2FC; '
        'exact-zero fold changes are excluded from direction numerators and tracked separately. '
        'Protein FDR<0.05 and dual RNA/protein FDR<0.05 are separate annotations, not requirements for direction agreement. '
        'Every pathway is exported; top-coverage figure displays the largest protein-covered pathways; optional thematic figure uses a declared keyword filter. '
        'The same gene may appear in multiple pathways; gene-level summary is deduplicated. '
        'Wilson intervals are descriptive only: genes are not independent observations, pathways overlap, and these are not biological-replicate confidence intervals. '
        'Neither directional concordance nor nonsignificance proves functional pathway activity or protein equivalence. '
        'This integrated table represents one contrast; HOPE20h_vs_HOPE4h leading edges are intentionally not mixed in. '
        'Verify that RNA and protein contrasts share the same comparator and sample processing before manuscript claims.\n')
    zip_path=OUTPUT.parent/'HOPE_Leading_Edge_Concordance_Results.zip'
    with zipfile.ZipFile(zip_path,'w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(OUTPUT.iterdir()):z.write(p,arcname=p.name)
    print('RESULTS:',json.dumps(overall,indent=2))
    print('Saved:',zip_path)
    try:
        from google.colab import files
        files.download(str(zip_path))
    except ImportError:pass

if __name__=='__main__':main()
