#!/usr/bin/env python3
"""
Cross-tissue public-data analysis for CCM manuscript.
All statistics are exploratory and use donor/biological-replicate-level Welch tests
for the downloaded matrices. Candidate evidence is kept separate from mechanistic proof.
"""
from pathlib import Path
import re, json, math, warnings
import numpy as np
import pandas as pd
from scipy.stats import ttest_ind, spearmanr

warnings.filterwarnings('ignore')
BASE = Path(__file__).resolve().parents[1]
DATA = BASE / 'data'
OUT = BASE / 'results'
OUT.mkdir(exist_ok=True)

CANDIDATES = [
    'SPP1','TREM2','LGALS3','VCAM1','ICAM1','CCL2','CCR2','TNFSF12','TNFRSF12A',
    'TGFB1','TGFB2','TGFBR1','TGFBR2','PDGFB','PDGFRB','POSTN','COL1A1','COL1A2',
    'COL3A1','COL5A1','FN1','ACTA2','VIM','MMP2','MMP9','TIMP1','CTGF','SERPINE1',
    'MRC1','CD68','ADGRE1','C1QA','C1QB','C1QC','LYZ2','ITGAX','FCGR3A','MMP14',
    'COL6A1','COL6A2','COL6A3','THBS1','THBS2','F3','PDGFRB','RGS5'
]
MODULES = {
    'fibrotic_ECM': ['COL1A1','COL1A2','COL3A1','COL5A1','COL6A1','COL6A2','COL6A3','FN1','POSTN','CTGF','SERPINE1'],
    'TGF_beta': ['TGFB1','TGFB2','TGFBR1','TGFBR2','SMAD2','SMAD3','SMAD4','SERPINE1','CTGF'],
    'SPP1_macrophage': ['SPP1','TREM2','LGALS3','C1QA','C1QB','C1QC','CD68','ADGRE1','ITGAX','CCL2'],
    'endothelial_adhesion': ['VCAM1','ICAM1','SELE','SELP','VWF','KDR','EMCN','PECAM1','ENG'],
    'perivascular_stromal': ['PDGFB','PDGFRB','RGS5','ACTA2','COL4A1','COL4A2','MCAM','CSPG4'],
    'TNFSF12_axis': ['TNFSF12','TNFRSF12A','NFKB1','RELA','IL6','CCL2'],
}


def bh(pvals):
    p = np.asarray(pvals, dtype=float)
    q = np.full(len(p), np.nan)
    ok = np.isfinite(p)
    if ok.sum() == 0:
        return q
    po = p[ok]
    order = np.argsort(po)
    ranked = po[order]
    vals = ranked * len(ranked) / np.arange(1, len(ranked)+1)
    vals = np.minimum.accumulate(vals[::-1])[::-1]
    vals = np.clip(vals, 0, 1)
    out = np.empty_like(vals)
    out[order] = vals
    q[ok] = out
    return q


def welch_table(expr, groups, contrast_name, gene_col='gene'):
    # expr rows genes, columns samples, groups dict sample -> label. Positive logFC = second group - first group.
    labels = list(groups.values())
    uniq = list(dict.fromkeys(labels))
    if len(uniq) != 2:
        raise ValueError(f'Expected two groups, got {uniq}')
    g0, g1 = uniq
    s0 = [s for s,l in groups.items() if l == g0]
    s1 = [s for s,l in groups.items() if l == g1]
    rows=[]
    for gene,row in expr.iterrows():
        a = pd.to_numeric(row[s0], errors='coerce').dropna().to_numpy(float)
        b = pd.to_numeric(row[s1], errors='coerce').dropna().to_numpy(float)
        if len(a)<2 or len(b)<2:
            p=np.nan; t=np.nan
        else:
            t,p = ttest_ind(b,a,equal_var=False,nan_policy='omit')
        rows.append((gene, a.mean() if len(a) else np.nan, b.mean() if len(b) else np.nan,
                     b.mean()-a.mean() if len(a) and len(b) else np.nan,
                     t,p,len(a),len(b)))
    out=pd.DataFrame(rows,columns=[gene_col,'mean_'+g0,'mean_'+g1,'logFC_or_delta','t','PValue','n_'+g0,'n_'+g1])
    out['FDR']=bh(out['PValue'].values)
    out['contrast']=contrast_name
    return out.sort_values(['FDR','PValue'],na_position='last')


def extract_mouse_gene(feature):
    s=str(feature)
    parts=s.split('|')
    return parts[1] if len(parts)>=2 else s


def read_gse277073():
    f=DATA/'GSE277073_All_samples_fpkm.csv.gz'
    df=pd.read_csv(f)
    # Mouse symbols are mixed case across GEO series.  Use a case-insensitive
    # canonical symbol for cross-series candidate matching.
    df['gene']=df['gene_name'].astype(str).str.strip().str.upper()
    # aggregate duplicate symbols by mean
    mat=df.groupby('gene')[[c for c in df.columns if c.startswith('CFs_')]].mean()
    mat=np.log2(mat+0.1)
    groups={c:('Control' if 'Control' in c else 'CCL4') for c in mat.columns}
    de=welch_table(mat,groups,'CCL4_vs_Control')
    de.to_csv(OUT/'GSE277073_CCL4_cardiac_fibroblast_DE.csv',index=False)
    cand=de[de.gene.isin(CANDIDATES)].copy().sort_values('PValue')
    cand.to_csv(OUT/'GSE277073_candidate_genes.csv',index=False)
    mod=[]
    for name,genes in MODULES.items():
        present=[g for g in genes if g in mat.index]
        if not present: continue
        score=mat.loc[present].mean(axis=0)
        sm=pd.DataFrame({'sample':score.index,'score':score.values,'group':[groups[x] for x in score.index]})
        a=sm.loc[sm.group=='Control','score']; b=sm.loc[sm.group=='CCL4','score']
        t,p=ttest_ind(b,a,equal_var=False)
        mod.append((name,len(present),a.mean(),b.mean(),b.mean()-a.mean(),t,p))
    md=pd.DataFrame(mod,columns=['module','n_genes','mean_Control','mean_CCL4','delta','t','PValue'])
    md['FDR']=bh(md.PValue.values); md.to_csv(OUT/'GSE277073_module_scores.csv',index=False)
    return de,mat,md


def read_gse304630():
    f=DATA/'GSE304630_All_HTSeq_Counts.txt.gz'
    raw=pd.read_csv(f,sep='\t')
    raw['gene']=raw['Feature_name'].map(extract_mouse_gene).astype(str).str.strip().str.upper()
    sample_cols=[c for c in raw.columns if c!='Feature_name' and c!='gene']
    counts=raw.groupby('gene')[sample_cols].sum()
    lib=counts.sum(axis=0)
    cpm=counts.div(lib,axis=1)*1e6
    expr=np.log2(cpm+0.5)
    sample_group={
        'FW24w_8218_231010':'Foz_WD24w','FW24w_8237_231010':'Foz_WD24w','FW24w_8217_231010':'Foz_WD24w',
        'WWD24w_8191_231010':'WT_WD24w','WWD24w_8151_231010':'WT_WD24w','WWD24w_8152_231010':'WT_WD24w',
        'R8w_8275_231010':'Foz_Regression','R8w_8268_231010':'Foz_Regression','R8w_8403_231010':'Foz_Regression',
        'FC24w_8149_231010':'Foz_Chow24w','FC24w_8194_231010':'Foz_Chow24w','FC24w_8143_231010':'Foz_Chow24w',
        'WTChow24w_1_231010':'WT_Chow24w','WTChow24w_2_231010':'WT_Chow24w','WTChow24w_4_231010':'WT_Chow24w',
        'FW12w_7151_231010':'Foz_WD12w','FW12w_7117_231010':'Foz_WD12w','FW12w_7114_231010':'Foz_WD12w',
    }
    expr=expr[[c for c in sample_cols if c in sample_group]]
    comparisons=[
        ('Foz_WD24w_vs_WT_Chow24w',['WT_Chow24w','Foz_WD24w']),
        ('Foz_Regression_vs_Foz_WD24w',['Foz_WD24w','Foz_Regression']),
        ('Foz_WD24w_vs_WT_WD24w',['WT_WD24w','Foz_WD24w']),
        ('Foz_WD12w_vs_WT_Chow24w',['WT_Chow24w','Foz_WD12w']),
    ]
    all_cand=[]; all_mod=[]
    for cname,(g0,g1) in comparisons:
        # Preserve the requested contrast order.  This makes logFC_or_delta
        # consistently equal to group1 minus group0.
        ordered_cols=[c for g in [g0,g1] for c in expr.columns if sample_group[c]==g]
        groups={c:sample_group[c] for c in ordered_cols}
        de=welch_table(expr.loc[expr.mean(axis=1)>0.5],groups,cname)
        de.to_csv(OUT/f'GSE304630_{cname}_DE.csv',index=False)
        cand=de[de.gene.isin(CANDIDATES)].copy()
        cand.insert(0,'comparison',cname); all_cand.append(cand)
        for modname,genes in MODULES.items():
            present=[g for g in genes if g in expr.index]
            if not present: continue
            score=expr.loc[present].mean(axis=0)
            a=score[[c for c in score.index if sample_group[c]==g0]]
            b=score[[c for c in score.index if sample_group[c]==g1]]
            t,p=ttest_ind(b,a,equal_var=False)
            all_mod.append((cname,modname,len(present),a.mean(),b.mean(),b.mean()-a.mean(),t,p))
    pd.concat(all_cand,ignore_index=True).to_csv(OUT/'GSE304630_candidate_genes_all_comparisons.csv',index=False)
    md=pd.DataFrame(all_mod,columns=['comparison','module','n_genes','mean_group0','mean_group1','delta','t','PValue'])
    md['FDR_within_comparison']=md.groupby('comparison')['PValue'].transform(lambda x: bh(x.values))
    md.to_csv(OUT/'GSE304630_module_scores_all_comparisons.csv',index=False)
    # write sample metadata and candidate expression for reproducibility
    pd.DataFrame({'sample':list(sample_group),'group':list(sample_group.values())}).to_csv(OUT/'GSE304630_sample_metadata.csv',index=False)
    expr.loc[[g for g in CANDIDATES if g in expr.index]].to_csv(OUT/'GSE304630_candidate_logCPM.csv')
    return expr, all_cand, md


def speciesless(s):
    s=str(s).strip()
    s=re.sub(r'^[a-z]{3}-','',s.lower())
    # remove common isoform aliases only at end
    return s


def read_ev_mirna():
    x=pd.read_excel(DATA/'GSE296110_Count_matrix.xlsx',sheet_name='1.RawCounts')
    x=x.rename(columns={x.columns[0]:'miRNA'}).set_index('miRNA')
    samples=list(x.columns)
    # paired source and oxygen design, EV and parental MSC
    ev_cols=['CA1','CA2','CB1','CB2','CC1','CC2','CD1','CD2']
    msc_cols=['EA1','EA2','EB1','EB2','EC1','EC2','ED1','ED2']
    cpm=x.div(x.sum(axis=0),axis=1)*1e6
    # matching by source/oxygen: EV and MSC pairings
    pair_map={'CA':'EA','CB':'EB','CC':'EC','CD':'ED'}
    rows=[]
    for mir,row in cpm.iterrows():
        ev=row[ev_cols].astype(float); ms=row[msc_cols].astype(float)
        # matched log2 enrichment across four design cells, each with 2 replicates
        pair_deltas=[]
        for ep,mp in pair_map.items():
            e=[c for c in ev_cols if c.startswith(ep)]
            m=[c for c in msc_cols if c.startswith(mp)]
            pair_deltas.extend(np.log2((row[e].values+1)/(row[m].values+1)).tolist())
        ev_mean=ev.mean(); m_mean=ms.mean()
        rows.append({
            'miRNA':mir,'speciesless':speciesless(mir),'EV_mean_CPM':ev_mean,'MSC_mean_CPM':m_mean,
            'log2_EV_vs_MSC_mean':np.log2((ev_mean+1)/(m_mean+1)),
            'EV_detected_n':int((ev>0).sum()),'EV_detected_ge1_n':int((ev>=1).sum()),
            'MSC_detected_n':int((ms>0).sum()),'matched_log2_enrichment_mean':float(np.mean(pair_deltas)),
            'matched_log2_enrichment_median':float(np.median(pair_deltas)),
        })
    ev=pd.DataFrame(rows)
    # Independent rat EV dataset
    rat=pd.read_csv(DATA/'GSE229889_differential_expression.txt.gz',sep='\t')
    rat['speciesless']=rat['miRNA'].map(speciesless)
    rat2=rat[['speciesless','miRNA','M1-1','M1-2','M1-3','N1-1','N1-2','N1-3','log2(Fold_change)','p-value']].copy()
    rat2['rat_EV_mean_M']=rat2[['M1-1','M1-2','M1-3']].mean(axis=1)
    rat2['rat_EV_mean_N']=rat2[['N1-1','N1-2','N1-3']].mean(axis=1)
    rat2['rat_detected']=((rat2[['M1-1','M1-2','M1-3','N1-1','N1-2','N1-3']].sum(axis=1))>0)
    # Human placenta MSC-EV single sample detection dataset
    h=pd.read_csv(DATA/'GSM9168570_featureCounts.txt.gz',sep='\t',header=None,skiprows=1)
    # Robustly identify Geneid and count columns after featureCounts header line
    h.columns=['Geneid','Chr','Start','End','Strand','Length','ID','count']
    h['speciesless']=h['Geneid'].map(speciesless)
    h['human_EV_detected']=pd.to_numeric(h['count'],errors='coerce').fillna(0)>0
    hdet=set(h.loc[h.human_EV_detected,'speciesless'])
    ev['rat_GSE229889_detected']=ev.speciesless.isin(set(rat2.speciesless))
    ev['human_GSE305310_detected']=ev.speciesless.isin(hdet)
    # rank score kept transparent, no claim of inferential significance
    ev['detection_score']=(ev.EV_detected_ge1_n/8) + (ev.rat_GSE229889_detected.astype(int)*0.5) + (ev.human_GSE305310_detected.astype(int)*0.25)
    ev['rank_score']=ev['detection_score'] + np.clip(ev['log2_EV_vs_MSC_mean'],0,8)/8 + np.log10(ev['EV_mean_CPM']+1)/10
    ev=ev.sort_values(['rank_score','EV_mean_CPM'],ascending=False)
    rat2.to_csv(OUT/'GSE229889_rat_EV_miRNA_reference.csv',index=False)
    h[['Geneid','speciesless','count','human_EV_detected']].to_csv(OUT/'GSE305310_human_EV_miRNA_detection.csv',index=False)
    # shortlist based on plausible CCM fibrosis/inflammation and data support
    shortlist=['mir-29a-3p','mir-29a-5p','mir-29b-3p','mir-29c-3p','mir-146a-5p','mir-146b-3p','mir-133a-3p','mir-140-3p','mir-34a-5p','mir-21-3p','mir-145-5p','mir-210-3p','mir-199b-5p']
    ev['shortlist']=ev.speciesless.isin(set(shortlist))
    ev.to_csv(OUT/'EV_miRNA_candidate_ranking.csv',index=False)
    ev[ev.shortlist].to_csv(OUT/'EV_miRNA_shortlist.csv',index=False)
    return ev,rat2,h


def write_summary(de1,md1,expr2,md2,ev):
    out={}
    out['GSE277073_top_candidates']=de1[de1.gene.isin(CANDIDATES)].head(20).to_dict(orient='records')
    out['GSE277073_modules']=md1.to_dict(orient='records')
    out['GSE304630_top_candidates']=pd.read_csv(OUT/'GSE304630_candidate_genes_all_comparisons.csv').head(100).to_dict(orient='records')
    out['GSE304630_modules']=md2.to_dict(orient='records')
    out['EV_shortlist']=ev[ev.shortlist].head(50).to_dict(orient='records')
    with open(OUT/'analysis_summary.json','w') as f: json.dump(out,f,indent=2,default=str)

if __name__=='__main__':
    de1,mat1,md1=read_gse277073()
    expr2,cands2,md2=read_gse304630()
    ev,rat,h=read_ev_mirna()
    write_summary(de1,md1,expr2,md2,ev)
    print('completed')
