import gzip, gc, json, time, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread
from sklearn.decomposition import TruncatedSVD
from sklearn.neighbors import NearestNeighbors
from umap import UMAP
import igraph as ig
import leidenalg
import matplotlib.pyplot as plt
import seaborn as sns
warnings.filterwarnings('ignore')

ROOT=Path(__file__).resolve().parents[1] if Path(__file__).resolve().parent.name == 'scripts' else Path('.')
BASE=ROOT/'upload' if (ROOT/'upload').exists() else ROOT/'data'/'GSE166178'
QC_PATH=ROOT/'GSE166178_all_samples_QC.csv' if (ROOT/'GSE166178_all_samples_QC.csv').exists() else BASE/'GSE166178_all_samples_QC.csv'
SAMPLES=[('GSM5065204_CON1','CON'),('GSM5065205_CON2','CON'),('GSM5065206_CON3','CON'),('GSM5065213_BDL1','BDL'),('GSM5065214_BDL2','BDL'),('GSM5065215_BDL3','BDL')]
QC=pd.read_csv(QC_PATH)
# Keep the full original barcode order for matrix column indexing.
qc_all={s: QC.loc[QC['sample'].eq(s)].reset_index(drop=True) for s,_ in SAMPLES}
qc_keep={s: q.loc[q['qc_keep'].astype(bool)].copy() for s,q in qc_all.items()}

# Load common feature annotation
with gzip.open(BASE/'GSM5065204_CON1_features.tsv.gz','rt') as fh:
    feat_rows=[line.rstrip('\n\r').split('\t') for line in fh]
gene_ids=[x[0] for x in feat_rows]
gene_names=[x[1] if len(x)>1 else x[0] for x in feat_rows]
name_to_idx={g:i for i,g in enumerate(gene_names)}

marker_sets={
    'Macrophage':['Lst1','Csf1r','Adgre1','Cd68','Lgals3','Clec4f','Timd4','Fcgr3','Ly6c2','Spp1','Trem2','Mertk','Lpl'],
    'Endothelial':['Kdr','Esam','Pecam1','Vwf','Klf2','Emcn','Stab2','Lyve1','Egfl7','Tek'],
    'Mesenchymal':['Col1a1','Col3a1','Col1a2','Dcn','Lum','Col6a1','Col6a2','Des','Rgs5','Acta2','Tagln','Pdgfrb'],
    'Cholangiocyte':['Krt19','Krt8','Krt18','Krt7','Sox9','Epcam','Krt23'],
    'Hepatocyte':['Alb','Apoa1','Ttr','Cyp2e1','Cyp3a11','Cyp2f2','Fabp1','Apoa2'],
    'T_cell':['Cd3d','Cd3e','Trbc2','Lck','Il7r','Ccr7','Nkg7','Cd8a','Cd4'],
    'B_cell':['Cd79a','Ms4a1','Cd74','H2-Ab1','Cd37','Cd79b','Cd19','Mzb1'],
    'Neutrophil':['S100a8','S100a9','Ly6g','Cxcr2','Ctsg','Mpo','Fcgr3'],
    'Dendritic':['Flt3','Clec10a','Xcr1','Cd74','H2-Ab1','Itgax','Fcer1a'],
}
marker_idx={k:[name_to_idx[g] for g in v if g in name_to_idx] for k,v in marker_sets.items()}

# Matrix reader
def read_raw(sample):
    p=BASE/(sample+'_matrix.mtx.gz')
    with gzip.open(p,'rb') as fh:
        return mmread(fh).tocsr()

def normalized_cells(X_gene_cell):
    X=X_gene_cell.T.tocsr().astype(np.float32)
    totals=np.asarray(X.sum(axis=1)).ravel().astype(np.float32)
    scale=10000.0/np.maximum(totals,1.0)
    X=X.multiply(scale[:,None]).tocsr()
    X.data=np.log1p(X.data).astype(np.float32)
    return X, totals

def marker_scores(X_gene_cell, totals):
    # X is raw gene x cell. Compute log1p(CPM10k) for marker genes only.
    scores=np.zeros((X_gene_cell.shape[1],len(marker_idx)),dtype=np.float32)
    for j,(label,idxs) in enumerate(marker_idx.items()):
        if not idxs: continue
        vals=X_gene_cell[idxs,:].T.toarray().astype(np.float32)
        vals=np.log1p(vals*(10000.0/np.maximum(totals[:,None],1.0)))
        scores[:,j]=vals.mean(axis=1)
    return scores

# First pass: global HVG moments after log-normalization
print('PASS1: calculating global HVG moments',flush=True)
start=time.time(); total_n=0; sum1=None; sum2=None; all_scores=[]; all_samples=[]; all_conditions=[]; all_barcodes=[]; all_qc_rows=[]
for si,(sample,condition) in enumerate(SAMPLES):
    X=read_raw(sample)
    q=qc_keep[sample]
    # QC CSV is in original barcode order, so indices are direct
    keep_idx=np.flatnonzero(qc_all[sample]['qc_keep'].to_numpy(dtype=bool))
    X=X[:,keep_idx]
    norm, totals=normalized_cells(X)
    s1=np.asarray(norm.sum(axis=0)).ravel().astype(np.float64)
    s2=np.asarray(norm.multiply(norm).sum(axis=0)).ravel().astype(np.float64)
    if sum1 is None: sum1=s1; sum2=s2
    else: sum1+=s1; sum2+=s2
    total_n+=norm.shape[0]
    all_scores.append(marker_scores(X,totals))
    all_samples.extend([sample]*norm.shape[0]); all_conditions.extend([condition]*norm.shape[0])
    all_barcodes.extend(q.barcode.tolist()); all_qc_rows.append(q[['nCount_RNA','nFeature_RNA','percent_mt']].copy())
    print(sample,'kept',norm.shape[0],'elapsed',round(time.time()-start,1),flush=True)
    del X,norm,totals,s1,s2; gc.collect()
mean=sum1/total_n
var=np.maximum(sum2/total_n-mean*mean,0)
disp=var/(mean+1e-6)
# Mean-bin normalized dispersion, with 20 quantile bins among expressed genes
valid=mean>0
bin_edges=np.unique(np.quantile(mean[valid],np.linspace(0,1,21)))
bins=np.digitize(mean,bin_edges[1:-1],right=True)
z=np.full_like(disp,np.nan,dtype=float)
for b in np.unique(bins[valid]):
    ii=valid&(bins==b)
    if ii.sum()>10:
        mu=np.nanmean(disp[ii]); sd=np.nanstd(disp[ii])
        z[ii]=(disp[ii]-mu)/(sd if sd>0 else 1)
# Prefer 2500 HVGs, always retain marker genes
n_hvg=2500
rank=np.argsort(np.nan_to_num(z,nan=-np.inf))[::-1]
hvg=list(rank[:n_hvg])
for idxs in marker_idx.values():
    hvg.extend(idxs)
hvg=np.array(sorted(set(hvg)),dtype=np.int32)
print('HVGs',len(hvg),'total cells',total_n,flush=True)

# Second pass: normalized HVG matrix and marker scores
print('PASS2: building normalized HVG matrix',flush=True)
parts=[]; marker_parts=[]; meta_parts=[]
for sample,condition in SAMPLES:
    X=read_raw(sample); q=qc_keep[sample]; keep_idx=np.flatnonzero(qc_all[sample]['qc_keep'].to_numpy(dtype=bool)); X=X[:,keep_idx]
    norm, totals=normalized_cells(X)
    parts.append(norm[:,hvg].tocsr())
    marker_parts.append(marker_scores(X,totals))
    meta_parts.append(q[['sample','condition','barcode','nCount_RNA','nFeature_RNA','percent_mt']].copy())
    print(sample,'matrix',parts[-1].shape,'nnz',parts[-1].nnz,flush=True)
    del X,norm,totals; gc.collect()
Xall=sparse.vstack(parts,format='csr',dtype=np.float32)
SCORE=np.vstack(marker_parts).astype(np.float32)
META=pd.concat(meta_parts,ignore_index=True)
print('combined',Xall.shape,'nnz',Xall.nnz,'density',Xall.nnz/(Xall.shape[0]*Xall.shape[1]),flush=True)

# PCA via randomized SVD
print('PCA/SVD',flush=True)
svd=TruncatedSVD(n_components=50,n_iter=5,random_state=1)
PC=svd.fit_transform(Xall).astype(np.float32)
np.save(ROOT/'GSE166178_PCA50.npy',PC)
print('variance first10',np.round(svd.explained_variance_ratio_[:10],4).tolist(),flush=True)

# UMAP
print('UMAP',flush=True)
um=UMAP(n_neighbors=30,n_components=2,metric='cosine',min_dist=0.3,random_state=1,n_jobs=1,verbose=False)
UM=um.fit_transform(PC).astype(np.float32)
np.save(ROOT/'GSE166178_UMAP.npy',UM)

# kNN graph and Leiden clustering
print('kNN/Leiden',flush=True)
k=30
knn=NearestNeighbors(n_neighbors=k,metric='cosine',n_jobs=4).fit(PC)
inds=knn.kneighbors(return_distance=False)
rr=np.repeat(np.arange(PC.shape[0]),k)
cc=inds.ravel()
mask=rr<cc
edges=np.column_stack((rr[mask],cc[mask])).tolist()
g=ig.Graph(n=PC.shape[0],edges=edges,directed=False)
g.simplify()
part=leidenalg.find_partition(g,leidenalg.RBConfigurationVertexPartition,resolution_parameter=0.6,seed=1)
clusters=np.array(part.membership,dtype=int)
print('clusters',len(np.unique(clusters)),pd.Series(clusters).value_counts().sort_index().to_dict(),flush=True)

# cluster-level marker annotation
marker_labels=list(marker_idx)
score_df=pd.DataFrame(SCORE,columns=marker_labels)
cluster_scores=score_df.assign(cluster=clusters).groupby('cluster')[marker_labels].mean()
cluster_label=cluster_scores.idxmax(axis=1).to_dict()
labels=np.array([cluster_label[c] for c in clusters],dtype=object)
# Keep low-information clusters as Unknown where all marker scores are low
maxscore=score_df.max(axis=1).to_numpy()
labels[maxscore<0.12]='Unknown'
META['cluster']=clusters
META['cell_type']=labels
for c in sorted(cluster_label):
    n=int((clusters==c).sum()); print('cluster',c,'n',n,'label',cluster_label[c],'scores',cluster_scores.loc[c].sort_values(ascending=False).head(3).round(3).to_dict(),flush=True)

# Add marker scores and UMAP coordinates
for lab in marker_labels: META['score_'+lab]=score_df[lab].to_numpy()
META['UMAP1']=UM[:,0]; META['UMAP2']=UM[:,1]
META.to_csv(ROOT/'GSE166178_initial_cell_annotations.csv',index=False)
cluster_scores.to_csv(ROOT/'GSE166178_cluster_marker_scores.csv')

# Pseudobulk raw counts by sample x cell type
print('Pseudobulk aggregation',flush=True)
celltypes=sorted(META.cell_type.unique().tolist())
pb=np.zeros((len(gene_names),len(SAMPLES)*len(celltypes)),dtype=np.int64)
pb_cols=[]; col=0
for sample,condition in SAMPLES:
    X=read_raw(sample)
    m=META['sample'].eq(sample).to_numpy()
    for ct in celltypes:
        mask=m & META.cell_type.eq(ct).to_numpy()
        # cells in sample are in same original order as kept subset, but m corresponds all kept cells
        # use barcodes to map back to original indices
        q=qc_keep[sample]; keep_idx=np.flatnonzero(qc_all[sample]['qc_keep'].to_numpy(dtype=bool)); kept_barcodes=q.barcode.to_numpy()
        selected_barcodes=set(META.loc[mask,'barcode'])
        idx=np.array([i for i,b in enumerate(kept_barcodes) if b in selected_barcodes],dtype=np.int32)
        if len(idx): pb[:,col]=np.asarray(X[:,keep_idx[idx]].sum(axis=1)).ravel().astype(np.int64)
        pb_cols.append(f'{sample}__{ct}'); col+=1
    del X; gc.collect()
pb_df=pd.DataFrame(pb,index=gene_names,columns=pb_cols)
pb_df.insert(0,'gene_id',gene_ids)
pb_df.insert(1,'gene_name',gene_names)
pb_df.to_csv(ROOT/'GSE166178_pseudobulk_counts_by_sample_celltype.csv',index=False)

# Figures
sns.set_theme(style='whitegrid',context='notebook')
fig,axs=plt.subplots(1,3,figsize=(18,5),constrained_layout=True)
for ax,vals,title in zip(axs,[META.condition,META.cell_type,META.cluster],['Condition','Cell type','Leiden cluster']):
    cats=pd.Categorical(vals)
    sc=ax.scatter(UM[:,0],UM[:,1],c=cats.codes,s=1,alpha=.35,cmap='tab20')
    ax.set_title(title); ax.set_xlabel('UMAP1'); ax.set_ylabel('UMAP2')
fig.savefig(ROOT/'GSE166178_initial_UMAP_overview.png',dpi=300); plt.close(fig)
# composition
comp=pd.crosstab(META['cell_type'],META['condition'],normalize='columns')*100
ax=comp.T.plot(kind='bar',stacked=True,figsize=(10,6),colormap='tab20')
ax.set_ylabel('Percent of QC-passed cells'); ax.set_xlabel('Condition'); ax.legend(bbox_to_anchor=(1.02,1),loc='upper left',fontsize=8)
fig=ax.get_figure(); fig.tight_layout(); fig.savefig(ROOT/'GSE166178_celltype_composition.png',dpi=300); plt.close(fig)
print('DONE outputs written',flush=True)
