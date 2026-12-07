import gzip,gc,warnings
from pathlib import Path
import numpy as np,pandas as pd
from scipy import sparse
from scipy.io import mmread
from sklearn.decomposition import TruncatedSVD
from sklearn.cluster import KMeans
from umap import UMAP
warnings.filterwarnings('ignore')
ROOT=Path(__file__).resolve().parents[1] if Path(__file__).resolve().parent.name == 'scripts' else Path('.')
BASE=ROOT/'upload' if (ROOT/'upload').exists() else ROOT/'data'/'GSE166178'
QC_PATH=ROOT/'GSE166178_all_samples_QC.csv' if (ROOT/'GSE166178_all_samples_QC.csv').exists() else BASE/'GSE166178_all_samples_QC.csv'
SAMPLES=[('GSM5065204_CON1','CON'),('GSM5065205_CON2','CON'),('GSM5065206_CON3','CON'),('GSM5065213_BDL1','BDL'),('GSM5065214_BDL2','BDL'),('GSM5065215_BDL3','BDL')]
META=pd.read_csv(ROOT/'GSE166178_initial_cell_annotations.csv'); QC=pd.read_csv(QC_PATH)
with gzip.open(BASE/'GSM5065204_CON1_features.tsv.gz','rt') as fh: fr=[x.rstrip().split('\t') for x in fh]
genes=[x[1] for x in fr]; gi={g:i for i,g in enumerate(genes)}
sets={
 'Kupffer_resident':['Clec4f','Timd4','Vsig4','Marco','Fcna','Cd163','Mertk','C1qa','C1qb','C1qc'],
 'SPP1_TREM2_LGALS3':['Spp1','Trem2','Lgals3','Gpnmb','Cd9','Lpl','Fabp5','Ctsb','Ctsd'],
 'Inflammatory_recruited':['Ccr2','Ly6c2','Fcgr3','S100a8','S100a9','Ccl2','Il1b','Cx3cr1','Plac8'],
 'Antigen_presentation':['Cd74','H2-Ab1','H2-Aa','H2-Eb1','Cst3','Flt3','Itgax']}
idx={k:[gi[x] for x in v if x in gi] for k,v in sets.items()}
parts=[]; scoreparts=[]; metaparts=[]
for sample,cond in SAMPLES:
 q=QC[QC['sample'].eq(sample)].reset_index(drop=True); keep=np.flatnonzero(q['qc_keep'].astype(bool).to_numpy()); kept=q.loc[q['qc_keep'].astype(bool),'barcode'].to_numpy()
 selected=set(META.loc[(META['sample']==sample)&(META['cell_type']=='Macrophage'),'barcode'])
 mkeep=np.array([b in selected for b in kept]); subidx=np.flatnonzero(mkeep)
 if not len(subidx): continue
 X=mmread(gzip.open(BASE/(sample+'_matrix.mtx.gz'),'rb')).tocsr()[:,keep[subidx]].T.tocsr().astype(np.float32)
 tot=np.asarray(X.sum(axis=1)).ravel(); N=X.multiply((10000/np.maximum(tot,1))[:,None]).tocsr(); N.data=np.log1p(N.data)
 parts.append(N)
 sc=np.zeros((N.shape[0],len(idx)),dtype=np.float32)
 raw=X
 for j,(lab,ii) in enumerate(idx.items()): sc[:,j]=N[:,ii].toarray().mean(1) if ii else 0
 scoreparts.append(sc)
 metaparts.append(pd.DataFrame({'sample':sample,'condition':cond,'barcode':kept[subidx]}))
 print(sample,N.shape,flush=True); del X,N;gc.collect()
X=sparse.vstack(parts,format='csr'); scores=np.vstack(scoreparts); meta=pd.concat(metaparts,ignore_index=True)
# select variable genes
mean=np.asarray(X.mean(0)).ravel(); var=np.asarray(X.multiply(X).mean(0)).ravel()-mean**2; disp=var/(mean+1e-6); h=np.argsort(disp)[-1500:]
PC=TruncatedSVD(n_components=30,n_iter=5,random_state=2).fit_transform(X[:,h])
km=KMeans(n_clusters=12,n_init=10,random_state=2).fit(PC); meta['subcluster']=km.labels_
UM=UMAP(n_neighbors=30,min_dist=.3,random_state=2,n_jobs=1).fit_transform(PC); meta['UMAP1']=UM[:,0];meta['UMAP2']=UM[:,1]
# cluster-level subtype label
sdf=pd.DataFrame(scores,columns=list(idx)); cs=sdf.assign(subcluster=km.labels_).groupby('subcluster')[list(idx)].mean(); labels=cs.idxmax(1).to_dict(); meta['macrophage_state']=[labels[x] for x in km.labels_]
for lab in idx: meta['score_'+lab]=scores[:,list(idx).index(lab)]
meta.to_csv(ROOT/'GSE166178_macrophage_subcluster_annotations.csv',index=False); cs.to_csv(ROOT/'GSE166178_macrophage_subcluster_scores.csv')
summary=meta.groupby(['condition','macrophage_state']).size().unstack(fill_value=0); summary.to_csv(ROOT/'GSE166178_macrophage_subcluster_summary.csv')
print(summary.to_string(),flush=True)
for gene in ['Spp1','Trem2','Lgals3']:
 ii=gi.get(gene); vals=np.asarray(X[:,ii].todense()).ravel() if ii is not None else np.zeros(X.shape[0]); meta['expr_'+gene]=vals
meta[['sample','condition','barcode','subcluster','macrophage_state','expr_Spp1','expr_Trem2','expr_Lgals3']].to_csv(ROOT/'GSE166178_macrophage_key_gene_expression.csv',index=False)
