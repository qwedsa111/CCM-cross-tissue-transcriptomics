from pathlib import Path
import pandas as pd, numpy as np, warnings
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
warnings.filterwarnings('ignore')
ROOT=Path(__file__).resolve().parents[1] if Path(__file__).resolve().parent.name == 'scripts' else Path('.')
PB_PATH=ROOT/'GSE166178_pseudobulk_counts_by_sample_celltype.csv'
if not PB_PATH.exists(): PB_PATH=ROOT/'results'/'GSE166178_pseudobulk_counts_by_sample_celltype.csv'
OUT=ROOT/'results' if (ROOT/'results').exists() else ROOT
pb=pd.read_csv(PB_PATH)
genes=pb.gene_id.astype(str).to_numpy(); gene_names=pb.gene_name.astype(str).to_numpy(); sample_cols=pb.columns[2:]
for ct in ['Macrophage','Endothelial','Mesenchymal']:
 cols=[c for c in sample_cols if c.endswith('__'+ct)]
 if len(cols)!=6: print('skip',ct,cols); continue
 counts=pb[cols].copy(); counts.index=genes; counts=counts.T
 counts.columns=counts.columns.astype(str)
 counts=counts.loc[:,counts.sum(axis=0)>=10]
 meta=pd.DataFrame({'condition':['CON','CON','CON','BDL','BDL','BDL']},index=counts.index)
 print('running',ct,counts.shape,flush=True)
 dds=DeseqDataSet(counts=counts,metadata=meta,design_factors='condition',refit_cooks=True,n_cpus=4)
 dds.deseq2()
 stat=DeseqStats(dds,contrast=('condition','BDL','CON'),n_cpus=4)
 stat.summary(); res=stat.results_df.reset_index().rename(columns={'index':'gene_id'})
 # normalize column name
 if 'gene_id' not in res: res.insert(0,'gene_id',res.index.astype(str))
 res.insert(1,'gene_name',res['gene_id'].map(dict(zip(genes,gene_names))))
 res.to_csv(OUT / f'GSE166178_{ct}_PyDESeq2.csv', index=False)
 print(ct,res.sort_values('padj').head(8).to_string(index=False),flush=True)
 for gene in ['Spp1','Trem2','Lgals3','Ccl2','Col1a1','Pdgfb','Postn']:
  z=res[res.gene_name.eq(gene)]
  if len(z): print(gene,z.to_dict('records')[0],flush=True)
