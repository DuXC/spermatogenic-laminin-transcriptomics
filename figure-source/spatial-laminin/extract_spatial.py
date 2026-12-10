"""Extract two laminin transcripts from the published human testis Slide-seq arrays.
Input: the Human/ directory extracted from the Chen et al. Human.7z release.
A row represents one capture bead. Use the deposited total UMI and physical coordinates.
"""
from argparse import ArgumentParser
from pathlib import Path
import pandas as pd
import numpy as np

CHAINS = ['LAMB2', 'LAMC3']
MARKERS = ['ACTA2','MYH11','TAGLN','CLDN11','SOX9','VWF','PECAM1','STAR','CYP17A1','DDX4','TNP1','PRM1','SYCP3','UTF1','CD68']
def extract(source, out):
    out.mkdir(exist_ok=True, parents=True)
    pieces = []
    capture = []
    marker_records = []
    for number in [5, 6]:
        loc = pd.read_csv(source/f'BeadLocationsForR_Puck{number}_Human_Trimmed.csv', usecols=['barcode','x','y','UMI'])
        annotated = pd.read_csv(source/f'Puck{number}_Human_bead_maxct_df.csv', usecols=['barcode','max_cell_type'])
        path = source/f'MappedDGEForR_Puck{number}_Human_Trimmed.csv'
        genes = list(pd.read_csv(path, nrows=0).columns)
        wanted = ['barcode'] + CHAINS + [m for m in MARKERS if m in genes]
        counts = pd.read_csv(path, usecols=wanted)
        assert loc.barcode.is_unique and annotated.barcode.is_unique and counts.barcode.is_unique
        assert set(loc.barcode) == set(counts.barcode)
        assert set(annotated.barcode) <= set(loc.barcode)
        frame = loc.merge(counts, on='barcode', validate='one_to_one').merge(annotated, on='barcode', how='left', validate='one_to_one')
        frame.insert(0, 'array', f'Puck{number}')
        assert (frame.UMI > 0).all() and (frame[CHAINS] >= 0).all().all()
        assert np.mod(frame[CHAINS].to_numpy(),1).max()==0
        assert (frame[CHAINS].sum(axis=1)<=frame.UMI).all()
        for label,col in [('all',frame),('source-labelled',frame[frame.max_cell_type.notna()])]:
            for gene in CHAINS:
                capture.append([f'Puck{number}',label,gene,len(col),int(col[gene].gt(0).sum()),col[gene].gt(0).mean(),int(col[gene].sum()),int(col.UMI.sum())])
        for tag,g in frame.dropna(subset='max_cell_type').groupby('max_cell_type'):
            for gene in wanted[1:]:
                marker_records.append([f'Puck{number}',tag,gene,len(g),int(g[gene].gt(0).sum()),g[gene].sum()*10000/g.UMI.sum()])
        pieces.append(frame[['array','barcode','x','y','UMI']+CHAINS+['MYH11','ACTA2']])
    pd.concat(pieces,ignore_index=True).to_csv(out/'spatial_beads.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
    pd.DataFrame(capture,columns=['array','population','gene','beads','detected','fraction','gene_umi','total_umi']).to_csv(out/'spatial_detection.tsv',sep='\t',index=False)
    pd.DataFrame(marker_records,columns=['array','source_class','gene','beads','detected','transcripts_per_10000']).to_csv(out/'spatial_marker_check.tsv',sep='\t',index=False)
if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--human',required=True,type=Path)
    parser.add_argument('--out',required=True,type=Path)
    args=parser.parse_args()
    extract(args.human,args.out)

