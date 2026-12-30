"""Phase 1b check (2026-12-30): does the simulated depth depend on where a spot lies inside NEAT's work chunk?
2,500 random 2 kb windows on autosomes; per window: real read-1 count and, per genome copy, simulated read-1 count
and the fragment start on the copy (from the NEAT read name).  The position inside NEAT's ~19 Mb chunk is
start mod (chunk size - 300); chunk size = copy length // (20 threads x 8).  Result table (scratch analysis
kept): work/simulation/compare/chunk_position_check.parquet (column inc = Mb into the chunk).
    python chunk_position_check.py   (vntr_analysis env; writes chunkpos.parquet in the current folder)
"""
import pysam, numpy as np, collections, polars as pl
REF='/data/GitHub_Repos/VNTR_Genotyping/data/Benchmark/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa'
sim=pysam.AlignmentFile('/data/GitHub_Repos/VNTR_Genotyping/src/vntrlen/validation/work/simulation/cram/seq4/HG00514.cram',reference_filename=REF)
real=pysam.AlignmentFile('/data/GitHub_Repos/VNTR_Genotyping/data/Benchmark/cram/HG00514.cram',reference_filename=REF)
fa=pysam.FastaFile(REF)
rng=np.random.default_rng(7); rows=[]
chroms=[f'chr{i}' for i in range(1,23)]
L=np.array([fa.get_reference_length(c) for c in chroms]); p=L/L.sum()
for k in range(2500):
    c=chroms[rng.choice(22,p=p)]; s=int(rng.integers(1e6,fa.get_reference_length(c)-1e6))
    seq=fa.fetch(c,s,s+2000).upper(); gc=(seq.count('G')+seq.count('C'))/max(1,2000-seq.count('N'))
    nr=sum(1 for q in real.fetch(c,s,s+2000) if q.mapping_quality>=20 and q.is_read1 and not q.is_duplicate and not q.is_secondary and not q.is_supplementary)
    by=collections.defaultdict(list)
    for q in sim.fetch(c,s,s+2000):
        if q.mapping_quality>=20 and not q.is_secondary and not q.is_supplementary and q.is_read1:
            f=q.query_name.split('_'); by[f[2][:10]].append(int(f[4]))
    for hap,pos in by.items():
        if len(pos)>=10: rows.append((c,s,gc,nr,hap,len(pos),float(np.median(pos))))
d=pl.DataFrame(rows,schema=['chrom','pos','gc','real','hap','sim','inchunk'],orient='row')
d.write_parquet('chunkpos.parquet')
d=d.filter(pl.col('real')>=30).with_columns(r=(2*pl.col('sim')/pl.col('real')).log(), b=(pl.col('inchunk')/1e6).cut([2,4,6,8,10,12,14,16,18]), g=pl.col('gc').cut([0.35,0.4,0.45,0.5]))
with pl.Config(tbl_rows=80):
    print(d.group_by('b').agg(pl.len(), pl.col('r').mean().exp().alias('sim_over_real'), pl.col('r').std().alias('sd')).sort('b'))
    print(d.group_by('b','g').agg(pl.len(), pl.col('r').mean().exp().alias('sim_over_real')).pivot(on='g',index='b',values='sim_over_real').sort('b'))
