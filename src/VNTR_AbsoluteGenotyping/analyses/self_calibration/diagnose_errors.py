"""Diagnostics for the estimate-level self-calibration: at stable repeats, how often the estimate equals the
usual length; at each spread group, signed error, |error| and the log ratio estimate/truth (mean, median, sd)."""
import sys, numpy as np, polars as pl
sys.path.insert(0,'src/VNTR_Benchmark'); sys.path.insert(0,'src/vntrlen/validation')
import group_metrics as gm
from score_platform import calls, truth
V='src/vntrlen/validation/work/'
loci=(pl.read_parquet('data/vntrlen_bundle/52ec291b8f70/shipped_GRCh38_v1/loci.parquet',columns=['locus_id','bp_per_unit','cov_mean_combined_units','cov_panel_p5_units','cov_panel_p95_units']).pipe(gm.add_spread)
      .with_columns(stable=(pl.col('panel_core90_bp')==0)&(pl.col('cov_panel_p5_units')==pl.col('cov_panel_p95_units')),usual=pl.col('cov_panel_p5_units').cast(pl.Float64)))
rows=[]
for k in ['A0','C0','A2','E','F','G','D']:
    c=calls(f'{V}platform/{k}.tsv'); t=truth(set(c['sample_id'].unique().to_list()))
    d=c.join(loci,on='locus_id').join(t,on=['sample_id','locus_id']).filter(pl.col('est_units').is_finite())
    d=d.with_columns(e=pl.col('est_units').round()-pl.col('truth'), lr=(pl.col('est_units').log1p()-pl.col('truth').log1p()))
    st=d.filter(pl.col('stable').fill_null(False)).with_columns(o=pl.col('est_units').round()-pl.col('usual'))
    g=d.group_by('spread').agg(n=pl.len(), mean_signed=pl.col('e').mean(), mae=pl.col('e').abs().mean(), med_logratio=pl.col('lr').median(), mean_logratio=pl.col('lr').mean(), sd_logratio=pl.col('lr').std()).sort('spread')
    print('==',k,'stable: share est==usual',round((st['o']==0).mean(),3),'mean est-usual',round(st['o'].mean(),3),'truth==usual',round((st['truth']==st['usual']).mean(),3))
    print(g)
