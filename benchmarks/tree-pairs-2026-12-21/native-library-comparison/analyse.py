#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
"""Rebuild tabular summaries and standalone figures from saved raw measurements."""
import argparse, csv, io, json, os, statistics, tarfile
from collections import defaultdict
from pathlib import Path


def write(path,rows):
    if not rows: return
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0])); w.writeheader(); w.writerows(rows)


def main():
    p=argparse.ArgumentParser(); p.add_argument('results',type=Path); a=p.parse_args(); root=a.results.resolve()
    groups=defaultdict(list); memory=[]
    keys=['build','library','tips','shape','pair_class','case','phase']
    native_runs=[]
    for path in sorted(root.glob('*/raw.csv')):
        reader=csv.DictReader(path.open())
        if 'build' not in reader.fieldnames: continue
        native_runs.append(path.parent)
        for row in reader:
            if int(row['instrumented']):
                row['live_bytes_per_operation']=float(row['live_bytes'])/int(row['operations'])
                row['allocations_per_operation']=float(row['allocations'])/int(row['operations'])
                memory.append(row); continue
            groups[tuple(row[k] for k in keys)].append(float(row['seconds'])/int(row['operations'])*1e6)
    summary=[]; index={}
    for key,values in sorted(groups.items()):
        med=statistics.median(values); mad=statistics.median(abs(x-med) for x in values)
        row=dict(zip(keys,key),samples=len(values),median_us=med,mad_us=mad,min_us=min(values),max_us=max(values))
        summary.append(row); index[key]=row
    ratios=[]
    for row in summary:
        if row['library']!='curupixa': continue
        key=tuple('biomcmc' if k=='library' else row[k] for k in keys)
        if key not in index: continue
        bio=index[key]
        ratios.append({k:row[k] for k in keys if k!='library'}|dict(curupixa_us=row['median_us'],biomcmc_us=bio['median_us'],ratio=row['median_us']/bio['median_us']))
    write(root/'summary.csv',summary); write(root/'ratios.csv',ratios); write(root/'memory.csv',memory)
    # Each pair is reported once; repetitions remain available in the raw score files.
    comparisons=[]
    for build_dir in native_runs:
        directory=build_dir/'scores'; files={}
        if directory.exists():
            files={path.name:path.read_text() for path in directory.glob('*.csv')}
        elif (build_dir/'scores.tar.gz').exists():
            with tarfile.open(build_dir/'scores.tar.gz') as archive:
                for member in archive.getmembers():
                    if member.isfile() and member.name.endswith('.csv'):
                        files[Path(member.name).name]=archive.extractfile(member).read().decode()
        for name,text in sorted(files.items()):
            if not name.startswith('biomcmc-') or not name.endswith('-0-0.csv'): continue
            parts=Path(name).stem.split('-'); _,tips,shape,pair_class,case,_,_=parts
            other=name.replace('biomcmc-','curupixa-',1)
            if other not in files: continue
            bio=list(csv.DictReader(io.StringIO(text))); cur=list(csv.DictReader(io.StringIO(files[other])))
            if len(bio)!=len(cur): raise ValueError('Paired score counts differ')
            for b,c in zip(bio,cur):
                row=dict(build=build_dir.name,tips=tips,pair_class=pair_class,case=case,pair=b['pair'])
                for field in ['rf','spr','spr_extra','hdist','duplications','losses','extra_lineages']:
                    row['biomcmc_'+field]=int(b[field]); row['curupixa_'+field]=int(c[field]); row[field+'_matches']=int(b[field]==c[field])
                comparisons.append(row)
    write(root/'paired-scores.csv',comparisons)
    cache=Path(__file__).resolve().parents[3]/'build/benchmark-plot-cache'; cache.mkdir(parents=True,exist_ok=True)
    os.environ.setdefault('MPLCONFIGDIR',str(cache)); os.environ.setdefault('XDG_CACHE_HOME',str(cache))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    plt.rcParams.update({'font.size':10,'svg.fonttype':'none','svg.hashsalt':'curupixa-tree-pairs'})
    tasks=[('create','create'),('create','links_postorder'),('cached','cached_postorder'),('move','move'),('move_walk','move_walk')]
    fig,axes=plt.subplots(1,2,figsize=(12,4.3),sharey=True)
    for ax,n in zip(axes,[50,500]):
        for j,shape in enumerate(['random','balanced','caterpillar']):
            vals=[]
            for case,phase in tasks:
                r=next((x for x in ratios if x['build']=='O3' and x['tips']==str(n) and x['shape']==shape and x['case']==case and x['phase']==phase),None)
                vals.append(r['ratio'] if r else float('nan'))
            ax.bar(np.arange(len(tasks))+(j-1)*.24,vals,width=.24,label=shape)
        ax.axhline(1,color='black',lw=.8); ax.set_yscale('log'); ax.set_title(f'{n} tips')
        ax.set_xticks(range(len(tasks)),['Construct','Link\ntraversal','Cached\npostorder','SPR','SPR +\nrefresh/traverse']); ax.grid(axis='y',alpha=.2)
    axes[0].set_ylabel('Elapsed time ratio: curupixa / biomcmc\n(lower favours curupixa)'); axes[1].legend()
    fig.tight_layout(); fig.savefig(root/'tree-operations.svg',metadata={'Date':None}); fig.savefig(root/'tree-operations.png',dpi=180); plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(12,4.3))
    for ax,n in zip(axes,[50,500]):
        for j,case in enumerate(['rf','dspr','reconcile']):
            classes=['identical','spr1','spr5','spr20','independent']; vals=[]
            for cls in classes:
                r=next((x for x in ratios if x['build']=='O3' and x['tips']==str(n) and x['pair_class']==cls and x['case']==case and x['phase']=='compare_batch'),None)
                vals.append(r['ratio'] if r else float('nan'))
            ax.bar(np.arange(5)+(j-1)*.24,vals,width=.24,label=case)
            for k,v in enumerate(vals):
                if not np.isfinite(v): ax.text(k+(j-1)*.24,1.05,'timeout',ha='center',va='bottom',rotation=90,fontsize=8,color=f'C{j}')
        ax.axhline(1,color='black',lw=.8); ax.set_yscale('log'); ax.set_title(f'{n} tips')
        ax.set_xticks(range(5),['Same','1 SPR','5 SPR','20 SPR','Independent']); ax.grid(axis='y',alpha=.2)
    axes[0].set_ylabel('Elapsed time ratio: curupixa / biomcmc'); axes[1].legend()
    fig.tight_layout(); fig.savefig(root/'tree-pairs.svg',metadata={'Date':None}); fig.savefig(root/'tree-pairs.png',dpi=180); plt.close(fig)
    lto=[]
    for row in summary:
        if row['build']!='LTO': continue
        key=tuple('O3' if k=='build' else row[k] for k in keys)
        if key in index: lto.append({k:row[k] for k in keys if k!='build'}|dict(O3_us=index[key]['median_us'],LTO_us=row['median_us'],ratio=row['median_us']/index[key]['median_us']))
    write(root/'lto-effects.csv',lto)
    for path in root.glob('*.svg'):
        path.write_text('\n'.join(line.rstrip() for line in path.read_text().splitlines())+'\n')
    improved=root/'improvements/summary.csv'
    if improved.exists():
        data=list(csv.DictReader(improved.open()))
        fig,axes=plt.subplots(1,3,figsize=(12,4))
        for ax,case,classes in zip(axes,['dspr','patristic','reconcile'],
                                 [['spr1','spr5','spr20'],['random','balanced','caterpillar'],['spr1','spr5','spr20','independent']]):
            for offset,n in [(-.18,'50'),(.18,'500')]:
                values=[float(next(r for r in data if r['case']==case and r['tips']==n and r['pair_class']==cls)['speedup']) for cls in classes]
                ax.bar(np.arange(len(classes))+offset,values,width=.36,label=n+' tips')
            ax.axhline(1,color='black',lw=.8); ax.set_title({'dspr':'dSPR','patristic':'Patristic matrix','reconcile':'Reconciliation'}[case]); ax.set_xticks(range(len(classes)),classes,rotation=25)
            ax.set_ylabel('Baseline time / retained time'); ax.legend(); ax.grid(axis='y',alpha=.2)
        fig.tight_layout();fig.savefig(root/'improvements/speedups.png',dpi=180)
        figure=root/'improvements/speedups.svg';fig.savefig(figure,metadata={'Date':None});plt.close(fig)
        figure.write_text('\n'.join(line.rstrip() for line in figure.read_text().splitlines())+'\n')
    print(f'{len(summary)} timing groups, {len(memory)} memory rows, {len(comparisons)} pair comparisons')
if __name__=='__main__': main()
