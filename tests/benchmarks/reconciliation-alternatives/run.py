#!/usr/bin/env python3
# Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT
"""Optional static-library reconciliation experiment; run from any directory. Saved inputs/results never enter ordinary library builds."""
import argparse,csv,json,os,shutil,statistics,subprocess
from pathlib import Path
HERE=Path(__file__).resolve().parent
def invoke(args,**kwargs):return subprocess.run(list(map(str,args)),check=True,text=True,**kwargs)
def replay_historical(destination):
    """The saved comparison intentionally names the pre-cleanup APIs; replay its pinned code, not today's replacements."""
    revision='8bae9082853defea514aee0db235567831d1ba7b'
    repository = Path(invoke(['git', 'rev-parse', '--show-toplevel'], cwd=HERE, capture_output=True).stdout.strip())
    checkout = repository / 'build/reconciliation-replay-8bae908'
    if not checkout.exists():invoke(['git','worktree','add','--detach',checkout,revision],cwd=repository)
    actual=invoke(['git','rev-parse','HEAD'],cwd=checkout,stdout=subprocess.PIPE).stdout.strip()
    if actual!=revision:raise RuntimeError('Historical replay checkout has a different revision')
    # This path belongs to the recorded revision. Its experiment predates tests/benchmarks.
    invoke(['python3',checkout/'benchmarks/reconciliation-alternatives/run.py'],cwd=checkout)
    output=checkout/'benchmarks/reconciliation-alternatives'
    for name in ['raw.csv','summary.csv','metadata.json','commands.jsonl','verification.json','timeouts.json','inputs.tar.gz']:
        shutil.copy2(output/name,destination/name)

def plot(source, destination):
    cache=destination/'plot-cache'
    cache.mkdir(parents=True,exist_ok=True)
    os.environ.setdefault('XDG_CACHE_HOME',str(cache))
    os.environ.setdefault('MPLCONFIGDIR',str(cache))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams['svg.hashsalt']='reconciliation-alternatives'
    rows=list(csv.DictReader((source/'summary.csv').open()))
    fig,axes=plt.subplots(2,2,figsize=(10,7))
    for ax,(model,rooted) in zip(axes.flat,[('dli','1'),('dli','0'),('dtl','1'),('dtl','0')]):
        chosen=[next(r for r in rows if r['model']==model and r['rooted']==rooted and r['tips']==str(n) and r['shape']=='random' and r['seed']=='123' and r['dated']=='0') for n in [50,500]]
        for offset,impl,label in [(-.18,'old','Preserved API'),(.18,'new','Alternative')]:
            for i,r in enumerate(chosen):
                if r[impl+'_us']:ax.bar(i+offset,float(r[impl+'_us']),.36,color='#3274a1' if impl=='old' else '#e1812c',label=label if i==0 else None)
                else:ax.text(i+offset,.1,'timeout',transform=ax.get_xaxis_transform(),rotation=90,ha='center',va='bottom')
        ax.set_yscale('log');ax.set_xticks([0,1],['50 gene tips','500 gene tips']);ax.set_ylabel('Microseconds / complete API call')
        ax.set_title(('DL/ILS' if model=='dli' else 'Undated DTL')+' — '+('rooted' if rooted=='1' else 'all roots'));ax.legend();ax.grid(axis='y',alpha=.2)
    fig.suptitle('Paralogs and absent species; random corpus seed 123')
    fig.tight_layout();fig.savefig(destination/'timings.png',dpi=180);fig.savefig(destination/'timings.svg',metadata={'Date':None});plt.close(fig)
    svg=destination/'timings.svg';svg.write_text('\n'.join(line.rstrip() for line in svg.read_text().splitlines())+'\n')

def summarise(source, destination):
    from collections import defaultdict
    groups=defaultdict(list);memory={}
    for r in csv.DictReader((source/'raw.csv').open()):
        key=tuple(r[k] for k in ['model','rooted','tips','shape','seed','dated'])
        if int(r['memory']):memory[key+(r['implementation'],)]=r
        else:groups[key+(r['implementation'],)].append(float(r['seconds'])/int(r['operations'])*1e6)
    output=[]
    for key in sorted({k[:-1] for k in groups}):
        old=groups.get(key+('old',),[]);new=groups.get(key+('new',),[])
        row=dict(zip(['model','rooted','tips','shape','seed','dated'],key));row.update(old_us=statistics.median(old) if old else '',new_us=statistics.median(new) if new else '',speedup=statistics.median(old)/statistics.median(new) if old and new else '',old_mad_us=statistics.median(abs(x-statistics.median(old)) for x in old) if old else '',new_mad_us=statistics.median(abs(x-statistics.median(new)) for x in new) if new else '')
        for impl in ['old','new']:
            m=memory.get(key+(impl,),{})
            for field in ['preparation_live_bytes','preparation_peak_bytes','peak_rss_kb','prepared_bytes','workspace_bytes','warmup_live_bytes','peak_additional_bytes','allocations','operations']:row[impl+'_'+field]=m.get(field,'')
        output.append(row)
    with (destination/'summary.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,output[0].keys(),lineterminator='\n');writer.writeheader();writer.writerows(output)
    # Paired completed measurements must agree independently of timing repetition/order.
    scores={}
    for r in csv.DictReader((source/'raw.csv').open()):
        key=tuple(r[k] for k in ['model','rooted','tips','shape','seed','dated']);values=tuple(r[k] for k in (['cost','rootings','duplications','losses','ils'] if r['model']=='dli' else ['cost','rootings']))
        if key in scores:assert scores[key]==values,(key,scores[key],values)
        scores[key]=values
    print(f'{len(output)} timing groups, paired scores consistent',flush=True)
if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_mutually_exclusive_group()
    actions.add_argument('--summary', action='store_true', help='Rebuild summary.csv from raw.csv')
    actions.add_argument('--plot', action='store_true', help='Draw the figures from summary.csv')
    parser.add_argument('--input', type=Path, help='Table directory for --summary or --plot (default: published tables)')
    parser.add_argument('--output', type=Path, default=Path('build/reconciliation-results'),
                        help='Destination for generated files (default: %(default)s relative to the working directory)')
    args = parser.parse_args()
    if args.input and not (args.summary or args.plot):
        parser.error('--input selects tables for --summary or --plot')
    destination = args.output.resolve()
    destination.mkdir(parents=True, exist_ok=True)
    if args.plot:
        plot(args.input or HERE, destination)
    elif args.summary:
        summarise(args.input or HERE, destination)
    else:
        replay_historical(destination)
