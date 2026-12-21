#!/usr/bin/env python3
# Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT
"""Optional static-library reconciliation experiment; run from any directory. Saved inputs/results never enter ordinary library builds."""
import argparse,csv,gzip,hashlib,json,os,platform,random,shutil,statistics,subprocess,time,tarfile
from pathlib import Path
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
BUILD=ROOT/'build/reconciliation-reference'
def invoke(args,**kwargs):return subprocess.run(list(map(str,args)),check=True,text=True,**kwargs)
def build():
    BUILD.mkdir(parents=True,exist_ok=True)
    directory=ROOT/'build/reconciliation-fast'
    with (BUILD/'benchmark-build.log').open('w') as log:
        invoke(['cmake','-S',ROOT,'-B',directory,'-DCMAKE_BUILD_TYPE=Release','-DBUILD_SHARED_LIBS=OFF'],stdout=log,stderr=log)
        invoke(['cmake','--build',directory,'--parallel','4'],stdout=log,stderr=log)
    flags=['-O3','-DNDEBUG','-std=c17','-I'+str(ROOT/'include'),'-I'+str(ROOT/'benchmarks/tree-pairs-2026-12-21/native-library-comparison')]
    libs=['-L'+str(directory),'-lcurupixa_gene_species','-lcurupixa_phylogenetics','-lcurupixa_runtime','-lcurupixa_core','-lm','-pthread']
    invoke(['cc',*flags,HERE/'benchmark.c',*libs,'-o',BUILD/'benchmark'])
    invoke(['cc',*flags,'-DBENCH_MEMORY',HERE/'benchmark.c',ROOT/'benchmarks/tree-pairs-2026-12-21/native-library-comparison/memory.c',*libs,'-Wl,--wrap=malloc,--wrap=calloc,--wrap=realloc,--wrap=free','-o',BUILD/'benchmark-memory'])
    return flags,libs

def command(model,impl,rooted,tips,shape,seed,dated,repeats,memory=False,save='-'):
    args=[str(BUILD/('benchmark-memory' if memory else 'benchmark')),model,impl,str(rooted),str(tips),shape,str(seed),str(dated),str(repeats),str(save)]
    cpu=min(os.sched_getaffinity(0));return ['taskset','-c',str(cpu),*args]
def execute(args,timeout=12):return json.loads(invoke(args,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=timeout).stdout)
def validate():
    checked=0
    for seed in range(100,150):
        for rooted in [0,1]:
            for model,dated in [('dli',0),('dtl',0),('dtl',1)]:
                args=(rooted,8+2*(seed%4),'random',seed,dated,1)
                a=execute(command(model,'old',*args));b=execute(command(model,'new',*args))
                keys=['cost','rootings']+(['duplications','losses','ils'] if model=='dli' else [])
                assert all(a[k]==b[k] for k in keys),(model,args,a,b)
                checked+=1
    (HERE/'verification.json').write_text(json.dumps({'paired_random_cases':checked,'seed_range':[100,149],'checks':'Rooted DLI reference counts lineage crossings explicitly on an independently pruned species tree. DLI independent D/L/I minima and root count; DTL optimum cost/root count; each DTL result checks event counts against its cost. Small C tests additionally check mappings, dated restrictions, degree-three roots and explicit lineage crossings.'},indent=2)+'\n')
def run():
    flags,libs=build();validate();rows=[];events=[];blocked=set();jobs=[]
    datasets=[(n,s,seed) for n in [50,500] for s in ['random','balanced','caterpillar'] for seed in ([123,124] if s=='random' else [123])]
    for n,shape,seed in datasets:
        for rooted in [0,1]:
            folder=HERE/'inputs'/f'{n}-{shape}-{seed}-{rooted}';folder.mkdir(parents=True,exist_ok=True)
            execute(command('dli','new',rooted,n,shape,seed,0,1,save=folder))
            for model,dated in [('dli',0),('dtl',0),*([('dtl',1)] if n==50 or shape=='balanced' else [])]:
                for impl in ['old','new']:
                    for memory,repetition in [(False,i) for i in range(5)]+[(True,0)]:
                        repeats=1000 if model=='dli' else (1 if impl=='old' and n==500 else 5)
                        jobs.append((model,impl,rooted,n,shape,seed,dated,repeats,memory,repetition))
    random.Random(202612).shuffle(jobs)
    with (HERE/'commands.jsonl').open('w') as log:
      for model,impl,rooted,n,shape,seed,dated,repeats,memory,repetition in jobs:
        key=(model,impl,rooted,n,shape,seed,dated)
        if key in blocked:continue
        args=command(model,impl,rooted,n,shape,seed,dated,repeats,memory)
        event={'model':model,'implementation':impl,'rooted':rooted,'tips':n,'shape':shape,'seed':seed,'dated':dated,'memory':int(memory),'repetition':repetition,'command':args}
        try:
            result=execute(args);rows.append({**{k:v for k,v in event.items() if k!='command'},**result});event['status']='completed'
        except subprocess.TimeoutExpired:
            event['status']='timeout';event['budget_seconds']=12;blocked.add(key);events.append(event)
        log.write(json.dumps(event)+'\n');log.flush()
        if len(rows)%30==0:print(f'{len(rows)} completed runs; {len(events)} censored configurations',flush=True)
    with (HERE/'raw.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');writer.writeheader();writer.writerows(rows)
    (HERE/'timeouts.json').write_text(json.dumps(events,indent=2)+'\n')
    files=sorted((HERE/'inputs').glob('*/*'))
    metadata={'revision_before_changes':invoke(['git','rev-parse','HEAD'],cwd=ROOT,stdout=subprocess.PIPE).stdout.strip(),'platform':platform.platform(),'cpu_affinity':sorted(os.sched_getaffinity(0)),'compiler':invoke(['cc','--version'],stdout=subprocess.PIPE).stdout.splitlines()[0],'flags':flags,'libraries':libs,'process_budget_seconds':12,'warmup':1,'repetitions':5,'input_sha256':{str(f.relative_to(HERE)):hashlib.sha256(f.read_bytes()).hexdigest() for f in files}}
    (HERE/'metadata.json').write_text(json.dumps(metadata,indent=2)+'\n');archive_inputs();summarise()
def archive_inputs():
    with tarfile.open(HERE/'inputs.tar.gz','w:gz') as archive:archive.add(HERE/'inputs',arcname='inputs')
    shutil.rmtree(HERE/'inputs')

def plot():
    (BUILD/'plot-cache').mkdir(parents=True,exist_ok=True)
    os.environ.setdefault('XDG_CACHE_HOME',str(BUILD/'plot-cache'))
    os.environ.setdefault('MPLCONFIGDIR',str(BUILD/'plot-cache'))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams['svg.hashsalt']='reconciliation-alternatives'
    rows=list(csv.DictReader((HERE/'summary.csv').open()))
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
    fig.tight_layout();fig.savefig(HERE/'timings.png',dpi=180);fig.savefig(HERE/'timings.svg',metadata={'Date':None});plt.close(fig)
    svg=HERE/'timings.svg';svg.write_text('\n'.join(line.rstrip() for line in svg.read_text().splitlines())+'\n')

def summarise():
    from collections import defaultdict
    groups=defaultdict(list);memory={}
    for r in csv.DictReader((HERE/'raw.csv').open()):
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
    with (HERE/'summary.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,output[0].keys(),lineterminator='\n');writer.writeheader();writer.writerows(output)
    # Paired completed measurements must agree independently of timing repetition/order.
    scores={}
    for r in csv.DictReader((HERE/'raw.csv').open()):
        key=tuple(r[k] for k in ['model','rooted','tips','shape','seed','dated']);values=tuple(r[k] for k in (['cost','rootings','duplications','losses','ils'] if r['model']=='dli' else ['cost','rootings']))
        if key in scores:assert scores[key]==values,(key,scores[key],values)
        scores[key]=values
    print(f'{len(output)} timing groups, paired scores consistent',flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--summary',action='store_true');parser.add_argument('--plot',action='store_true');args=parser.parse_args()
    if args.plot:plot()
    elif args.summary:summarise()
    else:run()
