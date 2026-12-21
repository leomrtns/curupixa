#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
"""Generate common histories/moves; randomise run order; save every raw observation and command."""
import argparse, csv, datetime, hashlib, json, os, platform, random, subprocess, time, tarfile
from pathlib import Path


def history(n, rng, shape='random'):
    active=list(range(n)); children=[]
    while len(active)>1:
        if shape=='caterpillar':
            a=active.pop(); b=active.pop()
        elif shape=='balanced':
            a=active.pop(0); b=active.pop(0)
        else:
            a=active.pop(rng.randrange(len(active))); b=active.pop(rng.randrange(len(active)))
        children.extend((a,b)); active.append(n+len(children)//2-1)
    return children


def spr_chain(children,n,count,rng):
    children=children.copy(); parent=[-1]*(2*n-1)
    for i in range(n-1):
        for c in children[2*i:2*i+2]: parent[c]=n+i
    moves=[]
    for _ in range(count):
        while True:
            p,r=rng.sample(range(n),2); q=parent[p]
            if parent[q]<0 or parent[r]==q: continue
            break
        s=children[2*(q-n)+(children[2*(q-n)]==p)]
        up=parent[q]; u=parent[r]
        children[2*(up-n)+(children[2*(up-n)+1]==q)]=s; parent[s]=up
        children[2*(u-n)+(children[2*(u-n)+1]==r)]=q; parent[q]=u
        children[2*(q-n):2*(q-n)+2]=[p,r]; parent[r]=q
        moves.append((p,r))
    return children,moves


def write_hist(path,n,trees):
    with path.open('w') as f:
        f.write(f'{n} {len(trees)}\n')
        for children in trees: f.write(' '.join(map(str,children))+'\n')


def git(path):
    return subprocess.check_output(['git','-C',str(path),'rev-parse','HEAD'],text=True).strip()


def main():
    p=argparse.ArgumentParser(); p.add_argument('--build',type=Path,required=True); p.add_argument('--output',type=Path,required=True)
    p.add_argument('--biomcmc',type=Path,required=True); p.add_argument('--repetitions',type=int,default=5)
    p.add_argument('--trees',type=int,default=1000); p.add_argument('--moves',type=int,default=1000)
    p.add_argument('--pairs',type=int,default=32); p.add_argument('--sizes',type=int,nargs='+',default=[50,500])
    p.add_argument('--shapes',nargs='+',default=['random','balanced','caterpillar']); p.add_argument('--label',default='O3')
    p.add_argument('--timeout',type=float,default=20); p.add_argument('--distance-only',action='store_true'); p.add_argument('--skip-distance',action='store_true'); p.add_argument('--no-memory',action='store_true')
    a=p.parse_args(); a.build=a.build.resolve(); out=a.output.resolve(); out.mkdir(parents=True,exist_ok=True)
    inputs=out/'inputs'; inputs.mkdir(exist_ok=True); score_dir=out/'scores'; score_dir.mkdir(exist_ok=True)
    rng=random.Random(173); jobs=[]
    for n in a.sizes:
        for shape in a.shapes:
            r=random.Random(90210+n); base=history(n,r,shape)
            if not a.distance_only:
                many=[history(n,r,shape) for _ in range(a.trees)]
                many_path=inputs/f'{n}-{shape}-collection.hist'; write_hist(many_path,n,many)
                final,moves=spr_chain(base,n,a.moves,r)
                move_path=inputs/f'{n}-{shape}-moves.txt'; move_path.write_text(str(len(moves))+'\n'+''.join(f'{x} {y}\n' for x,y in moves))
                chain_path=inputs/f'{n}-{shape}-chain.hist'; write_hist(chain_path,n,[base,final])
                for case in ['create','cached','move','move_walk']:
                    jobs.append(dict(tips=n,shape=shape,pair_class='none',case=case,input=many_path if case in ['create','cached'] else chain_path,moves=move_path,passes=10))
            # Distance calculations use random shape for independence; explicit balanced/caterpillar controls are traversal workloads.
            if shape!='random' or a.skip_distance: continue
            for pair_class in ['identical','spr1','spr5','spr20','independent']:
                trees=[]
                for k in range(min(a.pairs,4) if n==500 and pair_class=='independent' else a.pairs):
                    if pair_class=='identical': trees.append(base.copy())
                    elif pair_class=='independent': trees.append(history(n,r))
                    else: trees.append(spr_chain(base,n,int(pair_class[3:]),r)[0])
                path=inputs/f'{n}-{pair_class}.hist'; write_hist(path,n,[base]+trees)
                for case in ['rf','dspr','split_dspr','reconcile']:
                    jobs.append(dict(tips=n,shape=shape,pair_class=pair_class,case=case,input=path,moves=path,passes=1 if n==500 else 3))
    run_jobs=[]
    for repetition in range(a.repetitions):
        for job in jobs:
            for library in ['biomcmc','curupixa']:
                if job['case']=='split_dspr' and library=='biomcmc': continue
                run_jobs.append((repetition,library,False,job))
    if not a.no_memory:
        for job in jobs:
            for library in ['biomcmc','curupixa']:
                if job['case']=='split_dspr' and library=='biomcmc': continue
                run_jobs.append((0,library,True,job))
    rng.shuffle(run_jobs)
    cpu=min(os.sched_getaffinity(0)); root=Path(__file__).resolve().parents[3]
    flag_paths=['CMakeFiles/biomcmc_native.dir/flags.make','curupixa/CMakeFiles/curupixa_phylogenetics.dir/flags.make','CMakeFiles/tree_pairs.dir/flags.make']
    flags={x:(a.build/x).read_text() for x in flag_paths}
    if not all('-O3' in value and '-DNDEBUG' in value for value in flags.values()):
        raise RuntimeError('Benchmark requires matching verified -O3 -DNDEBUG builds')
    with tarfile.open(out/'benchmark-source.tar.gz','w:gz') as archive:
        for path in sorted(Path(__file__).resolve().parent.iterdir()):
            if path.is_file(): archive.add(path,arcname=path.name)
    metadata=dict(compile_flags=flags,created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),curupixa_commit=git(root),biomcmc_commit=git(a.biomcmc),
                  platform=platform.platform(),cpu=cpu,cpuinfo=Path('/proc/cpuinfo').read_text(),arguments=vars(a).copy(),
                  compiler=subprocess.check_output(['cc','--version'],text=True),clock='CLOCK_MONOTONIC',memory='Separate GNU ld wrapper executable; glibc usable bytes, allocator rounding included',
                  cmake_cache=(a.build/'CMakeCache.txt').read_text())
    metadata['arguments']={k:str(v) if isinstance(v,Path) else v for k,v in metadata['arguments'].items()}
    (out/'metadata.json').write_text(json.dumps(metadata,indent=2))
    fields=['build','library','instrumented','repetition','tips','shape','pair_class','case','phase','seconds','operations','checksum','live_bytes','peak_bytes','allocations','reported_tree_bytes']
    start=time.monotonic()
    timed_out=set(); events=[]
    with (out/'raw.csv').open('w',newline='') as f, (out/'commands.jsonl').open('w') as commands:
        writer=csv.DictWriter(f,fields); writer.writeheader()
        for j,(rep,lib,instrumented,job) in enumerate(run_jobs):
            name=f'{lib}-{job["tips"]}-{job["shape"]}-{job["pair_class"]}-{job["case"]}-{rep}-{int(instrumented)}'
            command=[str(a.build/('tree_pairs_memory' if instrumented else 'tree_pairs')),lib,job['case'],str(job['input']),str(job['moves']),str(job['passes']),str(score_dir/(name+'.csv'))]
            signature=(lib,instrumented,job['tips'],job['shape'],job['pair_class'],job['case'])
            dims=dict(build=a.label,library=lib,instrumented=int(instrumented),repetition=rep,**{k:v for k,v in job.items() if k not in ['input','moves','passes']})
            if signature in timed_out:
                events.append(dims|dict(event='skipped_after_timeout',limit_seconds=a.timeout))
                continue
            try:
                result=subprocess.run(command,text=True,capture_output=True,timeout=a.timeout,preexec_fn=lambda:os.sched_setaffinity(0,{cpu}))
            except subprocess.TimeoutExpired as error:
                timed_out.add(signature)
                events.append(dims|dict(event='timeout',limit_seconds=a.timeout))
                stdout=error.stdout or b''
                if isinstance(stdout,bytes): stdout=stdout.decode()
                for line in stdout.splitlines(): writer.writerow(dict(**dims,**json.loads(line)))
                commands.write(json.dumps(dict(command=command,event='timeout',limit_seconds=a.timeout,stdout=stdout))+'\n')
                commands.flush(); f.flush(); print(f'{j+1}/{len(run_jobs)} TIMEOUT {name}',flush=True)
                continue
            commands.write(json.dumps(dict(command=command,returncode=result.returncode,stderr=result.stderr))+'\n'); commands.flush()
            if result.returncode: raise RuntimeError(f'{name}: {result.stderr}')
            dims=dict(build=a.label,library=lib,instrumented=int(instrumented),repetition=rep,**{k:v for k,v in job.items() if k not in ['input','moves','passes']})
            for line in result.stdout.splitlines(): writer.writerow(dict(**dims,**json.loads(line)))
            f.flush()
            print(f'{j+1}/{len(run_jobs)} {name} ({time.monotonic()-start:.1f}s)',flush=True)
    (out/'timeouts.json').write_text(json.dumps(events,indent=2))
    (out/'input-hashes.json').write_text(json.dumps({x.name:hashlib.sha256(x.read_bytes()).hexdigest() for x in sorted(inputs.iterdir())},indent=2))
if __name__=='__main__': main()
