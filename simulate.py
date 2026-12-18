#!/usr/bin/env python3
"""One portable RC–LH1 calculation at a time. No scheduler or submission commands."""
import argparse
import csv
import gzip
import math
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
SPECIES = ('uq', 'uqh2')
CONVENTIONAL = ('abay', 'a3ay3', 'abolayol', 'a3olay3ol')


def rows(path):
    with path.open(encoding='utf-8') as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def select(path, **criteria):
    hits = [row for row in rows(path)
            if all(row[k] == str(v) for k, v in criteria.items())]
    if len(hits) != 1:
        raise ValueError(f'Expected a single row in {path.name} for {criteria}')
    return hits[0]


def points(path):
    return [tuple(map(float, line.split())) for line in path.read_text().splitlines()
            if line.strip() and not line.lstrip().startswith('#')]


def keep_indices(data, iteration):
    table = data/'pruning'/f'mfep_pruned_indices{iteration}.dat'
    return [int(row[0]) for row in points(table)]


def split_index(data, iteration):
    # Initial i1..i15 use QB. Propagate the label through the retained indices.
    # This reconstructs the split at intermediate stages. See METHODS.md.
    split = 15
    for step in (50, 100, 150):
        if iteration > step:
            split = sum(0 < i <= split for i in keep_indices(data, step))
    return split


def redistribute(xyz):
    lengths = [0.]
    for a, b in zip(xyz, xyz[1:]):
        lengths.append(lengths[-1] + math.dist(a, b))
    if lengths[-1] == 0:
        raise ValueError('Zero path length')
    result, j = [xyz[0]], 1
    for i in range(1, len(xyz)-1):
        target = lengths[-1]*i/(len(xyz)-1)
        while lengths[j] < target:
            j += 1
        alpha = (target-lengths[j-1])/(lengths[j]-lengths[j-1])
        result.append(tuple(a + alpha*(b-a) for a, b in zip(xyz[j-1], xyz[j])))
    return result + [xyz[-1]]


def write_new(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('x', encoding='utf-8') as out:
        out.write(text)


def update(data, work, step, archived):
    """Derive a restart map from newly simulated swarms. Never edit reference paths."""
    active = work/f'iter{step}'
    initial = points(data/'paths/mfep0.dat')
    count = len(points(data/'paths'/f'mfep{step-1}.dat')) - 2
    ends, means = {}, [initial[0]]
    for i in range(1, count+1):
        group = []
        for j in range(1, 33):
            task = active/f'i{i}'/f's{j}'
            trajectory = points(task/'COM_POSITION')
            if not trajectory or trajectory[-1][0] < 9.999 or not (task/'md.gro').is_file():
                raise ValueError(f'Incomplete swarm {task}')
            xyz = trajectory[-1][1:4]
            if len(xyz) != 3 or not all(map(math.isfinite, xyz)):
                raise ValueError(f'Bad coordinates in {task}')
            ends[i, j] = xyz
            group.append(xyz)
        means.append(tuple(sum(c)/32 for c in zip(*group)))
    means.append(initial[-1])
    clean = step in (50, 100, 150)
    ref = points(data/'paths'/f'mfep{step}.dat')
    if archived:
        path = ref
    else:
        # Re-estimate a path with the recorded point-count schedule. This is a
        # reconstruction, not an assertion about the original pruning decisions.
        path = redistribute(means)
        if clean:
            path = redistribute([path[k] for k in keep_indices(data, step)])
    if len(path) != len(ref):
        raise ValueError('Inconsistent number of retained images')
    restart = ['image\tparent_image\tswarm']
    for i, target in enumerate(path[1:-1], 1):
        pool = ends.keys() if clean else [(i, j) for j in range(1, 33)]
        ix, jx = min(pool, key=lambda k: math.dist(ends[k], target))
        restart.append(f'{i}\t{ix}\t{jx}')
    fmt = '.6f' if clean else '.3f'
    path_text = ''.join(' '.join(format(v, fmt) for v in p)+'\n' for p in path)
    # Keep the selection and center list together in a fresh directory.
    out = active/'update'
    out.mkdir()
    write_new(out/'path.dat', path_text)
    write_new(out/'next.tsv', '\n'.join(restart)+'\n')
    write_new(out/'policy.txt', ('archived' if archived else 'recomputed')+'\n')
    if step == 200:
        profiles = [points(work/f'iter{k}/update/path.dat') for k in range(160,201)]
        if any(len(a)!=len(path) for a in profiles):
            raise ValueError('Averaging requires 41 paths of equal length')
        average = [tuple(sum(col)/41 for col in zip(*group)) for group in zip(*profiles)]
        write_new(out/'mean_160_200.dat', ''.join(' '.join(map(str,p))+'\n' for p in average))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('task', choices=['conventional','smd','restraint','pre','swarm','update',
                                    'us-pre','us','extend','unbiased','observe'])
    p.add_argument('system', choices=SPECIES + CONVENTIONAL)
    p.add_argument('--work', type=Path, default=Path('work'))
    p.add_argument('--gmx', default='gmx', help='GROMACS executable on PATH or an absolute path')
    p.add_argument('--mode', choices=('plan','prepare','run'), default='plan')
    p.add_argument('--series', choices=['fftkangle','standard'])
    p.add_argument('--replica', type=int, choices=(1,2,3))
    p.add_argument('--stage', help='Stage from conventional/.../stages.tsv')
    p.add_argument('--side', choices=['qb','qy'])
    p.add_argument('--segment', type=int)
    p.add_argument('--iteration', type=int)
    p.add_argument('--image', type=int, help='Integer without i')
    p.add_argument('--member', type=int)
    p.add_argument('--window', help='Exact label from windows.tsv, including i')
    p.add_argument('--archived', action='store_true', help='update only: follow the supplied path centers')
    a = p.parse_args()
    s, task = a.system, a.task
    if (task == 'conventional') != (s in CONVENTIONAL):
        p.error('Use a conventional system with conventional, uq or uqh2 with all other tasks')
    if a.archived and task != 'update':
        p.error('--archived applies only to update')
    run = a.mode != 'plan'
    wd = a.work.resolve()
    if wd == ROOT or any(q == wd or q in wd.parents for q in
                         [ROOT/k for k in ('systems','string','umbrella','unbiased','conventional')]):
        p.error('Choose a work directory separate from the input directories')
    out = wd/s
    st = out/'string'
    src = ROOT/'systems'/s
    data = ROOT/'string'/s
    top = src/'system.top'
    i, step, rep = a.image, a.iteration, a.replica
    mdp = bias = ref = extract = rerun = None
    index = False

    def require(*names):
        for name in names:
            if getattr(a, name) is None:
                p.error(f'{task} requires --{name}')

    def asset(name):
        path = out/'system'/name
        if run:
            origin = src/(name+'.gz')
            path.parent.mkdir(parents=True, exist_ok=True)
            if not path.exists():
                with gzip.open(origin, 'rb') as f, path.open('xb') as dest:
                    shutil.copyfileobj(f, dest)
            else:
                with gzip.open(origin, 'rb') as f, path.open('rb') as dest:
                    while True:
                        chunk = f.read(1048576)
                        if dest.read(1048576) != chunk:
                            raise ValueError(f'Existing file differs from input: {path}')
                        if not chunk:
                            break
        return path

    if task == 'conventional':
        require('series','replica','stage')
        inputs = ROOT/'conventional'/s/a.series
        row = select(inputs/'stages.tsv', stage=a.stage)
        top = src/(a.series+'.top')
        parent = out/a.series/f'r{rep}'
        dest = parent/a.stage
        mdp = inputs/row['mdp']
        override = inputs/f'r{rep}'/mdp.name
        # Preserve replica-specific settings even when planning from a fresh checkout.
        sys.dont_write_bytecode = True
        from prepare_mdp import recipes
        if override.exists() or override in recipes():
            mdp = override
        start = asset('initial.gro') if row['source']=='initial' else parent/row['source']/'md.gro'
        ref = asset('initial.gro') if row['use_reference']=='1' else None
        index = row['use_index']=='1'
    elif task == 'smd':
        require('side','segment')
        if not 0 <= a.segment <= 50:
            p.error('segment must be 0..50')
        dest = st/'smd'/a.side/f'{a.segment:02d}'
        start = asset(a.side+'.gro') if a.segment==0 else dest.parent/f'{a.segment-1:02d}'/'md.gro'
        mdp = data/'smd/smd.mdp'
        bias = (data/'smd'/a.side/f'{a.segment:02d}.dat').read_text()
        index = True
    elif task == 'restraint':
        require('image')
        row = select(data/'restraint/frames.tsv', image=i)
        ori = st/'smd'/row['side']/f"{int(row['segment']):02d}"
        dest = st/'restraint'/f'i{i}'
        start = dest/'selected.gro'
        extract = [a.gmx,'trjconv','-s',ori/'md.tpr','-f',ori/'md.xtc',
                   '-dump',row['time_ps'],'-o',start]
        mdp = data/'restraint/rest.mdp'
        bias = (data/'restraint'/f'i{i}.dat').read_text()
        index = True
    elif task in ('pre','swarm','update'):
        require('iteration')
        if not 1 <= step <= 200:
            p.error('iteration must be 1..200')
        if task=='update':
            if a.mode=='prepare':
                p.error('The update is a numerical calculation. Use plan or run')
            print(f'Update {step} from {st}/iter{step} using', 'archived centers' if a.archived else 'new swarm means')
            if run:
                update(data, st, step, a.archived)
            return
        require('image')
        prev = st/f'iter{step-1}'
        center_path = data/'paths'/f'mfep{step-1}.dat'
        if step>1 and (run or (prev/'update/path.dat').is_file()):
            center_path = prev/'update/path.dat'
        centers = points(center_path)
        if not 1 <= i < len(centers)-1:
            p.error(f'Choose an internal image in 1..{len(centers)-2}')
        parent = st/f'iter{step}'/f'i{i}'
        side = 'qb' if i <= split_index(data,step) else 'qy'
        index = True
        if task=='pre':
            dest = parent/'pre'
            if step==1:
                start = st/'restraint'/f'i{i}'/'md.gro'
            elif run or (prev/'update/next.tsv').is_file():
                row = select(prev/'update/next.tsv', image=i)
                start = prev/('i'+row['parent_image'])/('s'+row['swarm'])/'md.gro'
            else:
                start = prev/'<update/next.tsv>'/'md.gro'
            mdp = data/'pre.mdp'
            center = ','.join(f'{v:.3f}' for v in centers[i])
            bias = (data/f'pre_{side}.dat.in').read_text().replace('XXX,YYY,ZZZ',center)
        else:
            require('member')
            if not 1 <= a.member <= 32:
                p.error('member must be 1..32')
            dest = parent/f's{a.member}'
            start = parent/'pre/md.gro'
            mdp = data/'swarms.mdp'
            bias = (data/f'swarms_{side}.dat').read_text()
    elif task in ('us-pre','us','extend'):
        require('replica','window')
        data = ROOT/'umbrella'/s
        row = select(data/'windows.tsv', replica=rep, window=a.window)
        parent = out/'umbrella'/f'r{rep}'/a.window
        dest = parent/task
        if task=='us-pre':
            link = row['start']
            start = asset(link+'.gro') if link in ('qb','qy') else st/'iter200'/link/'md.gro'
            mdp = data/'pre.mdp'
            name = 'pre'
        else:
            if row['use_for_fes']!='1':
                p.error('This window supplies only the pre-equilibrated state for unbiased MD')
            name = 'sample' if task=='us' else 'extension'
            mdp = data/'us.mdp'
            start = parent/('us-pre' if task=='us' else 'us')/'md.gro'
        bias = (data/row[name]).read_text()
    else:
        require('replica','image')
        data = ROOT/'unbiased'/s
        row = select(data/'starts.tsv', replica=rep, image=f'i{i}')
        parent = out/'unbiased'/f'r{rep}'/f'i{i}'
        dest = parent/task
        start = out/'umbrella'/('r'+row['pre_replica'])/f'i{i}'/'us-pre/md.gro'
        mdp = data/'prod.mdp'
        if task=='observe':
            rerun = parent/'unbiased/md.xtc'
            bias = (data/row['observe']).read_text()

    def invoke(cmd, stdin=None):
        print(shlex.join(map(str,cmd)))
        if run:
            subprocess.run(list(map(str,cmd)),cwd=dest,check=True,text=True,input=stdin)

    print('Working directory',dest)
    if run:
        if not shutil.which(a.gmx):
            raise ValueError(f'GROMACS executable unavailable: {a.gmx}')
        required = [mdp, top] + ([extract[3],extract[5]] if extract else [start])
        if rerun:
            required.append(rerun)
        for f in required:
            if not f.is_file():
                raise FileNotFoundError(f'Missing prerequisite: {f}')
        dest.mkdir(parents=True, exist_ok=False)
        if bias is not None:
            write_new(dest/'plumed.dat',bias)
            shutil.copyfile(src/'reference.pdb',dest/'reference.pdb')
    if extract:
        invoke(extract,'0\n')
    cmd = [a.gmx,'grompp','-f',mdp,'-c',start,'-p',top,'-o','md.tpr','-po','processed.mdp']
    if ref:
        cmd += ['-r',ref]
    if index:
        cmd += ['-n',asset('index.ndx')]
    if task=='conventional' and a.stage=='min' and s in ('abolayol','a3olay3ol'):
        print('Original UQH2 minimization allows the known 1.490 nm POPC exclusion warning.')
        cmd += ['-maxwarn','1']
    invoke(cmd)
    if a.mode=='prepare':
        return
    run_cmd = [a.gmx,'mdrun','-deffnm','md']
    if bias is not None:
        run_cmd += ['-plumed','plumed.dat']
    if rerun:
        run_cmd += ['-rerun',rerun]
    invoke(run_cmd)


if __name__=='__main__':
    try:
        main()
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        sys.exit(str(exc))
