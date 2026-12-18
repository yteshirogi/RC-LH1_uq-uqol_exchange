#!/usr/bin/env python3
"""Offline integrity and scientific wiring checks. Requires only Python 3.10+."""
import argparse
import gzip
import hashlib
import math
from pathlib import Path
import re
import sys

sys.dont_write_bytecode = True
from prepare_mdp import inspect_controls, recipes
from simulate import ROOT, SPECIES, CONVENTIONAL, keep_indices, points, redistribute, rows, split_index


def check(condition, message):
    if not condition:
        raise ValueError(message)


def numbers(value):
    return tuple(map(float, value.split(',')))


def get(text, pattern):
    return re.search(pattern, text, re.M).group(1).strip()


def plumed(data, path):
    text = (data/path).read_text()
    check('REFERENCE=reference.pdb' in text, path)
    center = numbers(get(text, r'^refpos: FIXEDATOM AT=(.+)$'))
    label = get(text, r'^(Q[BY])com:')
    k = numbers(get(text, r'^\s*KAPPA=(.+)$'))
    return center, label, k


CONTROLS = recipes()


def time_ps(path):
    cfg = CONTROLS[path]
    return float(cfg['dt'])*int(cfg['nsteps'])


def system_inventory(exact):
    inventory = rows(ROOT/'system_files.tsv')
    check(len({row['path'] for row in inventory}) == len(inventory) == 487, 'System inventory')
    for row in inventory:
        path = ROOT / row['path']
        check((ROOT/'systems') in path.resolve().parents and path.is_file(),
              f"Missing local input: {row['path']}. See README.md for acquisition and assembly.")
        if exact:
            digest = hashlib.sha256()
            with path.open('rb') as stream:
                for chunk in iter(lambda: stream.read(524288), b''):
                    digest.update(chunk)
            check(digest.hexdigest() == row['sha256'], f"Reference checksum differs: {row['path']}")
    print('All 487 system files found.' + (' Reference hashes matched.' if exact else ''))


def manifest():
    files = (ROOT/'SHA256SUMS').read_text().splitlines()
    for line in files:
        sha, name = line.split('  ', 1)
        p = ROOT/name
        check(p.is_file() and not p.is_symlink() and ROOT in p.resolve().parents, name)
        check(hashlib.sha256(p.read_bytes()).hexdigest() == sha, name)
    print(f'Checksums matched for {len(files)} files')


def topology(s):
    base = ROOT/'systems'/s
    seen = set()
    todo = list(base.glob('*.top'))
    check(len(todo)==(1 if s in SPECIES else 2), s)
    while todo:
        f = todo.pop()
        if f in seen:
            continue
        seen.add(f)
        check(f.is_file() and base in f.resolve().parents, f)
        for dep in re.findall(rb'^\s*#\s*include\s+["<]([^">]+)', f.read_bytes(), re.M):
            q = f.parent/dep.decode()
            todo.append(q if q.is_file() else base/dep.decode())
    check((base/'index.ndx.gz').is_file(), base)
    counts = []
    for name in (['qb','qy'] if s in SPECIES else ['initial']):
        with gzip.open(base/(name+'.gro.gz'),'rb') as stream:
            next(stream)
            count = int(next(stream))
            check(count>0 and sum(1 for _ in stream)==count+1, name)
            counts.append(count)
    check(len(set(counts))==1,s)
    print(s,counts[0],'atoms,',len(seen),'topology files')


def conventional(s):
    for series in ('standard','fftkangle'):
        d = ROOT/'conventional'/s/series
        order = rows(d/'stages.tsv')
        prev = 'initial'
        for row in order:
            check(row['source']==prev and (d/row['mdp']) in CONTROLS, row)
            prev = row['stage']
        check(prev=='md10' and sum(row['mdp']=='production.mdp' for row in order)==10, d)
        check(time_ps(d/'production.mdp')==50000, d)


def pathway(sp):
    d = ROOT/'string'/sp
    paths = [points(d/'paths'/f'mfep{i}.dat') for i in range(201)]
    ref = points(d/'mfep_last40.dat')
    for k in (50,100,150):
        raw = points(d/'pruning'/f'mfep_raw{k}.dat')
        pruned = [raw[j] for j in keep_indices(d,k)]
        check(pruned==points(d/'pruning'/f'mfep_pruned{k}.dat'), (sp,k))
        check(len(pruned)==len(paths[k]), (sp,k))
        diff = max(math.dist(a,b) for a,b in zip(redistribute(pruned),paths[k]))
        check(diff<1e-6, (sp,k,diff))
    for k, path in enumerate(paths):
        count = (34,26,23,22,22) if sp=='uq' else (34,31,30,30,30)
        check(len(path)==count[k//50],(sp,k))
    check(len(ref)==(22 if sp=='uq' else 30),sp)
    mean = [tuple(sum(v)/41 for v in zip(*group)) for group in zip(*paths[160:201])]
    check(max(math.dist(a,b) for a,b in zip(ref,mean))<1e-12, sp)
    check(split_index(d,200)==(12 if sp=='uq' else 13), sp)
    mapping = rows(d/'restraint/frames.tsv')
    check(len(mapping)==32 and {int(row['image']) for row in mapping}==set(range(1,33)), sp)
    for row in mapping:
        i = int(row['image'])
        xyz, side, _ = plumed(d, f'restraint/i{i}.dat')
        check(xyz==paths[0][i] and side.lower()==row['side'],row)
        check(0<=int(row['segment'])<=50 and 0<=float(row['time_ps'])<=1000,row)
    for side in ['qb','qy']:
        for seg in range(51):
            check((d/f'smd/{side}/{seg:02d}.dat').is_file(),(side,seg))
    for name,ps in [('smd/smd',1000),('restraint/rest',10000),('pre',30),('swarms',10)]:
        check(time_ps(d/(name+'.mdp'))==ps,name)
    u = ROOT/'umbrella'/sp
    check(time_ps(u/'pre.mdp')==250 and time_ps(u/'us.mdp')==5000, sp)
    windows = rows(u/'windows.tsv')
    bykey = {(int(row['replica']),row['window']):row for row in windows}
    check(len(bykey)==len(windows)==(114 if sp=='uq' else 105),sp)
    for r in (1,2,3):
        count = sum(row['replica']==str(r) and row['use_for_fes']=='1' for row in windows)
        check(count==(37 if sp=='uq' else 35), (sp,r))
        for i,expected in enumerate(ref):
            center = plumed(u,bykey[r,'i'+str(i)]['pre'])[0]
            check(math.dist(expected,center)<1e-10,(sp,r,i))
    for row in windows:
        source = row['start']
        if source not in ('qb','qy'):
            match = re.fullmatch(r'i(\d+)/s(\d+)',source)
            check(match and 0<int(match[1])<len(ref)-1 and 1<=int(match[2])<=32,source)
        center, label, _ = plumed(u,row['pre'])
        check(center==tuple(float(row[f'center_{c}_nm']) for c in 'xyz') and label==row['group'],row)
        if row['use_for_fes']=='1':
            expected = (center,label,(float(row['kappa_kJ_mol_nm2']),)*3)
            check(plumed(u,row['sample'])==plumed(u,row['extension'])==expected,row)
        else:
            check(sp=='uq' and row['window']=='i1',row)
    tr = ROOT/'unbiased'/sp
    check(time_ps(tr/'prod.mdp')==50000,sp)
    starts = rows(tr/'starts.tsv')
    check(len(starts)==len(ref)*3==len({(r['replica'],r['image']) for r in starts}),sp)
    for row in starts:
        r, i = int(row['replica']), int(row['image'][1:])
        origin = int(row['pre_replica'])
        expected = 2 if sp=='uqh2' and r==3 and i>=13 else r
        check(r in (1,2,3) and 0<=i<len(ref) and origin==expected,row)
        obs = (tr/row['observe']).read_text()
        check(get(obs,r'^(Q[BY])com:')==bykey[origin,row['image']]['group'],row)
    print(sp, '201 paths,',len(windows),'preparations,',len(starts),'unbiased starts')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--with-systems', action='store_true', help='also check local inputs and topology includes')
    parser.add_argument('--exact', action='store_true', help='also require original bytes for all 487 system files')
    args = parser.parse_args()
    manifest()
    missing = inspect_controls(CONTROLS)
    tested = {ROOT/row['mdp'] for row in rows(ROOT/'validation/grompp.tsv')}
    check(tested == set(CONTROLS), 'Run controls differ from historical test coverage')
    print(f'{len(CONTROLS)} MDP recipes, {len(CONTROLS)-len(missing)} local MDP files checked')
    if args.with_systems or args.exact:
        check(not missing, 'Generate the local MDP files first with python3 prepare_mdp.py')
        system_inventory(args.exact)
        for system in CONVENTIONAL+SPECIES:
            topology(system)
    else:
        print('Local systems skipped. Use --with-systems after obtaining them.')
    for s in CONVENTIONAL:
        conventional(s)
    for s in SPECIES:
        pathway(s)
    print('Input checks complete. No simulation was run.')


if __name__=='__main__':
    try:
        main()
    except (OSError, ValueError, KeyError) as exc:
        sys.exit(str(exc))
