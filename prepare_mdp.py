#!/usr/bin/env python3
"""Write GROMACS run controls from the study's recorded settings (Python 3.10+)."""
import argparse
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def parse(text):
    options = {}
    for raw in text.splitlines():
        line = raw.partition(';')[0].strip()
        if not line:
            continue
        name, sep, value = line.partition('=')
        key = name.strip()
        if not key or not sep or key in options:
            raise ValueError(f'Unexpected or duplicate MDP option: {key!r}')
        options[key] = ' '.join(value.split())
    return options


def render(options):
    return ''.join(f'{key} = {options[key]}\n' for key in sorted(options))


def recipes():
    result = {}
    for group in json.loads((ROOT/'mdp_settings.json').read_text(encoding='utf-8')):
        opts = group['options']
        if parse(render(opts)) != opts:
            raise ValueError('Ambiguous or invalid settings')
        for name in group['files']:
            rel = Path(name)
            path = ROOT / rel
            if (rel.parts[0] not in ('conventional', 'string', 'umbrella', 'unbiased')
                    or '..' in rel.parts or path.resolve() != path or path.suffix != '.mdp'
                    or path in result):
                raise ValueError(f'Unsafe or duplicate path: {name}')
            result[path] = opts
    if len(result) != 154:
        raise ValueError(f'Expected 154 run controls, got {len(result)}')
    return result


def inspect_controls(settings):
    missing = []
    for path, opts in settings.items():
        if not path.exists():
            missing.append(path)
        elif parse(path.read_text(encoding='utf-8')) != opts:
            raise ValueError(f'Local settings differ: {path.relative_to(ROOT)}. No files overwritten.')
    return missing


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true', help='require all local controls, write nothing')
    args = parser.parse_args()
    settings = recipes()
    missing = inspect_controls(settings)
    if args.check and missing:
        raise SystemExit(f'{len(missing)} MDP files missing. Run python3 prepare_mdp.py first.')
    for path in missing:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open('x', encoding='utf-8') as stream:
            stream.write(render(settings[path]))
    if inspect_controls(settings):
        raise RuntimeError('Incomplete MDP generation')
    print(f'{len(settings)} MDP settings verified. Created {len(missing)} files, replaced none.')


if __name__ == '__main__':
    main()
