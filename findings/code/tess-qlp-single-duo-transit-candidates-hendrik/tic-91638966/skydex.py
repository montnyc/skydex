"""Skydex-Abgleich (Repo macrogrants/skydex, findings/*.md auf main + allen PR-Köpfen).

build(repo) -> Liste dict(src, id, ra, dec, ids:str)
match(entries, tic, gaia, ra, dec, r=60") -> Treffer
"""
import re, subprocess, os
import numpy as np


def _parse(txt):
    ra = re.search(r'^\s*ra_deg:\s*([-\d.eE+]+)', txt, re.M)
    de = re.search(r'^\s*dec_deg:\s*([-\d.eE+]+)', txt, re.M)
    fid = re.search(r'^id:\s*(\S+)', txt, re.M)
    try:
        ra = float(ra.group(1)) if ra else None
        de = float(de.group(1)) if de else None
    except ValueError:
        ra = de = None
    tics = set(int(x) for x in re.findall(r'TIC[\s_-]*(\d{5,10})', txt, re.I))
    gaias = set(int(x) for x in re.findall(r'(?:Gaia[^\d\n]{0,12})(\d{15,20})', txt, re.I))
    return dict(id=fid.group(1) if fid else None, ra=ra, dec=de, tics=tics, gaias=gaias)


def build(repo):
    out = []
    refs = ['HEAD'] + subprocess.run(['git', '-C', repo, 'for-each-ref', '--format=%(refname)', 'refs/remotes/pr'],
                                     capture_output=True, text=True).stdout.split()
    seen = set()
    for ref in refs:
        ls = subprocess.run(['git', '-C', repo, 'ls-tree', '-r', '--name-only', ref, 'findings/'],
                            capture_output=True, text=True).stdout.split('\n')
        for f in ls:
            if not f.endswith('.md'):
                continue
            blob = subprocess.run(['git', '-C', repo, 'rev-parse', f'{ref}:{f}'], capture_output=True, text=True).stdout.strip()
            if blob in seen:
                continue
            seen.add(blob)
            txt = subprocess.run(['git', '-C', repo, 'cat-file', '-p', blob], capture_output=True, text=True).stdout
            e = _parse(txt)
            e['src'] = f'{ref.replace("refs/remotes/", "")}:{f}'
            out.append(e)
    return out


def match(entries, tic, gaia, ra, dec, r=60.0):
    hits = []
    for e in entries:
        why = []
        if tic in e['tics']:
            why.append('TIC')
        if gaia and gaia in e['gaias']:
            why.append('Gaia')
        if e['ra'] is not None and e['dec'] is not None:
            d = np.degrees(np.arccos(np.clip(np.sin(np.radians(dec)) * np.sin(np.radians(e['dec'])) +
                                             np.cos(np.radians(dec)) * np.cos(np.radians(e['dec'])) *
                                             np.cos(np.radians(e['ra'] - ra)), -1, 1))) * 3600
            if d < r:
                why.append(f'Position {d:.0f}"')
        if why:
            hits.append(dict(src=e['src'], id=e['id'], why=why))
    return hits
