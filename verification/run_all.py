#!/usr/bin/env python3
"""Exact finite scientific checks and basic reader-navigation checks."""
from pathlib import Path
import re
import subprocess
import sys
from urllib.parse import unquote

ROOT = Path(__file__).resolve().parents[1]

def main():
    output = subprocess.check_output([sys.executable, str(ROOT/'verification/verify_singleton_metadata.py')], text=True)
    expected = (ROOT/'verification/expected.txt').read_text()
    if output != expected:
        raise AssertionError("Finite-field output differs from reference")
    print(output, end='')
    for name in ('verify_singleton_sister.py', 'certify_binary_flag_optimum.py', 'verify_global_flag_bound.py',
                 'certify_decagon_optimum.py', 'certify_weak_bounds.py'):
        subprocess.run([sys.executable, str(ROOT/'verification'/name)], check=True)
    pages = sorted(ROOT.rglob('*.md')) + [ROOT/'llms.txt']
    count = 0
    for p in pages:
        s = p.read_text()
        for target in re.findall(r'\]\(([^\s)]+)\)', s):
            if target.startswith(('http://','https://','mailto:','#')):
                continue
            target = unquote(target.split('#',1)[0])
            if target and not (p.parent / target).exists():
                raise AssertionError(f"Broken link: {p.relative_to(ROOT)} -> {target}")
            count += 1
    milestone = ROOT/'learning/MILESTONES.md'
    ids = re.findall(r'^\|\s*(M\d\d)\s*\|', milestone.read_text(), flags=re.M)
    if ids != [f'M{i:02d}' for i in range(1,31)]:
        raise AssertionError(f"Expected precisely M01–M30 in order, found {ids}")
    print(f"Navigation: {len(pages)} reader pages, {count} checked links; 30 milestones.")
    print("All checks passed.")

if __name__ == '__main__':
    main()
