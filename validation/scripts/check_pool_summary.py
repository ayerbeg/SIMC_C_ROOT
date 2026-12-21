#!/usr/bin/env python3
"""check_pool_summary.py - self-test of simc_compare --pool-a (task RT2.C1).

usage: check_pool_summary.py POOLED.summary.json MEMBER1.hist MEMBER2.hist ...

Recomputes the pooled run-level numbers from the members' Fortran .hist files (validation/README.md, --pool-a):
Ntried, Ncontribute, Ngen summed; wtcontr and normfac averaged with weights Ntried; AVERAGE.sigcc with weights nevent;
genvol, luminosity, CENTRAL.sigcc equal to the first member. Exit 0 if the pooled summary written by simc_compare
(runA.summary.json) agrees to 1e-12 relative, 1 otherwise.
"""
import json
import re
import sys


def hist(path):
    v = {}
    lum = []
    for line in open(path):
        m = re.match(r'\s*(Ngen \(request\)|Ntried|Ncontribute)\s*=\s*(-?\d+)', line)
        if m:
            v[m.group(1).split()[0]] = int(m.group(2))
        m = re.match(r'\s*(MeV: wtcontr|AVERAGE\.sigcc|CENTRAL\.sigcc|genvol|normfac)\s*=\s*([-+0-9.Ee]+)', line)
        if m:
            v[m.group(1)] = float(m.group(2))
        m = re.match(r'\s*luminosity\s*=\s*([-+0-9.Ee]+)', line)
        if m:
            lum.append(float(m.group(1)))
    v['lum_ub'] = lum[0]
    return v


def main():
    pooled = json.load(open(sys.argv[1]))
    ms = [hist(p) for p in sys.argv[2:]]
    N = sum(m['Ntried'] for m in ms)
    nev = sum(abs(m['Ngen']) for m in ms)
    want = {
        ('counters', 'ntried'): N,
        ('counters', 'ncontribute'): sum(m['Ncontribute'] for m in ms),
        ('counters', 'ngen'): sum(m['Ngen'] for m in ms),
        ('normalization', 'wtcontr'): sum(m['MeV: wtcontr'] * m['Ntried'] for m in ms) / N,
        ('normalization', 'normfac'): sum(m['normfac'] * m['Ntried'] for m in ms) / N,
        ('normalization', 'sigcc_average'): sum(m['AVERAGE.sigcc'] * abs(m['Ngen']) for m in ms) / nev,
        ('normalization', 'sigcc_central'): ms[0]['CENTRAL.sigcc'],
        ('normalization', 'genvol'): ms[0]['genvol'],
        ('normalization', 'luminosity_ub'): ms[0]['lum_ub'],
        ('run', 'pool_size'): len(ms),
    }
    bad = 0
    for (sec, key), w in want.items():
        got = pooled.get(sec, {}).get(key)
        ok = got is not None and abs(got - w) <= 1e-12 * max(abs(w), 1e-300)
        print(f"{sec}.{key:15s} pooled {got!r:>24} expected {w!r:>24} {'ok' if ok else 'MISMATCH'}")
        bad += not ok
    # the pooled normfac is the normfac of the pooled run, lumi*genvol*sum(nevent)/sum(Ntried) (print precision 1e-5)
    nf_def = ms[0]['lum_ub'] * ms[0]['genvol'] * nev / N
    got = pooled.get('normalization', {}).get('normfac')
    ok = got is not None and abs(got - nf_def) <= 1e-5 * nf_def
    print(f"normfac vs lumi*genvol*nevent/Ntried {got!r} {nf_def!r} {'ok' if ok else 'MISMATCH'}")
    bad += not ok
    nfiles = len(pooled.get('tree', {}).get('pool_files', []))
    print(f"tree.pool_files: {nfiles} (expected {len(ms) - 1})")
    bad += nfiles != len(ms) - 1
    print("POOL SUMMARY:", "PASS" if bad == 0 else "FAIL")
    return 0 if bad == 0 else 1


if __name__ == '__main__':
    sys.exit(main())
