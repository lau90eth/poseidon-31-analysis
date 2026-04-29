#!/usr/bin/env python3
"""
Sweep sistematico: genera CICO per parametri crescenti, risolve con Singular,
logga tempo/memoria in CSV. Questo CSV è il cuore del tuo paper.
"""
import sys
import os
import csv
import time
import re
import subprocess
import sympy as sp
import hashlib

P = 2**31 - 2**24 + 1
SEED = b"poseidon_koalabear_v1"
ALPHA = 3

# Matrice esperimenti: (width, rf, rp, cico_zeros, timeout_s)
experiments = [
    (3, 1, 0, 1, 30),
    (3, 2, 0, 1, 60),
    (4, 2, 0, 2, 60),
    (4, 3, 0, 2, 120),
    (5, 2, 0, 2, 120),
    (5, 3, 0, 2, 300),
    (6, 2, 0, 2, 300),
    (6, 3, 0, 2, 600),
    (8, 2, 0, 2, 600),
    (8, 2, 0, 4, 600),
    (16, 2, 0, 2, 1200),
    (16, 2, 0, 8, 1200),
]

def generate_rc(width, rf, rp, seed):
    total = width * (rf + rp)
    return [int(hashlib.sha256(seed + i.to_bytes(4, 'big')).hexdigest(), 16) % P for i in range(total)]

def generate_mds(width):
    xs = list(range(1, width + 1))
    ys = list(range(width + 1, 2 * width + 1))
    return [[pow(xs[i] + ys[j], -1, P) for j in range(width)] for i in range(width)]

def mds_mul(M, v, symbolic=False):
    n = len(M)
    out = []
    for i in range(n):
        val = sum(M[i][j] * v[j] for j in range(n))
        if not symbolic:
            val = int(val) % P
        else:
            val = sp.expand(val)
        out.append(val)
    return out

def build_system(width, rf, rp, rc, mds, cz):
    n_free = width - cz
    x = sp.symbols('x0:%d' % n_free)
    y = sp.symbols('y0:%d' % n_free)
    state = list(x) + [0] * cz
    eqs = []
    interm = []
    rc_idx = 0
    half = rf // 2

    def add_round(expr, pref, rid):
        nv = sp.symbols(f'{pref}{rid}_0:{width}')
        interm.extend(nv)
        for i in range(width):
            eqs.append(sp.expand(expr[i] - nv[i]))
        return list(nv)

    for r in range(half):
        tmp = [state[i] + rc[rc_idx + i] for i in range(width)]
        tmp = [v**ALPHA for v in tmp]
        state = add_round(mds_mul(mds, tmp, True), 'f', r)
        rc_idx += width
    for r in range(rp):
        tmp = [state[i] + rc[rc_idx + i] for i in range(width)]
        tmp[0] = tmp[0]**ALPHA
        state = add_round(mds_mul(mds, tmp, True), 'p', r)
        rc_idx += width
    for r in range(half, rf):
        tmp = [state[i] + rc[rc_idx + i] for i in range(width)]
        tmp = [v**ALPHA for v in tmp]
        state = add_round(mds_mul(mds, tmp, True), 'f', r)
        rc_idx += width

    cico = [sp.expand(state[i]) for i in range(width - cz, width)]
    out = [sp.expand(y[i] - state[i]) for i in range(n_free)]
    total = eqs + cico + out
    all_vars = list(x) + interm + list(y)
    return total, all_vars

def sanitize_eq(eq):
    try:
        poly = sp.Poly(eq, domain=sp.GF(P))
        return str(poly.as_expr()).replace('**', '^')
    except Exception:
        return str(eq).replace('**', '^')

def export_singular(eqs, vars_list, filename):
    var_str = ','.join(str(v) for v in vars_list)
    with open(filename, 'w') as f:
        f.write(f"ring r = {P}, ({var_str}), dp;\n")
        f.write("ideal I = ")
        f.write(',\n'.join(sanitize_eq(e) for e in eqs))
        f.write(";\noption(redSB);\nideal G = std(I);\n")
        f.write('"dim=" + string(dim(G));\n')
        f.write('"mult=" + string(mult(G));\n')
        f.write("quit;\n")

def run_singular(filename, timeout):
    t0 = time.time()
    try:
        # Usa shell=True per redirezione < file
        proc = subprocess.run(
            f"Singular < {filename}",
            shell=True, capture_output=True, text=True, timeout=timeout
        )
    except subprocess.TimeoutExpired:
        return {'status': 'TIMEOUT', 'dim': None, 'mult': None, 'time': timeout}
    except Exception as e:
        return {'status': f'ERROR: {e}', 'dim': None, 'mult': None, 'time': time.time()-t0}

    elapsed = time.time() - t0
    out = proc.stdout
    dim = None
    mult = None
    m = re.search(r'dim=(\d+)', out)
    if m: dim = int(m.group(1))
    m = re.search(r'mult=(\d+)', out)
    if m: mult = int(m.group(1))

    status = 'OK' if dim is not None else 'PARSE_FAIL'
    return {'status': status, 'dim': dim, 'mult': mult, 'time': elapsed, 'stdout': out[-500:]}

def main():
    csv_file = "sweep_results.csv"
    with open(csv_file, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['width','rf','rp','cico_zeros','vars','eqs','deg_max','status','time_s','dim','mult','notes'])

    for width, rf, rp, cz, timeout in experiments:
        print(f"\n{'='*60}")
        print(f"EXPERIMENT: width={width}, RF={rf}, RP={rp}, CICO={cz}, timeout={timeout}s")
        print(f"{'='*60}")

        rc = generate_rc(width, rf, rp, SEED)
        mds = generate_mds(width)

        t_gen = time.time()
        eqs, vars_all = build_system(width, rf, rp, rc, mds, cz)
        gen_time = time.time() - t_gen

        degs = []
        for eq in eqs:
            try:
                degs.append(sp.Poly(eq).total_degree())
            except Exception:
                pass
        deg_max = max(degs) if degs else 0

        print(f"[+] Generated {len(eqs)} eqs / {len(vars_all)} vars in {gen_time:.2f}s | max_deg={deg_max}")

        fname = f"cico_w{width}_rf{rf}.sing"
        export_singular(eqs, vars_all, fname)

        res = run_singular(fname, timeout)
        print(f"[+] Singular: {res['status']} | time={res['time']:.2f}s | dim={res['dim']} | mult={res['mult']}")

        with open(csv_file, 'a', newline='') as f:
            writer = csv.writer(f)
            writer.writerow([
                width, rf, rp, cz, len(vars_all), len(eqs), deg_max,
                res['status'], f"{res['time']:.2f}", res['dim'], res['mult'], ''
            ])

    print(f"\n[+] Sweep complete. Results in {csv_file}")
    print("[+] Generate table with: column -s, -t sweep_results.csv")

if __name__ == "__main__":
    main()
