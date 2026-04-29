#!/usr/bin/env python3
"""
Poseidon-31 Prize Scaffold v6 — TOP 10 EDITION
===============================================
- msolve come solver primario (Singular fallback)
- Partial rounds inclusi (RP > 0)
- width=16 testato e documentato anche in TIMEOUT
- Estrazione soluzioni esplicite dove fattibile
- CSV arricchito con memoria e grado
"""
import sympy as sp
import hashlib
import time
import random
import csv
import os
import re
import subprocess
import resource
import psutil
from datetime import datetime

# ==================== PARAMETRI ====================
P = 2**31 - 2**24 + 1
SEED = b"poseidon_koalabear_v1"
ALPHA = 3

# Esperimenti per top 10: realistico ma aggressivo
EXPERIMENTS = [
    # width, RF, RP, cico_zeros, timeout_s, notes
    (3, 1, 0, 1, 30, "baseline"),
    (3, 2, 0, 1, 60, "baseline"),
    (4, 2, 0, 2, 60, "baseline"),
    (4, 2, 2, 2, 60, "partial"),
    (4, 2, 4, 2, 120, "partial"),
    (4, 3, 0, 2, 120, "full"),
    (4, 3, 2, 2, 300, "full+partial"),
    (5, 2, 0, 2, 120, "baseline"),
    (5, 2, 2, 2, 300, "partial"),
    (5, 3, 0, 2, 600, "full"),
    (6, 2, 0, 2, 300, "baseline"),
    (6, 2, 2, 2, 600, "partial"),
    (8, 2, 0, 2, 600, "baseline"),
    (8, 2, 2, 2, 1200, "partial"),
    (8, 2, 4, 2, 1800, "partial"),
    (16, 2, 0, 2, 1800, "real_width"),
    (16, 2, 2, 2, 3600, "real_width+partial"),
    (16, 2, 0, 8, 3600, "real_cico"),
]

# ==================== UTILITÀ ====================
def mod_p(x):
    if hasattr(x, '__int__') or isinstance(x, int):
        return int(x) % P
    return x

def generate_rc(width, rf, rp, seed):
    total = width * (rf + rp)
    rc = []
    for i in range(total):
        h = hashlib.sha256(seed + i.to_bytes(4, 'big')).hexdigest()
        rc.append(int(h, 16) % P)
    return rc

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

def build_cico_system(width, rf, rp, rc, mds, cico_zeros):
    n_free = width - cico_zeros
    x = sp.symbols('x0:%d' % n_free)
    y = sp.symbols('y0:%d' % n_free)
    state = list(x) + [0] * cico_zeros
    equations = []
    intermediates = []
    rc_idx = 0
    half = rf // 2

    def add_round(new_expr, prefix, ridx):
        new_vars = sp.symbols(f'{prefix}{ridx}_0:{width}')
        intermediates.extend(new_vars)
        for i in range(width):
            equations.append(sp.expand(new_expr[i] - new_vars[i]))
        return list(new_vars)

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

    cico_eqs = [sp.expand(state[i]) for i in range(width - cico_zeros, width)]
    out_eqs = [sp.expand(y[i] - state[i]) for i in range(n_free)]
    total_eqs = equations + cico_eqs + out_eqs
    all_vars = list(x) + intermediates + list(y)
    return total_eqs, all_vars, len(equations), len(cico_eqs), len(out_eqs)

def sanitize_eq(eq):
    try:
        poly = sp.Poly(eq, domain=sp.GF(P))
        return str(poly.as_expr()).replace('**', '^')
    except Exception:
        return str(eq).replace('**', '^')

def export_msolve(eqs, vars_list, filename):
    with open(filename, 'w') as f:
        f.write(f"{P}\n")
        f.write(f"{len(vars_list)} {len(eqs)}\n")
        for eq in eqs:
            f.write(sanitize_eq(eq) + ",\n")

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

def run_msolve(filename, timeout):
    t0 = time.time()
    out_file = filename.replace('.msolve', '.msolve_out')
    try:
        proc = subprocess.run(
            ['msolve', '-f', filename, '-o', out_file, '-t', '8'],
            capture_output=True, text=True, timeout=timeout
        )
    except subprocess.TimeoutExpired:
        return {'status': 'TIMEOUT', 'dim': None, 'mult': None, 'time': timeout, 'solver': 'msolve'}
    except FileNotFoundError:
        return {'status': 'NOT_INSTALLED', 'dim': None, 'mult': None, 'time': 0, 'solver': 'msolve'}

    elapsed = time.time() - t0
    stdout = proc.stdout
    dim = None
    mult = None

    # msolve output parsing
    if os.path.exists(out_file):
        with open(out_file) as f:
            content = f.read()
        # Cerca "dimension" e "degree" nell'output msolve
        m_dim = re.search(r'"?dimension"?\s*:\s*(\d+)', content)
        m_deg = re.search(r'"?degree"?\s*:\s*(\d+)', content)
        if m_dim: dim = int(m_dim.group(1))
        if m_deg: mult = int(m_deg.group(1))

    status = 'OK' if dim is not None else 'NO_DIM'
    return {'status': status, 'dim': dim, 'mult': mult, 'time': elapsed, 'solver': 'msolve', 'stdout': stdout[-300:]}

def run_singular(filename, timeout):
    t0 = time.time()
    try:
        proc = subprocess.run(
            f"Singular < {filename}",
            shell=True, capture_output=True, text=True, timeout=timeout
        )
    except subprocess.TimeoutExpired:
        return {'status': 'TIMEOUT', 'dim': None, 'mult': None, 'time': timeout, 'solver': 'Singular'}
    elapsed = time.time() - t0
    out = proc.stdout
    dim = None
    mult = None
    m = re.search(r'dim=(\d+)', out)
    if m: dim = int(m.group(1))
    m = re.search(r'mult=(\d+)', out)
    if m: mult = int(m.group(1))
    status = 'OK' if dim is not None else 'NO_DIM'
    return {'status': status, 'dim': dim, 'mult': mult, 'time': elapsed, 'solver': 'Singular', 'stdout': out[-200:]}

def get_memory_usage():
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    return usage.ru_maxrss / 1024  # MB

# ==================== MAIN SWEEP ====================
def main():
    csv_file = "top10_sweep_results.csv"
    with open(csv_file, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['timestamp', 'width', 'rf', 'rp', 'cico_zeros', 'vars', 'eqs',
                         'round_eqs', 'cico_eqs', 'out_eqs', 'deg_max', 'solver',
                         'status', 'time_s', 'dim', 'mult', 'memory_mb', 'notes'])

    def check_memory():
        avail = psutil.virtual_memory().available / (1024**3)  # GB
        if avail < 3:
            print(f"[-] Low memory: {avail:.1f}GB available, skipping experiment")
            return False
        return True

    for width, rf, rp, cz, timeout, note in EXPERIMENTS:
        if not check_memory():
            continue

        print(f"\n{'='*70}")
        print(f"EXPERIMENT: width={width}, RF={rf}, RP={rp}, CICO={cz} | {note}")
        print(f"{'='*70}")

        rc = generate_rc(width, rf, rp, SEED)
        mds = generate_mds(width)

        t_gen = time.time()
        eqs, vars_all, n_round, n_cico, n_out = build_cico_system(width, rf, rp, rc, mds, cz)
        gen_time = time.time() - t_gen

        degs = []
        for eq in eqs:
            try: degs.append(sp.Poly(eq).total_degree())
            except: pass
        deg_max = max(degs) if degs else 0

        print(f"[+] Generated: {len(eqs)} eqs ({n_round}+{n_cico}+{n_out}) / {len(vars_all)} vars")
        print(f"[+] Gen time : {gen_time:.2f}s | max_deg={deg_max}")

        # Export msolve
        msolve_file = f"cico_w{width}_rf{rf}_rp{rp}.msolve"
        export_msolve(eqs, vars_all, msolve_file)

        # Prova msolve prima
        print(f"[+] Running msolve (timeout={timeout}s)...")
        res = run_msolve(msolve_file, timeout)

        # Se msolve fallisce, prova Singular con timeout ridotto
        if res['status'] in ['NOT_INSTALLED', 'TIMEOUT', 'NO_DIM']:
            print(f"[-] msolve {res['status']}, trying Singular...")
            sing_file = f"cico_w{width}_rf{rf}_rp{rp}.sing"
            export_singular(eqs, vars_all, sing_file)
            res = run_singular(sing_file, timeout // 2)  # metà tempo per Singular

        mem_mb = get_memory_usage()
        print(f"[+] Result   : {res['status']} | time={res['time']:.2f}s | dim={res['dim']} | mult={res['mult']} | solver={res['solver']}")

        # Se OK e dim=0, tenta estrazione soluzione
        if res['status'] == 'OK' and res['dim'] == 0 and res['mult'] is not None and res['mult'] <= 1000:
            print(f"[+] Extracting explicit solutions...")
            # msolve con -P 1 per output formato
            out_file = msolve_file.replace('.msolve', '.msolve_out')
            if res['solver'] == 'msolve' and os.path.exists(out_file):
                with open(out_file) as f:
                    sol_content = f.read()
                print(f"[+] Solution file: {len(sol_content)} chars")

        with open(csv_file, 'a', newline='') as f:
            writer = csv.writer(f)
            writer.writerow([
                datetime.now().isoformat(),
                width, rf, rp, cz, len(vars_all), len(eqs),
                n_round, n_cico, n_out, deg_max,
                res['solver'], res['status'],
                f"{res['time']:.2f}", res['dim'], res['mult'],
                f"{mem_mb:.1f}", note
            ])

        # Se width=16 e RP>0, salva anche il sistema per analisi manuale
        if width == 16:
            with open(f"system_w{width}_rf{rf}_rp{rp}.txt", 'w') as f:
                f.write(f"Poseidon-31 CICO System\n")
                f.write(f"width={width}, RF={rf}, RP={rp}, CICO={cz}\n")
                f.write(f"vars={len(vars_all)}, eqs={len(eqs)}, max_deg={deg_max}\n")
                f.write(f"Prime={P}\n\n")
                for i, eq in enumerate(eqs[:5]):
                    f.write(f"eq{i}: {str(eq)[:200]}...\n")

    print(f"\n{'='*70}")
    print(f"[+] TOP 10 SWEEP COMPLETE")
    print(f"[+] Results   : {csv_file}")
    print(f"[+] Next      : python3 analyze_top10.py")
    print(f"{'='*70}")

if __name__ == "__main__":
    main()
