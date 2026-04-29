#!/usr/bin/env python3
"""
Poseidon-31 Prize Scaffold v5 — FINAL
======================================
CICO symbolic modeling + Singular/msolve export + automated sweep.
Author: Lau90 | Date: 2026-04-27
"""
import sympy as sp
import hashlib
import time
import random
import csv
import os
import re
import subprocess
from datetime import datetime
from tqdm import tqdm

# ==================== PARAMETRI ====================
P = 2**31 - 2**24 + 1          # KoalaBear prime
SEED = b"poseidon_koalabear_v1"
ALPHA = 3

# Standard Poseidon-31
WIDTH = 16
FULL_ROUNDS = 8
PARTIAL_ROUNDS = 22

# Esperimenti simbolici (modifica qui per scalare)
SYM_WIDTH = 4
SYM_RF = 2
SYM_RP = 0
CICO_ZEROS = 2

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
    M = []
    for i in range(width):
        row = []
        for j in range(width):
            denom = pow(xs[i] + ys[j], -1, P)
            row.append(denom)
        M.append(row)
    return M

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

def poseidon_perm(inputs, width, rf, rp, rc, mds):
    state = [mod_p(x) for x in inputs]
    rc_idx = 0
    half = rf // 2
    for _ in range(half):
        for i in range(width): state[i] = mod_p(state[i] + rc[rc_idx]); rc_idx += 1
        for i in range(width): state[i] = pow(int(state[i]), ALPHA, P)
        state = mds_mul(mds, state)
    for _ in range(rp):
        for i in range(width): state[i] = mod_p(state[i] + rc[rc_idx]); rc_idx += 1
        state[0] = pow(int(state[0]), ALPHA, P)
        state = mds_mul(mds, state)
    for _ in range(half):
        for i in range(width): state[i] = mod_p(state[i] + rc[rc_idx]); rc_idx += 1
        for i in range(width): state[i] = pow(int(state[i]), ALPHA, P)
        state = mds_mul(mds, state)
    return state

# ==================== SIMBOLICO ====================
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
        mixed = mds_mul(mds, tmp, symbolic=True)
        state = add_round(mixed, 'f', r)
        rc_idx += width

    for r in range(rp):
        tmp = [state[i] + rc[rc_idx + i] for i in range(width)]
        tmp[0] = tmp[0]**ALPHA
        mixed = mds_mul(mds, tmp, symbolic=True)
        state = add_round(mixed, 'p', r)
        rc_idx += width

    for r in range(half, rf):
        tmp = [state[i] + rc[rc_idx + i] for i in range(width)]
        tmp = [v**ALPHA for v in tmp]
        mixed = mds_mul(mds, tmp, symbolic=True)
        state = add_round(mixed, 'f', r)
        rc_idx += width

    cico_eqs = [sp.expand(state[i]) for i in range(width - cico_zeros, width)]
    out_eqs = [sp.expand(y[i] - state[i]) for i in range(n_free)]
    total_eqs = equations + cico_eqs + out_eqs
    all_vars = list(x) + intermediates + list(y)
    return total_eqs, all_vars, x, y, state, equations, cico_eqs, out_eqs

def verify_model_correctness(round_eqs, width, rf, rp, rc, mds, cico_zeros):
    """Verifica usando input CICO-compliant (ultimi cico_zeros = 0)."""
    n_free = width - cico_zeros
    rand_in = [random.randint(0, P-1) for _ in range(n_free)] + [0] * cico_zeros
    state = list(rand_in)
    rc_idx = 0
    half = rf // 2
    subs = {}
    x = sp.symbols('x0:%d' % n_free)
    for i in range(n_free):
        subs[x[i]] = rand_in[i]

    def set_int(prefix, ridx, vals):
        for i in range(width):
            v = sp.symbols(f'{prefix}{ridx}_{i}')
            subs[v] = int(vals[i]) % P

    for r in range(half):
        for i in range(width): state[i] = mod_p(state[i] + rc[rc_idx + i])
        for i in range(width): state[i] = pow(int(state[i]), ALPHA, P)
        state = mds_mul(mds, state)
        set_int('f', r, state)
        rc_idx += width
    for r in range(rp):
        for i in range(width): state[i] = mod_p(state[i] + rc[rc_idx + i])
        state[0] = pow(int(state[0]), ALPHA, P)
        state = mds_mul(mds, state)
        set_int('p', r, state)
        rc_idx += width
    for r in range(half, rf):
        for i in range(width): state[i] = mod_p(state[i] + rc[rc_idx + i])
        for i in range(width): state[i] = pow(int(state[i]), ALPHA, P)
        state = mds_mul(mds, state)
        set_int('f', r, state)
        rc_idx += width

    errors = 0
    for eq in round_eqs:
        val = sp.sympify(eq).subs(subs)
        try:
            rem = int(val) % P
        except Exception:
            rem = 1
        if rem != 0:
            errors += 1
    return errors == 0, errors

# ==================== EXPORT ====================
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
        f.write(";\n")
        f.write("option(redSB);\n")
        f.write("ideal G = std(I);\n")
        f.write('"dim=" + string(dim(G));\n')
        f.write('"mult=" + string(mult(G));\n')
        f.write("quit;\n")

def export_msolve(eqs, vars_list, filename):
    with open(filename, 'w') as f:
        f.write(f"{P}\n")
        f.write(f"{len(vars_list)} {len(eqs)}\n")
        for eq in eqs:
            f.write(sanitize_eq(eq) + ",\n")

# ==================== SINGULAR RUNNER ====================
def run_singular(filename, timeout=300):
    t0 = time.time()
    try:
        proc = subprocess.run(
            f"Singular < {filename}",
            shell=True, capture_output=True, text=True, timeout=timeout
        )
    except subprocess.TimeoutExpired:
        return {'status': 'TIMEOUT', 'dim': None, 'mult': None, 'time': timeout, 'stdout': '', 'stderr': ''}
    except Exception as e:
        return {'status': f'ERROR: {e}', 'dim': None, 'mult': None, 'time': time.time()-t0, 'stdout': '', 'stderr': str(e)}

    elapsed = time.time() - t0
    out = proc.stdout
    dim = None
    mult = None
    m = re.search(r'dim=(\d+)', out)
    if m: dim = int(m.group(1))
    m = re.search(r'mult=(\d+)', out)
    if m: mult = int(m.group(1))
    status = 'OK' if dim is not None else 'PARSE_FAIL'
    return {'status': status, 'dim': dim, 'mult': mult, 'time': elapsed, 'stdout': out[-500:], 'stderr': proc.stderr[-200:]}

# ==================== SWEEP ====================
def sweep_experiments():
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
        eqs, vars_all, *_ = build_cico_system(width, rf, rp, rc, mds, cz)
        gen_time = time.time() - t_gen
        degs = []
        for eq in eqs:
            try: degs.append(sp.Poly(eq).total_degree())
            except: pass
        deg_max = max(degs) if degs else 0
        print(f"[+] Generated {len(eqs)} eqs / {len(vars_all)} vars in {gen_time:.2f}s | max_deg={deg_max}")
        fname = f"cico_w{width}_rf{rf}.sing"
        export_singular(eqs, vars_all, fname)
        res = run_singular(fname, timeout)
        print(f"[+] Singular: {res['status']} | time={res['time']:.2f}s | dim={res['dim']} | mult={res['mult']}")
        with open(csv_file, 'a', newline='') as f:
            writer = csv.writer(f)
            writer.writerow([width, rf, rp, cz, len(vars_all), len(eqs), deg_max,
                             res['status'], f"{res['time']:.2f}", res['dim'], res['mult'], ''])
    print(f"\n[+] Sweep complete. Results in {csv_file}")

# ==================== MAIN ====================
if __name__ == "__main__":
    import sys
    if len(sys.argv) > 1 and sys.argv[1] == '--sweep':
        sweep_experiments()
        sys.exit(0)

    print("=" * 70)
    print("POSEIDON-31 PRIZE SCAFFOLD v5 — FINAL")
    print("=" * 70)

    rc_sym = generate_rc(SYM_WIDTH, SYM_RF, SYM_RP, SEED)
    mds_sym = generate_mds(SYM_WIDTH)

    total_eqs, all_vars, x_vars, y_vars, final_state, round_eqs, cico_eqs, out_eqs = build_cico_system(
        SYM_WIDTH, SYM_RF, SYM_RP, rc_sym, mds_sym, CICO_ZEROS
    )

    print(f"[+] Config    : width={SYM_WIDTH}, RF={SYM_RF}, RP={SYM_RP}, CICO={CICO_ZEROS}")
    print(f"[+] Equations : {len(total_eqs)} (round={len(round_eqs)}, cico={len(cico_eqs)}, out={len(out_eqs)})")
    print(f"[+] Variables : {len(all_vars)} (in={len(x_vars)}, out={len(y_vars)}, interm={len(all_vars)-len(x_vars)-len(y_vars)})")

    t1 = time.time()
    ok, err_count = verify_model_correctness(round_eqs, SYM_WIDTH, SYM_RF, SYM_RP, rc_sym, mds_sym, CICO_ZEROS)
    print(f"[+] Verify    : {'PASS' if ok else 'FAIL'} ({err_count} errors) ({time.time()-t1:.3f}s)")

    degs = []
    for eq in total_eqs:
        try: degs.append(sp.Poly(eq).total_degree())
        except: pass
    if degs:
        print(f"[+] Degrees   : min={min(degs)}, max={max(degs)}, avg={sum(degs)/len(degs):.1f}")

    export_singular(total_eqs, all_vars, "cico_reduced.sing")
    export_msolve(total_eqs, all_vars, "cico_reduced.msolve")
    print("[+] Exported  : cico_reduced.sing / .msolve")

    print("\n[+] Running Singular...")
    res, err, elapsed = None, None, 0
    try:
        res = run_singular("cico_reduced.sing", timeout=60)
        elapsed = res['time']
        print(f"[+] Singular  : {elapsed:.2f}s")
        print(f"[+] dim       : {res['dim']}")
        print(f"[+] mult      : {res['mult']}")
        if res['dim'] == 0 and res['mult'] is not None:
            print(f"[+] Result    : {res['mult']} isolated solution(s) (CICO preimage found!)")
        elif res['dim'] == -1:
            print(f"[+] Result    : no solutions (inconsistent system)")
        else:
            print(f"[+] Result    : positive-dimensional variety (dim={res['dim']})")
    except Exception as e:
        print(f"[-] Error     : {e}")

    print("\n[+] Done.")
    print("[+] Run 'python3 poseidon_prize_v5.py --sweep' for full parameter sweep.")
