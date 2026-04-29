import sympy as sp
import hashlib

P = 2**31 - 2**24 + 1
SEED = b"poseidon_koalabear_v1"
ALPHA = 3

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

def build_cico(width, rf, rp, rc, mds, cz):
    n_free = width - cz
    x = sp.symbols('x0:%d' % n_free)
    y = sp.symbols('y0:%d' % n_free)
    state = list(x) + [0] * cz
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

    cico_eqs = [sp.expand(state[i]) for i in range(width - cz, width)]
    out_eqs = [sp.expand(y[i] - state[i]) for i in range(n_free)]
    total_eqs = equations + cico_eqs + out_eqs
    all_vars = list(x) + intermediates + list(y)
    return total_eqs, all_vars

# width=8, RF=2, RP=0, CICO=2
width, rf, rp, cz = 8, 2, 0, 2
rc = generate_rc(width, rf, rp, SEED)
mds = generate_mds(width)
eqs, vars_all = build_cico(width, rf, rp, rc, mds, cz)

print(f"width={width}, RF={rf}, RP={rp}, CICO={cz}")
print(f"vars={len(vars_all)}, eqs={len(eqs)}")

degs = []
for eq in eqs:
    try:
        degs.append(sp.Poly(eq).total_degree())
    except:
        pass
print(f"deg_max={max(degs) if degs else 0}")

def sanitize_eq(eq):
    try:
        poly = sp.Poly(eq, domain=sp.GF(P))
        return str(poly.as_expr()).replace('**', '^')
    except Exception:
        return str(eq).replace('**', '^')

with open("width8_rf2.msolve", 'w') as f:
    f.write(f"{P}\n")
    f.write(f"{len(vars_all)} {len(eqs)}\n")
    for eq in eqs:
        f.write(sanitize_eq(eq) + ",\n")
print("Exported to width8_rf2.msolve")
