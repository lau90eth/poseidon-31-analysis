import sympy as sp
import hashlib
import re

P = 2**31 - 2**24 + 1
SEED = b"poseidon_koalabear_v1"
ALPHA = 3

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

    cico_eqs = [sp.expand(state[i]) for i in range(width - cz, width)]
    out_eqs = [sp.expand(y[i] - state[i]) for i in range(n_free)]
    total_eqs = equations + cico_eqs + out_eqs
    all_vars = list(x) + intermediates + list(y)
    return total_eqs, all_vars

def sanitize_eq(eq):
    try:
        poly = sp.Poly(eq, domain=sp.GF(P))
        s = str(poly.as_expr())
    except Exception:
        s = str(eq)
    s = s.replace('**', '^')
    def fix_neg(m):
        n = int(m.group())
        if n < 0:
            return str(n % P)
        return str(n)
    s = re.sub(r'(?<![a-zA-Z_0-9^])-?\d+(?![a-zA-Z_0-9])', fix_neg, s)
    return s

width, rf, rp, cz = 8, 2, 0, 2
rc = generate_rc(width, rf, rp, SEED)
mds = generate_mds(width)
eqs, vars_all = build_cico(width, rf, rp, rc, mds, cz)

var_str = ','.join(str(v) for v in vars_all)
with open("width8_final.sing", 'w') as f:
    f.write(f"ring r = {P}, ({var_str}), dp;\n")
    f.write("ideal I = ")
    f.write(',\n'.join(sanitize_eq(e) for e in eqs))
    f.write(";\n")
    f.write("option(redSB);\n")
    f.write("ideal G = slimgb(I);\n")
    f.write('"dim=" + string(dim(G));\n')
    f.write('"mult=" + string(mult(G));\n')
    f.write("quit;\n")

print(f"[+] Generated: width8_final.sing")
print(f"[+] vars={len(vars_all)}, eqs={len(eqs)}")
