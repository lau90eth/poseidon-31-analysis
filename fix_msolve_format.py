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

def export_msolve_correct(eqs, vars_list, filename):
    """
    Formato msolve ufficiale:
    - Riga 1: variabili separate da virgola
    - Riga 2: caratteristica del campo
    - Righe successive: polinomi, separati da virgola (ultimo senza virgola)
    """
    # Ordina variabili per nome
    var_names = [str(v) for v in vars_list]
    
    def sanitize_for_msolve(expr):
        # msolve usa ^ per esponenti, * per moltiplicazione
        # Riduci mod P prima
        try:
            poly = sp.Poly(expr, domain=sp.GF(P))
            s = str(poly.as_expr())
        except Exception:
            s = str(expr)
        # Sostituisci ** con ^
        s = s.replace('**', '^')
        # Sympy usa spesso x0*x1 invece di x0*x1, msolve accetta entrambi
        # Assicurati che non ci siano spazi strani
        s = s.replace(' ', '')
        return s
    
    with open(filename, 'w') as f:
        # Riga 1: variabili
        f.write(','.join(var_names) + '\n')
        # Riga 2: caratteristica
        f.write(f'{P}\n')
        # Polinomi
        for i, eq in enumerate(eqs):
            s = sanitize_for_msolve(eq)
            if i < len(eqs) - 1:
                f.write(s + ',\n')
            else:
                f.write(s + '\n')

# === TEST width=4, RF=2 (caso piccolo, istantaneo) ===
width, rf, rp, cz = 4, 2, 0, 2
rc = generate_rc(width, rf, rp, SEED)
mds = generate_mds(width)
eqs, vars_all = build_cico(width, rf, rp, rc, mds, cz)

print(f"Test: width={width}, vars={len(vars_all)}, eqs={len(eqs)}")
export_msolve_correct(eqs, vars_all, "test_correct.msolve")

# Verifica formato
with open("test_correct.msolve") as f:
    lines = f.readlines()
print("First 3 lines:")
for i, line in enumerate(lines[:3]):
    print(f"  {i+1}: {line.strip()[:100]}...")
print(f"Total lines: {len(lines)}")

# === TEST width=8, RF=2 ===
width, rf, rp, cz = 8, 2, 0, 2
rc = generate_rc(width, rf, rp, SEED)
mds = generate_mds(width)
eqs, vars_all = build_cico(width, rf, rp, rc, mds, cz)
export_msolve_correct(eqs, vars_all, "width8_correct.msolve")
print(f"width=8: vars={len(vars_all)}, eqs={len(eqs)} -> width8_correct.msolve")

# === TEST width=16, RF=2 ===
width, rf, rp, cz = 16, 2, 0, 2
rc = generate_rc(width, rf, rp, SEED)
mds = generate_mds(width)
eqs, vars_all = build_cico(width, rf, rp, rc, mds, cz)
export_msolve_correct(eqs, vars_all, "width16_correct.msolve")
print(f"width=16: vars={len(vars_all)}, eqs={len(eqs)} -> width16_correct.msolve")
