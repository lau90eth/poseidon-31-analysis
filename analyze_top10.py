#!/usr/bin/env python3
import csv
import math
import os

def main():
    if not os.path.exists("top10_sweep_results.csv"):
        print("[-] top10_sweep_results.csv not found. Run sweep first.")
        return

    rows = []
    with open("top10_sweep_results.csv") as f:
        reader = csv.DictReader(f)
        for row in reader:
            rows.append(row)

    print("=" * 70)
    print("TOP 10 ANALYSIS")
    print("=" * 70)

    # Tabella per paper
    print("\n% LaTeX table:")
    print("\\begin{table}[h]")
    print("\\centering")
    print("\\caption{Experimental CICO complexity for Poseidon-31 over KoalaBear}")
    print("\\label{tab:top10}")
    print("\\begin{tabular}{cccccccccc}")
    print("\\toprule")
    print("$t$ & $R_F$ & $R_P$ & $c$ & Vars & Eqs & Solver & Time (s) & $\\dim$ & $\\text{mult}$ \\\\")
    print("\\midrule")

    for r in rows:
        if r['status'] == 'OK':
            print(f"{r['width']} & {r['rf']} & {r['rp']} & {r['cico_zeros']} & "
                  f"{r['vars']} & {r['eqs']} & {r['solver']} & {r['time_s']} & "
                  f"{r['dim']} & {r['mult']} \\\\")

    print("\\midrule")
    for r in rows:
        if r['status'] == 'TIMEOUT':
            print(f"{r['width']} & {r['rf']} & {r['rp']} & {r['cico_zeros']} & "
                  f"{r['vars']} & {r['eqs']} & {r['solver']} & $>$ {r['time_s']} & "
                  f"--- & --- \\\\")

    print("\\bottomrule")
    print("\\end{tabular}")
    print("\\end{table}")

    # Pattern analysis
    print("\n" + "=" * 70)
    print("PATTERN ANALYSIS")
    print("=" * 70)

    # Raggruppa per (width, cico_zeros) e guarda mult vs RF
    from collections import defaultdict
    by_config = defaultdict(list)
    for r in rows:
        if r['status'] == 'OK' and r['dim'] == '0':
            key = (int(r['width']), int(r['cico_zeros']), int(r['rp']))
            by_config[key].append((int(r['rf']), int(r['mult'])))

    for key, vals in sorted(by_config.items()):
        w, cz, rp = key
        print(f"\nWidth={w}, CICO={cz}, RP={rp}:")
        for rf, mult in sorted(vals):
            log3 = math.log(mult, 3) if mult > 0 else 0
            print(f"  RF={rf} -> mult={mult} (3^{log3:.1f})")

    # Complessità estrapolata
    print("\n" + "=" * 70)
    print("EXTRAPOLATION TO FULL POSEIDON-31")
    print("=" * 70)

    # Se abbiamo dati per width=16, RF=2, usali per estrapolare
    w16 = [r for r in rows if int(r['width']) == 16 and r['status'] == 'OK']
    if w16:
        for r in w16:
            print(f"Width=16, RF={r['rf']}, RP={r['rp']}: solved in {r['time_s']}s")
    else:
        w16_timeout = [r for r in rows if int(r['width']) == 16]
        if w16_timeout:
            for r in w16_timeout:
                print(f"Width=16, RF={r['rf']}, RP={r['rp']}: TIMEOUT after {r['time_s']}s")
                print(f"  -> Lower bound: > {r['time_s']}s for {r['vars']} vars / {r['eqs']} eqs")
                # Estrapolazione naive
                vars_count = int(r['vars'])
                if vars_count > 0:
                    # F4 complexity ~ n^2 * D^3, D ~ 2n+1
                    D = 2 * vars_count + 1
                    ops = vars_count**2 * D**3
                    print(f"  -> Estimated ops: ~2^{math.log2(ops):.1f}")

    print("\n[+] Analysis complete. Copy LaTeX table into your paper.")

if __name__ == "__main__":
    main()
