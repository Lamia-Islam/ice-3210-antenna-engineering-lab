"""ICE-3210 style lab: antenna parameters, dipole and loop patterns, linear arrays, Friis link budget, microstrip patch design."""
import os, math, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
OUT = os.path.join(os.path.dirname(__file__), "..", "results"); lines = []
def say(s=""): print(s); lines.append(s)
c = 3e8; eta = 120 * math.pi
th = np.linspace(1e-6, np.pi - 1e-6, 4001)
def directivity(U, theta=th):
    Prad = 2 * np.pi * np.trapz(U * np.sin(theta), theta); return 4 * np.pi * U.max() / Prad
def hpbw(U, theta=th):
    Un = U / U.max(); i = Un.argmax(); l = i
    while l > 0 and Un[l] > .5: l -= 1
    r = i
    while r < len(Un) - 1 and Un[r] > .5: r += 1
    return np.degrees(theta[r] - theta[l])

say("== Dipoles ==")
Uh = np.sin(th) ** 2; Ul = (np.cos(np.pi / 2 * np.cos(th)) / np.sin(th)) ** 2
say("Hertzian dipole: D = %.3f (theory 1.5 = 1.76 dBi), HPBW = %.1f deg (theory 90)" % (directivity(Uh), hpbw(Uh)))
Dl = directivity(Ul); say("Half-wave dipole: D = %.3f = %.2f dBi (theory 1.64 = 2.15 dBi), HPBW = %.1f deg (theory 78)" % (Dl, 10 * math.log10(Dl), hpbw(Ul)))
Rr = 73.1; say("Half-wave dipole radiation resistance about %.1f ohm; at 100 MHz its length is %.2f m" % (Rr, c / 100e6 / 2))

say("\n== Small loop ==")
Ulp = np.sin(th) ** 2; say("Small loop has the same pattern as a Hertzian dipole: D = %.3f" % directivity(Ulp))

say("\n== Uniform linear arrays (isotropic elements, spacing d, N elements) ==")
def af(N, d_lambda, beta=0, theta=th):
    psi = 2 * np.pi * d_lambda * np.cos(theta) + beta; num = np.sin(N * psi / 2); den = np.sin(psi / 2); return np.where(np.abs(den) < 1e-9, N, num / den)
for N in (2, 4, 8):
    U = af(N, .5) ** 2; say("N = %d, d = 0.5 lambda broadside: D = %.2f (about N = %d), HPBW = %.1f deg (about 102/N = %.1f)" % (N, directivity(U), N, hpbw(U), 102 / N))
U = af(8, .5, beta=-np.pi * math.cos(math.radians(60))) ** 2; say("N = 8 steered to 60 deg (progressive phase beta = %.1f deg): main beam found at %.1f deg" % (np.degrees(-np.pi * math.cos(math.radians(60))), np.degrees(th[U.argmax()])))
U = af(8, 1.0) ** 2; Un = U / U.max(); idx = [i for i in range(len(Un)) if Un[i] > .9 and Un[i] >= Un[max(i - 1, 0)] and Un[i] >= Un[min(i + 1, len(Un) - 1)]]; peaks = sorted(set(int(round(np.degrees(th[i]) / 5) * 5) for i in idx)); say("N = 8, d = 1.0 lambda gives grating lobes: full-strength lobes at %s deg (broadside plus endfire)" % peaks)
Ub = af(8, .5) ** 2; Ub = Ub / Ub.max()
ps = [i for i in range(1, len(Ub) - 1) if Ub[i] > Ub[i - 1] and Ub[i] > Ub[i + 1] and Ub[i] < .5]; say("N = 8 broadside: first side lobe level %.1f dB (theory about -12.8 dB)" % (10 * math.log10(max(Ub[ps]))))
Ud = af(8, .5) ** 2 * Ul; say("Pattern multiplication: 8 half-wave dipoles at 0.5 lambda: D = %.1f = %.1f dBi" % (directivity(Ud), 10 * math.log10(directivity(Ud))))

say("\n== Friis transmission and link budget ==")
def fspl(d, f): return 20 * math.log10(4 * math.pi * d * f / c)
Pt, Gt, Gr, f, d = 1.0, 10 ** (12 / 10), 10 ** (6 / 10), 2.4e9, 1000; Pr = Pt * Gt * Gr * (c / f / (4 * math.pi * d)) ** 2
say("2.4 GHz, 1 km, Pt = 1 W, Gt = 12 dBi, Gr = 6 dBi: free-space loss %.1f dB, received power %.2e W = %.1f dBm" % (fspl(d, f), Pr, 10 * math.log10(Pr * 1000)))
say("Check: Pr(dBm) = Pt(dBm) + Gt + Gr - FSPL = %.1f dBm" % (30 + 12 + 6 - fspl(d, f)))
say("Effective aperture of a 12 dBi antenna at 2.4 GHz: %.4f m^2" % (Gt * (c / f) ** 2 / (4 * math.pi)))

say("\n== Rectangular microstrip patch design (transmission-line model) ==")
def patch(f, er, h):
    W = c / (2 * f) * math.sqrt(2 / (er + 1)); ee = (er + 1) / 2 + (er - 1) / 2 * (1 + 12 * h / W) ** -.5
    dL = .412 * h * ((ee + .3) * (W / h + .264)) / ((ee - .258) * (W / h + .8)); L = c / (2 * f * math.sqrt(ee)) - 2 * dL; return W, L, ee
for f in (2.4e9, 5.8e9): W, L, ee = patch(f, 4.4, 1.6e-3); say("f = %.1f GHz, FR-4 (er 4.4, h 1.6 mm): W = %.2f mm, L = %.2f mm, effective er = %.3f" % (f / 1e9, W * 1e3, L * 1e3, ee))
Wp, Lp, ee = patch(2.4e9, 4.4, 1.6e-3); back = c / (2 * (Lp + 2 * .412 * 1.6e-3 * ((ee + .3) * (Wp / 1.6e-3 + .264)) / ((ee - .258) * (Wp / 1.6e-3 + .8))) * math.sqrt(ee)); say("Consistency check (inverts the same design equations): resonant frequency from the designed length = %.3f GHz" % (back / 1e9))

fig = plt.figure(figsize=(15, 8))
for k, (nm, U) in enumerate([("Hertzian dipole", Uh), ("half-wave dipole", Ul), ("8-element array, broadside", af(8, .5) ** 2), ("8-element array, steered 60 deg", af(8, .5, -np.pi * math.cos(math.radians(60))) ** 2), ("8 elements, d = 1.0 lambda", af(8, 1.0) ** 2)]):
    ax = fig.add_subplot(2, 3, k + 1, projection="polar"); db = 10 * np.log10(np.maximum(U / U.max(), 1e-4)); ax.plot(np.r_[th, -th[::-1]], np.r_[db, db[::-1]] + 40, "k"); ax.set_ylim(0, 40); ax.set_yticks([0, 10, 20, 30, 40]); ax.set_yticklabels(["-40", "-30", "-20", "-10", "0 dB"], fontsize=6); ax.set_theta_zero_location("N"); ax.set_title(nm, fontsize=10, pad=14)
ax = fig.add_subplot(2, 3, 6); dd = np.logspace(1, 4, 100); ax.semilogx(dd, [30 + 12 + 6 - fspl(x, 2.4e9) for x in dd], "k"); ax.set_xlabel("distance (m)"); ax.set_ylabel("received power (dBm)"); ax.set_title("Friis link, 2.4 GHz"); ax.grid(alpha=.4, which="both")
plt.tight_layout(); plt.savefig(os.path.join(OUT, "antenna_lab.png"), dpi=110)
open(os.path.join(OUT, "antenna_output.txt"), "w").write("\n".join(lines) + "\n")
