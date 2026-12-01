#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ECC Studio - Standard ECC (ElGamal pada Kurva Eliptik) + Step-by-Step Trace
---------------------------------------------------------------------------

Skema   : ECC ElGamal
  Kunci publik  Q  = d.G
  Enkripsi      C1 = k.G ,  C2 = M + k.Q
  Dekripsi      M  = C2 - d.C1
Kurva   : y^2 = x^3 + ax + b (mod p)
Encoding teks -> titik : metode Koblitz (x = m*K + j)
"""
import secrets
BASE = {"hex": True}


def fi(x):
    """Format bilangan sesuai basis tampilan yang dipilih."""
    return "%x" % x if BASE["hex"] else str(x)


def parse_num(t):
    """Baca bilangan sesuai basis tampilan; awalan 0x selalu dianggap hex."""
    t = t.strip().replace("_", "")
    if t.lower().startswith("0x"):
        return int(t, 16)
    return int(t, 16 if BASE["hex"] else 10)


# ----------------------------------------------------------------------------
# Inti matematika (tanpa GUI)
# ----------------------------------------------------------------------------

def inv_mod(a, m):
    """Invers modular lewat Extended Euclid (ditulis sendiri)."""
    a %= m
    if a == 0:
        raise ZeroDivisionError("Tidak ada invers modular untuk 0")
    r0, r1 = m, a
    t0, t1 = 0, 1
    while r1 != 0:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        t0, t1 = t1, t0 - q * t1
    if r0 != 1:
        raise ZeroDivisionError("Bilangan tidak relatif prima dengan modulus")
    return t0 % m


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def sqrt_mod(a, p):
    """Akar kuadrat modular (Tonelli-Shanks). Mengembalikan None bila bukan QR."""
    a %= p
    if a == 0:
        return 0
    if legendre(a, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while legendre(z, p) != -1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r


def fmt_pt(P):
    return "O (titik tak hingga)" if P is None else "(%s, %s)" % (fi(P[0]), fi(P[1]))


class Curve:
    def __init__(self, p, a, b, G, n=None):
        self.p, self.a, self.b, self.G, self.n = p, a % p, b % p, G, n

    # ---- validasi -------------------------------------------------------
    def check(self):
        p = self.p
        if p < 5 or p % 2 == 0:
            raise ValueError("p harus bilangan ganjil > 3 (idealnya prima)")
        if (4 * pow(self.a, 3, p) + 27 * self.b * self.b) % p == 0:
            raise ValueError("Kurva singular: 4a^3 + 27b^2 = 0 (mod p)")
        if not self.on_curve(self.G):
            raise ValueError("Titik basis G tidak berada pada kurva")

    def on_curve(self, P):
        if P is None:
            return True
        x, y = P
        return (y * y - (x ** 3 + self.a * x + self.b)) % self.p == 0

    # ---- operasi titik --------------------------------------------------
    def neg(self, P):
        return None if P is None else (P[0], (-P[1]) % self.p)

    def add(self, P, Q, log=None):
        p = self.p
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2 and (y1 + y2) % p == 0:
            if log:
                log("      P + (-P) = O  (titik tak hingga)")
            return None
        if P == Q:
            num = (3 * x1 * x1 + self.a) % p
            den = (2 * y1) % p
            lam = num * inv_mod(den, p) % p
            if log:
                log("      [Doubling] lambda = (3x1^2 + a)/(2y1) mod p")
                log("        lambda = %s" % fi(lam))
        else:
            num = (y2 - y1) % p
            den = (x2 - x1) % p
            lam = num * inv_mod(den, p) % p
            if log:
                log("      [Addition] lambda = (y2-y1)/(x2-x1) mod p")
                log("        lambda = %s" % fi(lam))
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        if log:
            log("        x3 = lambda^2 - x1 - x2 = %s" % fi(x3))
            log("        y3 = lambda(x1 - x3) - y1 = %s" % fi(y3))
        return (x3, y3)

    def mul(self, k, P, log=None, detail=True, label="k.P"):
        """Perkalian skalar double-and-add (kiri ke kanan) + trace."""
        if k < 0:
            return self.mul(-k, self.neg(P), log, detail, label)
        if k == 0 or P is None:
            return None
        bits = bin(k)[2:]
        if log:
            log("    %s: k = %s, %d bit" % (label, fi(k), len(bits)))
            log("    Biner k = %s" % bits)
        R = None
        for i, bit in enumerate(bits):
            if i == 0:
                R = P
                if log:
                    log("    bit[%d]=%s : R = P = %s" % (i, bit, fmt_pt(R)))
                continue
            R = self.add(R, R, log if detail else None)
            if log:
                log("    bit[%d]=%s : R = 2R = %s" % (i, bit, fmt_pt(R)))
            if bit == "1":
                R = self.add(R, P, log if detail else None)
                if log:
                    log("             R = R + P = %s" % fmt_pt(R))
        return R

    # ---- Koblitz --------------------------------------------------------
    def rhs(self, x):
        return (x ** 3 + self.a * x + self.b) % self.p

    def encode(self, m, K, log=None):
        if (m + 1) * K >= self.p:
            raise ValueError("(m+1)*K harus < p. Kecilkan K atau pakai kurva lebih besar "
                             "(mode Teks butuh kurva besar, mis. secp256k1)")
        for j in range(K):
            x = m * K + j
            r = self.rhs(x)
            y = sqrt_mod(r, self.p)
            if log:
                log("    j=%d: x = m*K + j = %d, x^3+ax+b = %s -> %s" %
                    (j, x, fi(r), "bukan QR" if y is None else "QR, y = %s" % fi(y)))
            if y is not None:
                return (x, min(y, self.p - y))
        raise ValueError("Gagal meng-encode m=%d (naikkan K)" % m)

    @staticmethod
    def decode(P, K):
        return P[0] // K


# ----------------------------------------------------------------------------
# Skema ECC ElGamal
# ----------------------------------------------------------------------------

def rand_scalar(curve):
    top = curve.n if curve.n else curve.p
    return secrets.randbelow(top - 1) + 1     # CSPRNG sistem (diizinkan)


def ecc_encrypt_point(curve, Q, M, k, log=None, detail=True):
    if log:
        log("  -- Hitung C1 = k.G")
    C1 = curve.mul(k, curve.G, log, detail, "k.G")
    if log:
        log("  C1 = %s" % fmt_pt(C1))
        log("  -- Hitung S = k.Q (rahasia bersama)")
    S = curve.mul(k, Q, log, detail, "k.Q")
    if log:
        log("  S  = %s" % fmt_pt(S))
        log("  -- Hitung C2 = M + S")
    C2 = curve.add(M, S, log if detail else None)
    if log:
        log("  C2 = %s" % fmt_pt(C2))
    return C1, C2


def ecc_decrypt_point(curve, d, C1, C2, log=None, detail=True):
    if log:
        log("  -- Hitung S = d.C1")
    S = curve.mul(d, C1, log, detail, "d.C1")
    if log:
        log("  S  = %s" % fmt_pt(S))
        log("  -- Hitung -S = (x, -y mod p)")
    nS = curve.neg(S)
    if log:
        log("  -S = %s" % fmt_pt(nS))
        log("  -- Hitung M = C2 + (-S)")
    M = curve.add(C2, nS, log if detail else None)
    if log:
        log("  M  = %s" % fmt_pt(M))
    return M


def encrypt_text(curve, Q, text, K, k_fixed, log, detail):
    data = text.encode("utf-8")
    lines = []
    for i, byte in enumerate(data):
        verbose = (i == 0)
        lg = log if verbose else None
        if log:
            log("")
            log("=== Blok %d / %d : byte = %d (0x%02x)%s ===" %
                (i + 1, len(data), byte, byte,
                 "" if verbose else "  [trace diringkas]"))
        if lg:
            lg("  -- Encode m -> titik M (Koblitz, K=%d)" % K)
        M = curve.encode(byte, K, lg)
        if lg:
            lg("  M  = %s" % fmt_pt(M))
        k = k_fixed if k_fixed else rand_scalar(curve)
        if lg:
            lg("  k  = %s" % fi(k))
        C1, C2 = ecc_encrypt_point(curve, Q, M, k, lg, detail)
        if C1 is None or C2 is None:
            raise ValueError("Hasil titik tak hingga; ganti nilai k")
        if log and not verbose:
            log("  M=%s  C1=%s  C2=%s" % (fmt_pt(M), fmt_pt(C1), fmt_pt(C2)))
        lines.append(",".join(fi(t) for t in (C1[0], C1[1], C2[0], C2[1])))
    return "\n".join(lines)


def decrypt_text(curve, d, cipher, K, log, detail):
    out = bytearray()
    rows = [r.strip() for r in cipher.strip().splitlines() if r.strip()]
    for i, row in enumerate(rows):
        verbose = (i == 0)
        lg = log if verbose else None
        parts = row.split(",")
        if len(parts) != 4:
            raise ValueError("Format cipherteks baris %d salah (butuh x1,y1,x2,y2)" % (i + 1))
        x1, y1, x2, y2 = [parse_num(v) for v in parts]
        C1, C2 = (x1, y1), (x2, y2)
        if not (curve.on_curve(C1) and curve.on_curve(C2)):
            raise ValueError("Titik pada baris %d tidak berada pada kurva "
                             "(cek basis Hex/Desimal & kurva)" % (i + 1))
        if log:
            log("")
            log("=== Blok %d / %d%s ===" % (i + 1, len(rows), "" if verbose else "  [trace diringkas]"))
            if lg:
                lg("  C1 = %s" % fmt_pt(C1))
                lg("  C2 = %s" % fmt_pt(C2))
        M = ecc_decrypt_point(curve, d, C1, C2, lg, detail)
        if M is None:
            raise ValueError("Hasil dekripsi titik tak hingga; kunci salah?")
        m = Curve.decode(M, K)
        if lg:
            lg("  -- Decode m = floor(x / K) = floor(%d / %d) = %d" % (M[0], K, m))
        elif log:
            log("  M=%s -> m=%d" % (fmt_pt(M), m))
        if not 0 <= m <= 255:
            raise ValueError("Hasil dekripsi di luar rentang byte; kunci/K salah?")
        out.append(m)
    return bytes(out).decode("utf-8", errors="replace")


# ----------------------------------------------------------------------------
# Preset kurva
# ----------------------------------------------------------------------------
PRESETS = {
    "Contoh  y²=x³+2x+2 mod 17  (G=(5,1), n=19)": dict(
        p="17", a="2", b="2", gx="5", gy="1", n="19", K="1", d="7", k="3"),
    "Custom ": dict(p="", a="", b="", gx="", gy="", n="", K="20", d="", k=""),
}

# Kurva standar: hanya untuk uji mandiri (bukan preset di GUI)
TEST_CURVES = {
    "secp256k1": dict(
        p="0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F",
        a="0", b="7",
        gx="0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798",
        gy="0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8",
        n="0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141"),
    "NIST P-256 (secp256r1)": dict(
        p="0xFFFFFFFF00000001000000000000000000000000FFFFFFFFFFFFFFFFFFFFFFFF",
        a="0xFFFFFFFF00000001000000000000000000000000FFFFFFFFFFFFFFFFFFFFFFFC",
        b="0x5AC635D8AA3A93E7B3EBBD55769886BC651D06B0CC53B0F63BCE3C3E27D2604B",
        gx="0x6B17D1F2E12C4247F8BCE6E563A440F277037D812DEB33A0F4A13945D898C296",
        gy="0x4FE342E2FE1A7F9B8EE7EB4A7C0F9E162BCE33576B315ECECBB6406837BF51F5",
        n="0xFFFFFFFF00000000FFFFFFFFFFFFFFFFBCE6FAADA7179E84F3B9CAC2FC632551"),
}


def to_int(s, name):
    s = s.strip().replace("_", "")
    if not s:
        raise ValueError("Field %s kosong" % name)
    try:
        return int(s, 0) if s.lower().startswith(("0x", "0b", "0o")) else int(s, 10)
    except ValueError:
        try:
            return int(s, 16)
        except ValueError:
            raise ValueError("Nilai %s tidak valid: %r" % (name, s))


def curve_from_preset(name):
    P = PRESETS.get(name) or TEST_CURVES[name]
    return Curve(to_int(P["p"], "p"), to_int(P["a"], "a"), to_int(P["b"], "b"),
                 (to_int(P["gx"], "gx"), to_int(P["gy"], "gy")), to_int(P["n"], "n"))


def self_test(log):
    """Uji mandiri terhadap nilai yang sudah diketahui. Mengembalikan True jika semua lulus."""
    ok_all = True

    def check(desc, cond):
        nonlocal ok_all
        ok_all &= bool(cond)
        log(("✓ " if cond else "✗ ") + desc)

    log("##### UJI MANDIRI (known-answer test) #####")
    old = BASE["hex"]
    BASE["hex"] = False
    try:
        t = curve_from_preset(list(PRESETS)[0])
        check("Contoh: 2G = (6, 3)", t.mul(2, t.G) == (6, 3))
        check("Contoh: 3G = (10, 6)", t.mul(3, t.G) == (10, 6))
        check("Contoh: 19G = O (orde G = 19)", t.mul(19, t.G) is None)
        Q = t.mul(7, t.G)
        C1, C2 = ecc_encrypt_point(t, Q, (10, 6), 3)
        check("Contoh: Q = 7G = (0, 6); C1 = (10, 6); C2 = (9, 16)",
              Q == (0, 6) and C1 == (10, 6) and C2 == (9, 16))
        check("Contoh: dekripsi(C1, C2) = (10, 6)", ecc_decrypt_point(t, 7, C1, C2) == (10, 6))
        k1 = curve_from_preset("secp256k1")
        check("secp256k1: x(2G) = c6047f94...709ee5 (nilai standar)",
              k1.mul(2, k1.G)[0] ==
              0xC6047F9441ED7D6D3045406E95C07CD85C778E4B8CEF3CA7ABAC09B95C709EE5)
        check("secp256k1: n.G = O", k1.mul(k1.n, k1.G) is None)
        r1 = curve_from_preset("NIST P-256 (secp256r1)")
        check("P-256: n.G = O", r1.mul(r1.n, r1.G) is None)
        d = 0x1234567890ABCDEF1234567890ABCDEF
        Qk = k1.mul(d, k1.G)
        ct = encrypt_text(k1, Qk, "Halo ECC é😀", 20, None, None, False)
        check("secp256k1: teks UTF-8 enkripsi→dekripsi kembali utuh",
              decrypt_text(k1, d, ct, 20, None, False) == "Halo ECC é😀")
    finally:
        BASE["hex"] = old
    log("")
    log("✓ SEMUA UJI LULUS" if ok_all else "✗ ADA UJI YANG GAGAL")
    return ok_all


# ----------------------------------------------------------------------------
# GUI
# ----------------------------------------------------------------------------
PAL = dict(
    bg="#0c0f1e", panel="#151a30", panel2="#1d2342", border="#2a3158",
    text="#e8ebf8", muted="#8d96bf", accent="#7c5cff", accent_h="#9677ff",
    cyan="#22d3ee", cyan_h="#67e8f9", green="#34d399", yellow="#fbbf24",
    pink="#f472b6", red="#f87171", violet="#c4b5fd", blue="#93c5fd",
)


def _mix(c1, c2, t):
    a = [int(c1[i:i + 2], 16) for i in (1, 3, 5)]
    b = [int(c2[i:i + 2], 16) for i in (1, 3, 5)]
    return "#%02x%02x%02x" % tuple(int(a[i] + (b[i] - a[i]) * t) for i in range(3))


def run_gui():
    import math
    import tkinter as tk
    import tkinter.font as tkfont
    from tkinter import ttk, messagebox, filedialog

    try:  # tajam di layar HiDPI Windows
        import ctypes
        ctypes.windll.shcore.SetProcessDpiAwareness(1)
    except Exception:
        pass

    root = tk.Tk()
    root.title("ECC Studio - Standard ECC")
    root.geometry("1280x820")
    root.minsize(1100, 700)
    root.configure(bg=PAL["bg"])

    fams = set(tkfont.families())

    def pick(*names):
        for n in names:
            if n in fams:
                return n
        return names[-1]

    UI = pick("Segoe UI", "SF Pro Text", "Helvetica Neue", "Ubuntu", "DejaVu Sans")
    MONO = pick("Cascadia Code", "Cascadia Mono", "Consolas", "Menlo", "DejaVu Sans Mono", "Courier New")

    # ---------- gaya ttk (combobox, scrollbar) ----------
    st = ttk.Style(root)
    st.theme_use("clam")
    st.configure("TCombobox", fieldbackground=PAL["panel2"], background=PAL["panel2"],
                 foreground=PAL["text"], arrowcolor=PAL["violet"], bordercolor=PAL["border"],
                 lightcolor=PAL["border"], darkcolor=PAL["border"], padding=6,
                 selectbackground=PAL["panel2"], selectforeground=PAL["text"])
    st.map("TCombobox", fieldbackground=[("readonly", PAL["panel2"])],
           foreground=[("readonly", PAL["text"])], bordercolor=[("focus", PAL["accent"])])
    root.option_add("*TCombobox*Listbox.background", PAL["panel2"])
    root.option_add("*TCombobox*Listbox.foreground", PAL["text"])
    root.option_add("*TCombobox*Listbox.selectBackground", PAL["accent"])
    root.option_add("*TCombobox*Listbox.selectForeground", "#ffffff")
    root.option_add("*TCombobox*Listbox.font", (UI, 10))
    for o in ("Vertical", "Horizontal"):
        st.configure(o + ".TScrollbar", background=PAL["panel2"], troughcolor=PAL["panel"],
                     bordercolor=PAL["panel"], arrowcolor=PAL["muted"], lightcolor=PAL["panel2"],
                     darkcolor=PAL["panel2"], relief="flat")
        st.map(o + ".TScrollbar", background=[("active", PAL["border"])])

    v = {n: tk.StringVar() for n in ("p", "a", "b", "gx", "gy", "n", "K", "d", "k", "qx", "qy")}
    preset_var = tk.StringVar()
    mode_var = tk.StringVar(value="text")      # "text" | "point"
    base_var = tk.StringVar(value="hex")       # "hex"  | "dec"
    detail_var = tk.BooleanVar(value=True)
    ui = {}

    # ---------- pembantu widget ----------
    def card(parent, title, accent):
        outer = tk.Frame(parent, bg=PAL["border"])
        inner = tk.Frame(outer, bg=PAL["panel"])
        inner.pack(fill="both", expand=True, padx=1, pady=1)
        head = tk.Frame(inner, bg=PAL["panel"])
        head.pack(fill="x", padx=14, pady=(11, 6))
        tk.Frame(head, bg=accent, width=4, height=18).pack(side="left", padx=(0, 9))
        tk.Label(head, text=title, bg=PAL["panel"], fg=PAL["text"],
                 font=(UI, 11, "bold")).pack(side="left")
        body = tk.Frame(inner, bg=PAL["panel"])
        body.pack(fill="both", expand=True, padx=14, pady=(0, 12))
        return outer, body, head

    def label_btn(parent, text, cmd, kind="ghost", pad=(14, 7), font_size=10):
        cols = {
            "primary": (PAL["accent"], PAL["accent_h"], "#ffffff"),
            "cyan": (PAL["cyan"], PAL["cyan_h"], "#04222b"),
            "ghost": (PAL["panel2"], PAL["border"], PAL["text"]),
            "small": (PAL["panel2"], PAL["border"], PAL["violet"]),
        }[kind]
        b = tk.Label(parent, text=text, bg=cols[0], fg=cols[2], cursor="hand2",
                     font=(UI, font_size, "bold"), padx=pad[0], pady=pad[1])
        b.bind("<Enter>", lambda e: b.config(bg=cols[1]))
        b.bind("<Leave>", lambda e: b.config(bg=cols[0]))
        b.bind("<Button-1>", lambda e: cmd())
        return b

    def field(parent, label, var, mono=True):
        f = tk.Frame(parent, bg=PAL["panel"])
        tk.Label(f, text=label, bg=PAL["panel"], fg=PAL["muted"],
                 font=(UI, 9, "bold")).pack(anchor="w")
        e = tk.Entry(f, textvariable=var, bg=PAL["panel2"], fg=PAL["text"],
                     insertbackground=PAL["cyan"], relief="flat", bd=0,
                     highlightthickness=1, highlightbackground=PAL["border"],
                     highlightcolor=PAL["accent"], selectbackground=PAL["accent"],
                     selectforeground="#ffffff", font=(MONO if mono else UI, 10))
        e.pack(fill="x", ipady=6, pady=(3, 0))
        return f

    def textbox(parent, height, wrap="word", xscroll=False, bg=None):
        fr = tk.Frame(parent, bg=PAL["panel"])
        t = tk.Text(fr, height=height, wrap=wrap, bg=bg or PAL["panel2"], fg=PAL["text"],
                    insertbackground=PAL["cyan"], relief="flat", bd=0, padx=10, pady=8,
                    highlightthickness=1, highlightbackground=PAL["border"],
                    highlightcolor=PAL["accent"], selectbackground=PAL["accent"],
                    selectforeground="#ffffff", font=(MONO, 10), undo=True)
        ys = ttk.Scrollbar(fr, orient="vertical", command=t.yview)
        t.configure(yscrollcommand=ys.set)
        fr.grid_rowconfigure(0, weight=1)
        fr.grid_columnconfigure(0, weight=1)
        t.grid(row=0, column=0, sticky="nsew")
        ys.grid(row=0, column=1, sticky="ns")
        if xscroll:
            xs = ttk.Scrollbar(fr, orient="horizontal", command=t.xview)
            t.configure(xscrollcommand=xs.set)
            xs.grid(row=1, column=0, sticky="ew")
        return fr, t

    def segmented(parent, var, options, on_change=None):
        fr = tk.Frame(parent, bg=PAL["panel2"], highlightthickness=1, highlightbackground=PAL["border"])
        items = []

        def refresh():
            for val, lab in items:
                sel = (var.get() == val)
                lab.config(bg=PAL["accent"] if sel else PAL["panel2"],
                           fg="#ffffff" if sel else PAL["muted"])

        def make(val, text):
            lab = tk.Label(fr, text=text, bg=PAL["panel2"], fg=PAL["muted"], cursor="hand2",
                           font=(UI, 9, "bold"), padx=12, pady=5)
            lab.pack(side="left")

            def click(_e=None):
                var.set(val)
                refresh()
                if on_change:
                    on_change()
            lab.bind("<Button-1>", click)
            items.append((val, lab))

        for val, text in options:
            make(val, text)
        refresh()
        fr.refresh = refresh
        return fr

    # ---------- header bergambar kurva eliptik ----------
    hdr = tk.Canvas(root, height=84, bg=PAL["bg"], highlightthickness=0)
    hdr.pack(fill="x")

    def curve_y(x):
        r = x ** 3 - 2 * x + 2.2
        return math.sqrt(r) if r >= 0 else None

    def draw_header(_e=None):
        hdr.delete("all")
        w = max(hdr.winfo_width(), 800)
        h = 84
        steps = 70
        for i in range(steps):
            hdr.create_rectangle(i * w / steps, 0, (i + 1) * w / steps + 1, h,
                                 fill=_mix("#2a1b6e", "#0c0f1e", i / (steps - 1)), outline="")
        # gambar kurva y^2 = x^3 - 2x + 2.2
        ox, oy, sx, sy = w - 210, h / 2, 46, 19
        r0 = -1.8
        xs = [r0 + i * 0.03 for i in range(0, 115)]
        up, dn = [], []
        for x in xs:
            y = curve_y(x)
            if y is None:
                continue
            up.append((ox + x * sx, oy - y * sy))
            dn.append((ox + x * sx, oy + y * sy))
        pts = up[::-1] + dn
        flat = [c for p in pts for c in p]
        if len(flat) >= 4:
            hdr.create_line(*flat, fill=PAL["accent_h"], width=2, smooth=True)
        # garis sekan P, Q -> -R
        xp, xq = -1.1, 0.5
        yp, yq = curve_y(xp), curve_y(xq)
        lam = (yq - yp) / (xq - xp)
        xr = lam * lam - xp - xq
        yr = yp + lam * (xr - xp)
        X = lambda t: ox + t * sx
        Y = lambda t: oy - t * sy
        hdr.create_line(X(xp - 0.5), Y(yp - lam * 0.5), X(xr + 0.4), Y(yr + lam * 0.4),
                        fill=PAL["cyan"], width=1, dash=(4, 3))
        hdr.create_line(X(xr), Y(yr), X(xr), Y(-yr), fill=PAL["pink"], width=1, dash=(2, 3))
        for (px, py, col) in ((xp, yp, PAL["cyan"]), (xq, yq, PAL["cyan"]),
                              (xr, yr, PAL["yellow"]), (xr, -yr, PAL["pink"])):
            hdr.create_oval(X(px) - 5, Y(py) - 5, X(px) + 5, Y(py) + 5, fill=col, outline="")
        hdr.create_text(X(xp) - 12, Y(yp) - 12, text="P", fill=PAL["text"], font=(UI, 9, "bold"))
        hdr.create_text(X(xq) + 12, Y(yq) - 12, text="Q", fill=PAL["text"], font=(UI, 9, "bold"))
        hdr.create_text(X(xr) + 16, Y(-yr) + 4, text="P+Q", fill=PAL["pink"], font=(UI, 9, "bold"))
        hdr.create_text(28, 30, anchor="w", text="ECC Studio", fill="#ffffff", font=(UI, 22, "bold"))
        hdr.create_text(30, 60, anchor="w",
                        text="Standard ECC",
                        fill=PAL["violet"], font=(UI, 10))

    hdr.bind("<Configure>", draw_header)

    # ---------- status bar ----------
    status = tk.Label(root, text="Siap.", anchor="w", bg=PAL["panel"], fg=PAL["muted"],
                      font=(UI, 9), padx=14, pady=6)
    status.pack(side="bottom", fill="x")

    def set_status(msg, kind="info"):
        col = {"info": PAL["muted"], "ok": PAL["green"], "err": PAL["red"]}[kind]
        icon = {"info": "●", "ok": "✔", "err": "✖"}[kind]
        status.config(text="  %s  %s" % (icon, msg), fg=col)

    # ---------- badan utama ----------
    main = tk.Frame(root, bg=PAL["bg"])
    main.pack(fill="both", expand=True, padx=14, pady=12)
    main.grid_columnconfigure(0, weight=0, minsize=470)
    main.grid_columnconfigure(1, weight=1)
    main.grid_rowconfigure(0, weight=1)

    left = tk.Frame(main, bg=PAL["bg"])
    left.grid(row=0, column=0, sticky="nsew", padx=(0, 12))
    right = tk.Frame(main, bg=PAL["bg"])
    right.grid(row=0, column=1, sticky="nsew")

    # ===== KARTU 1: kurva =====
    c1, b1, _ = card(left, "1 · Parameter kurva   y² = x³ + ax + b (mod p)", PAL["accent"])
    c1.pack(fill="x")
    cb = ttk.Combobox(b1, textvariable=preset_var, values=list(PRESETS), state="readonly",
                      font=(UI, 10))
    cb.pack(fill="x", pady=(0, 8))
    field(b1, "p  (modulus prima)", v["p"]).pack(fill="x", pady=2)
    ab = tk.Frame(b1, bg=PAL["panel"])
    ab.pack(fill="x", pady=2)
    ab.grid_columnconfigure((0, 1), weight=1, uniform="ab")
    field(ab, "a", v["a"]).grid(row=0, column=0, sticky="we", padx=(0, 5))
    field(ab, "b", v["b"]).grid(row=0, column=1, sticky="we", padx=(5, 0))
    gg = tk.Frame(b1, bg=PAL["panel"])
    gg.pack(fill="x", pady=2)
    gg.grid_columnconfigure((0, 1), weight=1, uniform="gg")
    field(gg, "Gx  (titik basis)", v["gx"]).grid(row=0, column=0, sticky="we", padx=(0, 5))
    field(gg, "Gy", v["gy"]).grid(row=0, column=1, sticky="we", padx=(5, 0))
    nk = tk.Frame(b1, bg=PAL["panel"])
    nk.pack(fill="x", pady=2)
    nk.grid_columnconfigure(0, weight=3)
    nk.grid_columnconfigure(1, weight=1)
    field(nk, "n  (orde G, opsional)", v["n"]).grid(row=0, column=0, sticky="we", padx=(0, 5))
    field(nk, "K  (Koblitz)", v["K"]).grid(row=0, column=1, sticky="we", padx=(5, 0))

    # ===== KARTU 2: kunci =====
    c2, b2, _ = card(left, "2 · Kunci & parameter (input pengguna)", PAL["cyan"])
    c2.pack(fill="x", pady=(12, 0))

    def with_btn(parent, label, var, text, cmd):
        row = tk.Frame(parent, bg=PAL["panel"])
        row.pack(fill="x", pady=2)
        f = field(row, label, var)
        f.pack(side="left", fill="x", expand=True)
        bt = label_btn(row, text, cmd, "small", pad=(10, 6), font_size=9)
        bt.pack(side="left", padx=(8, 0), pady=(18, 0))
        return row

    field(b2, "d  (kunci privat, diisi pengguna: 1 ≤ d < n)", v["d"]).pack(fill="x", pady=2)
    with_btn(b2, "k  (nonce enkripsi; kosong = acak otomatis)", v["k"], "🎲 Acak", lambda: safe(gen_k)())
    qq = tk.Frame(b2, bg=PAL["panel"])
    qq.pack(fill="x", pady=2)
    qq.grid_columnconfigure((0, 1), weight=1, uniform="qq")
    field(qq, "Qx  (kunci publik)", v["qx"]).grid(row=0, column=0, sticky="we", padx=(0, 5))
    field(qq, "Qy", v["qy"]).grid(row=0, column=1, sticky="we", padx=(5, 0))
    label_btn(b2, "Hitung kunci publik  Q = d · G", lambda: safe(compute_Q)(), "primary",
              pad=(10, 8)).pack(fill="x", pady=(8, 2))

    # ===== KANAN: input / aksi / output / trace =====
    right.grid_columnconfigure(0, weight=1)
    right.grid_rowconfigure(4, weight=1)

    bar = tk.Frame(right, bg=PAL["bg"])
    bar.grid(row=0, column=0, sticky="we", pady=(0, 10))
    tk.Label(bar, text="Mode", bg=PAL["bg"], fg=PAL["muted"], font=(UI, 9, "bold")).pack(side="left", padx=(2, 6))

    def mode_changed():
        set_status("Mode: %s" % ("Teks (Koblitz)" if mode_var.get() == "text" else "Titik (x, y)"))

    ui["mode_seg"] = segmented(bar, mode_var, [("text", "Teks (Koblitz)"), ("point", "Titik (x,y)")],
                               mode_changed)
    ui["mode_seg"].pack(side="left")
    tk.Label(bar, text="Angka", bg=PAL["bg"], fg=PAL["muted"], font=(UI, 9, "bold")).pack(side="left", padx=(18, 6))

    def base_changed():
        BASE["hex"] = (base_var.get() == "hex")
        set_status("Basis tampilan: %s" % ("Heksadesimal" if BASE["hex"] else "Desimal"))

    ui["base_seg"] = segmented(bar, base_var, [("hex", "Hex"), ("dec", "Desimal")], base_changed)
    ui["base_seg"].pack(side="left")
    tk.Checkbutton(bar, text="Trace rinci (λ, x3, y3)", variable=detail_var,
                   bg=PAL["bg"], fg=PAL["text"], selectcolor=PAL["panel2"],
                   activebackground=PAL["bg"], activeforeground=PAL["text"],
                   font=(UI, 9), bd=0, highlightthickness=0).pack(side="left", padx=(18, 0))

    ci, bi, _ = card(right, "Input  (plainteks · titik “x,y” · atau cipherteks)", PAL["yellow"])
    ci.grid(row=1, column=0, sticky="we")
    fr_in, inp = textbox(bi, 4)
    fr_in.pack(fill="x")

    act = tk.Frame(right, bg=PAL["bg"])
    act.grid(row=2, column=0, sticky="we", pady=10)
    label_btn(act, "🔒  ENKRIPSI", lambda: safe(do_encrypt)(), "primary", pad=(26, 10), font_size=11).pack(side="left")
    label_btn(act, "🔓  DEKRIPSI", lambda: safe(do_decrypt)(), "cyan", pad=(26, 10), font_size=11).pack(side="left", padx=10)
    label_btn(act, "⇅  Output → Input", lambda: move_out_to_in(), "ghost", pad=(14, 10)).pack(side="left")
    label_btn(act, "Uji mandiri", lambda: safe(run_selftest)(), "ghost", pad=(14, 10)).pack(side="right")

    co, bo, ho = card(right, "Output  (cipherteks: C1x,C1y,C2x,C2y per blok  ·  atau plainteks)", PAL["green"])
    co.grid(row=3, column=0, sticky="we")
    label_btn(ho, "Salin", lambda: copy_out(), "small", pad=(10, 3), font_size=9).pack(side="right")
    fr_out, out = textbox(bo, 4)
    fr_out.pack(fill="x")

    ct, bt, ht = card(right, "Step-by-Step Trace", PAL["violet"])
    ct.grid(row=4, column=0, sticky="nsew", pady=(10, 0))
    label_btn(ht, "Simpan .txt", lambda: save_trace(), "small", pad=(10, 3), font_size=9).pack(side="right")
    label_btn(ht, "Hapus", lambda: clear_trace(), "small", pad=(10, 3), font_size=9).pack(side="right", padx=6)
    fr_tr, trace = textbox(bt, 10, wrap="none", xscroll=True, bg="#0f1328")
    fr_tr.pack(fill="both", expand=True)
    trace.configure(state="normal")

    tags = dict(
        head=dict(foreground="#ffffff", background="#3b2a9a", font=(MONO, 10, "bold"),
                  spacing1=6, spacing3=3),
        sub=dict(foreground=PAL["cyan"], font=(MONO, 10, "bold"), spacing1=4),
        dbl=dict(foreground=PAL["yellow"]),
        add=dict(foreground=PAL["pink"]),
        calc=dict(foreground=PAL["blue"]),
        bit=dict(foreground=PAL["text"], font=(MONO, 10, "bold")),
        res=dict(foreground=PAL["green"], font=(MONO, 10, "bold")),
        err=dict(foreground=PAL["red"], font=(MONO, 10, "bold")),
        info=dict(foreground=PAL["muted"]),
    )
    for name, cfg in tags.items():
        trace.tag_configure(name, **cfg)

    def tlog(s=""):
        t = s.strip()
        if s.startswith("#####") or s.startswith("==="):
            tag = "head"
        elif t.startswith("--"):
            tag = "sub"
        elif "[Doubling]" in s:
            tag = "dbl"
        elif "[Addition]" in s:
            tag = "add"
        elif t.startswith(("lambda =", "x3 =", "y3 =", "P + (-P)")):
            tag = "calc"
        elif t.startswith(("bit[", "R = R + P")):
            tag = "bit"
        elif t.startswith(("✓", "C1 =", "C2 =", "S  =", "-S =", "M  =", "Q =", "Q berada",
                           "Cipherteks", "Plainteks", "Selesai")):
            tag = "res"
        elif t.startswith("✗"):
            tag = "err"
        else:
            tag = "info"
        trace.insert("end", s + "\n", tag)

    def clear_trace():
        trace.delete("1.0", "end")

    def save_trace():
        txt = trace.get("1.0", "end").strip()
        if not txt:
            set_status("Trace masih kosong.", "err")
            return
        path = filedialog.asksaveasfilename(defaultextension=".txt", initialfile="trace_ecc.txt",
                                            filetypes=[("Teks", "*.txt")])
        if path:
            with open(path, "w", encoding="utf-8") as f:
                f.write(txt + "\n")
            set_status("Trace disimpan ke %s" % path, "ok")

    def copy_out():
        s = out.get("1.0", "end").strip()
        root.clipboard_clear()
        root.clipboard_append(s)
        set_status("Output disalin ke clipboard.", "ok")

    def move_out_to_in():
        s = out.get("1.0", "end").strip()
        inp.delete("1.0", "end")
        inp.insert("end", s)
        set_status("Output dipindahkan ke Input.", "info")

    # ---------- logika tombol ----------
    def safe(fn):
        def wrapper():
            try:
                fn()
            except Exception as e:  # tampilkan semua galat ke pengguna
                set_status(str(e), "err")
                tlog("✗ GALAT: %s" % e)
                messagebox.showerror("Galat", str(e))
        return wrapper

    def fnum(x):
        return "0x%x" % x if BASE["hex"] else str(x)

    def build_curve():
        p = to_int(v["p"].get(), "p")
        a = to_int(v["a"].get(), "a")
        b = to_int(v["b"].get(), "b")
        G = (to_int(v["gx"].get(), "Gx") % p, to_int(v["gy"].get(), "Gy") % p)
        n = to_int(v["n"].get(), "n") if v["n"].get().strip() else None
        c = Curve(p, a, b, G, n)
        c.check()
        return c

    def load_preset(*_):
        name = preset_var.get()
        for key, val in PRESETS[name].items():
            v[key].set(val)
        v["qx"].set("")
        v["qy"].set("")
        toy = name.startswith("Contoh")
        mode_var.set("point" if toy else "text")
        base_var.set("dec" if toy else "hex")
        BASE["hex"] = not toy
        for k in ("mode_seg", "base_seg"):
            ui[k].refresh()
        if "inp" in ui:
            ui["inp"].delete("1.0", "end")
            ui["inp"].insert("end", "10,6" if toy else "Halo ECC")
        set_status("Preset dimuat: %s" % name.split("  ")[0])

    def gen_k():
        c = build_curve()
        v["k"].set(fnum(rand_scalar(c)))
        set_status("Nonce k diacak (CSPRNG).", "ok")

    def compute_Q():
        c = build_curve()
        d = get_scalar(c, "d", "d")
        clear_trace()
        tlog("##### PEMBANGKITAN KUNCI PUBLIK  Q = d.G #####")
        tlog("Kurva : p=%s" % fi(c.p))
        tlog("        a=%s  b=%s" % (fi(c.a), fi(c.b)))
        tlog("G     : %s" % fmt_pt(c.G))
        Q = c.mul(d, c.G, tlog, detail_var.get(), "d.G")
        if Q is None:
            raise ValueError("Q = titik tak hingga; ganti d")
        tlog("Q = d.G = %s" % fmt_pt(Q))
        tlog("Q berada pada kurva: %s" % c.on_curve(Q))
        v["qx"].set(fnum(Q[0]))
        v["qy"].set(fnum(Q[1]))
        trace.yview_moveto(0)
        set_status("Kunci publik Q berhasil dihitung.", "ok")

    def get_scalar(c, key, label):
        x = to_int(v[key].get(), label)
        top = c.n if c.n else c.p
        if not 1 <= x < top:
            raise ValueError("%s harus di rentang 1 ≤ %s < %s%s" %
                             (label, label, "n" if c.n else "p", " (n = %s)" % fi(top)))
        return x

    def get_Q(c):
        Q = (to_int(v["qx"].get(), "Qx"), to_int(v["qy"].get(), "Qy"))
        if not c.on_curve(Q):
            raise ValueError("Q tidak berada pada kurva")
        return Q

    def parse_point(s, c):
        s = s.strip().strip("()")
        parts = [t.strip() for t in s.replace(";", ",").split(",")]
        if len(parts) != 2:
            raise ValueError("Format titik harus  x,y")
        P = (parse_num(parts[0]), parse_num(parts[1]))
        if not c.on_curve(P):
            raise ValueError("Titik %s tidak berada pada kurva (cek basis Hex/Desimal)" % s)
        return P

    def do_encrypt():
        c = build_curve()
        Q = get_Q(c)
        K = to_int(v["K"].get(), "K")
        kk_ = get_scalar(c, "k", "k") if v["k"].get().strip() else None
        text = inp.get("1.0", "end").rstrip("\n")
        if not text:
            raise ValueError("Plainteks kosong")
        clear_trace()
        tlog("##### ENKRIPSI ECC ElGamal #####")
        tlog("Kurva : p=%s" % fi(c.p))
        tlog("        a=%s  b=%s" % (fi(c.a), fi(c.b)))
        tlog("G = %s" % fmt_pt(c.G))
        tlog("Q = %s" % fmt_pt(Q))
        if mode_var.get() == "point":
            M = parse_point(text, c)
            k = kk_ if kk_ else rand_scalar(c)
            tlog("M = %s" % fmt_pt(M))
            tlog("k = %s" % fi(k))
            C1, C2 = ecc_encrypt_point(c, Q, M, k, tlog, detail_var.get())
            if C1 is None or C2 is None:
                raise ValueError("Hasil titik tak hingga; ganti k")
            res = ",".join(fi(t) for t in (C1[0], C1[1], C2[0], C2[1]))
            tlog("")
            tlog("Cipherteks (C1x,C1y,C2x,C2y) = " + res)
        else:
            tlog("Plainteks UTF-8 (hex) = " + text.encode("utf-8").hex())
            res = encrypt_text(c, Q, text, K, kk_, tlog, detail_var.get())
            tlog("")
            tlog("Selesai. %d blok cipherteks." % len(res.splitlines()))
        out.delete("1.0", "end")
        out.insert("end", res)
        trace.yview_moveto(0)
        set_status("Enkripsi berhasil (%d blok)." % len(res.splitlines()), "ok")

    def do_decrypt():
        c = build_curve()
        d = get_scalar(c, "d", "d")
        K = to_int(v["K"].get(), "K")
        cipher = inp.get("1.0", "end").strip()
        if not cipher:
            raise ValueError("Cipherteks kosong (tempel ke kotak Input)")
        clear_trace()
        tlog("##### DEKRIPSI ECC ElGamal #####")
        tlog("d = %s" % fi(d))
        if mode_var.get() == "point":
            parts = cipher.replace("\n", "").split(",")
            if len(parts) != 4:
                raise ValueError("Cipherteks harus 4 angka: C1x,C1y,C2x,C2y")
            x1, y1, x2, y2 = [parse_num(t) for t in parts]
            C1, C2 = (x1, y1), (x2, y2)
            if not (c.on_curve(C1) and c.on_curve(C2)):
                raise ValueError("C1/C2 tidak berada pada kurva (cek basis Hex/Desimal)")
            tlog("C1 = %s" % fmt_pt(C1))
            tlog("C2 = %s" % fmt_pt(C2))
            M = ecc_decrypt_point(c, d, C1, C2, tlog, detail_var.get())
            res = "O" if M is None else "%s,%s" % (fi(M[0]), fi(M[1]))
        else:
            res = decrypt_text(c, d, cipher, K, tlog, detail_var.get())
        tlog("")
        tlog("Plainteks hasil = " + res)
        out.delete("1.0", "end")
        out.insert("end", res)
        trace.yview_moveto(0)
        set_status("Dekripsi berhasil.", "ok")

    def run_selftest():
        clear_trace()
        ok = self_test(tlog)
        trace.yview_moveto(0)
        set_status("Uji mandiri: semua lulus." if ok else "Uji mandiri: ada yang gagal.",
                   "ok" if ok else "err")

    cb.bind("<<ComboboxSelected>>", load_preset)
    ui["inp"] = inp
    preset_var.set(list(PRESETS)[0])
    load_preset()
    set_status("Siap. Pilih preset, hitung Q, lalu enkripsi.")
    root.after(100, draw_header)
    return root


# ----------------------------------------------------------------------------
if __name__ == "__main__":
    run_gui().mainloop()
