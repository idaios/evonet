"""netdyn_lib: Python access to netdyn_core.c plus a pure-numpy reference
implementation of evonet's development (matrix form, as in src/grn.c).

Conventions: a genotype is (r1, r2), uint32 arrays of length n. Site index of a
single-bit mutation: (i*2 + w)*bits + b, w = 0 for R1, 1 for R2.
"""
import ctypes
import os
import subprocess
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SCRATCH = os.environ.get("NETDYN_SCRATCH", "/tmp/claude-1000/s/172599738201/scratchpad/mathC")
SO = os.path.join(SCRATCH, "libnetdyn.so")
SRC = os.path.join(HERE, "netdyn_core.c")

if not os.path.exists(SO) or os.path.getmtime(SO) < os.path.getmtime(SRC):
    os.makedirs(SCRATCH, exist_ok=True)
    subprocess.check_call(["cc", "-O3", "-march=native", "-shared", "-fPIC", SRC, "-o", SO, "-lm"])
_lib = ctypes.CDLL(SO)

_u32p = np.ctypeslib.ndpointer(np.uint32, flags="C_CONTIGUOUS")
_i32p = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
_f64p = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
_u8p = np.ctypeslib.ndpointer(np.uint8, flags="C_CONTIGUOUS")
U32, I, D = ctypes.c_uint32, ctypes.c_int, ctypes.c_double

_lib.nd_eval_batch.argtypes = [ctypes.c_long, I, I, _u32p, _u32p, U32, U32, U32, D, D,
                               _i32p, _i32p, _i32p, _u32p, _f64p, _i32p]
_lib.nd_single_mutants.argtypes = [I, I, _u32p, _u32p, U32, U32, U32, _i32p, _i32p]
_lib.nd_double_mutants.argtypes = [I, I, _u32p, _u32p, U32, U32, U32, _i32p, _i32p]
_lib.nd_enumerate.argtypes = [I, I, U32, U32, U32, _u8p, _u8p]
_lib.nd_level_components.argtypes = [I, _u8p, _u32p]
_lib.nd_level_components.restype = ctypes.c_long


def bitstring(s):
    """evonet bit string, gene 0 first -> integer."""
    return sum(1 << i for i, ch in enumerate(s) if ch == "1")


class Model:
    def __init__(self, n=10, bits=10, target="1100110011", init=None, key_genes=None,
                 s=5.0, p=1.0, p_ctrl=0.01):
        self.n, self.bits = n, bits
        self.target = bitstring(target) if isinstance(target, str) else int(target)
        self.init = (1 << n) - 1 if init is None else (bitstring(init) if isinstance(init, str) else init)
        kg = n if key_genes is None else key_genes
        self.keymask = (1 << kg) - 1
        self.s, self.p, self.p_ctrl = s, p, p_ctrl
        self.L = 2 * n * bits

    def fit(self, d):
        return np.exp(-np.power(np.asarray(d, float), self.p) / self.s)

    # ---- site weights under mutate() ----
    def site_weights(self):
        w = np.zeros(self.L)
        for i in range(self.n):
            for r in range(2):
                for b in range(self.bits):
                    w[(i * 2 + r) * self.bits + b] = (self.p_ctrl if b == 0 else
                                                      (1 - self.p_ctrl) / (self.bits - 1)) / (2 * self.n)
        return w

    def random_genotypes(self, G, rng):
        hi = 1 << self.bits
        r1 = rng.integers(0, hi, size=(G, self.n), dtype=np.uint32)
        r2 = rng.integers(0, hi, size=(G, self.n), dtype=np.uint32)
        return r1, r2

    def eval(self, r1, r2, extra=False):
        r1 = np.ascontiguousarray(np.atleast_2d(r1), np.uint32)
        r2 = np.ascontiguousarray(np.atleast_2d(r2), np.uint32)
        G = r1.shape[0]
        per = np.empty(G, np.int32); dist = np.empty(G, np.int32); tr = np.empty(G, np.int32)
        ph = np.empty(G, np.uint32); mf = np.empty(G); db = np.empty(G, np.int32)
        _lib.nd_eval_batch(G, self.n, self.bits, r1, r2, self.init, self.target, self.keymask,
                           self.s, self.p, per, dist, tr, ph, mf, db)
        if extra:
            return dict(period=per, dist=dist, trans=tr, pheno=ph, meanfit=mf, dbest=db)
        return per, dist

    def single_mutants(self, r1, r2):
        per = np.empty(self.L, np.int32); dist = np.empty(self.L, np.int32)
        _lib.nd_single_mutants(self.n, self.bits, np.ascontiguousarray(r1, np.uint32),
                               np.ascontiguousarray(r2, np.uint32), self.init, self.target,
                               self.keymask, per, dist)
        return per, dist

    def double_mutants(self, r1, r2):
        L = self.L
        per = np.zeros(L * L, np.int32); dist = np.zeros(L * L, np.int32)
        _lib.nd_double_mutants(self.n, self.bits, np.ascontiguousarray(r1, np.uint32),
                               np.ascontiguousarray(r2, np.uint32), self.init, self.target,
                               self.keymask, per, dist)
        return per.reshape(L, L), dist.reshape(L, L)

    def enumerate_all(self):
        assert self.L <= 30
        dist = np.empty(1 << self.L, np.uint8); per = np.empty(1 << self.L, np.uint8)
        _lib.nd_enumerate(self.n, self.bits, self.init, self.target, self.keymask, dist, per)
        return dist, per

    def decode(self, g):
        """enumeration index -> (r1, r2)"""
        m = (1 << self.bits) - 1
        r1 = np.array([(g >> ((i * 2) * self.bits)) & m for i in range(self.n)], np.uint32)
        r2 = np.array([(g >> ((i * 2 + 1) * self.bits)) & m for i in range(self.n)], np.uint32)
        return r1, r2

    def mutate_site(self, r1, r2, site):
        r1 = r1.copy(); r2 = r2.copy()
        i, w, b = site // (2 * self.bits), (site // self.bits) % 2, site % self.bits
        (r1 if w == 0 else r2)[i] ^= np.uint32(1 << b)
        return r1, r2

    # ---- pure numpy reference (matrix form, explicit history) ----
    def W(self, r1, r2):
        n = self.n
        W = np.zeros((n, n), int)
        for i in range(n):
            for j in range(n):
                if r1[i] & 1:
                    st = bin(int((r1[i] >> 1) & (r2[j] >> 1))).count("1")
                    W[i, j] = st if r2[j] & 1 else -st
        return W

    def trajectory(self, r1, r2):
        """states visited (list of 0/1 arrays), index where the cycle starts."""
        W = self.W(r1, r2)
        s = np.array([(self.init >> i) & 1 for i in range(self.n)])
        seen, hist = {}, []
        while True:
            key = tuple(s)
            if key in seen:
                return hist, seen[key], W
            seen[key] = len(hist)
            hist.append(s)
            s = (W @ s > 0).astype(int)

    def ref_eval(self, r1, r2):
        hist, t0, W = self.trajectory(r1, r2)
        tgt = np.array([(self.target >> i) & 1 for i in range(self.n)])
        key = np.array([(self.keymask >> i) & 1 for i in range(self.n)])
        cyc = hist[t0:]
        ds = [int(((c != tgt) & (key == 1)).sum()) for c in cyc]
        k = int(np.argmax(ds))            # first maximal state in cycle order
        pheno = int(sum(int(v) << i for i, v in enumerate(cyc[k])))
        return len(cyc), ds[k], pheno, t0


def read_pop(path, gen=None):
    """evonet PREFIX.pop.tsv -> dict of arrays (optionally one generation)."""
    import csv
    rows = []
    with open(path) as f:
        rd = csv.reader(f, delimiter="\t")
        hdr = next(rd)
        for r in rd:
            rows.append(r)
    n = sum(1 for h in hdr if h.startswith("R1_"))
    a = np.array(rows, dtype=object)
    out = dict(generation=a[:, 0].astype(int), r1=a[:, 5:5 + n].astype(np.uint32),
               r2=a[:, 5 + n:5 + 2 * n].astype(np.uint32),
               pheno=np.array([bitstring(x) for x in a[:, 5 + 2 * n]], np.uint32),
               period=a[:, 6 + 2 * n].astype(int), dist=a[:, 7 + 2 * n].astype(int),
               fitness=a[:, 8 + 2 * n].astype(float),
               parent1=a[:, 2].astype(int), parent2=a[:, 3].astype(int),
               n_mut=a[:, 4].astype(int))
    if gen is not None:
        m = out["generation"] == gen
        out = {k: v[m] for k, v in out.items()}
    return out


_lib.nd_single_detail.argtypes = [I, I, _u32p, _u32p, U32, U32, U32, _i32p, _i32p, _i32p, _i32p, _i32p,
                                  ctypes.POINTER(ctypes.c_int)]
_lib.nd_fields.argtypes = [I, I, _u32p, _u32p, U32, _i32p]


def single_detail(m, r1, r2):
    L = m.L
    arrs = [np.empty(L, np.int32) for _ in range(5)]
    t = ctypes.c_int()
    _lib.nd_single_detail(m.n, m.bits, np.ascontiguousarray(r1, np.uint32), np.ascontiguousarray(r2, np.uint32),
                          m.init, m.target, m.keymask, *arrs, ctypes.byref(t))
    return dict(period=arrs[0], dist=arrs[1], wsame=arrs[2], tsame=arrs[3], asame=arrs[4], trans=t.value)


def fields(m, r1, r2, s):
    h = np.empty(m.n, np.int32)
    _lib.nd_fields(m.n, m.bits, np.ascontiguousarray(r1, np.uint32), np.ascontiguousarray(r2, np.uint32), s, h)
    return h


def site_class(m):
    """per-site class labels: 'R1c' control of R1 (open/closed), 'R2c' sign, 'R1b', 'R2b' binding"""
    lab = []
    for i in range(m.n):
        for w in range(2):
            for b in range(m.bits):
                lab.append(("R1" if w == 0 else "R2") + ("c" if b == 0 else "b"))
    return np.array(lab)
