"""igl_tho.py (22/11/2026, v123u5) — helper process for the D_i step of botri_cucbo_v123u5: receives (P float64 (n,3), V float64, F int64) via stdin,
returns igl.signed_distance(P, V, F)[0] (float64) via stdout. Same function, same inputs as the original code; only runs on different cores (the caller's taskset)."""
import sys, numpy as np, igl
i_, o_ = sys.stdin.buffer, sys.stdout.buffer
def doc(n):
    b = bytearray()
    while len(b) < n:
        x = i_.read(n - len(b))
        if not x: return None
        b += x
    return bytes(b)
while True:
    h = doc(24)
    if h is None: break
    n, nv, nf = np.frombuffer(h, np.int64).tolist()
    P = np.frombuffer(doc(24 * n), np.float64).reshape(n, 3); V = np.frombuffer(doc(24 * nv), np.float64).reshape(nv, 3)
    F = np.frombuffer(doc(24 * nf), np.int64).reshape(nf, 3)
    d = igl.signed_distance(P, V, F)[0]
    o_.write(np.ascontiguousarray(d, np.float64).tobytes()); o_.flush()
