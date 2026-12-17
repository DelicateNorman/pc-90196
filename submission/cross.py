"""Independent numerical diagnostics via CLW gates; the rational proof uses verify.py."""

from pathlib import Path
import json
import numpy as np
import mpmath as mp

mp.mp.dps = 60
x = mp.exp(2 * mp.pi * mp.j / 5)
f = mp.matrix([[x ** (2 * i * j) / mp.sqrt(5) for j in range(5)] for i in range(5)])
J = mp.matrix(
    [
        [x ** (2 * (i * i + i * j + j * j)) / mp.sqrt(5) for j in range(5)]
        for i in range(5)
    ]
)
data = json.loads(Path(__file__).with_name("witness.json").read_text())
maxerr = 0
weights = [1264, 2568, 3084, 3084]
entropies = [0] * 6
for u, j in enumerate([0, 1, 4, 3, 2, 5]):
    for (v, C), w in zip(data, weights):
        V = mp.matrix(5, 5)
        for i, (r, t) in enumerate(v):
            V[i // 5, i % 5] = mp.mpc(r, t)
        V = V / mp.norm(V)
        Y = V * (J**u * f).T
        # CLW b=2r-y, environment y-r; inverse r=b+e, y=b+2e
        A = mp.matrix(
            [[Y[(b + e) % 5, (b + 2 * e) % 5] for e in range(5)] for b in range(5)]
        )
        spectrum = list(mp.eighe(A * A.H, eigvals_only=True))
        assert min(spectrum) > 0 and abs(sum(spectrum) - 1) < mp.mpf("1e-52")
        for a, b in zip(C[j], spectrum):
            maxerr = max(maxerr, abs(a / 10**12 - b))
        entropies[j] -= w * sum(y * mp.log(y) for y in spectrum) / 10000
assert maxerr < mp.mpf("5.01e-13")
print("CLW at 60 dps:", *[mp.nstr(z, 12) for z in entropies])
print("max center discrepancy below 5.01e-13")


# At double precision, direct CLW retained algebras and the 36 joint spectra
Us = []
P = np.zeros((25, 25))
for r, h in np.ndindex(5, 5):
    P[((2 * r - h) % 5) * 5 + (h - r) % 5, r * 5 + h] = 1
for u in range(6):
    Us.append(P @ np.kron(np.eye(5), np.array((J**u * f).tolist(), complex)))


def basis(U):
    v = U.reshape(5, 5, 25)
    blocks = np.einsum("aix,biy->abxy", v.conj(), v).reshape(25, 625)
    return blocks / np.sqrt(5)


d = np.eye(5).reshape(-1) / np.sqrt(5)
ent = np.zeros((25, 25))
for a, b in np.ndindex(5, 5):
    ent[b * 5 + 2 * a % 5, 5 * a + b] = 0.2
for i, j in np.ndindex(6, 6):
    if i != j:
        assert (
            np.max(np.abs(basis(Us[i]) @ basis(Us[j]).conj().T - np.outer(d, d)))
            < 1e-12
        )
    V = Us[i] @ ent @ Us[j].T
    A = V.reshape(5, 5, 5, 5).transpose(0, 2, 1, 3).reshape(25, 25)
    assert (
        np.max(
            abs(
                np.linalg.svd(A, compute_uv=False) ** 2
                - np.r_[np.ones(5) / 5, np.zeros(20)]
            )
        )
        < 1e-12
    )
print("30 ordered off-diagonal algebra pairs and 36 two-branch spectra pass")
