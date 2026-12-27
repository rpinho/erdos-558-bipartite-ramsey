#!/usr/bin/env python3
"""Zero-shared-code independent verifier for five new lower bounds on Erdos Problem #558.

Verifies two-colorings of K_N avoiding monochromatic K_{s,t} in both colors for:
  - R_2(K_{3,7}) >= 45 (N = 44)
  - R_2(K_{3,8}) >= 53 (N = 52)
  - R_2(K_{4,5}) >= 45 (N = 44)
  - R_2(K_{4,6}) >= 49 (N = 48)
  - R_2(K_{4,7}) >= 57 (N = 56)

Designed to run under `python3 -O VERIFY.py` with zero `assert` statements.
"""

from __future__ import annotations

import hashlib
import itertools
import json
import pathlib
import sys


def fail(msg: str) -> None:
    raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def reconstruct_2block_circulant(m: int, dist_a: list[int], dist_c: list[int], dist_b: list[int]) -> list[list[int]]:
    n = 2 * m
    mat = [[1] * n for _ in range(n)]
    for i in range(n):
        mat[i][i] = 0

    for d in dist_a:
        if not (1 <= d <= m // 2):
            fail(f"Invalid block-0 distance {d} for m={m}")
        for i in range(m):
            j = (i + d) % m
            mat[i][j] = 0
            mat[j][i] = 0

    for d in dist_c:
        if not (1 <= d <= m // 2):
            fail(f"Invalid block-1 distance {d} for m={m}")
        for i in range(m):
            j = (i + d) % m
            mat[m + i][m + j] = 0
            mat[m + j][m + i] = 0

    for d in dist_b:
        if not (0 <= d < m):
            fail(f"Invalid cross distance {d} for m={m}")
        for i in range(m):
            j = (i + d) % m
            mat[i][m + j] = 0
            mat[m + j][i] = 0

    return mat


def load_matrix_file(path: pathlib.Path) -> tuple[int, int, int, list[list[int]], str]:
    raw = path.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    lines = [ln.strip() for ln in raw.decode("utf-8").splitlines() if ln.strip()]
    if len(lines) < 2:
        fail(f"{path}: file too short")
    header = lines[0].split()
    if len(header) != 3:
        fail(f"{path}: invalid header {lines[0]!r}")
    n, s, t = int(header[0]), int(header[1]), int(header[2])
    if len(lines) - 1 != n:
        fail(f"{path}: expected {n} rows, got {len(lines) - 1}")
    mat: list[list[int]] = []
    for r_idx, ln in enumerate(lines[1:]):
        row = [int(x) for x in ln.split()]
        if len(row) != n:
            fail(f"{path}: row {r_idx} has length {len(row)}, expected {n}")
        mat.append(row)
    return n, s, t, mat, sha


def check_valid_2coloring(mat: list[list[int]], n: int, label: str) -> None:
    for i in range(n):
        if mat[i][i] != 0:
            fail(f"{label}: non-zero diagonal at ({i},{i})")
        for j in range(i + 1, n):
            v1 = mat[i][j]
            v2 = mat[j][i]
            if v1 != v2:
                fail(f"{label}: asymmetric entry at ({i},{j}): {v1} vs {v2}")
            if v1 not in (0, 1):
                fail(f"{label}: invalid edge color {v1} at ({i},{j})")


def max_common_neighbors_exhaustive(mat: list[list[int]], n: int, s: int, color: int) -> int:
    adj = [0] * n
    for i in range(n):
        mask = 0
        row = mat[i]
        for j in range(n):
            if i != j and row[j] == color:
                mask |= 1 << j
        adj[i] = mask

    max_cn = 0
    for subset in itertools.combinations(range(n), s):
        common = adj[subset[0]]
        for v in subset[1:]:
            common &= adj[v]
            if common == 0:
                break
        cnt = common.bit_count()
        if cnt > max_cn:
            max_cn = cnt
    return max_cn


def main() -> int:
    root = pathlib.Path(__file__).resolve().parent
    records_path = root / "witnesses" / "records.json"
    if not records_path.exists():
        fail(f"Missing {records_path}")

    data = json.loads(records_path.read_text(encoding="utf-8"))
    records = data.get("records")
    if not isinstance(records, list) or len(records) != 5:
        fail(f"Expected 5 records in {records_path}")

    print("Independent Exhaustive Verification for Erdos Problem #558")
    print("=" * 72)

    for rec in records:
        s = int(rec["s"])
        t = int(rec["t"])
        n = int(rec["witness_vertices"])
        m = int(rec["block_size_m"])
        mat_path = root / rec["matrix_file"]
        label = rec["ramsey_number"]

        if n != 2 * m:
            fail(f"{label}: expected N=2m, got N={n}, m={m}")
        if int(rec["new_lower_bound"]) != n + 1:
            fail(f"{label}: new_lower_bound mismatch")

        fn_n, fn_s, fn_t, mat_file, sha = load_matrix_file(mat_path)
        if (fn_n, fn_s, fn_t) != (n, s, t):
            fail(f"{label}: matrix header {(fn_n, fn_s, fn_t)} != {(n, s, t)}")
        if sha != rec["matrix_sha256"]:
            fail(f"{label}: SHA-256 mismatch ({sha} != {rec['matrix_sha256']})")

        check_valid_2coloring(mat_file, n, label)

        mat_gen = reconstruct_2block_circulant(
            m,
            rec["color0_block0_distances_A"],
            rec["color0_block1_distances_C"],
            rec["color0_cross_distances_B"],
        )
        if mat_gen != mat_file:
            fail(f"{label}: reconstructed 2-block circulant does not match {mat_path}")

        max_cn_0 = max_common_neighbors_exhaustive(mat_file, n, s, 0)
        max_cn_1 = max_common_neighbors_exhaustive(mat_file, n, s, 1)

        if max_cn_0 >= t:
            fail(f"{label}: color 0 contains K_{{{s},{t}}} (max_cn={max_cn_0})")
        if max_cn_1 >= t:
            fail(f"{label}: color 1 contains K_{{{s},{t}}} (max_cn={max_cn_1})")

        print(
            f"[PASS] {label:12s} | N={n:2d} -> R_2 >= {n+1:2d} "
            f"(prior >= {rec['prior_lower_bound']:2d}, +{rec['improvement']:2d}) | "
            f"max_cn(c0)={max_cn_0}, max_cn(c1)={max_cn_1} < {t} | sha256={sha[:12]}..."
        )

    print("=" * 72)
    print("ALL 5 WITNESSES EXHAUSTIVELY VERIFIED WITH ZERO MONOCHROMATIC K_{s,t}.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
