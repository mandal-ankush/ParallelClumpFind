"""Tests for ClumpFind. Run with `make test`; needs numpy and mpirun."""
import os
import subprocess
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EXE = os.path.join(HERE, "..", "ClumpFind")
MPIRUN = os.environ.get("MPIRUN", "mpirun")
PROCS = (1, 2, 3, 4, 5, 6, 8)
JUMP = 3


def mpi_flags():
    """Options of Open MPI to run more processes than cores; other MPI versions reject them."""
    flags = ["--oversubscribe", "--bind-to", "none"]
    test = subprocess.run([MPIRUN, *flags, "-np", "1", "true"], capture_output=True)
    return flags if test.returncode == 0 else []


FLAGS = mpi_flags()


def run(rho, nproc=1, **options):
    """Run ClumpFind on a density cube and return the clump number of each cell."""
    nz, ny, nx = rho.shape
    options = {"dens_th": 100, "min_cell": 1, **options}
    with tempfile.TemporaryDirectory() as tmp:
        rho.astype("f4").tofile(os.path.join(tmp, "data.0000.flt"))
        cmd = [MPIRUN, *FLAGS, "-np", str(nproc), EXE,
               "-nx", str(nx), "-ny", str(ny), "-nz", str(nz), "-snapshot", "0"]
        for name, value in options.items():
            cmd += ["-" + name, str(value)]
        done = subprocess.run(cmd, cwd=tmp, capture_output=True, text=True, timeout=60)
        if done.returncode:
            raise RuntimeError(done.stderr)
        return np.fromfile(os.path.join(tmp, "acc.0000.int"), "i4").reshape(rho.shape)


def run_many(rho, procs=PROCS, **options):
    with ThreadPoolExecutor(2) as pool:
        return list(pool.map(lambda n: run(rho, n, **options), procs))


def blob(shape, center, width, peak=1000.0):
    z, y, x = np.indices(shape)
    r2 = (z - center[0])**2 + (y - center[1])**2 + (x - center[2])**2
    return peak*np.exp(-r2/(2*width**2))


def turbulent(shape, seed=1, sigma=1.0):
    """Log-normal density field with structure on many scales, mean about 100."""
    rng = np.random.default_rng(seed)
    k = np.sqrt(sum(f**2 for f in np.meshgrid(
        *[np.fft.fftfreq(n)*n for n in shape], indexing="ij")))
    k[0, 0, 0] = 1
    noise = np.fft.fftn(rng.normal(size=shape))
    field = np.fft.ifftn(noise*k**-1.8*np.exp(-(k/(max(shape)/4))**2)).real
    field = (field - field.mean())/field.std()
    return 100*np.exp(sigma*field - sigma**2/2)


def reference(rho, dens_th):
    """Slow, serial version of the algorithm, written independently of the C code."""
    rho = rho.astype("f4").astype("f8")
    n = JUMP
    pad = np.pad(rho, n, constant_values=-np.inf)
    dense = pad >= dens_th
    cells = [tuple(c) for c in np.argwhere(dense)]
    near = [(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)
            if (a, b, c) != (0, 0, 0)]
    add = lambda p, q: (p[0]+q[0], p[1]+q[1], p[2]+q[2])
    cells = {p for p in cells if any(dense[add(p, q)] for q in near)}

    far = [(a, b, c) for a in range(-n, n+1) for b in range(-n, n+1) for c in range(-n, n+1)]

    def step(p):
        slope = [(pad[add(p, q)] - pad[p])/np.sqrt(q[0]**2 + q[1]**2 + q[2]**2) for q in near]
        best = int(np.argmax(slope))
        if slope[best] > 0:
            return add(p, near[best])
        higher = [add(p, q) for q in far if add(p, q) in cells and pad[add(p, q)] > pad[p]]
        return max(higher, key=lambda q: pad[q]) if higher else p

    peak = {}
    for p in sorted(cells, key=lambda q: -pad[q]):   # downhill, so step(p) is known
        up = step(p)
        peak[p] = p if up == p else peak[up]

    contacts = {}
    for p in cells:
        for q in near:
            r = add(p, q)
            if r in cells and peak[p] < peak[r]:
                old = contacts.get((peak[p], peak[r]), (0, 0.0))
                contacts[peak[p], peak[r]] = (old[0]+1, max(old[1], pad[p], pad[r]))

    group = {p: {p} for p in set(peak.values())}
    for (a, b), (count, saddle) in contacts.items():
        low, high = sorted((pad[a], pad[b]))
        shallow = (low/high < 0.5 and saddle > 0.7*low) or (low/high > 0.8 and saddle > 0.8*low)
        if count > 1 and shallow and group[a] is not group[b]:
            group[a] |= group[b]
            for p in group[a]:
                group[p] = group[a]

    out = np.full(rho.shape, -1)
    for p in cells:
        out[p[0]-n, p[1]-n, p[2]-n] = np.ravel_multi_index(min(group[peak[p]]), pad.shape)
    return out


def same_partition(a, b):
    """Do two label arrays describe the same clumps, whatever their numbers?"""
    if not np.array_equal(a == -1, b == -1):
        return False
    pairs = np.unique(np.stack([a.ravel(), b.ravel()]), axis=1)
    return len(np.unique(pairs[0])) == len(np.unique(pairs[1])) == pairs.shape[1]


class KnownAnswers(unittest.TestCase):
    def test_separate_blobs(self):
        shape = (48, 48, 48)
        rho = sum(blob(shape, (z, y, x), 2.5)
                  for z in (12, 36) for y in (12, 36) for x in (12, 36))
        for acc in run_many(rho):
            self.assertEqual(acc.max(), 8)
            self.assertTrue(np.array_equal(acc > 0, rho.astype("f4") >= 100))

    def test_blob_across_all_process_boundaries(self):
        rho = blob((40, 40, 40), (19.6, 19.7, 19.8), 5)
        for acc in run_many(rho):
            self.assertEqual(acc.max(), 1)

    def test_deep_valley_separates_and_shallow_valley_merges(self):
        shape = (48, 32, 32)
        for gap, expected in ((14, 2), (9, 1)):
            rho = blob(shape, (24-gap/2, 16, 16), 4) + blob(shape, (24+gap/2, 16, 16), 4)
            for acc in run_many(rho, (1, 2, 4)):
                self.assertEqual(acc.max(), expected)

    def test_numbers_are_ordered_by_peak(self):
        shape = (24, 24, 48)
        rho = blob(shape, (12, 12, 10), 2.5, 500) + blob(shape, (12, 12, 36), 2.5, 900)
        acc = run(rho)
        self.assertEqual((acc[12, 12, 36], acc[12, 12, 10]), (1, 2))

    def test_empty(self):
        self.assertTrue((run(np.ones((16, 16, 16)), 2) == -1).all())


class Consistency(unittest.TestCase):
    def test_same_result_for_any_number_of_processes(self):
        for shape, seed in (((48, 48, 48), 1), ((31, 40, 27), 2)):
            first, *others = run_many(turbulent(shape, seed))
            self.assertGreater(first.max(), 10)
            for nproc, acc in zip(PROCS[1:], others):
                self.assertTrue(np.array_equal(first, acc), f"{nproc} processes, {shape}")

    def test_matches_reference(self):
        for shape, seed in (((24, 24, 24), 3), ((20, 26, 23), 4)):
            rho = turbulent(shape, seed)
            expected = reference(rho, 100)
            self.assertGreater(len(np.unique(expected)), 5)
            for acc in run_many(rho, (1, 4)):
                self.assertTrue(same_partition(acc, expected))

    def test_result_does_not_depend_on_density_unit(self):
        rho = turbulent((32, 32, 32), 5)
        self.assertTrue(np.array_equal(run(rho), run(rho*1024, 2, dens_th=102400)))


class Options(unittest.TestCase):
    def test_min_cell(self):
        rho = turbulent((32, 32, 32), 6)
        everything, large = run(rho), run(rho, 3, min_cell=200)
        sizes = np.bincount(everything[everything > 0])
        self.assertEqual(large.max(), (sizes >= 200).sum())
        self.assertGreater((sizes[1:] < 200).sum(), 0)

    def test_saddle_th(self):
        shape = (48, 32, 32)
        rho = blob(shape, (17, 16, 16), 4) + blob(shape, (31, 16, 16), 4)
        self.assertEqual(run(rho).max(), 2)
        self.assertEqual(run(rho, saddle_th=150).max(), 1)

    def test_errors_are_reported(self):
        for options in ({"dens_th": "abc"}, {"nx": 1000}, {"wrong": 1}):
            with self.assertRaises(RuntimeError):
                run(np.ones((16, 16, 16)), 2, **options)


if __name__ == "__main__":
    unittest.main(verbosity=2)
