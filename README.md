# ParallelClumpFind

[![tests](https://github.com/mandal-ankush/ParallelClumpFind/actions/workflows/test.yml/badge.svg)](https://github.com/mandal-ankush/ParallelClumpFind/actions/workflows/test.yml)

Finds dense clumps in 3D simulation data, in parallel with MPI. Written in C, with no
dependencies other than MPI.

![Density slice and the clumps found in it](example/clumps.png)

The result is **identical for any number of processes**, and the test suite checks this.

## Quick start

```bash
make                         # needs an MPI compiler (mpicc)
make test                    # needs Python 3 and numpy; takes about a minute
python3 example/example.py   # makes the figure above; also needs matplotlib
```

On your own data:

```bash
mpirun -np 8 ./ClumpFind -nx 256 -ny 256 -nz 256 -snapshot 0 -dens_th 100
```

This reads `data.0000.flt` and writes `acc.0000.int`. Both are raw binary files in which
x varies fastest:

| File | Type | Content |
|---|---|---|
| `data.SSSS.flt` | 32-bit float | density (the first variable, if there are several) |
| `acc.SSSS.int` | 32-bit integer | clump number of each cell; 1 has the densest peak, -1 is no clump |

```python
clump = np.fromfile("acc.0000.int", "i4").reshape(nz, ny, nx)
```

| Option | Meaning | Default |
|---|---|---|
| `-dens_th` | only cells at least this dense can belong to a clump | 100 |
| `-min_cell` | drop clumps with fewer cells | 64 |
| `-saddle_th` | also merge clumps if the saddle between them is denser than this | off |
| `-nvar` | number of variables in the file | 1 |
| `-fout` | output file | `acc.SSSS.int` |

## How it works

The method is based on FellWalker (Berry 2015).

1. **Walk uphill.** From each cell above the threshold, follow the steepest path to a peak.
   At a local peak, jump to a higher cell if there is one within 3 cells. Cells whose walks
   end at the same peak form a raw clump.
2. **Continue across processes.** A walk that leaves a process ends in its ghost zone. It
   takes over the label that the neighboring process finds for that cell.
3. **Merge.** Raw clumps are merged if the valley between them is shallow compared with their
   peaks. Contacts are combined over all processes first, so the decision always uses
   complete clumps. The limits are the `MERGE_*` constants in `ClumpFind.h`.
   Unlike the 2021 paper cited below, the saddle is compared with the lower of the two peaks.

The list of raw clumps and their contacts is kept on every process, which limits the size of
problems with very many raw clumps.

## Tests

`make test` compares the code with cases whose answer is known, with a separate serial
version written in Python, and with itself on 1 to 8 processes.

## Performance

Turbulent test field with 256³ cells on a laptop (Intel Core Ultra 7 258V, 8 cores of two
different types); best of three runs, without reading and writing files:

| Processes | Time [s] | Speedup |
|---|---|---|
| 1 | 0.84 | 1.0 |
| 2 | 0.62 | 1.4 |
| 4 | 0.35 | 2.4 |
| 8 | 0.22 | 3.9 |

## Citation

If you use this code, please cite
[Mandal et al. 2021, MNRAS, 508, 4738](https://doi.org/10.1093/mnras/stab2822).
The FellWalker algorithm is described in
[Berry 2015, Astronomy and Computing, 10, 22](https://doi.org/10.1016/j.ascom.2014.11.004).

## License

MIT License, see `LICENSE`.
