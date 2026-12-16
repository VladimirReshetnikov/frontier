# Programs and numerical checks · Study 340

[Up](../README.md) · [Study 340](../README.md) · [PDF](../report.pdf) · [TeX source](../report.tex)

**Rational schedules and incremental matching potentials**

Use these implementations to inspect the computations cited in the paper. Verification routines test finite instances and benchmark routines measure the specified implementation.

## Subdirectories

- [Reference routines](reference/README.md) (reference)

## Files

- **Source files**  [benchmark_kernels.py](benchmark_kernels.py) · [check_kernels.py](check_kernels.py) · [incremental_matching.py](incremental_matching.py) · [incremental_packing.py](incremental_packing.py) · [schedules.py](schedules.py) · [verify_cached_schedule.py](verify_cached_schedule.py) · [verify_schedule.py](verify_schedule.py)


[interleaved_matching.py](interleaved_matching.py) checks the following result. Incremental matching potentials admit arbitrary vertex orders with O(MQ+VQ) rational operations after initialization. The paper also analyzes multistage caching.
