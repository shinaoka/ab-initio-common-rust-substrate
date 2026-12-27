# Performance [Design]

## Where the time goes

With \\( N\_b \\) bands, \\( N\_G \\) plane waves, \\( N\_p \\) projectors and \\( N \\) FFT points per k point:

| Step | Cost | Kernel |
|---|---|---|
| Local potential, density | \\( N\_b N \log N \\) | batched 3D FFT |
| Projections and back | \\( N\_b N\_p N\_G \\) | GEMM |
| Subspace matrices, rotation | \\( N\_b^2 N\_G \\) | GEMM |
| Subspace eigenproblem | \\( N\_b^3 \\) | dense eigensolver |
| Augmentation charge, D matrices | \\( N\_{\mathrm{pair}} N\_{\mathrm{atom}} N\_G^{\mathrm{dense}} \\) | GEMM |
| On-site XC | \\( N\_{\mathrm{atom}} N\_{\Omega} N\_r \\) | batched pointwise |

The first four are repeated in every Davidson step; the last two once per SCF step.
FFTs dominate small cells, GEMM and the eigensolver large ones. Everything else must stay off this list.

## Layouts

- Wavefunctions: `[G, band]`, column-major, complex; one block per k point and spin. Spinors: `[G, 2, band]`.
- Projectors: `[G, projector]` in chunks of atoms, as in SIRIUS, to bound the memory.
- Dense-grid fields: real, distributed over ranks as a pencil-rs array.
- On-site data: `[pair, spin, atom]`, grouped by species, so that all atoms of a species form one batch.

GEMM wants G distributed; the FFT wants whole bands. SIRIUS switches between the two with an all-to-all
(`Wave_functions_fft`). Keep this idea, with the exchange planned once per k point.

## Distribution

1. k points and spins over groups of ranks. Little communication; always used first.
2. Bands within a group for the FFT, G columns within a group for GEMM.
3. The dense grid over all ranks of a group.
4. On-site atoms over all ranks.

With one GPU per k group there is no communication inside H and S.

## Distributed FFT: pencil-rs

[pencil-rs](https://github.com/tensor4all/pencil-rs) provides the distributed FFT. Two uses differ:

- **Dense grid** (density, Hartree, GGA gradients): full real-to-complex 3D transforms. `MpiFftPlan` with
  `rfftn` does this today on CPUs.
- **Wavefunctions**: only a sphere of coefficients is nonzero. For a box that holds products of two
  wavefunctions exactly, the sphere radius is 1/4 of the box edge. Counting one-dimensional transforms:

| | full box | sphere |
|---|---|---|
| columns transformed along z | 1 | \\( \pi/16 \approx 0.20 \\) |
| along y | 1 | 1/2 |
| along x | 1 | 1 |
| 1D transforms in total | 3 | 1.70 (57 %) |
| data exchanged between ranks (after z) | 1 | 0.20 |

These are operation counts, not timings. SpFFT (BSD-3), used by SIRIUS, works this way. pencil-rs has no such
plan at present (checked at `dev` be9dd36). It should get one:

> `SphereFftPlan`: input = columns of a sphere, balanced over ranks; 1D transforms along z; one all-to-all of
> the nonzero columns; 2D transforms in planes; batch over bands; and the reverse direction with truncation.

The plan belongs in pencil-rs because it needs only a set of columns, no physics. The single-rank version of
the same plan is what H uses when bands are distributed instead of planes.

## GPU

- Everything from ψ to H ψ, S ψ, residuals and subspace matrices stays on the device. Host copies happen
  only for the dense eigensolver fallback, I/O and MPI without GPU support.
- **Batch the FFT over bands.** In `Local_operator::apply_h` SIRIUS transforms one band at a time. cuFFT accepts
  batches; the batch size is chosen from the free memory. The gain is to be measured in wave 0, not assumed.
- Multiply by the potential, scatter and gather are small fused kernels, not chains of tensor operations.
- Projector blocks are generated on the device from radial tables, phases and harmonics. They are stored when
  memory allows and regenerated otherwise.
- Real storage tricks at Γ (half sphere, two bands per FFT) are included from the start, because they change
  the layouts.

## Precision

Early SCF steps may run the wavefunctions in f32, as SIRIUS does (`fp32_to_fp64_rms`), while the density, the
on-site terms and the energies stay in f64. The final steps are always f64. The kernels are therefore generic
over the real type.

## Gates

Same dataset, cutoffs, k points, convergence and hardware; the median of repeated runs is recorded.

| Gate | Limit |
|---|---|
| Time of one application of H and S to a block | not above SIRIUS |
| Time to a converged SCF | not above SIRIUS |
| Peak device memory | not above 1.1 × SIRIUS |
| Allocations inside the Davidson loop after warm-up | none |

Cases: Si (small, many k points), a transition-metal oxide (hard projectors), a metal slab, and a cell of several
hundred atoms at Γ. SIRIUS and QE are run as unmodified programs. A change that breaks a gate is not merged
without a recorded decision. Fast matrix-multiplication algorithms of Strassen type are not used.

## What is missing below

Checked on 2026-12-28 (tenferro-rs fdb685c1d, tenferro-sci-rs 9f8f3f9, pencil-rs `dev` be9dd36).

| Need | State | Where |
|---|---|---|
| Batched FFT, GEMM, Cholesky, eigh on CUDA (c64, f64) | available | tenferro, tenferro-fft |
| Writing into caller buffers | GEMM yes; other operations in progress ([tenferro-rs#3349](https://github.com/tensor4all/tenferro-rs/issues/3349)) | tenferro |
| Sphere FFT, batched, local and distributed | missing | pencil-rs, tenferro-fft |
| GPU buffers in the distributed FFT | missing | pencil-rs |
| MPI collectives on tensors, GPU-aware MPI | host point-to-point only ([tenferro-rs#2655](https://github.com/tensor4all/tenferro-rs/issues/2655)) | tenferro-mpi |
| Block Davidson for generalized problems | re-exported but not validated; one process | here (`eigen`) |
| Large distributed subspace eigenproblem | CPU version exists, tuning open ([dlinalg-rs#14](https://github.com/tensor4all/dlinalg-rs/issues/14)) | dlinalg-rs |
| User-written device kernels | [Open]: decide between tenferro extension points and own CUDA code | wave 0 |
| AMD GPUs | not supported | later |
