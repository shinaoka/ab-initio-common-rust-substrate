# Performance [Design]

## Targets

| Order | Target | Parallelism |
|---|---|---|
| 1 | CPU, one node and several nodes | threads (threadteam) and MPI |
| 2 | One GPU | the whole calculation on one device, one process |
| Last, if needed | Several GPUs in one calculation | MPI, with GPU support added to pencil-rs |

The main use is many small calculations. A machine with several GPUs then runs one calculation per GPU, which needs no
communication between devices. Layouts are chosen for the first two targets from the start; kernels are written for the CPU first.
Large systems on several GPUs come last. They reuse the distribution over ranks below, with device buffers in the exchanges.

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
- Dense-grid fields: real; distributed over ranks as a pencil-rs array in MPI runs.
- On-site data: `[pair, spin, atom]`, grouped by species, so that all atoms of a species form one batch.

### Batches over k points

For small cells one k point does not fill a GPU. The number of plane waves differs between k points, but the FFT box does not.
Therefore blocks of several k points use padded arrays `[G_max, band, k]`, with the true length of each k point kept beside them:

- FFT: any set of (band, k) pairs forms one batch. Each k point has its own map from the sphere to the box.
- GEMM: rows beyond the true length are zero, so inner products are unchanged. The padding costs the spread of the sphere sizes.
- Davidson: the k points of a block advance together. A converged k point leaves the block.
- Subspace problems: a batch of matrices of equal size. [Open]: speed of batched Hermitian eigensolvers on CUDA for sizes of 20–200.

A block of one k point is the ordinary case, so the interfaces take blocks everywhere. On CPUs k points are distributed over ranks and
threads instead, and the block size is normally one.

## CPU

- Thread the bands, not the inside of one FFT, as long as there are at least as many bands as threads. For fewer bands, thread the FFT.
- One rank per NUMA domain. Work arrays are first touched by the threads that use them.
- FFTs work on small batches of bands that fit in the cache; the batch size is a tuning parameter.
- One thread team for FFT, GEMM and pointwise loops. Libraries do not start their own threads.

## Distribution over ranks (CPU)

1. k points and spins over groups of ranks. Little communication; always used first.
2. Bands within a group for the FFT, G columns within a group for GEMM. The switch is an all-to-all, planned once per k point,
   as in `Wave_functions_fft` of SIRIUS.
3. The dense grid over all ranks of a group.
4. On-site atoms over all ranks.

## Distributed FFT: pencil-rs

[pencil-rs](https://github.com/tensor4all/pencil-rs) provides the distributed FFT on CPUs. For the **dense grid** (density, Hartree, GGA
gradients) `MpiFftPlan` with `rfftn` can be used as it is.

For **wavefunctions** only a sphere of coefficients is nonzero. For a box that holds products of two wavefunctions exactly, the sphere radius is
1/4 of the box edge. There are three candidates:

| | whole FFTs of distributed bands | full box, pencil-rs | sphere columns only |
|---|---|---|---|
| Exchange per transform | the sphere, once | the box, once per change of axis | \\( \pi/16 \approx 0.20 \\) of the box, once |
| 1D transforms (full box = 1) | 0.57 with skipping of zero columns | 1 | 0.57 |
| Scales to more ranks than bands | no | yes | yes, up to the number of planes |
| State | local FFT; zero columns to be added | available | missing |

The numbers are operation counts, not timings. Latency, message sizes and cache use can reverse the order. **Wave 0 measures all three**
for small and large boxes and rank counts; the result decides whether a sphere plan is written. If it is, it belongs in pencil-rs, because it needs only a set of
columns and no physics. The first candidate also defines the single-node and the GPU case.

## One GPU

- Everything from ψ to H ψ, S ψ, residuals, subspace matrices and density stays on the device. Host copies happen only for I/O and
  for steps shown to be faster on the CPU.
- **Batch the FFT over bands and k points.** In `Local_operator::apply_h` SIRIUS transforms one band at a time. cuFFT accepts
  batches; the batch size is chosen from the free memory. The gain is to be measured.
- Multiply by the potential, scatter and gather are small fused kernels, not chains of tensor operations.
- Projector blocks are generated on the device from radial tables, phases and harmonics. They are stored when
  memory allows and regenerated otherwise.
- Storage for Γ-only runs (half sphere, two bands per FFT) is included from the start, because it changes the layouts. It applies to the CPU too.

## Precision

Early SCF steps may run the wavefunctions in f32, as SIRIUS does (`fp32_to_fp64_rms`), while the density, the
on-site terms and the energies stay in f64. The final steps are always f64. The kernels are therefore generic
over the real type.

## Gates

Same dataset, cutoffs, k points, convergence and hardware; the median of repeated runs is recorded.

| Gate | CPU | One GPU |
|---|---|---|
| Time of one application of H and S to a block | not above SIRIUS and QE | not above SIRIUS |
| Time to a converged SCF | not above SIRIUS and QE | not above SIRIUS |
| Peak memory | not above 1.1 × SIRIUS | not above 1.1 × SIRIUS |
| Allocations inside the Davidson loop after warm-up | none | none |

QE offers a timer for H as a whole, so the first row compares with QE by its own printed timings. SIRIUS and QE are run as unmodified programs, each with
its best thread and rank settings.

Cases: Si (small, many k points), Al or Cu (metal, dense k mesh), a transition-metal oxide (hard projectors), a slab, and a cell of several
hundred atoms at Γ. A change that breaks a gate is not merged without a recorded decision. Fast matrix-multiplication algorithms of
Strassen type are not used.

## What is missing below

Checked on 2026-12-28 (tenferro-rs fdb685c1d, tenferro-sci-rs 9f8f3f9, pencil-rs `dev` be9dd36).

| Need | State | Where |
|---|---|---|
| Batched FFT, GEMM, Cholesky, eigh on CUDA (c64, f64) | available | tenferro, tenferro-fft |
| Writing into caller buffers | GEMM yes; other operations in progress ([tenferro-rs#3349](https://github.com/tensor4all/tenferro-rs/issues/3349)) | tenferro |
| Local batched FFT that skips zero columns | missing | tenferro-fft or `pw-grid` |
| Distributed sphere FFT | missing; needed only if wave 0 says so | pencil-rs |
| MPI collectives on tensors | host point-to-point only ([tenferro-rs#2655](https://github.com/tensor4all/tenferro-rs/issues/2655)) | tenferro-mpi |
| Block Davidson for generalized problems | re-exported but not validated; one process | here (`eigen`) |
| Large distributed subspace eigenproblem | CPU version exists, tuning open ([dlinalg-rs#14](https://github.com/tensor4all/dlinalg-rs/issues/14)) | dlinalg-rs |
| User-written device kernels | [Open]: decide between tenferro extension points and own CUDA code | wave 0 |
| Distributed FFT on device buffers, GPU-aware MPI | missing; last stage, if needed | pencil-rs, tenferro-mpi |
| AMD GPUs | not supported | later |
