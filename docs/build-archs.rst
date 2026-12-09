..
  SPDX-FileCopyrightText: 2024 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

.. _build_archs:

Build architectures
===================

Currently, SeisSol needs information about the host architecture on which the code is going to run.

Besides setting the necessary compiler tuning variables (usually corresponding to ``-march=TARGET_ARCH -mtune=TARGET_ARCH``),
it also sets the code generators.

We recommend either using a ``HOST_ARCH`` that conforms to your target architecture (e.g. if you use a Zen 3 CPU, choose ``HOST_ARCH=milan``),
or to set the ``-march``, ``-mtune``, and ``-mcpu`` settings manually and use a dummy arch (e.g. ``avx2-256`` or ``avx512-512``).

CPU architectures
~~~~~~~~~~~~~~~~~

.. list-table::
   :widths: 20 40 20 20 20
   :header-rows: 1

   * - ``HOST_ARCH``
     - Architecture
     - Notes
     - CPUs (examples)
     - Usage
   * - ``noarch``
     - No architecture-specific optimizations
     - Generates plain x86-64 instructions, without SIMD instructions like SSE/AVX/AMX etc.
     -
     -
   * - ``wsm``
     - Intel Nehalem/Westmere architecture
     - Generates SSE instructions (up to SSE 3).
     - Intel Xeon v1/v0, Intel Core i3/i5/i7 ??? and 1???
     -
   * - ``snb``
     - Intel Sandy Bridge architecture
     - Generates AVX instructions.
     - Intel Xeon v2, Intel Core i3/i5/i7 2??? and 3???
     -
   * - ``hsw``
     - Intel Haswell
     - Generates AVX2 instructions.
     - Intel Xeon v3, Intel Core i3/i5/i7/i9 4??? to 14??? (mostly), AMD Zen 1 to 3
     - Older Intel CPU clusters, clusters with AMD CPUs (up to 2023)
   * - ``skx``
     - Intel Skylake-X (including Skylake-SP)
     - Generates AVX-512{F,CD,BW,DQ,VL} instructions and optimizes for the Skylake X architecture. (NOTE: Skylake desktop processors are NOT included here, unless they contain an "X" in their name, such as e.g. i9 7800X)
     - Intel Xeon v4 and onward (i.e. including the "metal"-branded Xeons), some Intel Core i9 models (check the Intel database), AMD Zen 4
     - Most CPU clusters, e.g. SuperMUC-NG (Phase 1), Frontera
   * - ``knc``
     - Intel Knight's Corner (Xeon Phi coprocessor)
     - Generates Knight's Corner-specific instructions.
     - Intel Xeon Phi coprocessor
     - (none known anymore)
   * - ``knl``
     - Intel Knight's Landing (Xeon Phi, optionally as coprocessor)
     - Generates AVX-512{F,CD,PF,ER} instructions.
     - Intel Xeon Phi coprocessor and processor
     - (none known anymore)
   * - ``naples``
     - AMD Zen 1
     - Generates AVX2 instructions optimized for Zen 1. For the kernel generators, it is deemed equivalent to ``hsw``.
     - Ryzen 1xxx series
     -
   * - ``rome``
     - AMD Zen 2
     - Generates AVX2 instructions optimized for Zen 2. For the kernel generators, it is deemed equivalent to ``hsw``.
     - Ryzen 3??? series, 7?2?, 8?2? series
     - LUMI (CPU partition)
   * - ``milan``
     - AMD Zen 3
     - Generates AVX2 instructions optimized for Zen 3. For the kernel generators, it is deemed equivalent to ``hsw``.
     - Ryzen 5??? series, 7?3?, 8?3? series
     - LUMI (GPU partition), Frontier (GPU partition)
   * - ``bergamo``
     - AMD Zen 4
     - Generates AVX512 instructions optimized for Zen 4. For the kernel generators, it is deemed equivalent to ``skx``.
     - Ryzen 7?4? series, MI300A
     -
   * - ``power9``
     - IBM PowerPC 9
     -
     -
     -
   * - ``thunderx2t99``
     - ARM ThunderX2 (ARM NEON)
     - ARM ThunderX2
     - Isambard 2
     -
   * - ``a64fx``
     - Fujitsu A64FX (ARM SVE, 512 bits)
     - Fujitsu A64FX
     - Fugaku
     -
   * - ``neon``
     - Dummy target for AARCH64 (with NEON)
     -
     -
     -
   * - ``sve128``
     - Dummy target for AARCH64, ARM SVE with 128 bits length
     -
     - Needed e.g. for the Neoverse V2 CPU
     -
   * - ``sve256``
     - Dummy target for AARCH64, ARM SVE with 256 bits length
     -
     -
     -
   * - ``sve512``
     - Dummy target for AARCH64, ARM SVE with 512 bits length
     -
     -
     -
   * - ``sve1024``
     - Dummy target for AARCH64, ARM SVE with 1024 bits length
     -
     -
     -
   * - ``sve2048``
     - Dummy target for AARCH64, ARM SVE with 2048 bits length
     -
     -
     -
   * - ``rvv128``
     - Dummy target for RISC-V 64 bit, V extension with 128 bits length
     -
     -
     -
   * - ``rvv256``
     - Dummy target for RISC-V 64 bit, V extension with 256 bits length
     -
     -
     -
   * - ``rvv512``
     - Dummy target for RISC-V 64 bit, V extension with 512 bits length
     -
     -
     -
   * - ``rvv1024``
     - Dummy target for RISC-V 64 bit, V extension with 1024 bits length
     -
     -
     -
   * - ``rvv2048``
     - Dummy target for RISC-V 64 bit, V extension with 2048 bits length
     -
     -
     -
   * - ``avx2-128``
     - Dummy target for AVX2 with 128 bits length
     -
     -
     -
   * - ``avx2-256``
     - Dummy target for AVX2 with 256 bits length
     -
     -
     -
   * - ``avx10-128``
     - Dummy target for AVX512/AVX10.1 with 128 bits length
     -
     -
     -
   * - ``avx10-256``
     - Dummy target for AVX512/AVX10.1 with 256 bits length
     -
     -
     -
   * - ``avx10-512``
     - Dummy target for AVX512/AVX10.1 with 512 bits length
     -
     -
     -
   * - ``lsx``
     - Dummy target for LoongArch LSX with 128 bits length
     -
     -
     -
   * - ``lasx``
     - Dummy target for LoongArch LASX with 256 bits length
     -
     -
     -
   * - ``apple-m1``
     - Apple M1 CPU
     -
     -
     -
   * - ``apple-m2``
     - Apple M2 CPU
     -
     -
     -
   * - ``apple-m3``
     - Apple M3 CPU
     -
     -
     -
   * - ``apple-m4``
     - Apple M4 CPU
     -
     -
     -

Note that any architecture besides x86-64, ARM/AARCH64, and PowerPC 9
is to be considered "experimental", as we have had no real hardware to test them on.
We merely provide forwards from the code generators for those other architectures.

Older x86_64 feature levels and architectures (``wsm``, ``snb``, ``knc``, ``knl``)
should still be functional, but usually rather untested.

GPU architectures
~~~~~~~~~~~~~~~~~

For GPUs, SeisSol supports two types of memory management on GPUs.

* **split**: separate host and device buffers which are synchronized for e.g. IO
* **unified**: combined host-device buffers which are transferred by the system as needed

SeisSol uses split buffers by default, also on the systems where the CPU can access the memory of the GPU freely,
i.e. the Nvidia superchips (e.g. GH200, GB200) and the AMD APUs (e.g. MI300A): separate buffers keep what the host
reads (e.g. for the outputs) apart from what the device works on. On those systems, ``SEISSOL_USM=1`` switches to
unified buffers, which saves the copies the host keeps of the data; the log of a run points this out.

The following architectures are supported:

.. list-table::
   :widths: 20 40 20 20 20
   :header-rows: 1

   * - ``DEVICE_ARCH``
     - ``DEVICE_BACKEND``
     - Architecture
     - GPUs (examples)
     - Memory default
   * - ``sm_60``
     - ``cuda``
     - Nvidia Pascal
     - Nvidia P100
     - split
   * - ``sm_61``
     - ``cuda``
     - Nvidia Pascal
     - Nvidia Geforce 1000 series, Quadro P series
     - split
   * - ``sm_70``
     - ``cuda``
     - Nvidia Volta
     - Nvidia V100
     - split
   * - ``sm_75``
     - ``cuda``
     - Nvidia Turing
     - Nvidia Geforce 2000 series, Quadro RTX series
     - split
   * - ``sm_80``
     - ``cuda``
     - Nvidia Ampere
     - Nvidia A100
     - split
   * - ``sm_86``
     - ``cuda``
     - Nvidia Ampere
     - Nvidia Geforce 3000 series, Quadro RTX A series
     - split
   * - ``sm_89``
     - ``cuda``
     - Nvidia Lovelace
     - Nvidia Geforce 4000 series, Quadro RTX Ada series
     - split
   * - ``sm_90``
     - ``cuda``
     - Nvidia Hopper
     - Nvidia H100, H200
     - split; unified possible on GH superchip
   * - ``sm_100``
     - ``cuda``
     - Nvidia Blackwell
     - Nvidia B100, B200
     - split; unified possible on GB superchip
   * - ``sm_101``
     - ``cuda``
     - Nvidia Blackwell
     - Nvidia Jetson Thor (the name of ``sm_110`` before CUDA 13)
     - (unknown)
   * - ``sm_103``
     - ``cuda``
     - Nvidia Blackwell
     - Nvidia B300
     - split; unified possible on GB superchip
   * - ``sm_107``
     - ``cuda``
     - Nvidia Blackwell
     -
     - (unknown)
   * - ``sm_110``
     - ``cuda``
     - Nvidia Blackwell
     - Nvidia Jetson Thor
     - (unknown)
   * - ``sm_120``
     - ``cuda``
     - Nvidia Blackwell
     - Nvidia Geforce 5000 series
     - split
   * - ``sm_121``
     - ``cuda``
     - Nvidia Blackwell
     - Nvidia DGX Spark
     - (unknown)
   * - ``gfx900``
     - ``hip``
     - AMD GCN 5 (Vega)
     - AMD Instinct MI25, Radeon RX Vega 56, Radeon RX Vega 64
     - split [#xnack1]_
   * - ``gfx906``
     - ``hip``
     - AMD GCN 5 (Vega), 7 nm
     - AMD Instinct MI50, Radeon (Pro) VII
     - split [#xnack1]_
   * - ``gfx908``
     - ``hip``
     - AMD CDNA 1
     - AMD Instinct MI100X
     - split [#xnack1]_
   * - ``gfx90a``
     - ``hip``
     - AMD CDNA 2
     - AMD Instinct MI210, MI250, MI250X
     - split [#xnack1]_
   * - ``gfx942``
     - ``hip``
     - AMD CDNA 3
     - AMD Instinct MI300A, MI300X
     - split [#xnack1]_; unified possible on MI300A
   * - ``gfx950``
     - ``hip``
     - AMD CDNA 4
     - AMD Instinct MI350X, MI355X
     - split [#xnack1]_
   * - ``gfx1010``
     - ``hip``
     - AMD RDNA 1
     - AMD Radeon 5000 series
     - split [#xnack1]_
   * - ``gfx1030``
     - ``hip``
     - AMD RDNA 2
     - AMD Radeon 6000 series
     - split [#xnack2]_
   * - ``gfx1100``
     - ``hip``
     - AMD RDNA 3
     - AMD Radeon 7000 series
     - split [#xnack2]_
   * - ``gfx1200``
     - ``hip``
     - AMD RDNA 4
     - AMD Radeon 9000 series
     - split [#xnack2]_
   * - ``gfx1250``
     - ``hip``
     - AMD CDNA 5
     - AMD MI455X
     - split [#xnack1]_
   * - ``gfx1251``
     - ``hip``
     - AMD CDNA 5
     - AMD MI430X
     - split [#xnack1]_
   * - ``12_60_7`` (``pvc``)
     - ``oneapi``
     - Intel Ponte Vecchio
     - Intel Data Center Max 1550
     - split

Sources:

* https://en.wikipedia.org/wiki/CUDA#GPUs_supported
* https://llvm.org/docs/AMDGPUUsage.html
* https://intel.github.io/llvm-docs/UsersManual.html

About AMD GPUs: for unified buffers to perform well, you will need to set ``HSA_XNACK=1``.

For unsupported AMD GPU architectures (e.g. ``gfx90c``), you can proceed as follows:

* compile for a compatible GPU architecture. In the case of ``gfx90c``, your best choice is ``gfx900``.
* run SeisSol with specifying the environment variable ``HSA_OVERRIDE_GFX_VERSION`` in accordance to the architecture you compiled against in the previous step. That is, you need to convert ``gfxAABC`` to a version of the form ``AA.B.C``. E.g., if you compiled for ``gfx906``, you will need to set ``HSA_OVERRIDE_GFX_VERSION=9.0.6``. Letters become numbers, akin to the hexadecimal notation, i.e. ``gfx90a`` becomes 9.0.10.

.. [#xnack1] For managed memory support to perform well, you will need to set ``HSA_XNACK=1`` as environment variable.
.. [#xnack2] Do not support managed memory.

Arch- and family-specific Nvidia targets
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

From Hopper on, an Nvidia architecture also has an *arch-specific* target, with an ``a`` appended
(``sm_90a``, ``sm_100a``, ``sm_103a``, ``sm_107a``, ``sm_110a``, ``sm_120a``, ``sm_121a``), and from Blackwell on a
*family-specific* one, with an ``f`` appended (``sm_100f``, ``sm_103f``, ``sm_107f``, ``sm_110f``, ``sm_120f``,
``sm_121f``). Code for an arch-specific target may use instructions that only this architecture has, and runs on it
alone; code for a family-specific target may use those that the whole family has, and runs on all its architectures
(e.g. ``sm_100f`` on ``sm_100``, ``sm_103`` and ``sm_107``). Code for the plain target runs on all later
architectures as well, through the PTX it carries.

All of them are valid for ``DEVICE_ARCH``. TensorForge writes the instructions of an architecture or family alone
(e.g. ``wgmma`` on ``sm_90a``, ``tcgen05`` on ``sm_100a`` and ``sm_100f``) only for these targets, if its version
knows them. Gemmforge and chainforge generate their routines for the plain target, and for an architecture they do
not know (e.g. ``sm_103``, ``sm_110``, ``sm_121``) for the newest one they know of no higher compute capability;
the compilation is for the given target all the same.

With ``DEVICE_ARCH=auto``, CMake takes the architecture of the first GPU of the system (from ``nvptx-arch``, or
else ``nvidia-smi``). For CUDA, it takes the arch-specific target of that architecture where the compute capability
is 9.0 or higher, TensorForge generates the code, and TensorForge knows the target. Give the plain target (e.g.
``sm_90``) explicitly for an executable that is to run on other GPUs as well.
