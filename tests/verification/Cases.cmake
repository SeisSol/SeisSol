# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

# The verification cases; CMakeLists.txt includes this file once for every configuration it
# registers them for, after setting what describes the configuration.

# ---------------------------------------------------------------------------
# Stage 0: does it run at all, and did it compute anything.
# ---------------------------------------------------------------------------

set(SEISSOL_WAVE_MATERIALS
    "equations=elastic|anisotropic|viscoelastic|poroelastic|acoustic|viscoacoustic")

foreach (mesh box48 skew48)
  seissol_add_minitest(
      NAME smoke-${mesh}
      MESH ${mesh}
      PARAMETERS wave.par
      STEPS 20
      REQUIRE ${SEISSOL_WAVE_MATERIALS}
      ACTIVITY "v1:1e-12"
      LABELS smoke)
endforeach()

seissol_add_minitest(
    NAME smoke-box48-mpi4
    MESH box48
    PARAMETERS wave.par
    STEPS 20
    RANKS 4
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    ACTIVITY "v1:1e-12"
    LABELS "smoke;mpi")

seissol_add_minitest(
    NAME smoke-box48-threads4
    MESH box48
    PARAMETERS wave.par
    STEPS 20
    THREADS 4
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    ACTIVITY "v1:1e-12"
    LABELS "smoke;threads")

# With a time step far beyond the largest stable one, the waves grow until they are infinite. That
# ends the run at the next output of the energies, which have been finite before.
seissol_add_minitest(
    NAME unstable-box48-mpi4
    MESH box48
    PARAMETERS wave.par
    STEPS 1000
    TIMESTEP 0.015625
    RANKS 4
    SET "Discretization.CFL=1000"
        "Output.ReceiverOutput=0"
        "Output.EnergyOutput=1"
        "Output.EnergyOutputInterval=0.15625"
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    EXPECT_FAILURE "Detected Inf/NaN .* in the wave field at time [^ ]+ s: in [1-9][0-9]* of 48 cells.* At time [^ ]+ s, all values were finite"
    LABELS "smoke;mpi")

# The mesh of box48 in other units and at another place, which the displacement and the scaling
# of the mesh put right, for the time steps of the cells as well.
seissol_add_minitest(
    NAME smoke-box48-scaled
    MESH box48-small
    PARAMETERS wave.par
    STEPS 20
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    SET "MeshNml.Displacement=0.5 -0.25 1.0"
        "MeshNml.ScalingMatrixX=1024 0 0"
        "MeshNml.ScalingMatrixY=0 1024 0"
        "MeshNml.ScalingMatrixZ=0 0 1024"
    ACTIVITY "v1:1e-12"
    NO_SNAPSHOT
    LABELS smoke)

# The task graph on the host, through two epochs (the receivers write after 10 of the 20 steps),
# whose halo exchange runs in detached tasks. With a single thread per rank, each epoch is a
# parallel region of one thread; the OpenMP runtimes of LLVM and Intel lose count of the tasks
# there, so that SeisSol keeps the static schedule with them.
seissol_add_minitest(
    NAME smoke-box48-taskgraph-mpi2
    MESH box48
    PARAMETERS wave.par
    STEPS 20
    RANKS 2
    SET "Output.ReceiverOutputInterval=0.0006103515625"
    ENV "SEISSOL_HOST_TASK_GRAPH=1"
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    ACTIVITY "v1:1e-12"
    LABELS "smoke;mpi;taskgraph")
seissol_add_minitest(
    NAME smoke-box48-taskgraph-mpi2-threads2
    MESH box48
    PARAMETERS wave.par
    STEPS 20
    RANKS 2
    THREADS 2
    SET "Output.ReceiverOutputInterval=0.0006103515625"
    ENV "SEISSOL_HOST_TASK_GRAPH=1"
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    ACTIVITY "v1:1e-12"
    LABELS "smoke;mpi;threads;taskgraph")

# The outputs of the wave field and of the free surface, against receivers at
# their points; on box48-relabel, where the free surface takes every side of a
# cell. On two ranks, each writes its part of the output.
seissol_add_output_check(
    NAME output-box48
    MESH box48-relabel
    TOLERANCE 1e-10
    SINGLE_TOLERANCE 1e-4
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    LABELS smoke)
seissol_add_output_check(
    NAME output-box48-mpi2
    MESH box48-relabel
    RANKS 2
    TOLERANCE 1e-10
    SINGLE_TOLERANCE 1e-4
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    LABELS "smoke;mpi")
# a checkpoint carries the time integrals and the displacements
seissol_add_output_check(
    NAME output-box48-restart
    MESH box48-relabel
    RESTART 8
    TOLERANCE 1e-10
    SINGLE_TOLERANCE 1e-4
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    LABELS "smoke;checkpoint")
# with local time stepping, every cell adds up its own time steps
seissol_add_output_check(
    NAME output-box48-lts
    MESH box48-lts
    LTS
    TOLERANCE 0.1
    SINGLE_TOLERANCE 0.1
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    LABELS "smoke;lts")

# plasticity is a runtime switch, so it needs no separate build. Under the
# parameters of material-plastic.yaml, the wave of the case stays elastic: it
# reaches less than 1 Pa, where the material yields at about 5 MPa. The case
# takes those of plasticity-weak.yaml, under which it yields, and the plastic
# strain relaxes within a step, so that yielding shows.
seissol_add_minitest(
    NAME smoke-skew48-plasticity
    MESH skew48
    PARAMETERS wave.par
    MATERIAL material-plastic.yaml
    STEPS 20
    REQUIRE equations=elastic
    SET "equations.Plasticity=1" "equations.Tv=6.103515625e-05"
        "equations.PlasticityFileName='plasticity-weak.yaml'"
    FILES plasticity-weak.yaml
    ACTIVITY "v1:1e-12"
    LABELS "smoke;plasticity")

# A uniform stress beyond the yield relaxes towards it by exp(-dt / Tv) in every
# step, which plasticity-relaxation holds to rounding, over eight relaxation
# times and in a single step each
seissol_add_plastic_relaxation(NAME plasticity-relaxation SET "equations.Tv=4.8828125e-04")
seissol_add_plastic_relaxation(NAME plasticity-relaxation-instant STEPS 8
                               SET "equations.Tv=7.62939453125e-06")
# A planar wave through Drucker-Prager parameters without a yield relaxes as in
# a Maxwell body, with Tv a quarter of the period of its S wave; its stresses
# fall to a seventh over the 512 steps, and the split of the steps leaves them
# by 0.3 per cent. The 512 steps take minutes in the unoptimized build of the
# coverage job and in the emulated ones, as those of the label convergence do,
# which they leave out; the CPU CI runs them.
seissol_add_plastic_wave(NAME plasticity-wave TV 7.8125e-03 LABELS convergence)

# the time mirror makes the waves four times as fast from step 5 to step 15, and
# the time steps four times as short: the 10 steps between become 40, so that
# the 48 cells take 50 steps. Without the shorter steps, they would take 20, at
# four times the CFL limit.
seissol_add_minitest(
    NAME itm-box48
    MESH box48
    PARAMETERS wave.par
    STEPS 20
    REQUIRE equations=elastic
    SET "equations.itmenable=1" "equations.itmstartingtime=3.0517578125e-04"
        "equations.itmtime=6.103515625e-04" "equations.itmvelocityscalingfactor=4"
    ACTIVITY "v1:1e-12"
    EXPECT_SUMMARY "simulation.cellUpdates=2400"
    LABELS "smoke;itm")
# on several ranks, the materials beyond the borders between them change as well
seissol_add_minitest(
    NAME itm-box48-mpi4
    MESH box48
    PARAMETERS wave.par
    STEPS 20
    RANKS 4
    REQUIRE equations=elastic
    SET "equations.itmenable=1" "equations.itmstartingtime=3.0517578125e-04"
        "equations.itmtime=6.103515625e-04" "equations.itmvelocityscalingfactor=4"
    ACTIVITY "v1:1e-12"
    NO_SNAPSHOT
    LABELS "smoke;itm;mpi")
seissol_add_comparison(
    NAME bitwise-itm-box48-mpi4
    REFERENCE itm-box48
    CANDIDATE itm-box48-mpi4
    TOLERANCE 0
    LABELS "bitwise;itm;mpi")

# without a fault file, the rupture is off, and the faces of the fault are
# faces as any other
seissol_add_minitest(
    NAME smoke-fault48
    MESH fault48
    PARAMETERS wave.par
    STEPS 20
    REQUIRE equations=elastic
    ACTIVITY "v1:1e-12"
    LABELS "smoke;dr")
# without a friction law the fault is welded: NoFault passes the traction of
# the continuous-contact state through unchanged. The fault file keeps the
# rupture on (see fault-welded.yaml).
set(SEISSOL_WELDED "DynamicRupture.FL=0" "DynamicRupture.ModelFileName='fault-welded.yaml'")
seissol_add_minitest(
    NAME smoke-fault48-welded
    MESH fault48
    PARAMETERS wave.par
    STEPS 20
    REQUIRE equations=elastic
    SET ${SEISSOL_WELDED}
    FILES fault-welded.yaml
    ACTIVITY "v1:1e-12"
    NO_SNAPSHOT
    LABELS "smoke;dr")

# the Dirichlet faces drive a wave into the body at rest; their setup takes the
# nodes of the faces, which the fused configurations lay out differently
seissol_add_minitest(
    NAME smoke-box48-dirichlet
    MESH box48-dirichlet
    PARAMETERS wave.par
    STEPS 20
    SET "IniCondition.cICType='Zero'" "equations.BoundaryFileName='boundary-v1.yaml'"
    FILES boundary-v1.yaml
    REQUIRE equations=elastic
    ACTIVITY "v1:1e-12"
    LABELS smoke)

# ---------------------------------------------------------------------------
# Stage 1: invariants that need no reference data.
#
# A zero state without sources has to stay exactly zero. Every linear operator
# maps zero to zero whatever its sign or rotation, so this does not test the
# mathematics of a boundary condition; it tests that nothing is injected and
# that every operator is finite, since 0 * NaN is NaN. That covers
# uninitialised buffers and halos, material parameters missing in some cell,
# boundary data that is not zero, and nonlinear updates that act on a state
# they should leave alone.
# ---------------------------------------------------------------------------

set(SEISSOL_ZERO_STATE "IniCondition.cICType='Zero'")

foreach (mesh box6 box6-outflow box6-mixed box48 skew48 periodic162 mat48)
  seissol_add_minitest(
      NAME null-${mesh}
      MESH ${mesh}
      PARAMETERS wave.par
      STEPS 20
      SET ${SEISSOL_ZERO_STATE}
      REQUIRE ${SEISSOL_WAVE_MATERIALS}
      EXPECT_ZERO
      LABELS null)
endforeach()

# halos and the threaded paths are where uninitialised memory hides
seissol_add_minitest(
    NAME null-skew48-mpi4
    MESH skew48
    PARAMETERS wave.par
    STEPS 20
    RANKS 4
    SET ${SEISSOL_ZERO_STATE}
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    EXPECT_ZERO
    LABELS "null;mpi")

seissol_add_minitest(
    NAME null-skew48-threads4
    MESH skew48
    PARAMETERS wave.par
    STEPS 20
    THREADS 4
    SET ${SEISSOL_ZERO_STATE}
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    EXPECT_ZERO
    LABELS "null;threads")

foreach (mesh box6-fsg box6-fsg2)
  seissol_add_minitest(
      NAME null-${mesh}
      MESH ${mesh}
      PARAMETERS wave.par
      STEPS 20
      SET ${SEISSOL_ZERO_STATE}
      MATERIAL material-ocean-layer.yaml
      REQUIRE "equations=elastic|viscoelastic|acoustic|viscoacoustic"
      EXPECT_ZERO
      LABELS "null;fsg")
endforeach()
# with a solid behind its surface, which has to have no shear modulus
seissol_add_minitest(
    NAME refused-fsg-solid
    MESH box6-fsg
    PARAMETERS wave.par
    STEPS 20
    REQUIRE "equations=elastic|viscoelastic"
    EXPECT_FAILURE "vanishing shear modulus"
    LABELS "smoke;fsg;refused")
# and a material that can have such cells at all
seissol_add_minitest(
    NAME reject-box6-fsg-material
    MESH box6-fsg
    PARAMETERS wave.par
    STEPS 1
    REQUIRE "equations=anisotropic|poroelastic"
    EXPECT_FAILURE "freeSurfaceGravity: not defined for material"
    LABELS "smoke;fsg")

# The free surface with gravity on a fluid. One that attenuates, with quality factors as good as
# infinite (material-ocean-layer.yaml), has to move as the one without attenuation: that of the
# configuration of the same order, in the same precision or, if the build has none, in double
# precision.
set(SEISSOL_GRAVITY_BOX
    MESH box6-fsg
    PARAMETERS wave.par
    MATERIAL material-ocean-layer.yaml
    STEPS 64
    SET "equations.GravitationalAcceleration=1.0e6"
        "Output.EnergyOutput=1"
        "Output.EnergyOutputInterval=9.765625e-04"
    NO_SNAPSHOT
    ACTIVITY "v1:1e-12"
    LABELS "smoke;fsg")
seissol_add_minitest(
    NAME gravity-box6
    ${SEISSOL_GRAVITY_BOX}
    REQUIRE "equations=elastic|viscoelastic|acoustic|viscoacoustic")
if (SEISSOL_VERIFICATION_CONFIG MATCHES "^visco(elastic|acoustic)-m[0-9]+-(o[0-9]+)-(f[0-9]+)(.*)$")
  set(lossless ${CMAKE_MATCH_1}-${CMAKE_MATCH_2}-${CMAKE_MATCH_3}${CMAKE_MATCH_4})
  if (NOT lossless IN_LIST SEISSOL_CONFIG_NAMES)
    set(lossless ${CMAKE_MATCH_1}-${CMAKE_MATCH_2}-f64${CMAKE_MATCH_4})
  endif()
  seissol_add_minitest(
      NAME gravity-box6-lossless
      ${SEISSOL_GRAVITY_BOX}
      SET "equations.Configuration='${lossless}'"
      REQUIRE configurations=${lossless})
  seissol_add_comparison(
      NAME limit-gravity-box6
      REFERENCE gravity-box6-lossless
      CANDIDATE gravity-box6
      TOLERANCE 1e-9
      SINGLE_TOLERANCE 1e-5
      SCALE vector
      LABELS "identity;fsg")
endif()

# the initial stress is hydrostatic and below yield, so the plasticity update
# must leave a zero perturbation untouched
seissol_add_minitest(
    NAME null-skew48-plasticity
    MESH skew48
    PARAMETERS wave.par
    MATERIAL material-plastic.yaml
    STEPS 20
    SET ${SEISSOL_ZERO_STATE} "equations.Plasticity=1"
    REQUIRE equations=elastic
    EXPECT_ZERO
    LABELS "null;plasticity")

# ---------------------------------------------------------------------------
# Stage 1: hold runs against each other. The receiver output carries about
# sixteen digits, so it can support a claim of identity.
# ---------------------------------------------------------------------------

seissol_add_comparison(
    NAME bitwise-box48-mpi4
    REFERENCE smoke-box48
    CANDIDATE smoke-box48-mpi4
    TOLERANCE 0
    LABELS "bitwise;mpi")

seissol_add_comparison(
    NAME bitwise-box48-threads4
    REFERENCE smoke-box48
    CANDIDATE smoke-box48-threads4
    TOLERANCE 0
    LABELS "bitwise;threads")

seissol_add_comparison(
    NAME bitwise-box48-scaled
    REFERENCE smoke-box48
    CANDIDATE smoke-box48-scaled
    TOLERANCE 0
    LABELS bitwise)

foreach (suffix IN ITEMS "" "-threads2")
  seissol_add_comparison(
      NAME bitwise-box48-taskgraph-mpi2${suffix}
      REFERENCE smoke-box48
      CANDIDATE smoke-box48-taskgraph-mpi2${suffix}
      TOLERANCE 0
      LABELS "bitwise;mpi;taskgraph")
endforeach()

# The copy and interior cells of each cluster in one layer (SEISSOL_ICCOMBINE, with a threshold
# above the cells of any cluster here, see combineCopyInterior), with the ghost clusters of four
# ranks: the same run, bit for bit.
seissol_add_minitest(
    NAME smoke-box48-iccombine-mpi4
    MESH box48
    PARAMETERS wave.par
    STEPS 20
    RANKS 4
    ENV "SEISSOL_ICCOMBINE=1000000"
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    ACTIVITY "v1:1e-12"
    LABELS "smoke;mpi")
seissol_add_comparison(
    NAME bitwise-box48-iccombine-mpi4
    REFERENCE smoke-box48
    CANDIDATE smoke-box48-iccombine-mpi4
    TOLERANCE 0
    LABELS "bitwise;mpi")
# the same with the choice by measurement (SEISSOL_ICCOMBINE=auto): the proxy and the links to the
# neighbor ranks decide per cluster, which leaves the results as they are
seissol_add_minitest(
    NAME smoke-box48-iccombine-auto-mpi4
    MESH box48
    PARAMETERS wave.par
    STEPS 20
    RANKS 4
    ENV "SEISSOL_ICCOMBINE=auto"
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    ACTIVITY "v1:1e-12"
    LABELS "smoke;mpi")
seissol_add_comparison(
    NAME bitwise-box48-iccombine-auto-mpi4
    REFERENCE smoke-box48
    CANDIDATE smoke-box48-iccombine-auto-mpi4
    TOLERANCE 0
    LABELS "bitwise;mpi")

# Along the time stepping plan (SEISSOL_TIMESTEPPING_PLAN, see TimeManager::followPlan), with the
# ghost clusters of two ranks, through two epochs: the same run, bit for bit.
seissol_add_minitest(
    NAME smoke-box48-plan-mpi2
    MESH box48
    PARAMETERS wave.par
    STEPS 20
    RANKS 2
    SET "Output.ReceiverOutputInterval=0.0006103515625"
    ENV "SEISSOL_TIMESTEPPING_PLAN=1"
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    ACTIVITY "v1:1e-12"
    LABELS "smoke;mpi;plan")

seissol_add_comparison(
    NAME bitwise-box48-plan-mpi2
    REFERENCE smoke-box48
    CANDIDATE smoke-box48-plan-mpi2
    TOLERANCE 0
    LABELS "bitwise;mpi;plan")

# A fault whose rupture is off is no fault at all: fault48 and box48 are the
# same mesh apart from the tag on the plane x = 0.
seissol_add_comparison(
    NAME identity-fault48-off
    REFERENCE smoke-box48
    CANDIDATE smoke-fault48
    TOLERANCE 0
    LABELS "identity;dr")
# A welded fault is the absence of a fault: the rupture quadrature is exact for
# the polynomial degrees involved, so the two runs differ by rounding only,
# relative to the largest value of a column, as a value that passes through
# zero magnifies its rounding beyond any bound: by 1.3e-12 in double precision,
# 5e-5 in single. A sign or rotation error in the rupture flux gives a
# difference of order one.
set(SEISSOL_WELDED_ROUNDING 1e-10)
set(SEISSOL_WELDED_ROUNDING_SINGLE 1e-3)
seissol_add_comparison(
    NAME identity-fault48-nofault
    REFERENCE smoke-box48
    CANDIDATE smoke-fault48-welded
    TOLERANCE ${SEISSOL_WELDED_ROUNDING}
    SINGLE_TOLERANCE ${SEISSOL_WELDED_ROUNDING_SINGLE}
    SCALE column
    LABELS "identity;dr")

# ---------------------------------------------------------------------------
# Stage 1: numerical fluxes. The mixed flux with the parts of another flux is
# that flux, and a face map whose rules give every regular face a flux
# (facemap-rusanov.yaml) does what the parameter file does, bit for bit. The
# snapshot of the Rusanov flux shows that the flux of the parameters counts.
# ---------------------------------------------------------------------------

set(SEISSOL_RUSANOV "equations.numflux='rusanov'" "equations.numfluxnearfault='rusanov'")

seissol_add_minitest(
    NAME smoke-skew48-rusanov
    MESH skew48
    PARAMETERS wave.par
    STEPS 20
    SET ${SEISSOL_RUSANOV}
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    ACTIVITY "v1:1e-12"
    LABELS "smoke;flux")
seissol_add_minitest(
    NAME smoke-skew48-mixed-rusanov
    MESH skew48
    PARAMETERS wave.par
    STEPS 20
    SET "equations.numflux='mixed'" "equations.fluxrpart=1"
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    ACTIVITY "v1:1e-12"
    NO_SNAPSHOT
    LABELS "smoke;flux")
seissol_add_comparison(
    NAME bitwise-skew48-mixed-rusanov
    REFERENCE smoke-skew48-rusanov
    CANDIDATE smoke-skew48-mixed-rusanov
    TOLERANCE 0
    LABELS "bitwise;flux")
seissol_add_minitest(
    NAME smoke-skew48-mixed-godunov
    MESH skew48
    PARAMETERS wave.par
    STEPS 20
    SET "equations.numflux='mixed'" "equations.fluxgpart=1"
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    ACTIVITY "v1:1e-12"
    NO_SNAPSHOT
    LABELS "smoke;flux")
seissol_add_comparison(
    NAME bitwise-skew48-mixed-godunov
    REFERENCE smoke-skew48
    CANDIDATE smoke-skew48-mixed-godunov
    TOLERANCE 0
    LABELS "bitwise;flux")
seissol_add_minitest(
    NAME smoke-skew48-facemap-mpi4
    MESH skew48
    PARAMETERS wave.par
    STEPS 20
    RANKS 4
    SET "MeshNml.FaceMapFile='facemap-rusanov.yaml'"
    FILES facemap-rusanov.yaml
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    ACTIVITY "v1:1e-12"
    LABELS "smoke;mpi;flux")
seissol_add_comparison(
    NAME bitwise-skew48-facemap-mpi4
    REFERENCE smoke-skew48-rusanov
    CANDIDATE smoke-skew48-facemap-mpi4
    TOLERANCE 0
    LABELS "bitwise;mpi;flux")

# ---------------------------------------------------------------------------
# Stage 1: simulation copies. Twice as many simulations as the configuration
# fuses are held by two copies of every cell. Each simulation has to carry a
# wave of its own, a zero state has to stay zero in every copy, and the copies
# exchange their halos as the cells do.
# ---------------------------------------------------------------------------

math(EXPR SEISSOL_COPIES_SIMULATIONS "2 * ${SEISSOL_CAP_SIMULATIONS}")

seissol_add_minitest(
    NAME smoke-box48-copies
    MESH box48
    PARAMETERS wave.par
    STEPS 20
    SET "equations.SimCount=${SEISSOL_COPIES_SIMULATIONS}"
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    ACTIVITY "v1:1e-12"
    NO_SNAPSHOT
    LABELS "smoke;copies")

seissol_add_minitest(
    NAME smoke-box48-copies-mpi4
    MESH box48
    PARAMETERS wave.par
    STEPS 20
    RANKS 4
    SET "equations.SimCount=${SEISSOL_COPIES_SIMULATIONS}"
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    ACTIVITY "v1:1e-12"
    LABELS "smoke;mpi;copies")

seissol_add_minitest(
    NAME null-skew48-copies-mpi4
    MESH skew48
    PARAMETERS wave.par
    STEPS 20
    RANKS 4
    SET ${SEISSOL_ZERO_STATE} "equations.SimCount=${SEISSOL_COPIES_SIMULATIONS}"
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    EXPECT_ZERO
    LABELS "null;mpi;copies")

seissol_add_comparison(
    NAME bitwise-box48-copies-mpi4
    REFERENCE smoke-box48-copies
    CANDIDATE smoke-box48-copies-mpi4
    TOLERANCE 0
    LABELS "bitwise;mpi;copies")

# The copies hold their simulations as the fused simulations of a cell hold
# theirs. The waves of a run are offset in phase by 2 pi s / S for its S
# simulations, so the simulation 2s of the run of the copies carries the wave
# of the simulation s of the run of the fused ones only, whichever copy and
# which fused simulation of it holds it.
set(SEISSOL_COPIES_OF_FUSED "")
math(EXPR _copies_last "${SEISSOL_CAP_SIMULATIONS} - 1")
foreach (_copies_simulation RANGE ${_copies_last})
  math(EXPR _copies_candidate "2 * ${_copies_simulation}")
  list(APPEND SEISSOL_COPIES_OF_FUSED "${_copies_simulation}:${_copies_candidate}")
endforeach()
seissol_add_comparison(
    NAME bitwise-box48-copies-fused
    REFERENCE smoke-box48
    CANDIDATE smoke-box48-copies
    TOLERANCE 0
    SIMULATIONS ${SEISSOL_COPIES_OF_FUSED}
    LABELS "bitwise;copies")

# A copy of the cells has the material of the simulations it holds. In a run
# whose second copy takes another material, the simulations of each copy are
# those of the run whose copies all take its material: their waves are set up
# with it, travel at its speeds, and meet the cells of their own copy only.
seissol_add_minitest(
    NAME smoke-box48-copies-soft
    MESH box48
    PARAMETERS wave.par
    MATERIAL material-elastic-soft.yaml
    STEPS 20
    SET "equations.SimCount=${SEISSOL_COPIES_SIMULATIONS}"
    REQUIRE equations=elastic
    ACTIVITY "v1:1e-12"
    NO_SNAPSHOT
    LABELS "smoke;copies")
set(SEISSOL_COPIES_MATERIALS "equations.SimCount=${SEISSOL_COPIES_SIMULATIONS}")
set(SEISSOL_COPIES_FIRST "")
set(SEISSOL_COPIES_SECOND "")
math(EXPR _copies_last "${SEISSOL_COPIES_SIMULATIONS} - 1")
foreach (_copies_simulation RANGE ${_copies_last})
  if (_copies_simulation LESS SEISSOL_CAP_SIMULATIONS)
    list(APPEND SEISSOL_COPIES_FIRST "${_copies_simulation}:${_copies_simulation}")
  else()
    list(APPEND SEISSOL_COPIES_MATERIALS
         "equations.MaterialFileName${_copies_simulation}='material-elastic-soft.yaml'")
    list(APPEND SEISSOL_COPIES_SECOND "${_copies_simulation}:${_copies_simulation}")
  endif()
endforeach()
seissol_add_minitest(
    NAME smoke-box48-copies-materials
    MESH box48
    PARAMETERS wave.par
    STEPS 20
    SET ${SEISSOL_COPIES_MATERIALS}
    FILES material-elastic-soft.yaml
    REQUIRE equations=elastic
    ACTIVITY "v1:1e-12"
    NO_SNAPSHOT
    LABELS "smoke;copies")
seissol_add_comparison(
    NAME bitwise-box48-copies-materials-first
    REFERENCE smoke-box48-copies
    CANDIDATE smoke-box48-copies-materials
    TOLERANCE 0
    SIMULATIONS ${SEISSOL_COPIES_FIRST}
    LABELS "bitwise;copies")
seissol_add_comparison(
    NAME bitwise-box48-copies-materials-second
    REFERENCE smoke-box48-copies-soft
    CANDIDATE smoke-box48-copies-materials
    TOLERANCE 0
    SIMULATIONS ${SEISSOL_COPIES_SECOND}
    LABELS "bitwise;copies")

# An easi initial condition per simulation: every second simulation starts
# from the other state, in both copies of the cells and in the fused
# simulations of each. The runs whose simulations all start from the one or
# the other state hold them alike.
set(SEISSOL_EASI_STATE "IniCondition.cICType='easi'" "IniCondition.hasTime=0"
    "equations.SimCount=${SEISSOL_COPIES_SIMULATIONS}")
foreach (_copies_axis x y)
  seissol_add_minitest(
      NAME easi-box48-copies-${_copies_axis}
      MESH box48
      PARAMETERS wave.par
      STEPS 20
      SET ${SEISSOL_EASI_STATE} "IniCondition.filename='inicondition-${_copies_axis}.yaml'"
      FILES inicondition-${_copies_axis}.yaml
      REQUIRE equations=elastic
      ACTIVITY "v1|v2:1e-12"
      NO_SNAPSHOT
      LABELS "smoke;copies")
endforeach()
set(SEISSOL_COPIES_STATES ${SEISSOL_EASI_STATE} "IniCondition.filename='inicondition-x.yaml'")
set(SEISSOL_COPIES_EVEN "")
set(SEISSOL_COPIES_ODD "")
math(EXPR _copies_last "${SEISSOL_COPIES_SIMULATIONS} - 1")
foreach (_copies_simulation RANGE ${_copies_last})
  math(EXPR _copies_odd "${_copies_simulation} % 2")
  if (_copies_odd)
    list(APPEND SEISSOL_COPIES_STATES
         "IniCondition.filename${_copies_simulation}='inicondition-y.yaml'")
    list(APPEND SEISSOL_COPIES_ODD "${_copies_simulation}:${_copies_simulation}")
  else()
    list(APPEND SEISSOL_COPIES_EVEN "${_copies_simulation}:${_copies_simulation}")
  endif()
endforeach()
seissol_add_minitest(
    NAME easi-box48-copies-states
    MESH box48
    PARAMETERS wave.par
    STEPS 20
    SET ${SEISSOL_COPIES_STATES}
    FILES inicondition-x.yaml inicondition-y.yaml
    REQUIRE equations=elastic
    ACTIVITY "v1|v2:1e-12"
    NO_SNAPSHOT
    LABELS "smoke;copies")
seissol_add_comparison(
    NAME bitwise-box48-copies-states-x
    REFERENCE easi-box48-copies-x
    CANDIDATE easi-box48-copies-states
    TOLERANCE 0
    SIMULATIONS ${SEISSOL_COPIES_EVEN}
    LABELS "bitwise;copies")
seissol_add_comparison(
    NAME bitwise-box48-copies-states-y
    REFERENCE easi-box48-copies-y
    CANDIDATE easi-box48-copies-states
    TOLERANCE 0
    SIMULATIONS ${SEISSOL_COPIES_ODD}
    LABELS "bitwise;copies")

# An easi boundary condition per simulation: the Dirichlet faces of every
# second simulation take the other constant terms, in both copies of the
# cells and in the fused simulations of each, which share the map of their
# faces. The runs whose simulations all take the one or the other condition
# hold them alike.
set(SEISSOL_DIRICHLET ${SEISSOL_ZERO_STATE} "equations.SimCount=${SEISSOL_COPIES_SIMULATIONS}")
foreach (_copies_quantity v1 v2)
  seissol_add_minitest(
      NAME dirichlet-box48-copies-${_copies_quantity}
      MESH box48-dirichlet
      PARAMETERS wave.par
      STEPS 20
      SET ${SEISSOL_DIRICHLET} "equations.BoundaryFileName='boundary-${_copies_quantity}.yaml'"
      FILES boundary-${_copies_quantity}.yaml
      REQUIRE equations=elastic
      ACTIVITY "v1|v2:1e-12"
      NO_SNAPSHOT
      LABELS "smoke;copies")
endforeach()
set(SEISSOL_COPIES_BOUNDARIES ${SEISSOL_DIRICHLET}
    "equations.BoundaryFileName='boundary-v1.yaml'")
math(EXPR _copies_last "${SEISSOL_COPIES_SIMULATIONS} - 1")
foreach (_copies_simulation RANGE ${_copies_last})
  math(EXPR _copies_odd "${_copies_simulation} % 2")
  if (_copies_odd)
    list(APPEND SEISSOL_COPIES_BOUNDARIES
         "equations.BoundaryFileName${_copies_simulation}='boundary-v2.yaml'")
  endif()
endforeach()
seissol_add_minitest(
    NAME dirichlet-box48-copies-terms
    MESH box48-dirichlet
    PARAMETERS wave.par
    STEPS 20
    SET ${SEISSOL_COPIES_BOUNDARIES}
    FILES boundary-v1.yaml boundary-v2.yaml
    REQUIRE equations=elastic
    ACTIVITY "v1|v2:1e-12"
    NO_SNAPSHOT
    LABELS "smoke;copies")
seissol_add_comparison(
    NAME bitwise-box48-copies-terms-v1
    REFERENCE dirichlet-box48-copies-v1
    CANDIDATE dirichlet-box48-copies-terms
    TOLERANCE 0
    SIMULATIONS ${SEISSOL_COPIES_EVEN}
    LABELS "bitwise;copies")
seissol_add_comparison(
    NAME bitwise-box48-copies-terms-v2
    REFERENCE dirichlet-box48-copies-v2
    CANDIDATE dirichlet-box48-copies-terms
    TOLERANCE 0
    SIMULATIONS ${SEISSOL_COPIES_ODD}
    LABELS "bitwise;copies")
# the faces of the simulations fused into a cell share the map of their
# condition, so their conditions cannot differ in it
seissol_add_minitest(
    NAME dirichlet-box48-fused-maps
    MESH box48-dirichlet
    PARAMETERS wave.par
    STEPS 20
    SET ${SEISSOL_ZERO_STATE} "equations.BoundaryFileName='boundary-v1.yaml'"
        "equations.BoundaryFileName1='boundary-mirror.yaml'"
    FILES boundary-v1.yaml boundary-mirror.yaml
    REQUIRE equations=elastic "fused>=2"
    EXPECT_FAILURE "can differ in their constant terms only"
    LABELS "smoke;copies")

# the simulations fused into a cell share its material, so they cannot name
# different files
seissol_add_minitest(
    NAME smoke-box48-fused-materials
    MESH box48
    PARAMETERS wave.par
    STEPS 20
    SET "equations.MaterialFileName1='material-elastic-soft.yaml'"
    FILES material-elastic-soft.yaml
    REQUIRE equations=elastic "fused>=2"
    EXPECT_FAILURE "are fused into the same cell"
    LABELS "smoke;copies")

# A plasticity file per simulation: every second simulation takes parameters
# under which the wave yields, in both copies of the cells and in the fused
# simulations of each. The runs whose simulations all take the one or the other
# parameters hold them alike. The plastic strain relaxes within a step, so that
# yielding shows.
set(SEISSOL_COPIES_PLASTICITY "equations.Plasticity=1" "equations.Tv=6.103515625e-05"
    "equations.SimCount=${SEISSOL_COPIES_SIMULATIONS}")
seissol_add_minitest(
    NAME plasticity-skew48-copies
    MESH skew48
    PARAMETERS wave.par
    MATERIAL material-plastic.yaml
    STEPS 20
    SET ${SEISSOL_COPIES_PLASTICITY}
    REQUIRE equations=elastic
    ACTIVITY "v1:1e-12"
    NO_SNAPSHOT
    LABELS "plasticity;copies")
# a simulation without a plasticity file of its own takes the one of the first simulation
set(SEISSOL_COPIES_WEAK ${SEISSOL_COPIES_PLASTICITY}
    "equations.PlasticityFileName='plasticity-weak.yaml'")
math(EXPR _copies_last "${SEISSOL_COPIES_SIMULATIONS} - 1")
seissol_add_minitest(
    NAME plasticity-skew48-copies-weak
    MESH skew48
    PARAMETERS wave.par
    MATERIAL material-plastic.yaml
    STEPS 20
    SET ${SEISSOL_COPIES_WEAK}
    FILES plasticity-weak.yaml
    REQUIRE equations=elastic
    ACTIVITY "v1:1e-12"
    NO_SNAPSHOT
    LABELS "plasticity;copies")
set(SEISSOL_COPIES_PLASTICITIES ${SEISSOL_COPIES_PLASTICITY})
foreach (_copies_simulation RANGE ${_copies_last})
  math(EXPR _copies_odd "${_copies_simulation} % 2")
  if (_copies_odd)
    list(APPEND SEISSOL_COPIES_PLASTICITIES
         "equations.PlasticityFileName${_copies_simulation}='plasticity-weak.yaml'")
  endif()
endforeach()
seissol_add_minitest(
    NAME plasticity-skew48-copies-parameters
    MESH skew48
    PARAMETERS wave.par
    MATERIAL material-plastic.yaml
    STEPS 20
    SET ${SEISSOL_COPIES_PLASTICITIES}
    FILES plasticity-weak.yaml
    REQUIRE equations=elastic
    ACTIVITY "v1:1e-12"
    NO_SNAPSHOT
    LABELS "plasticity;copies")
seissol_add_comparison(
    NAME bitwise-skew48-copies-parameters-strong
    REFERENCE plasticity-skew48-copies
    CANDIDATE plasticity-skew48-copies-parameters
    TOLERANCE 0
    SIMULATIONS ${SEISSOL_COPIES_EVEN}
    LABELS "bitwise;plasticity;copies")
seissol_add_comparison(
    NAME bitwise-skew48-copies-parameters-weak
    REFERENCE plasticity-skew48-copies-weak
    CANDIDATE plasticity-skew48-copies-parameters
    TOLERANCE 0
    SIMULATIONS ${SEISSOL_COPIES_ODD}
    LABELS "bitwise;plasticity;copies")

# Point sources are dealt out to the simulations of a run in turn, and the copy
# of the cells that holds the simulation of a source takes it, with the density
# of its material. source-s{fused}.fsrm has a source for every fused
# simulation, source-copies-s{fused}.fsrm the same sources twice over (see
# sources.py): the simulations s and fused + s of the run of two copies carry
# the wave of the simulation s of the run of the fused simulations alone, which
# no other simulation carries. Where the second copy of the cells is denser,
# its simulations are those of the run whose copies all are.
set(SEISSOL_SOURCES ${SEISSOL_ZERO_STATE} "SourceType.Type=50")
set(SEISSOL_COPIES_SOURCES ${SEISSOL_SOURCES} "equations.SimCount=${SEISSOL_COPIES_SIMULATIONS}"
    "SourceType.FileName='source-copies-s{fused}.fsrm'")
seissol_add_minitest(
    NAME source-box48
    MESH box48
    PARAMETERS wave.par
    STEPS 20
    SET ${SEISSOL_SOURCES} "SourceType.FileName='source-s{fused}.fsrm'"
    FILES source-s{fused}.fsrm
    REQUIRE equations=elastic|poroelastic
    ACTIVITY "v1|v2|v3:1e-12"
    LABELS "smoke;source")
seissol_add_minitest(
    NAME source-box48-copies
    MESH box48
    PARAMETERS wave.par
    STEPS 20
    SET ${SEISSOL_COPIES_SOURCES}
    FILES source-copies-s{fused}.fsrm
    REQUIRE equations=elastic
    ACTIVITY "v1|v2|v3:1e-12"
    NO_SNAPSHOT
    LABELS "smoke;source;copies")
seissol_add_minitest(
    NAME source-box48-copies-mpi4
    MESH box48
    PARAMETERS wave.par
    STEPS 20
    RANKS 4
    SET ${SEISSOL_COPIES_SOURCES}
    FILES source-copies-s{fused}.fsrm
    REQUIRE equations=elastic
    ACTIVITY "v1|v2|v3:1e-12"
    LABELS "smoke;source;mpi;copies")
set(SEISSOL_SOURCES_SECOND "")
math(EXPR _copies_last "${SEISSOL_CAP_SIMULATIONS} - 1")
foreach (_copies_simulation RANGE ${_copies_last})
  math(EXPR _copies_candidate "${SEISSOL_CAP_SIMULATIONS} + ${_copies_simulation}")
  list(APPEND SEISSOL_SOURCES_SECOND "${_copies_simulation}:${_copies_candidate}")
endforeach()
seissol_add_comparison(
    NAME bitwise-box48-sources-first
    REFERENCE source-box48
    CANDIDATE source-box48-copies
    TOLERANCE 0
    SIMULATIONS ${SEISSOL_COPIES_FIRST}
    LABELS "bitwise;source;copies")
seissol_add_comparison(
    NAME bitwise-box48-sources-second
    REFERENCE source-box48
    CANDIDATE source-box48-copies
    TOLERANCE 0
    SIMULATIONS ${SEISSOL_SOURCES_SECOND}
    LABELS "bitwise;source;copies")
seissol_add_comparison(
    NAME bitwise-box48-sources-mpi4
    REFERENCE source-box48-copies
    CANDIDATE source-box48-copies-mpi4
    TOLERANCE 0
    LABELS "bitwise;source;mpi;copies")
seissol_add_minitest(
    NAME source-box48-copies-dense
    MESH box48
    PARAMETERS wave.par
    MATERIAL material-elastic-dense.yaml
    STEPS 20
    SET ${SEISSOL_COPIES_SOURCES}
    FILES source-copies-s{fused}.fsrm
    REQUIRE equations=elastic
    ACTIVITY "v1|v2|v3:1e-12"
    NO_SNAPSHOT
    LABELS "smoke;source;copies")
set(SEISSOL_SOURCES_MATERIALS ${SEISSOL_COPIES_SOURCES})
math(EXPR _copies_last "${SEISSOL_COPIES_SIMULATIONS} - 1")
foreach (_copies_simulation RANGE ${SEISSOL_CAP_SIMULATIONS} ${_copies_last})
  list(APPEND SEISSOL_SOURCES_MATERIALS
       "equations.MaterialFileName${_copies_simulation}='material-elastic-dense.yaml'")
endforeach()
seissol_add_minitest(
    NAME source-box48-copies-materials
    MESH box48
    PARAMETERS wave.par
    STEPS 20
    SET ${SEISSOL_SOURCES_MATERIALS}
    FILES source-copies-s{fused}.fsrm material-elastic-dense.yaml
    REQUIRE equations=elastic
    ACTIVITY "v1|v2|v3:1e-12"
    NO_SNAPSHOT
    LABELS "smoke;source;copies")
seissol_add_comparison(
    NAME bitwise-box48-sources-materials-first
    REFERENCE source-box48-copies
    CANDIDATE source-box48-copies-materials
    TOLERANCE 0
    SIMULATIONS ${SEISSOL_COPIES_FIRST}
    LABELS "bitwise;source;copies")
seissol_add_comparison(
    NAME bitwise-box48-sources-materials-second
    REFERENCE source-box48-copies-dense
    CANDIDATE source-box48-copies-materials
    TOLERANCE 0
    SIMULATIONS ${SEISSOL_COPIES_SECOND}
    LABELS "bitwise;source;copies")


# ---------------------------------------------------------------------------
# Several configurations in one run. ConfigMap puts the cells beyond the split
# plane of mat48 (group 2) into another configuration of the executable than
# the cells before it, so that each face of the plane joins the two. The pairs
# are those of the set ci-interaction (cmake/confignames.cmake): across their
# faces, the time integrals of a neighbor change order and precision, within a
# medium (two orders of the elastic one) and a family (elastic, viscoelastic and
# anisotropic; acoustic and viscoacoustic), and between the families (a solid, a
# fluid and a poroelastic solid). A case runs in the configuration of the near
# half, in a build that holds both; the material file has a medium for each
# half. Only a pair in double precision keeps a snapshot reference: in another
# environment, a run that is partly single precision deviates from its reference
# by more than the snapshot tolerance of double precision allows.
# ---------------------------------------------------------------------------

foreach (pair
    elastic-o6-f64:elastic-o4-f64:solid-solid
    elastic-o6-f64:acoustic-o4-f64:solid-fluid
    elastic-o6-f64:viscoelastic-m3-o5-f32:solid-solid
    elastic-o6-f64:anisotropic-o6-f64:solid-uniform
    anisotropic-o6-f64:viscoelastic-m3-o5-f32:solid-solid
    acoustic-o4-f64:elastic-o6-f64:fluid-solid
    acoustic-o4-f64:anisotropic-o6-f64:fluid-solid
    elastic-o6-f64:poroelastic-o5-f64:solid-poro
    poroelastic-o5-f64:acoustic-o4-f64:poro-fluid
    viscoelastic-m3-o5-f32:viscoacoustic-m3-o4-f32:solid-fluid
    acoustic-o4-f64:viscoacoustic-m3-o4-f32:fluid-fluid)
  string(REPLACE ":" ";" pair ${pair})
  list(GET pair 0 near)
  list(GET pair 1 far)
  list(GET pair 2 media)
  set(snapshot "")
  if (near MATCHES "-f32" OR far MATCHES "-f32")
    set(snapshot NO_SNAPSHOT)
  endif()
  set(interaction
      MESH mat48
      PARAMETERS wave.par
      MATERIAL material-interaction-${media}.yaml
      STEPS 20
      REQUIRE configuration=${near} configurations=${far}
      # the relaxation frequencies are read where a configuration of the run is anelastic
      SET "equations.ConfigMap='2:${far}'" "equations.FreqCentral=60.0" "equations.FreqRatio=100.0")
  seissol_add_minitest(
      NAME interaction-${near}-${far}
      ${interaction}
      ${snapshot}
      ACTIVITY "v1:1e-12"
      LABELS "smoke;interaction")
  seissol_add_minitest(
      NAME null-interaction-${near}-${far}
      ${interaction}
      SET ${SEISSOL_ZERO_STATE}
      EXPECT_ZERO
      LABELS "null;interaction")
  # A boundary that mirrors the traction is a free surface, as the outer faces of mat48 are. Where
  # the two media have different quantities, the file of the condition states the terms of both, and
  # each cell takes those of its own.
  set(free "")
  if (media MATCHES "^(solid-fluid|fluid-solid)$")
    set(free solid-fluid)
  elseif (media MATCHES "^(solid-poro|poro-solid)$")
    set(free solid-poro)
  elseif (media MATCHES "^(poro-fluid|fluid-poro)$")
    set(free poro-fluid)
  endif()
  if (free)
    set(tolerance 1e-9)
    if (snapshot)
      set(tolerance 1e-4)
    endif()
    string(REPLACE "MESH;mat48" "MESH;mat48-dirichlet" mirrored "${interaction}")
    seissol_add_minitest(
        NAME interaction-dirichlet-${near}-${far}
        ${mirrored} "equations.BoundaryFileName='boundary-free-${free}.yaml'"
        FILES boundary-free-${free}.yaml
        NO_SNAPSHOT
        ACTIVITY "v1:1e-12"
        LABELS "smoke;interaction")
    seissol_add_comparison(
        NAME identity-interaction-dirichlet-${near}-${far}
        REFERENCE interaction-${near}-${far}
        CANDIDATE interaction-dirichlet-${near}-${far}
        TOLERANCE ${tolerance}
        SCALE column
        LABELS "identity;interaction")
  endif()
  # A checkpoint holds the cells of both configurations, here of two ranks; of one rank for a medium
  # in two orders, whose planar wave takes the material of the first cell on a rank.
  string(REGEX REPLACE "-.*" "" medium ${near})
  set(ranks 2)
  if (far MATCHES "^${medium}-")
    set(ranks 1)
  endif()
  seissol_add_minitest(
      NAME interaction-restart-${near}-${far}
      ${interaction}
      RANKS ${ranks}
      RESTART 10
      ACTIVITY "v1:1e-12"
      LABELS "smoke;interaction;restart")
  seissol_add_comparison(
      NAME bitwise-interaction-restart-${near}-${far}
      REFERENCE interaction-${near}-${far}
      CANDIDATE interaction-restart-${near}-${far}
      TOLERANCE 0
      LABELS "bitwise;interaction;restart")
endforeach()

# An output of one half has the quantities of its medium alone, whatever the other one has; that of
# both has those of both, once each.
seissol_add_minitest(
    NAME interaction-outputs
    MESH mat48
    PARAMETERS wave.par
    MATERIAL material-interaction-solid-fluid.yaml
    STEPS 2
    REQUIRE configuration=elastic-o6-f64 configurations=acoustic-o4-f64
    SET "equations.ConfigMap='2:acoustic-o4-f64'"
        "OutputVolume.name='all'" "OutputVolume.interval=1.0"
        "OutputVolume.mask=1 1 0 0 0 0 1 1 1"
        "OutputVolume2.name='solid'" "OutputVolume2.interval=1.0" "OutputVolume2.groups=1"
        "OutputVolume2.mask=1 1 0 0 0 0 1 1 1"
        "OutputVolume3.name='fluid'" "OutputVolume3.interval=1.0" "OutputVolume3.groups=2"
        "OutputVolume3.mask=1 1 0 0 0 0 1 1 1"
    EXPECT_QUANTITIES "all=s_xx s_yy v1 v2 v3 pprime" "solid=s_xx s_yy v1 v2 v3" "fluid=pprime v1"
    NO_SNAPSHOT
    LABELS "smoke;interaction")

# a term of a boundary condition that no medium of the run has is an error, here the one of a fluid
seissol_add_minitest(
    NAME reject-box48-dirichlet-term
    MESH box48-dirichlet
    PARAMETERS wave.par
    STEPS 1
    SET "equations.BoundaryFileName='boundary-free-solid-fluid.yaml'"
    FILES boundary-free-solid-fluid.yaml
    REQUIRE equations=elastic
    EXPECT_FAILURE "map_pprime_pprime, but no medium of the run has such a term"
    LABELS "smoke")

# Such a run restarts in the same configurations only, and each cell in the one that it had: neither
# in one of the two, nor with the two exchanged.
set(SEISSOL_INTERACTION_RESTART
    MESH mat48
    PARAMETERS wave.par
    MATERIAL material-interaction-solid-solid.yaml
    STEPS 20
    RESTART 10
    REQUIRE configuration=elastic-o6-f64 configurations=elastic-o4-f64
    SET "equations.ConfigMap='2:elastic-o4-f64'"
    LABELS "smoke;interaction;restart")
seissol_add_minitest(
    NAME reject-interaction-restart-one
    ${SEISSOL_INTERACTION_RESTART}
    RESTART_SET "equations.ConfigMap=''"
    EXPECT_FAILURE "unless both compute in one only, they need to be the same")
seissol_add_minitest(
    NAME reject-interaction-restart-exchanged
    ${SEISSOL_INTERACTION_RESTART}
    RESTART_SET "equations.Configuration='elastic-o4-f64'"
                "equations.ConfigMap='2:elastic-o6-f64'"
    EXPECT_FAILURE "There is no data for the ID")

# The solid of material-interaction-solid-uniform.yaml is isotropic, also as the stiffness tensor
# that an anisotropic configuration reads: with the far half anisotropic, the run solves the same
# problem as one with both halves elastic, apart from rounding, the Riemann problem at the plane
# included, which it poses in the anisotropic material. (A planar wave is set up from one cell per
# configuration, so that it is the same wave in both runs in a uniform medium only; the Riemann
# problem between different solids is held against the isotropic one by a unit test.) Compared
# sample by sample, the two runs differ by 1e-14 relative to the values, and by up to 2e-8 where a
# small stress component crosses zero; an error in the conversion or the Riemann problem gives a
# difference of order one.
seissol_add_minitest(
    NAME interaction-elastic-o6-f64-alone
    MESH mat48
    PARAMETERS wave.par
    MATERIAL material-interaction-solid-uniform.yaml
    STEPS 20
    REQUIRE configuration=elastic-o6-f64 configurations=anisotropic-o6-f64
    NO_SNAPSHOT
    ACTIVITY "v1:1e-12"
    LABELS "smoke;interaction")
seissol_add_comparison(
    NAME identity-interaction-anisotropic
    REFERENCE interaction-elastic-o6-f64-alone
    CANDIDATE interaction-elastic-o6-f64-anisotropic-o6-f64
    TOLERANCE 1e-6
    LABELS "identity;interaction")

# Likewise, the solid of material-interaction-fluid-solid.yaml is isotropic as a stiffness tensor:
# with the far half anisotropic, the run solves the same problem as with the far half elastic, the
# face to the fluid included, whose Riemann problem takes the impedance of the anisotropic solid
# from its Christoffel matrix.
seissol_add_comparison(
    NAME identity-interaction-anisotropic-fluid
    REFERENCE interaction-acoustic-o4-f64-elastic-o6-f64
    CANDIDATE interaction-acoustic-o4-f64-anisotropic-o6-f64
    TOLERANCE 1e-6
    LABELS "identity;interaction")

# Two poroelastic sandstones in the halves of mat48, in one configuration: with the pore pressure
# continuous across the boundary of their groups (open), with a skin at it (skin), and with a skin
# of a conductance so large (nearly-open) that it solves the same problem as open apart from
# rounding. The Riemann problem at a face with a skin is posed with the impedances of both sides,
# the one of open faces with the eigenvectors of the poroelastic material.
foreach (pores open nearly-open skin)
  set(poroelastic
      MESH mat48
      PARAMETERS wave.par
      MATERIAL material-interaction-poro-${pores}.yaml
      STEPS 20
      REQUIRE configuration=poroelastic-o5-f64)
  seissol_add_minitest(
      NAME interaction-poroelastic-o5-f64-${pores}
      ${poroelastic}
      NO_SNAPSHOT
      ACTIVITY "v1:1e-12"
      LABELS "smoke;interaction")
  seissol_add_minitest(
      NAME null-interaction-poroelastic-o5-f64-${pores}
      ${poroelastic}
      SET ${SEISSOL_ZERO_STATE}
      EXPECT_ZERO
      LABELS "null;interaction")
endforeach()
seissol_add_comparison(
    NAME identity-interaction-poroelastic-skin
    REFERENCE interaction-poroelastic-o5-f64-open
    CANDIDATE interaction-poroelastic-o5-f64-nearly-open
    TOLERANCE 1e-6
    LABELS "identity;interaction")

# A welded fault at the boundary of the two sandstones has the skins that they have there: it is
# the absence of a fault (see identity-fault48-nofault). So is one that has as much of a skin by
# itself, between media without one. The conductance of the core may be zero, but not negative.
# The state at the start is no plane wave, for which every rank takes the material of its own first
# cell, so that the runs on one and on four ranks start alike.
set(SEISSOL_POROUS_STATE "IniCondition.cICType='easi'" "IniCondition.hasTime=0"
    "IniCondition.filename='inicondition-porous.yaml'")
seissol_add_minitest(
    NAME skin-mat48
    MESH mat48
    PARAMETERS wave.par
    MATERIAL material-interaction-poro-skin.yaml
    FILES inicondition-porous.yaml
    STEPS 20
    REQUIRE equations=poroelastic
    SET ${SEISSOL_POROUS_STATE}
    ACTIVITY "p:1e-12"
    NO_SNAPSHOT
    LABELS "smoke;dr;interaction")
foreach (skin media fault media-mpi4 fault-mpi4)
  if (skin MATCHES "^media")
    set(_skin_material material-interaction-poro-skin.yaml)
    set(_skin_fault fault-welded-porous.yaml)
  else()
    set(_skin_material material-interaction-poro-open.yaml)
    set(_skin_fault fault-welded-skin.yaml)
  endif()
  if (skin MATCHES "-mpi4$")
    set(_skin_ranks 4)
  else()
    set(_skin_ranks 1)
  endif()
  seissol_add_minitest(
      NAME skin-fault48-${skin}
      MESH fault48-bimaterial
      PARAMETERS wave.par
      MATERIAL ${_skin_material}
      FILES ${_skin_fault} inicondition-porous.yaml
      STEPS 20
      RANKS ${_skin_ranks}
      REQUIRE equations=poroelastic
      SET ${SEISSOL_POROUS_STATE} "DynamicRupture.FL=0"
          "DynamicRupture.ModelFileName='${_skin_fault}'"
      ACTIVITY "p:1e-12"
      EXPECT_LOG "hold back the pore fluid at 8 of their 8 faces"
      NO_SNAPSHOT
      LABELS "smoke;dr;interaction")
  seissol_add_comparison(
      NAME identity-skin-fault48-${skin}
      REFERENCE skin-mat48
      CANDIDATE skin-fault48-${skin}
      TOLERANCE ${SEISSOL_WELDED_ROUNDING}
      SINGLE_TOLERANCE ${SEISSOL_WELDED_ROUNDING_SINGLE}
      SCALE column
      LABELS "identity;dr;interaction")
endforeach()
seissol_add_minitest(
    NAME refused-skin-fault48-negative
    MESH fault48-bimaterial
    PARAMETERS wave.par
    MATERIAL material-interaction-poro-open.yaml
    FILES fault-welded-skin-negative.yaml
    STEPS 20
    REQUIRE equations=poroelastic
    SET "DynamicRupture.FL=0" "DynamicRupture.ModelFileName='fault-welded-skin-negative.yaml'"
    EXPECT_FAILURE "has to be zero, for a fault that seals, or positive"
    LABELS "smoke;dr;refused")
# the jump of the pore pressure adds to the normal stress point by point
seissol_add_minitest(
    NAME refused-skin-fault48-average
    MESH fault48-bimaterial
    PARAMETERS wave.par
    MATERIAL material-interaction-poro-open.yaml
    FILES fault1d-lsw-porous-skin.yaml
    STEPS 20
    REQUIRE equations=poroelastic
    SET "DynamicRupture.FL=16" "DynamicRupture.ModelFileName='fault1d-lsw-porous-skin.yaml'"
        "DynamicRupture.strengthNormalStress='average'"
    EXPECT_FAILURE "cannot take the normal stress as a fit over the faces"
    LABELS "smoke;dr;refused")

# ---------------------------------------------------------------------------
# Friction laws (seissol_add_rupture).
#
# Every law runs on fault48 from rest, with a nucleation stress that breaks
# the fault within the run. The activity demand is a slip rate above 1e-6 m/s
# in either fault direction: ten orders of magnitude above the creep rate the
# rate-and-state laws start from, and exactly zero for a locked fault.
#
# Which easi file a law gets matters beyond its own parameters: SeisSol
# chooses between the Cartesian and the traction parametrization, and
# switches the forced rupture time on, by what the file provides. Each law
# therefore gets a file with exactly its parameters.
# ---------------------------------------------------------------------------

set(SEISSOL_RS
    "DynamicRupture.RS_f0=0.6"
    "DynamicRupture.RS_sr0=1e-6"
    "DynamicRupture.RS_b=0.012"
    "DynamicRupture.RS_iniSlipRate1=1e-16"
    "DynamicRupture.RS_iniSlipRate2=0.0")
set(SEISSOL_RS_FVW
    "DynamicRupture.RS_f0=0.6"
    "DynamicRupture.RS_sr0=1e-6"
    "DynamicRupture.RS_b=0.014"
    "DynamicRupture.RS_muW=0.2"
    "DynamicRupture.RS_iniSlipRate1=1e-16"
    "DynamicRupture.RS_iniSlipRate2=0.0")
set(SEISSOL_TP
    "DynamicRupture.thermalPress=1"
    "DynamicRupture.tp_iniTemp=483.15"
    "DynamicRupture.tp_iniPressure=0.0"
    "DynamicRupture.tp_thermalDiffusivity=1.0e-6"
    "DynamicRupture.tp_heatCapacity=2.7e6"
    "DynamicRupture.tp_undrainedTPResponse=0.1e6")
# pores that open in the shear zone while the fault slips
set(SEISSOL_DILATANCY
    "DynamicRupture.dilatancy=1"
    "DynamicRupture.dil_storage=1.0e-10"
    "DynamicRupture.dil_referenceSlipRate=1.0e-6")
set(SEISSOL_DAMPING "DynamicRupture.nonlinearRadiationDamping=1")
set(SEISSOL_DRAG "DynamicRupture.roughnessDrag=1")
# a shear zone that flows where that takes less traction than its friction
set(SEISSOL_FLOW "DynamicRupture.viscousFlow=1" "DynamicRupture.flow_referenceSlipRate=1.0")
# a fault whose two sides part where it is under tension
set(SEISSOL_OPENING "DynamicRupture.faultOpening=1")
set(SEISSOL_NORMAL_AVERAGE "DynamicRupture.strengthNormalStress='average'")
set(SEISSOL_NORMAL_LINEAR "DynamicRupture.strengthNormalStress='linear'")
set(SEISSOL_COLLOCATION "DynamicRupture.frictionTimeRule='collocation'")
# delays the nucleation stress past the end of the run
set(SEISSOL_NO_NUCLEATION "DynamicRupture.s_0=1.0")

# The fault breaks nearly at once, and weakens within a few metres of its front: a run has to say
# that its mesh is too coarse for this, before the rupture and after it (see docs/cohesive-zone.rst),
# on however many ranks and after a restart. That the numbers are right is for the ruptures with an
# exact solution to show, on fault2d-periodic.
set(SEISSOL_COARSE_COHESIVE_ZONE
    "On 100 % of the area that can rupture, the faces of the faults are too large to resolve"
    "On 100 % of the area that has ruptured, the faces of the faults are too large to resolve")
seissol_add_rupture(NAME rupture-lsw FL 16 FAULT fault-lsw.yaml
                    EXPECT_LOG ${SEISSOL_COARSE_COHESIVE_ZONE})
# the forced rupture time is a separate branch, taken only if the file
# provides it; without nucleation it is the only thing breaking the fault
seissol_add_rupture(NAME rupture-lsw-forced FL 16 FAULT fault-lsw-forced.yaml
                    SET ${SEISSOL_NO_NUCLEATION})
seissol_add_rupture(NAME rupture-lsw-bimaterial FL 6 FAULT fault-lsw.yaml
                    SET "DynamicRupture.pc_vstar=0.1" "DynamicRupture.pc_prakashLength=0.1")
# FL=6 stands for FL=16 with the regularization after Prakash and Clifton; that the two are one is
# tested directly
set(SEISSOL_REGULARIZED "DynamicRupture.prakashClifton=1"
                        "DynamicRupture.pc_vstar=0.1" "DynamicRupture.pc_prakashLength=0.1")
seissol_add_rupture(NAME rupture-lsw-regularized FL 16 FAULT fault-lsw.yaml NO_SNAPSHOT
                    SET ${SEISSOL_REGULARIZED})
seissol_add_comparison(
    NAME bitwise-rupture-lsw-regularized
    REFERENCE rupture-lsw-bimaterial
    CANDIDATE rupture-lsw-regularized
    TOLERANCE 0
    LABELS "bitwise;dr")
seissol_add_rupture(NAME rupture-lsw-tpapprox FL 1058 FAULT fault-lsw.yaml)
# FL=2 is documented as a deprecated spelling of FL=16; its identity with
# FL=16 is tested directly, so it needs no snapshot of its own
seissol_add_rupture(NAME rupture-lsw-legacy FL 2 FAULT fault-lsw.yaml NO_SNAPSHOT)
# Without the resampling of its slip rate, FL=16 is FL=6, which never resamples,
# with a regularization that takes no time; their identity is tested below. A
# barrier cuts through the faces, where the resampling matters most.
seissol_add_rupture(NAME rupture-lsw-unresampled FL 16 FAULT fault-lsw-barrier.yaml NO_SNAPSHOT
                    SET "DynamicRupture.StateResampling='none'")
seissol_add_rupture(NAME rupture-lsw-unregularized FL 6 FAULT fault-lsw-barrier.yaml NO_SNAPSHOT
                    SET "DynamicRupture.pc_vstar=1.0" "DynamicRupture.pc_prakashLength=1e-20")

# The nonlinear radiation damping has exact solutions on fault1d; here, the fault breaks in part,
# and a damping of zero leaves the rupture as it is. The damped solve takes the slip rate in
# another order than the closed form without the damping: the two agree up to rounding.
seissol_add_rupture(NAME rupture-lsw-damping FL 16 FAULT fault-lsw-damping.yaml NO_SNAPSHOT
                    SET ${SEISSOL_DAMPING} "DynamicRupture.nrd_exponent=4")
seissol_add_rupture(NAME rupture-lsw-undamped FL 16 FAULT fault-lsw-undamped.yaml NO_SNAPSHOT
                    SET ${SEISSOL_DAMPING} "DynamicRupture.nrd_exponent=4")
# The drag of the roughness has exact solutions on fault1d as well; without a stiffness, it changes
# nothing at all.
seissol_add_rupture(NAME rupture-lsw-rough FL 16 FAULT fault-lsw-rough.yaml NO_SNAPSHOT
                    SET ${SEISSOL_DRAG})
seissol_add_rupture(NAME rupture-lsw-smooth FL 16 FAULT fault-lsw-smooth.yaml NO_SNAPSHOT
                    SET ${SEISSOL_DRAG})
# A fault that opens has exact solutions on fault1d, too. Here, a patch of it opens and closes again
# within the run, next to a part that stays closed; and where nothing pulls at the fault, the
# rupture is the one of a fault that cannot open. The normal velocity is the one of the plus side,
# and so it is not in the output of the patch, which is compared with a fault of other sides.
set(SEISSOL_PATCH_OPENS
    ${SEISSOL_OPENING} "DynamicRupture.nucleationcount=2"
    "DynamicRupture.s2_0=1.46484375e-03" "DynamicRupture.t2_0=9.765625e-04"
    "Pickpoint.OutputMask=1 1 0 1 1 1 0 1 1 1 1 0 1")
seissol_add_rupture(NAME rupture-lsw-opening FL 16 FAULT fault-lsw-opening.yaml NO_SNAPSHOT
                    SET ${SEISSOL_PATCH_OPENS}
                    ACTIVITY "SRs|SRd:1e-6" "OpR:1.0" "Gap:1.0e-3")
seissol_add_rupture(NAME rupture-lsw-closed FL 16 FAULT fault-lsw.yaml NO_SNAPSHOT
                    SET ${SEISSOL_OPENING})
# thermal pressurization, which fault1d holds against its exact solution as well; and all that a
# slip weakening law takes at once
set(SEISSOL_LSW_TERMS
    "DynamicRupture.pc_vstar=0.1" "DynamicRupture.pc_prakashLength=0.002"
    ${SEISSOL_DAMPING} "DynamicRupture.nrd_exponent=4" ${SEISSOL_TP})
seissol_add_rupture(NAME rupture-lsw-tp FL 16 FAULT fault-lsw-tp.yaml NO_SNAPSHOT
                    SET ${SEISSOL_TP})
seissol_add_rupture(NAME rupture-lsw-bimaterial-tp-damping FL 6 FAULT fault-lsw-tp-damping.yaml
                    NO_SNAPSHOT SET ${SEISSOL_LSW_TERMS})
# The strength takes the normal stress of the waves from the face as a whole, as its average or as
# the linear function that fits it best, alone and with these terms, with each weight of the points
# once. The unit tests hold what it is, and fault2d-inplane-normal-average and -linear what comes of
# it.
seissol_add_rupture(NAME rupture-lsw-normal-average FL 16 FAULT fault-lsw.yaml NO_SNAPSHOT
                    SET ${SEISSOL_NORMAL_AVERAGE}
                        "DynamicRupture.strengthNormalStressWeightExponent=1")
seissol_add_rupture(NAME rupture-lsw-normal-linear FL 16 FAULT fault-lsw.yaml NO_SNAPSHOT
                    SET ${SEISSOL_NORMAL_LINEAR}
                        "DynamicRupture.strengthNormalStressWeightExponent=2")
seissol_add_rupture(NAME rupture-lsw-bimaterial-tp-damping-normal-average FL 6
                    FAULT fault-lsw-tp-damping.yaml NO_SNAPSHOT
                    SET ${SEISSOL_LSW_TERMS} ${SEISSOL_NORMAL_AVERAGE})
# the slip rate as a polynomial in time, alone and with these terms; fault1d holds it against exact
# solutions
seissol_add_rupture(NAME rupture-lsw-collocation FL 16 FAULT fault-lsw.yaml NO_SNAPSHOT
                    SET ${SEISSOL_COLLOCATION})
seissol_add_rupture(NAME rupture-lsw-tpapprox-collocation-damping FL 1058
                    FAULT fault-lsw-damping.yaml NO_SNAPSHOT
                    SET ${SEISSOL_COLLOCATION} "DynamicRupture.frictionTimeSweeps=3"
                        ${SEISSOL_DAMPING} "DynamicRupture.nrd_exponent=4" ${SEISSOL_NORMAL_AVERAGE})

# the fault files can also be given for each simulation by itself, without one for all
seissol_add_rupture(NAME rupture-lsw-file0 FL 16 FAULT fault-lsw.yaml
                    SET "DynamicRupture.ModelFileName=''"
                        "DynamicRupture.ModelFileName0='fault-lsw.yaml'"
                    NO_SNAPSHOT)
seissol_add_comparison(
    NAME bitwise-rupture-lsw-file0
    REFERENCE rupture-lsw
    CANDIDATE rupture-lsw-file0
    TOLERANCE 0
    LABELS "bitwise;dr")

foreach (law aging:3 slip:4)
  string(REPLACE ":" ";" law ${law})
  list(GET law 0 name)
  list(GET law 1 number)
  seissol_add_rupture(NAME rupture-rs-${name} FL ${number} FAULT fault-rs.yaml
                      SET ${SEISSOL_RS})
  seissol_add_rupture(NAME rupture-rs-${name}-tp FL ${number} FAULT fault-rs-tp.yaml
                      SET ${SEISSOL_RS} ${SEISSOL_TP})
endforeach()
# the fault file goes before the parameter file, also with the names that former versions had for
# its parameters
seissol_add_rupture(NAME rupture-rs-aging-former-names FL 3 FAULT fault-rs-former-names.yaml
                    SET ${SEISSOL_RS} "DynamicRupture.RS_f0=0.3" "DynamicRupture.RS_b=0.1"
                    NO_SNAPSHOT)
seissol_add_comparison(
    NAME bitwise-rupture-rs-aging-former-names
    REFERENCE rupture-rs-aging
    CANDIDATE rupture-rs-aging-former-names
    TOLERANCE 0
    LABELS "bitwise;dr")
# limits far below the defaults, at which the friction solve stops before it has converged: the log
# says how often, and where
seissol_add_rupture(NAME rupture-rs-aging-unconverged FL 3 FAULT fault-rs.yaml
                    SET ${SEISSOL_RS} "DynamicRupture.rsMaxSlipRateUpdates=2"
                        "DynamicRupture.rsStateUpdates=1"
                    NO_SNAPSHOT
                    EXPECT_LOG "the friction solve has stopped at its limits [1-9][0-9]* times")
# a friction of 0.625 is beyond what this law holds at the initial slip rate in
# a non-negative state; see its fault files
seissol_add_rupture(NAME rupture-rs-svw FL 7 FAULT fault-rs-svw.yaml
                    SET ${SEISSOL_RS})
seissol_add_rupture(NAME rupture-rs-svw-tp FL 7 FAULT fault-rs-svw-tp.yaml
                    SET ${SEISSOL_RS} ${SEISSOL_TP})
seissol_add_rupture(NAME rupture-rs-fvw FL 103 FAULT fault-rs-fvw.yaml
                    SET ${SEISSOL_RS_FVW})
seissol_add_rupture(NAME rupture-rs-fvw-tp FL 103 FAULT fault-rs-fvw-tp.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP})
# The friction coefficient acts on a regularized normal stress, which follows the pressure of the
# pore fluid with a delay; fault1d holds it against exact solutions. A regularization that takes no
# time leaves the law as it is, up to rounding.
seissol_add_rupture(NAME rupture-rs-fvw-tp-regularized FL 103 FAULT fault-rs-fvw-tp.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_REGULARIZED} NO_SNAPSHOT)
seissol_add_rupture(NAME rupture-rs-fvw-tp-unregularized FL 103 FAULT fault-rs-fvw-tp.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} "DynamicRupture.prakashClifton=1"
                        "DynamicRupture.pc_vstar=1.0" "DynamicRupture.pc_prakashLength=1e-20"
                    NO_SNAPSHOT)
# The pressure of the pore fluid falls while the slip opens pores in the shear zone, which strengthens
# the fault; fault1d holds it against exact solutions. Where the fluid of the rock comes in at once,
# the pressure stays, and the law is as it was, up to rounding.
seissol_add_rupture(NAME rupture-rs-fvw-dilatancy FL 103 FAULT fault-rs-fvw-dilatancy.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_DILATANCY} NO_SNAPSHOT)
seissol_add_rupture(NAME rupture-rs-fvw-drained FL 103 FAULT fault-rs-fvw-drained.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_DILATANCY} NO_SNAPSHOT)
seissol_add_rupture(NAME rupture-rs-fvw-tp-dilatancy FL 103 FAULT fault-rs-fvw-tp-dilatancy.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_DILATANCY} NO_SNAPSHOT)
# The strength is what the viscous flow of the shear zone leaves of that of the friction, in one half
# of the fault; fault1d holds it against exact solutions. Where the flow takes an infinite stress,
# the law is as it was, up to rounding.
seissol_add_rupture(NAME rupture-rs-fvw-flow FL 103 FAULT fault-rs-fvw-flow.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_FLOW} NO_SNAPSHOT)
seissol_add_rupture(NAME rupture-rs-fvw-tp-flow FL 103 FAULT fault-rs-fvw-tp-flow.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_FLOW} NO_SNAPSHOT)
seissol_add_rupture(NAME rupture-rs-fvw-no-flow FL 103 FAULT fault-rs-fvw-no-flow.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_FLOW} NO_SNAPSHOT)
seissol_add_rupture(NAME rupture-rs-fvw-tp-no-flow FL 103 FAULT fault-rs-fvw-tp-no-flow.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_FLOW} NO_SNAPSHOT)
# the normal stress of the waves from the face as a whole, as above, and the pressure of the thermal
# pressurization from the point
seissol_add_rupture(NAME rupture-rs-fvw-tp-normal-linear FL 103 FAULT fault-rs-fvw-tp.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_NORMAL_LINEAR} NO_SNAPSHOT)
# a patch that opens and closes again, and a fault that could open but does not, as above
seissol_add_rupture(NAME rupture-rs-fvw-tp-opening FL 103 FAULT fault-rs-fvw-tp-opening.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_PATCH_OPENS} NO_SNAPSHOT
                    ACTIVITY "SRs|SRd:1e-6" "OpR:1.0" "Gap:1.0e-3")
seissol_add_rupture(NAME rupture-rs-fvw-tp-closed FL 103 FAULT fault-rs-fvw-tp.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_OPENING} NO_SNAPSHOT)

foreach (law yoffe:33 gaussian:34)
  string(REPLACE ":" ";" law ${law})
  list(GET law 0 name)
  list(GET law 1 number)
  seissol_add_rupture(NAME rupture-imposed-${name} FL ${number} FAULT fault-imposed.yaml
                      SET "DynamicRupture.SlipRateOutputType=0")
endforeach()
# the delta pulse gets its onset off the step boundaries; see its fault file
seissol_add_rupture(NAME rupture-imposed-delta FL 35 FAULT fault-imposed-delta.yaml
                    SET "DynamicRupture.SlipRateOutputType=0")

# disabled on purpose in SeisSol; it has to be refused at initialization
seissol_add_rupture(NAME rupture-rs-aging-nucleation FL 101 FAULT fault-rs.yaml
                    SET ${SEISSOL_RS}
                    EXPECT_FAILURE "friction law 101 currently disabled")

# the proxy of thermal pressurization does not take the pressurization itself in addition, rate and
# state has no nonlinear radiation damping, slip weakening no dilatancy, and an imposed slip rate no
# strength that could take a normal stress; none of these may pass unnoticed
seissol_add_rupture(NAME rupture-lsw-tpapprox-tp FL 1058 FAULT fault-lsw-tp.yaml
                    SET ${SEISSOL_TP}
                    EXPECT_FAILURE "or linear slip weakening")
seissol_add_rupture(NAME rupture-rs-fvw-damping FL 103 FAULT fault-rs-fvw.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_DAMPING} "DynamicRupture.nrd_exponent=4"
                    EXPECT_FAILURE "needs a linear slip weakening friction law")
seissol_add_rupture(NAME rupture-imposed-yoffe-normal-average FL 33 FAULT fault-imposed.yaml
                    SET "DynamicRupture.SlipRateOutputType=0" ${SEISSOL_NORMAL_AVERAGE}
                    EXPECT_FAILURE "only with a friction law that has a strength")
seissol_add_rupture(NAME rupture-imposed-yoffe-pressure-maximum FL 33 FAULT fault-imposed.yaml
                    SET "DynamicRupture.SlipRateOutputType=0"
                        "DynamicRupture.strengthPorePressure='maximum'"
                    EXPECT_FAILURE "only with a friction law that has a strength")
seissol_add_rupture(NAME rupture-imposed-yoffe-regularized FL 33 FAULT fault-imposed.yaml
                    SET "DynamicRupture.SlipRateOutputType=0" ${SEISSOL_REGULARIZED}
                    EXPECT_FAILURE "needs a friction law that has a strength")
seissol_add_rupture(NAME rupture-imposed-yoffe-rough FL 33 FAULT fault-imposed.yaml
                    SET "DynamicRupture.SlipRateOutputType=0" ${SEISSOL_DRAG}
                    EXPECT_FAILURE "needs a friction law that has a strength")
seissol_add_rupture(NAME rupture-lsw-rough-negative FL 16 FAULT fault-lsw-rough-negative.yaml
                    SET ${SEISSOL_DRAG}
                    EXPECT_FAILURE "It has to be zero, for no drag there, or positive")
seissol_add_rupture(NAME rupture-lsw-rough-collocation FL 16 FAULT fault-lsw-rough.yaml
                    SET ${SEISSOL_DRAG} ${SEISSOL_COLLOCATION}
                    EXPECT_FAILURE "takes the slip at the start of every sub-step")
seissol_add_rupture(NAME rupture-rs-fvw-weakening-temperature FL 103 FAULT fault-rs-fvw.yaml
                    SET ${SEISSOL_RS_FVW} "DynamicRupture.rs_weakeningTemp=1173.15"
                    EXPECT_FAILURE "computes the temperature of the shear zone")
seissol_add_rupture(NAME rupture-rs-fvw-tp-cold-contacts FL 103 FAULT fault-rs-fvw-tp.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} "DynamicRupture.rs_weakeningTemp=300.0"
                    EXPECT_FAILURE "has to be higher than the initial temperature")
seissol_add_rupture(NAME rupture-rs-fvw-weakening-exponent FL 103 FAULT fault-rs-fvw.yaml
                    SET ${SEISSOL_RS_FVW} "DynamicRupture.rs_weakeningExponent=0.7"
                    EXPECT_FAILURE "has to be 1, or 0.5 for a fault whose contacts melt")
seissol_add_rupture(NAME rupture-rs-slip-weakening-exponent FL 4 FAULT fault-rs.yaml
                    SET ${SEISSOL_RS} "DynamicRupture.rs_weakeningExponent=0.5"
                    EXPECT_FAILURE "belongs to the rate-and-state friction law with fast")
seissol_add_rupture(NAME rupture-lsw-dilatancy FL 16 FAULT fault-lsw.yaml
                    SET ${SEISSOL_DILATANCY}
                    EXPECT_FAILURE "needs a rate-and-state friction law")
seissol_add_rupture(NAME rupture-lsw-flow FL 16 FAULT fault-lsw.yaml
                    SET ${SEISSOL_FLOW}
                    EXPECT_FAILURE "needs a friction law of rate and state")
seissol_add_rupture(NAME rupture-rs-fvw-flow-regularized FL 103 FAULT fault-rs-fvw-flow.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_FLOW} ${SEISSOL_REGULARIZED}
                    EXPECT_FAILURE "does not go together with the regularization")
seissol_add_rupture(NAME rupture-rs-fvw-flow-zero FL 103 FAULT fault-rs-fvw-flow-zero.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_FLOW}
                    EXPECT_FAILURE "It has to be positive; it may be infinite")
# a gap bears no traction and needs a law whose strength is known without it
foreach (case imposed-yoffe:33:fault-imposed.yaml lsw-tpapprox:1058:fault-lsw.yaml)
  string(REPLACE ":" ";" case ${case})
  list(GET case 0 name)
  list(GET case 1 number)
  list(GET case 2 fault)
  seissol_add_rupture(NAME rupture-${name}-opening FL ${number} FAULT ${fault}
                      SET ${SEISSOL_OPENING}
                      EXPECT_FAILURE "Faults that open .* need linear slip weakening")
endforeach()
foreach (term REGULARIZED DAMPING DRAG COLLOCATION)
  string(TOLOWER ${term} name)
  set(values ${SEISSOL_${term}})
  if (term STREQUAL "DAMPING")
    list(APPEND values "DynamicRupture.nrd_exponent=4")
  endif()
  seissol_add_rupture(NAME rupture-lsw-opening-${name} FL 16 FAULT fault-lsw.yaml
                      SET ${SEISSOL_OPENING} ${values}
                      EXPECT_FAILURE "Faults that open .* do not go together with")
endforeach()
foreach (case
         "negative-strength:It has to be zero or positive, and finite"
         "no-distance:It has to be positive: give tensile_dc"
         "negative-pressure:Pa when it opens. It has to be zero or positive"
         "no-width:m of its gap. It has to be positive and finite"
         "width-missing:It has to give both, or none of the two")
  string(REGEX MATCH "^([^:]+):(.*)$" matched ${case})
  seissol_add_rupture(NAME rupture-lsw-opening-${CMAKE_MATCH_1} FL 16
                      FAULT fault-lsw-opening-${CMAKE_MATCH_1}.yaml
                      SET ${SEISSOL_OPENING}
                      EXPECT_FAILURE "${CMAKE_MATCH_2}")
endforeach()
seissol_add_minitest(
    NAME refused-opening-porous
    MESH fault48
    PARAMETERS wave.par
    FILES fault1d-lsw-porous.yaml
    STEPS 20
    REQUIRE equations=poroelastic
    SET "DynamicRupture.FL=16" "DynamicRupture.ModelFileName='fault1d-lsw-porous.yaml'"
        ${SEISSOL_OPENING}
    EXPECT_FAILURE "Faults in a porous medium cannot open"
    LABELS "smoke;dr;refused")
seissol_add_rupture(NAME rupture-lsw-bimaterial-switched-off FL 6 FAULT fault-lsw.yaml
                    SET "DynamicRupture.prakashClifton=0"
                    EXPECT_FAILURE "Choose FL = 16 to have the law without it")
# only a strength that depends on the slip alone can take the slip rate as a polynomial in time
foreach (case bimaterial:6:fault-lsw.yaml tp:16:fault-lsw-tp.yaml rs-fvw:103:fault-rs-fvw.yaml)
  string(REPLACE ":" ";" case ${case})
  list(GET case 0 name)
  list(GET case 1 number)
  list(GET case 2 fault)
  set(parameters ${SEISSOL_COLLOCATION})
  if (name STREQUAL "bimaterial")
    list(APPEND parameters "DynamicRupture.pc_vstar=0.1" "DynamicRupture.pc_prakashLength=0.1")
  elseif (name STREQUAL "tp")
    list(APPEND parameters ${SEISSOL_TP})
  elseif (name STREQUAL "rs-fvw")
    list(APPEND parameters ${SEISSOL_RS_FVW})
  endif()
  seissol_add_rupture(NAME rupture-${name}-collocation FL ${number} FAULT ${fault}
                      SET ${parameters}
                      EXPECT_FAILURE
                      "needs linear slip weakening without regularization and without thermal")
endforeach()

# the parameters alone tell that a file is missing, long before the output opens it
seissol_add_rupture(NAME reject-rupture-receivers-file FL 16 FAULT fault-lsw.yaml
                    SET "Pickpoint.PPFileName=''"
                    EXPECT_FAILURE "no file of its receivers was given")

# a prestressed fault below its strength is locked and must not radiate: the
# initial stress is background, and nothing of it may leak into the wavefield
seissol_add_rupture(NAME null-faultskew48-lsw FL 16 FAULT fault-lsw.yaml
                    MESH faultskew48 SET ${SEISSOL_NO_NUCLEATION} EXPECT_ZERO
                    LABELS null)

# The output of a fault without a friction law shows the tractions of the waves
# that cross it, as that of a fault does whose friction law holds them. (Only the
# latter has a coefficient of friction, so both leave out the column.)
set(SEISSOL_WAVE_ACROSS_FAULT
    "IniCondition.cICType='Planarwave'" "IniCondition.kVec=0.06283185307179587 0.0 0.0"
    "Pickpoint.OutputMask=1 1 1 0 1 1 0 0 0 0 0 0"
    ${SEISSOL_NO_NUCLEATION})
seissol_add_rupture(NAME locked-rupture-lsw FL 16 FAULT fault-lsw.yaml
                    SET ${SEISSOL_WAVE_ACROSS_FAULT}
                    ACTIVITY "T_s|T_d:1e-12" AT_MOST "SRs:0" "SRd:0" NO_SNAPSHOT)
seissol_add_rupture(NAME locked-rupture-nofault FL 0 FAULT fault-lsw.yaml
                    SET ${SEISSOL_WAVE_ACROSS_FAULT}
                    ACTIVITY "T_s|T_d:1e-12" AT_MOST "SRs:0" "SRd:0" NO_SNAPSHOT)
seissol_add_comparison(
    NAME identity-locked-rupture-nofault
    REFERENCE locked-rupture-lsw
    CANDIDATE locked-rupture-nofault
    TOLERANCE ${SEISSOL_WELDED_ROUNDING}
    SINGLE_TOLERANCE ${SEISSOL_WELDED_ROUNDING_SINGLE}
    SCALE column
    LABELS "identity;dr")

# Without its nucleation, a fault with a rate-and-state law goes on creeping at
# its initial slip rate, 1e-16 m/s, and the receivers have to say so. The
# tractions could not tell: in single precision, the rounding of 75 MPa is worth
# 1e-6 m/s.
seissol_add_rupture(NAME rest-rupture-rs-aging FL 3 FAULT fault-rs.yaml
                    SET ${SEISSOL_RS} ${SEISSOL_NO_NUCLEATION}
                    AT_MOST "SRs:2e-16" "SRd:2e-16" NO_SNAPSHOT)
seissol_add_rupture(NAME rest-rupture-rs-fvw-tp FL 103 FAULT fault-rs-fvw-tp.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_NO_NUCLEATION}
                    AT_MOST "SRs:2e-16" "SRd:2e-16" NO_SNAPSHOT)

# rupture across rank boundaries: fault faces end up in the copy layer
seissol_add_rupture(NAME rupture-lsw-mpi4 FL 16 FAULT fault-lsw.yaml RANKS 4
                    EXPECT_LOG ${SEISSOL_COARSE_COHESIVE_ZONE} LABELS mpi)
seissol_add_comparison(
    NAME bitwise-rupture-lsw-mpi4
    REFERENCE rupture-lsw
    CANDIDATE rupture-lsw-mpi4
    TOLERANCE 0
    LABELS "bitwise;mpi;dr")
# the normal stress of a face as a whole needs nothing but the face
seissol_add_rupture(NAME rupture-lsw-normal-linear-mpi4 FL 16 FAULT fault-lsw.yaml RANKS 4
                    NO_SNAPSHOT
                    SET ${SEISSOL_NORMAL_LINEAR}
                        "DynamicRupture.strengthNormalStressWeightExponent=2"
                    LABELS mpi)
seissol_add_comparison(
    NAME bitwise-rupture-lsw-normal-linear-mpi4
    REFERENCE rupture-lsw-normal-linear
    CANDIDATE rupture-lsw-normal-linear-mpi4
    TOLERANCE 0
    LABELS "bitwise;mpi;dr")
# a face at the boundary of a rank opens on both ranks alike
seissol_add_rupture(NAME rupture-lsw-opening-mpi4 FL 16 FAULT fault-lsw-opening.yaml RANKS 4
                    NO_SNAPSHOT SET ${SEISSOL_PATCH_OPENS} LABELS mpi)
seissol_add_comparison(
    NAME bitwise-rupture-lsw-opening-mpi4
    REFERENCE rupture-lsw-opening
    CANDIDATE rupture-lsw-opening-mpi4
    TOLERANCE 0
    LABELS "bitwise;mpi;dr")

# Several ranks can have a face for the same receiver on the fault: at the vertices and on the
# edges of the faces, and where there are several faults, as a face takes the receivers over and
# under it, however far away. The receiver belongs to the closest one of them, on whichever rank
# that is, and to the same one on any number of ranks.
foreach (ranks 1 4)
  seissol_add_rupture(NAME rupture-lsw-edges-mpi${ranks} FL 16 FAULT fault-lsw.yaml RANKS ${ranks}
                      SET "Pickpoint.PPFileName='faultreceiver-edges.dat'"
                      FILES faultreceiver-edges.dat NO_SNAPSHOT
                      LABELS mpi)
  seissol_add_rupture(NAME rupture-lsw-parallel-mpi${ranks} FL 16 FAULT fault-lsw.yaml
                      MESH fault96-parallel RANKS ${ranks}
                      SET "Pickpoint.PPFileName='faultreceiver-parallel.dat'"
                      FILES faultreceiver-parallel.dat NO_SNAPSHOT
                      LABELS mpi)
endforeach()
foreach (receivers edges parallel)
  seissol_add_comparison(
      NAME bitwise-rupture-lsw-${receivers}-mpi4
      REFERENCE rupture-lsw-${receivers}-mpi1
      CANDIDATE rupture-lsw-${receivers}-mpi4
      TOLERANCE 0
      LABELS "bitwise;mpi;dr")
endforeach()

# The cells next to the fault take a numerical flux of their own (numfluxnearfault, the Godunov
# flux by default), on all faces but those of the fault: a rank has to take it as well where only
# the cell of the other rank touches the fault, or the two sides of the face apply different fluxes.
seissol_add_rupture(NAME rupture-lsw-mixedflux FL 16 FAULT fault-lsw.yaml NO_SNAPSHOT
                    SET "equations.numflux='rusanov'")
seissol_add_rupture(NAME rupture-lsw-mixedflux-mpi4 FL 16 FAULT fault-lsw.yaml RANKS 4 NO_SNAPSHOT
                    SET "equations.numflux='rusanov'"
                    LABELS mpi)
seissol_add_comparison(
    NAME bitwise-rupture-lsw-mixedflux-mpi4
    REFERENCE rupture-lsw-mixedflux
    CANDIDATE rupture-lsw-mixedflux-mpi4
    TOLERANCE 0
    LABELS "bitwise;mpi;dr")

# The copy and interior layers of each cluster combined (SEISSOL_ICCOMBINE, with a threshold above
# the cells of any cluster here, see combineCopyInterior): the interior cells follow the copy cells
# into the copy layer, and the fault faces of the copy layer join those of the interior layer,
# which then wait for the halo as well. The same run, bit for bit.
seissol_add_rupture(NAME rupture-lsw-iccombine-mpi4 FL 16 FAULT fault-lsw.yaml RANKS 4 NO_SNAPSHOT
                    ENV "SEISSOL_ICCOMBINE=1000000"
                    LABELS mpi)
seissol_add_comparison(
    NAME bitwise-rupture-lsw-iccombine-mpi4
    REFERENCE rupture-lsw
    CANDIDATE rupture-lsw-iccombine-mpi4
    TOLERANCE 0
    LABELS "bitwise;mpi;dr")
# the fault faces alone (SEISSOL_ICCOMBINE_DR): the interior faces wait for the halo, and the
# interior cells next to them with them
seissol_add_rupture(NAME rupture-lsw-iccombine-faces-mpi4 FL 16 FAULT fault-lsw.yaml RANKS 4
                    NO_SNAPSHOT
                    ENV "SEISSOL_ICCOMBINE_DR=1000000"
                    LABELS mpi)
seissol_add_comparison(
    NAME bitwise-rupture-lsw-iccombine-faces-mpi4
    REFERENCE rupture-lsw
    CANDIDATE rupture-lsw-iccombine-faces-mpi4
    TOLERANCE 0
    LABELS "bitwise;mpi;dr")

# The numerical flux of the faces near the fault and of the others, by the parameter file and by a
# face map (see the numerical fluxes above).
seissol_add_rupture(NAME rupture-lsw-rusanov FL 16 FAULT fault-lsw.yaml NO_SNAPSHOT
                    SET ${SEISSOL_RUSANOV}
                    LABELS flux)
seissol_add_rupture(NAME rupture-lsw-facemap-mpi4 FL 16 FAULT fault-lsw.yaml RANKS 4
                    SET "MeshNml.FaceMapFile='facemap-rusanov.yaml'"
                    FILES facemap-rusanov.yaml
                    LABELS "mpi;flux")
seissol_add_comparison(
    NAME bitwise-rupture-lsw-facemap-mpi4
    REFERENCE rupture-lsw-rusanov
    CANDIDATE rupture-lsw-facemap-mpi4
    TOLERANCE 0
    LABELS "bitwise;mpi;dr;flux")

# The energy output, which sums over the cells and the faces of a rank and then
# over the ranks, in another order on another number of them or of threads: the
# sums are exact, so that the energies agree bit by bit, as the waves do. The
# cases of its own keep the parameters of the others, and with them their
# snapshots.
set(SEISSOL_ENERGY_OUTPUT "Output.EnergyOutput=1" "Output.EnergyOutputInterval=9.765625e-04")
# the energies in the medium and in the sponge are rounded on their own, and so
# add up to those of a run without a sponge only up to this
set(SEISSOL_ENERGY_SUMS 1e-13)
seissol_add_rupture(NAME rupture-lsw-energy FL 16 FAULT fault-lsw.yaml
                    SET ${SEISSOL_ENERGY_OUTPUT} NO_SNAPSHOT LABELS energy)
seissol_add_rupture(NAME rupture-lsw-energy-mpi4 FL 16 FAULT fault-lsw.yaml RANKS 4
                    SET ${SEISSOL_ENERGY_OUTPUT} LABELS "energy;mpi")
seissol_add_comparison(
    NAME bitwise-rupture-lsw-energy-mpi4
    REFERENCE rupture-lsw-energy
    CANDIDATE rupture-lsw-energy-mpi4
    TOLERANCE 0
    ENERGIES 0
    LABELS "bitwise;mpi;dr;energy")
seissol_add_rupture(NAME rupture-rs-fvw-tp-energy FL 103 FAULT fault-rs-fvw-tp.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_ENERGY_OUTPUT}
                    NO_SNAPSHOT LABELS energy)
seissol_add_rupture(NAME rupture-rs-fvw-tp-energy-threads4 FL 103 FAULT fault-rs-fvw-tp.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_ENERGY_OUTPUT} THREADS 4
                    LABELS "energy;threads")
seissol_add_comparison(
    NAME bitwise-rupture-rs-fvw-tp-energy-threads4
    REFERENCE rupture-rs-fvw-tp-energy
    CANDIDATE rupture-rs-fvw-tp-energy-threads4
    TOLERANCE 0
    ENERGIES 0
    LABELS "bitwise;threads;dr;energy")

# The sponge (see docs/sponge.rst), held against the run without one. The steps of a linear medium
# are linear: with one rate everywhere, its waves are those of the run without times exp(-rate t),
# apart from rounding, the memory variables of an attenuating medium and the fluid of a porous one
# included.
set(SEISSOL_SPONGE_BOX
    MESH skew48
    PARAMETERS wave.par
    STEPS 20
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    NO_SNAPSHOT
    ACTIVITY "v1:1e-12"
    LABELS "identity;sponge")
set(SEISSOL_SPONGE_ENERGIES "Output.EnergyOutput=1" "Output.EnergyOutputInterval=6.103515625e-04")
seissol_add_minitest(
    NAME sponge-skew48-none
    ${SEISSOL_SPONGE_BOX}
    SET ${SEISSOL_SPONGE_ENERGIES})
seissol_add_minitest(
    NAME sponge-skew48-uniform
    ${SEISSOL_SPONGE_BOX}
    SET ${SEISSOL_SPONGE_ENERGIES} "equations.SpongeFileName='sponge-uniform.yaml'"
    FILES sponge-uniform.yaml)
seissol_add_comparison(
    NAME identity-sponge-skew48-uniform
    REFERENCE sponge-skew48-none
    CANDIDATE sponge-skew48-uniform
    TOLERANCE 1e-12
    SINGLE_TOLERANCE 1e-4
    SCALE vector
    DECAY 1000
    LABELS "identity;sponge")
# In a sponge too weak to change anything, in a part of the cells, they are the same waves; and
# the energies, which the output gives for the medium and for the sponge apart, add up to theirs.
seissol_add_minitest(
    NAME sponge-skew48-idle
    ${SEISSOL_SPONGE_BOX}
    SET ${SEISSOL_SPONGE_ENERGIES} "equations.SpongeFileName='sponge-idle.yaml'"
    FILES sponge-idle.yaml)
seissol_add_comparison(
    NAME identity-sponge-skew48-idle
    REFERENCE sponge-skew48-none
    CANDIDATE sponge-skew48-idle
    TOLERANCE 1e-14
    SINGLE_TOLERANCE 1e-6
    SCALE column
    ENERGIES ${SEISSOL_ENERGY_SUMS}
    LABELS "identity;sponge;energy")
# a layer whose rate varies within the cells, up to one that leaves nothing, on one and on four
# ranks
foreach (ranks 1 4)
  seissol_add_minitest(
      NAME sponge-skew48-layer-mpi${ranks}
      ${SEISSOL_SPONGE_BOX}
      RANKS ${ranks}
      SET "equations.SpongeFileName='sponge-layer.yaml'"
      FILES sponge-layer.yaml)
endforeach()
seissol_add_comparison(
    NAME bitwise-sponge-skew48-layer
    REFERENCE sponge-skew48-layer-mpi1
    CANDIDATE sponge-skew48-layer-mpi4
    TOLERANCE 0
    LABELS "bitwise;sponge;mpi")
# With local time stepping, each cluster damps for the steps that it takes: a strong sponge in the
# layers of thin cells, whose steps are the shortest, and a weak one in the other cells give the
# waves of the run in which all cells take the short steps. Within a step, what a cell sends to its
# neighbors and shows to the receivers is not damped yet, hence a difference of the order of the rate
# times the step. (The fluid in a porous medium moves so little against the rock that its velocity
# hangs on the length of the step, with a sponge or without.)
set(SEISSOL_SPONGE_LTS
    MESH periodic324-lts
    PARAMETERS wave.par
    STEPS 512
    TIMESTEP 1.52587890625e-05
    REQUIRE ${SEISSOL_WAVE_MATERIALS} "equations!=poroelastic"
    NO_SNAPSHOT
    ACTIVITY "v1:1e-12"
    FILES sponge-thin.yaml
    LABELS "identity;sponge;lts;long")
seissol_add_minitest(
    NAME sponge-thin-gts
    ${SEISSOL_SPONGE_LTS}
    SET "Discretization.CFL=0.25" "equations.SpongeFileName='sponge-thin.yaml'")
foreach (ranks 1 3)
  seissol_add_minitest(
      NAME sponge-thin-lts-mpi${ranks}
      ${SEISSOL_SPONGE_LTS}
      LTS
      RANKS ${ranks}
      SET "Discretization.CFL=0.1" "equations.SpongeFileName='sponge-thin.yaml'")
endforeach()
seissol_add_comparison(
    NAME identity-sponge-thin-lts
    REFERENCE sponge-thin-gts
    CANDIDATE sponge-thin-lts-mpi1
    TOLERANCE 4e-2
    SCALE vector
    LABELS "identity;sponge;lts;long")
seissol_add_comparison(
    NAME bitwise-sponge-thin-lts
    REFERENCE sponge-thin-lts-mpi1
    CANDIDATE sponge-thin-lts-mpi3
    TOLERANCE 0
    LABELS "bitwise;sponge;lts;mpi;long")
# where the waves would grow, or the file says nothing of a sponge
seissol_add_minitest(
    NAME reject-sponge-negative
    MESH box48
    PARAMETERS wave.par
    STEPS 1
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    SET "equations.SpongeFileName='sponge-negative.yaml'"
    FILES sponge-negative.yaml
    EXPECT_FAILURE "has to be finite and at least zero"
    LABELS "smoke;sponge")
seissol_add_minitest(
    NAME reject-sponge-parameter
    MESH box48
    PARAMETERS wave.par
    STEPS 1
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    SET "equations.SpongeFileName='plasticity-weak.yaml'"
    FILES plasticity-weak.yaml
    EXPECT_FAILURE "does not supply damping"
    LABELS "smoke;sponge")

# The layer of cells that SeisSol puts in front of the absorbing boundary (see docs/sponge.rst). It
# has several times the cells of the mesh, hence the few steps: at the outer end of the layer, they
# take a sixth of the waves. The mesh with it does not depend on the number of ranks, also where the
# boundary turns inwards.
set(SEISSOL_LAYER_WAVE
    PARAMETERS wave.par
    STEPS 8
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    NO_SNAPSHOT
    ACTIVITY "v1:1e-12"
    LABELS "identity;sponge")
set(SEISSOL_LAYER_ENERGIES "Output.EnergyOutput=1" "Output.EnergyOutputInterval=2.44140625e-04")
foreach (ranks 1 4)
  seissol_add_minitest(
      NAME layer-slot60-mpi${ranks}
      MESH slot60
      ${SEISSOL_LAYER_WAVE}
      TIMESTEP 1.52587890625e-05
      RANKS ${ranks}
      SET ${SEISSOL_LAYER_ENERGIES} "AbsorbingLayer.Thickness=20" "AbsorbingLayer.Cells=2"
      EXPECT_SUMMARY "mesh.cells.sum=468")
endforeach()
seissol_add_comparison(
    NAME bitwise-layer-slot60
    REFERENCE layer-slot60-mpi1
    CANDIDATE layer-slot60-mpi4
    TOLERANCE 0
    LABELS "bitwise;sponge;mpi")
# the cells get larger towards the outside of the layer, and take larger steps (the receivers are in
# the layer: in front of a side, of an edge and of a corner of the mesh)
set(SEISSOL_LAYER_RECEIVERS "Output.RFileName='receiver-layer.dat'")
foreach (ranks 1 3)
  seissol_add_minitest(
      NAME layer-open96-lts-mpi${ranks}
      MESH open96
      ${SEISSOL_LAYER_WAVE}
      LTS
      STEPS 20
      RANKS ${ranks}
      SET ${SEISSOL_LAYER_RECEIVERS} "AbsorbingLayer.Thickness=700" "AbsorbingLayer.Growth=2"
      FILES receiver-layer.dat)
endforeach()
seissol_add_comparison(
    NAME bitwise-layer-open96-lts
    REFERENCE layer-open96-lts-mpi1
    CANDIDATE layer-open96-lts-mpi3
    TOLERANCE 0
    LABELS "bitwise;sponge;lts;mpi")
# the rate at which the waves decay in the layer, held against the same one from a file
seissol_add_minitest(
    NAME layer-open96
    MESH open96
    ${SEISSOL_LAYER_WAVE}
    SET ${SEISSOL_LAYER_RECEIVERS} "AbsorbingLayer.Thickness=100"
    FILES receiver-layer.dat)
seissol_add_minitest(
    NAME layer-open96-file
    MESH open96
    ${SEISSOL_LAYER_WAVE}
    REQUIRE equations=elastic
    SET ${SEISSOL_LAYER_RECEIVERS} "AbsorbingLayer.Thickness=100" "AbsorbingLayer.Strength=0"
        "equations.SpongeFileName='sponge-open96.yaml'"
    FILES receiver-layer.dat sponge-open96.yaml)
seissol_add_comparison(
    NAME identity-layer-open96-file
    REFERENCE layer-open96
    CANDIDATE layer-open96-file
    TOLERANCE 1e-11
    SINGLE_TOLERANCE 1e-5
    SCALE column
    LABELS "identity;sponge")
seissol_add_minitest(
    NAME layer-open96-restart
    MESH open96
    ${SEISSOL_LAYER_WAVE}
    RESTART 4
    SET ${SEISSOL_LAYER_RECEIVERS} "AbsorbingLayer.Thickness=100"
    FILES receiver-layer.dat)
seissol_add_comparison(
    NAME bitwise-layer-open96-restart
    REFERENCE layer-open96
    CANDIDATE layer-open96-restart
    TOLERANCE 0
    LABELS "bitwise;sponge;restart")
# The face map gives layers of their own to the faces of some tags. Where two of them meet at an
# edge of the mesh, the cells of both fill it; where they do on a plane, one passes into the other,
# or ends there.
set(SEISSOL_LAYER_TAGS "AbsorbingLayer.Thickness=50" "AbsorbingLayer.Strength=1")
seissol_add_minitest(
    NAME layer-open96-tags
    MESH open96-tags
    ${SEISSOL_LAYER_WAVE}
    SET ${SEISSOL_LAYER_TAGS} ${SEISSOL_LAYER_RECEIVERS}
        "MeshNml.facemapfile='facemap-layers.yaml'"
    FILES facemap-layers.yaml receiver-layer.dat
    EXPECT_SUMMARY "mesh.cells.sum=288")
seissol_add_minitest(
    NAME layer-open96-tags-file
    MESH open96-tags
    ${SEISSOL_LAYER_WAVE}
    REQUIRE equations=elastic
    SET ${SEISSOL_LAYER_RECEIVERS} "AbsorbingLayer.Thickness=50" "AbsorbingLayer.Strength=0"
        "MeshNml.facemapfile='facemap-layers-general.yaml'"
        "equations.SpongeFileName='sponge-open96-tags.yaml'"
    FILES facemap-layers-general.yaml receiver-layer.dat sponge-open96-tags.yaml)
seissol_add_comparison(
    NAME identity-layer-open96-tags-file
    REFERENCE layer-open96-tags
    CANDIDATE layer-open96-tags-file
    TOLERANCE 1e-11
    SINGLE_TOLERANCE 1e-5
    SCALE column
    LABELS "identity;sponge")
foreach (ranks 1 4)
  seissol_add_minitest(
      NAME layer-open96-halves-mpi${ranks}
      MESH open96-halves
      ${SEISSOL_LAYER_WAVE}
      RANKS ${ranks}
      SET ${SEISSOL_LAYER_TAGS} ${SEISSOL_LAYER_ENERGIES} "AbsorbingLayer.Cells=1"
          "MeshNml.facemapfile='facemap-layers.yaml'"
      FILES facemap-layers.yaml
      EXPECT_SUMMARY "mesh.cells.sum=288")
endforeach()
seissol_add_comparison(
    NAME bitwise-layer-open96-halves
    REFERENCE layer-open96-halves-mpi1
    CANDIDATE layer-open96-halves-mpi4
    TOLERANCE 0
    LABELS "bitwise;sponge;mpi")
# A layer in the mesh, at the ends of x: the waves decay in the cells that are close to them, also in
# those of the layer in front of the other sides, along which the ends of x go on.
set(SEISSOL_LAYER_INMESH
    ${SEISSOL_LAYER_ENERGIES} "Output.RFileName='receiver-layer-inmesh.dat'"
    "MeshNml.facemapfile='facemap-layers-inmesh.yaml'")
foreach (ranks 1 4)
  seissol_add_minitest(
      NAME layer-open96-inmesh-mpi${ranks}
      MESH open96-tags
      ${SEISSOL_LAYER_WAVE}
      RANKS ${ranks}
      SET ${SEISSOL_LAYER_TAGS} ${SEISSOL_LAYER_INMESH}
      FILES facemap-layers-inmesh.yaml receiver-layer-inmesh.dat
      EXPECT_SUMMARY "mesh.cells.sum=240")
endforeach()
seissol_add_comparison(
    NAME bitwise-layer-open96-inmesh
    REFERENCE layer-open96-inmesh-mpi1
    CANDIDATE layer-open96-inmesh-mpi4
    TOLERANCE 0
    LABELS "bitwise;sponge;mpi")
seissol_add_minitest(
    NAME layer-open96-inmesh-file
    MESH open96-tags
    ${SEISSOL_LAYER_WAVE}
    REQUIRE equations=elastic
    SET ${SEISSOL_LAYER_INMESH} "AbsorbingLayer.Thickness=50" "AbsorbingLayer.Strength=0"
        "equations.SpongeFileName='sponge-open96-inmesh.yaml'"
    FILES facemap-layers-inmesh.yaml receiver-layer-inmesh.dat sponge-open96-inmesh.yaml)
seissol_add_comparison(
    NAME identity-layer-open96-inmesh-file
    REFERENCE layer-open96-inmesh-mpi1
    CANDIDATE layer-open96-inmesh-file
    TOLERANCE 1e-11
    SINGLE_TOLERANCE 1e-5
    SCALE column
    LABELS "identity;sponge")
# face maps that say something about a layer that SeisSol does not understand
foreach (case "misspelled:It knows: thickness, strength, output, extrude"
              "surface:Only absorbing ones" "thickness:says how thick it is")
  string(REGEX REPLACE ":.*" "" name ${case})
  string(REGEX REPLACE "^[a-z]*:" "" message ${case})
  seissol_add_minitest(
      NAME reject-layer-${name}
      MESH open96
      PARAMETERS wave.par
      STEPS 1
      REQUIRE ${SEISSOL_WAVE_MATERIALS}
      SET "MeshNml.facemapfile='facemap-layer-${name}.yaml'"
      FILES facemap-layer-${name}.yaml
      EXPECT_FAILURE "${message}"
      LABELS "smoke;sponge")
endforeach()
# where there is no absorbing boundary, and where the layers of two faces would meet
seissol_add_minitest(
    NAME reject-layer-closed
    MESH box48
    PARAMETERS wave.par
    STEPS 1
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    SET "AbsorbingLayer.Thickness=100"
    EXPECT_FAILURE "no face on its boundary is an absorbing one"
    LABELS "smoke;sponge")
seissol_add_minitest(
    NAME reject-layer-folded
    MESH slot60
    PARAMETERS wave.par
    STEPS 1
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    SET "AbsorbingLayer.Thickness=30"
    EXPECT_FAILURE "would fold over itself"
    LABELS "smoke;sponge")

# The clusters take their steps along the time stepping plan (SEISSOL_TIMESTEPPING_PLAN, see
# TimeManager::followPlan) instead of deciding them as actors: the same run, bit for bit, with the
# faces of a fault and through two epochs (the receivers write after 32 of the 64 steps).
seissol_add_rupture(NAME rupture-lsw-plan FL 16 FAULT fault-lsw.yaml NO_SNAPSHOT
                    SET "Output.ReceiverOutputInterval=0.001953125"
                    ENV "SEISSOL_TIMESTEPPING_PLAN=1"
                    LABELS plan)
seissol_add_comparison(
    NAME bitwise-rupture-lsw-plan
    REFERENCE rupture-lsw
    CANDIDATE rupture-lsw-plan
    TOLERANCE 0
    LABELS "bitwise;dr;plan")
# the faces of a layer are solved by the threads side by side, and a law that keeps the scratch of
# a face in itself shares it among them: thermal pressurization prepares coefficients for a face
# that the slip-rate solve reads afterwards
seissol_add_rupture(NAME rupture-rs-fvw-tp-threads4 FL 103 FAULT fault-rs-fvw-tp.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} THREADS 4 LABELS threads)
seissol_add_comparison(
    NAME bitwise-rupture-rs-fvw-tp-threads4
    REFERENCE rupture-rs-fvw-tp
    CANDIDATE rupture-rs-fvw-tp-threads4
    TOLERANCE 0
    LABELS "bitwise;threads;dr")

# a deprecated spelling of the same law has to give the same run
seissol_add_comparison(
    NAME identity-lsw-legacy
    REFERENCE rupture-lsw
    CANDIDATE rupture-lsw-legacy
    TOLERANCE 0
    LABELS "identity;dr")
# StateResampling = 'none' leaves nothing of the resampling: FL=16 becomes FL=6
# with a strength that follows its slip weakening at once. The on-fault output
# of FL=6 takes the strength its friction solver stored last, the one of FL=16
# computes it anew, so that only the waves are held against each other.
seissol_add_comparison(
    NAME identity-lsw-unresampled
    REFERENCE rupture-lsw-unregularized
    CANDIDATE rupture-lsw-unresampled
    TOLERANCE 0
    RECEIVERS volume
    LABELS "identity;dr")
# the same for rate and state, whose Newton iteration the regularization enters
seissol_add_comparison(
    NAME identity-rs-fvw-tp-unregularized
    REFERENCE rupture-rs-fvw-tp
    CANDIDATE rupture-rs-fvw-tp-unregularized
    TOLERANCE 1e-12
    SINGLE_TOLERANCE 1e-5
    SCALE vector
    RECEIVERS volume
    LABELS "identity;dr")

# and with the dilatancy, whose pressure the Newton iteration takes in as well
seissol_add_comparison(
    NAME identity-rs-fvw-drained
    REFERENCE rupture-rs-fvw
    CANDIDATE rupture-rs-fvw-drained
    TOLERANCE 1e-11
    SINGLE_TOLERANCE 1e-4
    RECEIVERS volume
    LABELS "identity;dr")

# and with a shear zone that takes an infinite stress to flow, whose solve takes
# the shear heating from the traction rather than from the strength
foreach (law fvw fvw-tp)
  seissol_add_comparison(
      NAME identity-rs-${law}-no-flow
      REFERENCE rupture-rs-${law}
      CANDIDATE rupture-rs-${law}-no-flow
      TOLERANCE 1e-10
      SINGLE_TOLERANCE 1e-4
      SCALE column
      RECEIVERS volume
      LABELS "identity;dr")
endforeach()

# A nucleation takes its onset and its rise time per point from the fault file
# where it provides them, and from the parameter file otherwise. The same values
# have to give the same run either way. A face holds the onsets and rise times
# of all its stress sources together, which the fault file does not know of.
# The parameter file of the case reading them from the fault file has values
# that would show if they were taken.
seissol_add_rupture(NAME rupture-lsw-onset FL 16 FAULT fault-lsw.yaml
                    SET "DynamicRupture.s_0=2.44140625e-04" NO_SNAPSHOT)
seissol_add_rupture(NAME rupture-lsw-onset-easi FL 16 FAULT fault-lsw-onset.yaml
                    SET "DynamicRupture.s_0=1.0" "DynamicRupture.t_0=1.0" NO_SNAPSHOT)
seissol_add_comparison(
    NAME identity-lsw-onset-easi
    REFERENCE rupture-lsw-onset
    CANDIDATE rupture-lsw-onset-easi
    TOLERANCE 0
    LABELS "identity;dr")

# ---------------------------------------------------------------------------
# Stage 1: restart from a checkpoint. A restart in the middle of a rupture has
# to go on as the run does without one: the state of the fault and of the
# cells comes from the checkpoint. A restart continues the files of the volume
# receivers but starts those of the on-fault receivers anew, with a sample at
# its time: the wave field of the checkpoint, where the run without a restart
# has the prediction of the step before (RESTARTED).
# ---------------------------------------------------------------------------

# Without a fault, a checkpoint still has the datasets of the state of a fault;
# they hold no entry then.
seissol_add_minitest(
    NAME smoke-box48-restart
    MESH box48
    PARAMETERS wave.par
    STEPS 20
    RESTART 10
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    ACTIVITY "v1:1e-12"
    LABELS "smoke;restart")
seissol_add_comparison(
    NAME bitwise-box48-restart
    REFERENCE smoke-box48
    CANDIDATE smoke-box48-restart
    TOLERANCE 0
    LABELS "bitwise;restart")

seissol_add_rupture(NAME rupture-lsw-restart FL 16 FAULT fault-lsw.yaml RESTART 32
                    EXPECT_LOG ${SEISSOL_COARSE_COHESIVE_ZONE} LABELS restart)
seissol_add_comparison(
    NAME bitwise-rupture-lsw-restart
    REFERENCE rupture-lsw
    CANDIDATE rupture-lsw-restart
    TOLERANCE 0
    RESTARTED 0.5
    LABELS "bitwise;restart;dr")
# the damping has no state of its own; its parameters come from the fault file again
seissol_add_rupture(NAME rupture-lsw-damping-restart FL 16 FAULT fault-lsw-damping.yaml
                    SET ${SEISSOL_DAMPING} "DynamicRupture.nrd_exponent=4" RESTART 32 NO_SNAPSHOT
                    LABELS restart)
seissol_add_comparison(
    NAME bitwise-rupture-lsw-damping-restart
    REFERENCE rupture-lsw-damping
    CANDIDATE rupture-lsw-damping-restart
    TOLERANCE 0
    RESTARTED 0.5
    LABELS "bitwise;restart;dr")
# the drag of the roughness follows the slip, which a checkpoint has anyway
seissol_add_rupture(NAME rupture-lsw-rough-restart FL 16 FAULT fault-lsw-rough.yaml
                    SET ${SEISSOL_DRAG} RESTART 32 NO_SNAPSHOT LABELS restart)
seissol_add_comparison(
    NAME bitwise-rupture-lsw-rough-restart
    REFERENCE rupture-lsw-rough
    CANDIDATE rupture-lsw-rough-restart
    TOLERANCE 0
    RESTARTED 0.5
    LABELS "bitwise;restart;dr")
# the width of the gap and all the opening so far are a state of their own; the checkpoint is from
# a time at which the patch is open
seissol_add_rupture(NAME rupture-lsw-opening-restart FL 16 FAULT fault-lsw-opening.yaml
                    SET ${SEISSOL_PATCH_OPENS} RESTART 32 NO_SNAPSHOT LABELS restart)
seissol_add_comparison(
    NAME bitwise-rupture-lsw-opening-restart
    REFERENCE rupture-lsw-opening
    CANDIDATE rupture-lsw-opening-restart
    TOLERANCE 0
    RESTARTED 0.5
    LABELS "bitwise;restart;dr")
seissol_add_rupture(NAME rupture-rs-fvw-tp-opening-restart FL 103
                    FAULT fault-rs-fvw-tp-opening.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_PATCH_OPENS} RESTART 32
                    NO_SNAPSHOT LABELS restart)
seissol_add_comparison(
    NAME bitwise-rupture-rs-fvw-tp-opening-restart
    REFERENCE rupture-rs-fvw-tp-opening
    CANDIDATE rupture-rs-fvw-tp-opening-restart
    TOLERANCE 0
    RESTARTED 0.5
    LABELS "bitwise;restart;dr")
# the first sweep over the time points of a step starts from the slip rate that the step before has
# left
seissol_add_rupture(NAME rupture-lsw-collocation-restart FL 16 FAULT fault-lsw.yaml
                    SET ${SEISSOL_COLLOCATION} RESTART 32 NO_SNAPSHOT LABELS restart)
seissol_add_comparison(
    NAME bitwise-rupture-lsw-collocation-restart
    REFERENCE rupture-lsw-collocation
    CANDIDATE rupture-lsw-collocation-restart
    TOLERANCE 0
    RESTARTED 0.5
    LABELS "bitwise;restart;dr")
# the regularized strength together with the state of the thermal pressurization
seissol_add_rupture(NAME rupture-lsw-bimaterial-tp-damping-restart FL 6
                    FAULT fault-lsw-tp-damping.yaml SET ${SEISSOL_LSW_TERMS} RESTART 32 NO_SNAPSHOT
                    LABELS restart)
seissol_add_comparison(
    NAME bitwise-rupture-lsw-bimaterial-tp-damping-restart
    REFERENCE rupture-lsw-bimaterial-tp-damping
    CANDIDATE rupture-lsw-bimaterial-tp-damping-restart
    TOLERANCE 0
    RESTARTED 0.5
    LABELS "bitwise;restart;dr")
# the regularized normal stress of rate and state
seissol_add_rupture(NAME rupture-rs-fvw-tp-regularized-restart FL 103 FAULT fault-rs-fvw-tp.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_REGULARIZED} RESTART 32
                    NO_SNAPSHOT LABELS restart)
seissol_add_comparison(
    NAME bitwise-rupture-rs-fvw-tp-regularized-restart
    REFERENCE rupture-rs-fvw-tp-regularized
    CANDIDATE rupture-rs-fvw-tp-regularized-restart
    TOLERANCE 0
    RESTARTED 0.5
    LABELS "bitwise;restart;dr")
# the porosity of the shear zone and the pressure of its fluid
seissol_add_rupture(NAME rupture-rs-fvw-dilatancy-restart FL 103
                    FAULT fault-rs-fvw-dilatancy.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_DILATANCY} RESTART 32
                    NO_SNAPSHOT LABELS restart)
seissol_add_comparison(
    NAME bitwise-rupture-rs-fvw-dilatancy-restart
    REFERENCE rupture-rs-fvw-dilatancy
    CANDIDATE rupture-rs-fvw-dilatancy-restart
    TOLERANCE 0
    RESTARTED 0.5
    LABELS "bitwise;restart;dr")
# the flow of the shear zone, whose state is the one of the friction
seissol_add_rupture(NAME rupture-rs-fvw-tp-flow-restart FL 103 FAULT fault-rs-fvw-tp-flow.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_FLOW} RESTART 32
                    NO_SNAPSHOT LABELS restart)
seissol_add_comparison(
    NAME bitwise-rupture-rs-fvw-tp-flow-restart
    REFERENCE rupture-rs-fvw-tp-flow
    CANDIDATE rupture-rs-fvw-tp-flow-restart
    TOLERANCE 0
    RESTARTED 0.5
    LABELS "bitwise;restart;dr")
# Rate and state with thermal pressurization carries more of the state of a
# fault through a checkpoint: the state variable, the convergence of its
# solver, and the temperature, the pore pressure and their transforms Theta
# and Sigma on the grid of the diffusion across the shear zone.
seissol_add_rupture(NAME rupture-rs-fvw-tp-restart FL 103 FAULT fault-rs-fvw-tp.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} RESTART 32 LABELS restart)
seissol_add_comparison(
    NAME bitwise-rupture-rs-fvw-tp-restart
    REFERENCE rupture-rs-fvw-tp
    CANDIDATE rupture-rs-fvw-tp-restart
    TOLERANCE 0
    RESTARTED 0.5
    LABELS "bitwise;restart;dr")

# A checkpoint tells the copies of the cells and of the fault faces apart, so
# the restart of a run of copies goes on as that run does. It restarts only the
# simulations it was written with: in a run of other ones, the data of a copy
# would land on another.
seissol_add_rupture(NAME rupture-lsw-copies FL 16 FAULT fault-lsw.yaml
                    SET "equations.SimCount=${SEISSOL_COPIES_SIMULATIONS}" NO_SNAPSHOT
                    LABELS copies)
seissol_add_rupture(NAME rupture-lsw-copies-restart FL 16 FAULT fault-lsw.yaml
                    SET "equations.SimCount=${SEISSOL_COPIES_SIMULATIONS}" RESTART 32
                    LABELS "copies;restart")
seissol_add_comparison(
    NAME bitwise-rupture-lsw-copies-restart
    REFERENCE rupture-lsw-copies
    CANDIDATE rupture-lsw-copies-restart
    TOLERANCE 0
    RESTARTED 0.5
    LABELS "bitwise;copies;restart;dr")
seissol_add_rupture(NAME rupture-lsw-copies-restart-fused FL 16 FAULT fault-lsw.yaml
                    SET "equations.SimCount=${SEISSOL_COPIES_SIMULATIONS}" RESTART 32
                    RESTART_SET "equations.SimCount=${SEISSOL_CAP_SIMULATIONS}"
                    EXPECT_FAILURE "restarts only the simulations it was written with"
                    LABELS "copies;restart")

# ---------------------------------------------------------------------------
# Stage 1: a fault per simulation. Every second simulation takes a fault that
# weakens over twice the slip, in both copies of the fault faces and in the
# fused simulations of each. The runs whose simulations all take the one or the
# other fault hold them alike, on the fault and off it, and so does the run on
# four ranks, where fault faces end up in the copy layer.
# ---------------------------------------------------------------------------

seissol_add_rupture(NAME rupture-lsw-copies-dc FL 16 FAULT fault-lsw-dc.yaml
                    SET "equations.SimCount=${SEISSOL_COPIES_SIMULATIONS}" NO_SNAPSHOT
                    LABELS copies)
set(SEISSOL_COPIES_FAULTS "equations.SimCount=${SEISSOL_COPIES_SIMULATIONS}")
math(EXPR _copies_last "${SEISSOL_COPIES_SIMULATIONS} - 1")
foreach (_copies_simulation RANGE ${_copies_last})
  math(EXPR _copies_odd "${_copies_simulation} % 2")
  if (_copies_odd)
    list(APPEND SEISSOL_COPIES_FAULTS
         "DynamicRupture.ModelFileName${_copies_simulation}='fault-lsw-dc.yaml'")
  endif()
endforeach()
seissol_add_rupture(NAME rupture-lsw-copies-faults FL 16 FAULT fault-lsw.yaml
                    FILES fault-lsw-dc.yaml SET ${SEISSOL_COPIES_FAULTS} NO_SNAPSHOT
                    LABELS copies)
seissol_add_rupture(NAME rupture-lsw-copies-faults-mpi4 FL 16 FAULT fault-lsw.yaml RANKS 4
                    FILES fault-lsw-dc.yaml SET ${SEISSOL_COPIES_FAULTS}
                    LABELS "copies;mpi")
seissol_add_comparison(
    NAME bitwise-rupture-lsw-copies-faults-lsw
    REFERENCE rupture-lsw-copies
    CANDIDATE rupture-lsw-copies-faults
    TOLERANCE 0
    SIMULATIONS ${SEISSOL_COPIES_EVEN}
    LABELS "bitwise;copies;dr")
seissol_add_comparison(
    NAME bitwise-rupture-lsw-copies-faults-dc
    REFERENCE rupture-lsw-copies-dc
    CANDIDATE rupture-lsw-copies-faults
    TOLERANCE 0
    SIMULATIONS ${SEISSOL_COPIES_ODD}
    LABELS "bitwise;copies;dr")
seissol_add_comparison(
    NAME bitwise-rupture-lsw-copies-faults-mpi4
    REFERENCE rupture-lsw-copies-faults
    CANDIDATE rupture-lsw-copies-faults-mpi4
    TOLERANCE 0
    LABELS "bitwise;mpi;copies;dr")

# ---------------------------------------------------------------------------
# Stage 1: the faces of a fault, whichever faces of their cells they are.
#
# SeisSol numbers the vertices of a cell by their ids, which decide which face
# of each of its two cells a fault face is, and with it the variant of every
# kernel that works on it. Of the 14 pairs of faces that this numbering allows
# on the two sides of a face, the meshes numbered along the lattice hold
# (3, 0) and (3, 1) only; their copies with the vertices numbered at random
# hold the others (see minimesh.py, RELABELLED). A welded fault has to be the
# absence of a fault there as well.
#
# A fully symmetric quadrature rule on the faces, as Dunavant's, puts the
# points of a face where they are whichever face it is, so that a rupture on a
# relabelled mesh differs from the one on the original by rounding only; with
# Stroud's, the points move with the numbering, and only the exact solutions
# hold the cases on relabelled meshes (Stage 2). The same goes for the side of
# the fault that the reference point makes its plus side: on the other side,
# it turns the fault normal and with it the strike around, but not the dip
# (see docs/parameter-file.rst). With the jump across the fault turned around
# as well, that leaves the strike components of the fault receivers and the
# normal stress as they are, and turns the dip components and the normal
# velocity around.
#
# The differences are relative to the largest value of their column: a value
# that passes through zero, as the shear stress of a wave does, magnifies a
# difference by rounding beyond any bound.
# ---------------------------------------------------------------------------

seissol_add_minitest(
    NAME smoke-box48-relabel
    MESH box48-relabel
    PARAMETERS wave.par
    STEPS 20
    REQUIRE equations=elastic
    ACTIVITY "v1:1e-12"
    NO_SNAPSHOT
    LABELS "smoke;relabel")
seissol_add_minitest(
    NAME smoke-fault48-relabel
    MESH fault48-relabel
    PARAMETERS wave.par
    STEPS 20
    REQUIRE equations=elastic
    SET ${SEISSOL_WELDED}
    FILES fault-welded.yaml
    ACTIVITY "v1:1e-12"
    NO_SNAPSHOT
    LABELS "smoke;dr;relabel")
# box48-relabel is numbered as fault48-relabel (see minimesh.py, RELABELLED):
# the projection of the initial wave depends on the numbering
seissol_add_comparison(
    NAME identity-fault48-relabel-nofault
    REFERENCE smoke-box48-relabel
    CANDIDATE smoke-fault48-relabel
    TOLERANCE ${SEISSOL_WELDED_ROUNDING}
    SINGLE_TOLERANCE ${SEISSOL_WELDED_ROUNDING_SINGLE}
    SCALE column
    LABELS "identity;dr;relabel")

# the columns of the fault receivers that the other plus side turns around
set(SEISSOL_TURNED_COLUMNS SRd T_d Td0 Sld u_n)
set(SEISSOL_MIRRORED "DynamicRupture.XRef=1.0e5")

seissol_add_rupture(NAME rupture-lsw-relabel FL 16 FAULT fault-lsw.yaml MESH fault48-relabel
                    NO_SNAPSHOT REQUIRE dr-quad-rule=dunavant LABELS relabel)
seissol_add_rupture(NAME rupture-rs-fvw-tp-relabel FL 103 FAULT fault-rs-fvw-tp.yaml
                    MESH fault48-relabel SET ${SEISSOL_RS_FVW} ${SEISSOL_TP}
                    NO_SNAPSHOT REQUIRE dr-quad-rule=dunavant LABELS relabel)
seissol_add_rupture(NAME rupture-lsw-mirror FL 16 FAULT fault-lsw.yaml
                    SET ${SEISSOL_MIRRORED}
                    NO_SNAPSHOT REQUIRE dr-quad-rule=dunavant LABELS mirror)
seissol_add_rupture(NAME rupture-rs-fvw-tp-mirror FL 103 FAULT fault-rs-fvw-tp.yaml
                    MESH fault48-relabel SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_MIRRORED}
                    NO_SNAPSHOT REQUIRE dr-quad-rule=dunavant LABELS "relabel;mirror")
seissol_add_rupture(NAME rupture-lsw-opening-mirror FL 16 FAULT fault-lsw-opening.yaml
                    SET ${SEISSOL_PATCH_OPENS} ${SEISSOL_MIRRORED}
                    NO_SNAPSHOT REQUIRE dr-quad-rule=dunavant LABELS mirror)
# The rounding grows with the rupture, the more so with rate and state and thermal
# pressurization: to 8e-13 and 1.4e-10 of the largest value of a column in double precision, and
# to 2.2e-4 and 4.9e-2 in single, there in the components along the dip, which a rupture along the
# strike leaves small (and to 1.4e-3 for the linear slip weakening in single precision with GCC 13
# on hsw). So the single precision holds a component or a sign turned the wrong way, the double
# precision the identity; each tolerance leaves room for the rounding of other compilers and
# processors.
set(SEISSOL_RUPTURE_ROUNDING_lsw 1e-10)
set(SEISSOL_RUPTURE_ROUNDING_SINGLE_lsw 1e-2)
set(SEISSOL_RUPTURE_ROUNDING_rs-fvw-tp 1e-8)
set(SEISSOL_RUPTURE_ROUNDING_SINGLE_rs-fvw-tp 0.2)
seissol_add_comparison(
    NAME identity-rupture-lsw-undamped
    REFERENCE rupture-lsw
    CANDIDATE rupture-lsw-undamped
    TOLERANCE ${SEISSOL_RUPTURE_ROUNDING_lsw}
    SINGLE_TOLERANCE ${SEISSOL_RUPTURE_ROUNDING_SINGLE_lsw}
    SCALE column
    LABELS "identity;dr")
seissol_add_comparison(
    NAME identity-rupture-lsw-smooth
    REFERENCE rupture-lsw
    CANDIDATE rupture-lsw-smooth
    TOLERANCE 0
    LABELS "identity;dr")
foreach (law lsw rs-fvw-tp)
  seissol_add_comparison(
      NAME identity-rupture-${law}-closed
      REFERENCE rupture-${law}
      CANDIDATE rupture-${law}-closed
      TOLERANCE 0
      LABELS "identity;dr")
endforeach()
seissol_add_comparison(
    NAME identity-rupture-lsw-opening-mirror
    REFERENCE rupture-lsw-opening
    CANDIDATE rupture-lsw-opening-mirror
    TOLERANCE ${SEISSOL_RUPTURE_ROUNDING_lsw}
    SINGLE_TOLERANCE ${SEISSOL_RUPTURE_ROUNDING_SINGLE_lsw}
    SCALE column
    NEGATE ${SEISSOL_TURNED_COLUMNS}
    LABELS "identity;dr;mirror")
foreach (law lsw rs-fvw-tp)
  seissol_add_comparison(
      NAME identity-rupture-${law}-relabel
      REFERENCE rupture-${law}
      CANDIDATE rupture-${law}-relabel
      TOLERANCE ${SEISSOL_RUPTURE_ROUNDING_${law}}
      SINGLE_TOLERANCE ${SEISSOL_RUPTURE_ROUNDING_SINGLE_${law}}
      SCALE column
      LABELS "identity;dr;relabel")
  seissol_add_comparison(
      NAME identity-rupture-${law}-mirror
      REFERENCE rupture-${law}
      CANDIDATE rupture-${law}-mirror
      TOLERANCE ${SEISSOL_RUPTURE_ROUNDING_${law}}
      SINGLE_TOLERANCE ${SEISSOL_RUPTURE_ROUNDING_SINGLE_${law}}
      SCALE column
      NEGATE ${SEISSOL_TURNED_COLUMNS}
      LABELS "identity;dr;mirror")
endforeach()

# ---------------------------------------------------------------------------
# Stage 2: friction laws against an exact solution (seissol_add_fault1d).
#
# On fault1d, a uniform fault stays uniform: nothing is transferred along it,
# each side radiates a plane shear wave, and every point of the fault solves the
# same ordinary differential equation, which fault1d.py integrates to far below
# the error of the case. The fault receivers are compared with it, and so are
# the receivers in the volume, which the wave reaches. What this cannot see is
# a rupture front: there is none on a fault that breaks everywhere at once.
#
# The inputs are those of the cases on fault48, slowed down where the friction
# law would change the slip rate within a few steps: a shear wave takes ten
# milliseconds through a cell of fault1d, and a slip rate that changes faster
# sends out a wave the mesh does not resolve. Like the convergence cases, these
# run for long, so they carry that label too.
#
# An anisotropic build runs them all with material-anisotropic.yaml, which is
# isotropic in effect, and adds media with tilted axes: there the radiation
# damping depends on the direction of the slip, which then leaves the direction
# of the traction, and the slip changes the normal stress.
# ---------------------------------------------------------------------------

set(SEISSOL_FAULT1D_TP_OUTPUT "Pickpoint.OutputMask=1 1 1 1 1 1 0 1 1 1 1 1")
# The elementwise output as well, every 64 steps and on faces split in four, which
# takes its values from the degrees of freedom at the end of a step, where the
# receivers take them from the expansion of the step in time; its deviations are
# those of the receivers, prefixed with elementwise-
set(SEISSOL_FAULT1D_ELEMENTWISE "DynamicRupture.OutputPointType=5"
    "Elementwise.printtimeinterval_sec=3.90625e-03" "Elementwise.refinement_strategy=2"
    "Elementwise.refinement=1")
set(SEISSOL_FAULT1D_ELEMENTWISE_MASK "Elementwise.OutputMask=1 1 1 1 1 1 0 1 1 1 1 0")
set(SEISSOL_FAULT1D_ELEMENTWISE_TP_MASK "Elementwise.OutputMask=1 1 1 1 1 1 0 1 1 1 1 1")

seissol_add_fault1d(NAME fault1d-lsw FL 16 FAULT fault1d-lsw.yaml
                    SET ${SEISSOL_FAULT1D_ELEMENTWISE} ${SEISSOL_FAULT1D_ELEMENTWISE_MASK}
                    LABELS convergence)
# with a layer in front of the absorbing boundary, in which the waves decay (see docs/sponge.rst):
# the shear waves of the fault go straight into it, and nothing of them comes back
seissol_add_fault1d(NAME fault1d-lsw-layer FL 16 FAULT fault1d-lsw.yaml
                    SET ${SEISSOL_FAULT1D_ELEMENTWISE} ${SEISSOL_FAULT1D_ELEMENTWISE_MASK}
                        "AbsorbingLayer.Thickness=100"
                    LABELS "convergence;sponge")
# the forced rupture weakens the fault over t_0
seissol_add_fault1d(NAME fault1d-lsw-forced FL 16 FAULT fault1d-lsw-forced.yaml
                    SET ${SEISSOL_NO_NUCLEATION} "DynamicRupture.t_0=3.125e-02"
                    LABELS convergence)
# neither strength nor traction before the nucleation loads the fault
seissol_add_fault1d(NAME fault1d-lsw-unstressed FL 16 FAULT fault1d-lsw-unstressed.yaml
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-lsw-tpapprox FL 1058 FAULT fault1d-lsw.yaml
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-lsw-tpapprox-regularized FL 1058 FAULT fault1d-lsw.yaml
                    SET ${SEISSOL_REGULARIZED}
                    LABELS convergence)
# the radiation damping of two media; across a fault that slips uniformly, the
# normal stress does not change, so the Prakash-Clifton regularization holds it
seissol_add_fault1d(NAME fault1d-lsw-bimaterial FL 6 FAULT fault1d-lsw.yaml
                    MESH fault1d-bimaterial
                    SET "DynamicRupture.pc_vstar=0.1" "DynamicRupture.pc_prakashLength=0.1"
                    LABELS convergence)
# the nonlinear radiation damping, which has to share the traction with the waves, with an exponent
# of its own for each law
seissol_add_fault1d(NAME fault1d-lsw-damping FL 16 FAULT fault1d-lsw-damping.yaml
                    SET ${SEISSOL_DAMPING} "DynamicRupture.nrd_exponent=4"
                        ${SEISSOL_FAULT1D_ELEMENTWISE} ${SEISSOL_FAULT1D_ELEMENTWISE_MASK}
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-lsw-tpapprox-damping FL 1058 FAULT fault1d-lsw-damping.yaml
                    SET ${SEISSOL_DAMPING} "DynamicRupture.nrd_exponent=16"
                    LABELS convergence)
# the drag of the roughness, which points against the slip so far and not against the slip rate
seissol_add_fault1d(NAME fault1d-lsw-rough FL 16 FAULT fault1d-lsw-rough.yaml
                    SET ${SEISSOL_DRAG}
                        ${SEISSOL_FAULT1D_ELEMENTWISE} ${SEISSOL_FAULT1D_ELEMENTWISE_MASK}
                    LABELS convergence)
# The slip rate as a polynomial in time. What is left of the errors comes from the steps in which
# the fault begins to slip or reaches the critical slip, where the slip rate has a kink.
seissol_add_fault1d(NAME fault1d-lsw-collocation FL 16 FAULT fault1d-lsw.yaml
                    SET ${SEISSOL_COLLOCATION}
                        ${SEISSOL_FAULT1D_ELEMENTWISE} ${SEISSOL_FAULT1D_ELEMENTWISE_MASK}
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-lsw-forced-collocation FL 16 FAULT fault1d-lsw-forced.yaml
                    SET ${SEISSOL_COLLOCATION} ${SEISSOL_NO_NUCLEATION}
                        "DynamicRupture.t_0=3.125e-02"
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-lsw-tpapprox-collocation FL 1058 FAULT fault1d-lsw.yaml
                    SET ${SEISSOL_COLLOCATION}
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-lsw-damping-collocation FL 16 FAULT fault1d-lsw-damping.yaml
                    SET ${SEISSOL_COLLOCATION} ${SEISSOL_DAMPING} "DynamicRupture.nrd_exponent=4"
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-lsw-bimaterial-damping FL 6 FAULT fault1d-lsw-damping.yaml
                    MESH fault1d-bimaterial
                    SET ${SEISSOL_DAMPING} "DynamicRupture.nrd_exponent=2"
                        "DynamicRupture.pc_vstar=0.1" "DynamicRupture.pc_prakashLength=0.1"
                    LABELS convergence)
# thermal pressurization: the strength heats the shear zone, the cohesion included, and the
# nonlinear radiation damping does not; with FL=6, the strength follows the pressure with a delay
set(SEISSOL_PRESSURIZED ${SEISSOL_TP} "DynamicRupture.tp_iniPressure=-20.0e6"
                        ${SEISSOL_FAULT1D_TP_OUTPUT})
seissol_add_fault1d(NAME fault1d-lsw-tp FL 16 FAULT fault1d-lsw-tp.yaml
                    SET ${SEISSOL_PRESSURIZED}
                        ${SEISSOL_FAULT1D_ELEMENTWISE} ${SEISSOL_FAULT1D_ELEMENTWISE_TP_MASK}
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-lsw-tp-damping FL 16 FAULT fault1d-lsw-tp-damping.yaml
                    SET ${SEISSOL_PRESSURIZED} ${SEISSOL_DAMPING} "DynamicRupture.nrd_exponent=4"
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-lsw-bimaterial-tp FL 6 FAULT fault1d-lsw-tp.yaml
                    MESH fault1d-bimaterial
                    SET ${SEISSOL_PRESSURIZED}
                        "DynamicRupture.pc_vstar=0.1" "DynamicRupture.pc_prakashLength=0.1"
                    LABELS convergence)
foreach (law aging:3 slip:4 svw:7)
  string(REPLACE ":" ";" law ${law})
  list(GET law 0 name)
  list(GET law 1 number)
  seissol_add_fault1d(NAME fault1d-rs-${name} FL ${number} FAULT fault1d-rs-${name}.yaml
                      STEPS 2048 SET ${SEISSOL_RS} LABELS convergence)
endforeach()
seissol_add_fault1d(NAME fault1d-rs-svw-tp FL 7 FAULT fault1d-rs-svw-tp.yaml
                    STEPS 2048 SET ${SEISSOL_RS} ${SEISSOL_TP} ${SEISSOL_FAULT1D_TP_OUTPUT}
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-rs-fvw FL 103 FAULT fault1d-rs-fvw.yaml
                    STEPS 2048 SET ${SEISSOL_RS_FVW} LABELS convergence)
seissol_add_fault1d(NAME fault1d-rs-fvw-rough FL 103 FAULT fault1d-rs-fvw-rough.yaml
                    STEPS 2048 SET ${SEISSOL_RS_FVW} ${SEISSOL_DRAG} LABELS convergence)
seissol_add_fault1d(NAME fault1d-rs-fvw-tp FL 103 FAULT fault1d-rs-fvw-tp.yaml
                    STEPS 2048 SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_FAULT1D_TP_OUTPUT}
                        ${SEISSOL_FAULT1D_ELEMENTWISE} ${SEISSOL_FAULT1D_ELEMENTWISE_TP_MASK}
                    LABELS convergence)
# the initial pore pressure lowers the effective normal stress the initial state
# has to hold the traction under
seissol_add_fault1d(NAME fault1d-rs-fvw-tp-pressurized FL 103
                    FAULT fault1d-rs-fvw-tp-pressurized.yaml STEPS 2048
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} "DynamicRupture.tp_iniPressure=-80.0e6"
                        ${SEISSOL_FAULT1D_TP_OUTPUT}
                    LABELS convergence)
# heat and fluid diffuse alike, where the decoupling of the two after Noda & Lapusta (2010) divides
# by zero
seissol_add_fault1d(NAME fault1d-rs-fvw-tp-equal-diffusivities FL 103
                    FAULT fault1d-rs-fvw-tp.yaml STEPS 2048
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP}
                        "DynamicRupture.tp_thermalDiffusivity=4.0e-4"
                        ${SEISSOL_FAULT1D_TP_OUTPUT}
                    LABELS convergence)
# The slip rate where the fault weakens, 3 m/s at first, falls while the shear zone warms up: to
# 0.2 m/s within the run.
seissol_add_fault1d(NAME fault1d-rs-fvw-tp-warming FL 103
                    FAULT fault1d-rs-fvw-tp-warming.yaml STEPS 2048
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} "DynamicRupture.rs_weakeningTemp=1173.15"
                        ${SEISSOL_FAULT1D_TP_OUTPUT}
                    LABELS convergence)
# Contacts that melt: the friction falls as the inverse of the root of the slip rate. The second
# case has the temperature of the shear zone as well, on which such a friction depends linearly.
seissol_add_fault1d(NAME fault1d-rs-fvw-melting FL 103 FAULT fault1d-rs-fvw.yaml
                    STEPS 2048 SET ${SEISSOL_RS_FVW} "DynamicRupture.rs_weakeningExponent=0.5"
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-rs-fvw-tp-melting FL 103
                    FAULT fault1d-rs-fvw-tp-warming.yaml STEPS 2048
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} "DynamicRupture.rs_weakeningTemp=1173.15"
                        "DynamicRupture.rs_weakeningExponent=0.5"
                        ${SEISSOL_FAULT1D_TP_OUTPUT}
                    LABELS convergence)
# The friction coefficient of rate and state acts on the regularized normal stress. With the aging
# and the slip law, the nucleation takes a part of the compression, and at rest the fault follows it
# within pc_prakashLength / pc_vstar, 50 ms here; the other two laws lose the normal stress to the
# pore fluid while they slip.
foreach (law aging:3 slip:4)
  string(REPLACE ":" ";" law ${law})
  list(GET law 0 name)
  list(GET law 1 number)
  seissol_add_fault1d(NAME fault1d-rs-${name}-regularized FL ${number}
                      FAULT fault1d-rs-${name}-unloading.yaml STEPS 2048
                      SET ${SEISSOL_RS} "DynamicRupture.prakashClifton=1"
                          "DynamicRupture.pc_vstar=1.0" "DynamicRupture.pc_prakashLength=0.05"
                      LABELS convergence)
endforeach()
seissol_add_fault1d(NAME fault1d-rs-svw-tp-regularized FL 7 FAULT fault1d-rs-svw-tp.yaml
                    STEPS 2048 SET ${SEISSOL_RS} ${SEISSOL_TP} ${SEISSOL_REGULARIZED}
                        ${SEISSOL_FAULT1D_TP_OUTPUT}
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-rs-fvw-tp-regularized FL 103 FAULT fault1d-rs-fvw-tp.yaml
                    STEPS 2048 SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_REGULARIZED}
                        ${SEISSOL_FAULT1D_TP_OUTPUT}
                        ${SEISSOL_FAULT1D_ELEMENTWISE} ${SEISSOL_FAULT1D_ELEMENTWISE_TP_MASK}
                    LABELS convergence)
# The pores of the shear zone open while the fault slips, and the pressure of the fluid in them
# falls: without a flow (aging law), while fluid comes in from the rock (the other laws), and while
# it diffuses across the shear zone that the slip heats. The last case has all that the laws of rate
# and state take at once.
foreach (law aging:3 slip:4 svw:7)
  string(REPLACE ":" ";" law ${law})
  list(GET law 0 name)
  list(GET law 1 number)
  seissol_add_fault1d(NAME fault1d-rs-${name}-dilatancy FL ${number}
                      FAULT fault1d-rs-${name}-dilatancy.yaml STEPS 2048
                      SET ${SEISSOL_RS} ${SEISSOL_DILATANCY} ${SEISSOL_FAULT1D_TP_OUTPUT}
                      LABELS convergence)
endforeach()
seissol_add_fault1d(NAME fault1d-rs-fvw-dilatancy FL 103 FAULT fault1d-rs-fvw-dilatancy.yaml
                    STEPS 2048 SET ${SEISSOL_RS_FVW} ${SEISSOL_DILATANCY}
                        ${SEISSOL_FAULT1D_TP_OUTPUT}
                        ${SEISSOL_FAULT1D_ELEMENTWISE} ${SEISSOL_FAULT1D_ELEMENTWISE_TP_MASK}
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-rs-fvw-tp-dilatancy FL 103
                    FAULT fault1d-rs-fvw-tp-dilatancy.yaml STEPS 2048
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_DILATANCY}
                        ${SEISSOL_FAULT1D_TP_OUTPUT}
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-rs-fvw-tp-dilatancy-regularized FL 103
                    FAULT fault1d-rs-fvw-tp-dilatancy.yaml STEPS 2048
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_DILATANCY}
                        ${SEISSOL_REGULARIZED} ${SEISSOL_FAULT1D_TP_OUTPUT}
                    LABELS convergence)
# the same with contacts that need no slip any more to weaken once the shear zone is at 700 K, which
# happens within the run
seissol_add_fault1d(NAME fault1d-rs-fvw-tp-overheated FL 103
                    FAULT fault1d-rs-fvw-tp-warming.yaml STEPS 2048
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} "DynamicRupture.rs_weakeningTemp=700.0"
                        ${SEISSOL_DILATANCY} ${SEISSOL_REGULARIZED} ${SEISSOL_FAULT1D_TP_OUTPUT}
                    LABELS convergence)
# The shear zone flows, with each law. It is at rest at the start with the aging law and severe
# weakening, and carries the traction at the start together with the friction with the slip law; the
# last case has the pore fluid of the shear zone, which the flow heats.
foreach (law aging:3 slip:4 svw:7)
  string(REPLACE ":" ";" law ${law})
  list(GET law 0 name)
  list(GET law 1 number)
  seissol_add_fault1d(NAME fault1d-rs-${name}-flow FL ${number}
                      FAULT fault1d-rs-${name}-flow.yaml STEPS 2048
                      SET ${SEISSOL_RS} ${SEISSOL_FLOW}
                      LABELS convergence)
endforeach()
seissol_add_fault1d(NAME fault1d-rs-fvw-flow FL 103 FAULT fault1d-rs-fvw-flow.yaml
                    STEPS 2048 SET ${SEISSOL_RS_FVW} ${SEISSOL_FLOW}
                        ${SEISSOL_FAULT1D_ELEMENTWISE} ${SEISSOL_FAULT1D_ELEMENTWISE_MASK}
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-rs-fvw-tp-dilatancy-flow FL 103
                    FAULT fault1d-rs-fvw-tp-dilatancy-flow.yaml STEPS 2048
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_DILATANCY} ${SEISSOL_FLOW}
                        ${SEISSOL_FAULT1D_TP_OUTPUT}
                    LABELS convergence)
foreach (law yoffe:33 gaussian:34)
  string(REPLACE ":" ";" law ${law})
  list(GET law 0 name)
  list(GET law 1 number)
  seissol_add_fault1d(NAME fault1d-imposed-${name} FL ${number} FAULT fault1d-imposed.yaml
                      STEPS 2048 SET "DynamicRupture.SlipRateOutputType=0"
                      LABELS convergence)
endforeach()
seissol_add_fault1d(NAME fault1d-anisotropic-lsw FL 16 FAULT fault1d-lsw-oblique.yaml
                    MATERIAL material-fault1d-anisotropic.yaml REQUIRE equations=anisotropic
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-anisotropic-lsw-bimaterial FL 16
                    FAULT fault1d-lsw-oblique.yaml MESH fault1d-bimaterial
                    MATERIAL material-fault1d-anisotropic.yaml REQUIRE equations=anisotropic
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-anisotropic-lsw-damping FL 16
                    FAULT fault1d-lsw-oblique-damping.yaml
                    MATERIAL material-fault1d-anisotropic.yaml REQUIRE equations=anisotropic
                    SET ${SEISSOL_DAMPING} "DynamicRupture.nrd_exponent=4"
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-anisotropic-lsw-rough FL 16 FAULT fault1d-lsw-rough.yaml
                    MATERIAL material-fault1d-anisotropic.yaml REQUIRE equations=anisotropic
                    SET ${SEISSOL_DRAG}
                    LABELS convergence)
# FL=6 on the mesh of one medium: the strength follows the normal stress that the slip changes
seissol_add_fault1d(NAME fault1d-anisotropic-lsw-regularized FL 6
                    FAULT fault1d-lsw-oblique.yaml
                    MATERIAL material-fault1d-anisotropic.yaml REQUIRE equations=anisotropic
                    SET "DynamicRupture.pc_vstar=0.1" "DynamicRupture.pc_prakashLength=0.1"
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-anisotropic-lsw-tp FL 16 FAULT fault1d-lsw-oblique-tp.yaml
                    MATERIAL material-fault1d-anisotropic.yaml REQUIRE equations=anisotropic
                    SET ${SEISSOL_PRESSURIZED}
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-anisotropic-rs-aging FL 3 FAULT fault1d-rs-aging-oblique.yaml
                    STEPS 2048 SET ${SEISSOL_RS}
                    MATERIAL material-fault1d-anisotropic.yaml REQUIRE equations=anisotropic
                    LABELS convergence)
# the normal stress that the slip changes, with a delay
seissol_add_fault1d(NAME fault1d-anisotropic-rs-aging-regularized FL 3
                    FAULT fault1d-rs-aging-oblique.yaml
                    STEPS 2048 SET ${SEISSOL_RS} "DynamicRupture.prakashClifton=1"
                        "DynamicRupture.pc_vstar=1.0" "DynamicRupture.pc_prakashLength=0.05"
                    MATERIAL material-fault1d-anisotropic.yaml REQUIRE equations=anisotropic
                    LABELS convergence)
# and together with the pressure of a fluid that falls
seissol_add_fault1d(NAME fault1d-anisotropic-rs-aging-dilatancy FL 3
                    FAULT fault1d-rs-aging-oblique-dilatancy.yaml
                    STEPS 2048 SET ${SEISSOL_RS} ${SEISSOL_DILATANCY} ${SEISSOL_FAULT1D_TP_OUTPUT}
                    MATERIAL material-fault1d-anisotropic.yaml REQUIRE equations=anisotropic
                    LABELS convergence)
# and with a shear zone that flows and that the flow heats
seissol_add_fault1d(NAME fault1d-anisotropic-rs-fvw-tp-dilatancy-flow FL 103
                    FAULT fault1d-rs-fvw-tp-dilatancy-flow.yaml STEPS 2048
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_DILATANCY} ${SEISSOL_FLOW}
                        ${SEISSOL_FAULT1D_TP_OUTPUT}
                    MATERIAL material-fault1d-anisotropic.yaml REQUIRE equations=anisotropic
                    LABELS convergence)
# the receivers report the normal stress the imposed slip leaves; the shear
# tractions are those of the Godunov state, see docs/fault-output.rst
seissol_add_fault1d(NAME fault1d-anisotropic-imposed FL 33 FAULT fault1d-imposed-oblique.yaml
                    STEPS 2048 SET "DynamicRupture.SlipRateOutputType=0"
                    MATERIAL material-fault1d-anisotropic.yaml REQUIRE equations=anisotropic
                    LABELS convergence)

# A fault that opens (faultOpening = 1): one load pulls its two sides apart, and another one closes
# the gap. It radiates plane waves of compression along with those of shear, and while it is open,
# neither side feels a traction but the pressure of the fluid in the gap. Where the two sides meet
# again, the normal stress and the opening rate jump: what is left of the errors comes from there.
set(SEISSOL_FAULT1D_OPENING_MASK "Pickpoint.OutputMask=1 1 1 1 1 1 0 1 1 1 1 0 1")
set(SEISSOL_FAULT1D_OPENS
    ${SEISSOL_OPENING} "DynamicRupture.nucleationcount=2"
    "DynamicRupture.t_0=0.04" "DynamicRupture.s2_0=0.04" "DynamicRupture.t2_0=0.04")
seissol_add_fault1d(NAME fault1d-lsw-opening FL 16 FAULT fault1d-lsw-opening.yaml STEPS 2048
                    SET ${SEISSOL_FAULT1D_OPENS} ${SEISSOL_FAULT1D_OPENING_MASK}
                        ${SEISSOL_FAULT1D_ELEMENTWISE}
                        "Elementwise.OutputMask=1 1 1 1 1 1 0 1 1 1 1 0 1"
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-lsw-opening-bimaterial FL 16 FAULT fault1d-lsw-opening.yaml
                    MESH fault1d-bimaterial STEPS 2048
                    SET ${SEISSOL_FAULT1D_OPENS} ${SEISSOL_FAULT1D_OPENING_MASK}
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-lsw-opening-pressure FL 16
                    FAULT fault1d-lsw-opening-pressure.yaml STEPS 2048
                    SET ${SEISSOL_FAULT1D_OPENS} ${SEISSOL_FAULT1D_OPENING_MASK}
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-lsw-opening-forced FL 16 FAULT fault1d-lsw-opening-forced.yaml
                    SET ${SEISSOL_OPENING} ${SEISSOL_FAULT1D_OPENING_MASK}
                        "DynamicRupture.s_0=0.03"
                    LABELS convergence)
foreach (law aging:3 slip:4 svw:7)
  string(REPLACE ":" ";" law ${law})
  list(GET law 0 name)
  list(GET law 1 number)
  seissol_add_fault1d(NAME fault1d-rs-${name}-opening FL ${number} FAULT fault1d-rs-opening.yaml
                      STEPS 2048
                      SET ${SEISSOL_RS} ${SEISSOL_FAULT1D_OPENS} ${SEISSOL_FAULT1D_OPENING_MASK}
                      LABELS convergence)
endforeach()
seissol_add_fault1d(NAME fault1d-rs-fvw-opening FL 103 FAULT fault1d-rs-fvw-opening.yaml
                    STEPS 2048
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_FAULT1D_OPENS} ${SEISSOL_FAULT1D_OPENING_MASK}
                    LABELS convergence)
# with all that a shear zone of rate and state does; the pore fluid is under pressure at the start
seissol_add_fault1d(NAME fault1d-rs-fvw-tp-dilatancy-flow-opening FL 103
                    FAULT fault1d-rs-fvw-tp-dilatancy-flow-opening.yaml STEPS 2048
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_DILATANCY} ${SEISSOL_FLOW}
                        ${SEISSOL_FAULT1D_OPENS} "DynamicRupture.tp_iniPressure=-1.0e7"
                        "Pickpoint.OutputMask=1 1 1 1 1 1 0 1 1 1 1 1 1"
                    LABELS convergence)
# the opening rate and the slip rate, which each change the normal and the shear traction
seissol_add_fault1d(NAME fault1d-anisotropic-lsw-opening FL 16 FAULT fault1d-lsw-opening.yaml
                    MATERIAL material-fault1d-anisotropic.yaml REQUIRE equations=anisotropic
                    STEPS 2048 SET ${SEISSOL_FAULT1D_OPENS} ${SEISSOL_FAULT1D_OPENING_MASK}
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-anisotropic-lsw-opening-bimaterial FL 16
                    FAULT fault1d-lsw-opening.yaml MESH fault1d-bimaterial
                    MATERIAL material-fault1d-anisotropic.yaml REQUIRE equations=anisotropic
                    STEPS 2048 SET ${SEISSOL_FAULT1D_OPENS} ${SEISSOL_FAULT1D_OPENING_MASK}
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-anisotropic-rs-fvw-opening FL 103
                    FAULT fault1d-rs-fvw-opening.yaml
                    MATERIAL material-fault1d-anisotropic.yaml REQUIRE equations=anisotropic
                    STEPS 2048
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_FAULT1D_OPENS} ${SEISSOL_FAULT1D_OPENING_MASK}
                    LABELS convergence)

# In an anelastic medium, the radiation damping relaxes: the fault takes the
# impedance of the unrelaxed medium at once and the rest as a convolution with
# its slip rate, and the waves disperse on their way to the receivers (see
# fault1d.py). The outflow planes absorb the shear wave of the unrelaxed
# impedance Z_U, and reflect (Z_U - Z) / (Z_U + Z) of one that relaxes to Z,
# 3 to 6 per cent below 50 Hz in material-viscoelastic.yaml; fault1d-long
# keeps what they reflect out of the time of the cases, that of the imposed
# slip rate within 1536 steps. The energy output books the strain of the
# springs of the mechanisms and the dissipation of their dashpots as well; the
# energies of the volume are compared until the first front reaches an end of
# the column, after which it holds what the outflow planes reflect.
seissol_add_fault1d(NAME fault1d-viscoelastic-lsw FL 16 FAULT fault1d-lsw.yaml
                    MESH fault1d-long REQUIRE equations=viscoelastic
                    SET ${SEISSOL_FAULT1D_ELEMENTWISE}
                        ${SEISSOL_FAULT1D_ELEMENTWISE_MASK}
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-viscoelastic-lsw-damping FL 16 FAULT fault1d-lsw-damping.yaml
                    MESH fault1d-long REQUIRE equations=viscoelastic
                    SET ${SEISSOL_DAMPING} "DynamicRupture.nrd_exponent=4"
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-viscoelastic-lsw-bimaterial FL 6 FAULT fault1d-lsw.yaml
                    MESH fault1d-long-bimaterial REQUIRE equations=viscoelastic
                    SET "DynamicRupture.pc_vstar=0.1"
                        "DynamicRupture.pc_prakashLength=0.1"
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-viscoelastic-rs-fvw-tp FL 103 FAULT fault1d-rs-fvw-tp.yaml
                    MESH fault1d-long STEPS 2048 REQUIRE equations=viscoelastic
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP}
                        ${SEISSOL_FAULT1D_TP_OUTPUT}
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-viscoelastic-imposed FL 33 FAULT fault1d-imposed.yaml
                    MESH fault1d-long REQUIRE equations=viscoelastic
                    SET "DynamicRupture.SlipRateOutputType=0"
                    LABELS convergence)

# In a porous medium, the pore fluid, which a shear wave first leaves behind,
# follows the skeleton as Darcy's friction drags it along: the density the wave
# moves relaxes, and with it the radiation damping (see fault1d.py). In
# material-fault1d-poroelastic.yaml, the frequency of Biot lies within the band
# of the rupture, and the damping rises by 5 per cent as it relaxes; the
# outflow planes reflect 2.5 per cent of what arrives below that frequency. In
# material-poroelastic.yaml, it lies at 17 kHz, and the fluid follows within a
# fraction of a step (fault1d-poroelastic-lsw-stiff). The faults take a pore
# pressure as well (fault1d-*-porous.yaml), which lowers the normal stress that
# the friction acts on, as that of the shear zone does with thermal
# pressurization; a fault that slips uniformly leaves the former as the initial
# state and the nucleation give it. The energy output books the kinetic energy of
# the pore fluid and the dissipation of Darcy's friction as well.
seissol_add_fault1d(NAME fault1d-poroelastic-lsw FL 16 FAULT fault1d-lsw-porous.yaml
                    MESH fault1d-long MATERIAL material-fault1d-poroelastic.yaml
                    REQUIRE equations=poroelastic
                    SET ${SEISSOL_FAULT1D_ELEMENTWISE}
                        ${SEISSOL_FAULT1D_ELEMENTWISE_MASK}
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-poroelastic-lsw-damping FL 16
                    FAULT fault1d-lsw-porous-damping.yaml
                    MESH fault1d-long MATERIAL material-fault1d-poroelastic.yaml
                    REQUIRE equations=poroelastic
                    SET ${SEISSOL_DAMPING} "DynamicRupture.nrd_exponent=4"
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-poroelastic-lsw-bimaterial FL 6 FAULT fault1d-lsw-porous.yaml
                    MESH fault1d-long-bimaterial MATERIAL material-fault1d-poroelastic.yaml
                    REQUIRE equations=poroelastic
                    SET "DynamicRupture.pc_vstar=0.1"
                        "DynamicRupture.pc_prakashLength=0.1"
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-poroelastic-rs-fvw FL 103 FAULT fault1d-rs-fvw-porous.yaml
                    MESH fault1d-long STEPS 2048 MATERIAL material-fault1d-poroelastic.yaml
                    REQUIRE equations=poroelastic
                    SET ${SEISSOL_RS_FVW}
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-poroelastic-rs-fvw-dilatancy FL 103
                    FAULT fault1d-rs-fvw-porous-dilatancy.yaml MESH fault1d-long STEPS 2048
                    MATERIAL material-fault1d-poroelastic.yaml REQUIRE equations=poroelastic
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_DILATANCY} ${SEISSOL_FAULT1D_TP_OUTPUT}
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-poroelastic-rs-fvw-tp FL 103
                    FAULT fault1d-rs-fvw-tp-porous.yaml MESH fault1d-long STEPS 2048
                    MATERIAL material-fault1d-poroelastic.yaml REQUIRE equations=poroelastic
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_FAULT1D_TP_OUTPUT}
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-poroelastic-rs-fvw-tp-regularized FL 103
                    FAULT fault1d-rs-fvw-tp-porous.yaml MESH fault1d-long STEPS 2048
                    MATERIAL material-fault1d-poroelastic.yaml REQUIRE equations=poroelastic
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_REGULARIZED}
                        ${SEISSOL_FAULT1D_TP_OUTPUT}
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-poroelastic-imposed FL 33 FAULT fault1d-imposed.yaml
                    MESH fault1d-long MATERIAL material-fault1d-poroelastic.yaml
                    REQUIRE equations=poroelastic
                    SET "DynamicRupture.SlipRateOutputType=0"
                    LABELS convergence)
# The same with a pore pressure in the cells next to the fault on one side at the start
# (inicondition-fault1d-inflow.yaml), whose P waves reach the fault while it slips (see
# fault1d.PorousColumn): the pore pressure at the fault rises by some 11 MPa, and between the two
# media, the normal stress changes by up to 2 MPa. With a skin, the pressure rises by 14 MPa on
# this side and by 8 MPa on the other one (-skin, whose conductance, 5e-8 m / (Pa s), lies next to
# the 8e-8 of the pores: those of the two media and of the fault in series), and where the fault is
# sealed, by 21 MPa and next to nothing (-sealed, whose strength takes the larger one).
set(SEISSOL_FAULT1D_INFLOW "IniCondition.cICType='easi'" "IniCondition.hasTime=0"
    "IniCondition.filename='inicondition-fault1d-inflow.yaml'")
seissol_add_fault1d(NAME fault1d-poroelastic-lsw-inflow FL 16 FAULT fault1d-lsw-porous.yaml
                    MESH fault1d-long-bimaterial MATERIAL material-fault1d-poroelastic.yaml
                    REQUIRE equations=poroelastic FILES inicondition-fault1d-inflow.yaml
                    SET ${SEISSOL_FAULT1D_INFLOW}
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-poroelastic-lsw-inflow-skin FL 16
                    FAULT fault1d-lsw-porous-skin.yaml
                    MESH fault1d-long-bimaterial MATERIAL material-fault1d-poroelastic-skin.yaml
                    REQUIRE equations=poroelastic FILES inicondition-fault1d-inflow.yaml
                    SET ${SEISSOL_FAULT1D_INFLOW}
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-poroelastic-rs-fvw-inflow-sealed FL 103
                    FAULT fault1d-rs-fvw-porous-sealed.yaml
                    MESH fault1d-long STEPS 2048 MATERIAL material-fault1d-poroelastic.yaml
                    REQUIRE equations=poroelastic FILES inicondition-fault1d-inflow.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_FAULT1D_INFLOW}
                        "DynamicRupture.strengthPorePressure='maximum'"
                    LABELS convergence)
# material-poroelastic.yaml relaxes within a fraction of a step into the elastic
# solid of the density of the mixture, whose shear wave, at 2130 m/s, is slower
# than those of the other cases on the same mesh. The case deviates three times
# as much as fault1d-poroelastic-lsw, at the fault and at the receivers, and an
# elastic run of that solid does so as well: both halve with cells half as long
# across the fault, and the porous run lies 5e-4 from the elastic one. The
# propagators of the medium do not invert on Talbot's contour beyond some 60 m
# from the fault, where their exponent spans hundreds of orders of magnitude on
# it; the energies of the column are left out there.
seissol_add_fault1d(NAME fault1d-poroelastic-lsw-stiff FL 16 FAULT fault1d-lsw-porous.yaml
                    MESH fault1d-long REQUIRE equations=poroelastic
                    SET "Output.EnergyOutput=0"
                    LABELS convergence)

# Plasticity without a yield (plasticity-maxwell.yaml) relaxes every deviatoric
# stress with the time Tv, here a sixteenth of a second, as a Maxwell body does:
# the shear modulus relaxes to zero, and the radiation damping with it, so that
# the fault slips faster than in the elastic solid, by a third at the peak of
# fault1d-plastic-lsw, and on under the stress it leaves (see fault1d.Yieldless).
# The outflow planes reflect what has relaxed, at low frequencies nearly all of
# it, hence fault1d-long. SeisSol splits each step into an elastic one and the
# relaxation, which leaves its stresses by about dt / (2 Tv), 5e-4 here. The
# energy output books the plastic moment as well, which accumulates the
# magnitude of the stress: no error of the discrete waves cancels in it, and it
# comes out 0.6 to 0.7 per cent above the exact one.
set(SEISSOL_FAULT1D_YIELDLESS "equations.Plasticity=1" "equations.Tv=0.0625"
    "equations.PlasticityFileName='plasticity-maxwell.yaml'")
seissol_add_fault1d(NAME fault1d-plastic-lsw FL 16 FAULT fault1d-lsw.yaml
                    MESH fault1d-long REQUIRE equations=elastic FILES plasticity-maxwell.yaml
                    SET ${SEISSOL_FAULT1D_YIELDLESS}
                        ${SEISSOL_FAULT1D_ELEMENTWISE} ${SEISSOL_FAULT1D_ELEMENTWISE_MASK}
                    LABELS "convergence;plasticity")
seissol_add_fault1d(NAME fault1d-plastic-rs-fvw FL 103 FAULT fault1d-rs-fvw.yaml
                    MESH fault1d-long STEPS 2048 REQUIRE equations=elastic
                    FILES plasticity-maxwell.yaml
                    SET ${SEISSOL_FAULT1D_YIELDLESS} ${SEISSOL_RS_FVW}
                    LABELS "convergence;plasticity")

# The same on fault1d with its vertices numbered at random, which puts its
# faces on eleven pairs of the faces of their cells (see the faces of a fault,
# Stage 1): with a rule that is not fully symmetric, the points of its faces lie
# elsewhere, and only the exact solution holds it
seissol_add_fault1d(NAME fault1d-lsw-relabel FL 16 FAULT fault1d-lsw.yaml
                    MESH fault1d-relabel LABELS "convergence;relabel")
seissol_add_fault1d(NAME fault1d-rs-fvw-tp-relabel FL 103 FAULT fault1d-rs-fvw-tp.yaml
                    MESH fault1d-relabel STEPS 2048
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_FAULT1D_TP_OUTPUT}
                    LABELS "convergence;relabel")

# The same on fault1d turned in space (see minimesh.py, TURNED): the runner
# turns the receivers, the reference point and the stresses of the fault with
# the mesh, and the exact solution turns the waves it predicts. The fault
# receivers report along the strike and the dip of the turned fault, which on
# the horizontal one are those that
# docs/left-lateral-right-lateral-normal-reverse.rst states for it.
foreach (turn dip60 dip30 flat)
  seissol_add_fault1d(NAME fault1d-lsw-oblique-${turn} FL 16 FAULT fault1d-lsw-oblique.yaml
                      MESH fault1d-${turn} REQUIRE equations=elastic
                      SET ${SEISSOL_FAULT1D_ELEMENTWISE} ${SEISSOL_FAULT1D_ELEMENTWISE_MASK}
                      LABELS "convergence;turned")
endforeach()
seissol_add_fault1d(NAME fault1d-rs-fvw-tp-dip30 FL 103 FAULT fault1d-rs-fvw-tp.yaml
                    MESH fault1d-dip30 STEPS 2048 REQUIRE equations=elastic
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_FAULT1D_TP_OUTPUT}
                    LABELS "convergence;turned")
# the stresses as tractions in fault coordinates, which SeisSol turns into a
# stress along the strike and the dip of each face: on a turned fault, the same
# tractions are another stress (see fault1d-lsw-traction.yaml)
seissol_add_fault1d(NAME fault1d-lsw-traction FL 16 FAULT fault1d-lsw-traction.yaml
                    LABELS convergence)
foreach (turn dip60 flat)
  seissol_add_fault1d(NAME fault1d-lsw-traction-${turn} FL 16 FAULT fault1d-lsw-traction.yaml
                      MESH fault1d-${turn} REQUIRE equations=elastic
                      LABELS "convergence;turned")
endforeach()

# Local time stepping, on fault1d with thin cells along the fault (see
# minimesh.py, fault1d-lts): the rupture steps in their cluster, at its CFL
# limit, and its waves cross into the next cluster, of the volume receivers.
# Every output of the energies is a time all clusters step to, by a shorter
# step where it falls between theirs; only the one at the end is left.
set(SEISSOL_ENERGY_AT_END "Output.EnergyOutputInterval=1.0e100")
seissol_add_fault1d(NAME fault1d-lsw-lts FL 16 FAULT fault1d-lsw.yaml MESH fault1d-lts LTS
                    SET ${SEISSOL_ENERGY_AT_END}
                    LABELS "convergence;lts")
seissol_add_fault1d(NAME fault1d-lsw-collocation-lts FL 16 FAULT fault1d-lsw.yaml MESH fault1d-lts
                    LTS SET ${SEISSOL_COLLOCATION} ${SEISSOL_ENERGY_AT_END}
                    LABELS "convergence;lts")
seissol_add_fault1d(NAME fault1d-rs-fvw-tp-lts FL 103 FAULT fault1d-rs-fvw-tp.yaml
                    MESH fault1d-lts LTS STEPS 2048
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_FAULT1D_TP_OUTPUT}
                        ${SEISSOL_ENERGY_AT_END}
                    LABELS "convergence;lts")
seissol_add_fault1d(NAME fault1d-lsw-opening-lts FL 16 FAULT fault1d-lsw-opening.yaml
                    MESH fault1d-lts LTS STEPS 2048
                    SET ${SEISSOL_FAULT1D_OPENS} ${SEISSOL_FAULT1D_OPENING_MASK}
                        ${SEISSOL_ENERGY_AT_END}
                    LABELS "convergence;lts")

# A fault that crosses from one configuration to another: on both sides of it, two
# thirds of the cells compute in order 4 (see minimesh.py, fault1d-across). All of
# the fault slips alike, so the exact solution holds for the faces of either, and
# the receivers, the elementwise output and the energies hold values of both.
seissol_add_fault1d(NAME fault1d-lsw-across FL 16 FAULT fault1d-lsw.yaml MESH fault1d-across
                    MATERIAL material-interaction-solid-uniform.yaml
                    REQUIRE configuration=elastic-o6-f64 configurations=elastic-o4-f64
                    SET "equations.ConfigMap='2:elastic-o4-f64'"
                        ${SEISSOL_FAULT1D_ELEMENTWISE} ${SEISSOL_FAULT1D_ELEMENTWISE_MASK}
                    LABELS "convergence;interaction")

# Porous cells away from the fault: its file states no pore pressure, which only
# a fault in a porous medium needs.
seissol_add_minitest(
    NAME fault1d-beside-porous
    MESH fault1d-beside
    PARAMETERS rupture1d.par
    MATERIAL material-interaction-solid-poro.yaml
    FILES fault1d-lsw.yaml faultreceiver.dat
    STEPS 512
    REQUIRE configuration=elastic-o6-f64 configurations=poroelastic-o5-f64
    SET "DynamicRupture.FL=16" "DynamicRupture.ModelFileName='fault1d-lsw.yaml'"
        "equations.ConfigMap='2:poroelastic-o5-f64'"
    NO_SNAPSHOT
    ACTIVITY "SRs|SRd:1e-3"
    LABELS "smoke;dr;interaction")

# the outputs of rupture1d.par and the rupture velocity Vr, which the fault
# receivers take from the gradient of the rupture times of the Gauss points of
# their face (see docs/fault-output.rst)
set(SEISSOL_RUPTURE_VELOCITY_OUTPUT "Pickpoint.OutputMask=1 1 1 1 1 1 1 1 1 1 1 0")

# A forced rupture front along y on fault2d, at 1.5 times the shear wave
# speed. A front that outruns the shear waves outruns all it sends out, and
# behind it, every point of the fault solves the 0D problem of fault1d,
# shifted to its rupture time, with the radiation damping of the antiplane
# plane waves inclined at the angle of the Mach cone (see fault1d.Front).
# This holds at a receiver until the waves of where the front starts or meets
# itself arrive, or the part of the inclined waves that the boundaries
# x = +-W/2 reflect; the comparison ends there. It takes the slip rate, the
# normal stress and the direction of the slip that the fault receivers
# compute at their position, from the jump of the velocity, and the volume
# receivers. The other quantities of the fault receivers come from the Gauss
# point of the fault nearest to them, a few metres away along the front,
# which reaches it up to 0.4 ms earlier or later; but for the rupture
# velocity of their face, which the front sets at its own speed wherever it
# is steady, so at all three receivers.
seissol_add_fault1d(NAME fault2d-supershear FL 16 FAULT fault2d-supershear.yaml
                    MESH fault2d STEPS 2048 FILES faultreceiver2d.dat receiver2d.dat
                    SET "DynamicRupture.t_0=2.0e-02" "DynamicRupture.SlipRateOutputType=0"
                        "Pickpoint.PPFileName='faultreceiver2d.dat'"
                        "Output.RFileName='receiver2d.dat'"
                        ${SEISSOL_RUPTURE_VELOCITY_OUTPUT}
                    LABELS convergence)
# with twelve times the cells of fault1d, the case runs for a few minutes;
# it gets four times the time the others get
math(EXPR SEISSOL_FAULT2D_TIMEOUT "4 * ${SEISSOL_CASE_TIMEOUT}")
set_tests_properties(verification.fault2d-supershear${SEISSOL_VERIFICATION_SUFFIX}
                     PROPERTIES TIMEOUT ${SEISSOL_FAULT2D_TIMEOUT})

# A spontaneous antiplane rupture with linear slip weakening on
# fault2d-periodic, which runs out from a nucleation to both sides along y,
# held against the spectral boundary integral method of antiplane.py. The mesh
# is periodic across the fault as well, which the method takes into account:
# from 77 ms on, what the fault sends out returns to it from the other side,
# and from about 137 ms on, the fronts meet their periodic images at
# y = +-400 m. The fault receivers lie on Gauss points of the fault, at the
# same place in their triangles every 100 m along y, from the nucleation to
# where the front arrives some 40 ms before the end, and the points of the
# method run through them. The comparison takes the slip rate, the normal
# stress and the direction of the slip that they compute at their position,
# what they take from their Gauss point, where they lie on one with the
# quadrature of the build (see run_case._on_gauss_points), and the velocity
# and the stress of the volume receivers, near the nucleation and along the
# path of the fronts, up to a third of the way to the next fault (see
# run_case.compare_antiplane).
set(SEISSOL_ANTIPLANE
    "DynamicRupture.t_0=2.0e-02" "DynamicRupture.SlipRateOutputType=0"
    "Pickpoint.PPFileName='faultreceiver2d-periodic.dat'"
    "Output.RFileName='receiver2d-periodic.dat'")
seissol_add_fault1d(NAME fault2d-antiplane FL 16 FAULT fault2d-antiplane.yaml
                    MESH fault2d-periodic STEPS 2560
                    FILES faultreceiver2d-periodic.dat receiver2d-periodic.dat
                    SET ${SEISSOL_ANTIPLANE} ${SEISSOL_RUPTURE_VELOCITY_OUTPUT}
                    LABELS convergence)
# the comparison takes a minute or two as well, for the field at the volume
# receivers
set_tests_properties(verification.fault2d-antiplane${SEISSOL_VERIFICATION_SUFFIX}
                     verification.exact.fault2d-antiplane${SEISSOL_VERIFICATION_SUFFIX}
                     PROPERTIES TIMEOUT ${SEISSOL_FAULT2D_TIMEOUT})
# The same with each of the rate-and-state laws, under SEISSOL_RS and
# SEISSOL_RS_FVW, from their creep of 1e-16 m/s. Their fault files choose a
# and L, and for severe velocity weakening b, so that the friction rises by
# 9 to 18 MPa where the front arrives and weakens over a slip of centimetres,
# as in fault2d-antiplane.yaml, and the mesh resolves the fronts alike (see
# fault2d-antiplane-rs-aging.yaml).
foreach (law aging:3 slip:4 svw:7 fvw:103)
  string(REPLACE ":" ";" law ${law})
  list(GET law 0 name)
  list(GET law 1 number)
  if (number EQUAL 103)
    set(SEISSOL_ANTIPLANE_RS ${SEISSOL_RS_FVW})
  else()
    set(SEISSOL_ANTIPLANE_RS ${SEISSOL_RS})
  endif()
  seissol_add_fault1d(NAME fault2d-antiplane-rs-${name} FL ${number}
                      FAULT fault2d-antiplane-rs-${name}.yaml
                      MESH fault2d-periodic STEPS 2560
                      FILES faultreceiver2d-periodic.dat receiver2d-periodic.dat
                      SET ${SEISSOL_ANTIPLANE_RS} ${SEISSOL_ANTIPLANE} LABELS convergence)
  set_tests_properties(verification.fault2d-antiplane-rs-${name}${SEISSOL_VERIFICATION_SUFFIX}
                       verification.exact.fault2d-antiplane-rs-${name}${SEISSOL_VERIFICATION_SUFFIX}
                       PROPERTIES TIMEOUT ${SEISSOL_FAULT2D_TIMEOUT})
endforeach()
# The antiplane rupture with linear slip weakening on fault2d-periodic with
# its vertices numbered at random, whose faces lie on all 14 pairs of faces of
# their cells (see the faces of a fault, Stage 1)
seissol_add_fault1d(NAME fault2d-antiplane-relabel FL 16 FAULT fault2d-antiplane.yaml
                    MESH fault2d-periodic-relabel STEPS 2560
                    FILES faultreceiver2d-periodic.dat receiver2d-periodic.dat
                    SET ${SEISSOL_ANTIPLANE} ${SEISSOL_RUPTURE_VELOCITY_OUTPUT}
                    LABELS "convergence;relabel")
set_tests_properties(verification.fault2d-antiplane-relabel${SEISSOL_VERIFICATION_SUFFIX}
                     verification.exact.fault2d-antiplane-relabel${SEISSOL_VERIFICATION_SUFFIX}
                     PROPERTIES TIMEOUT ${SEISSOL_FAULT2D_TIMEOUT})
# The same on the half y > 0 of fault2d-periodic, with free surfaces in place
# of the mirror plane y = 0 and of the period (see minimesh.py,
# fault2d-surface): the rupture breaks the surface, and the spectral method
# takes the mirrored mesh. The receivers are those at y > 0 and, mirrored, the
# volume receivers at y < 0, one of them moved off a face of its cell.
seissol_add_fault1d(NAME fault2d-antiplane-surface FL 16 FAULT fault2d-antiplane.yaml
                    MESH fault2d-surface STEPS 2560
                    FILES faultreceiver2d-surface.dat receiver2d-surface.dat
                    SET ${SEISSOL_ANTIPLANE} ${SEISSOL_RUPTURE_VELOCITY_OUTPUT}
                        "Pickpoint.PPFileName='faultreceiver2d-surface.dat'"
                        "Output.RFileName='receiver2d-surface.dat'"
                    LABELS "convergence;surface")
set_tests_properties(verification.fault2d-antiplane-surface${SEISSOL_VERIFICATION_SUFFIX}
                     verification.exact.fault2d-antiplane-surface${SEISSOL_VERIFICATION_SUFFIX}
                     PROPERTIES TIMEOUT ${SEISSOL_FAULT2D_TIMEOUT})
# Two faults that cross, on each of which the same rupture runs out from the
# line they share (see minimesh.py, fault2d-cross, and fault2d-cross.yaml): the
# slip of either is even about the other, on which it leaves no traction, so
# that each ruptures as if it were alone, and the spectral method of one fault
# holds for both. What the two send out adds up in the volume. The reference
# point has to lie off both planes. The run ends at 110 ms, 10 ms after the
# fronts met their periodic images at 267 m, and before anything a fault sends
# out returns to it across the period, at 154 ms.
seissol_add_fault1d(NAME fault2d-antiplane-cross FL 16 FAULT fault2d-cross.yaml
                    MESH fault2d-cross STEPS 1792 REQUIRE "equations=elastic"
                    FILES faultreceiver2d-cross.dat receiver2d-cross.dat
                    SET ${SEISSOL_ANTIPLANE} ${SEISSOL_RUPTURE_VELOCITY_OUTPUT}
                        "DynamicRupture.YRef=-1.0e5"
                        "Pickpoint.PPFileName='faultreceiver2d-cross.dat'"
                        "Output.RFileName='receiver2d-cross.dat'"
                    LABELS convergence)
set_tests_properties(verification.fault2d-antiplane-cross${SEISSOL_VERIFICATION_SUFFIX}
                     verification.exact.fault2d-antiplane-cross${SEISSOL_VERIFICATION_SUFFIX}
                     PROPERTIES TIMEOUT ${SEISSOL_FAULT2D_TIMEOUT})
# A rupture in three dimensions, along a strip of a fault that is locked beside
# it (see run_case.Strip): the wider the strip, the more it releases per area. The
# rupture has to run on in the one, and to stop in the other.
seissol_add_strip(NAME fault3d-strip-wide FAULT fault3d-strip-wide.yaml)
seissol_add_strip(NAME fault3d-strip-narrow FAULT fault3d-strip-narrow.yaml)
# Fast velocity weakening with thermal pressurization, whose pore pressure
# rises by up to a fifth of the normal stress (see
# fault2d-antiplane-rs-fvw-tp.yaml); the fault receivers report it and the
# temperature of their Gauss points.
seissol_add_fault1d(NAME fault2d-antiplane-rs-fvw-tp FL 103
                    FAULT fault2d-antiplane-rs-fvw-tp.yaml MESH fault2d-periodic STEPS 2560
                    FILES faultreceiver2d-periodic.dat receiver2d-periodic.dat
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_FAULT1D_TP_OUTPUT}
                        ${SEISSOL_ANTIPLANE}
                    LABELS convergence)
set_tests_properties(verification.fault2d-antiplane-rs-fvw-tp${SEISSOL_VERIFICATION_SUFFIX}
                     verification.exact.fault2d-antiplane-rs-fvw-tp${SEISSOL_VERIFICATION_SUFFIX}
                     PROPERTIES TIMEOUT ${SEISSOL_FAULT2D_TIMEOUT})
# Linear slip weakening with thermal pressurization, which goes on weakening
# the fault after d_c (see fault2d-antiplane-lsw-tp.yaml).
seissol_add_fault1d(NAME fault2d-antiplane-lsw-tp FL 16
                    FAULT fault2d-antiplane-lsw-tp.yaml MESH fault2d-periodic STEPS 2560
                    FILES faultreceiver2d-periodic.dat receiver2d-periodic.dat
                    SET ${SEISSOL_TP} ${SEISSOL_FAULT1D_TP_OUTPUT} ${SEISSOL_ANTIPLANE}
                    LABELS convergence)
# The Prakash-Clifton regularization of FL=6, which acts on its own here,
# between two halves of the same solid: the strength the slip rate sees
# follows that of linear slip weakening at the rate (|V| + v*) / L, which
# with L = 4 mm delays the front by 6 ms over its way to y = 350 m. And the
# proxy of thermal pressurization, with a fault file of its own.
seissol_add_fault1d(NAME fault2d-antiplane-lsw-bimaterial FL 6 FAULT fault2d-antiplane.yaml
                    MESH fault2d-periodic STEPS 2560
                    FILES faultreceiver2d-periodic.dat receiver2d-periodic.dat
                    SET "DynamicRupture.pc_vstar=0.1" "DynamicRupture.pc_prakashLength=0.004"
                        ${SEISSOL_ANTIPLANE}
                    LABELS convergence)
seissol_add_fault1d(NAME fault2d-antiplane-lsw-tpapprox FL 1058
                    FAULT fault2d-antiplane-lsw-tpapprox.yaml MESH fault2d-periodic STEPS 2560
                    FILES faultreceiver2d-periodic.dat receiver2d-periodic.dat
                    SET ${SEISSOL_ANTIPLANE} LABELS convergence)
# Instantaneous healing: once its slip rate has exceeded 1 m/s, the fault
# regains mu_s where it slows down below that, which locks it 5 to 8 ms
# before the stopping phases bring it to rest otherwise, with up to 5 % less
# slip. The run ends at 145 ms, 3 ms before the fault heals at the outer
# fault receivers, and 7 ms before the fronts that meet their images reload
# the healed fault there to its static strength. The fault receivers report
# the slip rate of the friction law (SlipRateOutputType=1), which the healed
# fault holds at zero, where the jump of the velocity across it rings after
# the sudden stop, by up to half a metre per second. The volume receivers are
# compared up to 91 ms, when the fault first heals (see
# run_case.compare_antiplane).
seissol_add_fault1d(NAME fault2d-antiplane-lsw-healing FL 16 FAULT fault2d-antiplane.yaml
                    MESH fault2d-periodic STEPS 2368
                    FILES faultreceiver2d-periodic.dat receiver2d-periodic.dat
                    SET "DynamicRupture.lsw_healingThreshold=1.0" ${SEISSOL_ANTIPLANE}
                        "DynamicRupture.SlipRateOutputType=1"
                    LABELS convergence)
foreach (name tp bimaterial tpapprox healing)
  set_tests_properties(verification.fault2d-antiplane-lsw-${name}${SEISSOL_VERIFICATION_SUFFIX}
                       verification.exact.fault2d-antiplane-lsw-${name}${SEISSOL_VERIFICATION_SUFFIX}
                       PROPERTIES TIMEOUT ${SEISSOL_FAULT2D_TIMEOUT})
endforeach()
# An imposed slip, which sets in at y = 0 and runs out to both sides at
# 2.5 km/s (see fault2d-antiplane-imposed.yaml), at the rates of FL=33 and
# FL=34. FL=35 imposes all of the slip within the sub-step of the onset,
# which leaves a slip rate, and a field sent out, that depend on the time
# step and converge to no function, a delta in time; it has no comparison.
foreach (law yoffe:33 gaussian:34)
  string(REPLACE ":" ";" law ${law})
  list(GET law 0 name)
  list(GET law 1 number)
  seissol_add_fault1d(NAME fault2d-antiplane-imposed-${name} FL ${number}
                      FAULT fault2d-antiplane-imposed.yaml MESH fault2d-periodic STEPS 2560
                      FILES faultreceiver2d-periodic.dat receiver2d-periodic.dat
                      SET ${SEISSOL_ANTIPLANE} LABELS convergence)
  set_tests_properties(verification.fault2d-antiplane-imposed-${name}${SEISSOL_VERIFICATION_SUFFIX}
                       verification.exact.fault2d-antiplane-imposed-${name}${SEISSOL_VERIFICATION_SUFFIX}
                       PROPERTIES TIMEOUT ${SEISSOL_FAULT2D_TIMEOUT})
endforeach()
# Spontaneous in-plane ruptures, of mode II, which slip along y, held against
# the in-plane spectral method of antiplane.py (antiplane.Inplane), whose P
# waves return across the period from 44 ms on: one that runs out below the
# shear wave speed and turns faster only where its fronts near their periodic
# images, and one that turns faster than the shear waves some 240 m from the
# nucleation (see fault2d-inplane.yaml and fault2d-inplane-supershear.yaml).
# The receivers are those of the antiplane cases.
foreach (name inplane inplane-supershear)
  seissol_add_fault1d(NAME fault2d-${name} FL 16 FAULT fault2d-${name}.yaml
                      MESH fault2d-periodic STEPS 2560
                      FILES faultreceiver2d-periodic.dat receiver2d-periodic.dat
                      SET ${SEISSOL_ANTIPLANE} LABELS convergence)
endforeach()
# The first one once more, with the strength from the normal stress of the face as a whole
# (strengthNormalStress): the slip leaves the normal stress on the fault as it is, so that the
# solution is the same, and the first of the three that is judged computes it for the others. What
# the discretization makes of the normal stress reaches the strength in another way. An anisotropic
# build takes the normal stress at the points in either case. The fault receivers report the slip
# rate of the friction law, for which they compute the same strength.
seissol_add_fault1d(NAME fault2d-inplane-normal-average FL 16 FAULT fault2d-inplane.yaml
                    MESH fault2d-periodic STEPS 2560 REQUIRE "equations=elastic"
                    FILES faultreceiver2d-periodic.dat receiver2d-periodic.dat
                    SET ${SEISSOL_ANTIPLANE} ${SEISSOL_NORMAL_AVERAGE}
                        "DynamicRupture.SlipRateOutputType=1"
                    LABELS convergence)
seissol_add_fault1d(NAME fault2d-inplane-normal-linear FL 16 FAULT fault2d-inplane.yaml
                    MESH fault2d-periodic STEPS 2560 REQUIRE "equations=elastic"
                    FILES faultreceiver2d-periodic.dat receiver2d-periodic.dat
                    SET ${SEISSOL_ANTIPLANE} ${SEISSOL_NORMAL_LINEAR}
                        "DynamicRupture.SlipRateOutputType=1"
                    LABELS convergence)
foreach (choice average linear)
  set_tests_properties(verification.exact.fault2d-inplane-normal-${choice}${SEISSOL_VERIFICATION_SUFFIX}
                       PROPERTIES RESOURCE_LOCK verification.spectral.fault2d-inplane)
endforeach()
foreach (name inplane inplane-supershear inplane-normal-average inplane-normal-linear)
  set_tests_properties(verification.fault2d-${name}${SEISSOL_VERIFICATION_SUFFIX}
                       verification.exact.fault2d-${name}${SEISSOL_VERIFICATION_SUFFIX}
                       PROPERTIES TIMEOUT ${SEISSOL_FAULT2D_TIMEOUT})
endforeach()
# A fault that opens and does not slip (faultOpening = 1), of mode I, held against the spectral method
# of the opening (antiplane.Opening): under a tension that its bond takes, the opening spreads to both
# sides of the nucleation on its own, with the P waves as those that carry off what it radiates. In
# the second case, another load pushes the two sides together again, and the gap closes from the tips
# of the opening on; as they meet at a speed, the comparison takes the mean deviation of what jumps
# then (see fault2d-opening.yaml and run_case.compare_opening).
set(SEISSOL_FAULT2D_OPENS ${SEISSOL_OPENING} ${SEISSOL_ANTIPLANE} ${SEISSOL_FAULT1D_OPENING_MASK})
seissol_add_fault1d(NAME fault2d-opening FL 16 FAULT fault2d-opening.yaml
                    MESH fault2d-periodic STEPS 2560
                    FILES faultreceiver2d-periodic.dat receiver2d-periodic.dat
                    SET ${SEISSOL_FAULT2D_OPENS} ACTIVITY "OpR:0.1" LABELS convergence)
seissol_add_fault1d(NAME fault2d-opening-closes FL 16 FAULT fault2d-opening.yaml
                    MESH fault2d-periodic STEPS 2560
                    FILES faultreceiver2d-periodic.dat receiver2d-periodic.dat
                    SET ${SEISSOL_FAULT2D_OPENS} "DynamicRupture.nucleationcount=2"
                        "DynamicRupture.s2_0=0.115" "DynamicRupture.t2_0=0.02"
                    ACTIVITY "OpR:0.1" LABELS convergence)
foreach (name opening opening-closes)
  set_tests_properties(verification.fault2d-${name}${SEISSOL_VERIFICATION_SUFFIX}
                       verification.exact.fault2d-${name}${SEISSOL_VERIFICATION_SUFFIX}
                       PROPERTIES TIMEOUT ${SEISSOL_FAULT2D_TIMEOUT})
endforeach()

# ---------------------------------------------------------------------------
# Stage 2: the analytical error. A planar wave only satisfies a fully periodic
# mesh, so this is the mesh the measurement runs on. 256 steps of 2^-14 s let
# the P wave cross about one wavelength. The thresholds are deliberately
# unset; see cases/thresholds.json.
# ---------------------------------------------------------------------------

seissol_add_minitest(
    NAME convergence-periodic162
    MESH periodic162
    PARAMETERS wave.par
    STEPS 256
    THRESHOLDS thresholds.json
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    ACTIVITY "v1:1e-12"
    LABELS convergence)

# The same planar wave on the same box, which SeisSol meshes itself (the cube
# generator) rather than read periodic162.
seissol_add_minitest(
    NAME convergence-cubegenerator
    MESH periodic162
    PARAMETERS wave.par
    STEPS 256
    THRESHOLDS thresholds.json
    GENERATE_MESH
    NO_SNAPSHOT
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    ACTIVITY "v1:1e-12"
    LABELS convergence)

seissol_add_minitest(
    NAME convergence-periodicx72
    MESH periodicx72
    PARAMETERS wave.par
    STEPS 256
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    ACTIVITY "v1:1e-12"
    LABELS convergence)

# The planar wave in the tilted medium of the anisotropic fault1d cases, in
# which each of the three waves along x moves all components of the velocity.
# The analytical solution is an eigenvector of the Jacobian of the medium,
# whose rows of the stresses and of the velocities differ in scale by some
# thirteen orders of magnitude. Where the waves couple all components, it is
# accurate only if the eigensolver balances them; in the media of the cases
# above, they decouple. Its own thresholds, cases/thresholds-tilted.json,
# take the largest relative error over the quantities, which the small stress
# sigma_yz sets.
seissol_add_minitest(
    NAME convergence-periodic162-tilted
    MESH periodic162
    PARAMETERS wave.par
    MATERIAL material-fault1d-anisotropic.yaml
    STEPS 256
    THRESHOLDS thresholds-tilted.json
    REQUIRE equations=anisotropic
    NO_SNAPSHOT
    ACTIVITY "v1:1e-12"
    LABELS convergence)

# ---------------------------------------------------------------------------
# Waves with an exact solution, apart from the planar wave of the convergence
# cases (seissol_add_wave). They hold what no periodic mesh reaches: the
# analytical boundary condition, the free surface with gravity, the interface
# of a solid and a fluid, and the derived quantities of the receivers and the
# energies of the water in the energy output. The thresholds of all of them are
# in cases/thresholds-waves.json.
# ---------------------------------------------------------------------------

# The planar wave oblique to the mesh, with the rotation and the strain rate at
# the receivers and with the energies, which the period of the mesh makes those
# of a whole number of waves.
seissol_add_wave(
    NAME wave-planar
    MESH periodic162
    INITIAL Planarwave
    STEPS 128
    ANALYSIS
    ENERGIES 9.765625e-04
    REQUIRE equations=elastic|acoustic
    SET "IniCondition.kVec=0.06283185307179587 0.06283185307179587 0.0")

# A pulse of a P wave and one of an S wave, which are inside the mesh in part at
# the start, enter through the boundary and leave through it.
set(SEISSOL_PULSE
    MESH skew48-analytical
    INITIAL Travelling
    STEPS 512
    SET "IniCondition.kVec=0.028 0.014 -0.028" "IniCondition.origin=-40.0 -20.0 40.0")
seissol_add_wave(
    NAME wave-travelling
    ${SEISSOL_PULSE} "IniCondition.ampField=0 0 0 0 0 0 0.5 0 1.0"
    REQUIRE equations=elastic)
seissol_add_wave(
    NAME wave-travelling-acoustic
    ${SEISSOL_PULSE} "IniCondition.ampField=0 0 0 1.0"
    REQUIRE equations=acoustic)

# The modes of an ocean over a rigid bottom: the gravity wave of its surface,
# whose energy lies in the surface that it lifts, and two modes of sound, which
# hardly move it.
foreach (mode 0 1 2)
  seissol_add_wave(
      NAME wave-ocean${mode}
      MESH ocean96
      INITIAL Ocean_${mode}
      STEPS 512
      TIMESTEP 7.8125e-03
      MATERIAL material-ocean.yaml
      RECEIVERS receiver-ocean.dat
      ANALYSIS
      ENERGIES 0.125
      REQUIRE equations=elastic|acoustic
      SET "equations.GravitationalAcceleration=9.81e-3"
      LABELS fsg)
endforeach()

# The Scholte wave along the interface of a solid and a fluid, and the wave that
# meets such an interface at an angle, with the reflected one and the two that
# it sends into the solid. Their exact solutions hold for the media of their
# material files; the elastic configurations take the fluid as a solid without
# shear modulus.
foreach (scenario Scholte:scholte108 Snell:snell48)
  string(REPLACE ":" ";" scenario ${scenario})
  list(GET scenario 0 initial)
  list(GET scenario 1 mesh)
  string(TOLOWER ${initial} name)
  seissol_add_minitest(
      NAME wave-${name}
      MESH ${mesh}
      PARAMETERS wave.par
      MATERIAL material-${name}.yaml
      STEPS 512
      TIMESTEP 9.765625e-04
      THRESHOLDS thresholds-waves.json
      THRESHOLDS_BY case
      REQUIRE equations=elastic
      SET "IniCondition.cICType='${initial}'" "Output.RFileName='receiver-interface.dat'"
      FILES receiver-interface.dat
      ACTIVITY "v1:1e-3"
      NO_SNAPSHOT
      LABELS "waves;interaction")
endforeach()

# ---------------------------------------------------------------------------
# Local time stepping, by the parameters that set up the clusters: a planar wave
# at an angle through a box of thin and thick layers, whose cells could step 1,
# 3.5 and 6.4 times as far as the thinnest, with the exact solution at the
# sides, is as close to it as with one cluster. What a parameter does to the
# clusters shows in the cell updates they save (SPEEDUP); with the rate 2, that
# is half of them. The thresholds are in cases/thresholds-waves.json, one for all
# clusterings of a mesh. The time steps are 0.8 times as long as elsewhere: with
# CFL = 0.5, the waves in a viscoelastic medium grow in order 6, with one cluster
# as well.
# ---------------------------------------------------------------------------

set(SEISSOL_LTS_WAVE
    PARAMETERS wave.par
    STEPS 128
    THRESHOLDS thresholds-waves.json
    THRESHOLDS_BY mesh
    LTS
    FILES receiver-lts.dat
    ACTIVITY "v1:1e-12"
    NO_SNAPSHOT
    LABELS "lts;waves"
    SET "Discretization.CFL=0.4"
        "IniCondition.kVec=0.05 0.03 -0.02"
        "Output.RFileName='receiver-lts.dat'")

# one cluster, for the error of the others to be compared with
seissol_add_minitest(
    NAME lts-none
    MESH lts120
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    SPEEDUP 1
    ${SEISSOL_LTS_WAVE} "Discretization.ClusteredLTS=1")
seissol_add_minitest(
    NAME lts-rate2
    MESH lts120
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    SPEEDUP 2
    ${SEISSOL_LTS_WAVE})
# two clusters, of 24 and 96 cells
seissol_add_minitest(
    NAME lts-rate3
    MESH lts120
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    SPEEDUP 2.14286
    ${SEISSOL_LTS_WAVE} "Discretization.ClusteredLTS=3")
# a rate for each pair of clusters
seissol_add_minitest(
    NAME lts-rates-3-2
    MESH lts120
    REQUIRE equations=elastic
    SPEEDUP 2.5
    ${SEISSOL_LTS_WAVE} "Discretization.ClusteredLTS='3 2'")
# the search over the rates finds the same
seissol_add_minitest(
    NAME lts-lattice
    MESH lts120
    REQUIRE equations=elastic
    SPEEDUP 2.5
    ${SEISSOL_LTS_WAVE} "Discretization.LtsClusteringSearch='lattice'")
# two clusters instead of three: by the parameter, and as they may cost half as
# much again
seissol_add_minitest(
    NAME lts-max-clusters
    MESH lts120
    REQUIRE equations=elastic
    SPEEDUP 1.66667
    ${SEISSOL_LTS_WAVE} "Discretization.LtsMaxNumberOfClusters=2")
seissol_add_minitest(
    NAME lts-merged
    MESH lts120
    REQUIRE equations=elastic
    SPEEDUP 1.66667
    ${SEISSOL_LTS_WAVE}
        "Discretization.LtsAutoMergeClusters=1"
        "Discretization.LtsAllowedRelativePerformanceLossAutoMerge=0.5")
# the cells next to the thinnest could step 1.86 times as far, which is too
# little for a cluster of their own, unless all time steps are 0.92 times as
# long
seissol_add_minitest(
    NAME lts-near
    MESH lts120-near
    REQUIRE equations=elastic
    SPEEDUP 1.36364
    ${SEISSOL_LTS_WAVE})
seissol_add_minitest(
    NAME lts-wiggle
    MESH lts120-near
    REQUIRE equations=elastic
    SPEEDUP 1.84
    ${SEISSOL_LTS_WAVE} "Discretization.LtsWiggleFactorMin=0.51")

# the clusters are those of the whole mesh, and the results the same bits
seissol_add_minitest(
    NAME lts-rate2-mpi4
    MESH lts120
    RANKS 4
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    SPEEDUP 2
    ${SEISSOL_LTS_WAVE})
seissol_add_comparison(
    NAME bitwise-lts-rate2-mpi4
    REFERENCE lts-rate2
    CANDIDATE lts-rate2-mpi4
    TOLERANCE 0
    LABELS "bitwise;mpi;lts;waves")
seissol_add_minitest(
    NAME lts-rates-3-2-mpi4
    MESH lts120
    RANKS 4
    REQUIRE equations=elastic
    SPEEDUP 2.5
    ${SEISSOL_LTS_WAVE} "Discretization.ClusteredLTS='3 2'")
seissol_add_comparison(
    NAME bitwise-lts-rates-3-2-mpi4
    REFERENCE lts-rates-3-2
    CANDIDATE lts-rates-3-2-mpi4
    TOLERANCE 0
    LABELS "bitwise;mpi;lts;waves")

# The gravity wave of the ocean, where the cells at the surface step in two
# clusters. It grows in order 6 with CFL = 0.5, too.
seissol_add_wave(
    NAME wave-ocean0-lts
    MESH ocean120-lts
    INITIAL Ocean_0
    STEPS 512
    TIMESTEP 7.8125e-03
    LTS
    SPEEDUP 1.66667
    MATERIAL material-ocean.yaml
    RECEIVERS receiver-ocean.dat
    ANALYSIS
    ENERGIES 0.125
    REQUIRE equations=elastic|acoustic
    SET "equations.GravitationalAcceleration=9.81e-3" "Discretization.CFL=0.4"
    LABELS "fsg;lts")

# ---------------------------------------------------------------------------
# The mesh in the parts of a graph partitioner, by the weights of the cells that
# LtsWeightTypeId names, and by the cost of the cells that two short runs before
# the actual one measure, instead of in the order of the file: the same bits.
# ---------------------------------------------------------------------------

if (NOT GRAPH_PARTITIONING_LIBS STREQUAL "none")
  set(SEISSOL_PARTITIONINGS "")
  foreach (weights exponential:0 balanced:1 encoded:2)
    string(REPLACE ":" ";" weights ${weights})
    list(GET weights 0 name)
    list(GET weights 1 id)
    list(APPEND SEISSOL_PARTITIONINGS ${name})
    set(SEISSOL_PARTITIONING_${name} "Discretization.LtsWeightTypeId=${id}")
  endforeach()
  list(APPEND SEISSOL_PARTITIONINGS measured)
  set(SEISSOL_PARTITIONING_measured "Discretization.VertexWeightCycles=2"
      "Discretization.VertexWeightCycleSteps=2")
  set(SEISSOL_PARTITIONING_LOG_measured "Partition cycle 2 of 2")
  foreach (name ${SEISSOL_PARTITIONINGS})
    seissol_add_minitest(
        NAME lts-partition-${name}-mpi4
        MESH lts120
        RANKS 4
        REQUIRE equations=elastic
        SPEEDUP 2
        EXPECT_LOG "Using the (?!None)[A-Za-z]+ partition library"
                   ${SEISSOL_PARTITIONING_LOG_${name}}
        ${SEISSOL_LTS_WAVE} "MeshNml.PartitioningLib='Default'"
            ${SEISSOL_PARTITIONING_${name}})
    seissol_add_comparison(
        NAME bitwise-lts-partition-${name}-mpi4
        REFERENCE lts-rate2
        CANDIDATE lts-partition-${name}-mpi4
        TOLERANCE 0
        LABELS "bitwise;mpi;lts;waves;partition")
  endforeach()
endif()

# ---------------------------------------------------------------------------
# The communication thread, which advances the exchange between the ranks while
# their threads compute; in the other cases, they poll (see SEVERAL_RANKS in
# run_case.py). Here, the thread shares the first two CPUs with them, so that
# there is one on every machine. The results are the same bits.
# ---------------------------------------------------------------------------

set(SEISSOL_COMMTHREAD_CASE
    RANKS 2
    EXPECT_SUMMARY "parallel.commThread=1"
    ENV "SEISSOL_COMMTHREAD=1" "SEISSOL_FREE_CPUS_MASK=0-1,0-1")
seissol_add_minitest(
    NAME smoke-box48-commthread-mpi2
    MESH box48
    PARAMETERS wave.par
    STEPS 20
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    ACTIVITY "v1:1e-12"
    NO_SNAPSHOT
    LABELS "smoke;mpi;commthread"
    ${SEISSOL_COMMTHREAD_CASE})
seissol_add_comparison(
    NAME bitwise-box48-commthread-mpi2
    REFERENCE smoke-box48
    CANDIDATE smoke-box48-commthread-mpi2
    TOLERANCE 0
    LABELS "bitwise;mpi;commthread")
seissol_add_minitest(
    NAME lts-rate2-commthread-mpi2
    MESH lts120
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    SPEEDUP 2
    ${SEISSOL_COMMTHREAD_CASE}
    ${SEISSOL_LTS_WAVE})
seissol_add_comparison(
    NAME bitwise-lts-rate2-commthread-mpi2
    REFERENCE lts-rate2
    CANDIDATE lts-rate2-commthread-mpi2
    TOLERANCE 0
    LABELS "bitwise;mpi;lts;waves;commthread")
seissol_add_rupture(
    NAME rupture-lsw-commthread-mpi2
    FL 16
    FAULT fault-lsw.yaml
    NO_SNAPSHOT
    LABELS "mpi;commthread"
    ${SEISSOL_COMMTHREAD_CASE})
seissol_add_comparison(
    NAME bitwise-rupture-lsw-commthread-mpi2
    REFERENCE rupture-lsw
    CANDIDATE rupture-lsw-commthread-mpi2
    TOLERANCE 0
    LABELS "bitwise;mpi;dr;commthread")

# ---------------------------------------------------------------------------
# The receivers in HDF5 files instead of a text file each. A table there holds
# the receivers of all ranks, a row for each of them and each simulation, and
# columns beside it state what the header of a text file does; run_case.py writes
# the text files from them, which have to be those of SeisSol to the byte. The
# tables grow by several writes, of 7 (volume) and 5 (fault) samples, which do
# not divide the samples of the run. In a run of a solid and a fluid, receivers
# differ in what they record, and the ones of each go into a table of their own.
# ---------------------------------------------------------------------------

set(SEISSOL_HDF5_RECEIVERS
    "Output.ReceiverFormat='hdf5'"
    "Output.ReceiverOutputInterval=4.2724609375e-04")
set(SEISSOL_HDF5_FAULTRECEIVERS
    "Pickpoint.format='hdf5'"
    "Pickpoint.outputinterval=3.0517578125e-04")
seissol_add_minitest(
    NAME smoke-box48-hdf5-mpi4
    MESH box48
    PARAMETERS wave.par
    STEPS 20
    RANKS 4
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    SET ${SEISSOL_HDF5_RECEIVERS}
    ACTIVITY "v1:1e-12"
    NO_SNAPSHOT
    LABELS "smoke;mpi;hdf5")
seissol_add_comparison(
    NAME bitwise-box48-hdf5-mpi4
    REFERENCE smoke-box48
    CANDIDATE smoke-box48-hdf5-mpi4
    TOLERANCE 0
    LABELS "bitwise;mpi;hdf5")
seissol_add_rupture(NAME rupture-lsw-hdf5-mpi4 FL 16 FAULT fault-lsw.yaml RANKS 4 NO_SNAPSHOT
                    SET ${SEISSOL_HDF5_RECEIVERS} ${SEISSOL_HDF5_FAULTRECEIVERS}
                    LABELS "mpi;hdf5")
seissol_add_comparison(
    NAME bitwise-rupture-lsw-hdf5-mpi4
    REFERENCE rupture-lsw
    CANDIDATE rupture-lsw-hdf5-mpi4
    TOLERANCE 0
    LABELS "bitwise;mpi;dr;hdf5")
seissol_add_rupture(NAME rupture-lsw-copies-hdf5 FL 16 FAULT fault-lsw.yaml NO_SNAPSHOT
                    SET "equations.SimCount=${SEISSOL_COPIES_SIMULATIONS}"
                        ${SEISSOL_HDF5_RECEIVERS} "Output.receiversamplechunk=3"
                        ${SEISSOL_HDF5_FAULTRECEIVERS} "Pickpoint.samplechunk=4"
                    LABELS "copies;hdf5")
seissol_add_comparison(
    NAME bitwise-rupture-lsw-copies-hdf5
    REFERENCE rupture-lsw-copies
    CANDIDATE rupture-lsw-copies-hdf5
    TOLERANCE 0
    LABELS "bitwise;copies;dr;hdf5")
seissol_add_minitest(
    NAME interaction-elastic-o6-f64-acoustic-o4-f64-hdf5-mpi4
    MESH mat48
    PARAMETERS wave.par
    MATERIAL material-interaction-solid-fluid.yaml
    STEPS 20
    RANKS 4
    REQUIRE configuration=elastic-o6-f64 configurations=acoustic-o4-f64
    SET "equations.ConfigMap='2:acoustic-o4-f64'" ${SEISSOL_HDF5_RECEIVERS}
    ACTIVITY "v1:1e-12"
    NO_SNAPSHOT
    LABELS "smoke;mpi;interaction;hdf5")
seissol_add_comparison(
    NAME bitwise-interaction-hdf5-mpi4
    REFERENCE interaction-elastic-o6-f64-acoustic-o4-f64
    CANDIDATE interaction-elastic-o6-f64-acoustic-o4-f64-hdf5-mpi4
    TOLERANCE 0
    LABELS "bitwise;mpi;interaction;hdf5")

# ---------------------------------------------------------------------------
# The output off the path of the computation (SEISSOL_ASYNC_MODE): by a thread
# of every rank, or by one or two ranks for all ranks of the node. What a run
# writes that way is what it writes otherwise: the wave field and the free
# surface hold against the receivers, those of both formats are the same to the
# byte, and a run restarts from a checkpoint as if it had not stopped. (Where
# the ranks leave no CPU free, the output shares those of the computation.) The
# output does not depend on the equations, nor on the precision they are solved
# in: elastic and double.
# ---------------------------------------------------------------------------

foreach (mode thread:THREAD:1:2 node:NODE:1:4 nodes:NODE:2:4)
  string(REPLACE ":" ";" mode ${mode})
  list(GET mode 0 name)
  list(GET mode 1 async)
  list(GET mode 2 executors)
  list(GET mode 3 ranks)
  set(asynchronous RANKS ${ranks} ENV "SEISSOL_ASYNC_MODE=${async}")
  if (async STREQUAL "NODE")
    list(APPEND asynchronous "SEISSOL_ASYNC_EXECUTORS_PER_NODE=${executors}"
         EXPECT_LOG "ASYNC mode NODE.*${executors} executor rank")
  else()
    list(APPEND asynchronous EXPECT_LOG "ASYNC mode ${async}")
  endif()
  seissol_add_output_check(
      NAME output-box48-async-${name}-mpi${ranks}
      MESH box48-relabel
      ${asynchronous}
      TOLERANCE 1e-10
      SINGLE_TOLERANCE 1e-4
      REQUIRE equations=elastic precision=double
      LABELS "smoke;mpi;async")
  foreach (format csv hdf5)
    seissol_add_rupture(NAME rupture-lsw-async-${name}-${format}-mpi${ranks} FL 16
                        FAULT fault-lsw.yaml NO_SNAPSHOT
                        REQUIRE precision=double
                        ${asynchronous}
                        SET ${SEISSOL_HDF5_RECEIVERS} "Output.ReceiverFormat='${format}'"
                            ${SEISSOL_HDF5_FAULTRECEIVERS} "Pickpoint.format='${format}'"
                        LABELS "mpi;async")
    seissol_add_comparison(
        NAME bitwise-rupture-lsw-async-${name}-${format}-mpi${ranks}
        REFERENCE rupture-lsw
        CANDIDATE rupture-lsw-async-${name}-${format}-mpi${ranks}
        TOLERANCE 0
        LABELS "bitwise;mpi;dr;async")
  endforeach()
  seissol_add_rupture(NAME rupture-lsw-async-${name}-restart-mpi${ranks} FL 16
                      FAULT fault-lsw.yaml RESTART 32
                      REQUIRE precision=double
                      ${asynchronous}
                      LABELS "mpi;restart;async")
  seissol_add_comparison(
      NAME bitwise-rupture-lsw-async-${name}-restart-mpi${ranks}
      REFERENCE rupture-lsw
      CANDIDATE rupture-lsw-async-${name}-restart-mpi${ranks}
      TOLERANCE 0
      RESTARTED 0.5
      LABELS "bitwise;mpi;restart;dr;async")
endforeach()

# ---------------------------------------------------------------------------
# Finite sources as NRF files: patches of a fault that slip along the two
# tangents that the file gives them, or open along their normal, against the
# same patches as the point sources of an FSRM file (see sources.py). SeisSol
# turns the slip into a moment tensor by the stiffness of the material, with
# the shear modulus of the patch if it brings its own.
# ---------------------------------------------------------------------------

if (NETCDF)
  foreach (motion slip opening)
    foreach (format fsrm:50:1 nrf:42:4)
      string(REPLACE ":" ";" format ${format})
      list(GET format 0 name)
      list(GET format 1 type)
      list(GET format 2 ranks)
      seissol_add_minitest(
          NAME source-${motion}-${name}
          MESH box48
          PARAMETERS wave.par
          STEPS 20
          RANKS ${ranks}
          SET ${SEISSOL_ZERO_STATE} "SourceType.Type=${type}"
              "SourceType.FileName='source-${motion}-s{fused}.${name}'"
          FILES "${SEISSOL_FINITE_SOURCES}/source-${motion}-s{fused}.${name}"
          REQUIRE equations=elastic
          ACTIVITY "v1|v2|v3:1e-12"
          NO_SNAPSHOT
          LABELS "smoke;source;nrf")
      set_property(TEST verification.source-${motion}-${name}${SEISSOL_VERIFICATION_SUFFIX}
                   APPEND PROPERTY FIXTURES_REQUIRED finite-sources)
    endforeach()
    seissol_add_comparison(
        NAME identity-source-${motion}
        REFERENCE source-${motion}-fsrm
        CANDIDATE source-${motion}-nrf
        TOLERANCE 1e-12
        SINGLE_TOLERANCE 1e-4
        SCALE column
        LABELS "identity;source;nrf")
  endforeach()
endif()

# ---------------------------------------------------------------------------
# Where the run puts the mesh: it adds a displacement to the vertices of the
# file, and multiplies them by a matrix then (displacement and scalingmatrixx,
# y, z of &MeshNml), e.g. for a mesh in kilometers. Everything has to follow
# from the vertices afterwards, also the time steps and the clusters, and the
# numbering of the vertices of cells that the matrix mirrors. Meshes that this
# puts where another one is give the results of that one.
# ---------------------------------------------------------------------------

foreach (placement placed:1e-10:1e-4 mirrored:0:0)
  string(REPLACE ":" ";" placement ${placement})
  list(GET placement 0 name)
  list(GET placement 1 tolerance)
  list(GET placement 2 single_tolerance)
  seissol_add_minitest(
      NAME smoke-skew48-${name}
      MESH skew48-${name}
      PARAMETERS wave.par
      STEPS 20
      REQUIRE ${SEISSOL_WAVE_MATERIALS}
      ACTIVITY "v1:1e-12"
      NO_SNAPSHOT
      LABELS "smoke;mesh-file")
  seissol_add_comparison(
      NAME identity-skew48-${name}
      REFERENCE smoke-skew48
      CANDIDATE smoke-skew48-${name}
      TOLERANCE ${tolerance}
      SINGLE_TOLERANCE ${single_tolerance}
      SCALE vector
      LABELS "identity;mesh-file")
endforeach()
seissol_add_minitest(
    NAME lts-placed
    MESH lts120-placed
    REQUIRE equations=elastic
    SPEEDUP 2
    ${SEISSOL_LTS_WAVE})
seissol_add_comparison(
    NAME bitwise-lts-placed
    REFERENCE lts-rate2
    CANDIDATE lts-placed
    TOLERANCE 0
    LABELS "bitwise;lts;waves;mesh-file")

# ---------------------------------------------------------------------------
# The formats of a mesh file. A face has a tag of 8, 16 or 32 bits, which the
# fault map tells faces of a fault apart by, and which a face map may give
# another meaning. A periodic mesh states which of its vertices are the same,
# or the vertices of every cell with those counted once. The file names its
# formats in attributes; without them, SeisSol goes by the data, and by the
# parameters pumlboundaryformat and pumltopologyformat of &MeshNml, which take
# precedence. None of it changes the results.
# ---------------------------------------------------------------------------

foreach (format i64 i32x4)
  seissol_add_rupture(NAME rupture-lsw-tags-${format} FL 16 FAULT fault-lsw-tags.yaml
                      MESH fault48-${format} NO_SNAPSHOT
                      LABELS mesh-file)
endforeach()
seissol_add_rupture(NAME rupture-lsw-facemap FL 16 FAULT fault-lsw.yaml
                    MESH fault48-facemap NO_SNAPSHOT
                    SET "MeshNml.facemapfile='facemap.yaml'" FILES facemap.yaml
                    LABELS mesh-file)
foreach (case tags-i64 tags-i32x4 facemap)
  seissol_add_comparison(
      NAME bitwise-rupture-lsw-${case}
      REFERENCE rupture-lsw
      CANDIDATE rupture-lsw-${case}
      TOLERANCE 0
      LABELS "bitwise;dr;mesh-file")
endforeach()

# the cases on meshes that differ in nothing but the file, as name, mesh, ranks and reference, the
# last of which is empty for the reference itself
foreach (case
         "smoke-box48-i64-plain|box48-i64-plain|1|smoke-box48|MeshNml.pumlboundaryformat='i64'"
         "smoke-periodicx72|periodicx72|1||"
         "smoke-periodicx72-cells|periodicx72-cells|1|smoke-periodicx72|"
         "smoke-periodicx72-plain|periodicx72-plain|1|smoke-periodicx72|"
         "smoke-periodicx72-cells-plain-mpi4|periodicx72-cells-plain|4|smoke-periodicx72|"
         "smoke-box72|box72|1||"
         "smoke-box72-identify|box72-identify|1|smoke-box72|MeshNml.pumltopologyformat='geometric'")
  string(REPLACE "|" ";" case "${case}")
  list(GET case 0 name)
  list(GET case 1 mesh)
  list(GET case 2 ranks)
  list(GET case 3 reference)
  list(GET case 4 parameter)
  seissol_add_minitest(
      NAME ${name}
      MESH ${mesh}
      PARAMETERS wave.par
      STEPS 20
      RANKS ${ranks}
      SET ${parameter}
      REQUIRE equations=elastic
      ACTIVITY "v1:1e-12"
      NO_SNAPSHOT
      LABELS "smoke;mesh-file")
  if (reference)
    string(REGEX REPLACE "^smoke-" "bitwise-" comparison ${name})
    seissol_add_comparison(
        NAME ${comparison}
        REFERENCE ${reference}
        CANDIDATE ${name}
        TOLERANCE 0
        LABELS "bitwise;mesh-file")
  endif()
endforeach()

# ---------------------------------------------------------------------------
# Meshes that a run has to refuse, with the reason: a side without a boundary
# condition, one with a boundary condition that SeisSol does not know, a period
# between sides that have a boundary condition, and tags of 16 bits that nothing
# says are that long.
# ---------------------------------------------------------------------------

foreach (case
         "open|box48-open|1|the neighboring element doesn't exist"
         "unknown|box48-unknown|1|which is not understood by this version of SeisSol"
         "period-mpi4|box72-identify|4|but a neighboring element exists"
         "i64|box48-i64-plain|1|broken faces in the mesh")
  string(REPLACE "|" ";" case "${case}")
  list(GET case 0 name)
  list(GET case 1 mesh)
  list(GET case 2 ranks)
  list(GET case 3 reason)
  seissol_add_minitest(
      NAME refused-mesh-${name}
      MESH ${mesh}
      PARAMETERS wave.par
      STEPS 20
      RANKS ${ranks}
      REQUIRE equations=elastic
      EXPECT_FAILURE "${reason}"
      LABELS "smoke;mesh-file;refused")
endforeach()

# ---------------------------------------------------------------------------
# The end of a run before its end time, once its rupture is over: when the slip
# rate everywhere on the fault, or the rate of the seismic moment, has been below
# a threshold for long enough, here for 10 steps (terminatorMaxTimePostRupture of
# &AbortCriteria). The energy output looks at it, every 8 steps. The slip of
# rupture-imposed-gaussian ends with step 20, and 10 steps later, the next output
# is after step 32. The rate of the moment is that between two outputs, zero from
# the one after step 32 on; the run counts 8 steps for that one, and ends with the
# next. Without a threshold for the slip rate, it does not count. Up to its end, a
# run writes what it writes without the criteria.
# ---------------------------------------------------------------------------

foreach (criterion
         "sliprate|1|terminatorSlipRateThreshold=1.0|1.953125e-03"
         "momentrate-mpi4|4|terminatorMomentRateThreshold=1e10|2.44140625e-03")
  string(REPLACE "|" ";" criterion "${criterion}")
  list(GET criterion 0 name)
  list(GET criterion 1 ranks)
  list(GET criterion 2 threshold)
  list(GET criterion 3 end)
  seissol_add_rupture(NAME rupture-abort-${name} FL 34 FAULT fault-imposed.yaml
                      RANKS ${ranks} NO_SNAPSHOT
                      SET "DynamicRupture.SlipRateOutputType=0"
                          "Output.EnergyOutput=1"
                          "Output.EnergyOutputInterval=4.8828125e-04"
                          "AbortCriteria.terminatorMaxTimePostRupture=6.103515625e-04"
                          "AbortCriteria.${threshold}"
                      EXPECT_SUMMARY "simulation.aborted=1" "simulation.currentTime=${end}"
                      LABELS abort)
  seissol_add_comparison(
      NAME bitwise-rupture-abort-${name}
      REFERENCE rupture-imposed-gaussian
      CANDIDATE rupture-abort-${name}
      TOLERANCE 0
      UNTIL ${end}
      LABELS "bitwise;dr;abort")
endforeach()
