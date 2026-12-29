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
# such a face needs a cell without shear, which the solid of the case does not have
seissol_add_minitest(
    NAME reject-box6-fsg-solid
    MESH box6-fsg
    PARAMETERS wave.par
    STEPS 1
    REQUIRE "equations=elastic|viscoelastic"
    EXPECT_FAILURE "present on a cell that does not qualify"
    LABELS "smoke;fsg")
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
set(SEISSOL_DAMPING "DynamicRupture.nonlinearRadiationDamping=1")
set(SEISSOL_NORMAL_AVERAGE "DynamicRupture.lsw_averageNormalStress=1")
# delays the nucleation stress past the end of the run
set(SEISSOL_NO_NUCLEATION "DynamicRupture.s_0=1.0")

seissol_add_rupture(NAME rupture-lsw FL 16 FAULT fault-lsw.yaml)
# the forced rupture time is a separate branch, taken only if the file
# provides it; without nucleation it is the only thing breaking the fault
seissol_add_rupture(NAME rupture-lsw-forced FL 16 FAULT fault-lsw-forced.yaml
                    SET ${SEISSOL_NO_NUCLEATION})
seissol_add_rupture(NAME rupture-lsw-bimaterial FL 6 FAULT fault-lsw.yaml
                    SET "DynamicRupture.pc_vstar=0.1" "DynamicRupture.pc_prakashLength=0.1")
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
# thermal pressurization, which fault1d holds against its exact solution as well; and all that a
# slip weakening law takes at once
set(SEISSOL_LSW_TERMS
    "DynamicRupture.pc_vstar=0.1" "DynamicRupture.pc_prakashLength=0.002"
    ${SEISSOL_DAMPING} "DynamicRupture.nrd_exponent=4" ${SEISSOL_TP})
seissol_add_rupture(NAME rupture-lsw-tp FL 16 FAULT fault-lsw-tp.yaml NO_SNAPSHOT
                    SET ${SEISSOL_TP})
seissol_add_rupture(NAME rupture-lsw-bimaterial-tp-damping FL 6 FAULT fault-lsw-tp-damping.yaml
                    NO_SNAPSHOT SET ${SEISSOL_LSW_TERMS})
# the normal stress of the waves as its average over the face, alone and with these terms; held
# against an exact solution by fault2d-inplane-average
seissol_add_rupture(NAME rupture-lsw-average FL 16 FAULT fault-lsw.yaml NO_SNAPSHOT
                    SET ${SEISSOL_NORMAL_AVERAGE})
seissol_add_rupture(NAME rupture-lsw-bimaterial-tp-damping-average FL 6
                    FAULT fault-lsw-tp-damping.yaml NO_SNAPSHOT
                    SET ${SEISSOL_LSW_TERMS} ${SEISSOL_NORMAL_AVERAGE})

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

# the proxy of thermal pressurization does not take the pressurization itself in addition, and rate
# and state has neither a nonlinear radiation damping nor an average of the normal stress; none of
# these may pass unnoticed
seissol_add_rupture(NAME rupture-lsw-tpapprox-tp FL 1058 FAULT fault-lsw-tp.yaml
                    SET ${SEISSOL_TP}
                    EXPECT_FAILURE "or a linear slip weakening one")
seissol_add_rupture(NAME rupture-rs-fvw-damping FL 103 FAULT fault-rs-fvw.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_DAMPING} "DynamicRupture.nrd_exponent=4"
                    EXPECT_FAILURE "needs a linear slip weakening friction law")
seissol_add_rupture(NAME rupture-rs-fvw-average FL 103 FAULT fault-rs-fvw.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_NORMAL_AVERAGE}
                    EXPECT_FAILURE "needs a linear slip weakening friction law")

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
                    AT_MOST "SRs:0" "SRd:0" NO_SNAPSHOT)
seissol_add_rupture(NAME locked-rupture-nofault FL 0 FAULT fault-lsw.yaml
                    SET ${SEISSOL_WAVE_ACROSS_FAULT}
                    AT_MOST "SRs:0" "SRd:0" NO_SNAPSHOT)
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
                    LABELS mpi)
seissol_add_comparison(
    NAME bitwise-rupture-lsw-mpi4
    REFERENCE rupture-lsw
    CANDIDATE rupture-lsw-mpi4
    TOLERANCE 0
    LABELS "bitwise;mpi;dr")

# Receivers at the vertices and on the edges of the faces of the fault: each belongs to one of the
# faces there, on whichever ranks these are, and to the same one on any number of ranks.
foreach (ranks 1 4)
  seissol_add_rupture(NAME rupture-lsw-edges-mpi${ranks} FL 16 FAULT fault-lsw.yaml RANKS ${ranks}
                      SET "Pickpoint.PPFileName='faultreceiver-edges.dat'"
                      FILES faultreceiver-edges.dat NO_SNAPSHOT
                      LABELS mpi)
endforeach()
seissol_add_comparison(
    NAME bitwise-rupture-lsw-edges-mpi4
    REFERENCE rupture-lsw-edges-mpi1
    CANDIDATE rupture-lsw-edges-mpi4
    TOLERANCE 0
    LABELS "bitwise;mpi;dr")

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

# The energy output, which sums over the cells and the faces of a rank and then
# over the ranks, in another order on another number of them or of threads; the
# cases of its own keep the parameters of the others, and with them their
# snapshots. The momentum is reported, but not judged (see
# run_case.compare_energies).
set(SEISSOL_ENERGY_OUTPUT "Output.EnergyOutput=1" "Output.EnergyOutputInterval=9.765625e-04")
set(SEISSOL_ENERGY_SUMS 1e-13)
seissol_add_rupture(NAME rupture-lsw-energy FL 16 FAULT fault-lsw.yaml
                    SET ${SEISSOL_ENERGY_OUTPUT} NO_SNAPSHOT LABELS energy)
seissol_add_rupture(NAME rupture-lsw-energy-mpi4 FL 16 FAULT fault-lsw.yaml RANKS 4
                    SET ${SEISSOL_ENERGY_OUTPUT} LABELS "energy;mpi")
seissol_add_comparison(
    NAME identity-rupture-lsw-energy-mpi4
    REFERENCE rupture-lsw-energy
    CANDIDATE rupture-lsw-energy-mpi4
    TOLERANCE 0
    ENERGIES ${SEISSOL_ENERGY_SUMS}
    LABELS "identity;mpi;dr;energy")
seissol_add_rupture(NAME rupture-rs-fvw-tp-energy FL 103 FAULT fault-rs-fvw-tp.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_ENERGY_OUTPUT}
                    NO_SNAPSHOT LABELS energy)
seissol_add_rupture(NAME rupture-rs-fvw-tp-energy-threads4 FL 103 FAULT fault-rs-fvw-tp.yaml
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_ENERGY_OUTPUT} THREADS 4
                    LABELS "energy;threads")
seissol_add_comparison(
    NAME identity-rupture-rs-fvw-tp-energy-threads4
    REFERENCE rupture-rs-fvw-tp-energy
    CANDIDATE rupture-rs-fvw-tp-energy-threads4
    TOLERANCE 0
    ENERGIES ${SEISSOL_ENERGY_SUMS}
    LABELS "identity;threads;dr;energy")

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
    LABELS "identity;sponge;lts")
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
    LABELS "identity;sponge;lts")
seissol_add_comparison(
    NAME bitwise-sponge-thin-lts
    REFERENCE sponge-thin-lts-mpi1
    CANDIDATE sponge-thin-lts-mpi3
    TOLERANCE 0
    LABELS "bitwise;sponge;lts;mpi")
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

# The layer of cells that SeisSol puts in front of the absorbing boundary (see docs/sponge.rst). The
# mesh with it does not depend on the number of ranks, also where the boundary turns inwards.
set(SEISSOL_LAYER_WAVE
    PARAMETERS wave.par
    STEPS 20
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    NO_SNAPSHOT
    ACTIVITY "v1:1e-12"
    LABELS "identity;sponge")
foreach (ranks 1 4)
  seissol_add_minitest(
      NAME layer-slot60-mpi${ranks}
      MESH slot60
      ${SEISSOL_LAYER_WAVE}
      STEPS 80
      TIMESTEP 1.52587890625e-05
      RANKS ${ranks}
      SET ${SEISSOL_SPONGE_ENERGIES} "AbsorbingLayer.Thickness=20" "AbsorbingLayer.Cells=2"
      EXPECT_SUMMARY "mesh.cells.sum=468")
endforeach()
seissol_add_comparison(
    NAME bitwise-layer-slot60
    REFERENCE layer-slot60-mpi1
    CANDIDATE layer-slot60-mpi4
    TOLERANCE 0
    LABELS "bitwise;sponge;mpi")
# the cells get larger towards the outside of the layer, and take larger steps
foreach (ranks 1 3)
  seissol_add_minitest(
      NAME layer-open96-lts-mpi${ranks}
      MESH open96
      ${SEISSOL_LAYER_WAVE}
      LTS
      RANKS ${ranks}
      SET "AbsorbingLayer.Thickness=700" "AbsorbingLayer.Growth=2")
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
    SET "AbsorbingLayer.Thickness=100")
seissol_add_minitest(
    NAME layer-open96-file
    MESH open96
    ${SEISSOL_LAYER_WAVE}
    REQUIRE equations=elastic
    SET "AbsorbingLayer.Thickness=100" "AbsorbingLayer.Strength=0"
        "equations.SpongeFileName='sponge-open96.yaml'"
    FILES sponge-open96.yaml)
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
    RESTART 10
    SET "AbsorbingLayer.Thickness=100")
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
    SET ${SEISSOL_LAYER_TAGS} "MeshNml.facemapfile='facemap-layers.yaml'"
    FILES facemap-layers.yaml
    EXPECT_SUMMARY "mesh.cells.sum=288")
seissol_add_minitest(
    NAME layer-open96-tags-file
    MESH open96-tags
    ${SEISSOL_LAYER_WAVE}
    REQUIRE equations=elastic
    SET "AbsorbingLayer.Thickness=50" "AbsorbingLayer.Strength=0"
        "MeshNml.facemapfile='facemap-layers-general.yaml'"
        "equations.SpongeFileName='sponge-open96-tags.yaml'"
    FILES facemap-layers-general.yaml sponge-open96-tags.yaml)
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
      SET ${SEISSOL_LAYER_TAGS} ${SEISSOL_SPONGE_ENERGIES} "AbsorbingLayer.Cells=1"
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
foreach (ranks 1 4)
  seissol_add_minitest(
      NAME layer-open96-inmesh-mpi${ranks}
      MESH open96-tags
      ${SEISSOL_LAYER_WAVE}
      RANKS ${ranks}
      SET ${SEISSOL_LAYER_TAGS} ${SEISSOL_SPONGE_ENERGIES}
          "MeshNml.facemapfile='facemap-layers-inmesh.yaml'"
      FILES facemap-layers-inmesh.yaml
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
    SET "AbsorbingLayer.Thickness=50" "AbsorbingLayer.Strength=0" ${SEISSOL_SPONGE_ENERGIES}
        "MeshNml.facemapfile='facemap-layers-inmesh.yaml'"
        "equations.SpongeFileName='sponge-open96-inmesh.yaml'"
    FILES facemap-layers-inmesh.yaml sponge-open96-inmesh.yaml)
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
                    LABELS restart)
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
# heat and fluid that diffuse alike
seissol_add_fault1d(NAME fault1d-rs-fvw-tp-equal FL 103 FAULT fault1d-rs-fvw-tp.yaml
                    STEPS 2048 SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_FAULT1D_TP_OUTPUT}
                        "DynamicRupture.tp_thermalDiffusivity=4.0e-4"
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
# the receivers report the normal stress the imposed slip leaves; the shear
# tractions are those of the Godunov state, see docs/fault-output.rst
seissol_add_fault1d(NAME fault1d-anisotropic-imposed FL 33 FAULT fault1d-imposed-oblique.yaml
                    STEPS 2048 SET "DynamicRupture.SlipRateOutputType=0"
                    MATERIAL material-fault1d-anisotropic.yaml REQUIRE equations=anisotropic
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
seissol_add_fault1d(NAME fault1d-poroelastic-rs-fvw-tp FL 103
                    FAULT fault1d-rs-fvw-tp-porous.yaml MESH fault1d-long STEPS 2048
                    MATERIAL material-fault1d-poroelastic.yaml REQUIRE equations=poroelastic
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_FAULT1D_TP_OUTPUT}
                    LABELS convergence)
seissol_add_fault1d(NAME fault1d-poroelastic-imposed FL 33 FAULT fault1d-imposed.yaml
                    MESH fault1d-long MATERIAL material-fault1d-poroelastic.yaml
                    REQUIRE equations=poroelastic
                    SET "DynamicRupture.SlipRateOutputType=0"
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
seissol_add_fault1d(NAME fault1d-rs-fvw-tp-lts FL 103 FAULT fault1d-rs-fvw-tp.yaml
                    MESH fault1d-lts LTS STEPS 2048
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_FAULT1D_TP_OUTPUT}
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
# The first one once more, with the strength from the average of the normal stress over the faces:
# the slip leaves the normal stress on the fault as it is, so that the solution is the same. An
# anisotropic build takes the normal stress at the points in either case. The fault receivers report
# the slip rate of the friction law.
seissol_add_fault1d(NAME fault2d-inplane-average FL 16 FAULT fault2d-inplane.yaml
                    MESH fault2d-periodic STEPS 2560 REQUIRE "equations=elastic"
                    FILES faultreceiver2d-periodic.dat receiver2d-periodic.dat
                    SET ${SEISSOL_ANTIPLANE} ${SEISSOL_NORMAL_AVERAGE}
                        "DynamicRupture.SlipRateOutputType=1"
                    LABELS convergence)
foreach (name inplane inplane-supershear inplane-average)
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
