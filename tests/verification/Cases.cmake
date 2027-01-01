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
# on curved cells, inside and at a free surface that is curved
seissol_add_output_check(
    NAME output-mat48-bent
    MESH mat48-bent
    TOLERANCE 1e-10
    SINGLE_TOLERANCE 1e-4
    REQUIRE ${SEISSOL_WAVE_MATERIALS} variant=curved
    LABELS "smoke;curved")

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
# step, which plasticity-relaxation holds to rounding in every solid, over eight
# relaxation times and in a single step each. In the anisotropic solid without any
# symmetry, the shear stress it loses turns into plastic strain of all six components;
# and where the mechanisms of an attenuating solid take up the strain that is not
# plastic, a part of the stress comes back.
seissol_add_plastic_relaxation(NAME plasticity-relaxation SET "equations.Tv=4.8828125e-04")
seissol_add_plastic_relaxation(NAME plasticity-relaxation-instant STEPS 8
                               SET "equations.Tv=7.62939453125e-06")
seissol_add_plastic_relaxation(NAME plasticity-relaxation-anisotropic
                               MATERIAL material-fault1d-anisotropic.yaml
                               REQUIRE equations=anisotropic
                               SET "equations.Tv=4.8828125e-04")
seissol_add_plastic_relaxation(NAME plasticity-relaxation-attenuated
                               REQUIRE equations=viscoelastic
                               SET "equations.Tv=4.8828125e-04"
                                   "equations.AttenuationStrain='elastic'")
# the pressure in the pores takes from the mean stress, on which the yield depends
seissol_add_plastic_relaxation(NAME plasticity-relaxation-pressurized
                               REQUIRE equations=poroelastic
                               SET "equations.Tv=4.8828125e-04" "IniCondition.cICType='easi'"
                                   "IniCondition.hasTime=0"
                                   "IniCondition.filename='inicondition-pressurized.yaml'"
                               FILES inicondition-pressurized.yaml)
# A planar wave through Drucker-Prager parameters without a yield relaxes as in
# a Maxwell body, with Tv a quarter of the period of its S wave; its stresses
# fall to a seventh over the 512 steps, and the split of the steps leaves them
# by 0.3 per cent. The 512 steps take minutes in the unoptimized build of the
# coverage job and in the emulated ones, as those of the label convergence do,
# which they leave out; the CPU CI runs them.
seissol_add_plastic_wave(NAME plasticity-wave TV 7.8125e-03 LABELS convergence)

# A solid that is softer beyond a plane which cuts the cells of one half of the mesh, with the
# Rusanov flux. A build with MATERIAL_NODAL weight-adjusts the cells the plane cuts. Their faces take
# the Godunov flux, from both of their cells: also a cell behind them on another rank, which has to
# know them as weight-adjusted, so that the run on four ranks has the bits of the one on one. The
# state is one from easi, as a planar wave is set up from the material of one cell per rank. The
# weight-adjusted cells of order 6 do not allow the time step of the other cases, so it is halved.
set(SEISSOL_SLAB
    MESH box48
    PARAMETERS wave.par
    MATERIAL material-slab.yaml
    TIMESTEP 3.0517578125e-05
    STEPS 40
    SET "equations.NumFlux='rusanov'" "equations.WeightAdjustedJumpRatio=1"
        "IniCondition.cICType='easi'" "IniCondition.hasTime=0"
        "IniCondition.filename='inicondition-x.yaml'"
    FILES inicondition-x.yaml
    REQUIRE equations=elastic
    ACTIVITY "v1:1e-12"
    NO_SNAPSHOT)
seissol_add_minitest(NAME smoke-box48-slab ${SEISSOL_SLAB} LABELS smoke)
seissol_add_minitest(NAME smoke-box48-slab-mpi4 ${SEISSOL_SLAB} RANKS 4 LABELS "smoke;mpi")
seissol_add_comparison(
    NAME bitwise-box48-slab-mpi4
    REFERENCE smoke-box48-slab
    CANDIDATE smoke-box48-slab-mpi4
    TOLERANCE 0
    LABELS "bitwise;mpi")

# the time mirror makes the waves four times as fast from step 5 to step 15, and
# the time steps four times as short: the 10 steps between become 40, so that
# the 48 cells take 50 steps. Without the shorter steps, they would take 20, at
# four times the CFL limit. It rescales the material of a cell, not the samples
# of a material that varies inside the cell, which a build with MATERIAL_NODAL
# forms its operator from, as one with CURVILINEAR does for its curved cells,
# and such a build stops a run that asks for it.
seissol_add_minitest(
    NAME itm-box48
    MESH box48
    PARAMETERS wave.par
    STEPS 20
    REQUIRE equations=elastic material-nodal=false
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
    REQUIRE equations=elastic material-nodal=false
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

# a source of every cell, in each material and in the companions of its configurations
seissol_add_with_companions(
    NAME source-periodic162
    MESH periodic162
    PARAMETERS wave.par
    STEPS 20
    SET ${SEISSOL_ZERO_STATE}
    SOURCES 0123456789
    NO_SNAPSHOT
    ACTIVITY "v1|v2|v3:1e-12"
    LABELS "smoke;source")


# ---------------------------------------------------------------------------
# Several configurations in one run. ConfigMap puts the cells beyond the split
# plane of mat48 (group 2) into another configuration of the executable than the
# cells before it, so that each face of the plane joins the two. The pairs are
# those of the set ci-interaction (cmake/confignames.cmake) and, below them,
# those of ci-companions: across their faces,
# the time integrals of a neighbor change order and precision, within a medium
# (two orders of the elastic one) and a family (elastic, viscoelastic and
# anisotropic; acoustic and viscoacoustic), and between the families (a solid, a
# fluid, a poroelastic and a damaged solid): each of the media meets every other
# one, in either set, and a solid meets a fluid with fused simulations in the
# latter. Some more, between them, are of the set ci-cpu, for the damaged solid
# in order 6. A
# case runs in the configuration of the near half, in a build that holds both,
# and only the suite of that configuration has it; the material file has a
# medium for each half. Only a pair in double precision keeps a snapshot
# reference: in another environment, a run that is partly single precision
# deviates from its reference by more than the snapshot tolerance of double
# precision allows.
#
# A pair with a damaged half starts from the state of inicondition-interaction.yaml:
# no planar wave solves the equations of a damaged solid.
# ---------------------------------------------------------------------------

set(SEISSOL_INTERACTION_PAIRS
    elastic-o6-f64:elastic-o4-f64:solid-solid
    elastic-o6-f64:acoustic-o4-f64:solid-fluid
    elastic-o6-f64:viscoelastic-m3-o5-f32:solid-solid
    elastic-o6-f64:anisotropic-o6-f64:solid-uniform
    anisotropic-o6-f64:viscoelastic-m3-o5-f32:solid-solid
    acoustic-o4-f64:elastic-o6-f64:fluid-solid
    acoustic-o4-f64:anisotropic-o6-f64:fluid-solid
    elastic-o6-f64:poroelastic-o5-f64:solid-poro
    anisotropic-o6-f64:poroelastic-o5-f64:solid-poro
    poroelastic-o5-f64:acoustic-o4-f64:poro-fluid
    viscoelastic-m3-o5-f32:viscoacoustic-m3-o4-f32:solid-fluid
    acoustic-o4-f64:viscoacoustic-m3-o4-f32:fluid-fluid
    elastic-o6-f64:viscoacoustic-m3-o4-f32:solid-fluid
    anisotropic-o6-f64:viscoacoustic-m3-o4-f32:solid-fluid
    viscoelastic-m3-o5-f32:acoustic-o4-f64:solid-fluid
    viscoelastic-m3-o5-f32:poroelastic-o5-f64:solid-poro
    poroelastic-o5-f64:viscoacoustic-m3-o4-f32:poro-fluid
    damage-o4-f64:elastic-o6-f64:solid-solid
    damage-o4-f64:anisotropic-o6-f64:solid-solid
    damage-o4-f64:viscoelastic-m3-o5-f32:solid-solid
    damage-o4-f64:acoustic-o4-f64:solid-fluid
    damage-o4-f64:viscoacoustic-m3-o4-f32:solid-fluid
    damage-o4-f64:poroelastic-o5-f64:solid-poro
    elastic-o6-f64:damage-o4-f64:solid-uniform
    acoustic-o4-f64:damage-o4-f64:fluid-solid
    damage-o6-f64:elastic-o6-f64:solid-solid
    damage-o6-f64:elastic-o4-f64:solid-solid
    damage-o6-f64:acoustic-o6-f64:solid-fluid
    elastic-o6-f64:damage-o6-f64:solid-uniform
    damage-o6-f64:damage-o6-f32:solid-uniform

    elastic-o4-f64:acoustic-o4-f64:solid-fluid
    elastic-o4-f64:viscoelastic-m3-o4-f32:solid-solid
    elastic-o4-f64:anisotropic-o3-f64:solid-uniform
    anisotropic-o3-f64:viscoelastic-m3-o4-f32:solid-solid
    acoustic-o4-f64:elastic-o4-f64:fluid-solid
    acoustic-o4-f64:anisotropic-o3-f64:fluid-solid
    elastic-o4-f64:poroelastic-o3-f64:solid-poro
    anisotropic-o3-f64:poroelastic-o3-f64:solid-poro
    poroelastic-o3-f64:acoustic-o4-f64:poro-fluid
    viscoelastic-m3-o4-f32:viscoacoustic-m3-o4-f32:solid-fluid
    elastic-o4-f64:viscoacoustic-m3-o4-f32:solid-fluid
    anisotropic-o3-f64:viscoacoustic-m3-o4-f32:solid-fluid
    viscoelastic-m3-o4-f32:acoustic-o4-f64:solid-fluid
    viscoelastic-m3-o4-f32:poroelastic-o3-f64:solid-poro
    poroelastic-o3-f64:viscoacoustic-m3-o4-f32:poro-fluid
    damage-o4-f64:elastic-o4-f64:solid-solid
    damage-o4-f64:anisotropic-o3-f64:solid-solid
    damage-o4-f64:viscoelastic-m3-o4-f32:solid-solid
    damage-o4-f64:poroelastic-o3-f64:solid-poro
    elastic-o4-f64:damage-o4-f64:solid-uniform
    elastic-o4-f64-s4:acoustic-o4-f64-s4:solid-fluid
    CACHE STRING "The pairs of configurations that meet in the interaction cases, each \
<near>:<far>:<media>, the media those of cases/material-interaction-<media>.yaml")

# What an interaction case takes for its initial state, into the variable `result`.
function(seissol_interaction_state near far result)
  set(state "")
  if ("${near}:${far}" MATCHES "damage-")
    set(state FILES inicondition-interaction.yaml
              SET "IniCondition.cICType='easi'" "IniCondition.hasTime=0"
                  "IniCondition.filename='inicondition-interaction.yaml'")
  endif()
  set(${result} "${state}" PARENT_SCOPE)
endfunction()

# Whether a fault between two configurations sees all that its sides carry: whether it computes in
# the one of the higher order (see dr::faultConfig), into the variable `result`.
function(seissol_fault_sees_all near far result)
  string(REGEX REPLACE ".*-o([0-9]+)-.*" "\\1" near_order ${near})
  string(REGEX REPLACE ".*-o([0-9]+)-.*" "\\1" far_order ${far})
  set(sees_all TRUE)
  foreach (medium "^poroelastic" "^anisotropic" "^(visco)?elastic" "^damage")
    if (near MATCHES "${medium}" AND NOT far MATCHES "${medium}" AND near_order LESS far_order)
      set(sees_all FALSE)
    elseif (far MATCHES "${medium}" AND NOT near MATCHES "${medium}" AND far_order LESS near_order)
      set(sees_all FALSE)
    endif()
    if (near MATCHES "${medium}" OR far MATCHES "${medium}")
      break()
    endif()
  endforeach()
  set(${result} ${sees_all} PARENT_SCOPE)
endfunction()

foreach (pair ${SEISSOL_INTERACTION_PAIRS})
  string(REPLACE ":" ";" pair ${pair})
  list(GET pair 0 near)
  list(GET pair 1 far)
  list(GET pair 2 media)
  if (NOT near STREQUAL SEISSOL_VERIFICATION_CONFIG)
    continue()
  endif()
  set(snapshot "")
  if ("${near}:${far}" MATCHES "-f32|damage-")
    set(snapshot NO_SNAPSHOT)
  endif()
  seissol_interaction_state(${near} ${far} state)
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
      ${state}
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
  # (a damaged solid states its condition with other names, see boundary-walls-damage.yaml)
  if (free AND NOT "${near}:${far}" MATCHES "damage-")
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
      ${state}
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

  # The same pair in two media that match, so that waves cross the plane as if it was none, held
  # against their exact solution, with global and with local time stepping.
  string(REPLACE "solid-uniform" "solid-solid" matched ${media})
  seissol_add_matched_waves(NEAR ${near} FAR ${far} MEDIA ${matched})

  # The same plane as a fault without a friction law, which is no fault at all (see
  # identity-fault48-nofault), between two solids. The points and the quantities of its faces are
  # those of one of the two sides (dr::faultConfig). Where these are of the lower order, as between
  # an elastic and a poroelastic solid here, what the other side has beyond that order leaves through
  # the fault as through an outflow, and not as through the face of the other run. In a uniform
  # medium, that is the same; else there is a difference of the size of the discretization error,
  # for which there is the exact solution of the matched waves only.
  if (media MATCHES "^solid-(solid|uniform|poro)$")
    seissol_add_minitest(
        NAME interaction-fault-${near}-${far}
        ${interaction}
        ${state}
        MESH matfault48
        SET ${SEISSOL_WELDED}
        FILES fault-welded.yaml
        NO_SNAPSHOT
        ACTIVITY "v1:1e-12"
        LABELS "smoke;interaction;dr")
    seissol_fault_sees_all(${near} ${far} sees_all)
    if (media STREQUAL "solid-uniform")
      set(sees_all TRUE)
    endif()
    # Between two damaged cells, a face damps with the bounds of the wave speeds of their damage, and
    # a fault with the tangent of the stress at its points: the two agree without damage only.
    if (near MATCHES "^damage-" AND far MATCHES "^damage-")
      set(sees_all FALSE)
    endif()
    if (sees_all)
      set(tolerance ${SEISSOL_WELDED_ROUNDING})
      if (near MATCHES "-f32" OR far MATCHES "-f32")
        set(tolerance ${SEISSOL_WELDED_ROUNDING_SINGLE})
      endif()
      seissol_add_comparison(
          NAME identity-interaction-fault-${near}-${far}
          REFERENCE interaction-${near}-${far}
          CANDIDATE interaction-fault-${near}-${far}
          TOLERANCE ${tolerance}
          SCALE column
          LABELS "identity;interaction;dr")
    endif()
    seissol_add_matched_waves(NEAR ${near} FAR ${far} MEDIA ${matched} FAULT)
  endif()
endforeach()

# The near half in a companion of its configuration, where the build has one (MATERIAL_NODAL,
# CURVILINEAR), named by the parameter file, which takes precedence over the configuration the case
# runs in: its material is constant in each of its cells, and these are straight, so the companion
# computes what its configuration does, its faces towards the far half of another configuration
# included. Towards a medium of another kind, a companion takes the state at the face at its points,
# from the impedances of both halves there and from the trace of the far half in the quantities of
# that medium (kernels::CoupledCorrector), and lifts it without the material, which its cells apply
# at the end; within a kind of media, it takes the far half as another cell of its own medium. With
# the far half in a companion as well, each half gives its material at the points of the other, which
# are others where the orders differ (FaceSamples::ofNeighbor). Compared with the run of the
# configurations, the receivers differ by rounding, of the single precision where a half computes in
# it (against the largest value of a quantity, as one that passes through zero rounds in single
# precision far above its value there); an error at the faces gives a difference of order one, and
# one in the filtration of a poroelastic half one of the order of its share in the traction.
#
# The matched waves cross the plane between two companions as they do between the configurations. And
# where the build has curved cells, the two halves meet along a curved surface as well: in a body
# that moves and in one that turns (seissol_add_steady), and in a ring of two layers, whose waves
# cross it all the time (seissol_add_ring).
foreach (pair ${SEISSOL_INTERACTION_PAIRS})
  string(REPLACE ":" ";" pair ${pair})
  list(GET pair 0 near)
  list(GET pair 1 far)
  list(GET pair 2 media)
  if (NOT near STREQUAL SEISSOL_VERIFICATION_CONFIG)
    continue()
  endif()
  string(REPLACE "solid-uniform" "solid-solid" matched ${media})
  set(curved_pair NAME ${near}-${far} MEDIA ${media} FAR ${far}
                  REQUIRE configuration=${near} configurations=${far}
                          configurations=${near}-curved configurations=${far}-curved)
  seissol_add_steady(${curved_pair})
  if (media MATCHES "^solid-(solid|uniform|poro)$")
    seissol_add_steady(${curved_pair} FAULT)
  endif()
  # the exact solution of the ring is one of media without pores, a damaged solid in its elastic limit
  # among them
  if (NOT media MATCHES "poro")
    set(curved_pair NAME ${near}-${far} MEDIA ${matched} FAR ${far}
                    REQUIRE configuration=${near} configurations=${far}
                            configurations=${near}-curved configurations=${far}-curved)
    seissol_add_ring(${curved_pair})
    if (matched STREQUAL "solid-solid")
      seissol_add_ring(${curved_pair} FAULT)
    endif()
  endif()
  seissol_interaction_state(${near} ${far} state)
  set(tolerance 1e-9)
  if (near MATCHES "-f32" OR far MATCHES "-f32")
    set(tolerance 1e-4)
  endif()
  foreach (variant nodal curved)
    seissol_add_minitest(
        NAME interaction-${near}-${variant}-${far}
        MESH mat48
        PARAMETERS wave.par
        MATERIAL material-interaction-${media}.yaml
        STEPS 20
        REQUIRE configuration=${near} configurations=${far} configurations=${near}-${variant}
        SET "equations.Configuration='${near}-${variant}'" "equations.ConfigMap='2:${far}'"
            "equations.FreqCentral=60.0" "equations.FreqRatio=100.0"
        ${state}
        NO_SNAPSHOT
        ACTIVITY "v1:1e-12"
        LABELS "smoke;interaction")
    seissol_add_comparison(
        NAME identity-interaction-${near}-${variant}-${far}
        REFERENCE interaction-${near}-${far}
        CANDIDATE interaction-${near}-${variant}-${far}
        TOLERANCE ${tolerance}
        SCALE column
        LABELS "identity;interaction")
    seissol_add_minitest(
        NAME interaction-${near}-${variant}-${far}-${variant}
        MESH mat48
        PARAMETERS wave.par
        MATERIAL material-interaction-${media}.yaml
        STEPS 20
        REQUIRE configuration=${near} configurations=${far} configurations=${near}-${variant}
                configurations=${far}-${variant}
        SET "equations.Configuration='${near}-${variant}'"
            "equations.ConfigMap='2:${far}-${variant}'"
            "equations.FreqCentral=60.0" "equations.FreqRatio=100.0"
        ${state}
        NO_SNAPSHOT
        ACTIVITY "v1:1e-12"
        LABELS "smoke;interaction")
    seissol_add_comparison(
        NAME identity-interaction-${near}-${variant}-${far}-${variant}
        REFERENCE interaction-${near}-${far}
        CANDIDATE interaction-${near}-${variant}-${far}-${variant}
        TOLERANCE ${tolerance}
        SCALE column
        LABELS "identity;interaction")
    seissol_add_matched_waves(NEAR ${near} FAR ${far} MEDIA ${matched} VARIANT ${variant})
    if (media MATCHES "^solid-(solid|uniform|poro)$")
      seissol_add_matched_waves(NEAR ${near} FAR ${far} MEDIA ${matched} VARIANT ${variant} FAULT)
    endif()
  endforeach()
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

# A run in several configurations restarts in the same ones only, and each cell in the one that it
# had: neither in one of the two, nor with the two exchanged.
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

# A fault between a solid and a fluid has no friction law: the run ends at its start with a message
# that names the two.
seissol_add_minitest(
    NAME reject-fault-elastic-o6-f64-acoustic-o4-f64
    MESH matfault48
    PARAMETERS wave.par
    MATERIAL material-matched-solid-fluid.yaml
    STEPS 2
    REQUIRE configuration=elastic-o6-f64 configurations=acoustic-o4-f64
    SET "equations.ConfigMap='2:acoustic-o4-f64'" ${SEISSOL_WELDED}
    FILES fault-welded.yaml
    EXPECT_FAILURE "a fault needs a solid on both sides"
    LABELS "smoke;interaction;dr")

# A solid that stiffens along the plane between its two orders. A build with MATERIAL_NODAL samples
# it inside the cells and at the points of the faces, where each side takes the material of the
# other one at its own points; also that of a cell on another rank, so that the run on four ranks
# has the bits of the one on one. (The state is one from easi, as a planar wave is set up from the
# material of one cell per rank.)
set(SEISSOL_GRADIENT
    MESH mat48
    PARAMETERS wave.par
    MATERIAL material-gradient.yaml
    STEPS 20
    SET "equations.ConfigMap='2:elastic-o4-f64'"
        "IniCondition.cICType='easi'" "IniCondition.hasTime=0"
        "IniCondition.filename='inicondition-x.yaml'"
    FILES inicondition-x.yaml
    REQUIRE configuration=elastic-o6-f64 configurations=elastic-o4-f64
    ACTIVITY "v1:1e-12"
    NO_SNAPSHOT)
seissol_add_minitest(NAME interaction-gradient ${SEISSOL_GRADIENT} LABELS "smoke;interaction")
seissol_add_minitest(NAME interaction-gradient-mpi4 ${SEISSOL_GRADIENT} RANKS 4
                     LABELS "smoke;interaction;mpi")
seissol_add_comparison(
    NAME bitwise-interaction-gradient-mpi4
    REFERENCE interaction-gradient
    CANDIDATE interaction-gradient-mpi4
    TOLERANCE 0
    LABELS "bitwise;interaction;mpi")

# The same solid is isotropic also as the stiffness tensor that an anisotropic configuration reads.
# A companion of an isotropic configuration states the flux of its faces by scalars at their points,
# in the frame of the face, one of an anisotropic configuration by the state at the face in the
# traction and the velocity there (InterfaceFlux), and so does the isotropic one towards it. With
# every cell weight-adjusted, as an anisotropic companion is anyway, the runs with one or both
# halves in the anisotropic configuration solve the same discrete problem as the one without, apart
# from rounding.
set(SEISSOL_GRADIENT_ANISOTROPIC
    PARAMETERS wave.par
    MATERIAL material-gradient.yaml
    STEPS 20
    SET "equations.weightadjustedratio=0.5" "equations.weightadjustedjumpratio=1"
        "IniCondition.cICType='easi'" "IniCondition.hasTime=0"
        "IniCondition.filename='inicondition-x.yaml'"
    FILES inicondition-x.yaml
    ACTIVITY "v1:1e-12"
    NO_SNAPSHOT
    LABELS "smoke;interaction")
foreach (variant nodal curved)
  # curved cells on a mesh of such
  set(mesh mat48)
  if (variant STREQUAL "curved")
    set(mesh mat48-bent)
  endif()
  set(solid MESH ${mesh} ${SEISSOL_GRADIENT_ANISOTROPIC}
            REQUIRE configuration=elastic-o6-f64 configurations=elastic-o6-f64-${variant}
                    configurations=anisotropic-o6-f64-${variant})
  seissol_add_minitest(NAME interaction-gradient-${variant} ${solid})
  seissol_add_minitest(NAME interaction-gradient-${variant}-anisotropic ${solid}
                       SET "equations.ConfigMap='2:anisotropic-o6-f64'")
  seissol_add_minitest(NAME interaction-gradient-${variant}-both-anisotropic ${solid}
                       SET "equations.Configuration='anisotropic-o6-f64'")
  foreach (half anisotropic both-anisotropic)
    seissol_add_comparison(
        NAME identity-interaction-gradient-${variant}-${half}
        REFERENCE interaction-gradient-${variant}
        CANDIDATE interaction-gradient-${variant}-${half}
        TOLERANCE 1e-9
        SCALE column
        LABELS "identity;interaction")
  endforeach()
endforeach()

# A solid whose moduli and quality factors change inside its cells, across the planes in which two
# walls shear it at a constant rate (see sheared.py): in each of these planes, the stress relaxes by
# the material there, and by none of the others.
seissol_add_minitest(
    NAME sheared-gradient
    MESH walls162
    PARAMETERS wave.par
    MATERIAL material-sheared.yaml
    # over the relaxation times of all three mechanisms, of which the longest one is 32 ms
    STEPS 512
    REQUIRE material-nodal=true "equations=elastic|anisotropic|viscoelastic|poroelastic"
    SET "IniCondition.cICType='easi'" "IniCondition.hasTime=0"
        "IniCondition.filename='inicondition-sheared.yaml'"
        "equations.BoundaryFileName='boundary-sheared.yaml'"
        "Output.EnergyOutput=1" "Output.EnergyOutputInterval=1.953125e-03"
    FILES inicondition-sheared.yaml boundary-sheared.yaml
    ACTIVITY "s_xy:1e5"
    NO_SNAPSHOT
    LABELS "exact;interaction")
seissol_add_case_check(
    NAME sheared-gradient
    MESH walls162
    KIND exact
    CHECK sheared
    ARGS --capabilities ${SEISSOL_VERIFICATION_DIR}/capabilities.json
         --mesh-manifest ${SEISSOL_MINIMESH_DIR}/walls162.json
         --thresholds ${CMAKE_CURRENT_SOURCE_DIR}/cases/thresholds-sheared.json
    LABELS "exact;interaction")

# A layer between two free surfaces whose moduli fall to 41 % towards them, inside its cells and with
# the square of the height, and that swings along and across itself in one of the modes it has for
# that (see graded.py); the same with every cell weight-adjusted, and with curved cells between the
# two surfaces.
foreach (cells plain weighted curved)
  set(name graded-layer)
  set(mesh plate162)
  set(entry graded-layer)
  set(requirements ${SEISSOL_WAVE_MATERIALS} material-nodal=true)
  set(weights "")
  if (cells STREQUAL "weighted")
    set(name graded-layer-weighted)
    set(weights "equations.WeightAdjustedRatio=0.5" "equations.WeightAdjustedJumpRatio=1")
  elseif (cells STREQUAL "curved")
    if (NOT CURVILINEAR)
      continue()
    endif()
    set(name graded-layer-bent)
    set(mesh plate162-bent)
    set(entry graded-layer-bent)
    set(requirements ${SEISSOL_WAVE_MATERIALS} variant=curved)
  endif()
  seissol_add_minitest(
      NAME ${name}
      MESH ${mesh}
      PARAMETERS wave.par
      MATERIAL material-graded.yaml
      # a third of the period of the motion along the layer, and two thirds of that across it
      STEPS 256
      # below the CFL limit of the curved cells of a porous solid in every order
      TIMESTEP 3.0517578125e-05
      REQUIRE ${requirements}
      SET "IniCondition.cICType='easi'" "IniCondition.hasTime=0"
          "IniCondition.filename='inicondition-graded.yaml'"
          "Output.EnergyOutput=1" "Output.EnergyOutputInterval=9.765625e-04"
          ${weights}
      FILES inicondition-graded.yaml
      ACTIVITY "v1:1e-2"
      NO_SNAPSHOT
      LABELS "exact;interaction")
  seissol_add_case_check(
      NAME ${name}
      MESH ${mesh}
      KIND exact
      CHECK graded
      ARGS --capabilities ${SEISSOL_VERIFICATION_DIR}/capabilities.json
           --mesh-manifest ${SEISSOL_MINIMESH_DIR}/${mesh}.json
           --thresholds ${CMAKE_CURRENT_SOURCE_DIR}/cases/thresholds-graded.json
           --entry ${entry}
      LABELS "exact;interaction")
endforeach()

# A fluid that seeps from one of these walls to the other, through a solid of which nothing but the
# permeability changes inside the cells. The pressure falls at the same rate everywhere, and the
# fluid is as fast at a point as the permeability there lets it be: a steady state that is linear in
# space, where the drag of every point holds the gradient of the pressure. The predictor solves its
# system in time with one drag per cell and gets what the points deviate from that in the steps of
# its fixed point, of which it does as many as the order: the velocity changes by what they leave,
# less with every order. With one permeability per cell, it would change by almost 2 %.
set(seepage_tolerance 4e-3)
if (SEISSOL_VERIFICATION_CONFIG MATCHES "-o[4-8]-")
  set(seepage_tolerance 3e-4)
endif()
seissol_add_minitest(
    NAME seepage-gradient
    MESH walls162
    PARAMETERS wave.par
    MATERIAL material-seepage.yaml
    STEPS 128
    REQUIRE material-nodal=true equations=poroelastic
    SET "IniCondition.cICType='easi'" "IniCondition.hasTime=0"
        "IniCondition.filename='inicondition-seepage.yaml'"
        "equations.BoundaryFileName='boundary-seepage.yaml'"
    FILES inicondition-seepage.yaml boundary-seepage.yaml
    ACTIVITY "v1_f:1e-6"
    NO_SNAPSHOT
    LABELS "exact;interaction")
seissol_add_case_check(
    NAME seepage-gradient
    MESH walls162
    KIND exact
    CHECK steady
    ARGS --speed 4000 --impedance 1e7 --tolerance ${seepage_tolerance}
    LABELS "exact;interaction")

# ---------------------------------------------------------------------------
# Curved cells (CURVILINEAR), on meshes that minimesh.py bends (see Spec.bend). The two steady
# states of a body in one configuration, whose two media meet along a curved surface, and the
# oscillation of a ring of two media in one, an elastic one of which holds a fluid as well; and the
# solid that stiffens along the plane between its two orders, the plane curved, on one rank and on
# four: what a cell takes of a curved face of a cell on another rank has the bits of one on its own.
# ---------------------------------------------------------------------------

set(media solid-solid)
if (SEISSOL_CAP_MATERIALS MATCHES "acoustic")
  set(media fluid-fluid)
elseif (SEISSOL_CAP_MATERIALS STREQUAL "poroelastic")
  set(media poro-open)
elseif (SEISSOL_CAP_MATERIALS STREQUAL "damage")
  # the pressure of the moving body strains two damaged solids differently, but there is one strain
  # for both of them (inicondition-moving.yaml)
  set(media solid-uniform)
endif()
seissol_add_steady(NAME ${media} MEDIA ${media} REQUIRE variant=curved)
# (a Dirichlet condition holds a damaged solid or lets it go, but does not move it)
seissol_add_steady(NAME ${media} MEDIA ${media} DIRICHLET
                   REQUIRE variant=curved "equations!=damage")
if (SEISSOL_CAP_MATERIALS STREQUAL "damage")
  seissol_add_ring(NAME solid-solid MEDIA solid-solid REQUIRE variant=curved "order>=3")
elseif (NOT SEISSOL_CAP_MATERIALS STREQUAL "poroelastic")
  seissol_add_ring(NAME ${media} MEDIA ${media} REQUIRE variant=curved "order>=3")
endif()
if (SEISSOL_CAP_MATERIALS STREQUAL "elastic")
  seissol_add_ring(NAME solid-fluid MEDIA solid-fluid REQUIRE variant=curved "order>=3")
endif()

# ---------------------------------------------------------------------------
# Patchworks (seissol_add_patchwork): runs in all configurations of the build that fuse as many
# simulations as this one, in the suite of the first of them: in both precisions, and those in double
# precision again, which leave less room for an error.
#
# The waves are those of the pairs (see seissol_add_matched_waves), in media that match, as there:
# the ones of compression and of shear through all solids of an order that holds them, also with a
# fault without a friction law between two layers, and the ones of compression through the fluids.
# A body that moves and one that turns, in media that do not match, stay as they are (see
# seissol_add_steady). Where the build has curved cells, a part of their meshes has such, next to
# straight ones: the curved cells compute in the curved companions, the straight ones in the
# configurations that their groups name. Both hold in media that vary inside the cells as well
# (material-patchwork-varying.yaml), which the nodal companions sample, next to cells of one
# material. And a state without any symmetry moves on in a periodic mesh: what the cells do with
# each other keeps its momentum and adds no energy (run_case.py balance), and has the same bits on
# several ranks.
#
# On a curved face between two orders, each side integrates its flux at points of its own, so that
# the momentum is kept up to the error of these rules only, of which the case takes a multiple. So
# is that of a cell whose material varies inside it, since such a cell applies the inverse of its
# mass matrix up to a weight, and that of damaged cells with different steps, each of which scales
# the dissipation of a face with a bound of the wave speeds in its own step.
# ---------------------------------------------------------------------------

set(double "")
set(all "")
set(host "")
foreach (name simulations IN ZIP_LISTS SEISSOL_CONFIG_NAMES SEISSOL_CONFIG_SIMULATIONS)
  if (simulations EQUAL SEISSOL_CAP_SIMULATIONS)
    list(APPEND all ${name})
    if (name MATCHES "-f64")
      list(APPEND double ${name})
    endif()
    if (NOT host AND name IN_LIST verification_configs)
      set(host ${name})
    endif()
  endif()
endforeach()
if (NOT host STREQUAL SEISSOL_VERIFICATION_CONFIG)
  set(all "")
  set(double "")
elseif (all STREQUAL double)
  set(all "")
endif()

# far below the CFL limit of the thin cells of these meshes in every order
set(SEISSOL_PATCHWORK_STEP TIMESTEP 1.52587890625e-05)
set(SEISSOL_PATCHWORK_LTS LTS)
if ("${all};${double}" MATCHES "-o[678]-")
  # With the CFL number of the cases, 0.5, the waves can grow in the thin cells of
  # order 6, depending on their neighbors; and it is beyond the orders 7 and 8 anyway,
  # which run_case.py sees to where the configuration of the suite has such an order.
  list(APPEND SEISSOL_PATCHWORK_LTS SET "Discretization.CFL=0.25")
endif()
set(SEISSOL_PATCHWORK_ENERGIES
    STEPS 128 SET "Output.EnergyOutput=1" "Output.EnergyOutputInterval=2.44140625e-04")
set(bent "")
if (CURVILINEAR)
  set(bent -bent)
endif()

foreach (members all double)
  list(LENGTH ${members} length)
  if (length LESS 2)
    continue()
  endif()
  # forty is what the files of the media have groups for
  list(SUBLIST ${members} 0 40 configs)
  set(tolerance 1e-10)
  set(steady_tolerance 1e-10)
  if (members STREQUAL "all")
    set(tolerance 1e-5)
    set(steady_tolerance 1e-4)
  endif()

  # the waves are cubic, so that a method below order 4 does not hold them
  set(solids ${configs})
  list(FILTER solids EXCLUDE REGEX "acoustic|-o[23]-")
  set(fluids ${configs})
  list(FILTER fluids INCLUDE REGEX "acoustic.*-o[4-8]-")
  set(fault ${solids})
  foreach (media solids fluids fault)
    list(LENGTH ${media} length)
    if (length LESS 2)
      continue()
    endif()
    set(preset mat324-lts)
    set(state inicondition-matched-shear.yaml)
    set(shear --shear-speed 2000 --shear-impedance 5e6)
    set(condition "")
    if (media STREQUAL "fluids")
      set(state inicondition-matched.yaml)
      set(shear "")
    elseif (media STREQUAL "fault")
      set(preset fault324-lts)
      set(condition SET ${SEISSOL_WELDED} FILES fault-welded.yaml)
    endif()
    foreach (stepping gts lts)
      set(options "")
      if (stepping STREQUAL "lts")
        # as in seissol_add_matched_waves
        set(options LTS SET "Output.ReceiverOutputInterval=9.1552734375e-05"
                            "Discretization.CFL=0.5")
      endif()
      set(name patchwork-waves-${media}-${stepping}-${members})
      seissol_add_patchwork(
          NAME ${name}
          CONFIGS ${${media}}
          MESHES ${members}-waves-${media}
          PRESET ${preset}
          MATERIAL material-patchwork-matched.yaml
          STATE ${state}
          TIMESTEP 3.0517578125e-05
          STEPS 6
          ${condition}
          ${options}
          LABELS exact ${stepping})
      seissol_add_case_check(
          NAME ${name}
          MESH ${preset}
          KIND exact
          CHECK two-waves
          ARGS --speed 4000 --impedance 1e7 ${shear} --tolerance ${tolerance}
          LABELS exact interaction patchwork ${stepping})
    endforeach()
  endforeach()

  # what turns has a velocity that is linear in space, which takes the order 3 in a curved cell, and
  # the order 5 for the strain of a damaged one (see seissol_add_steady)
  set(turning ${configs})
  list(FILTER turning EXCLUDE REGEX "-o2-|damage-o[34]-")
  set(fault ${configs})
  list(FILTER fault EXCLUDE REGEX "acoustic")
  foreach (case moving-gts moving-lts moving-fault turning)
    set(state moving)
    set(preset periodic324-lts${bent})
    set(condition "")
    set(meshes ${members})
    set(together ${configs})
    if (case STREQUAL "moving-lts")
      set(condition ${SEISSOL_PATCHWORK_LTS})
    elseif (case STREQUAL "moving-fault")
      set(preset periodic324-lts-fault-bent)
      set(condition SET ${SEISSOL_WELDED} FILES fault-welded.yaml)
      set(meshes ${members}-fault)
      set(together ${fault})
    elseif (case STREQUAL "turning")
      set(state turning)
      set(preset box324-lts-bent)
      set(meshes ${members}-turning)
      set(together ${turning})
    endif()
    list(LENGTH together length)
    if (length LESS 2 OR (preset MATCHES "-bent$" AND NOT CURVILINEAR))
      continue()
    endif()
    foreach (media uniform varying)
      set(varying "")
      if (media STREQUAL "varying")
        if (NOT SEISSOL_CAP_MATERIAL_NODAL)
          continue()
        endif()
        set(varying -varying)
      endif()
      set(name patchwork-${case}${varying}-${members})
      seissol_add_patchwork(
          NAME ${name}
          CONFIGS ${together}
          MESHES ${meshes}
          PRESET ${preset}
          MATERIAL material-patchwork${varying}.yaml
          STATE inicondition-${state}.yaml
          ${SEISSOL_PATCHWORK_STEP}
          STEPS 40
          ${condition}
          LABELS exact)
      seissol_add_case_check(
          NAME ${name}
          MESH ${preset}
          KIND exact
          CHECK steady
          ARGS --speed 4000 --impedance 1e7 --tolerance ${steady_tolerance}
          LABELS exact interaction patchwork)
    endforeach()
  endforeach()

  foreach (case gts lts bent varying lts-mpi3 bent-mpi3 varying-mpi3)
    set(preset periodic324-lts)
    set(options ${SEISSOL_PATCHWORK_LTS})
    set(varying "")
    set(bound ${tolerance})
    if (case STREQUAL "gts")
      set(options "")
    elseif (case MATCHES "^bent")
      if (NOT CURVILINEAR)
        continue()
      endif()
      set(preset periodic324-lts-bent)
      set(bound 1e-4)
    elseif (case MATCHES "^varying")
      if (NOT SEISSOL_CAP_MATERIAL_NODAL)
        continue()
      endif()
      set(preset periodic324-lts${bent})
      set(varying -varying)
      set(bound 1e-4)
    elseif (members STREQUAL "double" AND configs MATCHES "damage")
      # (the bounds of the wave speeds of a damaged cell are those of its own step)
      set(bound 1e-6)
    endif()
    if (case MATCHES "mpi3$")
      list(APPEND options RANKS 3)
    endif()
    seissol_add_patchwork(
        NAME patchwork-balance-${case}-${members}
        CONFIGS ${configs}
        MESHES ${members}
        PRESET ${preset}
        MATERIAL material-patchwork${varying}.yaml
        STATE inicondition-patchwork.yaml
        ${SEISSOL_PATCHWORK_STEP}
        ${SEISSOL_PATCHWORK_ENERGIES}
        ${options})
    if (case MATCHES "(.*)-mpi3$")
      seissol_add_comparison(
          NAME bitwise-patchwork-balance-${case}-${members}
          REFERENCE patchwork-balance-${CMAKE_MATCH_1}-${members}
          CANDIDATE patchwork-balance-${case}-${members}
          TOLERANCE 0
          LABELS bitwise interaction patchwork mpi)
    else()
      seissol_add_case_check(
          NAME patchwork-balance-${case}-${members}
          MESH ${preset}
          KIND balance
          CHECK balance
          ARGS --tolerance ${bound}
          LABELS interaction patchwork)
    endif()
  endforeach()

  # The same with a point source in every cell but the porous ones, where a force acts on the
  # velocity rather than the momentum: what the media get is the impulse of the forces, wherever in
  # a cell they act, whether it is curved, and however its material varies inside it.
  foreach (case lts bent varying lts-mpi3 varying-mpi3)
    set(preset periodic324-lts)
    set(options "")
    set(varying "")
    set(bound ${tolerance})
    if (case MATCHES "^bent")
      if (NOT CURVILINEAR)
        continue()
      endif()
      set(preset periodic324-lts-bent)
      set(bound 1e-4)
    elseif (case MATCHES "^varying")
      if (NOT SEISSOL_CAP_MATERIAL_NODAL)
        continue()
      endif()
      set(preset periodic324-lts${bent})
      set(varying -varying)
      set(bound 1e-4)
    elseif (members STREQUAL "double" AND configs MATCHES "damage")
      # (see patchwork-balance; the jumps are larger around the sources, and the more of the cells
      # are damaged, the more of these faces there are: most in a build that has nothing else in
      # double precision)
      set(bound 2e-5)
    endif()
    if (case MATCHES "mpi3$")
      list(APPEND options RANKS 3)
    endif()
    seissol_add_patchwork(
        NAME patchwork-sources-${case}-${members}
        CONFIGS ${configs}
        MESHES ${members}
        PRESET ${preset}
        MATERIAL material-patchwork${varying}.yaml
        STATE inicondition-patchwork.yaml
        ${SEISSOL_PATCHWORK_STEP}
        ${SEISSOL_PATCHWORK_ENERGIES}
        ${SEISSOL_PATCHWORK_LTS}
        SOURCES 1256
        ${options}
        LABELS source)
    if (case MATCHES "(.*)-mpi3$")
      seissol_add_comparison(
          NAME bitwise-patchwork-sources-${case}-${members}
          REFERENCE patchwork-sources-${CMAKE_MATCH_1}-${members}
          CANDIDATE patchwork-sources-${case}-${members}
          TOLERANCE 0
          LABELS bitwise interaction patchwork source mpi)
    else()
      seissol_add_case_check(
          NAME patchwork-sources-${case}-${members}
          MESH ${preset}
          KIND balance
          CHECK balance
          ARGS --tolerance ${bound}
          LABELS interaction patchwork source)
    endif()
  endforeach()

  # what the outputs hold in cells of every material, order and precision
  foreach (case outputs outputs-restart outputs-bent-mpi3)
    set(preset box324-lts)
    set(options "")
    if (case MATCHES "bent")
      if (NOT CURVILINEAR)
        continue()
      endif()
      set(preset box324-lts-bent)
    endif()
    if (case MATCHES "restart$")
      list(APPEND options RESTART 8)
    elseif (case MATCHES "mpi3$")
      list(APPEND options RANKS 3)
    endif()
    set(bound 1e-10)
    if (members STREQUAL "all")
      set(bound 1e-4)
    endif()
    seissol_add_output_check(
        NAME patchwork-${case}-${members}
        CONFIGS ${configs}
        MESHES ${members}-outputs
        PRESET ${preset}
        MATERIAL material-patchwork.yaml
        STATE inicondition-patchwork.yaml
        TOLERANCE ${bound}
        SINGLE_TOLERANCE ${bound}
        ${options}
        LABELS "interaction;patchwork")
  endforeach()

  # and what the output of a fault between them holds, all of which ruptures (see output-matfault48)
  set(porous "")
  if (fault MATCHES "poroelastic")
    set(porous "-porous")
  endif()
  # enough for the orders up to 6
  set(degree 5)
  if (fault MATCHES "-o[78]-")
    set(degree 8)
  endif()
  set(bound 1e-10)
  if (members STREQUAL "all")
    set(bound 1e-4)
  elseif (fault MATCHES "damage")
    # (the traction of a damaged cell has an expansion in time of its own over a step, which meets
    # that of the unknowns at its start up to the error of the expansion)
    set(bound 1e-6)
  endif()
  list(LENGTH fault length)
  foreach (case "" -restart -bent-mpi3 -varying-mpi3)
    if (length LESS 2)
      break()
    endif()
    set(preset fault324-lts)
    set(options "")
    set(varying "")
    if (case STREQUAL "-varying-mpi3")
      if (NOT SEISSOL_CAP_MATERIAL_NODAL)
        continue()
      endif()
      set(varying -varying)
    endif()
    if (case MATCHES "mpi3$")
      list(APPEND options RANKS 3)
      if (CURVILINEAR)
        set(preset periodic324-lts-fault-bent)
      elseif (case MATCHES "bent")
        continue()
      endif()
    elseif (case MATCHES "restart$")
      list(APPEND options RESTART 16)
    endif()
    set(name patchwork-fault-outputs${case}-${members})
    seissol_add_patchwork(
        NAME ${name}
        CONFIGS ${fault}
        MESHES ${members}-fault
        PRESET ${preset}
        MATERIAL material-patchwork${varying}.yaml
        STATE inicondition-patchwork.yaml
        ${SEISSOL_PATCHWORK_STEP}
        STEPS 32
        ${options}
        PARAMETERS rupture.par
        FILES fault-lsw${porous}.yaml
        OUTPUT_POINTS ${degree}
        SET "Output.RFileName='receiver.dat'"
            "DynamicRupture.ModelFileName='fault-lsw${porous}.yaml'"
            "DynamicRupture.t_0=2.44140625e-04"
            "DynamicRupture.OutputPointType=5"
            "Elementwise.vtkorder=${degree}"
            "Elementwise.printtimeinterval_sec=1.220703125e-04"
            "Elementwise.OutputMask='1 1 1 1 1 1 1 1 1 1 1 0'"
            "Pickpoint.OutputMask='1 1 1 1 1 1 1 1 1 1 1 0'"
        ACTIVITY "SRs|SRd:1e-3"
        LABELS dr)
    seissol_add_case_check(
        NAME ${name}
        MESH ${preset}
        KIND outputs
        CHECK fault-outputs
        ARGS --tolerance-double ${bound} --tolerance-single ${bound} --tolerance-method 0.1
             --tolerance-weak-start 0.02
        LABELS interaction patchwork dr)
  endforeach()
endforeach()

# Every configuration by itself, in its two media: the balances hold whatever the faces between them
# are, among them those of the porous solids with a skin. And a configuration and its companions in
# one run: on straight cells, each of one material, the companions compute what the configuration
# does. So the run is the one in which all cells are in the configuration itself, up to rounding.
set(family ${SEISSOL_VERIFICATION_CONFIG})
foreach (variant nodal curved)
  if (${SEISSOL_VERIFICATION_CONFIG}-${variant} IN_LIST SEISSOL_CONFIG_NAMES)
    list(APPEND family ${SEISSOL_VERIFICATION_CONFIG}-${variant})
  endif()
endforeach()
set(tolerance 1e-9)
set(balance_tolerance 1e-10)
if (SEISSOL_VERIFICATION_CONFIG MATCHES "-f32")
  set(tolerance 1e-4)
  set(balance_tolerance 1e-5)
endif()
set(runs alone)
list(LENGTH family length)
if (length GREATER 1)
  list(APPEND runs companions)
endif()
foreach (cells IN LISTS runs)
  set(options "")
  if (cells STREQUAL "alone")
    set(options ALL_IN ${SEISSOL_VERIFICATION_CONFIG})
  endif()
  seissol_add_patchwork(
      NAME patchwork-${cells}
      CONFIGS ${family}
      MESHES companions
      PRESET periodic324-lts
      MATERIAL material-patchwork.yaml
      STATE inicondition-patchwork.yaml
      ${SEISSOL_PATCHWORK_STEP}
      ${SEISSOL_PATCHWORK_ENERGIES}
      ${options})
  seissol_add_case_check(
      NAME patchwork-${cells}
      MESH periodic324-lts
      KIND balance
      CHECK balance
      ARGS --tolerance ${balance_tolerance}
      LABELS interaction patchwork)
endforeach()
if (length GREATER 1)
  seissol_add_comparison(
      NAME identity-patchwork-companions
      REFERENCE patchwork-alone
      CANDIDATE patchwork-companions
      TOLERANCE ${tolerance}
      SCALE vector
      LABELS identity interaction patchwork)
endif()

# ---------------------------------------------------------------------------
# The outer faces that take a state from outside, in the companions as in the configurations: one
# that is an affine function of the state inside (Dirichlet), and the surface of a fluid with
# gravity, whose other faces are rigid walls. The one of an ocean on a sphere is curved, and gravity
# acts along its normal, to the center: the ocean oscillates freely between its walls, and SeisSol
# has the exact solution to hold the cells against at the end of the run (Ocean_sphere), as
# run_case.py ocean does for the receivers and the energies all along. The conditions concern the
# cells of a rank alone, so that the run on four ranks has the bits of the one on one.
# ---------------------------------------------------------------------------

seissol_add_with_companions(
    NAME dirichlet-box48
    MESH box48-dirichlet
    PARAMETERS wave.par
    STEPS 20
    SET "equations.BoundaryFileName='boundary-mirror.yaml'"
    FILES boundary-mirror.yaml
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    NO_SNAPSHOT
    ACTIVITY "v1:1e-12"
    LABELS smoke)

# A plane of symmetry as a boundary: a box (half48) by itself, and with its mirror image behind that
# plane (mirrored96), both from a state with this symmetry. The cells of the box and those of the
# image compute at points that are images of each other, so that the box by itself does what it does
# as one half of the whole, also where its cells are curved, and where the motion damages the solid.
# Then the same with the other symmetry, in which the image has the opposite state. The first holds
# the solid along the normal of the plane, and the second in the plane. (An anisotropic material of
# the suite has neither symmetry.)
set(symmetric_medium solid)
set(symmetric_fluxes godunov)
set(antisymmetric_fluxes godunov)
set(symmetric_settings ACTIVITY "v1|v2:1e-2")
set(antisymmetric_settings ACTIVITY "v1|v2:1e-2")
if (SEISSOL_CAP_MATERIALS MATCHES "acoustic")
  set(symmetric_medium fluid)
elseif (SEISSOL_CAP_MATERIALS STREQUAL "poroelastic")
  set(symmetric_medium poro)
elseif (SEISSOL_CAP_MATERIALS STREQUAL "damage")
  set(symmetric_medium damage)
  # A damaged cell takes the flux of the run at its boundaries as well. (Rusanov's damps the jump of
  # the strain in the plane of the face, too. The opposite image has that strain the other way
  # round, but not the state behind the face, whose condition does not concern it.)
  list(APPEND symmetric_fluxes rusanov)
  # The damage, which starts at 0.1, grows; but it has only the first symmetry, so that the solid
  # stays whole with the other.
  set(symmetric_settings MATERIAL material-damage-rupture.yaml ACTIVITY "v1|v2:1e-2" "alpha:0.2")
  list(APPEND antisymmetric_settings MATERIAL material-matched-solid-solid.yaml)
endif()
foreach (symmetry symmetric antisymmetric)
  foreach (shape "" -bent)
    set(variant "")
    if (shape)
      set(variant "variant=curved")
    endif()
    foreach (flux ${${symmetry}_fluxes})
      set(suffix "${shape}")
      if (flux STREQUAL "rusanov")
        string(APPEND suffix -rusanov)
      endif()
      set(symmetric
          PARAMETERS wave.par
          ${${symmetry}_settings}
          FILES inicondition-${symmetry}.yaml receiver-symmetric.dat
          STEPS 20
          SET "IniCondition.cICType='easi'" "IniCondition.hasTime=0"
              "IniCondition.filename='inicondition-${symmetry}.yaml'"
              "Output.RFileName='receiver-symmetric.dat'" "equations.numflux='${flux}'"
          REQUIRE "equations!=anisotropic" ${variant}
          NO_SNAPSHOT
          LABELS smoke)
      set(condition boundary-${symmetry}-${symmetric_medium}.yaml)
      seissol_add_minitest(NAME ${symmetry}${suffix}-whole MESH mirrored96${shape} ${symmetric})
      seissol_add_minitest(
          NAME ${symmetry}${suffix}-half
          MESH half48${shape}
          ${symmetric}
          SET "equations.BoundaryFileName='${condition}'"
          FILES ${condition})
      seissol_add_comparison(
          NAME identity-${symmetry}${suffix}
          REFERENCE ${symmetry}${suffix}-whole
          CANDIDATE ${symmetry}${suffix}-half
          TOLERANCE 1e-9
          SINGLE_TOLERANCE 1e-4
          SCALE vector
          LABELS identity)
    endforeach()
  endforeach()
endforeach()

set(SEISSOL_GRAVITY
    PARAMETERS wave.par
    MATERIAL material-ocean-layer.yaml
    # so strong that the surface moves as fast as sound crosses the depth of the fluid
    SET "equations.GravitationalAcceleration=1.0e6"
        "equations.BoundaryFileName='boundary-rigid.yaml'"
        "Output.RFileName='receiver-ocean-layer.dat'"
    FILES boundary-rigid.yaml receiver-ocean-layer.dat
    NO_SNAPSHOT
    ACTIVITY "v1:1e-12")
seissol_add_with_companions(
    NAME gravity-layer192
    MESH layer192
    ${SEISSOL_GRAVITY}
    STEPS 64
    REQUIRE "equations=elastic|viscoelastic|acoustic|viscoacoustic"
    LABELS "smoke;fsg")

set(SEISSOL_OCEAN
    MESH layer192-sphere
    ${SEISSOL_GRAVITY}
    # two fifths of a period; the smallest cells need half the usual step
    STEPS 512
    TIMESTEP 3.0517578125e-05
    REQUIRE variant=curved "equations=elastic|acoustic"
    SET "IniCondition.cICType='Ocean_sphere'"
        "IniCondition.origin=0.0 0.0 -95.49296585513721"
        "IniCondition.radius=95.49296585513721"
        "IniCondition.width=40.0"
        "IniCondition.magnitude=1.0e6"
        "Output.EnergyOutput=1"
        "Output.EnergyOutputInterval=1.953125e-03")
seissol_add_minitest(NAME ocean-sphere ${SEISSOL_OCEAN} LABELS "exact;curved;fsg")
seissol_add_oscillation_check(ocean ocean-sphere layer192-sphere "exact;curved;fsg")
seissol_add_minitest(NAME ocean-sphere-mpi4 ${SEISSOL_OCEAN} RANKS 4 LABELS "curved;fsg;mpi")
seissol_add_comparison(
    NAME bitwise-ocean-sphere-mpi4
    REFERENCE ocean-sphere
    CANDIDATE ocean-sphere-mpi4
    TOLERANCE 0
    LABELS "bitwise;curved;mpi")

set(SEISSOL_GRADIENT_BENT ${SEISSOL_GRADIENT}
    MESH mat48-bent
    REQUIRE configurations=elastic-o6-f64-curved configurations=elastic-o4-f64-curved)
seissol_add_minitest(NAME interaction-bent-gradient ${SEISSOL_GRADIENT_BENT}
                     LABELS "smoke;interaction;curved")
seissol_add_minitest(NAME interaction-bent-gradient-mpi4 ${SEISSOL_GRADIENT_BENT} RANKS 4
                     LABELS "smoke;interaction;curved;mpi")
seissol_add_comparison(
    NAME bitwise-interaction-bent-gradient-mpi4
    REFERENCE interaction-bent-gradient
    CANDIDATE interaction-bent-gradient-mpi4
    TOLERANCE 0
    LABELS "bitwise;interaction;curved;mpi")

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

# On a GPU, these laws may solve the time points of a step at once, instead of one after the other:
# the same equations, to the tolerance of the solve: by up to 1.2e-8 in double precision, 8e-5 in
# single, at the orders 4 to 8. The host always takes the latter. The slip along the dip stays four
# orders of magnitude below the one along the strike, whose rounding it takes, hence the scale.
foreach (law aging:3 slip:4 svw:7 fvw:103)
  string(REPLACE ":" ";" law ${law})
  list(GET law 0 name)
  list(GET law 1 number)
  set(fault fault-rs.yaml)
  set(parameters ${SEISSOL_RS})
  if (name STREQUAL "svw")
    set(fault fault-rs-svw.yaml)
  elseif (name STREQUAL "fvw")
    set(fault fault-rs-fvw.yaml)
    set(parameters ${SEISSOL_RS_FVW})
  endif()
  seissol_add_rupture(NAME rupture-rs-${name}-coupled FL ${number} FAULT ${fault}
                      SET ${parameters} "DynamicRupture.rstimesolve='coupled'"
                      NO_SNAPSHOT REQUIRE device-backend!=none)
  seissol_add_comparison(
      NAME identity-rupture-rs-${name}-coupled
      REFERENCE rupture-rs-${name}
      CANDIDATE rupture-rs-${name}-coupled
      TOLERANCE 1e-6
      SINGLE_TOLERANCE 1e-3
      SCALE vector
      LABELS "identity;dr")
endforeach()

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

# the parameters alone tell that a file is missing, long before the output opens it
seissol_add_rupture(NAME reject-rupture-receivers-file FL 16 FAULT fault-lsw.yaml
                    SET "Pickpoint.PPFileName=''"
                    EXPECT_FAILURE "no file of its receivers was given")

# thermal pressurization has no effect on slip weakening, which may not pass unnoticed
seissol_add_rupture(NAME rupture-lsw-tp FL 16 FAULT fault-lsw.yaml
                    SET ${SEISSOL_TP}
                    EXPECT_FAILURE "needs a rate-and-state friction law")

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
                    LABELS mpi)
seissol_add_comparison(
    NAME bitwise-rupture-lsw-mpi4
    REFERENCE rupture-lsw
    CANDIDATE rupture-lsw-mpi4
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

# The output of the whole fault, as nodal values, against on-fault receivers at all inner nodes of
# it: what both record while a fault ruptures under a state without any symmetry. From one run, from
# one that went on from a checkpoint, and on curved cells and three ranks.
set(porous "")
if (SEISSOL_VERIFICATION_CONFIG MATCHES "^poroelastic")
  set(porous "-porous")
endif()
foreach (run "" -restart -bent-mpi3)
  set(name output-matfault48${run})
  set(mesh matfault48)
  set(options STEPS 32)
  if (run STREQUAL "-restart")
    list(APPEND options RESTART 16)
  elseif (run STREQUAL "-bent-mpi3")
    if (NOT CURVILINEAR)
      continue()
    endif()
    set(mesh matfault48-bent)
    # (the step that the orders 7 and 8 take there)
    set(options STEPS 64 TIMESTEP 3.0517578125e-05 RANKS 3)
  endif()
  seissol_add_minitest(
      NAME ${name}
      MESH ${mesh}
      ${options}
      PARAMETERS rupture.par
      FILES fault-lsw${porous}.yaml inicondition-patchwork.yaml
      OUTPUT_POINTS 8
      REQUIRE "equations=elastic|anisotropic|viscoelastic|poroelastic|damage"
      SET "DynamicRupture.ModelFileName='fault-lsw${porous}.yaml'"
          "DynamicRupture.OutputPointType=5"
          "IniCondition.cICType='easi'" "IniCondition.hasTime=0"
          "IniCondition.filename='inicondition-patchwork.yaml'"
          "Elementwise.vtkorder=8"
          "Elementwise.printtimeinterval_sec=4.8828125e-04"
          "Elementwise.OutputMask='1 1 1 1 1 1 1 1 1 1 1 0'"
          "Pickpoint.OutputMask='1 1 1 1 1 1 1 1 1 1 1 0'"
      NO_SNAPSHOT
      ACTIVITY "SRs|SRd:1e-3"
      LABELS "smoke;output;dr")
  seissol_add_case_check(
      NAME ${name}
      MESH ${mesh}
      KIND outputs
      CHECK fault-outputs
      ARGS --tolerance-double 1e-11 --tolerance-single 1e-4 --tolerance-method 0.1
           --tolerance-weak-start 0.03
      LABELS "output;dr")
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
# Above a curved boundary, the cells of the layer are as curved as its faces are. A body that turns
# without any stress (see seissol_add_steady) stays as it is there, until something of the outer end
# of the layer gets to it: that comes one cell farther with each step.
set(steady_tolerance 1e-10)
if (SEISSOL_VERIFICATION_CONFIG MATCHES "f32")
  set(steady_tolerance 1e-4)
endif()
seissol_add_minitest(
    NAME turning-layer
    MESH surface96-bent
    PARAMETERS wave.par
    FILES inicondition-turning.yaml
    STEPS 8
    TIMESTEP 3.814697265625e-06
    REQUIRE variant=curved "order>=3" ${SEISSOL_WAVE_MATERIALS}
    SET "IniCondition.cICType='easi'" "IniCondition.hasTime=0"
        "IniCondition.filename='inicondition-turning.yaml'"
        "AbsorbingLayer.Thickness=40" "AbsorbingLayer.Cells=10" "AbsorbingLayer.Strength=0"
    NO_SNAPSHOT
    ACTIVITY "v1:1e-2"
    EXPECT_SUMMARY "mesh.cells.sum=2016"
    LABELS "exact;curved;sponge")
seissol_add_case_check(
    NAME turning-layer
    MESH surface96-bent
    KIND exact
    CHECK steady
    ARGS --speed 4000 --impedance 1e7 --tolerance ${steady_tolerance}
    LABELS exact curved sponge)
foreach (ranks 1 4)
  seissol_add_minitest(
      NAME layer-bent-mpi${ranks}
      MESH surface96-bent
      ${SEISSOL_LAYER_WAVE}
      REQUIRE variant=curved ${SEISSOL_WAVE_MATERIALS}
      TIMESTEP 1.52587890625e-05
      RANKS ${ranks}
      SET "AbsorbingLayer.Thickness=50")
endforeach()
seissol_add_comparison(
    NAME bitwise-layer-bent
    REFERENCE layer-bent-mpi1
    CANDIDATE layer-bent-mpi4
    TOLERANCE 0
    LABELS "bitwise;curved;sponge;mpi")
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

# A companion of a configuration (MATERIAL_NODAL, CURVILINEAR) holds its cells
# and faces as the configuration does, and a checkpoint has them among those of
# that one: here of a fault that crosses from the one to the other (see
# minimesh.py, fault1d-across), continued on two ranks.
foreach (variant nodal curved)
  set(name rupture-rs-fvw-tp-across-${variant})
  set(across FL 103 FAULT fault-rs-fvw-tp.yaml MESH fault1d-across NO_SNAPSHOT
      REQUIRE configurations=${SEISSOL_VERIFICATION_CONFIG}-${variant}
      SET ${SEISSOL_RS_FVW} ${SEISSOL_TP}
          "equations.ConfigMap='2:${SEISSOL_VERIFICATION_CONFIG}-${variant}'")
  seissol_add_rupture(NAME ${name} ${across} LABELS restart)
  seissol_add_rupture(NAME ${name}-restart ${across} RANKS 2 RESTART 32 LABELS restart)
  seissol_add_comparison(
      NAME bitwise-${name}-restart
      REFERENCE ${name}
      CANDIDATE ${name}-restart
      TOLERANCE 0
      RESTARTED 0.5
      LABELS "bitwise;restart;dr")
endforeach()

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
# heat and fluid diffuse alike, where the decoupling of the two after Noda & Lapusta (2010) divides
# by zero
seissol_add_fault1d(NAME fault1d-rs-fvw-tp-equal-diffusivities FL 103
                    FAULT fault1d-rs-fvw-tp.yaml STEPS 2048
                    SET ${SEISSOL_RS_FVW} ${SEISSOL_TP}
                        "DynamicRupture.tp_thermalDiffusivity=4.0e-4"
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
# FL=6 on the mesh of one medium: the strength follows the normal stress that the slip changes
seissol_add_fault1d(NAME fault1d-anisotropic-lsw-regularized FL 6
                    FAULT fault1d-lsw-oblique.yaml
                    MATERIAL material-fault1d-anisotropic.yaml REQUIRE equations=anisotropic
                    SET "DynamicRupture.pc_vstar=0.1" "DynamicRupture.pc_prakashLength=0.1"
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

# The cells about the fault curved, which stays a plane (see minimesh.py, fault1d-bent): its faces
# are curved within the plane only, so that the exact solution holds, which curved cells hold less
# well than straight ones.
seissol_add_fault1d(NAME fault1d-lsw-bent FL 16 FAULT fault1d-lsw.yaml MESH fault1d-bent
                    REQUIRE variant=curved "equations=elastic|anisotropic"
                    SET ${SEISSOL_FAULT1D_ELEMENTWISE} ${SEISSOL_FAULT1D_ELEMENTWISE_MASK}
                    LABELS "convergence;curved")

# A closed fault along the face between the layers of ring432, which slips along itself (see
# ringfault.py): around the ring and along its axis at once, as it is told to, as it weakens with
# its slip, and under rate and state. Such a slip leaves the normal stress of the fault alone, for
# which the points of a curved face have frames of their own: on plane faces, each slips into its
# neighbor. The waves cross the layers seven times, and the reference point lies on the axis, on the
# inner side of every face. The slip rate of the imposed slip is the one the law has: what comes out
# of the tractions has their errors.
foreach (law imposed:34 lsw:16 rs-fvw:103)
  string(REPLACE ":" ";" law ${law})
  list(GET law 0 name)
  list(GET law 1 number)
  if (number EQUAL 34)
    set(parameters "DynamicRupture.SlipRateOutputType=0")
  elseif (number EQUAL 16)
    set(parameters "DynamicRupture.t_0=2.0e-02")
  else()
    set(parameters ${SEISSOL_RS_FVW} "DynamicRupture.t_0=2.4e-02")
  endif()
  seissol_add_fault1d(NAME ring-slip-${name} FL ${number} FAULT ring-slip-${name}.yaml
                      MESH ring432-fault-upright MATERIAL material-ring-slip.yaml
                      STEPS 768 TIMESTEP 6.103515625e-05
                      REQUIRE variant=curved "order>=3"
                              "equations=elastic|anisotropic|viscoelastic|damage"
                      FILES faultreceiver-ring.dat receiver-ring.dat
                      SET ${parameters} "DynamicRupture.XRef=0.0"
                          ${SEISSOL_FAULT1D_ELEMENTWISE} ${SEISSOL_FAULT1D_ELEMENTWISE_MASK}
                          "Pickpoint.PPFileName='faultreceiver-ring.dat'"
                          "Output.RFileName='receiver-ring.dat'"
                      LABELS curved)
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

# A fault along the boundary of two configurations, for the solids of the pairs of the interaction
# cases: its faces compute in one of the two (dr::faultConfig), into which and out of which they
# convert the side in the other one. The exact solution takes the radiation damping of either
# medium, elastic, anelastic or porous, and both sides are compared with it: the receivers of the
# volume lie in both halves, and the fault receivers and the energies hold values of both. With
# curved cells, the fault stays a plane, as the exact solution asks for.
#
# On the eight faces of matfault48, a rupture on four ranks has the bits of the one on one, although
# a rank has the material and the traces of the side of another one from there, and so has one that
# goes on from a checkpoint, on two ranks (see rupture-lsw-restart); and one whose plus sides are
# those of the far half is the same but for the frame its outputs are in.
foreach (pair ${SEISSOL_INTERACTION_PAIRS})
  string(REPLACE ":" ";" pair ${pair})
  list(GET pair 0 near)
  list(GET pair 1 far)
  list(GET pair 2 media)
  if (NOT near STREQUAL SEISSOL_VERIFICATION_CONFIG
      OR NOT media MATCHES "^solid-(solid|uniform|poro)$")
    continue()
  endif()
  set(material material-interaction-solid-solid.yaml)
  set(porous "")
  if (media STREQUAL "solid-poro")
    set(material material-fault1d-solid-porous.yaml)
    set(porous -porous)
  endif()
  # the outflow planes reflect part of what a medium sends out that relaxes
  set(mesh fault1d-bimaterial)
  if ("${near}:${far}" MATCHES "viscoelastic|poroelastic")
    set(mesh fault1d-long-bimaterial)
  endif()
  set(between FL 16 FAULT fault1d-lsw${porous}.yaml MATERIAL ${material}
      REQUIRE configuration=${near} configurations=${far}
      SET "equations.ConfigMap='2:${far}'"
          "equations.FreqCentral=60.0" "equations.FreqRatio=100.0"
          ${SEISSOL_FAULT1D_ELEMENTWISE} ${SEISSOL_FAULT1D_ELEMENTWISE_MASK})
  seissol_add_fault1d(NAME fault1d-lsw-between-${near}-${far} ${between} MESH ${mesh}
                      LABELS "convergence;interaction")
  # In orders 7 and 8, the cells of the bent meshes demand half the time step. On the long one, such a
  # run takes the better part of an hour.
  set(steps "")
  if ("${near}-:${far}-" MATCHES "-o[78]-")
    set(steps TIMESTEP 3.0517578125e-05 STEPS 3072)
  endif()
  if (NOT steps OR NOT mesh MATCHES "long")
    seissol_add_fault1d(NAME fault1d-lsw-between-${near}-${far}-bent ${between} MESH ${mesh}-bent
                        ${steps}
                        REQUIRE configurations=${near}-curved configurations=${far}-curved
                        LABELS "convergence;interaction;curved")
  endif()

  set(between
      MESH matfault48
      PARAMETERS rupture.par
      MATERIAL ${material}
      FILES fault1d-lsw${porous}.yaml faultreceiver.dat
      STEPS 64
      REQUIRE configuration=${near} configurations=${far}
      SET "DynamicRupture.FL=16" "DynamicRupture.ModelFileName='fault1d-lsw${porous}.yaml'"
          "equations.ConfigMap='2:${far}'" "equations.FreqCentral=60.0" "equations.FreqRatio=100.0"
      NO_SNAPSHOT
      ACTIVITY "SRs|SRd:1e-6")
  set(name rupture-lsw-between-${near}-${far})
  seissol_add_minitest(NAME ${name} ${between} LABELS "dr;interaction")
  seissol_add_minitest(NAME ${name}-mpi4 ${between} RANKS 4 LABELS "dr;interaction;mpi")
  seissol_add_comparison(
      NAME bitwise-${name}-mpi4
      REFERENCE ${name}
      CANDIDATE ${name}-mpi4
      TOLERANCE 0
      LABELS "bitwise;mpi;dr;interaction")
  seissol_add_minitest(NAME ${name}-restart ${between} RANKS 2 RESTART 32
                       LABELS "dr;interaction;restart")
  seissol_add_comparison(
      NAME bitwise-${name}-restart
      REFERENCE ${name}
      CANDIDATE ${name}-restart
      TOLERANCE 0
      RESTARTED 0.5
      LABELS "bitwise;restart;dr;interaction")
  # (the points of Stroud's rule move with the numbering of a face, see fault48-relabel)
  seissol_add_minitest(NAME ${name}-mirror ${between} SET ${SEISSOL_MIRRORED}
                       REQUIRE dr-quad-rule=dunavant
                       LABELS "dr;interaction;mirror")
  set(tolerance ${SEISSOL_RUPTURE_ROUNDING_lsw})
  if (near MATCHES "-f32" OR far MATCHES "-f32")
    set(tolerance ${SEISSOL_RUPTURE_ROUNDING_SINGLE_lsw})
  endif()
  seissol_add_comparison(
      NAME identity-${name}-mirror
      REFERENCE ${name}
      CANDIDATE ${name}-mirror
      TOLERANCE ${tolerance}
      # (the slip across the direction of the rupture is a ten thousandth of the one along it)
      SCALE vector
      NEGATE ${SEISSOL_TURNED_COLUMNS}
      LABELS "identity;dr;interaction;mirror")
endforeach()

# An anisotropic solid with tilted axes on one side of the fault and a porous one on the other. The
# slip changes the normal stress there, and the pore pressure along with it, which takes up more than
# a sixth of the change; the friction acts on the sum of the two. Two P waves and two shear waves
# leave the fault into the porous solid, all without dispersion, as the pore fluid has no viscosity
# here.
set(tilted FL 16 FAULT fault1d-lsw-oblique-porous.yaml MATERIAL material-fault1d-tilted-porous.yaml
    REQUIRE configuration=anisotropic-o6-f64 configurations=poroelastic-o5-f64
    SET "equations.ConfigMap='2:poroelastic-o5-f64'"
        ${SEISSOL_FAULT1D_ELEMENTWISE} ${SEISSOL_FAULT1D_ELEMENTWISE_MASK})
seissol_add_fault1d(NAME fault1d-lsw-tilted-porous ${tilted} MESH fault1d-bimaterial
                    LABELS "convergence;interaction")
seissol_add_fault1d(NAME fault1d-lsw-tilted-porous-bent ${tilted} MESH fault1d-bimaterial-bent
                    REQUIRE configurations=anisotropic-o6-f64-curved
                            configurations=poroelastic-o5-f64-curved
                    LABELS "convergence;interaction;curved")

# A rupture along the plane between the halves of a solid that stiffens along it (see
# material-gradient.yaml), in cells that sample their material (MATERIAL_NODAL) and in curved ones
# (CURVILINEAR), along a curved fault there: every point of the fault takes the impedances of both
# solids at that point. As the stiffness tensor that an anisotropic configuration reads, the solid is
# the same one, so that a fault between an elastic and an anisotropic half breaks as one within the
# elastic solid, apart from rounding (with every cell weight-adjusted, see interaction-gradient-*).
# With the far half in another order, a plane fault has the same bits on four ranks as on one. A bent
# one only agrees up to rounding: its points and normals come from the cell in front of the fault or,
# on a rank without that cell, from the one behind it.
foreach (variant nodal curved)
  set(mesh matfault48)
  if (variant STREQUAL "curved")
    set(mesh matfault48-bent)
  endif()
  set(gradient
      MESH ${mesh}
      PARAMETERS rupture.par
      MATERIAL material-gradient.yaml
      FILES fault-lsw.yaml faultreceiver.dat
      STEPS 64
      REQUIRE configuration=elastic-o6-f64 configurations=elastic-o6-f64-${variant}
      SET "DynamicRupture.FL=16" "DynamicRupture.ModelFileName='fault-lsw.yaml'"
          "equations.weightadjustedratio=0.5" "equations.weightadjustedjumpratio=1"
      NO_SNAPSHOT
      ACTIVITY "SRs|SRd:1e-6")
  set(name rupture-gradient-${variant})
  seissol_add_minitest(NAME ${name} ${gradient} LABELS "dr;interaction")
  seissol_add_minitest(NAME ${name}-anisotropic ${gradient}
                       REQUIRE configurations=anisotropic-o6-f64-${variant}
                       SET "equations.ConfigMap='2:anisotropic-o6-f64'"
                       LABELS "dr;interaction")
  seissol_add_comparison(
      NAME identity-${name}-anisotropic
      REFERENCE ${name}
      CANDIDATE ${name}-anisotropic
      TOLERANCE 1e-9
      SCALE column
      LABELS "identity;dr;interaction")
  set(orders REQUIRE configurations=elastic-o4-f64-${variant}
             SET "equations.ConfigMap='2:elastic-o4-f64'")
  seissol_add_minitest(NAME ${name}-orders ${gradient} ${orders} LABELS "dr;interaction")
  seissol_add_minitest(NAME ${name}-orders-mpi4 ${gradient} ${orders} RANKS 4
                       LABELS "dr;interaction;mpi")
  if (variant STREQUAL "curved")
    seissol_add_comparison(
        NAME identity-${name}-orders-mpi4
        REFERENCE ${name}-orders
        CANDIDATE ${name}-orders-mpi4
        TOLERANCE 1e-9
        SCALE column
        LABELS "identity;mpi;dr;interaction")
  else()
    seissol_add_comparison(
        NAME bitwise-${name}-orders-mpi4
        REFERENCE ${name}-orders
        CANDIDATE ${name}-orders-mpi4
        TOLERANCE 0
        LABELS "bitwise;mpi;dr;interaction")
  endif()
endforeach()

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
foreach (name bimaterial tpapprox healing)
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

# The same planar wave in the same cells, but without another one behind the outer faces: they take
# the solution itself there, at the points of the face and over the step (the analytical boundary
# condition). A straight face takes its interpolant at the nodes of the face, which is coarser than
# the trace of a periodic neighbor: thresholds of its own.
seissol_add_with_companions(
    NAME convergence-box162-analytical
    APPROXIMATE curved
    MESH box162-analytical
    PARAMETERS wave.par
    STEPS 256
    THRESHOLDS thresholds-analytical.json
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    NO_SNAPSHOT
    ACTIVITY "v1:1e-12"
    LABELS convergence)

# The same planar wave on curved cells (see Spec.bend in minimesh.py), which hold it less well than
# straight ones of their size do: thresholds of its own.
seissol_add_minitest(
    NAME convergence-periodic162-bent
    MESH periodic162-bent
    PARAMETERS wave.par
    STEPS 256
    THRESHOLDS thresholds-bent.json
    REQUIRE variant=curved ${SEISSOL_WAVE_MATERIALS}
    NO_SNAPSHOT
    ACTIVITY "v1:1e-12"
    LABELS "convergence;curved")

seissol_add_minitest(
    NAME convergence-box162-analytical-bent
    MESH box162-analytical-bent
    PARAMETERS wave.par
    STEPS 256
    THRESHOLDS thresholds-bent.json
    REQUIRE variant=curved ${SEISSOL_WAVE_MATERIALS}
    NO_SNAPSHOT
    ACTIVITY "v1:1e-12"
    LABELS "convergence;curved")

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

# The stress- and damage-induced anisotropy of Niu, Gabriel, Wolf, Ulrich,
# Lyakhovsky and Igel (2025, JGR 130, e2025JB031378, Section 3.3): a damaged solid
# (damage 0.5, which does not grow) pre-strained by a uniaxial extension along the
# direction at the angle of each case from x in the plane z = 0, through which a
# plane wave of small amplitude along x splits into the qP, qS and S waves of the
# tangent of its stress there, of speeds that depend on that angle (see
# seissol_add_damage_wave).
foreach (angle 0 30 60 90)
  seissol_add_damage_wave(
      NAME damage-anisotropy-${angle}
      MATERIAL material-damage-prestrain-${angle}.yaml
      LABELS "smoke")
endforeach()

# The same wave through the solid of damage-anisotropy-30 with moduli that vary along x by up to a
# quarter inside a cell, pre-stressed so that it is in equilibrium (material-damage-varying.yaml),
# which scatters the wave: held against a column of the solid along x (damagewave.VaryingColumn).
# Only where the material varies inside a cell (the companion of MATERIAL_NODAL, or one with curved
# cells): with one material per cell, the pre-stress jumps from cell to cell and drives waves far
# larger than the one of the case. The stiffer parts of the solid lower the time step of order 6 to
# 60 us, below the 61 of the other cases, so this one takes 2048 steps of half of that to the same
# time.
seissol_add_damage_wave(
    NAME damage-varying
    MATERIAL material-damage-varying.yaml
    STEPS 2048
    TIMESTEP 3.0517578125e-05
    REFERENCE column
    REQUIRE "variant=nodal|curved"
    LABELS "smoke")

# The wave of damage-anisotropy-30 through the same box of curved cells (periodic324-bent, every
# node moved by up to 3 of its 100, the faces of the box with them), in the companion whose cells
# may be curved: their metric varies inside them, and their faces turn along them. Curved, the
# cells are thinner where they are thinnest, which lowers the time step of order 6 to 51 us; so the
# case takes steps of half the 61 of the other cases, over half of their time.
seissol_add_damage_wave(
    NAME damage-anisotropy-30-curved
    MATERIAL material-damage-prestrain-30.yaml
    MESH periodic324-bent
    STEPS 1024
    TIMESTEP 3.0517578125e-05
    REQUIRE "variant=curved"
    LABELS "smoke")

# The waves of matched-* (see seissol_add_matched_waves) through the damaged solid in its elastic
# limit, a damage of zero that does not grow, where the stress is linear in the strain, on both
# sides of the plane; with another medium on one of them, they are among the interaction cases. A
# damaged cell transports its stress in an expansion of its own, in Legendre polynomials over the
# step (see docs/damage.rst), of which a cell with smaller steps takes its part.
foreach (config damage-o4-f64 damage-o6-f64 damage-o6-f32)
  seissol_add_matched_waves(NEAR ${config} FAR ${config} MEDIA solid-solid)
endforeach()

# The waves of point sources, a force and a moment in every cell, in the damaged solid in its elastic
# limit and in the elastic one of its undamaged moduli. The damaged solid keeps its strain, which a
# moment enters as the strain that goes with it there (see docs/damage.rst): so both have the same
# velocities.
if (SEISSOL_CAP_MATERIALS STREQUAL "damage")
  set(sources
      MESH periodic162
      PARAMETERS wave.par
      MATERIAL material-matched-solid-solid.yaml
      STEPS 20
      SET ${SEISSOL_ZERO_STATE}
      SOURCES 1
      NO_SNAPSHOT
      ACTIVITY "v1|v2|v3:1e-12"
      LABELS "smoke;source;damage")
  seissol_add_with_companions(NAME source-damage-periodic162 ${sources})
  string(REPLACE "damage" "elastic" config ${SEISSOL_VERIFICATION_CONFIG})
  seissol_add_minitest(
      NAME source-damage-periodic162-elastic
      ${sources}
      REQUIRE configurations=${config}
      SET "equations.Configuration='${config}'")
  seissol_add_comparison(
      NAME identity-source-damage-periodic162-elastic
      REFERENCE source-damage-periodic162
      CANDIDATE source-damage-periodic162-elastic
      TOLERANCE 1e-9
      SINGLE_TOLERANCE 1e-4
      SCALE vector
      COLUMNS v1 v2 v3
      LABELS "identity;source;damage")

  # The same between faces that hold the solid or let it move freely, along their normal and in their
  # plane (boundary-walls-*.yaml): a damaged cell folds the mirror image of its own state, which a
  # Dirichlet condition states there, into the matrices of the face; an elastic cell applies the
  # condition itself. (Curved cells of the two media differ by the error of their schemes.)
  set(walls
      MESH mat48-dirichlet
      PARAMETERS wave.par
      MATERIAL material-matched-solid-solid.yaml
      STEPS 40
      SET ${SEISSOL_ZERO_STATE}
      SOURCES 12
      NO_SNAPSHOT
      ACTIVITY "v1|v2|v3:1e-12"
      LABELS "smoke;source;damage")
  seissol_add_minitest(
      NAME walls-damage
      ${walls}
      SET "equations.BoundaryFileName='boundary-walls-damage.yaml'"
      FILES boundary-walls-damage.yaml)
  seissol_add_minitest(
      NAME walls-damage-elastic
      ${walls}
      REQUIRE configurations=${config}
      SET "equations.Configuration='${config}'"
          "equations.BoundaryFileName='boundary-walls-solid.yaml'"
      FILES boundary-walls-solid.yaml)
  seissol_add_comparison(
      NAME identity-walls-damage-elastic
      REFERENCE walls-damage
      CANDIDATE walls-damage-elastic
      TOLERANCE 1e-9
      SINGLE_TOLERANCE 1e-4
      SCALE vector
      COLUMNS v1 v2 v3
      LABELS "identity;source;damage")

  # It takes no other condition, such as one that drives it.
  seissol_add_minitest(
      NAME reject-damage-dirichlet
      MESH box48-dirichlet
      PARAMETERS wave.par
      MATERIAL material-matched-solid-solid.yaml
      STEPS 2
      SET ${SEISSOL_ZERO_STATE} "equations.BoundaryFileName='boundary-v1.yaml'"
      FILES boundary-v1.yaml
      EXPECT_FAILURE "belongs to a damaged cell, which can only be held or move freely"
      LABELS "smoke;damage")
  # Nor one stated in the global coordinates along a curved face, whose normal and tangents turn.
  seissol_add_minitest(
      NAME reject-damage-dirichlet-bent
      MESH mat48-dirichlet-bent
      PARAMETERS wave.par
      MATERIAL material-matched-solid-solid.yaml
      STEPS 2
      SET ${SEISSOL_ZERO_STATE} "equations.BoundaryFileName='boundary-free-global.yaml'"
      FILES boundary-free-global.yaml
      REQUIRE variant=curved
      EXPECT_FAILURE "is stated in the global coordinates, and so differs from point to point"
      LABELS "smoke;damage;curved")
endif()

# Riemann problems of the damaged solid of damage-anisotropy-30 along x, with a
# jump of the strain as large as the pre-strain, whose waves are shocks and
# rarefactions of the nonlinear flux, with the Godunov flux of the nonlinear
# solver and with Rusanov's (see seissol_add_damage_riemann): there is no exact
# solution of them, so the reference is one of finite volumes on a fine grid.
foreach (flux godunov rusanov)
  seissol_add_damage_riemann(NAME damage-riemann-${flux} FLUX ${flux})
endforeach()

# The other fluxes between damaged cells, which take their damping from the two wave families of the
# face (see docs/damage.rst). As for the other materials (bitwise-skew48-*), the mixed flux with the
# parts of another flux is that flux, and a face map that gives every regular face a flux does what
# the parameter file does, bit for bit; here on a periodic mesh, as a face at a boundary takes the
# Godunov flux in place of a mixed one.
set(SEISSOL_DAMAGE_WAVE "IniCondition.cICType='easi'" "IniCondition.hasTime=0"
                        "IniCondition.filename='inicondition-damage-wave.yaml'")
set(SEISSOL_DAMAGE_FLUX_godunov "equations.numflux='godunov'")
set(SEISSOL_DAMAGE_FLUX_rusanov ${SEISSOL_RUSANOV})
set(SEISSOL_DAMAGE_FLUX_mixed-godunov "equations.numflux='mixed'" "equations.fluxgpart=1")
set(SEISSOL_DAMAGE_FLUX_mixed-rusanov "equations.numflux='mixed'" "equations.fluxrpart=1")
set(SEISSOL_DAMAGE_FLUX_facemap-rusanov "MeshNml.FaceMapFile='facemap-rusanov.yaml'")
foreach (flux godunov rusanov mixed-godunov mixed-rusanov facemap-rusanov)
  seissol_add_minitest(
      NAME smoke-damage-flux-${flux}
      MESH periodic324
      PARAMETERS wave.par
      MATERIAL material-damage-prestrain-30.yaml
      STEPS 20
      REQUIRE equations=damage
      SET ${SEISSOL_DAMAGE_WAVE} ${SEISSOL_DAMAGE_FLUX_${flux}}
      FILES inicondition-damage-wave.yaml facemap-rusanov.yaml
      NO_SNAPSHOT
      ACTIVITY "v1:1e-12"
      LABELS "smoke;damage;flux")
endforeach()
foreach (pair godunov:mixed-godunov rusanov:mixed-rusanov rusanov:facemap-rusanov)
  string(REPLACE ":" ";" pair ${pair})
  list(GET pair 0 reference)
  list(GET pair 1 candidate)
  seissol_add_comparison(
      NAME bitwise-damage-flux-${candidate}
      REFERENCE smoke-damage-flux-${reference}
      CANDIDATE smoke-damage-flux-${candidate}
      TOLERANCE 0
      LABELS "bitwise;damage;flux")
endforeach()

# A flux with all parts: some of the Godunov flux, with less of its damping in each direction, and
# some of the damping of the Rusanov flux. A smooth wave is as accurate with it as with the others,
# and the companion whose cells may be curved, which takes the flux at the points of the face, does
# on straight cells what its configuration does, to rounding.
set(SEISSOL_DAMAGE_FLUX_mixed "equations.numflux='mixed'" "equations.fluxgpart=0.8"
                              "equations.fluxrpart=0.2" "equations.fluxdamping='0.9 0.5 0.7 0.3'")
seissol_add_damage_wave(
    NAME damage-anisotropy-30-mixed
    MATERIAL material-damage-prestrain-30.yaml
    SET ${SEISSOL_DAMAGE_FLUX_mixed}
    LABELS "flux")
foreach (order o4 o6)
  foreach (variant "" -curved)
    seissol_add_minitest(
        NAME smoke-damage-flux-mixed-${order}${variant}
        MESH periodic324
        PARAMETERS wave.par
        MATERIAL material-damage-prestrain-30.yaml
        STEPS 20
        REQUIRE configuration=damage-${order}-f64 configurations=damage-${order}-f64-curved
        SET ${SEISSOL_DAMAGE_WAVE} ${SEISSOL_DAMAGE_FLUX_mixed}
            "equations.Configuration='damage-${order}-f64${variant}'"
        FILES inicondition-damage-wave.yaml
        NO_SNAPSHOT
        ACTIVITY "v1:1e-12"
        LABELS "smoke;damage;flux")
  endforeach()
  seissol_add_comparison(
      NAME identity-damage-flux-mixed-${order}-curved
      REFERENCE smoke-damage-flux-mixed-${order}
      CANDIDATE smoke-damage-flux-mixed-${order}-curved
      TOLERANCE 2e-8
      SCALE vector
      LABELS "identity;damage;flux")
endforeach()

# A wave through two damaged solids, one with a quarter of the moduli of the other. At a face between
# them, both sides damp with the weights of the Godunov flux between the two, with those of the
# Rusanov flux, or with parts of either (see docs/damage.rst). The companion whose cells may be
# curved, which takes the flux at the points of the face, does on straight cells what its
# configuration does, to the rounding of the background stress.
foreach (case o4 o6 o4-rusanov o4-mixed)
  string(SUBSTRING ${case} 0 2 order)
  set(flux)
  if (case MATCHES "-(rusanov|mixed)$")
    set(flux ${SEISSOL_DAMAGE_FLUX_${CMAKE_MATCH_1}})
  endif()
  foreach (variant "" -curved)
    seissol_add_minitest(
        NAME smoke-damage-contrast-${case}${variant}
        MESH periodic324-halves
        PARAMETERS wave.par
        MATERIAL material-damage-contrast.yaml
        STEPS 20
        REQUIRE configuration=damage-${order}-f64 configurations=damage-${order}-f64-curved
        SET ${SEISSOL_DAMAGE_WAVE} ${flux}
            "equations.Configuration='damage-${order}-f64${variant}'"
        FILES inicondition-damage-wave.yaml
        NO_SNAPSHOT
        ACTIVITY "v1:1e-12"
        LABELS "smoke;damage")
  endforeach()
  seissol_add_comparison(
      NAME identity-damage-contrast-${case}-curved
      REFERENCE smoke-damage-contrast-${case}
      CANDIDATE smoke-damage-contrast-${case}-curved
      TOLERANCE 2e-8
      SCALE vector
      LABELS "identity;damage")
endforeach()

# In a sponge (see docs/sponge.rst), the waves of a damaged solid decay, but not its damage. The
# strain of its waves is small against its initial one, a millionth of it, so its stress is linear in
# them as far, and with one rate everywhere, they are those of the run without a sponge times
# exp(-rate t). (In single precision, the rounding of the initial strain is too large for that.)
set(SEISSOL_SPONGE_DAMAGED
    MESH periodic162
    PARAMETERS wave.par
    MATERIAL material-damage-prestrain-30.yaml
    STEPS 20
    REQUIRE equations=damage precision=double
    NO_SNAPSHOT
    ACTIVITY "v1:1e-12"
    LABELS "identity;sponge;damage")
seissol_add_minitest(
    NAME sponge-damage-none
    ${SEISSOL_SPONGE_DAMAGED}
    SET ${SEISSOL_DAMAGE_WAVE}
    FILES inicondition-damage-wave.yaml)
seissol_add_minitest(
    NAME sponge-damage-uniform
    ${SEISSOL_SPONGE_DAMAGED}
    SET ${SEISSOL_DAMAGE_WAVE} "equations.SpongeFileName='sponge-uniform.yaml'"
    FILES inicondition-damage-wave.yaml sponge-uniform.yaml)
seissol_add_comparison(
    NAME identity-sponge-damage-uniform
    REFERENCE sponge-damage-none
    CANDIDATE sponge-damage-uniform
    TOLERANCE 1e-7
    SCALE column
    DECAY 1000
    COLUMNS eps_xx eps_xy eps_xz v1 v2 v3
    LABELS "identity;sponge;damage")
seissol_add_comparison(
    NAME bitwise-sponge-damage-kept
    REFERENCE sponge-damage-none
    CANDIDATE sponge-damage-uniform
    TOLERANCE 0
    COLUMNS alpha breakage
    LABELS "bitwise;sponge;damage")

# A pre-stressed damaged solid whose boundaries hold the background stress of its initial strain
# (heldbackground): the stress its cells transport is the perturbation of that background, a free
# surface frees the perturbation alone, and a fault takes the background as its initial stress (see
# docs/damage.rst).
#
# On box48, whose faces are free surfaces, the background of material-damage-prestrain-30.yaml has a
# traction on every face. Held, the solid stays at rest, to rounding: the background is left out of
# the stress with the products the stress is formed with, which the compiler may still contract
# into one rounding on one side and not on the other (1e-16 m/s, a velocity of the order of the
# rounding of the background over the impedance); freed, the surfaces release it at some m/s
# (damage-rest-free, which shows that the case has a traction to hold).
seissol_add_minitest(
    NAME damage-rest-held
    MESH box48
    PARAMETERS wave.par
    MATERIAL material-damage-prestrain-30.yaml
    STEPS 20
    REQUIRE equations=damage
    SET ${SEISSOL_ZERO_STATE} "equations.heldbackground=1"
    NO_SNAPSHOT
    AT_MOST "v1|v2|v3:1e-12"
    LABELS "smoke;damage")
seissol_add_minitest(
    NAME damage-rest-free
    MESH box48
    PARAMETERS wave.par
    MATERIAL material-damage-prestrain-30.yaml
    STEPS 20
    REQUIRE equations=damage
    SET ${SEISSOL_ZERO_STATE}
    NO_SNAPSHOT
    ACTIVITY "v1:1e-6"
    LABELS "smoke;damage")

# The cells that SeisSol puts in front of an absorbing boundary have the initial strain of those that
# they stand on, and stay at rest with them.
seissol_add_minitest(
    NAME damage-rest-layer
    MESH open96
    PARAMETERS wave.par
    MATERIAL material-damage-prestrain-30.yaml
    STEPS 20
    REQUIRE equations=damage
    SET ${SEISSOL_ZERO_STATE} "equations.heldbackground=1" "AbsorbingLayer.Thickness=50"
    NO_SNAPSHOT
    AT_MOST "v1|v2|v3:1e-12"
    LABELS "smoke;damage;sponge")

# A pre-stressed damaged solid whose material varies inside its cells, next to a medium of every
# other kind, on a periodic box. The damaged cells transport their total stress, the others a
# perturbation, and a face between them takes the background stress of the damaged cell off at each
# of its points (see docs/damage.rst), so that the two media stay at rest: with a background that is
# uniform, whatever the moduli do (damage-rest-beside), with one that varies along the plane between
# the two (-graded), and with a plane that is curved (-bent). With the background held by the
# boundaries, the damaged cells transport a perturbation as well, and nothing has to be taken off
# (-held).
#
# Next to another solid, the plane between the two can be a fault. One without a friction law
# leaves the two media at rest as well (damage-rest-fault), whose perturbation it reads. And one
# that slips takes the background stress of the damaged solid for its initial stress, whether the
# boundaries hold it (damage-fault-beside-held) or not (-total): the rupture is, apart from rounding,
# that of a fault that has this stress from its fault file, next to a damaged solid without an
# initial strain (-file); on a curved fault (-bent) in the coordinates of every point of it.
foreach (pair ${SEISSOL_INTERACTION_PAIRS})
  string(REPLACE ":" ";" pair ${pair})
  list(GET pair 0 near)
  list(GET pair 1 far)
  list(GET pair 2 media)
  if (NOT near STREQUAL SEISSOL_VERIFICATION_CONFIG OR NOT near MATCHES "^damage-" OR
      far MATCHES "^damage-")
    continue()
  endif()
  set(rest "v1|v2|v3:1e-12")
  if ("${near}:${far}" MATCHES "-f32")
    set(rest "v1|v2|v3:1e-4")
  endif()
  set(beside
      PARAMETERS wave.par
      STEPS 20
      TIMESTEP 3.0517578125e-05
      # the relaxation frequencies are read where a configuration of the run is anelastic
      SET ${SEISSOL_ZERO_STATE} "equations.ConfigMap='2:${far}'"
          "equations.FreqCentral=60.0" "equations.FreqRatio=100.0"
      AT_MOST ${rest}
      NO_SNAPSHOT)
  set(nodal
      MESH periodic324-halves
      REQUIRE configuration=${near} configurations=${far} configurations=${near}-nodal
              configurations=${far}-nodal
      LABELS "smoke;damage;interaction")
  seissol_add_minitest(
      NAME damage-rest-beside-${near}-${far}
      ${beside} ${nodal}
      MATERIAL material-damage-beside.yaml)
  seissol_add_minitest(
      NAME damage-rest-beside-graded-${near}-${far}
      ${beside} ${nodal}
      MATERIAL material-damage-beside-graded.yaml)
  seissol_add_minitest(
      NAME damage-rest-beside-held-${near}-${far}
      ${beside} ${nodal}
      MATERIAL material-damage-beside-graded.yaml
      SET "equations.heldbackground=1")
  seissol_add_minitest(
      NAME damage-rest-beside-bent-${near}-${far}
      ${beside}
      MESH periodic216-halves-bent
      MATERIAL material-damage-beside.yaml
      REQUIRE configuration=${near} configurations=${far} configurations=${near}-curved
              configurations=${far}-curved
      LABELS "smoke;damage;interaction;curved")

  if (NOT media MATCHES "^solid-(solid|uniform|poro)$")
    continue()
  endif()
  set(welded SET ${SEISSOL_WELDED} FILES fault-welded.yaml)
  seissol_add_minitest(
      NAME damage-rest-fault-${near}-${far}
      ${beside} ${nodal} ${welded}
      MESH periodic216-fault
      MATERIAL material-damage-beside.yaml
      LABELS "dr")
  seissol_add_minitest(
      NAME damage-rest-fault-graded-${near}-${far}
      ${beside} ${nodal} ${welded}
      MESH periodic216-fault
      MATERIAL material-damage-beside-graded.yaml
      LABELS "dr")
  seissol_add_minitest(
      NAME damage-rest-fault-bent-${near}-${far}
      ${beside} ${welded}
      MESH periodic216-fault-bent
      MATERIAL material-damage-beside.yaml
      REQUIRE configuration=${near} configurations=${far} configurations=${near}-curved
              configurations=${far}-curved
      LABELS "smoke;damage;interaction;dr;curved")

  set(tolerance 1e-8)
  if ("${near}:${far}" MATCHES "-f32")
    set(tolerance ${SEISSOL_RUPTURE_ROUNDING_SINGLE_lsw})
  endif()
  foreach (bent "" -bent)
    set(companions "")
    set(labels "dr;damage;interaction")
    if (bent)
      set(companions configurations=${near}-curved configurations=${far}-curved)
      list(APPEND labels curved)
    endif()
    foreach (variant file held total)
      set(material material-damage-fault-beside.yaml)
      set(fault fault1d-lsw-nobackground.yaml)
      set(held "")
      if (variant STREQUAL "file")
        set(material material-damage-fault-beside-file.yaml)
        set(fault fault1d-lsw-dry.yaml)
      elseif (variant STREQUAL "held")
        set(held "equations.heldbackground=1")
      endif()
      seissol_add_minitest(
          NAME damage-fault-beside-${variant}${bent}-${near}-${far}
          MESH periodic216-fault${bent}
          PARAMETERS rupture.par
          MATERIAL ${material}
          STEPS 64
          TIMESTEP 3.0517578125e-05
          REQUIRE configuration=${near} configurations=${far} ${companions}
          SET "DynamicRupture.FL=16" "DynamicRupture.ModelFileName='${fault}'" ${held}
              "equations.ConfigMap='2:${far}'"
              "equations.FreqCentral=60.0" "equations.FreqRatio=100.0"
          FILES ${fault} faultreceiver.dat
          NO_SNAPSHOT
          ACTIVITY "SRs|SRd:1e-3"
          LABELS "${labels}")
      if (NOT variant STREQUAL "file")
        seissol_add_comparison(
            NAME identity-damage-fault-beside-${variant}${bent}-${near}-${far}
            REFERENCE damage-fault-beside-file${bent}-${near}-${far}
            CANDIDATE damage-fault-beside-${variant}${bent}-${near}-${far}
            TOLERANCE ${tolerance}
            SCALE column
            LABELS "identity;${labels}")
      endif()
    endforeach()
  endforeach()
endforeach()

# The background of damage-rest-held through the box of curved cells of periodic324-bent, which has
# no boundary: a uniform stress has no divergence, and the volume term and the faces of a cell take
# it off to rounding only where the rules integrate the divergence theorem of the cell exactly -- in
# the weak form, the cofactor of the map at the points of the cell against the normals of its faces
# and their surface Jacobians at the points of their rule (7e-15 m/s at order 4, and 2e-6 m/s in
# single precision); where the two disagree, the background drives waves of its own, as it does at
# the free surfaces of damage-rest-free.
seissol_add_minitest(
    NAME damage-rest-curved
    MESH periodic324-bent
    PARAMETERS wave.par
    MATERIAL material-damage-prestrain-30.yaml
    STEPS 20
    TIMESTEP 3.0517578125e-05
    THREADS 4
    REQUIRE equations=damage "variant=curved"
    SET ${SEISSOL_ZERO_STATE}
    NO_SNAPSHOT
    AT_MOST "v1|v2|v3:1e-12:1e-4"
    LABELS "smoke;damage")

# A damage that grows through the critical damage of its strain direction, uniformly on a periodic
# mesh (material-damage-breakage.yaml), with a breakage that grows at ten times its rate and a
# granular branch to take over, under both rules of where the two stop (damagesaturation). Under
# the critical one the damage stops at the critical damage, 0.692, and the breakage with it, at
# some 0.35; under the one of Niu et al. both grow on, the breakage to one and the damage, slowed by
# it, to some 0.785. Either way the state stays uniform, and so at rest: past the critical damage it
# is the breakage that keeps the blend of the two branches carrying waves. What rounding leaves of
# the background, up to 1.4e-14 m/s and 7e-6 m/s in single precision, does not grow over the run.
seissol_add_minitest(
    NAME damage-breakage-critical
    MESH periodic324
    PARAMETERS wave.par
    MATERIAL material-damage-breakage.yaml
    STEPS 512
    TIMESTEP 6.103515625e-05
    THREADS 4
    REQUIRE equations=damage
    SET ${SEISSOL_ZERO_STATE} "equations.breakagerate=1e-2" "equations.betaalpha=0.05"
        "equations.ab0=1.263e10" "equations.ab2=2.09e10" "equations.damagesaturation='critical'"
    NO_SNAPSHOT
    ACTIVITY "alpha:0.68" "breakage:0.2"
    AT_MOST "alpha:0.70" "breakage:0.5" "v1|v2|v3:1e-10:1e-4"
    LABELS "smoke;damage")
seissol_add_minitest(
    NAME damage-breakage-one
    MESH periodic324
    PARAMETERS wave.par
    MATERIAL material-damage-breakage.yaml
    STEPS 512
    TIMESTEP 6.103515625e-05
    THREADS 4
    REQUIRE equations=damage
    SET ${SEISSOL_ZERO_STATE} "equations.breakagerate=1e-2" "equations.betaalpha=0.05"
        "equations.ab0=1.263e10" "equations.ab2=2.09e10" "equations.damagesaturation='one'"
    NO_SNAPSHOT
    ACTIVITY "alpha:0.75" "breakage:0.99"
    AT_MOST "v1|v2|v3:1e-10:1e-4"
    LABELS "smoke;damage")

# The same with the smallest critical damage of all strain directions as the bound, 0.5352, whatever
# stops there (damagestop): in a uniform state, all three are the same but for the last step before
# the bound. A node that stops on its own takes no more in it than it has room for, so the damage
# ends at the bound itself; a cell that stops as a whole ends up to a step past it. The critical
# damage is no bound for nodes that stop on their own: it moves with their strain, a node grows again
# where it rises and does not heal where it falls, and the state does not stay uniform. Therefore
# the run refuses that.
foreach (stop cell point limiter)
  if (stop STREQUAL cell)
    set(most 0.538)
  else()
    set(most 0.536)
  endif()
  seissol_add_minitest(
      NAME damage-breakage-convex-${stop}
      MESH periodic324
      PARAMETERS wave.par
      MATERIAL material-damage-breakage.yaml
      STEPS 512
      TIMESTEP 6.103515625e-05
      THREADS 4
      REQUIRE equations=damage
      SET ${SEISSOL_ZERO_STATE} "equations.breakagerate=1e-2" "equations.betaalpha=0.05"
          "equations.ab0=1.263e10" "equations.ab2=2.09e10" "equations.damagesaturation='convex'"
          "equations.damagestop='${stop}'"
      NO_SNAPSHOT
      ACTIVITY "alpha:0.535" "breakage:0.02"
      AT_MOST "alpha:${most}" "breakage:0.03" "v1|v2|v3:1e-10:1e-4"
      LABELS "smoke;damage")
endforeach()
seissol_add_minitest(
    NAME reject-damage-critical-point
    MESH periodic324
    PARAMETERS wave.par
    MATERIAL material-damage-breakage.yaml
    STEPS 2
    REQUIRE equations=damage
    SET ${SEISSOL_ZERO_STATE} "equations.damagesaturation='critical'" "equations.damagestop='point'"
    EXPECT_FAILURE "need a bound that does not move with their strain"
    LABELS "damage")

# The rupture of fault1d-lsw.yaml in a damaged solid in its elastic limit, once with the background
# stress in the fault file and a material without an initial strain (damage-fault1d-background-file)
# and once with the background as the initial strain of the material, held, and none in the fault
# file (damage-fault1d-background-held), which the fault then takes as its initial stress in the
# frame of the face: the two solve the same problem, and differ by rounding. What the fault sends out
# leaves through the outflow planes, at a few m/s; a boundary that does not absorb it lets the
# scheme of order 6 grow from it (to 1e4 m/s within the run).
foreach (variant file held)
  if (variant STREQUAL "file")
    set(material material-damage-fault1d.yaml)
    set(fault fault1d-lsw.yaml)
    set(held)
  else()
    set(material material-damage-fault1d-background.yaml)
    set(fault fault1d-lsw-nobackground.yaml)
    set(held "equations.heldbackground=1")
  endif()
  seissol_add_minitest(
      NAME damage-fault1d-background-${variant}
      MESH fault1d
      PARAMETERS rupture1d.par
      MATERIAL ${material}
      STEPS 1536
      THREADS 4
      REQUIRE equations=damage precision=double
      SET "DynamicRupture.FL=16" "DynamicRupture.ModelFileName='${fault}'" ${held}
      FILES ${fault} faultreceiver.dat
      NO_SNAPSHOT
      ACTIVITY "SRs|SRd:1e-3"
      AT_MOST "v1|v2|v3:20"
      LABELS "dr;damage")
endforeach()
seissol_add_comparison(
    NAME identity-damage-fault1d-background
    REFERENCE damage-fault1d-background-file
    CANDIDATE damage-fault1d-background-held
    TOLERANCE 1e-8
    SCALE column
    LABELS "identity;dr;damage")

# The damage and the breakage of a cell are unknowns of it, so a checkpoint holds them, while the
# background is formed anew from the material: a restart in the middle of the rupture goes on as
# the run does without one.
seissol_add_minitest(
    NAME damage-fault1d-background-held-restart
    MESH fault1d
    PARAMETERS rupture1d.par
    MATERIAL material-damage-fault1d-background.yaml
    STEPS 1536
    RESTART 768
    THREADS 4
    REQUIRE equations=damage precision=double
    SET "DynamicRupture.FL=16"
        "DynamicRupture.ModelFileName='fault1d-lsw-nobackground.yaml'"
        "equations.heldbackground=1"
    FILES fault1d-lsw-nobackground.yaml faultreceiver.dat
    NO_SNAPSHOT
    LABELS "restart;dr;damage")
seissol_add_comparison(
    NAME bitwise-damage-fault1d-background-held-restart
    REFERENCE damage-fault1d-background-held
    CANDIDATE damage-fault1d-background-held-restart
    TOLERANCE 0
    RESTARTED 0.5
    LABELS "bitwise;restart;dr;damage")

# The rupture of fault-lsw.yaml through a solid that it damages, on one rank and on four, with the
# Rusanov flux and the upwind one of the Godunov setting next to the fault: the two sides of a face
# between two ranks take the same flux, from the same two traces, so the two runs are the same. In
# the cells at the fault the damage grows until it saturates, at its critical damage of some 0.76,
# after about 90 steps, and it varies inside them: were it to stop with the mean of the cell only,
# its largest values would pass that critical damage, and the velocities, some 6 m/s here, would
# overflow within the run. Between the points of the material that hold to it, the damage of a cell
# is larger than that, by the more the fewer they are: up to 0.91 at the receivers with
# DAMAGE_POINTS=sq.
foreach (ranks 1 4)
  if (ranks EQUAL 1)
    set(suffix)
    set(options)
  else()
    set(suffix "-mpi${ranks}")
    set(options RANKS ${ranks})
  endif()
  seissol_add_minitest(
      NAME damage-rupture${suffix}
      MESH fault48
      PARAMETERS rupture.par
      MATERIAL material-damage-rupture.yaml
      STEPS 128
      ${options}
      REQUIRE equations=damage
      SET "DynamicRupture.FL=16" "DynamicRupture.ModelFileName='fault-lsw.yaml'"
          "Output.RFileName='receiver-damage-rupture.dat'" "equations.numflux='rusanov'"
      FILES fault-lsw.yaml faultreceiver.dat receiver-damage-rupture.dat
      NO_SNAPSHOT
      ACTIVITY "SRs|SRd:1e-3" "alpha:0.4"
      AT_MOST "alpha:0.95" "v1|v2|v3:20"
      LABELS "smoke;mpi;dr;damage")
endforeach()
seissol_add_comparison(
    NAME bitwise-damage-rupture-mpi4
    REFERENCE damage-rupture
    CANDIDATE damage-rupture-mpi4
    TOLERANCE 0
    LABELS "bitwise;mpi;dr;damage")

# The same rupture with every node of a cell stopping on its own (damagestop), six times as long, so
# that the waves which come back from the boundaries turn the strain of the cells that are damaged
# already. The bound of the damage is the smallest critical damage of all strain directions
# (damagesaturation), 0.5419, which all cells at the fault reach. Were it the critical damage of the
# momentary direction, up to one, the velocities would overflow within the run, as some points then
# have more damage than the new direction allows. Between the nodes, the polynomials pass the bound,
# by up to a fifth in order 3. What every node keeps beside them (point) goes through a checkpoint as
# well.
foreach (stop point limiter)
  foreach (ranks 1 4)
    if (ranks EQUAL 1)
      set(suffix)
      set(options)
    else()
      set(suffix "-mpi${ranks}")
      set(options RANKS ${ranks})
    endif()
    seissol_add_minitest(
        NAME damage-rupture-${stop}${suffix}
        MESH fault48
        PARAMETERS rupture.par
        MATERIAL material-damage-rupture.yaml
        STEPS 768
        ${options}
        REQUIRE equations=damage
        SET "DynamicRupture.FL=16" "DynamicRupture.ModelFileName='fault-lsw.yaml'"
            "Output.RFileName='receiver-damage-rupture.dat'" "equations.numflux='rusanov'"
            "equations.damagesaturation='convex'" "equations.damagestop='${stop}'"
        FILES fault-lsw.yaml faultreceiver.dat receiver-damage-rupture.dat
        NO_SNAPSHOT
        ACTIVITY "SRs|SRd:1e-3" "alpha:0.54"
        AT_MOST "alpha:0.68" "v1|v2|v3:25"
        LABELS "smoke;mpi;dr;damage")
  endforeach()
  seissol_add_comparison(
      NAME bitwise-damage-rupture-${stop}-mpi4
      REFERENCE damage-rupture-${stop}
      CANDIDATE damage-rupture-${stop}-mpi4
      TOLERANCE 0
      LABELS "bitwise;mpi;dr;damage")
endforeach()
seissol_add_minitest(
    NAME damage-rupture-point-restart
    MESH fault48
    PARAMETERS rupture.par
    MATERIAL material-damage-rupture.yaml
    STEPS 768
    RESTART 384
    REQUIRE equations=damage
    SET "DynamicRupture.FL=16" "DynamicRupture.ModelFileName='fault-lsw.yaml'"
        "Output.RFileName='receiver-damage-rupture.dat'" "equations.numflux='rusanov'"
        "equations.damagesaturation='convex'" "equations.damagestop='point'"
    FILES fault-lsw.yaml faultreceiver.dat receiver-damage-rupture.dat
    NO_SNAPSHOT
    LABELS "restart;dr;damage")
seissol_add_comparison(
    NAME bitwise-damage-rupture-point-restart
    REFERENCE damage-rupture-point
    CANDIDATE damage-rupture-point-restart
    TOLERANCE 0
    RESTARTED 0.5
    LABELS "bitwise;restart;dr;damage")

# The same with a friction that has a memory of its own: fast velocity weakening with thermal
# pressurization. Its state and its pore pressure follow the slip rate, which in turn depends on
# what the damaged cells at the fault still hold.
foreach (ranks 1 4)
  if (ranks EQUAL 1)
    set(suffix)
    set(options)
  else()
    set(suffix "-mpi${ranks}")
    set(options RANKS ${ranks})
  endif()
  seissol_add_minitest(
      NAME damage-rupture-rs-fvw-tp${suffix}
      MESH fault48
      PARAMETERS rupture.par
      MATERIAL material-damage-rupture.yaml
      STEPS 128
      ${options}
      REQUIRE equations=damage
      SET "DynamicRupture.FL=103" "DynamicRupture.ModelFileName='fault-rs-fvw-tp-weakening.yaml'"
          ${SEISSOL_RS_FVW} ${SEISSOL_TP} ${SEISSOL_FAULT1D_TP_OUTPUT}
          "Output.RFileName='receiver-damage-rupture.dat'" "equations.numflux='rusanov'"
      FILES fault-rs-fvw-tp-weakening.yaml faultreceiver.dat receiver-damage-rupture.dat
      NO_SNAPSHOT
      ACTIVITY "SRs|SRd:1" "P_f:1e6" "alpha:0.4"
      AT_MOST "alpha:0.95" "v1|v2|v3:20"
      LABELS "smoke;mpi;dr;damage")
endforeach()
seissol_add_comparison(
    NAME bitwise-damage-rupture-rs-fvw-tp-mpi4
    REFERENCE damage-rupture-rs-fvw-tp
    CANDIDATE damage-rupture-rs-fvw-tp-mpi4
    TOLERANCE 0
    LABELS "bitwise;mpi;dr;damage")

# The same two on fault1d-curved, whose fault bends with its cells (CURVILINEAR, the companion
# damage-<o>-<p>-curved): the background of the fault file is turned into the frame of each point of
# the fault, and the held one is formed in that frame from the strain of the material, so that the
# two still solve the same problem.
foreach (variant file held)
  if (variant STREQUAL "file")
    set(material material-damage-fault1d.yaml)
    set(fault fault1d-lsw.yaml)
    set(held)
  else()
    set(material material-damage-fault1d-background.yaml)
    set(fault fault1d-lsw-nobackground.yaml)
    set(held "equations.heldbackground=1")
  endif()
  seissol_add_minitest(
      NAME damage-fault1d-background-${variant}-curved
      MESH fault1d-curved
      PARAMETERS rupture1d.par
      MATERIAL ${material}
      STEPS 1536
      THREADS 4
      REQUIRE equations=damage precision=double "variant=curved"
      SET "DynamicRupture.FL=16" "DynamicRupture.ModelFileName='${fault}'" ${held}
      FILES ${fault} faultreceiver.dat
      NO_SNAPSHOT
      ACTIVITY "SRs|SRd:1e-3"
      AT_MOST "v1|v2|v3:20"
      LABELS "dr;damage")
endforeach()
seissol_add_comparison(
    NAME identity-damage-fault1d-background-curved
    REFERENCE damage-fault1d-background-file-curved
    CANDIDATE damage-fault1d-background-held-curved
    TOLERANCE 1e-8
    SCALE column
    LABELS "identity;dr;damage")

# A locked fault in a uniform stress, on fault1d-periodic-curved, which bends the fault with its
# cells and has no boundary: the background of material-damage-fault1d-background.yaml is the
# stress the cells transport (not held), and the fault takes it across at each of its points, in
# the frame of the point. A uniform stress has no divergence, so everything stays at rest wherever
# the rotation of each point into the coordinates of the fault, its lift back and the faces of the
# curved cells around the fault agree.
seissol_add_minitest(
    NAME damage-fault-locked-curved
    MESH fault1d-periodic-curved
    PARAMETERS rupture1d.par
    MATERIAL material-damage-fault1d-background.yaml
    STEPS 64
    THREADS 4
    REQUIRE equations=damage precision=double "variant=curved"
    SET "DynamicRupture.FL=16" "DynamicRupture.ModelFileName='fault1d-lsw-locked.yaml'"
    FILES fault1d-lsw-locked.yaml faultreceiver.dat
    NO_SNAPSHOT
    AT_MOST "v1|v2|v3:1e-10" "SRs|SRd:1e-10"
    LABELS "dr;damage")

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
          MATERIAL material-finite-sources.yaml
          STEPS 20
          RANKS ${ranks}
          SET ${SEISSOL_ZERO_STATE} "SourceType.Type=${type}"
              "SourceType.FileName='source-${motion}-s{fused}.${name}'"
          FILES "${SEISSOL_FINITE_SOURCES}/source-${motion}-s{fused}.${name}"
          REQUIRE equations=elastic|damage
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
