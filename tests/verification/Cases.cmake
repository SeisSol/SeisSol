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

set(SEISSOL_WAVE_MATERIALS "equations=elastic|anisotropic|viscoelastic|poroelastic|acoustic")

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

# The task graph on the host with a single thread per rank, through two epochs (the receivers
# write after 10 of the 20 steps): each epoch is a parallel region of one thread, whose halo
# exchange runs in detached tasks. LLVM's OpenMP runtime fails at the second one before version 19;
# SeisSol keeps the static schedule there.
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

# Scripts that sample a dataset at points of some of the ranks only: a Dirichlet boundary, and the
# region and an output of the free surface. Two of the four ranks have faces of the one, and two of
# the other. The ranks load a dataset together, also those without a point in it, or the run would
# wait forever. Every script has a dataset of its own, and there is no output of the wave field,
# whose script would load its dataset on all ranks. The checks test the values the scripts find.
seissol_add_minitest(
    NAME smoke-box48-script-mpi4
    MESH box48-sides
    PARAMETERS wave.par
    STEPS 20
    RANKS 4
    SET "equations.BoundaryFileName='sderiv:script-boundary.sderiv'"
        "Output.SurfaceOutput=1"
        "Output.SurfaceOutputInterval=0.0006103515625"
        "Output.surfacescript='sderiv:script-output.sderiv'"
        "Output.OutputRegionFileName='sderiv:script-region.sderiv'"
    FILES script-boundary.sderiv script-output.sderiv script-region.sderiv script-table.csv
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    ACTIVITY "v1:1e-12"
    LABELS "smoke;mpi")

# A script that says when it is called: at times at which the free surface is not written, and the
# energies are computed at others still. All ranks synchronize for a call, also the two without a
# face of the free surface. The checks of the script test when it is called.
seissol_add_minitest(
    NAME smoke-box48-script-every-mpi4
    MESH box48-sides
    PARAMETERS wave.par
    STEPS 20
    RANKS 4
    SET "equations.BoundaryFileName='sderiv:script-boundary.sderiv'"
        "Output.SurfaceOutput=1"
        "Output.SurfaceOutputInterval=0.0006103515625"
        "Output.surfacescript='sderiv:script-every.sderiv'"
        "Output.EnergyOutput=1"
        "Output.EnergyOutputInterval=0.0002"
    FILES script-boundary.sderiv script-every.sderiv script-table.csv
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    ACTIVITY "v1:1e-12"
    LABELS "smoke;mpi")

# plasticity is a runtime switch, so it needs no separate build; its
# parameters come from the material file
seissol_add_minitest(
    NAME smoke-skew48-plasticity
    MESH skew48
    PARAMETERS wave.par
    MATERIAL material-plastic.yaml
    STEPS 20
    REQUIRE equations=elastic
    SET "equations.Plasticity=1"
    ACTIVITY "v1:1e-12"
    LABELS "smoke;plasticity")

# without a friction law the fault is welded: NoFault passes the traction of
# the continuous-contact state through unchanged
seissol_add_minitest(
    NAME smoke-fault48
    MESH fault48
    PARAMETERS wave.par
    STEPS 20
    REQUIRE equations=elastic
    ACTIVITY "v1:1e-12"
    LABELS "smoke;dr")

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
      REQUIRE equations=acoustic
      EXPECT_ZERO
      LABELS "null;fsg")
endforeach()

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

# A state linear in space and time, which solves the equations and which the scheme represents
# exactly, with the analytical boundary on all sides: the ghost cells hold the state at the times
# of the step, and after 20 steps the error is that of the rounding. The state comes from an easi
# file, which gives the quantities only, and from a script that reads the density of the material.
foreach (state easi script)
  if (state STREQUAL "easi")
    set(SEISSOL_LINEAR_STATE state-linear.yaml)
  else()
    set(SEISSOL_LINEAR_STATE state-linear.sderiv)
  endif()
  seissol_add_minitest(
      NAME linear-skew48-${state}
      MESH skew48-analytical
      PARAMETERS wave.par
      MATERIAL material-interaction-solid-uniform.yaml
      STEPS 20
      # (an anelastic configuration reads the relaxation frequencies)
      SET "IniCondition.cICType='${state}'"
          "IniCondition.filename='${SEISSOL_LINEAR_STATE}'"
          "IniCondition.hastime=1"
          "equations.FreqCentral=60.0"
          "equations.FreqRatio=100.0"
      FILES ${SEISSOL_LINEAR_STATE}
      REQUIRE "equations=elastic|anisotropic|viscoelastic"
      THRESHOLDS thresholds-linear.json
      ACTIVITY "v1:1e-12"
      NO_SNAPSHOT
      LABELS analytical)
endforeach()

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
    NAME bitwise-box48-taskgraph-mpi2
    REFERENCE smoke-box48
    CANDIDATE smoke-box48-taskgraph-mpi2
    TOLERANCE 0
    LABELS "bitwise;mpi;taskgraph")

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

# A welded fault is the absence of a fault: fault48 and box48 are the same
# mesh apart from the tag on the plane x = 0, and the rupture quadrature is
# exact for the polynomial degrees involved, so the two runs differ by
# rounding only. A sign or rotation error in the rupture flux gives a
# difference of order one; the bound sits between the two regimes and gets
# tightened once the actual difference has been measured.
seissol_add_comparison(
    NAME identity-fault48-nofault
    REFERENCE smoke-box48
    CANDIDATE smoke-fault48
    TOLERANCE 1e-6
    LABELS "identity;dr")


# ---------------------------------------------------------------------------
# Several configurations in one run. ConfigMap puts the cells beyond the split
# plane of mat48 (group 2) into another configuration of the executable than
# the cells before it, so that each face of the plane joins the two. The pairs
# are those of the set ci-interaction (cmake/confignames.cmake): across their
# faces, the time integrals of a neighbor change order and precision, within a
# family (elastic, viscoelastic and anisotropic; acoustic and viscoacoustic) and
# between the families (a solid, a fluid and a poroelastic solid). A case runs in
# the configuration of the near half, in a build that holds both; the material
# file has a medium for each half. Only a
# pair in double precision keeps a snapshot reference: in another environment,
# a run that is partly single precision deviates from its reference by more
# than the snapshot tolerance of double precision allows.
# ---------------------------------------------------------------------------

foreach (pair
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
endforeach()

# Plasticity in the solid half alone, with parameters of a script that samples a dataset. The first
# of the four ranks has no cell of the solid, and evaluates no plasticity, but it is the one that
# reads the dataset: the others wait for it.
seissol_add_minitest(
    NAME interaction-acoustic-o4-f64-elastic-o6-f64-script-mpi4
    MESH mat96
    PARAMETERS wave.par
    MATERIAL material-interaction-fluid-solid.yaml
    STEPS 20
    RANKS 4
    SET "equations.ConfigMap='2:elastic-o6-f64'"
        "equations.Plasticity=1"
        "equations.PlasticityFileName='sderiv:script-plasticity.sderiv'"
    FILES script-plasticity.sderiv script-table.csv
    REQUIRE configuration=acoustic-o4-f64 configurations=elastic-o6-f64
    ACTIVITY "v1:1e-12"
    LABELS "smoke;interaction;mpi")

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

foreach (law aging:3 slip:4 svw:7)
  string(REPLACE ":" ";" law ${law})
  list(GET law 0 name)
  list(GET law 1 number)
  seissol_add_rupture(NAME rupture-rs-${name} FL ${number} FAULT fault-rs.yaml
                      SET ${SEISSOL_RS})
  seissol_add_rupture(NAME rupture-rs-${name}-tp FL ${number} FAULT fault-rs-tp.yaml
                      SET ${SEISSOL_RS} ${SEISSOL_TP})
endforeach()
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

# a prestressed fault below its strength is locked and must not radiate: the
# initial stress is background, and nothing of it may leak into the wavefield
seissol_add_rupture(NAME null-faultskew48-lsw FL 16 FAULT fault-lsw.yaml
                    MESH faultskew48 SET ${SEISSOL_NO_NUCLEATION} EXPECT_ZERO
                    LABELS null)

# rupture across rank boundaries: fault faces end up in the copy layer
seissol_add_rupture(NAME rupture-lsw-mpi4 FL 16 FAULT fault-lsw.yaml RANKS 4
                    LABELS mpi)
seissol_add_comparison(
    NAME bitwise-rupture-lsw-mpi4
    REFERENCE rupture-lsw
    CANDIDATE rupture-lsw-mpi4
    TOLERANCE 0
    LABELS "bitwise;mpi;dr")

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

seissol_add_minitest(
    NAME convergence-periodicx72
    MESH periodicx72
    PARAMETERS wave.par
    STEPS 256
    REQUIRE ${SEISSOL_WAVE_MATERIALS}
    ACTIVITY "v1:1e-12"
    LABELS convergence)
