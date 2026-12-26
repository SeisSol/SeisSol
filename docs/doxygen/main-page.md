# The code of SeisSol

<!--
    SPDX-FileCopyrightText: 2026 SeisSol Group

    SPDX-License-Identifier: BSD-3-Clause
    SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

    SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
-->

These pages are made from the comments in the C++ code. The manual describes how
the parts of the code fit together
([Architecture](https://seissol.readthedocs.io/en/latest/architecture.html)),
and how to add a material, a solver or a feature
([Extending SeisSol](https://seissol.readthedocs.io/en/latest/extending-seissol.html)).

Where to start:

- a run, its parameters and its course:
  seissol::initializer::parameters::SeisSolParameters, seissol::SeisSol,
  seissol::Simulator;
- what every part of a run may use: seissol::RunContext, seissol::Module;
- the data of the cells and faces: seissol::initializer::Storage, seissol::LTS;
- the time stepping: seissol::solver::TimeManager,
  seissol::solver::AbstractTimeCluster;
- the propagation of the waves: seissol::solver::WaveCluster;
- what a simulation may have besides, such as faults: seissol::solver::Feature,
  seissol::solver::FaceCluster.

Every type of a header has a description. A function or a member without one is
one whose name and type say what there is to say.
