#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""Write the gridded materials of the verification cases, as netCDF-4 files for ASAGI.

``material-grid.nc`` samples the parameters of ``cases/material-affine.yaml`` on
a grid around the mesh box48. They change linearly in space, so that the linear
interpolation between the grid points has to give them everywhere, up to
rounding: the points and the values at them are exact in single precision, in
which ASAGI holds the values. ``material-grid-uneven.nc`` does the same on a
grid whose points have different distances, and descend along one of the axes.

    python3 grids.py <directory>
"""

import argparse
from pathlib import Path

# the grid points along the axes; a different number for each, so that no two can be swapped
AXES = {
    "x": [-64.0, 0.0, 64.0],
    "y": [-64.0, -32.0, 0.0, 32.0, 64.0],
    "z": [-64.0 + 16.0 * index for index in range(9)],
}
UNEVEN_AXES = {
    "x": [-64.0, -8.0, 24.0, 64.0],
    "y": [64.0, 40.0, 0.0, -16.0, -64.0],
    "z": [-66.0 + 2.0**index for index in range(1, 8)],
}

# the parameters as in material-affine.yaml: the slopes along x, y and z, and the value at the origin
PARAMETERS = {
    "rho": ([4.0, 2.0, 1.0], 3072.0),
    "mu": ([2.0**26, 2.0**25, 2.0**24], 2.0**34),
    "lambda": ([-(2.0**25), 2.0**26, 2.0**24], 2.0**34),
}


def write_grid(path, axes):
    """Write the parameters at the points of the axes as a netCDF file, which is one of HDF5 whose
    coordinates are dimension scales, and whose compound type is named.
    """
    import h5py
    import numpy as np

    x, y, z = np.meshgrid(*axes.values(), indexing="ij")
    with h5py.File(path, "w", track_order=True) as handle:
        handle["material"] = np.dtype([(name, "<f4") for name in PARAMETERS])
        values = np.zeros(x.shape, dtype=handle["material"].dtype)
        for name, (slopes, origin) in PARAMETERS.items():
            exact = slopes[0] * x + slopes[1] * y + slopes[2] * z + origin
            values[name] = exact
            if not np.array_equal(values[name].astype(float), exact):
                raise ValueError(f"{name} is not exact in single precision")
        for name, points in axes.items():
            handle.create_dataset(name, data=points, dtype="<f4").make_scale(name)
        # (the last axis of a netCDF variable is the one that varies fastest: x)
        data = handle.create_dataset("data", data=values.T, dtype=handle["material"])
        for axis, name in enumerate(reversed(axes)):
            data.dims[axis].attach_scale(handle[name])


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    write_grid(args.directory / "material-grid.nc", AXES)
    write_grid(args.directory / "material-grid-uneven.nc", UNEVEN_AXES)


if __name__ == "__main__":
    main()
