from data import x, y, z, tables
import newton
import spline


def choose_nodes(arr, x0, n):

    size = n + 1

    index = min(
        range(len(arr)),
        key=lambda i: abs(arr[i] - x0)
    )

    left = index - size // 2
    right = left + size

    if left < 0:

        left = 0
        right = size

    if right > len(arr):

        right = len(arr)
        left = right - size

    return left, right


def interpolate3d(x0, y0, z0, nx, ny, nz, method):

    lz, rz = choose_nodes(z, z0, nz)

    z_values = []

    for zi in range(lz, rz):

        ly, ry = choose_nodes(y, y0, ny)

        y_values = []

        for yi in range(ly, ry):

            values = tables[zi][yi]

            lx, rx = choose_nodes(x, x0, nx)

            xs = x[lx:rx]
            ys = values[lx:rx]

            if method == 1:

                val = newton.interpolate(xs, ys, x0)

            elif method == 2:

                val = spline.interpolate(xs, ys, x0)

            else:

                val = newton.interpolate(xs, ys, x0)

            y_values.append(val)

        ys_nodes = y[ly:ry]

        if method == 1:

            val = newton.interpolate(
                ys_nodes,
                y_values,
                y0
            )

        elif method == 2:

            val = spline.interpolate(
                ys_nodes,
                y_values,
                y0
            )

        else:

            val = newton.interpolate(
                ys_nodes,
                y_values,
                y0
            )

        z_values.append(val)

    zs_nodes = z[lz:rz]

    if method == 1:

        result = newton.interpolate(
            zs_nodes,
            z_values,
            z0
        )

    elif method == 2:

        result = spline.interpolate(
            zs_nodes,
            z_values,
            z0
        )

    else:

        result = spline.interpolate(
            zs_nodes,
            z_values,
            z0
        )

    return result