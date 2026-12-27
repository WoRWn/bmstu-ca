import numpy as np


def spline_coefficients(x, y):

    n = len(x)

    a = y.copy()
    b = np.zeros(n - 1)
    c = np.zeros(n)
    d = np.zeros(n - 1)

    h = np.diff(x)

    alpha = np.zeros(n)

    for i in range(1, n - 1):

        alpha[i] = (
            3 * (a[i + 1] - a[i]) / h[i]
            - 3 * (a[i] - a[i - 1]) / h[i - 1]
        )

    l = np.ones(n)
    mu = np.zeros(n)
    z = np.zeros(n)

    for i in range(1, n - 1):

        l[i] = (
            2 * (x[i + 1] - x[i - 1])
            - h[i - 1] * mu[i - 1]
        )

        mu[i] = h[i] / l[i]

        z[i] = (
            alpha[i] - h[i - 1] * z[i - 1]
        ) / l[i]

    for j in range(n - 2, -1, -1):

        c[j] = z[j] - mu[j] * c[j + 1]

        b[j] = (
            (a[j + 1] - a[j]) / h[j]
            - h[j] * (c[j + 1] + 2 * c[j]) / 3
        )

        d[j] = (
            (c[j + 1] - c[j]) / (3 * h[j])
        )

    return a, b, c, d


def spline_value(x, a, b, c, d, x0):

    for i in range(len(x) - 1):

        if x[i] <= x0 <= x[i + 1]:

            dx = x0 - x[i]

            return (
                a[i]
                + b[i] * dx
                + c[i] * dx**2
                + d[i] * dx**3
            )


def interpolate(x, y, x0):

    x = np.array(x, dtype=float)
    y = np.array(y, dtype=float)

    a, b, c, d = spline_coefficients(x, y)

    return spline_value(x, a, b, c, d, x0)