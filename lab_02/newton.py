import numpy as np


def divided_differences(x, y):

    x = np.array(x, dtype=float)
    y = np.array(y, dtype=float)

    n = len(y)
    coef = y.copy()

    for j in range(1, n):

        coef[j:n] = (
            coef[j:n] - coef[j - 1:n - 1]
        ) / (
            x[j:n] - x[0:n - j]
        )

    return coef


def newton_polynomial(x_data, coef, x):

    n = len(coef) - 1
    result = coef[n]

    for k in range(1, n + 1):

        result = (
            coef[n - k] +
            (x - x_data[n - k]) * result
        )

    return result


def interpolate(x, y, x0):

    coef = divided_differences(x, y)

    return newton_polynomial(x, coef, x0)