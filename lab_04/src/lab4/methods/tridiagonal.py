from __future__ import annotations


def solve_tridiagonal(lower: list[float], diag: list[float], upper: list[float], rhs: list[float]) -> list[float]:
    n = len(diag)
    if n == 0:
        return []
    if len(rhs) != n or len(lower) != n - 1 or len(upper) != n - 1:
        raise ValueError('Некорректные размеры трёхдиагональной системы')
    c = upper[:]
    d = rhs[:]
    b = diag[:]
    for i in range(1, n):
        if abs(b[i - 1]) < 1e-15:
            raise ValueError('Нулевой диагональный элемент в методе прогонки')
        factor = lower[i - 1] / b[i - 1]
        b[i] -= factor * c[i - 1]
        d[i] -= factor * d[i - 1]
    if abs(b[-1]) < 1e-15:
        raise ValueError('Нулевой диагональный элемент в методе прогонки')
    x = [0.0] * n
    x[-1] = d[-1] / b[-1]
    for i in range(n - 2, -1, -1):
        if abs(b[i]) < 1e-15:
            raise ValueError('Нулевой диагональный элемент в методе прогонки')
        x[i] = (d[i] - c[i] * x[i + 1]) / b[i]
    return x
