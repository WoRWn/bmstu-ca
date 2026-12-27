from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt

from ..methods.tridiagonal import solve_tridiagonal


def solve_task3(n: int = 100, eps: float = 1e-8, max_iter: int = 100, output_dir: str | None = None) -> dict:
    if n < 2:
        raise ValueError('Число отрезков должно быть не меньше 2')
    h = 1.0 / n
    x = [i * h for i in range(n + 1)]
    y = [1.0 + 2.0 * xi for xi in x]
    history = []
    interior_size = n - 1
    for iteration in range(1, max_iter + 1):
        lower = [1.0 / h**2] * (interior_size - 1)
        diag = []
        upper = [1.0 / h**2] * (interior_size - 1)
        rhs = []
        for i in range(1, n):
            residual = (y[i - 1] - 2.0 * y[i] + y[i + 1]) / h**2 - y[i] ** 3 - x[i] ** 2
            diag.append(-2.0 / h**2 - 3.0 * y[i] ** 2)
            rhs.append(-residual)
        delta = solve_tridiagonal(lower, diag, upper, rhs)
        max_delta = 0.0
        for i in range(1, n):
            y[i] += delta[i - 1]
            max_delta = max(max_delta, abs(delta[i - 1]))
        y[0] = 1.0
        y[n] = 3.0
        history.append({'iteration': iteration, 'max_delta': max_delta})
        if max_delta < eps:
            break
    else:
        raise RuntimeError('Превышено максимальное число итераций в задаче 3')
    plot_path = None
    if output_dir is not None:
        output = Path(output_dir)
        output.mkdir(parents=True, exist_ok=True)
        plot_path = output / 'task3_plot.png'
        plt.figure(figsize=(8, 5))
        plt.plot(x, y)
        plt.xlabel('x')
        plt.ylabel('y(x)')
        plt.title('Решение краевой задачи')
        plt.grid(True)
        plt.tight_layout()
        plt.savefig(plot_path, dpi=160)
        plt.close()
    return {
        'x': x,
        'y': y,
        'iterations': history[-1]['iteration'],
        'history': history,
        'plot_path': str(plot_path) if plot_path is not None else None,
    }
