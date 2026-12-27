from __future__ import annotations

from ..methods.integration import laplace_function
from ..methods.root_finding import bisection


def invert_laplace(phi_value: float, method: str = 'simpson', intervals: int = 400, eps: float = 1e-8) -> dict:
    if not -1.0 < phi_value < 1.0:
        raise ValueError('Значение функции Лапласа должно принадлежать интервалу (-1, 1)')
    if phi_value == 0.0:
        return {'x': 0.0, 'iterations': 0, 'method': method, 'intervals': intervals, 'phi': phi_value}
    target = phi_value
    sign = 1.0 if target >= 0 else -1.0
    target_abs = abs(target)
    left = 0.0
    right = 1.0
    while laplace_function(right, method=method, intervals=intervals) < target_abs:
        right *= 2.0
        if right > 16.0:
            break
    root, iterations = bisection(
        lambda x: laplace_function(x, method=method, intervals=intervals) - target_abs,
        left,
        right,
        eps=eps,
    )
    x_value = sign * root
    return {
        'x': x_value,
        'iterations': iterations,
        'method': method,
        'intervals': intervals,
        'phi': phi_value,
        'check': laplace_function(x_value, method=method, intervals=intervals),
    }
