from __future__ import annotations

import math

from .linear_algebra import solve_2x2


class NewtonSystemError(RuntimeError):
    pass


def solve_newton_system(x0: float, y0: float, eps: float = 1e-8, max_iter: int = 100) -> dict:
    x = float(x0)
    y = float(y0)
    iterations = []
    damping_steps = 0
    for step in range(1, max_iter + 1):
        if x - y <= 0:
            raise NewtonSystemError('Нарушена область определения ln(x - y)')
        f1 = 20.0 * math.log(x - y) - x - y - 6.0
        f2 = 20.0 * math.sin(0.7 * x - 0.7 * y) + 7.0 * x + 7.0 * y
        j11 = 20.0 / (x - y) - 1.0
        j12 = -20.0 / (x - y) - 1.0
        c = math.cos(0.7 * x - 0.7 * y)
        j21 = 14.0 * c + 7.0
        j22 = -14.0 * c + 7.0
        dx, dy = solve_2x2(j11, j12, j21, j22, -f1, -f2)
        lambda_factor = 1.0
        current_norm = max(abs(f1), abs(f2))
        accepted = False
        while lambda_factor > 1e-8:
            xn = x + lambda_factor * dx
            yn = y + lambda_factor * dy
            if xn - yn > 0:
                fn1 = 20.0 * math.log(xn - yn) - xn - yn - 6.0
                fn2 = 20.0 * math.sin(0.7 * xn - 0.7 * yn) + 7.0 * xn + 7.0 * yn
                next_norm = max(abs(fn1), abs(fn2))
                if next_norm < current_norm:
                    x = xn
                    y = yn
                    accepted = True
                    break
            lambda_factor *= 0.5
            damping_steps += 1
        if not accepted:
            raise NewtonSystemError('Не удалось подобрать шаг демпфирования')
        step_norm = max(abs(lambda_factor * dx), abs(lambda_factor * dy))
        iterations.append(
            {
                'iteration': step,
                'x': x,
                'y': y,
                'dx': lambda_factor * dx,
                'dy': lambda_factor * dy,
                'step_norm': step_norm,
            }
        )
        if step_norm < eps:
            return {
                'x': x,
                'y': y,
                'iterations': step,
                'history': iterations,
                'damping_steps': damping_steps,
            }
    raise NewtonSystemError('Превышено максимальное число итераций')
