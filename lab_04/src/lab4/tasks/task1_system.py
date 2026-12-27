from __future__ import annotations

from ..methods.newton_system import solve_newton_system


def solve_task1(initial_guess: tuple[float, float] = (1.0, -1.0), eps_values: tuple[float, ...] = (1e-2, 1e-4, 1e-6, 1e-8)) -> list[dict]:
    results = []
    for eps in eps_values:
        result = solve_newton_system(initial_guess[0], initial_guess[1], eps=eps)
        result['eps'] = eps
        results.append(result)
    return results
