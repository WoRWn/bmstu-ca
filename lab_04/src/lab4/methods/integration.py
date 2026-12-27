from __future__ import annotations

import math


def laplace_integrand(x: float) -> float:
    return math.sqrt(2.0 / math.pi) * math.exp(-(x * x) / 2.0)


def trapezoid_rule(func, a: float, b: float, intervals: int) -> float:
    if intervals <= 0:
        raise ValueError('Число интервалов должно быть положительным')
    h = (b - a) / intervals
    total = 0.5 * (func(a) + func(b))
    for i in range(1, intervals):
        total += func(a + i * h)
    return total * h


def midpoint_rule(func, a: float, b: float, intervals: int) -> float:
    if intervals <= 0:
        raise ValueError('Число интервалов должно быть положительным')
    h = (b - a) / intervals
    total = 0.0
    for i in range(intervals):
        total += func(a + (i + 0.5) * h)
    return total * h


def simpson_rule(func, a: float, b: float, intervals: int) -> float:
    if intervals <= 0:
        raise ValueError('Число интервалов должно быть положительным')
    if intervals % 2 == 1:
        intervals += 1
    h = (b - a) / intervals
    total = func(a) + func(b)
    for i in range(1, intervals):
        weight = 4 if i % 2 == 1 else 2
        total += weight * func(a + i * h)
    return total * h / 3.0


def laplace_function(x: float, method: str = 'simpson', intervals: int = 400) -> float:
    if x == 0.0:
        return 0.0
    sign = 1.0 if x >= 0 else -1.0
    left = 0.0
    right = abs(x)
    if method == 'trapezoid':
        value = trapezoid_rule(laplace_integrand, left, right, intervals)
    elif method == 'midpoint':
        value = midpoint_rule(laplace_integrand, left, right, intervals)
    elif method == 'simpson':
        value = simpson_rule(laplace_integrand, left, right, intervals)
    else:
        raise ValueError('Неизвестный метод интегрирования')
    return sign * value
