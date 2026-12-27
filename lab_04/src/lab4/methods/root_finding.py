from __future__ import annotations


def bisection(func, left: float, right: float, eps: float = 1e-8, max_iter: int = 200) -> tuple[float, int]:
    f_left = func(left)
    f_right = func(right)
    if f_left == 0:
        return left, 0
    if f_right == 0:
        return right, 0
    if f_left * f_right > 0:
        raise ValueError('На концах интервала функция должна иметь разные знаки')
    iterations = 0
    while iterations < max_iter:
        mid = (left + right) / 2.0
        f_mid = func(mid)
        if abs(f_mid) < eps or (right - left) / 2.0 < eps:
            return mid, iterations + 1
        if f_left * f_mid < 0:
            right = mid
            f_right = f_mid
        else:
            left = mid
            f_left = f_mid
        iterations += 1
    return (left + right) / 2.0, iterations
