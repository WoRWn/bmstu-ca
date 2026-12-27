import numpy as np
import math
import matplotlib.pyplot as plt
from data import tables, R, l, t0, tk, T0, px, Tx, tau, CONST

INTERPOLATION_DEGREE = 2

def NewtonInterpolation1D(x_values, y_values, x, degree):
    idx = np.argsort(np.abs(x_values - x))[:degree + 1]
    x_sel, y_sel = x_values[idx], y_values[idx]
    sorted_idx = np.argsort(x_sel)
    x_sel, y_sel = x_sel[sorted_idx], y_sel[sorted_idx]
    n = len(x_sel)
    coef = np.copy(y_sel).astype(float)
    for j in range(1, n):
        coef[j:n] = (coef[j:n] - coef[j-1:n-1]) / (x_sel[j:n] - x_sel[0:n-j])
    result = coef[-1]
    for i in range(n-2, -1, -1):
        result = result * (x - x_sel[i]) + coef[i]
    return result

def NewtonInterpolation2D(T_values, p_values, F, T, p, deg_T, deg_p):
    idx_T = np.argsort(np.abs(T_values - T))[:deg_T + 1]
    T_sel = T_values[idx_T]
    sorted_T_idx = np.argsort(T_sel)
    T_sel = T_sel[sorted_T_idx]
    actual_idx_T = idx_T[sorted_T_idx]
    intermediate_values = []
    for i in actual_idx_T:
        intermediate_values.append(NewtonInterpolation1D(p_values, F[i, :], p, deg_p))
    return NewtonInterpolation1D(T_sel, np.array(intermediate_values), T, deg_T)

def FindPressure(T, const_val):
    p_min, p_max = 0.3, 2.5 
    eps = 1e-7
    
    def get_f(p_val):
        nh_val = NewtonInterpolation2D(tables['nh']['T'], tables['nh']['p'], tables['nh']['data'], T, p_val, INTERPOLATION_DEGREE, INTERPOLATION_DEGREE)
        return nh_val - const_val

    f_min = get_f(p_min)
    f_max = get_f(p_max)
    
    if f_min * f_max > 0:
        return p_min if abs(f_min) < abs(f_max) else p_max

    while (p_max - p_min) > eps:
        p_mid = (p_min + p_max) / 2
        if get_f(p_mid) > 0:
            p_max = p_mid
        else:
            p_min = p_mid
    return (p_min + p_max) / 2

def Phi(T, p, t, R_val):
    p_lim = np.clip(p, 0.5, 2.5)
    
    sigma = NewtonInterpolation2D(tables['sigma']['T'], tables['sigma']['p'], tables['sigma']['data'], T, p_lim, INTERPOLATION_DEGREE, INTERPOLATION_DEGREE)
    c = NewtonInterpolation2D(tables['c']['T'], tables['c']['p'], tables['c']['data'], T, p_lim, INTERPOLATION_DEGREE, INTERPOLATION_DEGREE)
    q = NewtonInterpolation2D(tables['q']['T'], tables['q']['p'], tables['q']['data'], T, p_lim, INTERPOLATION_DEGREE, INTERPOLATION_DEGREE)
    
    I = NewtonInterpolation1D(tables['current']['t'], tables['current']['I'], t, INTERPOLATION_DEGREE)
    j = I / (math.pi * R_val**2)
    
    return (j**2 / sigma - q) / c

def main():
    curr_T, curr_t = T0, t0
    res = {k: [] for k in ['t', 'T', 'p', 'sigma', 'q', 'Rd', 'Fr']}

    while curr_t <= tk:
        p = FindPressure(curr_T, CONST)
        
        k1 = Phi(curr_T, p, curr_t, R)
        T_half = curr_T + (tau / 2) * k1
        p_half = FindPressure(T_half, CONST)
        k2 = Phi(T_half, p_half, curr_t + tau/2, R)
    
        p_lim = np.clip(p, 0.5, 2.5)
        sigma = NewtonInterpolation2D(tables['sigma']['T'], tables['sigma']['p'], tables['sigma']['data'], curr_T, p_lim, INTERPOLATION_DEGREE, INTERPOLATION_DEGREE)
        q = NewtonInterpolation2D(tables['q']['T'], tables['q']['p'], tables['q']['data'], curr_T, p_lim, INTERPOLATION_DEGREE, INTERPOLATION_DEGREE)
        
        res['t'].append(curr_t)
        res['T'].append(curr_T)
        res['p'].append(p)
        res['sigma'].append(sigma)
        res['q'].append(q)
        res['Rd'].append(l / (sigma * math.pi * R**2))
        res['Fr'].append(q * R / 2)

        curr_T += tau * k2
        curr_t += tau

    fig, axes = plt.subplots(3, 2, figsize=(12, 14))

    plots_cfg = [
        (res['T'], 'T(t)', 'Температура, К'),
        (res['p'], 'p(t)', 'Давление, МПа'),
        (res['sigma'], 'sigma(t)', 'Проводимость, См/см'),
        (res['q'], 'q(t)', 'Объемные потери, Вт/см³'),
        (res['Rd'], 'Rd(t)', 'Сопротивление, Ом'),
        (res['Fr'], 'Fr(t)', 'Поток излучения, Вт/см²')
    ]

    for ax, (data, title, ylabel) in zip(axes.flatten(), plots_cfg):
        ax.plot(res['t'], data, color='blue', linewidth=1.5)
        ax.set_title(title, pad=10)
        ax.set_ylabel(ylabel)
        ax.set_xlabel('Время, с')
        ax.grid(True, linestyle=':', alpha=0.8)
        ax.ticklabel_format(useOffset=False, style='sci', scilimits=(-3,3))

    plt.tight_layout(rect=[0, 0.03, 1, 0.95])
    plt.subplots_adjust(hspace=0.4, wspace=0.3) 
    plt.show()

if __name__ == "__main__":
    main()