import numpy as np
from random import randint, uniform

def create_point(x, y, z=0, weight=1):
    return {'x': float(x), 'y': float(y), 'z': float(z), 'weight': float(weight)}

def generate_table_1d(f, start_x, end_x, amount):
    data_table = []
    x_values = np.linspace(start_x, end_x, amount)
    
    for x in x_values:
        noise = uniform(-0.5, 0.5)
        data_table.append(create_point(x, f(x) + noise, 0, randint(1, 5)))
    
    return data_table

def generate_table_2d(f, start_x, end_x, start_y, end_y, amount_x, amount_y):
    data_table = []
    x_values = np.linspace(start_x, end_x, amount_x)
    y_values = np.linspace(start_y, end_y, amount_y)

    for i in range(amount_x):
        for j in range(amount_y):
            noise = uniform(-0.5, 0.5)
            data_table.append(create_point(x_values[i], y_values[j], 
                                         f(x_values[i], y_values[j]) + noise, 
                                         randint(1, 10)))

    return data_table

def generate_table_from_file(filename):
    table = []
    with open(filename, 'r') as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 2:
                x = float(parts[0])
                y = float(parts[1])
                weight = float(parts[2]) if len(parts) > 2 else 1.0
                table.append(create_point(x, y, 0, weight))
    return table