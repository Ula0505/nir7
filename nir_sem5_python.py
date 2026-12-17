import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

# столбцы text_V.csv: x, y, rho, u, v, p (пустые строки между столбцами сетки пропускаются)
filename = "text_V.csv"
data = pd.read_csv(filename, sep='\t', header=None, names=['x', 'y', 'rho', 'u', 'v', 'p'])

plt.rcParams['font.family'] = 'serif'
plt.rcParams['font.serif'] = ['Times New Roman']
plt.rcParams['font.size'] = 22

# восстанавливаем двумерные массивы: первый индекс - по x, второй - по y
x = np.unique(data['x'].values)
y = np.unique(data['y'].values)
nx = len(x)
ny = len(y)

rho = data['rho'].values.reshape(nx, ny)
u = data['u'].values.reshape(nx, ny)
v = data['v'].values.reshape(nx, ny)
p = data['p'].values.reshape(nx, ny)

plt.figure(figsize=(9, 10))

# давление - цветом (транспонируем: pcolormesh ждёт массив [y][x])
pm = plt.pcolormesh(x, y, p.T, cmap='jet', shading='nearest')
plt.colorbar(pm, orientation='horizontal', pad=0.1, shrink=0.6, aspect=30)

# плотность - 29 изолиний от 0.25 до 3.05 с шагом 0.1
levels = np.arange(0.25, 3.05 + 1e-9, 0.1)
plt.contour(x, y, rho.T, levels=levels, colors='k', linewidths=0.5)

# скорость - стрелки на прореженной сетке
s = 25
plt.quiver(x[::s], y[::s], u[::s, ::s].T, v[::s, ::s].T,
           angles='xy', scale_units='xy', scale=12, width=0.002)

plt.xlim(0, 1)
plt.ylim(0, 1)
plt.gca().set_aspect('equal')
plt.xlabel(r"$x$")
plt.ylabel(r"$y$")

plt.tight_layout()
plt.savefig("case6.png", dpi=200)
plt.show()