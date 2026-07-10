import numpy as np
import matplotlib.pyplot as plt
import argparse


def lagrange_basis(p, xi):
    """
    Вычисляет значения базисных функций Лагранжа на [0,1] в точке xi.
    Узлы базиса: 0, 1/p, 2/p, ..., 1
    """
    nodes = [i / p for i in range(p + 1)]
    values = np.ones(p + 1)
    for i in range(p + 1):
        for j in range(p + 1):
            if i != j:
                values[i] *= (xi - nodes[j]) / (nodes[i] - nodes[j])
    return values


def read_nodes_file(filename):
    """
    Читает файл с узлами сетки.
    Формат: первая строка — количество узлов, далее координаты (по одной на строку).
    """
    with open(filename, 'r') as f:
        lines = f.readlines()
    
    num_nodes = int(lines[0].strip())
    nodes = []
    for i in range(1, len(lines)):
        line = lines[i].strip()
        if line:
            nodes.append(float(line))
    
    if len(nodes) != num_nodes:
        print(f"Предупреждение: ожидалось {num_nodes} узлов, прочитано {len(nodes)}")
    
    return np.array(nodes)


def read_solution_file(filename):
    """
    Читает файл с решениями.
    Формат: каждая строка — один временной слой (DOF через пробел).
    """
    solutions = []
    with open(filename, 'r') as f:
        for line in f:
            line = line.strip()
            if line:
                dofs = [float(x) for x in line.split()]
                solutions.append(dofs)
    
    return solutions


def visualize_1d_dg(nodes, dofs, p, ax=None, label=None, color='b',
                    show_dofs=False, show_mesh=False, alpha=1.0, linewidth=2):
    """
    Визуализация 1D DG решения.
    """
    if ax is None:
        fig, ax = plt.subplots(figsize=(10, 6))
    
    num_elements = len(nodes) - 1
    
    # Показ сетки (границы элементов)
    if show_mesh:
        for x in nodes:
            ax.axvline(x=x, color='gray', linestyle='--', alpha=0.3, linewidth=1)
    
    # Для каждого элемента строим полином отдельно
    for e in range(num_elements):
        x_left = nodes[e]
        x_right = nodes[e + 1]
        h = x_right - x_left
        
        # DOF этого элемента
        dof_start = e * (p + 1)
        dof_end = dof_start + p + 1
        elem_dofs = dofs[dof_start:dof_end]
        
        # Мелкая сетка внутри элемента для гладкой отрисовки
        xi_fine = np.linspace(0, 1, 100)
        x_fine = x_left + xi_fine * h
        
        # Вычисляем значение полинома в каждой точке
        u_fine = np.zeros_like(x_fine)
        for idx, xi in enumerate(xi_fine):
            basis = lagrange_basis(p, xi)
            u_fine[idx] = np.sum(elem_dofs * basis)
        
        # Отрисовка (каждый элемент отдельно — видны разрывы!)
        ax.plot(x_fine, u_fine, color=color, linewidth=linewidth, alpha=alpha,
                label=label if e == 0 else None)
        
        # Показ DOF как точек
        if show_dofs:
            for i in range(p + 1):
                xi = i / p
                x = x_left + xi * h
                ax.plot(x, elem_dofs[i], 'o', color=color, markersize=5, alpha=alpha)
    
    return ax


def main():
    parser = argparse.ArgumentParser(description='1D DG визуализация')
    parser.add_argument('nodes_file', help='Файл с координатами узлов (первая строка — количество)')
    parser.add_argument('solution_file', help='Файл с решениями (каждая строка — временной слой)')
    parser.add_argument('--order', '-p', type=int, default=2,
                        help='Порядок базиса (по умолчанию 2)')
    parser.add_argument('--output', '-o', help='Файл для сохранения графика')
    parser.add_argument('--title', '-t', help='Заголовок графика')
    parser.add_argument('--show-dofs', action='store_true', help='Показать DOF как точки')
    parser.add_argument('--show-mesh', action='store_true', help='Показать границы элементов')
    parser.add_argument('--exact', help='Файл с точным решением (пары x, u)')
    args = parser.parse_args()
    
    # Чтение данных
    nodes = read_nodes_file(args.nodes_file)
    solutions = read_solution_file(args.solution_file)
    
    print(f"Прочитано узлов: {len(nodes)}")
    print(f"Прочитано временных слоёв: {len(solutions)}")
    if solutions:
        print(f"DOF на слой: {len(solutions[0])}")
    
    fig, ax = plt.subplots(figsize=(10, 6))
    
    # Цветовая шкала для нескольких слоёв
    num_layers = len(solutions)
    cmap = plt.cm.viridis
    colors = [cmap(i / max(1, num_layers - 1)) for i in range(num_layers)]
    
    # Отрисовка каждого временного слоя
    for i, dofs in enumerate(solutions):
        visualize_1d_dg(nodes, dofs, args.order, ax=ax,
                        label=f'Слой {i}', color=colors[i],
                        show_dofs=args.show_dofs,
                        show_mesh=args.show_mesh and i == 0)
    
    # Точное решение (если задано)
    if args.exact:
        exact = np.loadtxt(args.exact)
        if exact.ndim == 1:
            exact = exact.reshape(-1, 2)
        ax.plot(exact[:, 0], exact[:, 1], 'r--', linewidth=2, label='Точное решение')
    
    ax.set_xlabel('x', fontsize=12)
    ax.set_ylabel('u(x)', fontsize=12)
    if args.title:
        ax.set_title(args.title, fontsize=14)
    ax.legend()
    ax.grid(True, alpha=0.3)
    
    if args.output:
        plt.savefig(args.output, dpi=300, bbox_inches='tight')
        print(f"График сохранен в файл: {args.output}")
    else:
        plt.show()


if __name__ == '__main__':
    main()