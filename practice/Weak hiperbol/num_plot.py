import numpy as np
import matplotlib.pyplot as plt

def read_elements_file(elements_file):
    """
    Чтение файла с элементами в вашем формате
    """
    elements = []
    try:
        with open(elements_file, 'r') as f:
            first_line = f.readline().strip()
            num_elements = int(first_line)
            
            for i in range(num_elements):
                line = f.readline().strip()
                if line:
                    parts = line.split()
                    if len(parts) >= 8:
                        element = [int(p) for p in parts[:8]]
                        elements.append(element)
                        
        print(f"Успешно прочитано {len(elements)} элементов")
        
    except Exception as e:
        print(f"Ошибка при чтении файла элементов: {e}")
    
    return elements

def get_hexahedron_edges():
    """
    Определяет ребра для гексаэдрального элемента
    """
    edges = [
        [0, 1], [1, 3], [3, 2], [2, 0],
        [4, 5], [5, 7], [7, 6], [6, 4],
        [0, 4], [1, 5], [2, 6], [3, 7]
    ]
    return edges

def visualize_3d_mesh(coords_file, values_file, elements_file=None, output_file=None):
    """
    Визуализирует 3D сетку с раскраской по значениям функции
    """
    
    # Чтение координат
    try:
        coords = np.loadtxt(coords_file)
        if coords.ndim == 1:
            coords = coords.reshape(-1, 3)
    except:
        coords = []
        with open(coords_file, 'r') as f:
            for line in f:
                if line.strip():
                    parts = line.split()
                    if len(parts) >= 3:
                        coords.append([float(parts[0]), float(parts[1]), float(parts[2])])
        coords = np.array(coords)
    
    # Чтение значений функции
    try:
        values = np.loadtxt(values_file)
    except:
        values = []
        with open(values_file, 'r') as f:
            for line in f:
                if line.strip():
                    values.append(float(line.strip()))
        values = np.array(values)
    
    # Проверка совпадения размеров
    if len(coords) != len(values):
        print(f"Предупреждение: разное количество точек! Координаты: {len(coords)}, Значения: {len(values)}")
        min_len = min(len(coords), len(values))
        coords = coords[:min_len]
        values = values[:min_len]
    
    # Чтение элементов
    elements = []
    if elements_file:
        elements = read_elements_file(elements_file)
    
    x = coords[:, 0]
    y = coords[:, 1]
    z = coords[:, 2]
    
    # Создание 3D графика
    fig = plt.figure(figsize=(12, 8))
    ax = fig.add_subplot(111, projection='3d')
    
    # Рисуем ребра элементов
    if elements:
        print("Рисование ребер элементов...")
        edges = get_hexahedron_edges()
        
        for element in elements:
            for edge in edges:
                if edge[0] < len(element) and edge[1] < len(element):
                    i, j = element[edge[0]], element[edge[1]]
                    if i < len(coords) and j < len(coords):
                        ax.plot([coords[i, 0], coords[j, 0]], 
                               [coords[i, 1], coords[j, 1]], 
                               [coords[i, 2], coords[j, 2]], 
                               'gray', linewidth=1.5, alpha=0.3)
    
    # Рисуем точки
    scatter = ax.scatter(x, y, z, c=values, cmap='viridis', 
                        s=50, alpha=0.8, edgecolors='black', linewidth=0.5)
    
    # Добавляем подписи номеров узлов в квадратиках с белым фоном
    print("Добавление подписей узлов...")
    for i in range(len(coords)):
        ax.text(x[i], y[i], z[i], str(i), 
                color='black', 
                fontsize=8, 
                ha='center', 
                va='center',
                bbox=dict(boxstyle="round,pad=0.3", 
                         facecolor='white', 
                         alpha=0.8, 
                         edgecolor='black', 
                         linewidth=0.5))
    
    # Добавление цветовой шкалы
    # plt.colorbar(scatter, ax=ax, shrink=0.6, aspect=20)
    
    # Настройка осей
    ax.set_xlabel('X')
    ax.set_ylabel('Y')
    ax.set_zlabel('Z')
    
    # title = '3D визуализация сетки МКЭ'
    # if elements:
    #     title += f' ({len(elements)} элементов)'
    # ax.set_title(title)
    
    # Убираем линии сетки
    ax.grid(False)
    
    # Сохранение или отображение
    if output_file:
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
        print(f"График сохранен в файл: {output_file}")
    else:
        plt.show()
        
def analyze_mesh(coords_file, elements_file=None):
    """
    Анализ сетки - вывод статистики
    """
    coords = np.loadtxt(coords_file)
    if coords.ndim == 1:
        coords = coords.reshape(-1, 3)
    
    elements = []
    if elements_file:
        elements = read_elements_file(elements_file)
    
    print("=== АНАЛИЗ СЕТКИ МКЭ ===")
    print(f"Количество узлов: {len(coords)}")
    print(f"Количество элементов: {len(elements)}")
    print(f"Координаты X: min={coords[:,0].min():.3f}, max={coords[:,0].max():.3f}")
    print(f"Координаты Y: min={coords[:,1].min():.3f}, max={coords[:,1].max():.3f}")
    print(f"Координаты Z: min={coords[:,2].min():.3f}, max={coords[:,2].max():.3f}")

if __name__ == "__main__":
    import argparse
    
    parser = argparse.ArgumentParser(description='3D визуализация сетки МКЭ')
    parser.add_argument('coords_file', help='Файл с координатами')
    parser.add_argument('values_file', help='Файл со значениями функции')
    parser.add_argument('--elements', '-e', help='Файл с элементами')
    parser.add_argument('--output', '-o', help='Файл для сохранения графика')
    parser.add_argument('--analyze', '-a', action='store_true', help='Показать анализ сетки')
    
    args = parser.parse_args()
    
    if args.analyze:
        analyze_mesh(args.coords_file, args.elements)
    else:
        visualize_3d_mesh(args.coords_file, args.values_file, args.elements, args.output)