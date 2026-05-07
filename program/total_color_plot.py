import numpy as np
import matplotlib.pyplot as plt
from matplotlib.widgets import Slider, Button
import os
import argparse
from pathlib import Path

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

def load_coords(coords_file):
    """
    Загрузка координат из файла
    """
    try:
        coords = np.loadtxt(coords_file)
        if coords.ndim == 1:
            if len(coords) % 3 == 0:
                coords = coords.reshape(-1, 3)
                print(f"Загружено {len(coords)} точек из файла координат")
            else:
                print(f"Внимание: файл координат содержит {len(coords)} чисел, что не кратно 3")
                n_points = len(coords)
                coords = np.zeros((n_points, 3))
                coords[:, 0] = np.arange(n_points)
        elif coords.ndim == 2:
            if coords.shape[1] == 3:
                print(f"Загружено {len(coords)} точек из файла координат")
            else:
                print(f"Внимание: файл координат имеет размерность {coords.shape}")
                if coords.shape[1] > 3:
                    coords = coords[:, :3]
                    print(f"  Используем первые 3 столбца")
        return coords
    except Exception as e:
        print(f"Ошибка при загрузке координат: {e}")
        coords = []
        with open(coords_file, 'r') as f:
            for line in f:
                if line.strip():
                    parts = line.split()
                    if len(parts) >= 3:
                        try:
                            coords.append([float(parts[0]), float(parts[1]), float(parts[2])])
                        except:
                            pass
        if coords:
            coords = np.array(coords)
            print(f"Загружено {len(coords)} точек из файла координат (ручное чтение)")
            return coords
        else:
            raise ValueError(f"Не удалось загрузить координаты из {coords_file}")

def load_time_solution_file(solution_file):
    """
    Загрузка файла решения, где каждая строка - решение на одном временном шаге
    """
    print(f"Загрузка файла решения: {solution_file}")
    
    try:
        with open(solution_file, 'r') as f:
            lines = f.readlines()
        
        time_steps = []
        for i, line in enumerate(lines):
            if line.strip():
                values = [float(x) for x in line.strip().split()]
                if values:
                    time_steps.append(values)
        
        if time_steps:
            time_steps = np.array(time_steps)
            print(f"Загружено {time_steps.shape[0]} временных шагов, {time_steps.shape[1]} значений на шаг")
            
            lengths = [len(step) for step in time_steps]
            if len(set(lengths)) > 1:
                print(f"Внимание: строки имеют разную длину: {set(lengths)}")
                min_len = min(lengths)
                time_steps = np.array([step[:min_len] for step in time_steps])
                print(f"  Обрезано до {min_len} значений на строку")
            
            return time_steps
        else:
            print("Файл решения пуст")
            return None
            
    except Exception as e:
        print(f"Ошибка при загрузке файла решения: {e}")
        return None

def visualize_with_time_slider(coords_file, solution_file, elements_file=None, 
                               output_dir='time_layers', save_layers=False):
    """
    Визуализация с ползунком для изменения времени и возможностью сохранения каждого слоя
    """
    # Загрузка данных
    coords = load_coords(coords_file)
    n_points = len(coords)
    print(f"Загружено {n_points} точек")
    
    time_solutions = load_time_solution_file(solution_file)
    if time_solutions is None:
        print("Не удалось загрузить решения")
        return
    
    n_time_steps = time_solutions.shape[0]
    print(f"Загружено {n_time_steps} временных шагов")
    
    if time_solutions.shape[1] != n_points:
        print(f"Внимание: несоответствие размеров! Точки: {n_points}, Значений на шаг: {time_solutions.shape[1]}")
        min_size = min(n_points, time_solutions.shape[1])
        if min_size < n_points:
            coords = coords[:min_size]
        if min_size < time_solutions.shape[1]:
            time_solutions = time_solutions[:, :min_size]
        print(f"  Обрезано до {min_size} точек/значений")
        n_points = min_size
    
    # Глобальные минимум и максимум для фиксированной цветовой шкалы
    global_min = np.min(time_solutions)
    global_max = np.max(time_solutions)
    print(f"Глобальный минимум по всем шагам: {global_min:.4e}")
    print(f"Глобальный максимум по всем шагам: {global_max:.4e}")
    
    elements = None
    if elements_file:
        elements = read_elements_file(elements_file)
    
    # Создаем фигуру с расположением элементов
    fig = plt.figure(figsize=(16, 10))
    
    # Основной график - левая часть
    ax = fig.add_axes([0.005, 0.1, 0.6, 0.85], projection='3d')
    
    # Цветовая шкала
    cbar_ax = fig.add_axes([0.6, 0.1, 0.02, 0.85])
    
    # Область для элементов управления - справа
    controls_ax = fig.add_axes([0.73, 0.1, 0.2, 0.85])
    controls_ax.axis('off')
    
    # Начальный временной шаг
    current_step = 0
    current_values = time_solutions[current_step]
    
    # ---- ОДНОКРАТНАЯ ОТРИСОВКА СЕТКИ (РЕБЕР) ----
    if elements:
        edges = get_hexahedron_edges()
        for element in elements:
            if max(element) < len(coords):
                for edge in edges:
                    if edge[0] < len(element) and edge[1] < len(element):
                        i, j = element[edge[0]], element[edge[1]]
                        if i < len(coords) and j < len(coords):
                            ax.plot([coords[i, 0], coords[j, 0]], 
                                   [coords[i, 1], coords[j, 1]], 
                                   [coords[i, 2], coords[j, 2]], 
                                   'gray', linewidth=0.5, alpha=0.2)
    
    # ---- ОДНОКРАТНАЯ ОТРИСОВКА ТОЧЕК (SCATTER) ----
    scatter = ax.scatter(coords[:, 0], coords[:, 1], coords[:, 2], 
                       c=current_values, cmap='viridis', s=30, alpha=0.8, 
                       edgecolors='black', linewidth=0.3,
                       vmin=global_min, vmax=global_max)
    
    # Настройка осей
    ax.set_xlabel('X')
    ax.set_ylabel('Y')
    ax.set_zlabel('Z')
    ax.set_title(f'Временной шаг: {current_step}/{n_time_steps-1}', fontsize=14, pad=20)
    ax.grid(False)
    ax.set_box_aspect([1, 1, 1])
    
    # Цветовая шкала
    cbar = plt.colorbar(scatter, cax=cbar_ax)
    cbar.set_label('Значение функции', fontsize=12)
    
    # ---- ЭЛЕМЕНТЫ УПРАВЛЕНИЯ ----
    slider_ax = fig.add_axes([0.73, 0.8, 0.25, 0.05])
    time_slider = Slider(
        ax=slider_ax,
        label=' ',
        valmin=0,
        valmax=n_time_steps-1,
        valinit=current_step,
        valstep=1,
        orientation='horizontal'
    )
    
    button_width = 0.12
    button_height = 0.06
    button_spacing = 0.01
    button_y_start = 0.65
    
    button_ax_prev = fig.add_axes([0.73, button_y_start, button_width, button_height])
    button_prev = Button(button_ax_prev, '◄ Назад')
    
    button_ax_next = fig.add_axes([0.86, button_y_start, button_width, button_height])
    button_next = Button(button_ax_next, 'Вперед ►')
    
    button_ax_save = fig.add_axes([0.73, button_y_start - button_height - button_spacing, 
                                   button_width * 2 + 0.01, button_height])
    button_save = Button(button_ax_save, 'Сохранить текущий слой')
    
    # Информационная панель (без статистики)
    info_ax = fig.add_axes([0.73, 0.1, 0.25, 0.15])
    info_ax.axis('off')
    
    def update_info():
        info_text = f"""
        Всего шагов: {n_time_steps}
        Точек: {n_points}
        Элементов: {len(elements) if elements else 0}
        Цвет: min={global_min:.2e}, max={global_max:.2e}
        """
        info_ax.clear()
        info_ax.axis('off')
        info_ax.text(0, 1, info_text, fontsize=10, va='top', ha='left',
                    transform=info_ax.transAxes, bbox=dict(boxstyle='round', facecolor='lightblue', alpha=0.5))
    
    update_info()
    
    # ---- ФУНКЦИЯ БЫСТРОГО ОБНОВЛЕНИЯ ----
    def update_time_step(val):
        step = int(time_slider.val)
        # Обновляем только цвета точек
        scatter.set_array(time_solutions[step])
        # Обновляем заголовок
        ax.set_title(f'Временной шаг: {step}/{n_time_steps-1}', fontsize=14, pad=20)
        fig.canvas.draw_idle()
        
        # Сохранение слоя, если включено автосохранение
        if save_layers and hasattr(update_time_step, 'last_saved') and update_time_step.last_saved != step:
            save_current_layer(step, coords, time_solutions[step], elements, output_dir, global_min, global_max)
            update_time_step.last_saved = step
    
    update_time_step.last_saved = -1
    
    def prev_step(event):
        current_val = time_slider.val
        if current_val > 0:
            time_slider.set_val(current_val - 1)
    
    def next_step(event):
        current_val = time_slider.val
        if current_val < n_time_steps - 1:
            time_slider.set_val(current_val + 1)
    
    def save_current(event=None):
        step = int(time_slider.val)
        save_current_layer(step, coords, time_solutions[step], elements, output_dir, global_min, global_max)
        # Временное сообщение
        save_info_ax = fig.add_axes([0.73, 0.05, 0.25, 0.04])
        save_info_ax.axis('off')
        save_info_ax.text(0.5, 0.5, f'Сохранен шаг {step}', fontsize=10, 
                         ha='center', va='center', color='green')
        fig.canvas.draw()
        plt.pause(1.5)
        save_info_ax.remove()
        fig.canvas.draw()
    
    def save_current_layer(step, coords, values, elements, output_dir, vmin, vmax):
        os.makedirs(output_dir, exist_ok=True)
        fig_save = plt.figure(figsize=(12, 9))
        ax_save = fig_save.add_subplot(111, projection='3d')
        
        if elements:
            edges = get_hexahedron_edges()
            for element in elements:
                if max(element) < len(coords):
                    for edge in edges:
                        if edge[0] < len(element) and edge[1] < len(element):
                            i, j = element[edge[0]], element[edge[1]]
                            if i < len(coords) and j < len(coords):
                                ax_save.plot([coords[i, 0], coords[j, 0]], 
                                           [coords[i, 1], coords[j, 1]], 
                                           [coords[i, 2], coords[j, 2]], 
                                           'gray', linewidth=0.5, alpha=0.2)
        
        scatter_save = ax_save.scatter(coords[:, 0], coords[:, 1], coords[:, 2], 
                                     c=values, cmap='viridis', s=50, alpha=0.9, 
                                     edgecolors='black', linewidth=0.5,
                                     vmin=vmin, vmax=vmax)
        
        ax_save.set_xlabel('X', fontsize=12)
        ax_save.set_ylabel('Y', fontsize=12)
        ax_save.set_zlabel('Z', fontsize=12)
        ax_save.set_title(f'Временной шаг {step}', fontsize=14)
        ax_save.grid(False)
        ax_save.set_box_aspect([1, 1, 1])
        plt.colorbar(scatter_save, ax=ax_save, shrink=0.6, aspect=20, label='Значение функции')
        fig_save.text(0.02, 0.02, f'Цвет фиксирован: min={vmin:.3e}, max={vmax:.3e}', fontsize=9, transform=fig_save.transFigure)
        
        filename = os.path.join(output_dir, f'time_step_{step:04d}.png')
        plt.savefig(filename, dpi=300, bbox_inches='tight')
        plt.close(fig_save)
        print(f"Сохранен шаг {step} в {filename}")
    
    time_slider.on_changed(update_time_step)
    button_prev.on_clicked(prev_step)
    button_next.on_clicked(next_step)
    button_save.on_clicked(save_current)
    
    # Сохранение всех слоёв при запуске, если нужно
    if save_layers:
        print(f"Сохранение всех {n_time_steps} слоёв в '{output_dir}'...")
        for step in range(n_time_steps):
            save_current_layer(step, coords, time_solutions[step], elements, output_dir, global_min, global_max)
        print("Готово.")
        save_all_ax = fig.add_axes([0.73, 0.25, 0.25, 0.04])
        save_all_ax.axis('off')
        save_all_ax.text(0.5, 0.5, f'Сохранено {n_time_steps} слоев', fontsize=10, ha='center', va='center', color='green')
    
    plt.show()

def analyze_solution_file(coords_file, solution_file, elements_file=None):
    """
    Анализ файла решения (быстрый, без 3D визуализации)
    """
    coords = load_coords(coords_file)
    time_solutions = load_time_solution_file(solution_file)
    if time_solutions is None:
        return
    
    n_points = len(coords)
    n_time_steps = time_solutions.shape[0]
    min_size = min(n_points, time_solutions.shape[1])
    if min_size < n_points:
        coords = coords[:min_size]
    if min_size < time_solutions.shape[1]:
        time_solutions = time_solutions[:, :min_size]
    
    global_min = np.min(time_solutions)
    global_max = np.max(time_solutions)
    
    print("=== АНАЛИЗ ФАЙЛА РЕШЕНИЙ ===")
    print(f"Временных шагов: {n_time_steps}, узлов: {min_size}")
    print(f"Глобальный min: {global_min:.6e}, max: {global_max:.6e}, диапазон: {global_max - global_min:.6e}")
    print("\nСтатистика по избранным шагам:")
    print("Шаг |   Минимум   |   Максимум   |   Среднее   | Ст. откл.")
    print("-" * 70)
    for step in [0, n_time_steps//4, n_time_steps//2, 3*n_time_steps//4, n_time_steps-1]:
        if step < n_time_steps:
            v = time_solutions[step]
            print(f"{step:4d} | {v.min():12.6e} | {v.max():12.6e} | {v.mean():12.6e} | {v.std():12.6e}")
    
    # Графики статистики
    fig, axes = plt.subplots(2, 2, figsize=(12, 10))
    steps = np.linspace(0, n_time_steps-1, min(5, n_time_steps), dtype=int)
    for step in steps:
        axes[0, 0].plot(time_solutions[step][:100], label=f'Шаг {step}', alpha=0.7)
    axes[0, 0].set_xlabel('Индекс узла (первые 100)')
    axes[0, 0].set_ylabel('Значение')
    axes[0, 0].legend()
    axes[0, 0].grid(True, alpha=0.3)
    
    mean_vals = [time_solutions[i].mean() for i in range(n_time_steps)]
    axes[0, 1].plot(mean_vals, 'b-', linewidth=2)
    axes[0, 1].set_xlabel('Временной шаг')
    axes[0, 1].set_ylabel('Среднее')
    axes[0, 1].grid(True, alpha=0.3)
    
    max_vals = [time_solutions[i].max() for i in range(n_time_steps)]
    min_vals = [time_solutions[i].min() for i in range(n_time_steps)]
    axes[1, 0].plot(max_vals, 'r-', label='Максимум')
    axes[1, 0].plot(min_vals, 'b-', label='Минимум')
    axes[1, 0].axhline(global_max, linestyle='--', color='r', alpha=0.5, label=f'Глоб. макс {global_max:.2e}')
    axes[1, 0].axhline(global_min, linestyle='--', color='b', alpha=0.5, label=f'Глоб. мин {global_min:.2e}')
    axes[1, 0].set_xlabel('Временной шаг')
    axes[1, 0].set_ylabel('Значение')
    axes[1, 0].legend()
    axes[1, 0].grid(True, alpha=0.3)
    
    if n_points > 0:
        ax3d = fig.add_subplot(2, 2, 4, projection='3d')
        last_vals = time_solutions[-1]
        sample = np.linspace(0, n_points-1, min(500, n_points), dtype=int)
        ax3d.scatter(coords[sample, 0], coords[sample, 1], coords[sample, 2],
                    c=last_vals[sample], cmap='viridis', s=20, alpha=0.8,
                    vmin=global_min, vmax=global_max)
        ax3d.set_title(f'Последний шаг ({n_time_steps-1})')
        ax3d.set_xlabel('X'); ax3d.set_ylabel('Y'); ax3d.set_zlabel('Z')
        ax3d.set_box_aspect([1,1,1])
    
    plt.suptitle(f'Анализ: {Path(solution_file).name}')
    plt.tight_layout()
    plt.savefig('solution_analysis.png', dpi=150)
    plt.show()

def main():
    parser = argparse.ArgumentParser(description='3D визуализация решений МКЭ с временным ползунком')
    parser.add_argument('coords_file', help='Файл с координатами узлов')
    parser.add_argument('solution_file', help='Файл с решениями (каждая строка - временной шаг)')
    parser.add_argument('--elements', '-e', help='Файл с описанием элементов (опционально)')
    parser.add_argument('--output_dir', '-o', default='time_layers', 
                       help='Директория для сохранения временных слоев (по умолчанию: time_layers)')
    parser.add_argument('--save_layers', '-s', action='store_true',
                       help='Сохранить все временные слои в файлы при запуске')
    parser.add_argument('--analyze', '-a', action='store_true',
                       help='Анализировать файл решений без интерактивной визуализации')
    
    args = parser.parse_args()
    
    if not os.path.exists(args.coords_file):
        print(f"Ошибка: файл координат '{args.coords_file}' не найден")
        return
    if not os.path.exists(args.solution_file):
        print(f"Ошибка: файл решений '{args.solution_file}' не найден")
        return
    if args.elements and not os.path.exists(args.elements):
        print(f"Внимание: файл элементов '{args.elements}' не найден, работа без элементов")
        args.elements = None
    
    if args.analyze:
        analyze_solution_file(args.coords_file, args.solution_file, args.elements)
    else:
        visualize_with_time_slider(args.coords_file, args.solution_file, 
                                   args.elements, args.output_dir, args.save_layers)

if __name__ == "__main__":
    main()