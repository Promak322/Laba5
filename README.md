import matplotlib.pyplot as plt
import math

# ============================================================
# ЛАБОРАТОРНА РОБОТА №5
# Перевірка гіпотези про нормальний розподіл
# Критерій згоди Пірсона
# Варіант 8
# ============================================================

# Початкові дані
data = [
    10.04, 10.04, 9.92, 9.95, 9.98, 10.00, 10.00, 10.01, 10.00, 9.96, 9.97,
    10.04, 10.02, 10.02, 10.04, 9.98, 10.03, 10.05, 9.96, 10.03, 9.98, 10.02,
    10.00, 9.95, 9.99, 10.01, 10.00, 10.00, 10.02, 10.02, 10.00, 9.99, 9.93,
    10.03, 10.05, 10.01, 9.99, 9.98, 10.01, 9.96, 10.04, 9.97, 10.02, 9.97,
    9.99, 9.98, 10.00, 10.05, 9.96, 9.97, 9.94, 9.98, 10.00, 9.99, 10.01,
    10.04, 10.04, 10.00, 10.04, 10.03, 9.94, 10.03, 10.03, 9.93, 10.03, 10.02,
    9.98
]

n = len(data)
alpha = 0.05

print("ЛАБОРАТОРНА РОБОТА №5")
print("Варіант 8")
print("Кількість спостережень n =", n)


# ============================================================
# КРОК 1–2. ІНТЕРВАЛЬНИЙ ВАРІАЦІЙНИЙ РЯД
# ТАБЛИЦЯ 4.1
# ============================================================

xmin = min(data)
xmax = max(data)
R = xmax - xmin

K = round(1 + 3.322 * math.log10(n))
h = math.ceil((R / K) * 100) / 100

a0 = math.floor(xmin / h) * h

# Формуємо 7 інтервалів
edges = [round(a0 + i * h, 2) for i in range(K + 1)]

frequencies = []

for i in range(K):
    left = edges[i]
    right = edges[i + 1]

    if i == K - 1:
        count = sum(left <= x <= right for x in data)
    else:
        count = sum(left <= x < right for x in data)

    frequencies.append(count)

midpoints = [
    (edges[i] + edges[i + 1]) / 2
    for i in range(K)
]

print("\nКрок 1. Розмах варіації")
print(f"xmin = {xmin:.2f}")
print(f"xmax = {xmax:.2f}")
print(f"R = {R:.2f}")

print("\nКрок 2. Групування вибірки")
print(f"K = {K}")
print(f"h = {h:.2f}")


print("\nТАБЛИЦЯ 4.1 — Інтервальний варіаційний ряд")
print("-" * 100)

print(f"{'Інтервал':<18}", end="")
for i in range(K):
    print(f"{edges[i]:.2f}–{edges[i+1]:.2f}".center(11), end="")
print()

print(f"{'Частота ni':<18}", end="")
for value in frequencies:
    print(f"{value}".center(11), end="")
print()

print(f"{'Середина xi':<18}", end="")
for value in midpoints:
    print(f"{value:.2f}".center(11), end="")
print()

print("-" * 100)
print("Контроль: Σni =", sum(frequencies), "= n")


# ============================================================
# КРОК 3. ЧИСЛОВІ ХАРАКТЕРИСТИКИ
# ТАБЛИЦЯ 4.2
# ============================================================

products_1 = [
    frequencies[i] * midpoints[i]
    for i in range(K)
]

products_2 = [
    frequencies[i] * midpoints[i] ** 2
    for i in range(K)
]

sum_nx = sum(products_1)
sum_nx2 = sum(products_2)

mean = sum_nx / n
variance = sum_nx2 / n - mean ** 2
sigma = math.sqrt(variance)

print("\nКрок 3. Числові характеристики")

print("\nТАБЛИЦЯ 4.2 — Розрахункова таблиця")
print("-" * 78)

print(
    f"{'Середина xi':>14}"
    f"{'Частота ni':>14}"
    f"{'ni * xi':>18}"
    f"{'ni * xi²':>20}"
)

for i in range(K):
    print(
        f"{midpoints[i]:>14.2f}"
        f"{frequencies[i]:>14}"
        f"{products_1[i]:>18.4f}"
        f"{products_2[i]:>20.4f}"
    )

print("-" * 78)

print(
    f"{'Σ':>14}"
    f"{sum(frequencies):>14}"
    f"{sum_nx:>18.4f}"
    f"{sum_nx2:>20.4f}"
)

print("\nВибіркове середнє:")
print(f"a = {sum_nx:.4f} / {n} = {mean:.6f}")

print("\nДисперсія:")
print(f"Dв = {variance:.8f}")

print("\nСереднє квадратичне відхилення:")
print(f"σв = {sigma:.6f}")


# ============================================================
# КРОК 4. ОБЧИСЛЕННЯ ТЕОРЕТИЧНИХ ЧАСТОТ
# ТАБЛИЦЯ 4.3
# ============================================================

def phi(z):
    """Функція стандартного нормального розподілу."""
    return 0.5 * (1 + math.erf(z / math.sqrt(2)))


def laplace(z):
    """Функція Лапласа Ф(z) = Φ(z) - 0.5."""
    if z == -math.inf:
        return -0.5
    if z == math.inf:
        return 0.5
    return phi(z) - 0.5


def normal_cdf(x):
    """Функція нормального розподілу з параметрами a та sigma."""
    if x == -math.inf:
        return 0.0
    if x == math.inf:
        return 1.0

    z = (x - mean) / sigma
    return phi(z)


# Межі інтервалів із нескінченними крайніми межами
limits = [-math.inf] + edges[1:-1] + [math.inf]

observed = []
z1_values = []
z2_values = []
F1_values = []
F2_values = []
probabilities = []
expected = []

for i in range(K):

    left = limits[i]
    right = limits[i + 1]

    # Спостережувана частота
    if left == -math.inf:
        ni = sum(x < right for x in data)
    elif right == math.inf:
        ni = sum(x >= left for x in data)
    else:
        ni = sum(left <= x < right for x in data)

    observed.append(ni)

    # Стандартизовані межі
    z1 = (
        -math.inf if left == -math.inf
        else (left - mean) / sigma
    )

    z2 = (
        math.inf if right == math.inf
        else (right - mean) / sigma
    )

    z1_values.append(z1)
    z2_values.append(z2)

    # Значення функції Лапласа
    F1 = laplace(z1)
    F2 = laplace(z2)

    F1_values.append(F1)
    F2_values.append(F2)

    # Імовірність потрапляння в інтервал
    pi = F2 - F1
    probabilities.append(pi)

    # Теоретична частота
    ni_theoretical = n * pi
    expected.append(ni_theoretical)


print("\nКрок 4. Обчислення теоретичних частот")

print("\nТАБЛИЦЯ 4.3 — Обчислення теоретичних частот")
print("-" * 125)

print(
    f"{'Інтервал':<17}"
    f"{'ni':>7}"
    f"{'z1':>12}"
    f"{'z2':>12}"
    f"{'Ф(z1)':>12}"
    f"{'Ф(z2)':>12}"
    f"{'pi':>12}"
    f"{'ni′ = n*pi':>16}"
)

for i in range(K):

    left_label = (
        "−∞" if limits[i] == -math.inf
        else f"{limits[i]:.2f}"
    )

    right_label = (
        "+∞" if limits[i + 1] == math.inf
        else f"{limits[i + 1]:.2f}"
    )

    z1_label = (
        "−∞" if z1_values[i] == -math.inf
        else f"{z1_values[i]:.4f}"
    )

    z2_label = (
        "+∞" if z2_values[i] == math.inf
        else f"{z2_values[i]:.4f}"
    )

    print(
        f"{left_label}–{right_label:<12}"
        f"{observed[i]:>7}"
        f"{z1_label:>12}"
        f"{z2_label:>12}"
        f"{F1_values[i]:>12.4f}"
        f"{F2_values[i]:>12.4f}"
        f"{probabilities[i]:>12.4f}"
        f"{expected[i]:>16.4f}"
    )

print("-" * 125)

print(
    f"{'Σ':<17}"
    f"{sum(observed):>7}"
    f"{'—':>12}"
    f"{'—':>12}"
    f"{'—':>12}"
    f"{'—':>12}"
    f"{sum(probabilities):>12.4f}"
    f"{sum(expected):>16.4f}"
)

print("\nКонтроль:")
print("Σpi =", round(sum(probabilities), 4))
print("Σni′ =", round(sum(expected), 4))


# ============================================================
# КРОК 5. ОБ'ЄДНАННЯ МАЛОЧИСЕЛЬНИХ ГРУП
# ============================================================

print("\nКрок 5. Об'єднання малочисельних груп")

print("Теоретичні частоти до об'єднання:")

for i in range(K):
    print(f"Група {i + 1}: ni′ = {expected[i]:.4f}")

# Об'єднуємо перші дві групи, оскільки їхні
# теоретичні частоти менші за 5.

merged_observed = [
    observed[0] + observed[1]
] + observed[2:]

merged_expected = [
    expected[0] + expected[1]
] + expected[2:]

merged_labels = [
    "−∞–9.96",
    "9.96–9.98",
    "9.98–10.00",
    "10.00–10.02",
    "10.02–10.04",
    "10.04–+∞"
]

print("\nПісля об'єднання кількість груп s =", len(merged_observed))


# ============================================================
# КРОК 6. ОБЧИСЛЕННЯ КРИТЕРІЮ ПІРСОНА
# ТАБЛИЦЯ 4.4
# ============================================================

differences = []
chi_components = []

for i in range(len(merged_observed)):

    difference = merged_observed[i] - merged_expected[i]

    component = difference ** 2 / merged_expected[i]

    differences.append(difference)
    chi_components.append(component)


chi_square = sum(chi_components)

print("\nКрок 6. Обчислення спостережуваного значення критерію")

print("\nТАБЛИЦЯ 4.4 — Обчислення χ²спост")
print("-" * 100)

print(
    f"{'Група':<20}"
    f"{'ni':>10}"
    f"{'ni′':>14}"
    f"{'ni – ni′':>16}"
    f"{'(ni – ni′)²/ni′':>22}"
)

for i in range(len(merged_observed)):

    print(
        f"{merged_labels[i]:<20}"
        f"{merged_observed[i]:>10}"
        f"{merged_expected[i]:>14.4f}"
        f"{differences[i]:>16.4f}"
        f"{chi_components[i]:>22.4f}"
    )

print("-" * 100)

print(
    f"{'Σ':<20}"
    f"{sum(merged_observed):>10}"
    f"{sum(merged_expected):>14.4f}"
    f"{'—':>16}"
    f"{chi_square:>22.4f}"
)


# ============================================================
# КРОК 7. КРИТИЧНА ТОЧКА ТА ВИСНОВОК
# ============================================================

s = len(merged_observed)

# Оцінено два параметри: a та sigma
df = s - 3

# Критичне значення для alpha = 0.05, df = 3
# Якщо df інше, значення потрібно змінити відповідно.
chi_critical_table = {
    1: 3.841,
    2: 5.991,
    3: 7.815,
    4: 9.488,
    5: 11.070
}

chi_critical = chi_critical_table[df]

print("\nКрок 7. Критична точка та висновок")

print(f"Число груп s = {s}")
print(f"Число ступенів вільності k = s - 3 = {df}")
print(f"Рівень значущості α = {alpha}")
print(f"χ²спост = {chi_square:.4f}")
print(f"χ²кр = {chi_critical:.4f}")

if chi_square < chi_critical:
    print("\nОскільки χ²спост < χ²кр,")
    print("немає підстав відхиляти гіпотезу H0.")
    print("Вибірка узгоджується з нормальним розподілом.")
else:
    print("\nОскільки χ²спост >= χ²кр,")
    print("гіпотезу H0 про нормальний розподіл відхиляємо.")


import matplotlib.pyplot as plt
import numpy as np

# Дані після об'єднання груп із теоретичною частотою менше 5
intervals = [
    "−∞ – 9.96",
    "9.96 – 9.98",
    "9.98 – 10.00",
    "10.00 – 10.02",
    "10.02 – 10.04",
    "10.04 – +∞"
]

observed = [7, 8, 12, 15, 14, 11]
theoretical = [
    5.7046,
    9.1817,
    14.3975,
    15.8031,
    12.1424,
    9.7707
]

x = np.arange(len(intervals))
width = 0.35

plt.figure(figsize=(10, 6))

plt.bar(x - width/2, observed, width,
        label="Спостережувані частоти (ni)")
plt.bar(x + width/2, theoretical, width,
        label="Теоретичні частоти (ni')")

plt.xlabel("Інтервали")
plt.ylabel("Частота")
plt.title("Спостережувані та теоретичні частоти")
plt.xticks(x, intervals, rotation=20)
plt.legend()
plt.grid(axis="y", linestyle="--", alpha=0.5)

plt.tight_layout()
plt.show()
