"""中文核验稿第 10–14 节的十光子实例。运行 python zh-verification/check.py。"""

from fractions import Fraction
from itertools import combinations
from math import ceil, comb, factorial, prod


def occupation_terms(q, t):
    """逐项计算四模式的占据数和，保留表中每个中间整数。"""
    terms = []
    for k in range(q // 2 + 1):
        m = q - 2 * k
        coefficient = (-1) ** k * q * comb(q - k, k) // (q - k)
        inner_sum = sum(
            comb(m, j) ** 2 * factorial(t + j) * factorial(t + m - j)
            for j in range(m + 1)
        )
        contribution = coefficient**2 * factorial(k) ** 2 * inner_sum
        terms.append((k, m, coefficient, inner_sum, contribution))
    off_diagonal = 2 * factorial(q) * factorial(t) ** 2
    total = off_diagonal + sum(row[-1] for row in terms)
    return terms, off_diagonal, total


# 整数对表示 a + b z，其中 z 为六次本原单位根，z² = z − 1。
def multiply(left, right):
    a, b = left
    c, d = right
    return a * c - b * d, a * d + b * c + b * d


def conjugate(value):
    a, b = value
    return a + b, -b


def squared_modulus(value):
    a, b = value
    return a * a + a * b + b * b


def inner_product(x, y):
    first = multiply(conjugate(x[0]), y[0])
    second = multiply(conjugate(x[1]), y[1])
    return first[0] + second[0], first[1] + second[1]


def ten_photon_gram():
    """由空间列直接组 B。赤道列的模方为 2，极点列的模方为 1。"""
    one, zero, z = (1, 0), (0, 0), (0, 1)
    columns = [(one, zero)] * 2 + [(zero, one)] * 2
    phase = one
    for _ in range(6):
        columns.append((one, phase))
        phase = multiply(phase, z)
    return [[inner_product(x, y) for y in columns] for x in columns]


def ryser(matrix):
    """在上述整数对环中对列子集作容斥，空矩阵的积和式取 1。"""
    n = len(matrix)
    if n == 0:
        return 1, 0
    total_a, total_b = 0, 0
    for size in range(1, n + 1):
        sign = (-1) ** (n - size)
        for subset in combinations(range(n), size):
            product = (1, 0)
            for row in matrix:
                row_a = sum(row[j][0] for j in subset)
                row_b = sum(row[j][1] for j in subset)
                product = multiply(product, (row_a, row_b))
            total_a += sign * product[0]
            total_b += sign * product[1]
    return total_a, total_b


def integer_permanent(matrix):
    pairs = [[(entry, 0) for entry in row] for row in matrix]
    value, phase = ryser(pairs)
    assert phase == 0
    return value


def principal_minor_sums(matrix, norm_squared):
    """按子集大小汇总原归一化矩阵 C 的所有主子积和式。"""
    n = len(matrix)
    sums = []
    for size in range(n + 1):
        subtotal = Fraction(0)
        for subset in combinations(range(n), size):
            minor = [[matrix[i][j] for j in subset] for i in subset]
            scaling = prod(norm_squared[i] ** 2 for i in subset)
            subtotal += Fraction(integer_permanent(minor), scaling)
        sums.append(subtotal)
    return sums


def main():
    q, t = 6, 2
    n = q + 2 * t
    terms, off_diagonal, total = occupation_terms(q, t)
    print("k  m  系数  占据求和  加权贡献")
    for term in terms:
        print(*term, sep="  ")
    print(f"两个纯非对角占据贡献 {off_diagonal}，整数总和 {total}")
    matched = Fraction(total, 4**q)
    baseline = Fraction(2 * factorial(q + t) * factorial(t), 2**q)

    gram = ten_photon_gram()
    norm_squared = [gram[i][i][0] for i in range(n)]
    matrix = [[squared_modulus(entry) for entry in row] for row in gram]
    raw_a, phase = ryser(gram)
    raw_c = integer_permanent(matrix)
    assert phase == 0
    assert Fraction(raw_a, prod(norm_squared)) == baseline == 2520
    assert Fraction(raw_c, prod(norm_squared) ** 2) == matched == Fraction(137799, 32)
    print(f"容斥所得 per B = {raw_a}，per M = {raw_c}")
    print(f"归一化后 per A = {baseline}，per C = {matched}")

    scale = Fraction(2, n) ** n
    p, p0 = scale * matched, scale * baseline
    lower = Fraction(factorial(n), 2**n) / baseline
    assert lower == Fraction(45, 32)
    assert p == Fraction(137799, 312500000)
    assert p0 == Fraction(504, 1953125)
    assert p / p0 == Fraction(15311, 8960)
    trials = 25 * (p * (1 - p) + p0 * (1 - p0)) / (p - p0) ** 2
    print(f"公共因子 {scale}，单模式下界 {lower}，R = {p / p0}")
    print(f"P_pol = {p} = {float(p):.10f}，P_id = {p0} = {float(p0):.10f}")
    print(f"计数信噪比为 5 时，N = {trials}，向上取整为每种设置 {ceil(trials)} 次")

    epsilon = Fraction(1, 20)
    denominator, numerator = epsilon.denominator, epsilon.numerator
    tagged_matrix = [
        [(denominator - numerator) * matrix[i][j]
         + (numerator * norm_squared[i] ** 2 if i == j else 0)
         for j in range(n)]
        for i in range(n)
    ]
    direct_tagged = Fraction(integer_permanent(tagged_matrix),
                             denominator**n * prod(norm_squared) ** 2)
    sums = principal_minor_sums(matrix, norm_squared)
    expanded_tagged = sum((1 - epsilon) ** j * epsilon ** (n - j) * subtotal
                          for j, subtotal in enumerate(sums))
    tagged_ratio = direct_tagged / baseline
    assert direct_tagged == expanded_tagged
    assert tagged_ratio == Fraction(7589901092137095583, 6606028800000000000)
    print("各阶主子积和式之和（j = 0 到 10）")
    print(", ".join(map(str, sums)))
    print(f"ε = 1/20，整矩阵容斥与式（E17）得到相同的 R = {tagged_ratio}")


if __name__ == "__main__":
    main()
