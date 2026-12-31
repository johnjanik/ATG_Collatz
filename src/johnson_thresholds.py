"""Integer inputs to the C++ census, including all 0.74m floor tests."""

from post_mark import ceil_power3, half_cut, high_cut


def radius(m, a, b):
    x = 0
    for j in range(a * m // b, -1, -1):
        if (x + (1 << j)) ** b <= 1 << (a * m):
            x += 1 << j
    return x


if __name__ == "__main__":
    for m in range(18, 29, 2):
        print(m, radius(m, 37, 100), radius(m, 99, 250), high_cut(m), half_cut(m))
        for j in range(4 * m + 1):
            print(ceil_power3(j), (ceil_power3(max(0, 50 * j - 37 * m)) + 49) // 50)
