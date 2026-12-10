"""Exact checks for the canonical digit-lift obstruction."""

from math import gcd


def add(a, b):
    result = [0] * max(len(a), len(b))
    for j, coefficient in enumerate(a):
        result[j] += coefficient
    for j, coefficient in enumerate(b):
        result[j] += coefficient
    return result


def mul(a, b):
    result = [0] * (len(a) + len(b) - 1)
    for j, x in enumerate(a):
        for k, y in enumerate(b):
            result[j + k] += x * y
    return result


def evaluate(coefficients, base):
    value = 0
    for coefficient in reversed(coefficients):
        value = base * value + coefficient
    return value


def primitive(real, imaginary):
    return gcd(real, imaginary) == 1 and (real + imaginary) % 2 == 1


def main():
    checked = 0
    for base in range(5, 101, 5):
        for degree in range(1, 21):
            a = base**degree
            h1 = (a, a - 1)
            h2 = (3 * a - 1, -(3 * a - 4))
            n1 = sum(x * x for x in h1)
            n2 = sum(x * x for x in h2)
            assert primitive(*h1) and primitive(*h2)
            assert gcd(n1, n2) == 1
            real = h1[0] * h2[0] - h1[1] * h2[1]
            imaginary = h1[0] * h2[1] + h1[1] * h2[0]
            assert real == 6 * a * a - 8 * a + 4
            assert imaginary == 1 and primitive(real, imaginary)
            u = 3 * a - 2
            assert n2 - 9 * n1 == -4 * u
            assert 9 * n1 == 2 * u * u + 2 * u + 5

            x_to_d = [0] * degree + [1]
            s = [base - 1] * degree
            h1_real, h1_imag = x_to_d, s
            h2_real = s + [2]
            h2_imag_abs = h2_real.copy()
            h2_imag_abs[0] -= 3
            for digits in (h1_real, h1_imag, h2_real, h2_imag_abs):
                assert digits[-1] != 0
                assert all(0 <= digit < base for digit in digits)
            assert evaluate(h1_real, base) == h1[0]
            assert evaluate(h1_imag, base) == h1[1]
            assert evaluate(h2_real, base) == h2[0]
            assert -evaluate(h2_imag_abs, base) == h2[1]
            actual = add(
                mul(h1_real, [-x for x in h2_imag_abs]),
                mul(h1_imag, h2_real),
            )
            s_plus_three = s.copy()
            s_plus_three[0] += 3
            formula = add(mul(s_plus_three, x_to_d), mul(s, s))
            formula = add(formula, [0] * (2 * degree) + [-2])
            assert actual == formula
            assert len(actual) == 2 * degree + 1 and actual[-1] == -2
            assert evaluate(actual, base) == 1

            g1_imag = x_to_d.copy()
            g1_imag[0] = -1
            g2_real = [3 * coefficient for coefficient in x_to_d]
            g2_real[0] = -1
            g2_imag = [-3 * coefficient for coefficient in x_to_d]
            g2_imag[0] = 4
            alternative = add(mul(x_to_d, g2_imag), mul(g1_imag, g2_real))
            assert alternative[0] == 1 and not any(alternative[1:])
            checked += 1
    print(f"PASS: {checked} primitive norm-coprime digit-lift cases; "
          "full imaginary degree and alternative constant-residual lift.")


if __name__ == "__main__":
    main()
