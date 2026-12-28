#!/usr/bin/env python3
# takum_log_constants_gen.py: the table of include/sw/universal/number/takum/math/constants/takum_log_constants.hpp
#
# Each constant X is stored as its logarithmic value l = 2 ln X = c + N / 2^63, with c = floor(l) and
# N the fraction ROUNDED TO ODD at 2^-63: truncated, with the last bit set when anything was dropped.
# The codec rounds N once more, to the target's p <= 61 fraction bits, and a round-to-odd value at
# p + 2 or more bits rounds to nearest exactly as the real l does (#2335). The table used to hold
# l rounded to nearest at 2^-62, and that second rounding was wrong where p reaches 60 and 61:
# ln3 at takum_log<63,3> came out 1 ulp low.
#
# Usage: python3 tools/generators/takum_log_constants_gen.py   (needs mpmath)
import mpmath

mpmath.mp.prec = 400
Q = 63

def entries():
    pi = mpmath.pi
    sqrt = mpmath.sqrt
    ln = mpmath.log
    return [
        ('pi_4', pi / 4, 'pi/4'), ('pi_3', pi / 3, 'pi/3'), ('pi_2', pi / 2, 'pi/2'),
        ('3pi_4', 3 * pi / 4, '3*pi/4'), ('pi', pi, 'pi'), ('2pi', 2 * pi, '2*pi'),
        ('3pi', 3 * pi, '3*pi'), ('4pi', 4 * pi, '4*pi'),
        None,
        ('4_pi', 4 / pi, '4/pi'), ('3_pi', 3 / pi, '3/pi'), ('2_pi', 2 / pi, '2/pi'),
        ('1_pi', 1 / pi, '1/pi'), ('2_sqrtpi', 2 / sqrt(pi), '2/sqrt(pi)'),
        None,
        ('sqrt2', sqrt(2), 'sqrt(2)'), ('1_sqrt2', 1 / sqrt(2), '1/sqrt(2)'),
        ('sqrt3', sqrt(3), 'sqrt(3)'), ('sqrt5', sqrt(5), 'sqrt(5)'),
        None,
        ('phi', (1 + sqrt(5)) / 2, 'golden ratio'), ('1_phi', 2 / (1 + sqrt(5)), '1/phi'),
        'EXACT',
        ('e_gamma', mpmath.euler, 'Euler-Mascheroni gamma'), ('log2e', 1 / ln(2), 'log2(e)'),
        ('log10e', 1 / ln(10), 'log10(e)'), ('ln2', ln(2), 'ln(2)'), ('ln3', ln(3), 'ln(3)'),
        ('ln4', ln(4), 'ln(4) == 2 ln(2)'), ('ln10', ln(10), 'ln(10)'),
    ]

def line(name, x, comment):
    l = 2 * mpmath.log(x)
    c = int(mpmath.floor(l))
    scaled = (l - c) * mpmath.mpf(2) ** Q
    N = int(mpmath.floor(scaled))
    if scaled != N:
        N |= 1                                   # round to odd: nothing below 2^-63 is lost
    assert 0 <= N < 2 ** Q
    return f'inline constexpr takum_log_constant tkml_{name:<9}= {{ {c:4d}, {N:20d}ull }};  // {comment}'

for e in entries():
    if e is None:
        print()
    elif e == 'EXACT':
        print()
        print('// Exact in this format: powers of the value base sqrt(e) have an integer l.')
        print('inline constexpr takum_log_constant tkml_e        = {    2,                    0ull };  // e       == sqrt(e)^2')
        print('inline constexpr takum_log_constant tkml_1_e      = {   -2,                    0ull };  // 1/e     == sqrt(e)^-2')
        print('inline constexpr takum_log_constant tkml_sqrt_e   = {    1,                    0ull };  // sqrt(e) == sqrt(e)^1')
        print()
    else:
        print(line(*e))
