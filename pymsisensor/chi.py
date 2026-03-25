from __future__ import annotations

import math

from .params import Param


def approx_gamma(z: float) -> float:
    # Ported from cpp `chi.cpp::approx_gamma`.
    recip_e = 0.36787944117144232159552377016147  # 1/e
    twopi = 6.283185307179586476925286766559  # 2*pi
    d = 1.0 / (10.0 * z)
    d = 1.0 / ((12.0 * z) - d)
    d = (d + z) * recip_e
    d = pow(d, z)
    d *= math.sqrt(twopi / z)
    return d


def igf(s: float, z: float) -> float:
    if z < 0.0:
        return 0.0
    sc = (1.0 / s) * pow(z, s) * math.exp(-z)
    summation = 1.0
    nom = 1.0
    denom = 1.0
    # cpp uses 200 iterations
    for _ in range(200):
        nom *= z
        s += 1
        denom *= s
        summation += nom / denom
    return summation * sc


def chisqr(dof: int, cv: float) -> float:
    if cv < 0.0 or dof < 1:
        return 0.0
    k = float(dof) * 0.5
    x = cv * 0.5
    if dof == 2:
        return math.exp(-1.0 * x)
    pvalue = igf(k, x)
    if math.isnan(pvalue) or math.isinf(pvalue) or pvalue <= 1e-8:
        return 1e-14
    pvalue /= approx_gamma(k)
    return (1.0 - pvalue)


def x2_between_two(
    first_original: list[int],
    second_original: list[int],
    param: Param,
) -> float:
    # Ported from cpp `chi.cpp::X2BetweenTwo`.
    dispots = param.s_dispots
    first = list(first_original[:dispots])
    second = list(second_original[:dispots])

    if param.Normalization == 1:
        sum_first = float(sum(first))
        sum_second = float(sum(second))
        if (sum_first > sum_second) and (sum_second != 0.0):
            scale = sum_first / sum_second
            second = [int(v * scale) for v in second]
        if (sum_first <= sum_second) and (sum_first != 0.0):
            scale = sum_second / sum_first
            first = [int(v * scale) for v in first]

    exp_first = [0.0] * (dispots + 1)
    exp_second = [0.0] * (dispots + 1)

    sum_first = float(sum(first))
    sum_second = float(sum(second))
    sum_total = sum_first + sum_second

    # expected counts under null (preserving total counts for each side)
    for i in range(dispots):
        sum_both = float(first[i] + second[i])
        exp_first[i] = sum_both * sum_first / sum_total if sum_total != 0 else 0.0
        exp_second[i] = sum_both * sum_second / sum_total if sum_total != 0 else 0.0

    result = 0.0
    degree = 0
    for i in range(dispots):
        if float(first[i] + second[i]) > 0.0:
            degree += 1
        if exp_first[i]:
            diff = float(first[i]) - exp_first[i]
            result += (diff * diff) / exp_first[i]
        if exp_second[i]:
            diff = float(second[i]) - exp_second[i]
            result += (diff * diff) / exp_second[i]

    if degree == 1 or result == 0.0:
        pvalue = 1.0
    else:
        degree -= 1
        pvalue = chisqr(degree, result)

    if pvalue < 0.0:
        pvalue *= -1.0
    return pvalue

