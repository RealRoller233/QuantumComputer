"""Small Shor order-finding demonstration using an analytic QPE sampler.

The sampler reproduces measurement probabilities of ideal phase estimation on
the modular-multiplication eigenphases. It does not construct a gate-level
state vector or model neutral-atom noise.
"""

from fractions import Fraction
from math import gcd, sqrt
from statistics import NormalDist

import numpy as np


def multiplicative_order(base, modulus):
    if gcd(base, modulus) != 1:
        return None
    value = 1
    for order in range(1, modulus + 1):
        value = value * base % modulus
        if value == 1:
            return order
    raise ValueError("order search exceeded the modulus bound")


def phase_probabilities(order, counting_bits):
    """Return ideal QPE probabilities for one uniformly mixed eigenphase set."""
    register_size = 1 << counting_bits
    outcomes = np.arange(register_size, dtype=np.float64)
    probabilities = np.zeros(register_size, dtype=np.float64)
    for phase_index in range(order):
        offset = phase_index / order - outcomes / register_size
        denominator = np.sin(np.pi * offset)
        numerator = np.sin(np.pi * order * offset)
        near_zero = np.abs(denominator) < 1e-14
        contribution = np.empty_like(outcomes)
        contribution[near_zero] = order**2
        contribution[~near_zero] = (numerator[~near_zero] / denominator[~near_zero])**2
        probabilities += contribution / (register_size * order)
    probabilities /= probabilities.sum()
    return probabilities


def recover_period(measurement, counting_bits, base, modulus):
    if measurement == 0:
        return None
    fraction = Fraction(measurement, 1 << counting_bits).limit_denominator(modulus)
    candidate = next((multiple * fraction.denominator
                      for multiple in range(1, modulus // fraction.denominator + 1)
                      if pow(base, multiple * fraction.denominator, modulus) == 1), None)
    if candidate is None:
        return None
    while candidate > 1 and candidate % 2 == 0 and pow(base, candidate // 2, modulus) == 1:
        candidate //= 2
    return candidate


def wilson95(successes, total):
    z = NormalDist().inv_cdf(0.975)
    rate = successes / total
    denominator = 1 + z * z / total
    center = (rate + z * z / (2 * total)) / denominator
    half_width = z * sqrt(rate * (1 - rate) / total + z * z / (4 * total**2)) / denominator
    return [max(0.0, center - half_width), min(1.0, center + half_width)]


def run_shor_demo(modulus=1003, base=2, counting_bits=20, shots=4096, seed=20261215):
    if modulus < 3 or modulus % 2 == 0 or shots < 1 or counting_bits < 1:
        raise ValueError("modulus must be odd and at least 3, with positive shots and register size")
    common_factor = gcd(base, modulus)
    order = multiplicative_order(base, modulus)
    if order is None:
        return {
            "status": "factor_found_by_gcd",
            "input": modulus,
            "base": base,
            "factors": sorted([common_factor, modulus // common_factor]),
            "quantum_sampling_used": False,
        }

    probabilities = phase_probabilities(order, counting_bits)
    measurements = np.random.default_rng(seed).choice(len(probabilities), size=shots, p=probabilities)
    period_histogram = {}
    factor_hits = 0
    for measurement in measurements:
        recovered = recover_period(int(measurement), counting_bits, base, modulus)
        if recovered is None:
            continue
        period_histogram[recovered] = period_histogram.get(recovered, 0) + 1
        if recovered % 2 == 0:
            half_power = pow(base, recovered // 2, modulus)
            if half_power not in (1, modulus - 1):
                first = gcd(half_power - 1, modulus)
                second = gcd(half_power + 1, modulus)
                if first not in (1, modulus) and second not in (1, modulus):
                    factor_hits += 1

    factors = sorted({
        divisor
        for period in period_histogram
        if period % 2 == 0 and pow(base, period // 2, modulus) not in (1, modulus - 1)
        for divisor in (gcd(pow(base, period // 2, modulus) - 1, modulus),
                        gcd(pow(base, period // 2, modulus) + 1, modulus))
        if 1 < divisor < modulus
    })
    return {
        "schema": "neutral_atom/shor-analytic-qpe-demo-v1",
        "status": "success" if factors and modulus % factors[0] == 0 else "no_factor_recovered",
        "input": modulus,
        "base": base,
        "factors": factors,
        "true_order_used_to_construct_ideal_phase_distribution": order,
        "registers": {
            "counting_qubits": counting_bits,
            "work_qubits": int(np.ceil(np.log2(modulus))),
            "total_logical_qubits": counting_bits + int(np.ceil(np.log2(modulus))),
            "shots": shots,
            "seed": seed,
        },
        "period_recovery_counts": {str(key): value for key, value in sorted(period_histogram.items())},
        "factor_recovery_shots": factor_hits,
        "factor_recovery_rate": factor_hits / shots,
        "factor_recovery_wilson95": wilson95(factor_hits, shots),
        "simulation_scope": "ideal analytic phase-estimation measurement distribution; no gate-by-gate circuit simulation",
        "noise_model": "none",
        "neutral_atom_mapping": "not connected",
        "success_criterion": "recover nontrivial divisors whose product is the input modulus",
    }
