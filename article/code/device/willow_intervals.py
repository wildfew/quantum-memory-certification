"""Outward, repeatable Bernoulli KL confidence limits for Willow parity counts."""
from decimal import Decimal, ROUND_FLOOR, localcontext
from functools import lru_cache
from operator import index


PLACES = 12
SCALE = 10**PLACES


def alpha_per_tail(tests):
    with localcontext() as ctx:
        ctx.prec = 55
        ctx.rounding = ROUND_FLOOR
        return Decimal("0.05") / (2 * tests)


@lru_cache(maxsize=32768)
def _upper_tick(count, shots, alpha):
    """Smallest grid point above the observation with a certified KL tail."""
    if count == shots:
        return SCALE
    inside, outside = count * SCALE // shots, SCALE
    failures = shots - count
    with localcontext() as ctx:
        ctx.prec = 55
        ctx.rounding = ROUND_FLOOR
        # Decimal.ln is correctly rounded to nearest. Step down once for a lower
        # bound even when the nearest rounded upward. Negation reverses the bound.
        threshold = alpha.ln().next_minus().copy_negate()
        while outside - inside > 1:
            tick = (inside + outside) // 2
            divergence_lower = Decimal(0)
            if count:
                ratio = Decimal(count * SCALE) / (shots * tick)
                divergence_lower = count * ratio.ln().next_minus()
            ratio = Decimal(failures * SCALE) / (shots * (SCALE - tick))
            divergence_lower += failures * ratio.ln().next_minus()
            if divergence_lower >= threshold:
                outside = tick
            else:
                inside = tick
    return outside


def kl_endpoint(count, shots, alpha, *, upper):
    count, shots = index(count), index(shots)
    if not 0 <= count <= shots or shots == 0 or not 0 < alpha < 1:
        raise ValueError("Invalid Bernoulli count, shot count or tail probability")
    ticks = _upper_tick(count, shots, alpha) if upper else SCALE - _upper_tick(shots-count, shots, alpha)
    return Decimal(f"{ticks // SCALE}.{ticks % SCALE:0{PLACES}d}")


def kl_enclosure(counts, shots, alpha, *, upper):
    return {n: kl_endpoint(n, shots, alpha, upper=upper) for n in map(index, set(counts))}
