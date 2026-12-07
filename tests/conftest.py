import pytest


def r(x, nd=1):
    """Round at the paper's printed precision.

    The paper's values were printed with Python's formatting, which rounds exact binary
    halves to even (e.g. Delta_max = 31.25 % prints as 31.2).
    """
    return float(f"{float(x):.{nd}f}")


def close(x, expected, nd=1):
    """Deterministic comparison (spec 9): round to the printed precision, then compare.

    Equivalent to |x - expected| <= 0.05 at one decimal place (half a printed unit).
    """
    return abs(r(float(x), nd) - expected) < 1e-9


@pytest.fixture(scope="session")
def mc_base():
    from desdensity import uncertainty as U

    mc, single = U.run_monte_carlo(U.BASE)
    return mc, single


@pytest.fixture(scope="session")
def mc_high():
    from desdensity import uncertainty as U

    mc, _ = U.run_monte_carlo(U.SCENARIOS["high"], single_stent=False)
    return mc
