"""Computational checks for the on-axis estimates, off-axis disk bound and point-lens controls."""
from fractions import Fraction

from flint import acb, arb, ctx
import mpmath as mp


LAMBDA = Fraction(2, 3)


def small_budget():
    ctx.dps = 50
    lam, budget, w, cut = arb(2)/3, arb(1)/100, 3, 3
    mass = lam + budget
    g, b = mass / (2 * cut), lam / (2 * cut)
    log_r = arb(2 * cut).log()
    inner = w**2 * budget / (2 * lam) * (cut * log_r - cut + 1)
    rim = w * budget * log_r / 2
    tail = lam * (g/(1-g) + (mass/cut)/(1-g)**2 + 2*b/(1-b))
    x = arb.pi() * w
    denominator = -(-x).expm1()
    bare = (1 - lam) * (x / denominator).sqrt()
    lower = bare - inner - rim - tail
    assert inner < arb("0.227832") and rim < arb("0.026877")
    assert tail < arb("0.442438") and bare > arb("1.0233680")
    assert lower > arb("0.3262")
    return lower


def disk_bound(budget, y):
    # K=(1-lambda)R² with R fixed to the exact square root of R².
    # The registered on-axis example uses R²=300, so only y=0 is needed.
    radius_squared = budget / (1 - LAMBDA)
    assert radius_squared >= 16 and y == 0
    alpha = (1 - LAMBDA) / LAMBDA
    a = 1 - 1 / radius_squared
    return 2 * alpha / (radius_squared * a**3)  # w>=1 on the full band


def point(w, mass):
    q = 1j * w * mass / 2
    return mp.exp(mp.pi * w * mass / 4 + q * mp.log(w / 2)) * mp.gamma(1 - q)


def compact(w, mass, radius):
    a = 1 - 1j * w * mass / 2
    phase = 1j * w * radius**2 / 2
    return mp.exp(2 * a * mp.log(radius)) * mp.hyp1f1(a, 1+a, phase) / (2*a)


def ring(w, lam, budget, radius):
    frequency = w / lam
    gauge = mp.log(max(1, radius))
    outside = mp.exp(1j * frequency * budget * gauge)
    inside = mp.exp(-1j * frequency * budget * (mp.log(radius) - gauge))
    return lam * outside * point(frequency, lam+budget) + (w/1j) * (
        inside * compact(frequency, lam, radius)
        - outside * compact(frequency, lam+budget, radius)
    )


def sampled_checks(dps):
    with mp.workdps(dps):
        lam = mp.mpf(2)/3
        frequencies = [mp.mpf(x)/2 for x in range(2, 7)]
        residual = max(
            abs(mp.exp(1j*w*mp.log(lam)/2)*point(w/lam, lam) - point(w, 1))
            for w in frequencies
        )
        assert residual < mp.mpf(10)**(-dps+5)
        assert all(ring(w, mp.mpf(1), 0, mp.mpf(2)) == point(w, 1) for w in frequencies)
        values = []
        for radius, reference_mass in [(mp.mpf(1)/32, lam+1), (mp.mpf(32), lam)]:
            values.append(max(abs(ring(w, lam, 1, radius) - lam*point(w/lam, reference_mass))
                              for w in frequencies))
        return values


def offset_point(w, mass, y):
    """Point in the log-radius gauge and the shared angular unit."""
    q = acb(0, w*mass/2)
    phase = arb.pi()*w*mass/4 + q*(w/2).log()
    return phase.exp() * (1-q).gamma() * acb(0, w*y*y/2).hypgeom_1f1(q, 1)


def off_axis():
    w, lam, y_a = arb(1), arb(2)/3, arb(1)/2
    matched = offset_point(w, 1, y_a)
    same_angle = offset_point(w, 1, y_a/lam)
    gap = abs(matched) - abs(same_angle)
    assert gap > arb("0.10")
    print(f"Off-axis w=1: |F(Y=0.5)|={float(abs(matched)):.9f}, "
          f"|F(Y=0.75)|={float(abs(same_angle)):.9f}")

    shifted = offset_point(w/lam, lam, lam.sqrt()*y_a)
    alignment = acb(0, w*lam.log()/2).exp()
    # The physical B factor lambda cancels the free c = 1/lambda.
    assert abs(alignment*shifted - matched) < arb("1e-45")
    print("Off-axis w=1: aligned free-amplitude complex residual <1e-45")

def main():
    lower = small_budget()
    upper = disk_bound(Fraction(100), Fraction(0))
    assert upper < Fraction("0.00337")
    print(f"K=0.01, K/lambda=0.015, w=3: gap bound {float(lower):.9f} (>0.3262)")
    print(f"K=100, K/lambda=150, w in [1,3]: disk upper {float(upper):.9f} (<0.00337)")
    coarse, fine = sampled_checks(35), sampled_checks(55)
    with mp.workdps(55):
        assert max(abs(a - b) for a, b in zip(coarse, fine)) < mp.mpf("1e-30")
        print("Free amplitude and lambda=1 identities: five frequency checks passed")
        for label, value in zip(("1/32", "32"), fine):
            print(f"K=1 ring R={label}: sampled maximum {mp.nstr(value, 13)}")

    with mp.workdps(55):
        lam = mp.mpf(2)/3
        ratio = abs(ring(3, lam, 1, 1)) / abs(lam*point(3/lam, lam+1))
        assert mp.mpf("1.21841") < ratio < mp.mpf("1.21842")
        print(f"On-axis ring to equal-mass point, K=1, R=1, w=3: {float(ratio):.9f}")
    radius = Fraction(32)
    a = 1 - 1/radius**2 - Fraction(1, 2)/radius
    bound = 1/(radius**2 * a**3)
    assert bound < Fraction("0.00103")
    print(f"Matched off-axis R=32 disk: rigorous upper bound ~ {float(bound):.12f} (rounded)")
    nu = arb(3)/2
    m = arb(100) + arb(2)/3
    disk_floor = 150/arb(5).sqrt() - nu*(m+m.sqrt()-100)/2 - 1 - 2*m.sqrt()
    x = arb.pi()*nu*m
    point_magnitude = (x / (-(-x).expm1())).sqrt()
    assert disk_floor > arb("37.9") and point_magnitude < arb("21.8")
    print("Focusing disk >37.9; equal-mass point <21.8 at w=1")
    off_axis()


if __name__ == "__main__":
    main()
