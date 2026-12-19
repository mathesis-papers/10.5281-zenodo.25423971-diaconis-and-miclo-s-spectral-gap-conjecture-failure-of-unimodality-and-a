"""Exact rational certificate for the four-speed gap inequalities."""
from dataclasses import dataclass
from fractions import Fraction as Q


@dataclass(frozen=True)
class Interval:
    lo: Q
    hi: Q

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return Interval(self.lo - other.hi, self.hi - other.lo)

    def __mul__(self, other):
        corners = [self.lo * other.lo, self.lo * other.hi,
                   self.hi * other.lo, self.hi * other.hi]
        return Interval(min(corners), max(corners))


def point(value):
    return Interval(Q(value), Q(value))


def horner(coefficients, argument):
    result = point(0)
    for coefficient in reversed(coefficients):
        result = result * argument + coefficient
    return result


def quartic(parameter, trace):
    first = horner(list(map(point, [-2, 1, 1])), trace)
    second = horner(list(map(point, [2, -2, 0, 1])), trace)
    return [point(parameter**3),
            point(-parameter**2 * (3 + parameter) / 4) * first,
            point(parameter * (1 + parameter) / 2) * second,
            point(-(1 + 3 * parameter) / 4) * first, point(1)]


def schur(coefficients):
    bounds = []
    while len(coefficients) > 1:
        lead, const = coefficients[-1], coefficients[0]
        margin = (lead * lead - const * const).lo
        bounds.append(margin)
        coefficients = [lead * left - const * right for left, right in
                        zip(coefficients[1:], coefficients[-2::-1])]
    return bounds


def require(condition, description):
    if not condition:
        raise ArithmeticError(description)


def moment_sum(parameter, radius, windows, k):
    means = [point(1)] + [horner(list(map(point, [-2, 1, 1])), w)
                          * point(Q(1, 4)) for w in windows]
    ratio = parameter / radius
    total = point(0)
    for j in range(1, 12):
        residue = j * k % 11
        mean = means[min(residue, 11 - residue)]
        total = total + mean * mean * point(ratio**(j - 1))
    return total * point((1 - parameter) / (radius * (1 - ratio**11)))


def main():
    scale = 10**10
    numerators = [16825070656, 8308300260, -2846296766,
                  -13097214679, -19189859473]
    windows = [Interval(Q(n, scale), Q(n + 1, scale)) for n in numerators]
    cyclotomic = list(map(point, [1, 3, -3, -4, 1, 1]))
    require(all(low.hi < high.lo for low, high in zip(windows[:0:-1], windows[-2::-1])),
            'Root windows are not disjoint')
    signs = []
    for window in windows:
        left = horner(cyclotomic, point(window.lo)).lo
        right = horner(cyclotomic, point(window.hi)).lo
        require(left * right < 0, 'Missing cyclotomic sign change')
        signs.append(('-' if left < 0 else '+') + ('-' if right < 0 else '+'))
    print('Cyclotomic endpoint signs:', ' '.join(signs))
    radius = Q(239, 500)
    require(Q(3, 10)**2 < radius**3, 'Odd-order endpoint bound failed')
    print('Odd-order endpoint bound: (3/10)^2 < (239/500)^3')
    for parameter in (Q(1, 5), Q(3, 10)):
        require(0 < parameter < radius, 'Trivial-character bound failed')
        minima = [None] * 4
        for window in windows:
            scaled = [coefficient * point(radius**degree) for degree, coefficient
                      in enumerate(quartic(parameter, window))]
            for index, margin in enumerate(schur(scaled)):
                minima[index] = margin if minima[index] is None else min(minima[index], margin)
        exponents = [4, 8, 14, 28]
        require(all(margin > Q(1, 10**exponent) for margin, exponent in zip(minima, exponents)),
                f'Schur margin bound failed at a={parameter}')
        print(f'a={parameter}: minimum Schur margins exceed 10^-4, 10^-8, 10^-14, 10^-28')
        require(all(moment_sum(parameter, radius, windows, k).hi < Q(9, 10)
                    for k in range(1, 6)), 'Product bound failed')
        print(f'a={parameter}: all five weighted second moments are below 9/10')
    require(moment_sum(Q(3, 10), Q(453, 1000), windows, 1).lo > 1
            and moment_sum(Q(3, 10), Q(454, 1000), windows, 1).hi < 1,
            'Two-factor signs failed')
    print('a=3/10: W_1(453/1000)>1>W_1(454/1000)')
    middle = quartic(Q(1, 4), windows[2])
    require(horner(middle, point(-1)).lo > Q(1, 3), 'Middle left sign bound failed')
    require(horner(middle, point(-radius)).hi < -Q(1, 20000), 'Middle right sign bound failed')
    print('a=1/4, window 3: P(-1)>1/3 and P(-239/500)<-1/20000')


if __name__ == '__main__':
    main()
