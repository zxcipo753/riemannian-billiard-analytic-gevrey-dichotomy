"""Run python3 verify.py with NumPy and SciPy. No network or input files.

Only certify_box and its comparison to the printed table use exact bounds. The tensor, action and trajectory
checks use floating point. The preprint's appendix derives the bounds.
"""

from fractions import Fraction
from itertools import combinations, product
from math import atan, atanh, ceil, exp, pi, prod, sqrt, tan

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import expn


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


# Row order d=2,3,4. Column order N=128,256,512. Units of 10^(-8).
TABLE_CEILINGS = ((302624, 75434, 18845),
                  (3273594, 807450, 201185),
                  (21296992, 5150208, 1276931))


def certify_box(dim, order):
    """Rational bounds on the entire closed table, not a point grid."""
    axes = range(dim)
    wall = dim - 1
    transverse = range(wall)
    angle = Fraction(11, 7 * order)
    require(wall * angle < 1, 'small angle bound')
    lower = [Fraction(mode**2, 1 + mode**2) for mode in range(1, dim)] + [Fraction(1)]
    root_hi = [mode**2 / (mode**2 + (1 - (mode * angle)**2 / 2)**2)
               for mode in range(1, dim)]
    amin = prod(1 - root for root in root_hi)
    height2 = angle**2 / ((1 - angle**2)**2 * amin)
    upper, slope, shift, other_factors = [], [], [], []
    for axis in transverse:
        trial = (root_hi[axis] + lower[axis + 1]) / 2
        factors = prod(max(trial - lower[other], root_hi[other] - lower[axis])
                       for other in transverse if other != axis)
        other_factors.append(factors)
        slope.append(lower[axis] * (1 - lower[axis]) * factors)
        shift.append(5 * height2 * slope[axis])
        upper.append(root_hi[axis] + shift[axis])
        require(upper[axis] < trial, 'transverse first-exit bound')
    upper.append(1 / (1 - angle**2))
    slope.append(upper[wall] * prod(upper[wall] - lower[axis] for axis in transverse))

    def gap(left, right):
        return lower[max(left, right)] - upper[min(left, right)]

    small, large, reciprocal_sum = [], [], []
    for axis in axes:
        rest = [other for other in axes if other != axis]
        small.append(prod(gap(axis, other) for other in rest))
        large.append(prod(upper[max(axis, other)] - lower[min(axis, other)] for other in rest))
        reciprocal_sum.append(sum(1 / gap(axis, other) for other in rest))
    require(all(gap(left, right) > 0 for left, right in combinations(axes, 2)),
            'spectral intervals not separated')

    error, derivative = [Fraction(0)] * dim, [Fraction(0)] * dim
    for axis in transverse:
        mass_hi = lower[axis] * (1 - lower[axis])
        mass_lo = upper[axis] * (1 - upper[axis])
        scale = other_factors[axis] / (mass_lo * small[axis])
        error[axis] = scale * mass_hi * shift[axis]**2
        derivative[axis] = scale * (2 * mass_hi * shift[axis] +
                                    (1 + mass_hi * reciprocal_sum[axis]) * shift[axis]**2)

    def pair_bound(left, right):
        distance = gap(left, right)
        ends = sum((derivative[axis] + error[axis] * (reciprocal_sum[axis] + 1 / distance))
                   / distance for axis in (left, right))
        return ends + sum(error[other] / (gap(left, other) * gap(right, other))
                          for other in axes if other not in (left, right))

    curvature = max(pair_bound(*pair) for pair in combinations(axes, 2))
    require(curvature < 1, 'whole-table pinching not certified')

    def connection_row(axis):
        diagonal = max(slope[other] * (reciprocal_sum[axis] if other == axis else
                       large[axis] / (small[other] * gap(axis, other))) for other in transverse)
        off = sum(((axis != wall) * slope[other] + (other != wall) * slope[axis])
                  / gap(axis, other) for other in axes if other != axis)
        return 5 * height2 * (2 * diagonal + off)

    connection = max(connection_row(axis) for axis in axes)
    vertical = [2 * (1 - angle**2) * amin * small[axis] /
                (large[wall] * (upper[wall] - lower[axis])) for axis in transverse]
    schur = 2 * height2 * slope[wall] * reciprocal_sum[wall] + 20 * height2 * max(
        slope[axis]**2 / (gap(axis, wall)**2 * vertical[axis]) for axis in transverse)
    require(4 * connection < 1 and schur < 1, 'boundary/escape Hessian bounds')

    if dim == 3:
        amplitude = Fraction(12, 1000)
        width2 = Fraction(0)
        for axis in transverse:
            end = root_hi[axis] + amplitude * height2
            require(end < lower[axis + 1], 'open parameter box overlaps a root')
            separation = prod(lower[other] - end if other > axis else lower[axis] - root_hi[other]
                              for other in transverse if other != axis)
            width2 += amplitude * ((1 - lower[axis]) / (1 - end))**2 / (
                root_hi[axis] * (1 - root_hi[axis]) * separation)
        require(width2 < Fraction(43, 100), 'open box does not fit the caps')
    if dim in (2, 3, 4) and order in (128, 256, 512):
        column = (128, 256, 512).index(order)
        require(ceil(curvature * 10**8) == TABLE_CEILINGS[dim-2][column],
                'rounded rational bound differs from Table 1')
    return curvature, connection, schur


class Table:
    """Signed regular coordinates (v,u); momenta and metric jets are in (x,y)."""

    def __init__(self, dim, order, detune=1.0, *, span=None):
        self.dim = dim
        self.order = order
        phase = pi / (2 * order)
        self.angle = phase if span is None else span  # S, independent of winding angles
        require(order >= dim >= 2 and 0 < self.angle < 1, 'invalid nodes or axial span')
        self.roots = [tan(mode * phase)**2 / (tan(mode * phase)**2 + self.angle**2)
                      for mode in range(1, dim)]
        self.rates = [pi * mode / order for mode in range(1, dim)]
        self.rates[0] *= detune
        self.height = self.physical(dim - 1, self.angle)

    def clock(self, axis, value):
        if axis == self.dim - 1:
            return sqrt(prod(value - root for root in self.roots)) / value
        factors = prod(abs(value - root) for index, root in enumerate(self.roots) if index != axis)
        transform = 2 * atan(self.angle * sqrt(value / (1 - value))) / sqrt(value * (1 - value))
        return self.rates[axis] * sqrt(factors) / transform

    def physical(self, axis, regular):
        def density(coord):
            value = (1 / (1 - coord**2) if axis == self.dim - 1 else self.roots[axis] + coord**2)
            return 1 / self.clock(axis, value)

        return quad(density, 0, regular, epsabs=1e-15)[0]

    def chart(self, point):
        regular = []
        for axis, coord in enumerate(point):
            if axis == self.dim - 1:
                limit = self.angle
                if abs(coord) >= self.height * (1 - 1e-14):
                    regular.append(np.copysign(limit, coord))
                    continue
            else:
                limit = sqrt(((self.roots + [1])[axis + 1] - self.roots[axis]) / 2)
            result = brentq(lambda value: self.physical(axis, value) - abs(coord), 0, limit, xtol=1e-15)
            regular.append(np.copysign(result, coord))
        return np.array(regular)

    def jets(self, regular, reference):
        values = np.r_[self.roots + regular[:-1]**2, 1 / (1 - regular[-1]**2)]
        first, second = np.zeros(self.dim), np.zeros(self.dim)
        for axis, root in enumerate(self.roots):
            value = values[axis]
            rest = [value - other for index, other in enumerate(self.roots) if index != axis]
            mass = value * (1 - value)
            log_rate = (1 - 2 * value) / mass + sum(1 / diff for diff in rest)
            if reference:
                speed2 = mass * abs(prod(rest))
            else:
                argument = self.angle * sqrt(value / (1 - value))
                log_rate -= argument / (mass * (1 + argument**2) * atan(argument))
                speed2 = self.clock(axis, value)**2
            first[axis] = 2 * regular[axis] * sqrt(speed2)
            second[axis] = 2 * speed2 * (1 + (value - root) * log_rate)
        value = values[-1]
        factors = value - np.array(self.roots)
        first[-1] = 2 * regular[-1] * value * sqrt(prod(factors))
        second[-1] = 2 * prod(factors) * (2 * value - 1 + value * (value - 1) * sum(1 / factors))
        return values, first, second


def tensor(values, first, second):
    """Build all R_ij,kl = <R(e_i,e_j)e_l,e_k> without assuming diagonality on bivectors."""
    dim = len(values)
    axes = range(dim)
    pairs = list(combinations(axes, 2))
    metric = np.ones(dim)
    grad = np.zeros((dim, dim))
    hess = np.zeros((dim, dim, dim))
    identity = np.eye(dim)
    for left, right in pairs:
        distance = values[right] - values[left]
        require(distance > 0, 'spectral collision')
        diff = (identity[right] * first[right] - identity[left] * first[left]) / distance
        diff2 = np.diag(identity[right] * second[right] - identity[left] * second[left]) / distance
        for axis in (left, right):
            metric[axis] *= distance
            grad[axis] += diff
            hess[axis] += diff2 - np.outer(diff, diff)
    hess = metric[:, None, None] * (hess + grad[:, :, None] * grad[:, None, :])
    grad *= metric[:, None]
    gamma = np.empty_like(hess)
    for axis in axes:
        term = np.outer(identity[axis], grad[axis])
        gamma[axis] = (term + term.T - np.diag(grad[:, axis])) / (2 * metric[axis])
    quadratic = np.einsum('m,mij,mkl->ijkl', metric, gamma, gamma)
    full = np.empty((len(pairs), len(pairs)))
    for row, (left, right) in enumerate(pairs):
        for col, (start, end) in enumerate(pairs):
            linear = ((right == start) * hess[right, left, end] +
                      (left == end) * hess[left, right, start] -
                      (right == end) * hess[right, left, start] -
                      (left == start) * hess[left, right, end]) / 2
            curved = quadratic[left, end, right, start] - quadratic[left, start, right, end]
            full[row, col] = (linear + curved) / sqrt(metric[left] * metric[right] *
                                                     metric[start] * metric[end])
    require(np.max(abs(full - full.T)) < 1e-11, 'curvature pair symmetry')
    return metric, gamma, full


def comparison_defect(metric, jets, reference_jets):
    """Evaluate the Lamé comparison formula used in the uniform certificate."""
    values, first, second = jets
    delta = (first**2 - reference_jets[1]**2) / (4 * metric)
    delta_prime = (second - reference_jets[2]) / (2 * metric)
    axes = range(len(values))
    reciprocal = np.zeros((len(values), len(values)))
    for left, right in combinations(axes, 2):
        reciprocal[left, right] = 1 / (values[left] - values[right])
        reciprocal[right, left] = -reciprocal[left, right]

    def end_term(left, right):
        inverse = reciprocal[left, right]
        return inverse * (delta_prime[left] - delta[left] * (inverse + sum(reciprocal[left])))

    return np.diag([-end_term(left, right) - end_term(right, left)
                    - sum(delta * reciprocal[:, left] * reciprocal[:, right])
                    for left, right in combinations(axes, 2)])


def cutoff(radius2):
    excess = radius2 - 1
    if excess <= 0:
        return 0., 0., 0.
    argument = 1 / excess
    return (excess**2 * (expn(2, argument) - expn(3, argument)),
            excess * expn(2, argument), np.exp(-argument))


def audit_cutoff():
    """Check chi itself after scaling out the flat exponential, not the rounded height."""
    radius2 = 1.01
    excess = radius2 - 1
    value = cutoff(radius2)[0]
    scaled = value / (excess**4 * exp(-1 / excess))
    reference = quad(lambda shift: shift * exp(-shift) / (1 + excess * shift)**3,
                     0, np.inf, epsabs=1e-14, epsrel=1e-13)[0]
    error = abs(scaled / reference - 1)
    require(error < 1e-11, 'scaled cutoff mismatch')
    print(f'z={radius2}: chi={value:.6g}, scaled relative error={error:.3g}; '
          '1-chi rounds to 1, so the height loss is unresolved.')


def sample_points(dim):
    random = np.random.default_rng(3201 + dim)
    axis = np.zeros(dim - 1)
    for level in np.linspace(-1, 1, 7):
        yield np.r_[axis, level], abs(level) == 1
    for basis in np.eye(dim - 1):
        yield np.r_[0.5 * basis, 0.], False
    rim = brentq(lambda radius2: cutoff(radius2)[0] - 1, 1, 5)
    for radius2 in (0.25, 1., 1.01, 1.08, 1.25, 1.6, 2., 2.8, rim - 1e-6, rim):
        level = sqrt(max(0, 1 - cutoff(radius2)[0])) if radius2 != rim else 0.
        for direction in np.vstack((np.eye(dim - 1), random.normal(size=(5, dim - 1)))):
            point = np.r_[direction * sqrt(radius2) / np.linalg.norm(direction),
                          random.choice([-level, level])]
            yield point, True
            yield point * random.uniform(0.05, 0.99), False


def principal_curvatures(point, height, metric, gamma):
    radius2 = sum(point[:-1]**2) / height**2
    value, slope, second = cutoff(radius2)
    require(abs(value + (point[-1] / height)**2 - 1) < 1e-11, 'not on boundary')
    planar = np.r_[point[:-1], 0.]
    gradient = 2 * np.r_[slope * point[:-1], point[-1]]
    hess = 2 * np.diag([slope] * (len(metric) - 1) + [1.])
    hess += 4 * second * np.outer(planar, planar) / height**2
    hess -= np.einsum('m,mij->ij', gradient, gamma)
    normal = gradient / np.sqrt(metric)
    tangent = np.linalg.svd(normal[None, :])[2][1:] / np.sqrt(metric)
    return np.linalg.eigvalsh(tangent @ hess @ tangent.T) / np.linalg.norm(normal)


def finite_spectrum(values, size, name):
    values = np.asarray(values)
    require(size > 0 and values.shape == (size,) and np.all(np.isfinite(values)),
            f'incomplete or nonfinite {name}')
    return values


def audit_geometry(dim, order):
    bound, connection, schur = certify_box(dim, order)
    table = Table(dim, order)
    pair_count = dim * (dim - 1) // 2
    defect = calibration = off_diagonal = 0.
    central = -float('inf')
    minimum_ii = escape = float('inf')
    smallest, largest = float('inf'), -float('inf')
    for scaled, boundary in sample_points(dim):
        point = table.height * scaled
        regular = table.chart(point)
        reference_jets = table.jets(regular, True)
        jets = table.jets(regular, False)
        reference = tensor(*reference_jets)[2]
        metric, gamma, operator = tensor(*jets)
        predicted = comparison_defect(metric, jets, reference_jets)
        require(np.max(abs(operator - reference - predicted)) < 5e-11, 'Lamé comparison mismatch')
        reference_spectrum = finite_spectrum(np.linalg.eigvalsh(reference), pair_count,
                                             'reference spectrum')
        spectrum = finite_spectrum(np.linalg.eigvalsh(operator), pair_count, 'curvature spectrum')
        calibration = max(calibration, np.max(abs(reference_spectrum + 1)))
        smallest, largest = min(smallest, np.min(spectrum)), max(largest, np.max(spectrum))
        error = np.max(abs(spectrum + 1))
        defect = max(defect, error)
        off_diagonal = max(off_diagonal, np.max(abs(operator - np.diag(np.diag(operator)))))
        if not np.any(point[:-1]):
            central = max(central, error)
        elif point[-1] == 0 and not boundary and np.count_nonzero(point) == 1:
            pair = (int(np.argmax(abs(point))), dim - 1)
            index = list(combinations(range(dim), 2)).index(pair)
            require(operator[index, index] < -1 - 1e-9, 'wrong slice variation sign')
        hess = 2 * (np.eye(dim) - np.einsum('m,mij->ij', point, gamma))
        hessian = finite_spectrum(np.linalg.eigvalsh(hess), dim, 'escape Hessian spectrum')
        escape = min(escape, np.min(hessian))
        if boundary:
            principal = principal_curvatures(point, table.height, metric, gamma)
            principal = finite_spectrum(principal, dim - 1, 'principal curvatures')
            minimum_ii = min(minimum_ii, np.min(principal))
    extrema = [smallest, largest, defect, calibration, central, off_diagonal, escape, minimum_ii]
    require(np.all(np.isfinite(extrema)), 'empty sample or nonfinite geometry extrema')
    require(max(calibration, central, off_diagonal) < 5e-11, 'tensor calibration failed')
    require(smallest < -1 - 1e-8 and defect < float(bound), 'nonconstancy or enclosure failed')
    require(minimum_ii > 0 and escape > 0, 'sampled convexity failed')
    print(f'd={dim} N={order}: exact upper |K+1| <= {ceil(bound * 10**8) / 10**8:.8f}, '
          f'Cx={float(connection):.3g}, Schur={float(schur):.3g}')
    print(f'  sample spectrum [{smallest:.10f}, {largest:.10f}], defect={defect:.5g}, '
          f'ref={calibration:.2g}, axis={central:.2g}, offdiag={off_diagonal:.2g}, '
          f'min II={minimum_ii:.5g}, min Hess(Psi)={escape:.5g}')
    return defect


def audit_actions(dim, order, *, span=None, radius=None):
    """Check analytic quadratures; the winding solve reuses the gradient matrix."""
    table = Table(dim, order, span=span)
    if radius is None:
        radius = table.height
    roots = table.roots
    count = dim - 1
    nodes, weights = np.polynomial.legendre.leggauss(64)
    angle = (nodes + 1) * (pi / 4)
    vertical = (nodes + 1) * (table.angle / 2)
    longitudinal = 1 / (1 - vertical**2)
    powers = np.arange(count)[:, None]
    rates = np.arange(1, dim) / order
    maximum = np.zeros(3)

    def transform(value):
        return 2 * np.arctan(table.angle * np.sqrt(value / (1 - value))) / np.sqrt(value * (1 - value))

    def factors(value, parameters, skip=None):
        return prod(value - root for index, root in enumerate(parameters) if index != skip)

    for scale in (.002, .007, .011):
        offsets = [scale * radius**2 * root * (1 - root) *
                   abs(factors(root, roots, index)) for index, root in enumerate(roots)]
        turns = [root + offset for root, offset in zip(roots, offsets)]
        require(all(root < turn < limit for root, turn, limit in zip(roots, turns, roots[1:] + [1])),
                'action sample is not interlaced')
        widths = [table.physical(index, sqrt(turn - root))
                  for index, (root, turn) in enumerate(zip(roots, turns))]
        require(np.linalg.norm(widths) < radius, 'action sample outside caps')
        base = factors(longitudinal, roots)
        shifted = factors(longitudinal, turns)
        measure = weights * table.angle * longitudinal / 2
        action = 2 * np.dot(measure, np.sqrt(shifted / base))
        gradient = (longitudinal**powers) @ (measure / np.sqrt(base * shifted))
        columns = []
        for index, (root, turn) in enumerate(zip(roots, turns)):
            value = root + (turn - root) * np.sin(angle)**2
            base = abs(factors(value, roots, index))
            shifted = abs(factors(value, turns, index))
            integral = transform(value)
            clocks = np.array([table.clock(index, sample) for sample in value])
            clock_rates = clocks * integral / (pi * np.sqrt(base))
            require(np.allclose(clock_rates, rates[index], rtol=1e-12, atol=0),
                    'transverse clock rate mismatch')
            measure = weights * integral / (4 * rates[index])
            half_action = 2 * (turn - root) * np.dot(measure, np.cos(angle)**2 * np.sqrt(shifted / base))
            action += rates[index] * half_action
            sign = (-1)**(count - index)
            columns.append(sign * (value**powers) @ (measure / np.sqrt(base * shifted)))
        matrix = np.column_stack(columns)
        displacement = np.linalg.solve(2 * matrix, -gradient)
        residuals = [abs(action - 2 * atanh(table.angle)), np.max(abs(gradient + matrix @ rates)),
                     np.max(abs(2 * order * displacement - np.arange(1, dim)))]
        maximum = np.maximum(maximum, residuals)
    require(np.all(maximum < [1e-12, 1e-10, 1e-8]), 'action, gradient or winding mismatch')
    print(f'd={dim} N={order}: action error={maximum[0]:.3g}, gradient error={maximum[1]:.3g}, '
          f'quadrature winding error={maximum[2]:.3g}')


def thin_point(table, x, u):
    """Evaluate the two tube Hessians using the original y coordinate."""
    k = table.dim - 1
    roots = np.array(table.roots)
    weights = np.array([abs(prod(a - c for c in roots if c != a)) for a in roots])
    point = np.r_[x, table.physical(k, u)]
    regular = table.chart(point)
    values, first, second = table.jets(regular, False)
    metric, gamma, operator = tensor(values, first, second)
    w = values[k]
    b = atanh(u)
    db = sqrt(prod(w - roots))  # derivative in physical y
    ddb = db * first[k] * sum(1 / (w - roots)) / 2
    longitudinal = -2 * b * db * gamma[k]
    longitudinal[k, k] += 2 * (db**2 + b * ddb)
    ei = weights * (w - roots)
    norm2 = np.dot(ei, x**2)
    x2 = np.dot(weights, x**2)
    gradient = np.r_[2 * ei * x, first[k] * x2]
    radial = np.diag(np.r_[2 * ei, second[k] * x2])
    radial[:k, k] = radial[k, :k] = 2 * first[k] * weights * x
    radial -= np.einsum('m,mij->ij', gradient, gamma)
    require(np.min(np.linalg.eigvalsh(radial[:k, :k])) > 0, 'bad tube transverse block')
    cross = radial[:k, k]
    schur = radial[k, k] - cross @ np.linalg.solve(radial[:k, :k], cross)
    ratio = schur / (2 * norm2 * db**2)
    require(np.isfinite(ratio) and abs(ratio - 1) < .02, 'tube Schur expansion')
    if u:
        require(np.min(np.linalg.eigvalsh(longitudinal)) > 0, 'axial Hessian test')
    else:
        expected = np.zeros_like(longitudinal)
        expected[k, k] = 2 * db**2
        require(np.allclose(longitudinal, expected, atol=1e-15), 'middle slice Hessian')
    require(np.min(np.linalg.eigvalsh(longitudinal + radial)) > 0, 'tube escape test')
    error = np.linalg.norm(operator + np.eye(len(operator)), ord=2)
    require(np.isfinite(error), 'nonfinite defect in tube')
    return error, abs(ratio - 1)


def audit_thin_tubes():
    """Sample the first permitted N in each dimension at two independent lengths."""
    for dim in (2, 3, 4):
        for span in (.42, .72):
            table = Table(dim, dim, span=span)
            roots = table.roots
            w_end = 1 / (1 - span**2)
            max_e = max((w_end - a) * abs(prod(a - c for c in roots if c != a)) for a in roots)
            defects, schur_errors = [], []
            directions = list(np.eye(dim - 1)) + [np.arange(1., dim)]
            for delta in (.002, .001):
                radius = delta / sqrt(max_e)
                samples = [thin_point(table, radius * direction / np.linalg.norm(direction), u)
                           for direction in directions for u in (0., .5 * span, -span)]
                defects.append(max(pair[0] for pair in samples))
                schur_errors.append(max(pair[1] for pair in samples))
            require(0 < defects[1] and 3.8 < defects[0] / defects[1] < 4.2,
                    'tube curvature scale')
            print(f'Thin d=N={dim}, S={span}, length={4*dim*atanh(span):.8g}, '
                  f'defects={defects[0]:.3g}, {defects[1]:.3g}; '
                  f'maximum Schur ratio error={max(schur_errors):.3g}')
            audit_actions(dim, dim, span=span, radius=radius)


def audit_equal_rates():
    """Check the axial curvatures in Section 8 in independent physical y coordinates."""
    c = 1 / 20
    limit = 100
    for dim in (2, 3, 4, 6):
        k = dim - 1
        nodes = np.arange(1, dim, dtype=float) / (2 * k)
        masses = 1 - nodes
        integrals = np.array([
            2 * quad(lambda v: (1 - c / (1 + v*v)) / (m + v*v),
                     0, limit, epsabs=1e-13, epsrel=1e-13)[0] for m in masses])
        scaled = np.sqrt(masses) * integrals
        require(np.all(scaled > .94 * pi) and np.all(np.diff(scaled) < 0),
                'equal-winding transform ordering')
        for order in (2, 3):
            constants = (pi / (order * integrals))**2
            maximum = -np.inf
            mismatch = 0.
            for v in (0., .25, 1., 5., 100.):
                w = 1 + v*v
                gaps = w - nodes
                density = 1 - c / w
                dw = 2 * v / density
                ddw = 2 / density**2 - 4 * c * v*v / (density**3 * w**2)
                # dy/db = 1/sqrt(A(w)). Pass physical derivatives to the tensor routine.
                first = np.r_[np.zeros(k), dw * sqrt(prod(gaps))]
                second = np.r_[[2 * constants[i] * prod(abs(a - u) for u in nodes if a != u)
                                for i, a in enumerate(nodes)],
                               prod(gaps) * (ddw + .5 * dw**2 * sum(1 / gaps))]
                actual = tensor(np.r_[nodes, w], first, second)[2]
                predicted = []
                for i, j in combinations(range(dim), 2):
                    if j == k:
                        predicted.append((constants[i] - .5 * gaps[i] * ddw + .25 * dw**2)
                                         / gaps[i]**2)
                    else:
                        quotient = (constants[i] * gaps[j] - constants[j] * gaps[i]) / (nodes[j] - nodes[i])
                        predicted.append((quotient - .25 * dw**2) / (gaps[i] * gaps[j]))
                spectrum = finite_spectrum(np.linalg.eigvalsh(actual), len(predicted),
                                           'equal-winding curvature spectrum')
                maximum = max(maximum, np.max(spectrum))
                mismatch = max(mismatch, np.max(abs(actual - np.diag(predicted))))
            require(maximum < 0 and mismatch < 5e-11, 'equal-winding axis formula')
            print(f'Equal windings d={dim}, N={order}: largest sampled K={maximum:.5g}, '
                  f'axis tensor discrepancy={mismatch:.3g}')


def launch(table, parameters):
    """Four freely specified coordinates, not a point chosen on a single torus."""
    root1, root2 = table.roots
    reg1, reg2, mom1, mom2 = table.height * np.array(parameters)
    mom1 *= sqrt(root2 - root1)
    mom2 *= sqrt(root2 - root1)
    val1 = root1 + reg1**2
    val2 = root2 + reg2**2
    val3 = 1 / (1 - table.angle**2)
    kinetic = (mom1**2 / (val3 - val1) + mom2**2 / (val3 - val2)) / (val2 - val1)
    normal = sqrt((1 - kinetic) * (val3 - val1) * (val3 - val2))
    return np.array([reg1, reg2, -table.angle, mom1, mom2, normal,
                     table.physical(0, reg1), table.physical(1, reg2), -table.height])


def flow(table):
    """Hamilton equations in physical momenta; no separated invariants used."""
    root1, root2 = table.roots

    def rhs(time, state):
        reg1, reg2, vertical, mom1, mom2, normal = state[:6]
        val1 = root1 + reg1**2
        val2 = root2 + reg2**2
        val3 = 1 / (1 - vertical**2)
        gap12, gap13, gap23 = val2 - val1, val3 - val1, val3 - val2
        vel1 = mom1 / (gap12 * gap13)
        vel2 = mom2 / (gap12 * gap23)
        vel3 = normal / (gap13 * gap23)
        clock1 = table.clock(0, val1)
        clock2 = table.clock(1, val2)
        clock3 = table.clock(2, val3)
        pair12 = (mom1 * vel1 + mom2 * vel2) / gap12
        pair13 = (mom1 * vel1 + normal * vel3) / gap13
        pair23 = (mom2 * vel2 + normal * vel3) / gap23
        return [vel1 * clock1, vel2 * clock2, vel3 * clock3,
                -reg1 * clock1 * (pair12 + pair13), reg2 * clock2 * (pair12 - pair23),
                vertical * val3**2 * clock3 * (pair13 + pair23), vel1, vel2, vel3]

    return rhs


def diagnostics(table, nodes):
    """Check unit speed (2H = 1), the unforced quadratic and turns sampled at solver nodes."""
    require(np.all(np.isfinite(nodes)), 'nonfinite solver node')
    values = np.column_stack((nodes[:, :2]**2 + table.roots, 1 / (1 - nodes[:, 2]**2)))
    val1, val2, val3 = values.T
    weights = np.column_stack(((val2 - val1) * (val3 - val1), (val2 - val1) * (val3 - val2),
                               (val3 - val1) * (val3 - val2)))
    momenta2 = nodes[:, 3:6]**2
    two_h = np.sum(momenta2 / weights, axis=1)
    vandermonde = np.stack((np.ones_like(values), values, values**2), axis=2)
    rhs = momenta2 * [1, -1, 1]
    constant, linear, leading = np.linalg.solve(vandermonde, rhs[:, :, None])[:, :, 0].T
    discriminant = np.sqrt(linear**2 - 4 * constant * leading)
    roots = np.column_stack(((-linear - discriminant) / (2 * leading),
                             (-linear + discriminant) / (2 * leading)))
    offsets = (roots[0] - table.roots) / table.height**2
    require(np.all((offsets > .001) & (offsets < .012)), 'launch outside open box')
    phases = np.unwrap(np.arctan2(-nodes[:, 3:5], nodes[:, :2]), axis=0)
    require(np.max(abs(np.diff(phases, axis=0))) < pi / 2, 'coarse phase sampling')
    turns = (phases[-1] - phases[0]) / (2 * pi)
    return dict(two_h_drift=np.max(abs(two_h - 1)), roots=np.max(abs(roots - roots[0])),
                sampled_turn_error=np.max(abs(turns - [1, 2])),
                radial=np.max(np.linalg.norm(nodes[:, 6:8], axis=1)) / table.height,
                incidence=np.min(abs(nodes[:, 5]) / np.sqrt(weights[:, 2])))


def trace(table, parameters, refined=False):
    """Locate alternating cap events, not intersections with the entire boundary."""
    initial = launch(table, parameters)
    state = initial.copy()
    rhs = flow(table)
    nodes, hits = [initial[None, :]], []
    elapsed = 0.
    for bounce in range(2 * table.order):
        direction = 1 if bounce % 2 == 0 else -1

        def impact(time, current):
            return direction * current[2] - table.angle

        impact.direction = 1
        impact.terminal = True
        result = solve_ivp(rhs, (0., 5 * table.angle), state, method='DOP853', events=impact,
                           max_step=table.angle * (0.5 if refined else 2),
                           rtol=1e-13 if refined else 1e-12, atol=1e-15 if refined else 1e-14)
        require(result.status == 1 and result.t[-1] > 0, 'missing impact')
        require(np.min(direction * result.y[5]) > 0, 'longitudinal turn')
        elapsed += result.t[-1]
        nodes.append(result.y[:, 1:].T)
        state = result.y[:, -1].copy()
        state[5] *= -1
        hits.append(state)
    report = diagnostics(table, np.concatenate(nodes))
    walls = np.array(hits)
    reconstructed = np.array([[table.physical(axis, hit[axis]) for axis in range(2)]
                              for hit in walls])
    distances = np.linalg.norm(walls - initial, axis=1)
    lower = walls[1::2]
    require(np.all(walls[::2, 2] > 0) and np.all(lower[:, 2] < 0), 'wrong cap sequence')
    section = [6, 7, 3, 4]
    section_distances = np.linalg.norm(lower[:, section] - initial[section], axis=1)
    report.update(closure=distances[-1], earlier=np.min(distances[:-1]),
                  section_closure=section_distances[-1], section_earlier=np.min(section_distances[:-1]),
                  x_error=np.max(abs(walls[:, 6:8] - reconstructed)),
                  length=abs(elapsed - 4 * table.order * atanh(table.angle)),
                  wall=np.max(abs(walls[:, 8] - table.height * np.sign(walls[:, 2]))))
    require(np.all(np.isfinite(list(report.values()))), 'nonfinite trace')
    require(report['two_h_drift'] < 1e-9 and report['roots'] < 1e-8, 'invariant drift')
    require(report['x_error'] < 1e-10, 'signed and physical transverse positions disagree at hits')
    require(report['incidence'] > .9 and report['radial'] < 1 and report['wall'] < 1e-10,
            'trace not on regular wall patches')
    return report


def audit_returns(order):
    table = Table(3, order)
    seeds = list(product((-.043, .061), (-.059, .039), (-.042, .066), (-.060, .052)))
    seeds.extend([(0., .065, .083, 0.), (.080, 0., 0., -.070), (.055, -.071, 0., 0.)])
    reports = [trace(table, seed) for seed in seeds]
    refined = trace(table, seeds[0], refined=True)
    print(f'd=3: {len(seeds)} launches, {2 * order} impacts each, '
          f'expected length={4 * order * atanh(table.angle):.14f}')
    labels = {
        'two_h_drift': '2H drift', 'roots': 'root drift', 'sampled_turn_error': 'sampled turn error',
        'radial': 'radius/h at solver nodes', 'incidence': 'absolute normal speed at solver nodes',
        'closure': 'final nine-variable distance', 'earlier': 'earlier nine-variable distance',
        'section_closure': 'final lower-section distance',
        'section_earlier': 'earlier lower-section distance',
        'x_error': 'transverse position mismatch at hits',
        'length': 'length error', 'wall': 'cap height error',
    }
    for name, label in labels.items():
        reducer = min if name in ('earlier', 'section_earlier', 'incidence') else max
        print(f'  {reducer.__name__} {label}: {reducer(item[name] for item in reports):.6g}')
    for item in reports + [refined]:
        require(item['sampled_turn_error'] < 1e-8, 'sampled turns differ from (1, 2)')
        require(max(item['closure'], item['section_closure']) < 1e-7 and item['length'] < 1e-9,
                'return failed')
        require(min(item['earlier'], item['section_earlier']) > 1e-6, 'possible shorter return')
    control = trace(Table(3, order, detune=1.01), seeds[0])
    print(f"  lower section seed 1: {reports[0]['section_closure']:.4g}, "
          f"refined: {refined['section_closure']:.4g}, 1% detuned: {control['section_closure']:.4g}")
    require(min(control['closure'], control['section_closure']) > 1e-5,
            'negative control failed to distinguish nonreturn')


def main():
    audit_cutoff()
    for dim in (2, 3, 4):
        defects = []
        for order in (128, 256, 512):
            defects.append(audit_geometry(dim, order))
            audit_actions(dim, order)
        require(all(3.8 < before / after < 4.2 for before, after in zip(defects, defects[1:])),
                'unexpected defect scaling')
    audit_thin_tubes()
    audit_equal_rates()
    audit_returns(128)
    print('PASS: rational table bounds and numerical geometry, action and return checks.')


if __name__ == '__main__':
    main()
