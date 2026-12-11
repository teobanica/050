"""An order-64 real operator Hadamard and a 15-rectangle parity proof.

Run with Python 3; no packages are needed. The entries are explicit signed
permutations of four coordinates. Coordinates, row groups and column groups
are numbered from zero. The output verifies the actual operator identities.

The general test is pauli_model(order, pairings). A Pauli string is a signed
tensor product of the identity and the three Pauli matrices. In a commuting
column, the product of two Hermitian strings is another Hermitian string.
The Pauli strings up to sign form an orthogonal matrix basis. Hence a zero row
sum of products can always be paired into exactly opposite terms.

Fix one such matching for every pair of rows. In a binary vector space, take
one formal label per cell and impose v_ij + v_kj + v_il + v_kl = 0 for each
matched rectangle. Choose a basis of the quotient from the original cells
and let d be its dimension. Write c for an unknown strictly lower triangular
bilinear form on this space. On binary states x use the signed translations

    T(v) e_x = (-1)**c(v,x) e_(v+x).

Their product has sign c(v,w) relative to T(v+w). Thus involutivity, local
commutation, and the prescribed minus signs are linear equations over F_2
in the entries of c and one extra sign bit per cell.

For completeness, in any Pauli realization each rectangle identifies its
fourth cell, up to sign, with the product of the other three. All reordering
of cell operators costs at most a sign. Eliminating dependent cell labels
therefore expresses each cell as a signed ordered product of the chosen
basis cells. Their commutation signs define c and satisfy the equations.
Conversely the displayed translations realize any solution in dimension
2**d. This tests the chosen matching for any number of qubits. Failure for
one matching, or even for this whole class, cannot exclude general matrices.
"""

from collections import Counter, defaultdict
from itertools import combinations, product


# A signed permutation sends basis vector j to sign(value)*e_(abs(value)-1).
IDENTITY = (1, 2, 3, 4)
SEED = (
    (0, 2, 0, 0, 0, 3, 0, 0),
    (0, 0, 0, 15, 0, 3, 0, 0),
    (15, 0, 0, 0, 9, 0, 0, 0),
    (6, 2, 0, 0, 0, 0, 0, 0),
    (0, 0, 8, 0, 1, 1, 0, 0),
    (0, 4, 4, 12, 0, 0, 0, 0),
    (0, 0, 0, 0, 0, 0, 0, 0),
    (0, 0, 0, 0, 0, 0, 0, 0),
)
NEGATIVE = {(0, 4), (1, 3), (2, 7), (4, 1), (4, 2), (5, 1), (5, 4)}
# Each line gives two rows and two columns of the seed.
RECTANGLES = (
    (0, 1, 4, 5), (0, 3, 1, 4), (0, 4, 1, 5),
    (1, 2, 0, 3), (1, 5, 0, 4), (1, 5, 3, 5),
    (2, 3, 0, 4), (2, 4, 2, 4), (2, 4, 3, 7),
    (2, 5, 1, 2), (2, 6, 1, 7), (3, 5, 0, 1),
    (4, 5, 2, 3), (4, 5, 4, 5), (4, 6, 1, 7),
)


def negative(operator):
    return tuple(-entry for entry in operator)


def compose(left, right):
    return tuple(left[value - 1] if value > 0 else -left[-value - 1]
                 for value in right)


def pauli(label):
    flip, phase = label % 4, label // 4
    return tuple((-1) ** ((phase & state).bit_count() % 2)
                 * (1 + (flip ^ state)) for state in range(4))


def make_hadamard():
    seed = [[pauli(label) for label in row] for row in SEED]
    for i, j in NEGATIVE:
        seed[i][j] = negative(seed[i][j])
    return [[negative(seed[i][j]) if ((a & j).bit_count()
                                      + (i & b).bit_count()) % 2
             else seed[i][j]
             for j, b in product(range(8), repeat=2)]
            for i, a in product(range(8), repeat=2)]


def check_rectangles(matrix):
    visits = Counter()
    reserved = defaultdict(list)
    for i, k, j, l in RECTANGLES:
        # The seed sits in the full matrix at inner indices a=b=0.
        i, k, j, l = (8 * x for x in (i, k, j, l))
        left = compose(matrix[i][j], matrix[k][j])
        right = compose(matrix[i][l], matrix[k][l])
        assert left == negative(right)
        reserved[i, k].append((j, l))
        visits.update(product((i, k), (j, l)))
    assert len(RECTANGLES) == 15
    assert len(visits) == 30 and set(visits.values()) == {2}
    for pairs in reserved.values():
        columns = [column for pair in pairs for column in pair]
        assert len(columns) == len(set(columns))
    return reserved


def check_lines(lines, reserved):
    for line in lines:
        for entry in line:
            assert compose(entry, entry) == IDENTITY
        for a, b in combinations(set(line), 2):
            assert compose(a, b) == compose(b, a)
    for i, k in combinations(range(len(lines)), 2):
        products = [compose(a, b) for a, b in zip(lines[i], lines[k])]
        unused = set(range(len(products)))
        for j, l in reserved.get((i, k), ()):
            assert products[j] == negative(products[l])
            unused.remove(j)
            unused.remove(l)
        counts = Counter(products[j] for j in unused)
        for word, count in counts.items():
            assert counts[negative(word)] == count



def bits(vector):
    while vector:
        low = vector & -vector
        yield low.bit_length() - 1
        vector ^= low


def eliminate(pivots, equation):
    """Add a binary equation in echelon form, with its highest bit as pivot."""
    while equation:
        pivot = equation.bit_length() - 1
        if pivot not in pivots:
            pivots[pivot] = equation
            return
        equation ^= pivots[pivot]


def pauli_model(order, pairings):
    """Find a signed-Pauli model for specified column matchings, or return None.

    pairings[(i,k)] must partition the columns into pairs for all i < k.
    The return tuple (d, form, entries) describes signed permutations of 2**d
    states. For an entry (v, s), state x goes to x XOR v, with sign exponent
    s + c(v,x) modulo two. For u > t, binary position u*(u-1)//2+t of form
    is the coefficient of v_u*x_t in c(v,x).
    """
    cells = order * order
    faces = []
    label_relations = {}
    for i, k in combinations(range(order), 2):
        pairs = list(pairings[i, k])
        if sorted(j for pair in pairs for j in pair) != list(range(order)):
            raise ValueError(f"Unmatched or repeated column for rows {i}, {k}")
        for j, l in pairs:
            face = (i*order+j, k*order+j, i*order+l, k*order+l)
            faces.append(face)
            eliminate(label_relations, sum(1 << cell for cell in face))

    # Coordinate vectors of all cell labels in the quotient by face relations.
    labels = []
    dimension = 0
    for cell in range(cells):
        if cell in label_relations:
            label = 0
            for other in bits(label_relations[cell] ^ (1 << cell)):
                label ^= labels[other]
        else:
            label = 1 << dimension
            dimension += 1
        labels.append(label)

    def form_coefficients(v, w):
        coefficients = 0
        for u in bits(v):
            coefficients ^= (w & ((1 << u) - 1)) << (u * (u - 1) // 2)
        return coefficients

    # Bit zero is the constant; the next cells bits encode entry signs.
    # All higher bits are coefficients of the unknown lower triangular form.
    shift = cells + 1
    pivots = {}
    for v in labels:
        eliminate(pivots, form_coefficients(v, v) << shift)
    for i in range(order):
        for j, k in combinations(range(order), 2):
            for a, b in ((i*order+j, i*order+k), (j*order+i, k*order+i)):
                v, w = labels[a], labels[b]
                equation = form_coefficients(v, w) ^ form_coefficients(w, v)
                eliminate(pivots, equation << shift)
    for a, b, c, d in faces:
        product_sign = (form_coefficients(labels[a], labels[b])
                        ^ form_coefficients(labels[c], labels[d]))
        cell_signs = sum(1 << (cell + 1) for cell in (a, b, c, d))
        eliminate(pivots, (product_sign << shift) ^ cell_signs ^ 1)
        if 0 in pivots:
            return None

    # Fix all free parameters to zero and solve in increasing pivot order.
    solution = 1
    for pivot in sorted(pivots):
        if (pivots[pivot] & solution).bit_count() % 2:
            solution |= 1 << pivot
    entries = [(v, (solution >> (cell + 1)) & 1)
               for cell, v in enumerate(labels)]
    return dimension, solution >> shift, entries


def round_robin_pairings(order):
    """Index by infinity and Z_(order-1), and use the same pairs on both sides."""
    if order < 2 or order % 2:
        raise ValueError("An even order of at least two is required")
    infinity = order - 1
    pairings = {}
    for t in range(infinity):
        matching = [(infinity, t)]
        matching.extend(((t + j) % infinity, (t - j) % infinity)
                        for j in range(1, order // 2))
        for i, k in matching:
            pairings[tuple(sorted((i, k)))] = matching
    return pairings


if __name__ == "__main__":
    matrix = make_hadamard()
    reserved = check_rectangles(matrix)
    check_lines(matrix, reserved)
    check_lines(list(zip(*matrix)), {})
    print("Order 64, K = 4. Every entry is a self-adjoint involution.")
    print("All row and column commutators and both Gram identities verified.")
    print("15 prescribed cancellations extend to complete row-pair matchings.")
    print("Each of 30 cells occurs twice: a scalar signing would give 1 = -1.")
    for order in (4, 8, 12, 16, 20, 28):
        found = pauli_model(order, round_robin_pairings(order)) is not None
        print(f"Same round-robin pairs, order {order}: signed Pauli model = {found}")
