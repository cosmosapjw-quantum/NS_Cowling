"""Exact finite-polynomial test of LFA gr-qc/0210102v1 Appendix A (A5)–(A9)."""
from fractions import Fraction
import json


def source_product(b, f):
    # Coefficient at index zero is twice the constant-mode coefficient in A3/A4.
    def value(i):
        return b[i] if i < len(b) else 0
    return [sum((value(i+j)+(value(abs(i-j)) if j else 0))*fj
                for j,fj in enumerate(f))/Fraction(2)
            for i in range(len(b)+len(f)-1)]


def radial_derivative(f):
    # Returns coefficients of R*d/dr of the regularized radial polynomial.
    d = [0]*(len(f)+1)
    for i in reversed(range(len(f)-1)):
        d[i] = d[i+2]+4*(i+1)*f[i+1]
    return d[:len(f)]


def mode(i):
    return [0]*i + [2 if i == 0 else 1]


def summed(a, b):
    return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0)
            for i in range(max(len(a),len(b)))]


def run():
    total = 0
    for i in range(9):
        for j in range(9):
            b, f = mode(i), mode(j)
            exact = [v/Fraction(2) for v in summed(mode(i+j),mode(abs(i-j)))]
            product = source_product(b,f)
            if product != exact:
                raise AssertionError((i,j,"product"))
            expected = summed(source_product(radial_derivative(b),f),
                              source_product(b,radial_derivative(f)))
            if radial_derivative(product) != expected:
                raise AssertionError((i,j,"product derivative"))
            total += 1
    # T_1(2r/R-1) has R*d/dr=2 (A3 half-weight => coefficient 4).
    if radial_derivative(mode(1)) != [4,0]:
        raise AssertionError("radial normalization")
    return {"basis_pairs":total, "degree_per_factor":8,
            "product_and_Leibniz_equalities":"exact rational", "T1_R_d_dr":2}


if __name__ == "__main__":
    print(json.dumps(run(),indent=2))
