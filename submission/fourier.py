"""Independent Fourier check of the derivative of the cubic cycle sum.
Use cn'' = (2m-1)cn - 2m cn^3 and the nome series, not orbit iteration.
Numerical check only. m is the squared elliptic modulus.
"""
import mpmath as mp

mp.mp.dps = 185
for n, p in [(13, 2), (19, 3), (27, 4), (47, 7), (20, 3), (58, 9)]:
    def data(amplitude):
        c = mp.mpf(3) / (5 * (1 + amplitude**2))
        m = amplitude**2 / ((1 + amplitude**2) * (1 - c*c))
        k = mp.ellipk(m)
        return m, k, mp.ellipf(mp.acos(c), m) - 4*k*p/n

    a = mp.findroot(lambda x: data(x)[2], (mp.mpf('0.01'), mp.mpf('0.5')))
    m, k, residual = data(a)
    assert 0 < a < 1 and abs(residual) < mp.mpf('1e-170')
    nome = mp.exp(-mp.pi * mp.ellipk(1-m) / k)
    phase = mp.pi / (2*n)

    def term(j):
        coeff = 2*mp.pi/(mp.sqrt(m)*k) * nome**(mp.mpf(j)/2)/(1+nome**j)
        cubic = coeff * (2*m-1+(j*mp.pi/(2*k))**2)/(2*m)
        return -n * j * mp.sin(j*phase) * a**3 * cubic / 3

    value = mp.fsum(term(j) for j in range(n, 501, n) if j % 2)
    direct = -a**3 * (2*k/mp.pi) * mp.fsum(
        mp.ellipfun('cn', x, m)**2 * mp.ellipfun('sn', x, m)
        * mp.ellipfun('dn', x, m)
        for x in (2*k*(phase/mp.pi+mp.mpf(2)*j*p/n) for j in range(n))
    )
    assert abs(value-direct) < mp.mpf('1e-166')
    assert (value < 0) if n % 2 else (value == 0)
    print(f"Fourier {p}/{n}: {mp.nstr(value, 14)}, "
          f"discrepancy {mp.nstr(abs(value-direct), 3)}")
