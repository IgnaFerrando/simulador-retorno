# Orientación terrestre IAU 2006/2000A (CIO) y efemérides Sol/Luna con pyERFA.
# Se ejecuta en el navegador (Pyodide) y también en Python nativo para validar.
import numpy as np
import erfa

AU_KM = 149597870.7
AS2R = np.pi / 180.0 / 3600.0


def compute(jd_utc0, n, dt, dut1, xp_as, yp_as, dX_mas, dY_mas, tab=None, guia=False):
    """Devuelve las series necesarias para transformar GCRS <-> ITRS.

    jd_utc0 : fecha juliana UTC de t0
    n, dt   : cantidad de muestras y paso de salida [s]
    dut1    : UT1-UTC [s]; xp, yp: movimiento polar [arcsec]; dX, dY: correcciones IERS a X, Y [mas]
    tab     : filas diarias [MJD, xp, yp, UT1-UTC, dX, dY] (00:00 UTC). Si se pasa, los EOP se
              interpolan linealmente a cada instante (guía 3b, ec. 10); si no, quedan constantes.
    guia    : convenciones de la guía 3b: s' = 0 y se omiten dX, dY.
    """
    t = np.arange(n, dtype=float) * dt
    y, m, d, fd = erfa.jd2cal(jd_utc0, 0.0)
    dat = float(erfa.dat(y, m, d, fd))             # TAI-UTC [s]
    tt_off = (dat + 32.184) / 86400.0               # TT - UTC [días]
    th = np.arange(0.0, t[-1] + 3601.0, 3600.0)     # grilla horaria
    mjd0 = jd_utc0 - 2400000.5
    if tab is not None:                             # interpolación lineal en UTC, ec. (10)
        T = np.asarray(tab, dtype=float)
        L = lambda tt, col: np.interp(mjd0 + tt / 86400.0, T[:, 0], T[:, col])
        dut1_t = L(t, 3)
        xpH, ypH, dXH, dYH = L(th, 1), L(th, 2), L(th, 4), L(th, 5)
    else:
        dut1_t = np.full(n, float(dut1))
        xpH, ypH = np.full(th.size, float(xp_as)), np.full(th.size, float(yp_as))
        dXH, dYH = np.full(th.size, float(dX_mas)), np.full(th.size, float(dY_mas))
    if guia:
        dXH = dXH * 0.0; dYH = dYH * 0.0
    ut_off = dut1_t / 86400.0                       # UT1 - UTC [días], por instante
    d1 = np.full(n, jd_utc0)
    era = erfa.era00(d1, t / 86400.0 + ut_off)      # Earth Rotation Angle [rad]
    gmst = erfa.gmst82(d1, t / 86400.0 + ut_off)    # GMST IAU-1982 (para TEME de SGP4) [rad]

    # Grilla horaria para X, Y, s (precesión-nutación, CIO)
    h1 = np.full(th.size, jd_utc0)
    X, Y, s = erfa.xys06a(h1, th / 86400.0 + tt_off)
    X = X + dXH * 1e-3 * AS2R
    Y = Y + dYH * 1e-3 * AS2R
    s = erfa.s06(h1, th / 86400.0 + tt_off, X, Y)
    sp = 0.0 if guia else float(erfa.sp00(jd_utc0, tt_off))   # TIO locator s'

    # Efemérides Sol y Luna cada 10 min (TDB ~ TT), ejes GCRS
    tm = np.arange(0.0, t[-1] + 601.0, 600.0)
    m1 = np.full(tm.size, jd_utc0)
    pvh, pvb = erfa.epv00(m1, tm / 86400.0 + tt_off)
    sun = -np.asarray(pvh['p']) * AU_KM
    moon = np.asarray(erfa.moon98(m1, tm / 86400.0 + tt_off)['p']) * AU_KM

    f = lambda a: np.ascontiguousarray(a, dtype=np.float64).ravel()
    return {
        'dat': dat, 'sp': sp, 'xp': float(xpH[0]) * AS2R, 'yp': float(ypH[0]) * AS2R, 'dt': float(dt),
        'xpH': f(xpH * AS2R), 'ypH': f(ypH * AS2R), 'dut1': f(dut1_t),
        'era': f(era), 'gmst': f(gmst),
        'th': f(th), 'X': f(X), 'Y': f(Y), 's': f(s),
        'tm': f(tm), 'sun': f(sun), 'moon': f(moon),
    }
