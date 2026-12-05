/* ============================================================
   Motor del simulador de retorno al sitio de lanzamiento
   Tres modelos: (1) Kepler 2 cuerpos, (2) SGP4, (3) Cowell alta fidelidad
   Todas las ecuaciones siguen las clases de Astrodinámica (ITBA) y Vallado (2013).
   ============================================================ */
(function (g) {
  'use strict';
  const D2R = Math.PI / 180, R2D = 180 / Math.PI, TWOPI = 2 * Math.PI;
  const C = {
    MU: 398600.4418,          // km^3/s^2
    RE: 6378.137,             // km (radio ecuatorial)
    J2: 0.0010826267, J3: -0.0000025327, J4: -0.0000016196,
    WE: 7.292115855e-5,       // rad/s
    E2: 0.006694385,          // excentricidad^2 del elipsoide WGS-84
    MU_SUN: 1.32712428e11, MU_MOON: 4902.799,
    AU: 149597870.7,
    PSRP: 4.57e-6,            // N/m^2  (1367 W/m^2 / c)
    RHO0_BSTAR: 2.461e-5      // kg/m^2/ER  (Vallado ec. 2-97)
  };
  const wrap2pi = a => { a %= TWOPI; return a < 0 ? a + TWOPI : a; };
  const wrapPi = a => { a = wrap2pi(a); return a > Math.PI ? a - TWOPI : a; };
  const norm = v => Math.hypot(v[0], v[1], v[2]);
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];

  /* ---------- Tiempo (clase 7) ---------- */
  function julianDate(Y, M, D, h, m, s) {   // válido 1900-2100
    return 367 * Y - Math.floor(7 * (Y + Math.floor((M + 9) / 12)) / 4) + Math.floor(275 * M / 9) + D + 1721013.5 + ((s / 60 + m) / 60 + h) / 24;
  }
  // GMST [rad] para JD_UT1 (forma "0h UT1 + rotación" de la clase 7)
  function gmst(jd) {
    const jd0 = Math.floor(jd - 0.5) + 0.5;            // 0h UT1 del día
    const T0 = (jd0 - 2451545.0) / 36525;
    const th0 = 100.4606184 + 36000.77005361 * T0 + 0.00038793 * T0 * T0 - 2.6e-8 * T0 * T0 * T0; // deg
    const wE = 1.002737909350795 + 5.9006e-11 * T0 - 5.9e-15 * T0 * T0;                              // rev/día solar
    const ut1 = jd - jd0;                                                                              // días
    return wrap2pi((th0 + 360 * wE * ut1) * D2R);
  }

  /* ---------- Kepler (clase 4) ---------- */
  function solveKepler(M, e) {
    M = wrapPi(M);
    let E = ((-Math.PI < M && M < 0) || M > Math.PI) ? M - e : M + e;
    for (let k = 0; k < 50; k++) {
      const dE = (M - E + e * Math.sin(E)) / (1 - e * Math.cos(E));
      E += dE; if (Math.abs(dE) < 1e-12) break;
    }
    return E;
  }
  const nu2E = (nu, e) => Math.atan2(Math.sqrt(1 - e * e) * Math.sin(nu), e + Math.cos(nu));
  const E2nu = (E, e) => Math.atan2(Math.sqrt(1 - e * e) * Math.sin(E), Math.cos(E) - e);

  function coe2rv(p, e, i, O, w, nu, mu) {
    const r = p / (1 + e * Math.cos(nu)), sq = Math.sqrt(mu / p);
    const rp = [r * Math.cos(nu), r * Math.sin(nu), 0], vp = [-sq * Math.sin(nu), sq * (e + Math.cos(nu)), 0];
    const cO = Math.cos(O), sO = Math.sin(O), ci = Math.cos(i), si = Math.sin(i), cw = Math.cos(w), sw = Math.sin(w);
    const Q = [[cO * cw - sO * sw * ci, -cO * sw - sO * cw * ci, sO * si],
               [sO * cw + cO * sw * ci, -sO * sw + cO * cw * ci, -cO * si],
               [sw * si, cw * si, ci]];
    const mul = v => [Q[0][0] * v[0] + Q[0][1] * v[1], Q[1][0] * v[0] + Q[1][1] * v[1], Q[2][0] * v[0] + Q[2][1] * v[1]];
    return { r: mul(rp), v: mul(vp) };
  }
  function rv2coe(r, v, mu) {
    const rm = norm(r), vm = norm(v), h = cross(r, v), hm = norm(h);
    const n = [-h[1], h[0], 0], nm = Math.hypot(n[0], n[1]);
    const rv = dot(r, v);
    const ev = [0, 1, 2].map(k => ((vm * vm - mu / rm) * r[k] - rv * v[k]) / mu);
    const e = norm(ev), xi = vm * vm / 2 - mu / rm, a = -mu / (2 * xi), p = hm * hm / mu;
    const i = Math.acos(h[2] / hm);
    let O = Math.atan2(n[1], n[0]);
    const ex = e > 1e-9 ? ev : null;
    let w = 0, nu = 0;
    // argumento de latitud u (no singular para e->0)
    const u = Math.atan2(dot(r, cross(h, n)) / (hm * nm) * 1, dot(r, n) / nm);
    if (ex) {
      w = Math.atan2(dot(ev, cross(h, n)) / (hm * nm), dot(ev, n) / nm);
      nu = u - w;
    } else { w = 0; nu = u; }
    return { a, e, i, O: wrap2pi(O), w: wrap2pi(w), nu: wrap2pi(nu), u: wrap2pi(u), p, ev, h: hm };
  }

  /* ---------- Geometría de lanzamiento (clases 5 y 9) ---------- */
  function geodToGeoc(phiGd) { return Math.atan((1 - C.E2) * Math.tan(phiGd)); }

  /* Construye el estado inicial: en t0 la nave está en la órbita deseada, sobre el sitio */
  function initialState(cfg) {
    const jd0 = julianDate(cfg.Y, cfg.Mo, cfg.D, cfg.h, cfg.mi, cfg.s);
    const th = gmst(jd0);
    const phiGc = geodToGeoc(cfg.lat * D2R), lam = cfg.lon * D2R;
    const i = cfg.inc * D2R;
    const rp = C.RE + cfg.hp, ra = C.RE + Math.max(cfg.ha, cfg.hp);
    const a = (rp + ra) / 2, e = (ra - rp) / (ra + rp), p = a * (1 - e * e);
    const s = Math.sin(phiGc) / Math.sin(i);
    if (Math.abs(s) > 1) throw new Error('La inclinación debe ser ≥ |latitud geocéntrica| del sitio (' + (Math.abs(phiGc) * R2D).toFixed(2) + '°)');
    const uAsc = Math.asin(s);
    const u0 = cfg.pass === 'desc' ? Math.PI - uAsc : uAsc;                 // argumento de latitud
    const lamU = Math.atan2(Math.cos(i) * Math.sin(u0), Math.cos(u0));      // λu  (tan λu = cos i tan u)
    const thLST = th + lam;
    const O = wrap2pi(thLST - lamU);                                        // θLST = Ω + λu
    const beta = Math.asin(Math.max(-1, Math.min(1, Math.cos(i) / Math.cos(phiGc)))); // cos i = cos φ sin β
    const az = cfg.pass === 'desc' ? Math.PI - beta : beta;
    const w = (e > 1e-9 ? cfg.argp : 0) * D2R;
    const nu0 = wrap2pi(u0 - w);
    const sv = coe2rv(p, e, i, O, w, nu0, C.MU);
    return { jd0, th0: th, phiGc, lam, a, e, i, O, w, nu0, u0, lamU, az, r0: sv.r, v0: sv.v, p,
             T: TWOPI * Math.sqrt(a * a * a / C.MU) };
  }

  /* ---------- ECI -> ECEF -> lat/lon geocéntricas ---------- */
  function eciToLatLon(r, th) {
    const c = Math.cos(th), s = Math.sin(th);
    const x = c * r[0] + s * r[1], y = -s * r[0] + c * r[1], z = r[2];
    return { lat: Math.atan2(z, Math.hypot(x, y)), lon: Math.atan2(y, x), alt: norm(r) };
  }
  // ángulo central (haversine) entre dos puntos
  function centralAngle(la1, lo1, la2, lo2) {
    const s1 = Math.sin((la2 - la1) / 2), s2 = Math.sin((lo2 - lo1) / 2);
    return 2 * Math.asin(Math.min(1, Math.sqrt(s1 * s1 + Math.cos(la1) * Math.cos(la2) * s2 * s2)));
  }

  /* ---------- Efemérides Sol y Luna (Vallado Alg. 29 y 31) ---------- */
  function sunPos(jd) {
    const T = (jd - 2451545.0) / 36525;
    const lM = 280.460 + 36000.771 * T, M = (357.5291092 + 35999.05034 * T) * D2R;
    const le = (lM + 1.914666471 * Math.sin(M) + 0.019994643 * Math.sin(2 * M)) * D2R;
    const r = (1.000140612 - 0.016708617 * Math.cos(M) - 0.000139589 * Math.cos(2 * M)) * C.AU;
    const eps = (23.439291 - 0.0130042 * T) * D2R;
    return [r * Math.cos(le), r * Math.cos(eps) * Math.sin(le), r * Math.sin(eps) * Math.sin(le)];
  }
  function moonPos(jd) {
    const T = (jd - 2451545.0) / 36525, S = x => Math.sin(x * D2R), Co = x => Math.cos(x * D2R);
    const le = 218.32 + 481267.8813 * T + 6.29 * S(134.9 + 477198.85 * T) - 1.27 * S(259.2 - 413335.38 * T)
      + 0.66 * S(235.7 + 890534.23 * T) + 0.21 * S(269.9 + 954397.70 * T) - 0.19 * S(357.5 + 35999.05 * T) - 0.11 * S(186.6 + 966404.05 * T);
    const fe = 5.13 * S(93.3 + 483202.03 * T) + 0.28 * S(228.2 + 960400.87 * T) - 0.28 * S(318.3 + 6003.18 * T) - 0.17 * S(217.6 - 407332.20 * T);
    const par = 0.9508 + 0.0518 * Co(134.9 + 477198.85 * T) + 0.0095 * Co(259.2 - 413335.38 * T) + 0.0078 * Co(235.7 + 890534.23 * T) + 0.0028 * Co(269.9 + 954397.70 * T);
    const eps = (23.439291 - 0.0130042 * T) * D2R, r = C.RE / Math.sin(par * D2R);
    const L = le * D2R, F = fe * D2R;
    return [r * Math.cos(F) * Math.cos(L),
            r * (Math.cos(eps) * Math.cos(F) * Math.sin(L) - Math.sin(eps) * Math.sin(F)),
            r * (Math.sin(eps) * Math.cos(F) * Math.sin(L) + Math.cos(eps) * Math.sin(F))];
  }

  /* ---------- Atmósfera exponencial (Vallado Tabla 8-4) ---------- */
  const ATM = [[0, 1.225, 7.249], [25, 3.899e-2, 6.349], [30, 1.774e-2, 6.682], [40, 3.972e-3, 7.554], [50, 1.057e-3, 8.382],
    [60, 3.206e-4, 7.714], [70, 8.770e-5, 6.549], [80, 1.905e-5, 5.799], [90, 3.396e-6, 5.382], [100, 5.297e-7, 5.877],
    [110, 9.661e-8, 7.263], [120, 2.438e-8, 9.473], [130, 8.484e-9, 12.636], [140, 3.845e-9, 16.149], [150, 2.070e-9, 22.523],
    [180, 5.464e-10, 29.740], [200, 2.789e-10, 37.105], [250, 7.248e-11, 45.546], [300, 2.418e-11, 53.628], [350, 9.518e-12, 53.298],
    [400, 3.725e-12, 58.515], [450, 1.585e-12, 60.828], [500, 6.967e-13, 63.822], [600, 1.454e-13, 71.835], [700, 3.614e-14, 88.667],
    [800, 1.170e-14, 124.64], [900, 5.245e-15, 181.05], [1000, 3.019e-15, 268.00]];
  function density(h) {          // kg/m^3
    if (h < 0) h = 0;
    let k = ATM.length - 1; while (k > 0 && h < ATM[k][0]) k--;
    return ATM[k][1] * Math.exp(-(h - ATM[k][0]) / ATM[k][2]);
  }

  /* ---------- Aceleraciones perturbadoras (clase 11) ---------- */
  function accel(r, v, env, F) {
    const x = r[0], y = r[1], z = r[2], r2 = x * x + y * y + z * z, rm = Math.sqrt(r2), r3 = r2 * rm;
    let ax = -C.MU * x / r3, ay = -C.MU * y / r3, az = -C.MU * z / r3;
    const zr2 = z * z / r2;
    if (F.J2) {
      const k = -1.5 * C.J2 * C.MU * C.RE * C.RE / (r2 * r3);
      ax += k * x * (1 - 5 * zr2); ay += k * y * (1 - 5 * zr2); az += k * z * (3 - 5 * zr2);
    }
    if (F.J3) {
      const k = -2.5 * C.J3 * C.MU * Math.pow(C.RE, 3) / (r3 * r2 * r2);
      const t = 3 * z - 7 * z * z * z / r2;
      ax += k * x * t; ay += k * y * t; az += k * (6 * z * z - 7 * z * z * z * z / r2 - 0.6 * r2);
    }
    if (F.J4) {
      const k = 1.875 * C.J4 * C.MU * Math.pow(C.RE, 4) / (r3 * r2 * r2);
      const t = 1 - 14 * zr2 + 21 * zr2 * zr2;
      ax += k * x * t; ay += k * y * t; az += k * z * (5 - 70 / 3 * zr2 + 21 * zr2 * zr2);
    }
    if (F.drag) {
      const vr = [v[0] + C.WE * y, v[1] - C.WE * x, v[2]];      // v_rel = v - ωE × r
      const vrm = norm(vr), rho = density(rm - C.RE);           // kg/m^3
      const k = -0.5 * env.CdAm * rho * vrm * 1000;               // (m^2/kg)(kg/m^3)(km/s)(1000 m/km) -> 1/s ; resultado en km/s^2
      ax += k * vr[0]; ay += k * vr[1]; az += k * vr[2];
    }
    const third = (rb, mu) => {
      const d = [rb[0] - x, rb[1] - y, rb[2] - z], dm = norm(d), bm = norm(rb);
      const d3 = dm * dm * dm, b3 = bm * bm * bm;
      ax += mu * (d[0] / d3 - rb[0] / b3); ay += mu * (d[1] / d3 - rb[1] / b3); az += mu * (d[2] / d3 - rb[2] / b3);
    };
    if (F.sun) third(env.rSun, C.MU_SUN);
    if (F.moon) third(env.rMoon, C.MU_MOON);
    if (F.srp) {
      const s = env.rSun, d = [x - s[0], y - s[1], z - s[2]], dm = norm(d);
      // sombra cilíndrica
      const sm = norm(s), proj = (x * s[0] + y * s[1] + z * s[2]) / sm;
      const perp = Math.sqrt(Math.max(0, r2 - proj * proj));
      const lit = !(proj < 0 && perp < C.RE);
      if (lit) { const k = C.PSRP * env.CrAm / 1000 / dm; ax += k * d[0]; ay += k * d[1]; az += k * d[2]; }
    }
    return [ax, ay, az];
  }

  /* ---------- Álgebra de matrices 3x3 (fila mayor) ---------- */
  const mv = (M, v) => [M[0] * v[0] + M[1] * v[1] + M[2] * v[2], M[3] * v[0] + M[4] * v[1] + M[5] * v[2], M[6] * v[0] + M[7] * v[1] + M[8] * v[2]];
  const mtv = (M, v) => [M[0] * v[0] + M[3] * v[1] + M[6] * v[2], M[1] * v[0] + M[4] * v[1] + M[7] * v[2], M[2] * v[0] + M[5] * v[1] + M[8] * v[2]];
  const mm = (A, B) => { const R = new Array(9); for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) R[3 * i + j] = A[3 * i] * B[j] + A[3 * i + 1] * B[3 + j] + A[3 * i + 2] * B[6 + j]; return R; };
  // Rotaciones de Vallado (rotación del sistema de coordenadas)
  const ROT1 = a => { const c = Math.cos(a), s = Math.sin(a); return [1, 0, 0, 0, c, s, 0, -s, c]; };
  const ROT2 = a => { const c = Math.cos(a), s = Math.sin(a); return [c, 0, -s, 0, 1, 0, s, 0, c]; };
  const ROT3 = a => { const c = Math.cos(a), s = Math.sin(a); return [c, s, 0, -s, c, 0, 0, 0, 1]; };
  const I3 = [1, 0, 0, 0, 1, 0, 0, 0, 1];
  const W_ERA = TWOPI * 1.00273781191135448 / 86400;   // rad/s (dERA/dUT1)

  /* ---------- Proveedores de orientación terrestre ----------
     IAU 2006/2000A basado en el CIO (clase 7), con X, Y, s, ERA, GMST82 y efemérides de pyERFA:
       r_GCRS = [PN] ROT3(-θ_ERA) [W] r_ITRS
       [PN] = [[1-aX², -aXY, X], [-aXY, 1-aY², Y], [-X, -Y, 1-a(X²+Y²)]] ROT3(s),   a = 1/(1+cos d)
       [W]  = ROT3(-s') ROT2(xp) ROT1(yp)                                                       */
  function pnFromXYs(X, Y, s) {
    const a = 1 / (1 + Math.sqrt(1 - X * X - Y * Y));
    const M = [1 - a * X * X, -a * X * Y, X, -a * X * Y, 1 - a * Y * Y, Y, -X, -Y, 1 - a * (X * X + Y * Y)];
    return mm(M, ROT3(s));
  }
  function providerIAU(G, jd0) {
    // [W](t): xp, yp interpolados por hora si vienen como serie (guía 3b, ec. 10); si no, constantes
    const Wof = (xp, yp) => mm(mm(ROT3(-G.sp), ROT2(xp)), ROT1(yp));
    const W = Wof(G.xp, G.yp);
    // θERA(t): muestras de pyERFA (UT1-UTC interpolado por instante) + interpolación lineal del residuo
    const dtE = G.dt || 60, res = new Float64Array(G.era.length);
    for (let k = 0; k < res.length; k++) { let r = G.era[k] - G.era[0] - W_ERA * k * dtE; r -= TWOPI * Math.round(r / TWOPI); res[k] = r; }
    const lerp = (arr, step, t, stride) => {
      const f = Math.max(0, t / step), k = Math.min(Math.floor(f), arr.length / stride - 2), a = f - k, o = [];
      for (let j = 0; j < stride; j++) o.push(arr[k * stride + j] + a * (arr[(k + 1) * stride + j] - arr[k * stride + j]));
      return o;
    };
    return {
      mode: 'iau', jd0, dat: G.dat, xp: G.xp, yp: G.yp, sp: G.sp, era: G.era, gmst: G.gmst, W, eopVar: !!G.eopVar,
      Wat(t) { return G.xpH ? Wof(lerp(G.xpH, 3600, t, 1)[0], lerp(G.ypH, 3600, t, 1)[0]) : W; },
      PN(t) { const X = lerp(G.X, 3600, t, 1)[0], Y = lerp(G.Y, 3600, t, 1)[0], s = lerp(G.s, 3600, t, 1)[0]; return pnFromXYs(X, Y, s); },
      XYs(t) { return [lerp(G.X, 3600, t, 1)[0], lerp(G.Y, 3600, t, 1)[0], lerp(G.s, 3600, t, 1)[0]]; },
      eraAt(t) { return G.era[0] + W_ERA * t + lerp(res, dtE, t, 1)[0]; },
      sun(t) { return lerp(G.sun, 600, t, 3); },
      moon(t) { return lerp(G.moon, 600, t, 3); },
      itrf2gcrs(t) { return mm(mm(this.PN(t), ROT3(-this.eraAt(t))), this.Wat(t)); }
    };
  }
  // Modelo simplificado: ECI = ecuador/equinoccio medios de la fecha, ECEF = ROT3(θGMST) ECI (sin precesión-nutación ni EOP)
  function providerSimple(jd0, n, dt) {
    const era = new Float64Array(n);
    for (let k = 0; k < n; k++) era[k] = gmst(jd0 + k * dt / 86400);
    return {
      mode: 'simple', jd0, dat: 37, xp: 0, yp: 0, sp: 0, era, gmst: era, W: I3, Wat() { return I3; },
      PN() { return I3; }, XYs() { return [0, 0, 0]; },
      eraAt(t) { return gmst(jd0 + t / 86400); },
      sun(t) { return sunPos(jd0 + t / 86400); },
      moon(t) { return moonPos(jd0 + t / 86400); },
      itrf2gcrs(t) { return ROT3(-this.eraAt(t)); }
    };
  }

  /* ---------- Estado inicial con el proveedor de orientación ---------- */
  function initialStateP(cfg, P) {
    const jd0 = julianDate(cfg.Y, cfg.Mo, cfg.D, cfg.h, cfg.mi, cfg.s);
    const phi = cfg.lat * D2R, lam = cfg.lon * D2R;
    // Sitio sobre el elipsoide WGS-84 (h = 0) en ITRF
    const Cn = C.RE / Math.sqrt(1 - C.E2 * Math.sin(phi) ** 2);
    const rS = [Cn * Math.cos(phi) * Math.cos(lam), Cn * Math.cos(phi) * Math.sin(lam), Cn * (1 - C.E2) * Math.sin(phi)];
    const phiGc = Math.atan2(rS[2], Math.hypot(rS[0], rS[1]));
    const era0 = P.era[0];
    const rC = mv(ROT3(-era0), mv(P.Wat(0), rS));                 // sitio en CIRS en t0
    const alpha = Math.atan2(rC[1], rC[0]), delta = Math.atan2(rC[2], Math.hypot(rC[0], rC[1]));
    const i = cfg.inc * D2R;
    const rp = C.RE + cfg.hp, ra = C.RE + Math.max(cfg.ha, cfg.hp);
    const a = (rp + ra) / 2, e = (ra - rp) / (ra + rp), p = a * (1 - e * e);
    const sU = Math.sin(delta) / Math.sin(i);
    if (Math.abs(sU) > 1) throw new Error('La inclinación debe ser ≥ |latitud geocéntrica| del sitio (' + (Math.abs(delta) * R2D).toFixed(2) + '°)');
    const u0 = cfg.pass === 'desc' ? Math.PI - Math.asin(sU) : Math.asin(sU);
    const lamU = Math.atan2(Math.cos(i) * Math.sin(u0), Math.cos(u0));
    const O = wrap2pi(alpha - lamU);                           // θLST = Ω + λu, medido desde el CIO
    const beta = Math.asin(Math.max(-1, Math.min(1, Math.cos(i) / Math.cos(delta))));
    const az = cfg.pass === 'desc' ? Math.PI - beta : beta;
    const w = (e > 1e-9 ? cfg.argp : 0) * D2R, nu0 = wrap2pi(u0 - w);
    const svC = coe2rv(p, e, i, O, w, nu0, C.MU);               // estado en CIRS
    const PN0 = P.PN(0);
    let r0 = mv(PN0, svC.r), v0 = mv(PN0, svC.v);              // estado en GCRS
    if (cfg.initState) { r0 = cfg.initState.r.slice(); v0 = cfg.initState.v.slice(); }   // estado externo (p. ej. de otra fuente)
    const g = rv2coe(r0, v0, C.MU);
    return { jd0, th0: era0, era0, gmst0: P.gmst[0], alpha, delta, phiGc, lam, siteITRF: rS, a, e, i, O, w, nu0, u0, lamU, az, r0, v0, p,
      rCIRS: svC.r, vCIRS: svC.v, gcrs: g, T: TWOPI * Math.sqrt(a * a * a / C.MU) };
  }

  /* ---------- SGP4: ajuste de elementos medios (en TEME) ---------- */
  function fitSgp4(st, cfg, P) {
    const S = g.SAT; const muS = 398600.8; // WGS-72 usado por SGP4
    const bstar = 0.5 * cfg.Cd * cfg.A / cfg.m * C.RHO0_BSTAR;
    // GCRS -> CIRS -> TEME:  r_CIRS = ROT3(θGMST82 - θERA) r_TEME
    const Q = mm(ROT3(st.era0 - st.gmst0), mmT(P.PN(0)));
    const rT = mv(Q, st.r0), vT = mv(Q, st.v0);
    const E2M = c => { const E = nu2E(c.nu, c.e); return E - c.e * Math.sin(E); };
    const ne = c => ({ n: Math.sqrt(muS / Math.pow(c.a, 3)), k: c.e * Math.cos(c.w), h: c.e * Math.sin(c.w), i: c.i, O: c.O, L: c.w + E2M(c) });
    const T = ne(rv2coe(rT, vT, C.MU));
    let X = Object.assign({}, T);
    const epoch = st.jd0 - 2433281.5;
    let sat, err = Infinity, it = 0;
    for (it = 0; it < 60; it++) {
      const e = Math.min(0.99, Math.hypot(X.k, X.h)), w = Math.atan2(X.h, X.k);
      sat = { error: 0 };
      S.sgp4init(sat, { opsmode: 'i', satn: '99999', epoch, xbstar: bstar, xecco: Math.max(e, 1e-7), xargpo: wrap2pi(w), xinclo: X.i,
        xmo: wrap2pi(X.L - w), xno: X.n * 60, xnodeo: wrap2pi(X.O) });
      const out = S.sgp4(sat, 0);
      if (!out || !out.position) throw new Error('SGP4 no pudo inicializar (error ' + sat.error + ')');
      const r = [out.position.x, out.position.y, out.position.z], v = [out.velocity.x, out.velocity.y, out.velocity.z];
      err = Math.hypot(r[0] - rT[0], r[1] - rT[1], r[2] - rT[2]);
      if (err < 1e-6) break;
      const Ob = ne(rv2coe(r, v, C.MU));
      X.n += T.n - Ob.n; X.k += T.k - Ob.k; X.h += T.h - Ob.h; X.i += T.i - Ob.i;
      X.O += wrapPi(T.O - Ob.O); X.L += wrapPi(T.L - Ob.L);
    }
    const e = Math.hypot(X.k, X.h), w = wrap2pi(Math.atan2(X.h, X.k));
    return { sat, bstar, iters: it, posErr: err, rTEME: rT, vTEME: vT,
      mean: { nRevDay: X.n * 86400 / TWOPI, e, i: X.i * R2D, O: wrap2pi(X.O) * R2D, w: w * R2D, M: wrap2pi(X.L - w) * R2D } };
  }
  const mmT = A => [A[0], A[3], A[6], A[1], A[4], A[7], A[2], A[5], A[8]];

  /* ---------- Propagación de los tres modelos ---------- */
  function simulate(cfg, Pin) {
    const dt = cfg.dt, N = Math.ceil(cfg.days * 86400 / dt) + 1;
    const jd0 = julianDate(cfg.Y, cfg.Mo, cfg.D, cfg.h, cfg.mi, cfg.s);
    const P = Pin || providerSimple(jd0, N, dt);
    if (P.era.length < N) throw new Error('Serie de orientación terrestre más corta que el horizonte');
    const st = initialStateP(cfg, P);
    const env = { CdAm: cfg.Cd * cfg.A / cfg.m, CrAm: cfg.Cr * cfg.Asrp / cfg.m };
    const F = cfg.forces;
    const out = [];
    const mk = name => ({ name, x: new Float64Array(N), y: new Float64Array(N), z: new Float64Array(N), n: 0, decayed: false });

    // (1) Kepler en GCRS
    const K = mk('Kepler'), ge = st.gcrs;
    const nMot = Math.sqrt(C.MU / Math.pow(ge.a, 3)), M0 = (() => { const E = nu2E(ge.nu, ge.e); return E - ge.e * Math.sin(E); })();
    for (let k = 0; k < N; k++) {
      const E = solveKepler(M0 + nMot * k * dt, ge.e), nu = E2nu(E, ge.e);
      const sv = coe2rv(ge.p, ge.e, ge.i, ge.O, ge.w, nu, C.MU);
      K.x[k] = sv.r[0]; K.y[k] = sv.r[1]; K.z[k] = sv.r[2];
    }
    K.n = N; out.push(K);

    // (2) SGP4 (TEME) -> GCRS
    const fit = fitSgp4(st, cfg, P);
    const Sg = mk('SGP4'); Sg.fit = fit;
    for (let k = 0; k < N; k++) {
      const o = g.SAT.sgp4(fit.sat, k * dt / 60);
      if (!o || !o.position || fit.sat.error) { Sg.decayed = true; Sg.decayT = k * dt; break; }
      const rG = mv(P.PN(k * dt), mv(ROT3(P.gmst[k] - P.era[k]), [o.position.x, o.position.y, o.position.z]));
      Sg.x[k] = rG[0]; Sg.y[k] = rG[1]; Sg.z[k] = rG[2]; Sg.n = k + 1;
      if (norm(rG) - C.RE < 80) { Sg.decayed = true; Sg.decayT = k * dt; break; }
    }
    out.push(Sg);

    // (3) Cowell + RK4 en GCRS (zonales y drag evaluados en CIRS)
    const Cw = mk('Cowell');
    let r = st.r0.slice(), v = st.v0.slice();
    const sub = Math.max(1, Math.round(dt / cfg.hstep)), h = dt / sub;
    Cw.x[0] = r[0]; Cw.y[0] = r[1]; Cw.z[0] = r[2]; Cw.n = 1;
    for (let k = 1; k < N; k++) {
      for (let j = 0; j < sub; j++) {
        const t = (k - 1) * dt + j * h;
        if (F.sun || F.moon || F.srp) { env.rSun = P.sun(t); env.rMoon = P.moon(t); }
        env.PN = P.PN(t);
        const f = (rr, vv) => accelG(rr, vv, env, F);
        const a1 = f(r, v);
        const r2 = r.map((q, m) => q + 0.5 * h * v[m]), v2 = v.map((q, m) => q + 0.5 * h * a1[m]);
        const a2 = f(r2, v2);
        const r3 = r.map((q, m) => q + 0.5 * h * v2[m]), v3 = v.map((q, m) => q + 0.5 * h * a2[m]);
        const a3 = f(r3, v3);
        const r4 = r.map((q, m) => q + h * v3[m]), v4 = v.map((q, m) => q + h * a3[m]);
        const a4 = f(r4, v4);
        r = r.map((q, m) => q + h / 6 * (v[m] + 2 * v2[m] + 2 * v3[m] + v4[m]));
        v = v.map((q, m) => q + h / 6 * (a1[m] + 2 * a2[m] + 2 * a3[m] + a4[m]));
      }
      Cw.x[k] = r[0]; Cw.y[k] = r[1]; Cw.z[k] = r[2]; Cw.n = k + 1;
      if (norm(r) - C.RE < 80) { Cw.decayed = true; Cw.decayT = k * dt; break; }
    }
    out.push(Cw);

    for (const tr of out) analyze(tr, st, cfg, P);
    return { st, tracks: out, N, dt, P };
  }
  // Aceleración en GCRS: zonales y drag se calculan en CIRS (eje z = CIP) y se rotan con [PN]
  function accelG(r, v, env, F) {
    const PN = env.PN;
    const rc = mtv(PN, r), vc = mtv(PN, v);
    const ac = accel(rc, vc, env, { J2: F.J2, J3: F.J3, J4: F.J4, drag: F.drag });   // incluye -μr/r³
    const a = mv(PN, ac);
    const x = r[0], y = r[1], z = r[2];
    const third = (rb, mu) => {
      const d = [rb[0] - x, rb[1] - y, rb[2] - z], dm = norm(d), bm = norm(rb);
      const d3 = dm * dm * dm, b3 = bm * bm * bm;
      a[0] += mu * (d[0] / d3 - rb[0] / b3); a[1] += mu * (d[1] / d3 - rb[1] / b3); a[2] += mu * (d[2] / d3 - rb[2] / b3);
    };
    if (F.sun) third(env.rSun, C.MU_SUN);
    if (F.moon) third(env.rMoon, C.MU_MOON);
    if (F.srp) {
      const s = env.rSun, d = [x - s[0], y - s[1], z - s[2]], dm = norm(d), r2 = x * x + y * y + z * z;
      const sm = norm(s), proj = (x * s[0] + y * s[1] + z * s[2]) / sm, perp = Math.sqrt(Math.max(0, r2 - proj * proj));
      if (!(proj < 0 && perp < C.RE)) { const k = C.PSRP * env.CrAm / 1000 / dm; a[0] += k * d[0]; a[1] += k * d[1]; a[2] += k * d[2]; }
    }
    return a;
  }

  /* ---------- Detección del retorno sobre el sitio ---------- */
  function analyze(tr, st, cfg, P) {
    const dt = cfg.dt, n = tr.n, R = C.RE;
    tr.lat = new Float64Array(n); tr.lon = new Float64Array(n); tr.d = new Float64Array(n); tr.rev = new Float64Array(n);
    tr.ex = new Float64Array(n); tr.ey = new Float64Array(n); tr.ez = new Float64Array(n);
    let ang = 0;
    for (let k = 0; k < n; k++) {
      const r = [tr.x[k], tr.y[k], tr.z[k]], Wt = mmT(P.Wat(k * dt));
      const rI = mv(Wt, mv(ROT3(P.era[k]), mtv(P.PN(k * dt), r)));   // r_ITRS = W^T ROT3(θERA) PN^T r_GCRS
      tr.ex[k] = rI[0]; tr.ey[k] = rI[1]; tr.ez[k] = rI[2];
      tr.lat[k] = Math.atan2(rI[2], Math.hypot(rI[0], rI[1])); tr.lon[k] = Math.atan2(rI[1], rI[0]);
      tr.d[k] = R * centralAngle(tr.lat[k], tr.lon[k], st.phiGc, st.lam);
      if (k > 0) { const p = [tr.x[k - 1], tr.y[k - 1], tr.z[k - 1]]; ang += Math.atan2(norm(cross(p, r)), dot(p, r)); }
      tr.rev[k] = ang / TWOPI;
    }
    tr.passes = [];
    let left = false;
    for (let k = 1; k < n - 1; k++) {
      if (!left && tr.d[k] > Math.max(3 * cfg.tol, 500)) left = true;
      if (left && tr.d[k] <= tr.d[k - 1] && tr.d[k] < tr.d[k + 1] && tr.d[k] < 2500) {
        const y0 = tr.d[k - 1], y1 = tr.d[k], y2 = tr.d[k + 1], den = y0 - 2 * y1 + y2;
        const off = den > 0 ? 0.5 * (y0 - y2) / den : 0;
        const dmin = Math.max(0, y1 - 0.25 * (y0 - y2) * off);
        tr.passes.push({ k, t: (k + off) * dt, d: dmin, asc: tr.lat[k + 1] > tr.lat[k - 1], rev: tr.rev[k] + off * (tr.rev[k + 1] - tr.rev[k]) });
      }
    }
    // criterio de retorno: distancia ≤ tolerancia y, si se pide, tipo de pasada (ascendente / descendente)
    const okType = p => !cfg.retType || cfg.retType === 'any' || (cfg.retType === 'asc') === p.asc;
    tr.passes.forEach(p => { p.elig = okType(p); });
    tr.ret = tr.passes.find(p => p.d <= cfg.tol && p.elig) || null;
    tr.best = tr.passes.reduce((b, p) => (!b || p.d < b.d) ? p : b, null);
  }

  g.ENGINE = { C, julianDate, gmst, solveKepler, coe2rv, rv2coe, initialState, initialStateP, eciToLatLon, sunPos, moonPos, density, accel, fitSgp4, simulate, providerIAU, providerSimple, pnFromXYs, mm, mv, mtv, ROT1, ROT2, ROT3, D2R, R2D };
})(typeof window !== 'undefined' ? window : globalThis);
