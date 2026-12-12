# modelo_secado.py
# Secado de leña de eucalipto - proyecto IIQ2003 2026-2
# difusion de humedad 2D (r,z) transiente en un leño cilindrico
#
#   dM/dt = D*( d2M/dr2 + (1/r) dM/dr + d2M/dz2 )      0<r<R , 0<z<L/2
#
# se resuelve con volumenes finitos + euler implicito
# todo en SI (m, s, kg/kg). M en base seca

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import brentq
from scipy.special import j0, j1


def humedad_equilibrio(T_C, HR):
    # Hailwood-Horrobin, coeficientes de Simpson y TenWolde (Wood Handbook cap 3, ec 3-3)
    # T_C en grados C, HR como fraccion (0.5 = 50%). Devuelve Meq en kg/kg
    F = 1.8*T_C + 32          # la formula usa Fahrenheit
    W = 330 + 0.452*F + 0.00415*F**2
    K = 0.791 + 4.65e-4*F - 1.34e-6*F**2
    K1 = 6.34 + 7.75e-4*F - 9.30e-5*F**2
    K2 = 1.09 + 2.84e-2*F - 9.04e-5*F**2
    q = K*HR
    Meq = (1800/W)*(q/(1-q) + (K1*q + 2*K1*K2*q**2)/(1 + K1*q + K1*K2*q**2))
    return Meq/100   # viene en %, lo paso a kg/kg


def h_masa(T_C, HR, u, d, rho_s, Dva=2.614e-5, nu=1.525e-5):
    """coef. de transferencia de masa h_m [m/s] (definido sobre M_s - M_eq)

    1) Sherwood con Churchill-Bernstein (cilindro en flujo cruzado) -> k_aire
    2) se pasa a base humedad de la madera:
         h_m = k_aire * rho_vsat / (rho_s * dMeq/dHR)
    u viento [m/s], d diametro [m], rho_s densidad basica [kg/m3]
    Dva y nu del aire a 25 C y 1 atm
    """
    Re = u*d/nu
    Sc = nu/Dva
    Sh = 0.3 + 0.62*Re**0.5*Sc**(1/3)/(1 + (0.4/Sc)**(2/3))**0.25 * (1 + (Re/282000)**(5/8))**(4/5)
    k_aire = Sh*Dva/d

    # vapor saturado: presion de saturacion (Magnus) + gas ideal
    psat = 610.94*np.exp(17.625*T_C/(T_C + 243.04))      # Pa
    rho_vsat = psat*0.018015/(8.314*(T_C + 273.15))      # kg/m3

    # pendiente de la isoterma, diferencia central con +-0.05
    dM = (humedad_equilibrio(T_C, HR + 0.05) - humedad_equilibrio(T_C, HR - 0.05))/0.1
    return k_aire*rho_vsat/(rho_s*dM), Sh


def resolver(R, L, D, hm, M0, Meq, Nr, Nz, dt, t_fin, M_obj=0.25,
             sellado=False, guardar=None):
    """Volumenes finitos + Euler implicito en la mitad del leño.

    Nr, Nz = numero de celdas en r y en z (z va de 0 a L/2)
    dt, t_fin en segundos
    sellado=True -> extremos sin intercambio (solo sale por el manto), para comparar
    con la analitica radial
    guardar = cada cuantos pasos guardar el campo (para graficar)

    devuelve un dict con t, Mmed (promedio), t25, Mmax al cruce, etc.
    """
    dr = R/Nr
    dz = L/2/Nz
    rc = (np.arange(Nr) + 0.5)*dr      # centros
    zc = (np.arange(Nz) + 0.5)*dz
    rw = np.arange(Nr)*dr              # cara interior de cada anillo
    re = rw + dr                       # cara exterior

    V = np.pi*(re**2 - rw**2)*dz       # volumen de cada anillo (igual para todo j)
    Az = np.pi*(re**2 - rw**2)         # area de las caras axiales

    # conductancia en la cara expuesta: Gb = A*hm/(1 + hm*delta/D), delta = medio paso
    Gb_r = 2*np.pi*R*dz*hm/(1 + hm*(dr/2)/D)
    Gb_z = Az*hm/(1 + hm*(dz/2)/D)

    N = Nr*Nz
    k = lambda i, j: i*Nz + j
    A = sp.lil_matrix((N, N))
    b = np.zeros(N)
    for i in range(Nr):
        for j in range(Nz):
            p = k(i, j)
            # radial afuera
            if i < Nr-1:
                G = D*2*np.pi*re[i]*dz/dr
                A[p, k(i+1, j)] += G/V[i]; A[p, p] -= G/V[i]
            else:
                A[p, p] -= Gb_r/V[i]; b[p] += Gb_r*Meq/V[i]
            # radial adentro (en r=0 el area es cero, no hay nada que hacer)
            if i > 0:
                G = D*2*np.pi*rw[i]*dz/dr
                A[p, k(i-1, j)] += G/V[i]; A[p, p] -= G/V[i]
            # axial hacia el plano medio (j=Nz-1 es la simetria -> flujo 0)
            if j < Nz-1:
                G = D*Az[i]/dz
                A[p, k(i, j+1)] += G/V[i]; A[p, p] -= G/V[i]
            # axial hacia la cara de corte
            if j > 0:
                G = D*Az[i]/dz
                A[p, k(i, j-1)] += G/V[i]; A[p, p] -= G/V[i]
            elif not sellado:
                A[p, p] -= Gb_z[i]/V[i]; b[p] += Gb_z[i]*Meq/V[i]

    # (I - dt A) M^{n+1} = M^n + dt b  -> factorizo una vez y listo
    lu = spla.splu((sp.identity(N, format='csc') - dt*A.tocsc()))

    w = np.repeat(V, Nz); w = w/w.sum()     # pesos para el promedio (anillos de distinto volumen)

    n = int(round(t_fin/dt))
    t = np.arange(n+1)*dt
    Mmed = np.zeros(n+1); Mmed[0] = M0
    M = np.full(N, M0)
    campos = {}
    t25 = np.nan; Mmax25 = np.nan; campo25 = None
    for it in range(1, n+1):
        Mviejo = M
        M = lu.solve(M + dt*b)
        Mmed[it] = w @ M
        if guardar and it % guardar == 0:
            campos[t[it]] = M.reshape(Nr, Nz).copy()
        # cruce del 25%: interpolo linealmente entre los dos pasos
        if np.isnan(t25) and Mmed[it] <= M_obj:
            f = (Mmed[it-1] - M_obj)/(Mmed[it-1] - Mmed[it])
            t25 = t[it-1] + f*dt
            campo25 = ((1-f)*Mviejo + f*M).reshape(Nr, Nz)
            Mmax25 = campo25.max()

    return dict(t=t, Mmed=Mmed, t25=t25, Mmax25=Mmax25, campo25=campo25,
                campo=M.reshape(Nr, Nz), rc=rc, zc=zc, campos=campos)


def analitica_radial(t, R, D, hm, M0, Meq, nterm=40):
    # cilindro infinito con borde convectivo (Incropera cap 5), promediado en la seccion
    # sirve para comparar con el caso de extremos sellados
    Bi = hm*R/D
    f = lambda x: x*j1(x) - Bi*j0(x)
    # busco las raices barriendo y despues brentq
    x = np.linspace(1e-6, 4*nterm + 10, 200000)
    y = f(x)
    idx = np.where(np.sign(y[:-1]) != np.sign(y[1:]))[0][:nterm]
    lam = np.array([brentq(f, x[i], x[i+1]) for i in idx])
    t = np.atleast_1d(t)
    coef = 4*Bi**2/(lam**2*(lam**2 + Bi**2))
    theta = (coef[:, None]*np.exp(-np.outer(lam**2, D*t/R**2))).sum(axis=0)
    return Meq + (M0 - Meq)*theta


# ---------------------------------------------------------------
# version explicita (FTCS) como en el modulo 4 del curso
# la dejamos para comparar, pero los resultados del informe son con la implicita
# ---------------------------------------------------------------
def resolver_ftcs(R, L, D, hm, M0, Meq, Nr, Nz, t_fin, M_obj=0.25):
    dr = R/Nr; dz = L/2/Nz
    dt = 0.9/(4*D/dr**2 + 2*D/dz**2)    # criterio de estabilidad (nodo del eje es el peor)
    r = np.arange(Nr+1)*dr
    M = np.full((Nr+1, Nz+1), M0)
    kr = D/(2*dr); kz = D/(2*dz)
    # pesos trapecio para el promedio  int M r dr dz
    wr = np.full(Nr+1, dr); wr[[0, -1]] = dr/2; wr = wr*r
    wz = np.full(Nz+1, dz); wz[[0, -1]] = dz/2
    W = np.outer(wr, wz); W = W/W.sum()
    t = 0; Mant = M0; t25 = np.nan
    ri = r[1:-1, None]
    while t < t_fin:
        Mn = M.copy()
        lap_z = (M[:-1, 2:] - 2*M[:-1, 1:-1] + M[:-1, :-2])/dz**2
        # nodos interiores en r
        Mn[1:-1, 1:-1] = M[1:-1, 1:-1] + dt*D*((M[2:, 1:-1] - 2*M[1:-1, 1:-1] + M[:-2, 1:-1])/dr**2
                                               + (M[2:, 1:-1] - M[:-2, 1:-1])/(2*ri*dr) + lap_z[1:])
        # eje: (1/r)dM/dr -> d2M/dr2, queda 4(M1-M0)/dr2
        Mn[0, 1:-1] = M[0, 1:-1] + dt*D*(4*(M[1, 1:-1] - M[0, 1:-1])/dr**2 + lap_z[0])
        # bordes con diferencias de 2do orden (como en la barra del curso)
        Mn[-1, :] = (kr*(4*Mn[-2, :] - Mn[-3, :]) + hm*Meq)/(hm + 3*kr)   # manto
        Mn[:, 0] = (kz*(4*Mn[:, 1] - Mn[:, 2]) + hm*Meq)/(hm + 3*kz)     # cara de corte
        Mn[:, -1] = (4*Mn[:, -2] - Mn[:, -3])/3                            # simetria
        M = Mn; t += dt
        Mm = (W*M).sum()
        if np.isnan(t25) and Mm <= M_obj:
            t25 = t - dt + (Mant - M_obj)/(Mant - Mm)*dt
            break
        Mant = Mm
    return t25, dt
