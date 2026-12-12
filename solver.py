"""
solver.py
Solucion del modelo 2D (r, z) transiente de difusion de humedad en un leño:

    dM/dt = D * [ (1/r) d/dr (r dM/dr) + d2M/dz2 ]      0 < r < R,  0 < z < L/2

    t = 0      : M = M0
    r = 0      : dM/dr = 0                (eje de simetria)
    z = L/2    : dM/dz = 0                (plano medio)
    r = R      : -D dM/dr = hm (Ms - Meq) (manto)
    z = 0      :  D dM/dz = hm (Ms - Meq) (cara de corte)

Funciones:
    resolver          -> volumenes finitos + Euler implicito (metodo principal)
    analitica_radial  -> solucion exacta del cilindro infinito (para validar)
    resolver_ftcs     -> version explicita FTCS del modulo 4 (solo para comparar)

Unidades SI: m, s, kg/kg (base seca).
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import brentq
from scipy.special import j0, j1


def resolver(R, L, D, hm, M0, Meq, Nr, Nz, dt, t_fin, M_obj=0.25,
             sellado=False, guardar=None):
    """Volumenes finitos + Euler implicito sobre la mitad del leño.

    Parametros
    ----------
    R, L    : radio y largo total del leño [m]
    D       : difusividad efectiva de humedad [m2/s]
    hm      : coeficiente de transferencia de masa [m/s]
    M0, Meq : humedad inicial y de equilibrio [kg/kg b.s.]
    Nr, Nz  : numero de celdas en r (0..R) y en z (0..L/2)
    dt      : paso de tiempo [s]
    t_fin   : tiempo final de la simulacion [s]
    M_obj   : humedad objetivo [kg/kg] (0.25 = leña seca)
    sellado : True -> caras de corte sin intercambio (caso de validacion radial)
    guardar : cada cuantos pasos guardar el campo M(r,z) (None = no guardar)

    Devuelve un dict con
        t [s], Mmed (humedad media en el tiempo), t25 [s] (tiempo al objetivo),
        Mmax25 (humedad maxima en el leño al cruzar el objetivo), campo25 (campo
        al cruce), campo (campo final), rc, zc (centros de celda [m]), campos.
    """
    # --- malla: celdas con forma de anillo ---
    dr = R/Nr
    dz = (L/2)/Nz
    rc = (np.arange(Nr) + 0.5)*dr          # centro de cada celda en r [m]
    zc = (np.arange(Nz) + 0.5)*dz          # centro de cada celda en z [m]
    rw = np.arange(Nr)*dr                  # cara interior del anillo [m]
    re = rw + dr                           # cara exterior del anillo [m]
    V = np.pi*(re**2 - rw**2)*dz           # volumen de cada celda [m3]
    Az = np.pi*(re**2 - rw**2)             # area de las caras axiales [m2]

    # --- conductancias de las caras expuestas al aire ---
    # se igualan el flujo difusivo (centro -> cara) y el convectivo (cara -> aire):
    #   Gb = A*hm / (1 + hm*delta/D),  delta = medio paso   [m3/s]
    Gb_r = 2*np.pi*R*dz*hm/(1 + hm*(dr/2)/D)      # manto (una por fila j)
    Gb_z = Az*hm/(1 + hm*(dz/2)/D)                # cara de corte (una por anillo i)

    # --- ensamblaje: dM/dt = A M + b ---
    N = Nr*Nz
    idx = lambda i, j: i*Nz + j            # numeracion de la celda (i, j)
    A = sp.lil_matrix((N, N))
    b = np.zeros(N)
    for i in range(Nr):
        for j in range(Nz):
            p = idx(i, j)
            # cara exterior en r: vecina o manto
            if i < Nr - 1:
                G = D*2*np.pi*re[i]*dz/dr
                A[p, idx(i+1, j)] += G/V[i]; A[p, p] -= G/V[i]
            else:
                A[p, p] -= Gb_r/V[i]; b[p] += Gb_r*Meq/V[i]
            # cara interior en r (en r = 0 el area es cero -> simetria sin hacer nada)
            if i > 0:
                G = D*2*np.pi*rw[i]*dz/dr
                A[p, idx(i-1, j)] += G/V[i]; A[p, p] -= G/V[i]
            # cara hacia el plano medio (en j = Nz-1 el flujo es cero por simetria)
            if j < Nz - 1:
                G = D*Az[i]/dz
                A[p, idx(i, j+1)] += G/V[i]; A[p, p] -= G/V[i]
            # cara hacia la cara de corte: vecina o borde expuesto
            if j > 0:
                G = D*Az[i]/dz
                A[p, idx(i, j-1)] += G/V[i]; A[p, p] -= G/V[i]
            elif not sellado:
                A[p, p] -= Gb_z[i]/V[i]; b[p] += Gb_z[i]*Meq/V[i]

    # --- Euler implicito: (I - dt A) M^{n+1} = M^n + dt b ---
    # la matriz no cambia en el tiempo, asi que se factoriza (LU) una sola vez
    lu = spla.splu(sp.identity(N, format='csc') - dt*A.tocsc())

    w = np.repeat(V, Nz)/(V.sum()*Nz)      # pesos de volumen para el promedio

    n_pasos = int(round(t_fin/dt))
    t = np.arange(n_pasos + 1)*dt
    Mmed = np.zeros(n_pasos + 1); Mmed[0] = M0
    M = np.full(N, M0)
    campos = {}
    t25, Mmax25, campo25 = np.nan, np.nan, None

    # --- avance en el tiempo ---
    for n in range(1, n_pasos + 1):
        M_ant = M
        M = lu.solve(M + dt*b)
        Mmed[n] = w @ M
        if guardar and n % guardar == 0:
            campos[t[n]] = M.reshape(Nr, Nz).copy()
        # cruce del objetivo: interpolacion lineal entre los dos pasos que lo encierran
        if np.isnan(t25) and Mmed[n] <= M_obj:
            f = (Mmed[n-1] - M_obj)/(Mmed[n-1] - Mmed[n])
            t25 = t[n-1] + f*dt
            campo25 = ((1 - f)*M_ant + f*M).reshape(Nr, Nz)
            Mmax25 = campo25.max()

    return dict(t=t, Mmed=Mmed, t25=t25, Mmax25=Mmax25, campo25=campo25,
                campo=M.reshape(Nr, Nz), rc=rc, zc=zc, campos=campos)


def analitica_radial(t, R, D, hm, M0, Meq, nterm=40):
    """Humedad media exacta de un cilindro infinito con borde convectivo.

    Es la solucion del caso con caras de corte selladas (solo sale agua por el
    manto). Analoga a la conduccion transiente en un cilindro (Incropera, cap. 5):

        (Mmed - Meq)/(M0 - Meq) = sum 4 Bi^2 / (l^2 (l^2 + Bi^2)) exp(-l^2 D t / R^2)

    con Bi = hm R / D y l J1(l) = Bi J0(l).

    t      : tiempos [s] (escalar o arreglo)
    nterm  : numero de terminos de la serie
    """
    Bi = hm*R/D
    f = lambda x: x*j1(x) - Bi*j0(x)
    # raices: barrido fino para encontrar cambios de signo y despues brentq
    x = np.linspace(1e-6, 4*nterm + 10, 200000)
    y = f(x)
    cambios = np.where(np.sign(y[:-1]) != np.sign(y[1:]))[0][:nterm]
    lam = np.array([brentq(f, x[c], x[c+1]) for c in cambios])
    t = np.atleast_1d(t)
    coef = 4*Bi**2/(lam**2*(lam**2 + Bi**2))
    theta = (coef[:, None]*np.exp(-np.outer(lam**2, D*t/R**2))).sum(axis=0)
    return Meq + (M0 - Meq)*theta


def resolver_ftcs(R, L, D, hm, M0, Meq, Nr, Nz, t_fin, M_obj=0.25):
    """Version explicita FTCS (modulo 4 del curso), solo para comparar.

    Malla de nodos (r_i = i dr, z_j = j dz). Bordes con diferencias de
    segundo orden, como en el enfriamiento de la barra del curso.
    El paso de tiempo es el 90 % del maximo estable.

    Devuelve (t25 [s], dt usado [s]).
    """
    dr = R/Nr
    dz = (L/2)/Nz
    dt = 0.9/(4*D/dr**2 + 2*D/dz**2)       # estabilidad (el nodo del eje es el mas restrictivo)
    r = np.arange(Nr + 1)*dr
    M = np.full((Nr + 1, Nz + 1), M0)
    kr, kz = D/(2*dr), D/(2*dz)

    # pesos del trapecio para el promedio de M con peso r
    wr = np.full(Nr + 1, dr); wr[[0, -1]] = dr/2; wr = wr*r
    wz = np.full(Nz + 1, dz); wz[[0, -1]] = dz/2
    W = np.outer(wr, wz); W = W/W.sum()

    t, M_ant, t25 = 0.0, M0, np.nan
    ri = r[1:-1, None]
    while t < t_fin:
        Mn = M.copy()
        lap_z = (M[:-1, 2:] - 2*M[:-1, 1:-1] + M[:-1, :-2])/dz**2
        # nodos interiores
        Mn[1:-1, 1:-1] = M[1:-1, 1:-1] + dt*D*(
            (M[2:, 1:-1] - 2*M[1:-1, 1:-1] + M[:-2, 1:-1])/dr**2
            + (M[2:, 1:-1] - M[:-2, 1:-1])/(2*ri*dr) + lap_z[1:])
        # eje: (1/r) dM/dr -> d2M/dr2, el termino radial queda 4(M1 - M0)/dr2
        Mn[0, 1:-1] = M[0, 1:-1] + dt*D*(4*(M[1, 1:-1] - M[0, 1:-1])/dr**2 + lap_z[0])
        # bordes (segundo orden)
        Mn[-1, :] = (kr*(4*Mn[-2, :] - Mn[-3, :]) + hm*Meq)/(hm + 3*kr)   # manto
        Mn[:, 0] = (kz*(4*Mn[:, 1] - Mn[:, 2]) + hm*Meq)/(hm + 3*kz)     # cara de corte
        Mn[:, -1] = (4*Mn[:, -2] - Mn[:, -3])/3                            # plano medio
        M = Mn
        t += dt
        Mm = (W*M).sum()
        if Mm <= M_obj:
            t25 = t - dt + (M_ant - M_obj)/(M_ant - Mm)*dt
            break
        M_ant = Mm
    return t25, dt
