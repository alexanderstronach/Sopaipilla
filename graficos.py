"""
graficos.py
Figuras del proyecto: esquema del sistema y graficos de resultados.
Cada funcion recibe una ruta y guarda la figura en PNG.
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Ellipse, FancyArrowPatch

DIA = 86400.0   # [s/dia]

# colores usados en todas las figuras
C_MADERA = '#d9b382'
C_AIRE = '#2a7ab0'
C_SIMETRIA = '#555555'
C_ENERO = '#d1621f'
C_JULIO = '#2a6fb0'


def _flecha(ax, x0, y0, x1, y1, color, lw=2.2):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle='-|>',
                                 mutation_scale=16, lw=lw, color=color))


def esquema_sistema(ruta):
    """Esquema del leño, del dominio de calculo, flujos y condiciones de borde.

    En los dos paneles z va en horizontal (a lo largo del leño) y r en vertical.
    """
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(14, 5.8),
                                 gridspec_kw={'width_ratios': [1, 1.2]})

    # ---------- izquierda: leño completo en el aire ----------
    a1.set_xlim(-1.0, 11.0); a1.set_ylim(-1.8, 7.0); a1.axis('off')
    a1.add_patch(Rectangle((1, 1.5), 8, 3, fc=C_MADERA, ec='k', lw=1.5))
    a1.add_patch(Ellipse((1, 3), 0.9, 3, fc='#c79a63', ec='k', lw=1.5))
    a1.add_patch(Ellipse((9, 3), 0.9, 3, fc='#c79a63', ec='k', lw=1.5))
    # cuarto simulado (z de 0 a L/2, r de 0 a R)
    a1.add_patch(Rectangle((1, 3), 4, 1.5, fc='#8bc34a', alpha=0.55, ec='#33691e', lw=2))
    a1.text(3, 3.75, 'dominio simulado', ha='center', va='center', fontsize=10, color='#1b3a0c')
    a1.plot([0.2, 9.8], [3, 3], '-.', color=C_SIMETRIA, lw=1.3)
    a1.text(10.0, 3, 'eje', va='center', fontsize=10, color=C_SIMETRIA)
    a1.plot([5, 5], [1.5, 4.5], '--', color=C_SIMETRIA, lw=1.3)
    a1.text(5, 2.2, 'plano\nmedio', ha='center', fontsize=9.5, color=C_SIMETRIA,
            bbox=dict(fc=C_MADERA, ec='none', pad=1))
    # dimensiones
    a1.annotate('', (1, -0.6), (9, -0.6), arrowprops=dict(arrowstyle='<->', lw=1.2))
    a1.text(5, -1.2, r'$L$ = 0,30 m', ha='center', fontsize=11)
    a1.annotate('', (9.7, 3), (9.7, 4.5), arrowprops=dict(arrowstyle='<->', lw=1.2))
    a1.text(9.85, 3.75, r'$R$', fontsize=12, va='center')
    # agua que sale al aire (manto arriba y abajo, caras de corte a los lados)
    for x in [2.0, 4.0, 6.0, 8.0]:
        _flecha(a1, x, 4.6, x, 5.5, C_AIRE)
        _flecha(a1, x, 1.4, x, 0.5, C_AIRE)
    _flecha(a1, 0.5, 3.4, -0.6, 3.4, C_AIRE)
    _flecha(a1, 9.5, 2.6, 10.6, 2.6, C_AIRE)
    a1.text(5, 6.1, r'aire de Talca:  $T$, $HR$, $u$  $\rightarrow$  $M_{eq}$, $h_m$', ha='center',
            fontsize=11, color=C_AIRE)
    a1.text(5, -1.75, 'flechas azules: agua que sale del leño al aire', ha='center',
            fontsize=10, color=C_AIRE)
    a1.set_title('Leño de eucalipto secándose al aire', fontsize=13)

    # ---------- derecha: dominio de calculo (z horizontal, r vertical) ----------
    a2.set_xlim(-3.4, 9.6); a2.set_ylim(-2.6, 7.4); a2.axis('off')
    W, H = 6.0, 4.0                                       # ancho = L/2, alto = R
    a2.add_patch(Rectangle((0, 0), W, H, fc='#e8f5e0', ec='none'))
    a2.plot([0, W], [H, H], color=C_AIRE, lw=3.5)        # r = R, manto
    a2.plot([0, 0], [0, H], color=C_AIRE, lw=3.5)        # z = 0, cara de corte
    a2.plot([0, W], [0, 0], '--', color=C_SIMETRIA, lw=2)  # r = 0, eje
    a2.plot([W, W], [0, H], '--', color=C_SIMETRIA, lw=2)  # z = L/2, plano medio

    # ecuacion, condicion inicial e incognita
    a2.text(W/2, 2.75, r'$\dfrac{\partial M}{\partial t}=D\left[\dfrac{1}{r}\dfrac{\partial}{\partial r}'
            r'\left(r\dfrac{\partial M}{\partial r}\right)+\dfrac{\partial^2 M}{\partial z^2}\right]$',
            ha='center', va='center', fontsize=12.5)
    a2.text(W/2, 1.35, r'C.I.:  $M(r,z,0)=M_0$', ha='center', fontsize=11.5)
    a2.text(W/2, 0.6, r'incógnita: $M(r,z,t)$  [kg/kg b.s.]', ha='center', fontsize=10)

    # manto (arriba)
    for x in [1.2, 3.0, 4.8]:
        _flecha(a2, x, H + 0.05, x, H + 1.0, C_AIRE)
    a2.text(W/2, H + 1.35, r'manto, $r=R$:  $-D\,\partial_r M = h_m(M_s-M_{eq})$',
            ha='center', fontsize=11.5, color=C_AIRE)
    a2.text(W/2, H + 1.95, r'flujo de agua al aire:  $J=\rho_s h_m(M_s-M_{eq})$',
            ha='center', fontsize=10, color=C_AIRE)
    # cara de corte (izquierda)
    for y in [0.8, 2.0, 3.2]:
        _flecha(a2, -0.05, y, -1.0, y, C_AIRE)
    a2.text(-1.2, 2.0, 'cara de corte\n$z=0$:\n$D\\,\\partial_z M =$\n$h_m(M_s-M_{eq})$\n\n(mismo flujo $J$)',
            ha='right', va='center', fontsize=10.5, color=C_AIRE)
    # simetrias
    a2.text(W/2, -0.5, r'eje, $r=0$:  $\partial_r M = 0$', ha='center', fontsize=11,
            color=C_SIMETRIA)
    a2.text(W + 0.2, H/2, 'plano medio\n$z=L/2$:\n$\\partial_z M = 0$', ha='left',
            va='center', fontsize=11, color=C_SIMETRIA)
    # ejes coordenados
    _flecha(a2, 0, -1.4, 1.3, -1.4, 'k', lw=1.4); a2.text(1.4, -1.55, r'$z$', fontsize=13)
    _flecha(a2, 0, -1.4, 0, -0.75, 'k', lw=1.4); a2.text(-0.3, -0.95, r'$r$', fontsize=13)
    a2.text(W/2, -2.4, 'azul: intercambio con el aire      gris discontinuo: simetría',
            ha='center', fontsize=10)
    a2.set_title(r'Dominio de cálculo (cuarto del corte, sin dependencia de $\theta$)', fontsize=13)

    plt.tight_layout()
    fig.savefig(ruta, dpi=150, bbox_inches='tight')
    return fig


def graficar_curvas(resultados, ruta, M_obj=0.25):
    """Humedad media vs tiempo para cada escenario (mes, diametro)."""
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    for (mes, d), r in resultados.items():
        color = C_ENERO if mes == 'Enero' else C_JULIO
        ls = '-' if d > 0.12 else '--'
        ax.plot(r['t']/DIA, r['Mmed']*100, color=color, ls=ls, lw=2,
                label=f'{mes}, $d$ = {d*100:.0f} cm  ($t_{{25}}$ = {r["t25"]/DIA:.1f} d)')
    ax.axhline(M_obj*100, color='k', lw=1)
    ax.text(0.97, M_obj*100 + 1.5, r'leña seca: $\bar{M}$ = 25 % b.s.', fontsize=9, ha='right', transform=ax.get_yaxis_transform())
    ax.set_xlabel(r'$t$ [días]')
    ax.set_ylabel(r'humedad media $\bar{M}$ [% base seca]')
    ax.set_ylim(0, None)
    ax.grid(alpha=0.3); ax.legend(fontsize=9)
    plt.tight_layout(); fig.savefig(ruta, dpi=150)
    return fig


def graficar_perfil(r, ruta, titulo):
    """Campo de humedad M(r, z) en el instante en que la media llega al 25 %."""
    RR, ZZ = np.meshgrid(r['rc']*100, r['zc']*100, indexing='ij')
    fig, ax = plt.subplots(figsize=(5.5, 4.5))
    cs = ax.contourf(RR, ZZ, r['campo25']*100, 20, cmap='YlGnBu')
    fig.colorbar(cs, ax=ax, label=r'$M$ [% base seca]')
    ax.set_xlabel(r'$r$ [cm]   ($r=R$: manto)')
    ax.set_ylabel(r'$z$ [cm]   ($z=0$: cara de corte)')
    ax.set_title(titulo, fontsize=11)
    plt.tight_layout(); fig.savefig(ruta, dpi=150)
    return fig


def graficar_grilla(mallas, t25s, ruta):
    """t25 en funcion de la resolucion de la malla."""
    fig, ax = plt.subplots(figsize=(5, 3.6))
    etiquetas = [f'{nr}×{nz}' for nr, nz in mallas]
    ax.plot(range(len(mallas)), t25s, 'o-', color=C_ENERO)
    ax.set_xticks(range(len(mallas))); ax.set_xticklabels(etiquetas)
    ax.set_xlabel(r'malla  $N_r \times N_z$'); ax.set_ylabel('$t_{25}$ [días]')
    ax.set_title(r'Independencia de grilla (enero, $d$ = 15 cm)', fontsize=11)
    ax.grid(alpha=0.3)
    plt.tight_layout(); fig.savefig(ruta, dpi=150)
    return fig


def graficar_validacion(t, M_num, M_an, ruta, M_obj=0.25):
    """Comparacion simulacion (extremos sellados) vs solucion analitica radial."""
    fig, ax = plt.subplots(figsize=(5.5, 3.8))
    ax.plot(t/DIA, M_an*100, 'k', lw=2.2, label='analítica (cilindro infinito)')
    ax.plot(t/DIA, M_num*100, '--', color=C_ENERO, lw=2, label='simulación, extremos sellados')
    ax.axhline(M_obj*100, color='gray', ls=':')
    ax.set_xlabel(r'$t$ [días]'); ax.set_ylabel(r'$\bar{M}$ [% b.s.]')
    ax.set_title(r'Validación (enero, $d$ = 15 cm)', fontsize=11)
    ax.legend(); ax.grid(alpha=0.3)
    plt.tight_layout(); fig.savefig(ruta, dpi=150)
    return fig
