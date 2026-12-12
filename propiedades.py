"""
propiedades.py
Propiedades que alimentan las condiciones de borde del modelo:
  - humedad de equilibrio de la madera con el aire (Meq)
  - coeficiente de transferencia de masa superficial (hm)

Unidades SI. Humedades en base seca [kg agua / kg madera seca].
"""
import numpy as np


def humedad_equilibrio(T_C, HR):
    """Humedad de equilibrio de la madera, Meq [kg/kg base seca].

    Isoterma de Hailwood-Horrobin con los coeficientes del Wood Handbook
    (Simpson y TenWolde 1999, cap. 3, ec. 3-3).

    T_C : temperatura del aire [°C]
    HR  : humedad relativa del aire [fraccion, ej. 0.50 = 50 %]
    """
    F = 1.8*T_C + 32                      # la correlacion esta escrita en °F
    W = 330 + 0.452*F + 0.00415*F**2
    K = 0.791 + 4.65e-4*F - 1.34e-6*F**2
    K1 = 6.34 + 7.75e-4*F - 9.30e-5*F**2
    K2 = 1.09 + 2.84e-2*F - 9.04e-5*F**2
    q = K*HR
    Meq_pct = (1800/W)*(q/(1 - q) + (K1*q + 2*K1*K2*q**2)/(1 + K1*q + K1*K2*q**2))
    return Meq_pct/100                    # de % a kg/kg


def h_masa(T_C, HR, u, d, rho_s, Dva=2.614e-5, nu=1.525e-5):
    """Coeficiente de transferencia de masa hm [m/s], definido sobre (Ms - Meq).

    Paso 1: Sherwood con Churchill y Bernstein (1977) para un cilindro en
            flujo cruzado -> k_aire [m/s], con fuerza impulsora en densidad de vapor.
    Paso 2: se lleva a base humedad de la madera:
            hm = k_aire * rho_vsat / (rho_s * dMeq/dHR)

    T_C   : temperatura del aire [°C]
    HR    : humedad relativa [fraccion]
    u     : velocidad del viento [m/s]
    d     : diametro del leño [m]
    rho_s : densidad basica de la madera [kg madera seca / m3]
    Dva   : difusividad del vapor de agua en aire [m2/s] (25 °C, 1 atm)
    nu    : viscosidad cinematica del aire [m2/s] (25 °C, 1 atm)

    Devuelve (hm [m/s], Sh [-]).
    """
    Re = u*d/nu                           # Reynolds [-]
    Sc = nu/Dva                           # Schmidt [-]
    Sh = 0.3 + (0.62*Re**0.5*Sc**(1/3)/(1 + (0.4/Sc)**(2/3))**0.25
                * (1 + (Re/282000)**(5/8))**(4/5))
    k_aire = Sh*Dva/d                     # [m/s]

    # densidad de vapor saturado: presion de saturacion (Magnus) + gas ideal
    p_sat = 610.94*np.exp(17.625*T_C/(T_C + 243.04))          # [Pa]
    rho_vsat = p_sat*0.018015/(8.314*(T_C + 273.15))          # [kg/m3]

    # pendiente de la isoterma con diferencia central (HR +- 0.05)
    dMeq_dHR = (humedad_equilibrio(T_C, HR + 0.05)
                - humedad_equilibrio(T_C, HR - 0.05))/0.1     # [kg/kg]

    hm = k_aire*rho_vsat/(rho_s*dMeq_dHR)
    return hm, Sh
