# Secado de leña de eucalipto en Talca

Proyecto semestral IIQ2003 Fenómenos de Transporte, 2do semestre 2026 (PUC).
Francisca Pozo, Cristina Undurraga, Alexander Stronach.

## De qué se trata

En Talca y Maule la combustión de leña es la principal fuente de MP2,5 y la leña húmeda emite más. La NCh 2907 dice que leña seca es la que tiene 25% de humedad o menos en base seca. Modelamos cuánto demora un leño de *Eucalyptus globulus* en llegar a ese 25% en enero y en julio, para dos diámetros (15 y 10 cm).

## Modelo

Leño cilíndrico de radio R y largo L. Por simetría se simula la mitad (0 ≤ r ≤ R, 0 ≤ z ≤ L/2).

∂M/∂t = D [ (1/r) ∂/∂r (r ∂M/∂r) + ∂²M/∂z² ]

- t = 0: M = M0
- r = 0 y z = L/2: simetría (flujo cero)
- r = R (manto): −D ∂M/∂r = hm (Ms − Meq)
- z = 0 (cara de corte): D ∂M/∂z = hm (Ms − Meq)

M es humedad en base seca (kg agua/kg madera seca). Meq sale de la isoterma de Hailwood–Horrobin (Wood Handbook, cap. 3) y hm de Sherwood con Churchill–Bernstein, pasado a base M con la pendiente de la isoterma.

Supuestos: D constante e isótropo, T y HR del aire constantes en cada escenario, sin balance de energía, sin lluvia, volumen y densidad constantes.

## Método numérico

Volúmenes finitos (celdas en forma de anillo) y Euler implícito. En la cara expuesta se usa la conductancia Gb = A·hm/(1 + hm·δ/D), con δ = medio paso. El sistema (I − Δt·A)Mⁿ⁺¹ = Mⁿ + Δt·b se factoriza una vez con `splu`.

t25 = primer tiempo en que la humedad media (ponderada por volumen) baja de 25%, interpolando entre dos pasos.

También está la versión explícita FTCS del módulo 4 (`resolver_ftcs`), solo para comparar.

## Verificación

- Grilla (enero, 15 cm): 12×18 → 6,503 d; 24×36 → 6,482 d; 48×72 → 6,477 d. Se usa 24×36.
- Paso de tiempo: 0,125 / 0,0625 / 0,03125 días dan 6,530 / 6,482 / 6,458 d. Se usa 0,0625 d.
- Con extremos sellados el problema es solo radial y se compara con la solución analítica del cilindro (40 términos): 7,955 d analítico vs 8,012 d simulado (0,72%).

## Resultados

| Mes | d (cm) | hm (m/s) | t25 (días) | M máx. al cruce (% b.s.) |
|---|---|---|---|---|
| Enero | 15 | 3,42e-6 | 6,48 | 57,5 |
| Enero | 10 | 4,06e-6 | 3,16 | 52,7 |
| Julio | 15 | 3,99e-7 | 11,40 | 38,8 |
| Julio | 10 | 4,78e-7 | 5,72 | 36,3 |

Ojo que son tiempos para un leño solo con estos parámetros. Para tiempos reales hay que calibrar D y hm con mediciones.

## Cómo correrlo

```
pip install -r requirements.txt
jupyter notebook secado_lena.ipynb
```

Correr las celdas en orden. `modelo_secado.py` tiene que estar en la misma carpeta y tiene que existir la carpeta `figures/` (ahí se guardan los gráficos).

Archivos:
- `modelo_secado.py`: isoterma, hm, solver implícito, analítica radial, FTCS
- `secado_lena.ipynb`: parámetros, grilla, validación, resultados, sensibilidad
- `figures/`: gráficos

## Parámetros y fuentes

| | valor | fuente |
|---|---|---|
| R, L | 0,075 m (y 0,05), 0,30 m | supuesto |
| ρs | 514 kg/m³ | Bown y Lasserre (2015) |
| M0 | 1,20 kg/kg | Bown y Lasserre (2015) |
| D | 2,30e-9 m²/s | Amer et al. (2019), desorción radial |
| T, HR enero | 22,2 °C, 50% | climate-data.org, Talca |
| T, HR julio | 8,2 °C, 83% | climate-data.org, Talca |
| viento | 2,4837 m/s (enero), 1,3221 m/s (julio) | DMC, anuario 2025, Panguilemo |
| Dva, ν | 2,614e-5 y 1,525e-5 m²/s | Properties of Air, tabla 5 |
