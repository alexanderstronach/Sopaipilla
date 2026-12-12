# Secado natural de leña de eucalipto en Talca

Modelo bidimensional transiente de difusión de humedad en un leño de *Eucalyptus globulus*.

Proyecto semestral IIQ2003 Fenómenos de Transporte, Pontificia Universidad Católica de Chile, 2º semestre 2026.
Integrantes: Francisca Pozo Parot, Cristina Undurraga Errázuriz, Alexander Stronach Taverne.

---

## Contenido

1. [Descripción del proyecto](#1-descripción-del-proyecto)
2. [Sistema modelado](#2-sistema-modelado)
3. [Esquema del sistema](#3-esquema-del-sistema)
4. [Método numérico](#4-método-numérico)
5. [Independencia de grilla y validación](#5-independencia-de-grilla-y-validación)
6. [Cómo ejecutar el código](#6-cómo-ejecutar-el-código)
7. [Resultados: gráficos y tablas](#7-resultados-gráficos-y-tablas)
8. [Estructura del repositorio](#8-estructura-del-repositorio)
9. [Nomenclatura, parámetros y fuentes](#9-nomenclatura-parámetros-y-fuentes)
10. [Declaración de uso de IA](#10-declaración-de-uso-de-ia)
11. [Referencias](#11-referencias)

---

## 1. Descripción del proyecto

La leña es una de las principales fuentes de calefacción residencial en el centro-sur de Chile. En Talca y Maule, comunas con Plan de Descontaminación Atmosférica (D.S. N.º 49/2015) [1], la combustión residencial de leña es la principal fuente de material particulado fino MP2,5. Cuando la leña está húmeda, parte de la energía se gasta en evaporar agua y la combustión es incompleta: un calefactor de doble cámara emite el doble de MP2,5 con leña de 40 % de humedad que con leña de 25 % [2]. Por eso la NCh 2907 y el Ministerio de Energía definen como leña seca la que tiene 25 % de humedad o menos en base seca [3].

**Problema:** el secado natural depende del clima y del tamaño de la leña, y si no se planifica, la leña llega húmeda al invierno.

**Objetivo:** calcular el tiempo $t_{25}$ que tarda un leño de eucalipto en alcanzar una humedad media $\bar{M}$ de 25 % en base seca, en las condiciones de enero y julio de Talca, para diámetros $d$ de 15 y 10 cm, e identificar si quedan zonas húmedas en su interior.

**Vínculo con la sustentabilidad:** el modelo sirve para planificar el secado antes de la temporada de calefacción (cuándo cortar y de qué tamaño partir la leña), lo que apunta a menos emisiones de MP2,5, mejor calidad del aire y un uso más eficiente de la biomasa como combustible renovable.

## 2. Sistema modelado

**Sistema físico:** un leño individual de eucalipto, cilíndrico, de radio $R$ y largo $L$, apilado bajo techo (sin lluvia) y rodeado de aire de Talca con temperatura $T$, humedad relativa $HR$ y velocidad de viento $u$.

**Fenómeno de transporte:** transferencia de masa. El agua difunde desde el interior del leño hacia su superficie (manto y caras de corte) y desde ahí pasa al aire por convección.

**Variable:** contenido de humedad en base seca, $M(r,z,t)$ [kg agua / kg madera seca].

**Ecuación gobernante** (derivación completa en las Entregas 1 y 2 [11]). Del balance de masa de agua en un elemento anular, con flujo difusivo $\mathbf{J} = -\rho_s D \nabla M$ y sin generación, para $\rho_s$ y $D$ constantes:

$$\frac{\partial M}{\partial t}=D\left[\frac{1}{r}\frac{\partial}{\partial r}\left(r\frac{\partial M}{\partial r}\right)+\frac{\partial^2 M}{\partial z^2}\right],\qquad 0<r<R,\quad 0<z<L/2$$

**Condición inicial y condiciones de borde:**

| Frontera | Condición | Significado |
|---|---|---|
| $t = 0$ | $M = M_0$ | leña recién cortada, humedad uniforme |
| $r = 0$ (eje) | $\partial M/\partial r = 0$ | simetría |
| $z = L/2$ (plano medio) | $\partial M/\partial z = 0$ | simetría entre las dos mitades del leño |
| $r = R$ (manto) | $-D\,\partial M/\partial r = h_m(M_s - M_{eq})$ | el agua sale al aire |
| $z = 0$ (cara de corte) | $D\,\partial M/\partial z = h_m(M_s - M_{eq})$ | el agua sale al aire |

- $M_{eq}$ es la humedad de la madera en equilibrio con el aire. Se calcula con la isoterma de Hailwood–Horrobin [8].
- $h_m$ [m/s] es el coeficiente de transferencia de masa. Se calcula con la correlación de Sherwood de Churchill–Bernstein [12] para un cilindro en flujo cruzado, y se lleva a base $M$ de la madera con la pendiente de la isoterma.
- El flujo de agua hacia el aire es $J = \rho_s h_m (M_s - M_{eq})$ [kg/(m²·s)].

**Indicador:** $t_{25}$, el primer instante en que la humedad media $\bar{M}$ baja de 0,25 kg/kg.

**Supuestos:**
- Leño cilíndrico, homogéneo, sin corteza; volumen y densidad seca $\rho_s$ constantes (sin contracción ni grietas).
- Simetría angular (sin dependencia de $\theta$) y respecto del plano medio, por lo que se simula un cuarto del corte axial.
- Humedad inicial $M_0$ uniforme.
- Difusividad efectiva $D$ constante e isótropa (igual en $r$ y $z$, e independiente de $M$).
- $T$ y $HR$ del aire constantes en cada escenario; se omite el balance de energía.
- Leño protegido de la lluvia y sin radiación solar.

## 3. Esquema del sistema

![Esquema del sistema](figures/esquema_sistema.png)

*Izquierda:* el leño en el aire; las flechas azules son el agua que sale por el manto y por las caras de corte, y la zona verde es el cuarto que se simula. *Derecha:* el dominio de cálculo, con la ecuación, la condición inicial y las cuatro condiciones de borde. Las fronteras azules intercambian agua con el aire y las grises discontinuas son de simetría.

## 4. Método numérico

### 4.1 Discretización espacial: volúmenes finitos

El dominio $0 \le r \le R$, $0 \le z \le L/2$ se divide en $N_r \times N_z$ celdas con $\Delta r = R/N_r$ y $\Delta z = L/(2N_z)$. Como el problema es axisimétrico, cada celda $P$ es un **anillo** entre los radios $r_w$ y $r_e$, con volumen y áreas:

$$V_P=\pi(r_e^2-r_w^2)\,\Delta z,\qquad A_r=2\pi r_f\,\Delta z,\qquad A_z=\pi(r_e^2-r_w^2)$$

donde $r_f$ es el radio de la cara ($r_w$ o $r_e$). La ecuación se integra sobre cada anillo (no se aproxima punto a punto), como en el tratamiento de difusión en madera de da Silva et al. [4] y el formulario del curso [9]. El término de acumulación es $V_P\,dM_P/dt$ y cada cara aporta un flujo:

- **Cara interior:** el gradiente se aproxima por la diferencia entre centros de celda, lo que da una conductancia $G_f = D A_f/\Delta x_f$ (con $\Delta x_f = \Delta r$ o $\Delta z$) y un aporte $G_f(M_{vec} - M_P)$.
- **Eje ($r = 0$):** el área de la cara es cero, así que no hay flujo y se cumple la simetría sin evaluar el término $1/r$, que es singular en $r = 0$.
- **Plano medio ($z = L/2$):** flujo cero por simetría.
- **Cara expuesta al aire:** se igualan el flujo difusivo entre el centro de la celda y la cara (a distancia $\delta$, medio paso) y el flujo convectivo hacia el aire, y se elimina $M_s$:

$$\frac{D}{\delta}(M_P-M_s)=h_m(M_s-M_{eq})\quad\Longrightarrow\quad G_b=\frac{A_b\,h_m}{1+h_m\delta/D},\qquad \text{aporte}=G_b\,(M_{eq}-M_P)$$

Así se obtiene un sistema $d\mathbf{M}/dt = \mathbf{A}\mathbf{M} + \mathbf{b}$, con $\mathbf{A}$ dispersa (5 diagonales).

### 4.2 Discretización temporal: Euler implícito

Todas las tasas se evalúan en el tiempo nuevo $n+1$:

$$V_P\frac{M_P^{n+1}-M_P^{n}}{\Delta t}=\sum_{\text{interiores}}G_f\,\left(M_{vec}^{n+1}-M_P^{n+1}\right)+\sum_{\text{expuestas}}G_b\,\left(M_{eq}-M_P^{n+1}\right)$$

En forma matricial, $(\mathbf{I} - \Delta t\,\mathbf{A})\,\mathbf{M}^{n+1} = \mathbf{M}^n + \Delta t\,\mathbf{b}$. Como $\mathbf{A}$ no cambia en el tiempo, la matriz se factoriza una sola vez (LU dispersa, `scipy.sparse.linalg.splu`) y en cada paso solo se resuelve con esa factorización.

### 4.3 Cálculo de $t_{25}$

La humedad media se calcula ponderando por volumen, porque los anillos de afuera son más grandes que los de adentro: $\bar{M} = \sum_P V_P M_P / \sum_P V_P$. Cuando dos pasos encierran $\bar{M} = 0{,}25$, $t_{25}$ se obtiene por interpolación lineal, y con la misma interpolación se reconstruye el campo para obtener la humedad máxima $M_{max}$ en ese instante.

### 4.4 Por qué este método

- **Es conservativo:** al balancear flujos en cada anillo, el agua que sale de una celda entra exactamente a la vecina, y el balance global se cumple por construcción. Es lo natural para un problema que nace de un balance de masa.
- **Trata bien la geometría cilíndrica:** las áreas de los anillos crecen con $r$ y el eje no genera singularidad.
- **Condición de borde convectiva exacta en la cara:** la conductancia $G_b$ incorpora en serie la resistencia interna (medio paso) y la del aire.
- **Estable con pasos grandes:** la ecuación es parabólica. Un esquema explícito (FTCS, módulo 4 del curso) solo es estable si $\Delta t \le 1/(4D/\Delta r^2 + 2D/\Delta z^2)$, lo que con nuestra malla da $\Delta t$ = 746 s. Euler implícito es incondicionalmente estable y permite $\Delta t$ = 5400 s (0,0625 d) sin oscilaciones. La sección 8 del notebook compara ambos y dan el mismo resultado ($t_{25}$ = 6,42 d con FTCS y 6,48 d con Euler implícito).
- El método SOR (módulo 5) resuelve problemas estacionarios (elípticos), por lo que no aplica directamente a este problema transiente.

## 5. Independencia de grilla y validación

**Variable comparada:** $t_{25}$, caso enero con $d$ = 15 cm.
**Criterio:** la malla se acepta si $t_{25}$ cambia menos de 0,5 % respecto de la siguiente más fina.

| Malla $N_r \times N_z$ | $t_{25}$ [d] | Cambio relativo |
|---|---|---|
| 12 × 18 | 6,503 | – |
| 24 × 36 | 6,482 | 0,322 % |
| 48 × 72 | 6,477 | 0,080 % |

![](figures/grilla.png)

**Se usa $N_r \times N_z$ = 24 × 36:** pasar a 48 × 72 cambia $t_{25}$ en solo 0,08 % y cuadruplica el número de celdas.

**Paso de tiempo** (malla 24 × 36): $\Delta t$ = 0,125 / 0,0625 / 0,03125 d da $t_{25}$ = 6,530 / 6,482 / 6,458 d. Al refinar desde 0,0625 d el cambio es 0,37 %, bajo el criterio, así que **se usa $\Delta t$ = 0,0625 d**.

**Validación con solución analítica.** Si se sellan las caras de corte, el agua solo sale por el manto y el problema es radial, con solución exacta (cilindro infinito con borde convectivo [10]):

$$\frac{\bar{M}(t)-M_{eq}}{M_0-M_{eq}}=\sum_{n=1}^{\infty}\frac{4Bi_m^2}{\lambda_n^2\left(\lambda_n^2+Bi_m^2\right)}\exp\left(-\frac{\lambda_n^2Dt}{R^2}\right),\qquad \lambda_nJ_1(\lambda_n)=Bi_m\,J_0(\lambda_n),\qquad Bi_m=\frac{h_mR}{D}$$

Con 40 términos: $t_{25}$ analítico = 7,955 d y simulado = 8,012 d, una diferencia de **0,72 %**. La diferencia máxima de $\bar{M}$ en 40 días es de 1,86 puntos porcentuales.

![](figures/validacion.png)

## 6. Cómo ejecutar el código

**Requisitos:** Python 3.10 o superior (probado con Python 3.13) y las librerías de `requirements.txt`:

| Librería | Versión probada | Uso |
|---|---|---|
| numpy | 2.5.3 | arreglos y cálculo |
| scipy | 1.18.1 | matrices dispersas, LU, funciones de Bessel, raíces |
| matplotlib | 3.11.2 | figuras |
| jupyter | – | ejecutar el notebook |

**Pasos:**

```bash
# 1. clonar el repositorio
git clone https://github.com/USUARIO/REPOSITORIO.git
cd REPOSITORIO

# 2. instalar librerías
pip install -r requirements.txt

# 3. abrir el notebook principal
jupyter notebook secado_lena.ipynb
```

4. En Jupyter, ejecutar **Kernel → Restart & Run All**. Las celdas deben correr en orden, desde la carpeta raíz del repositorio (para que funcione `from src...`). Todo tarda menos de un minuto.
5. Las figuras se guardan solas en `figures/` (la carpeta se crea si no existe).

Para probar otros casos basta con cambiar los valores de la **sección 1 del notebook** (geometría, propiedades, clima, malla) y volver a ejecutar todo. La relación entre cada símbolo y su nombre en el código está en la [sección 9](#9-nomenclatura-parámetros-y-fuentes).

**Funciones principales:**

| Función | Archivo | Qué hace |
|---|---|---|
| `humedad_equilibrio(T_C, HR)` | `src/propiedades.py` | $M_{eq}$ [kg/kg] con la isoterma de Hailwood–Horrobin |
| `h_masa(T_C, HR, u, d, rho_s)` | `src/propiedades.py` | $h_m$ [m/s] y $Sh$ con Churchill–Bernstein |
| `resolver(R, L, D, hm, M0, Meq, Nr, Nz, dt, t_fin)` | `src/solver.py` | **solver principal**: volúmenes finitos + Euler implícito. Devuelve $\bar{M}(t)$, $t_{25}$, el campo $M(r,z)$ al cruce y $M_{max}$ |
| `analitica_radial(t, R, D, hm, M0, Meq)` | `src/solver.py` | solución exacta del cilindro infinito (validación) |
| `resolver_ftcs(...)` | `src/solver.py` | versión explícita FTCS, solo para comparar |
| `esquema_sistema`, `graficar_*` | `src/graficos.py` | esquema y figuras de resultados |

## 7. Resultados: gráficos y tablas

Parámetros base de la sección 9, malla 24 × 36, $\Delta t$ = 0,0625 d y 30 días simulados.

| Mes | $d$ [cm] | $Sh$ | $h_m$ [m/s] | $t_{25}$ [d] | $M_{max}$ al cruce [% b.s.] |
|---|---|---|---|---|---|
| Enero | 15 | 82,35 | $3{,}42\times10^{-6}$ | 6,48 | 57,5 |
| Enero | 10 | 65,14 | $4{,}06\times10^{-6}$ | 3,16 | 52,7 |
| Julio | 15 | 57,36 | $3{,}99\times10^{-7}$ | 11,40 | 38,8 |
| Julio | 10 | 45,83 | $4{,}78\times10^{-7}$ | 5,72 | 36,3 |

### `figures/curvas.png`: humedad media en el tiempo

![](figures/curvas.png)

Humedad media $\bar{M}(t)$ del leño para los cuatro escenarios; la línea negra es el 25 % de leña seca.
- **Clima:** con $d$ = 15 cm, julio tarda 4,92 días más que enero (+75,9 %). En julio el aire es más húmedo ($M_{eq}$ = 17,5 % contra 9,2 %), así que la fuerza impulsora $M - M_{eq}$ es menor, y el viento es más débil, lo que baja $h_m$ unas 9 veces.
- **Tamaño:** bajar de 15 a 10 cm reduce $t_{25}$ a la mitad (51,2 % en enero y 49,9 % en julio). El agua recorre menos distancia hasta la superficie y hay más área expuesta por volumen.
- **Implicancia:** la leña se seca mucho más rápido si se corta y parte en trozos delgados durante el verano, lo que permite llegar al invierno con leña bajo 25 % y reducir las emisiones de MP2,5.

### `figures/perfil.png`: humedad dentro del leño al llegar a 25 % de media

![](figures/perfil.png)

Campo $M(r,z)$ para enero y $d$ = 15 cm en $t = t_{25}$. El manto (derecha) y la cara de corte (abajo) ya están cerca de $M_{eq}$, pero el centro del leño (esquina superior izquierda, entre el eje y el plano medio) sigue en $M_{max}$ = **57,5 %**.
- **Implicancia:** un leño puede cumplir $\bar{M}$ = 25 % y tener el interior todavía muy húmedo, que es lo que se quema al final y produce más humo. Si se quiere que todo el leño esté seco, el criterio debe ser $M_{max}$ y no $\bar{M}$.

### Sensibilidad (salida de la sección 7 del notebook)

| Cambio (enero, $d$ = 15 cm) | $t_{25}$ [d] | Variación |
|---|---|---|
| Caso base | 6,48 | – |
| $D$ tangencial = $1{,}19\times10^{-9}$ m²/s [6] | 12,30 | +89,7 % |
| $M_0$ = 0,90 kg/kg [6] | 5,11 | −21,2 % |
| $\rho_s$ = 543,2 kg/m³ [16] | 6,49 | +0,2 % |
| $HR$ enero = 65 % [17] | 7,26 | +12,0 % |
| $D$ = $5{,}85\times10^{-12}$ m²/s [15] | ≈ 2450 (6,7 años) | – |

$D$ es el parámetro que más influye en el resultado; $\rho_s$ casi no afecta. Para predecir tiempos reales es necesario calibrar $D$ y $h_m$ con mediciones de terreno.

### `figures/esquema_sistema.png`, `figures/grilla.png`, `figures/validacion.png`

Están descritas en las secciones 3 y 5.

## 8. Estructura del repositorio

```
.
├── README.md               este archivo
├── requirements.txt        librerías necesarias
├── secado_lena.ipynb       ARCHIVO PRINCIPAL: parámetros, verificación, resultados y figuras
├── src/                    módulos con las funciones
│   ├── __init__.py
│   ├── propiedades.py      humedad de equilibrio y coeficiente de transferencia de masa
│   ├── solver.py           volúmenes finitos + Euler implícito, solución analítica, FTCS
│   └── graficos.py         esquema del sistema y gráficos de resultados
└── figures/                figuras generadas por el notebook
    ├── esquema_sistema.png
    ├── grilla.png
    ├── validacion.png
    ├── curvas.png
    └── perfil.png
```

## 9. Nomenclatura, parámetros y fuentes

| Símbolo | Variable en el código | Significado | Valor base | Unidad | Fuente |
|---|---|---|---|---|---|
| $M$ | `M` | contenido de humedad, base seca | – | kg/kg | – |
| $\bar{M}$ | `Mmed` | humedad media del leño | – | kg/kg | – |
| $M_{max}$ | `Mmax25` | humedad máxima en el leño en $t_{25}$ | – | kg/kg | – |
| $M_0$ | `M0` | humedad inicial | 1,20 | kg/kg | [5] |
| $M_{eq}$ | `Meq` | humedad de equilibrio con el aire | 0,0919 (enero), 0,1753 (julio) | kg/kg | [8] |
| $M_s$ | – | humedad en la superficie | – | kg/kg | – |
| $t_{25}$ | `t25` | tiempo para llegar a $\bar{M}$ = 0,25 | – | s (se reporta en d) | [3] |
| $r$, $z$ | `rc`, `zc` | coordenadas radial y axial | – | m | – |
| $R$ | `R` | radio del leño ($R = d/2$) | 0,075 (y 0,050) | m | supuesto |
| $d$ | `d` | diámetro del leño | 0,15 (y 0,10) | m | supuesto |
| $L$ | `L` | largo del leño | 0,30 | m | supuesto |
| $\rho_s$ | `rho_s` | densidad básica | 514 | kg/m³ | [5] |
| $D$ | `D` | difusividad efectiva de humedad | $2{,}30\times10^{-9}$ | m²/s | [6] |
| $h_m$ | `hm` | coeficiente de transferencia de masa | según mes y $d$ | m/s | [12] |
| $J$ | – | flujo de agua hacia el aire | – | kg/(m²·s) | – |
| $Sh$ | `Sh` | número de Sherwood | – | – | [12] |
| $Bi_m$ | – | número de Biot de masa, $h_m R/D$ | – | – | – |
| $T$ | `T` | temperatura del aire | 22,2 (enero), 8,2 (julio) | °C | [7] |
| $HR$ | `HR` | humedad relativa del aire | 0,50 (enero), 0,83 (julio) | – | [7] |
| $u$ | `u` | velocidad del viento | 2,4837 (enero), 1,3221 (julio) | m/s | [14] |
| $D_{va}$ | `Dva` | difusividad del vapor de agua en aire | $2{,}614\times10^{-5}$ | m²/s | [13] |
| $\nu$ | `nu` | viscosidad cinemática del aire | $1{,}525\times10^{-5}$ | m²/s | [13] |
| $N_r$, $N_z$ | `Nr`, `Nz` | número de celdas en $r$ y en $z$ | 24, 36 | – | sección 5 |
| $\Delta t$ | `dt` | paso de tiempo | 0,0625 | d | sección 5 |

## 10. Declaración de uso de IA

Se utilizó Claude (Anthropic) como asistente para: revisar la formulación del balance y de las condiciones de borde, apoyar la escritura y depuración del código en Python, generar el esquema del sistema y redactar parte de este README. Todos los parámetros, fuentes y resultados fueron revisados y verificados por el grupo, que es responsable del contenido final.

## 11. Referencias

[1] Ministerio del Medio Ambiente, "Decreto Supremo N.º 49/2015. Plan de Descontaminación Atmosférica para las comunas de Talca y Maule," Biblioteca del Congreso Nacional de Chile, 2016.

[2] Ministerio del Medio Ambiente, factores de emisión de MP2,5 de calefactores a leña según humedad del combustible, 2023.

[3] Ministerio de Energía de Chile, "Preguntas frecuentes sobre la Ley de Biocombustibles Sólidos," s. f.

[4] W. P. da Silva, C. M. D. P. S. e Silva, A. F. Rodrigues y R. M. F. de Figueirêdo, "One-dimensional numerical solution of the diffusion equation to describe wood drying: comparison with two- and three-dimensional solutions," *Journal of Wood Science*, vol. 61, pp. 364–371, 2015, doi: 10.1007/s10086-015-1479-6.

[5] H. E. Bown y J.-P. Lasserre, "An air-drying model for piled logs of *Eucalyptus globulus* and *Eucalyptus nitens* in Chile," *New Zealand Journal of Forestry Science*, vol. 45, art. 17, 2015, doi: 10.1186/s40490-015-0047-6.

[6] M. Amer, B. Kabouchi, S. El Alami, B. Azize, M. Rahouti, A. Famiri y A. Fidah, "Water sorption/desorption kinetics and convective drying of *Eucalyptus globulus* wood," *Journal of the Korean Wood Science and Technology*, vol. 47, no. 5, pp. 557–566, 2019, doi: 10.5658/WOOD.2019.47.5.557.

[7] Climate-Data.org, "Clima de Talca," s. f.

[8] W. Simpson y A. TenWolde, "Physical properties and moisture relations of wood," en *Wood Handbook: Wood as an Engineering Material*, cap. 3, USDA Forest Service, Forest Products Laboratory, FPL-GTR-113, 1999.

[9] Pontificia Universidad Católica de Chile, "Formulario IIQ2003," material del curso, s. f.

[10] F. P. Incropera, D. P. DeWitt, T. L. Bergman y A. S. Lavine, *Fundamentals of Heat and Mass Transfer*, 6.ª ed. Hoboken, NJ: Wiley, 2007, cap. 5.

[11] F. M. Pozo Parot, C. M. Undurraga Errázuriz y A. K. Stronach Taverne, "Proyecto semestral, Entregas 1 y 2," IIQ2003, Pontificia Universidad Católica de Chile, 2026.

[12] S. W. Churchill y M. Bernstein, "A correlating equation for forced convection from gases and liquids to a circular cylinder in crossflow," *Journal of Heat Transfer*, vol. 99, no. 2, pp. 300–306, 1977, doi: 10.1115/1.3450685.

[13] *Properties of Air: A Manual for Use in Biophysical Ecology*, 5.ª ed., tabla 5.

[14] Dirección Meteorológica de Chile, "Anuario meteorológico 2025," estación Panguilemo, p. 134.

[15] K. Yuniarti, G. Brodie, B. Ozarska, G. Harris y G. Waugh, "A mathematical model for moisture movement during continuous and intermittent drying of *Eucalyptus saligna*," *European Journal of Wood and Wood Products*, 2018.

[16] ODEPA, densidad básica de *Eucalyptus globulus*, s. f. *(completar título)*

[17] Tabla de humedad relativa mensual de Talca. *(completar fuente)*
