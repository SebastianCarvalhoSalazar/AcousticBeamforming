# Física y métodos

Convención e^{jωt}; fasores RMS; unidades SI. Las fuentes se describen por su velocidad volumétrica q [m³/s] y la presión en los receptores es p = H q, con H en Pa·s/m³.

## 1. Propagación

| Modelo | H_ri | Validez | Referencia |
|---|---|---|---|
| Monopolo en campo libre | jωρ0 e^{−jkr}/(4πr) | fuente pequeña frente a λ | Kinsler et al. (2000) |
| Pistón en pantalla infinita | jωρ0 e^{−jkr} D(θ)/(2πr), D = 2J1(ka sinθ)/(ka sinθ) | campo lejano de cada pistón: r ≫ a y r ≫ ka²/2; receptores delante de la pantalla | Beranek & Mellow (2012), ec. 13.101–13.102 |

Con ka → 0 el pistón en pantalla vale el doble que el monopolo libre, porque radia en un semiespacio (`tests/test_propagation_metrics.py`). Para el PC68-4 (a = 26 mm) ka vale 0,24 a 500 Hz y 1,9 a 4 kHz: la directividad individual no es despreciable en la parte alta.

**Supuesto no verificado experimentalmente:** se desprecia el acoplamiento mutuo de radiación entre altavoces. Cada uno se carga solo con su propia impedancia de radiación. AcousticSourceModeling lo evaluó en simulación (`docs/plan_acoplamiento_mutuo.md` §4f–4g): es despreciable para los filtros del arreglo lineal de 16 y para los filtros publicados de la matriz 8 × 8. En la matriz deja de serlo por debajo de unos 200 Hz si se acoplan las dos caras (−0,90 dB de contraste a 125 Hz con un diseño robusto recalculado). Con una caja cerrada por unidad solo se acopla la cara delantera, y el efecto queda en ≤ 0,25 dB (AcousticSourceModeling `docs/caja_cerrada.md`).

## 2. Diseño de las fuentes

Objetivo del código original: p_t = 1 Pa en los receptores de la zona brillante y 0 en la oscura.

- **Pressure matching (PM).** Minimiza ‖Hq − p_t‖². Sin regularizar, q = H⁺p_t (`pinv`).
- **Tikhonov.** Minimiza ‖Hq − p_t‖² + λ‖q‖², con q = (HᴴH + λI)⁻¹Hᴴp_t y λ = β·σ_max(H)².
- **PM robusto.** Con fuentes reales, la fuente i entrega g_i·q_i en lugar de q_i. Si las ganancias g_i son independientes, de media μ y varianza s² = E|g_i − μ|²:

  E‖H diag(g) q − p_t‖² = ‖μHq − p_t‖² + Σ_i s²|q_i|²‖h_i‖²

  Esto se deduce desarrollando el cuadrado. Los términos cruzados con E[g_i − μ] = 0 se anulan, y E[(g_i − μ)(g_j − μ)*] = s²δ_ij. Igualando a cero el gradiente respecto de q* de esa expresión más λ‖q‖²:

  q = (|μ|² HᴴH + s² diag(‖h_i‖²) + λI)⁻¹ μ* Hᴴ p_t

  La regularización resultante no se ajusta a mano: su peso es la dispersión de las fuentes. Las pruebas verifican la fórmula del error esperado contra 40 000 realizaciones (2 %) y la optimalidad local de la solución.
- **Control de contraste acústico (ACC).** Choi y Kim (2002) maximizan qᴴR_B q / qᴴ(R_D + β'I)q, con R_Z = H_ZᴴH_Z/N_Z y β' = β·tr(R_D)/N. La solución es el autovector generalizado de mayor autovalor. Se escala para dar la presión cuadrática media del objetivo en la zona brillante. No controla la fase ni la forma del campo dentro de la zona brillante.

## 3. Métricas

- **Contraste**: AC = 10·log10[(‖p_B‖²/N_B)/(‖p_D‖²/N_D)].
- **Error de reproducción**: ε = ‖p − p_t‖²/‖p_t‖², sobre todos los receptores o solo en la zona brillante.
- **Esfuerzo**: E = 10·log10(‖q‖²/q_ref²), donde q_ref es la velocidad volumétrica que necesita la fuente central sola para dar la misma presión cuadrática media en la zona brillante.

## 4. Herramienta de diseño (`design.py`)

- **Ganancias de las fuentes.** El banco da U_n(f) para n arreglos simulados y U_nom(f) para el altavoz nominal, ambos con la tensión vg. La ganancia es g = U/U_nom. Los arreglos 0 a n_est − 1 estiman μ y s² (solo para el PM robusto) y los demás evalúan el diseño.
- **Filtro de tensión.** El diseño pide la velocidad volumétrica q_i. Con el altavoz nominal y el modelo lineal, la tensión que la produce es V_i = q_i·vg/U_nom. Con una unidad real, esa misma tensión da g_i·q_i.
- **Excursión pico.** x_i = √2·|g_i q_i|/(ω·Sd), con Sd = π·a². Se usa U = Sd·u_diafragma, válido en pantalla infinita y sin tubo. Se informa el percentil 95, sobre los arreglos de evaluación, de la mayor excursión del arreglo.
- **Nivel y ganancia para el objetivo.** El nivel logrado es la presión RMS en la zona brillante, sqrt(‖p_B‖²/N_B). Como p es lineal en q, multiplicar los filtros por k = p_objetivo/mediana(nivel) lleva la mediana al objetivo sin cambiar el contraste. La tensión y la excursión se multiplican por k, y los límites se verifican contra esos valores.
- **Advertencias.**
  - Separación menor que 2a: es un error, porque los altavoces no caben.
  - Receptores a menos de 10·max(a, ka²/2) de una fuente: el modelo de campo lejano del pistón no aplica.
  - Frecuencias por encima de c/(2d): aliasing espacial. En un arreglo lineal con separación d, el campo se submuestrea si d > λ/2 (criterio de Nyquist espacial).
  - Tensión o excursión por encima de los límites dados.
- **Límites impuestos** (`enforce_limits`). En vez de advertir, el filtro resuelve

  min E‖H diag(g) q − p_t‖² + λ‖q‖²  sujeto a  |q_i| ≤ q_max,

  con q_max = min(V_lim·|U_nom|/vg, Xmax·ω·Sd/(√2·G95)). La cota de tensión es exacta, porque la tensión es el filtro: V_i = q_i·vg/U_nom. La de excursión vale para toda unidad cuya ganancia cumpla max_i |g_i| ≤ G95, donde G95 es el percentil 95 de max_i |g_i| sobre los arreglos de estimación; así se cumple en ~95 % de los arreglos. El objetivo es cuadrático y definido positivo, y cada restricción es un disco en el plano complejo: el problema es convexo y su mínimo es único. Se resuelve con FISTA (Beck y Teboulle, 2009): un paso de gradiente 2(Aq − b), con A y b los del PM robusto, seguido de la proyección sobre los discos, que recorta el módulo de cada q_i sin cambiar su fase. El paso es 1/λ_max(A). La parada exige que la proyección del paso de gradiente deje fijo el punto, que es la condición de optimalidad.
- **Intervalo sobre σ** (`evaluation_banks`). Con el filtro q fijo, diseñado con μ y s² del banco de diseño, se evalúan los arreglos de evaluación de otro banco con las mismas U_nominal y parámetros nominales y otros σ: P = (g ⊙ q) Hᵀ con las ganancias g de ese banco. Se informan las medianas del contraste, del error y del nivel, el percentil 95 de max_i x_i y su mínimo y máximo sobre los bancos. Es una medida de sensibilidad a un σ desconocido dentro del barrido, no un intervalo de confianza.
- **Ganancia hasta el límite** (`at_limit`). Con cualquier límite dado, k = min(V_lim/max|V|, Xmax/x95) es la mayor ganancia que lo respeta, y k·mediana(nivel) el nivel que se lograría escalando el filtro.

## 5. Filtros FIR (`fir.py`)

- **Entrada y salida.** La entrada es la presión deseada en la zona brillante, s(t) [Pa]. La salida de cada filtro es la tensión de su altavoz, v_i = h_i * s [V], así que h está en V/Pa (con `target_pa` = 1).
- **Rejilla.** El banco está en los bins f_k = k·fs/K de una FFT de K puntos. En cada bin de la banda de control y de sus transiciones, `design_array` da V_i(f_k), con el mismo método, los mismos límites y la misma separación de conjuntos que en el §4.
- **Respuesta deseada.** D_i(f_k) = V_i(f_k)·W(f_k)·E(f_k)·e^{−jω_k τa}, donde:
  - W es 1 entre los bordes de la banda, fc·2^{∓1/6};
  - W baja a 0 con un coseno alzado en log f a lo largo de `transition_oct` octavas, W = ½ − ½cos(π·ln(f/f0)/ln(f1/f0)), y es 0 fuera;
  - τa es la distancia media del centro del arreglo a los receptores brillantes dividida por c;
  - E es la ecualización, igual para todos los altavoces (E = 1 con `eq_low_hz` = null).

  Como el objetivo del diseño por frecuencia tiene fase nula, multiplicarlo por e^{−jωτa} pide que la zona brillante reciba la señal retrasada lo que tarda el sonido en llegar. Sin ese retardo, el filtro tendría que adelantarse a la entrada.
- **Ecualización.** Sea L(f_k) la mediana, sobre los arreglos de *diseño*, del nivel RMS en la zona brillante con V_i(f_k), y L̃ su promedio de potencia en ±`eq_smoothing_oct`/2 octavas: L̃(f)² = media de L² en esa ventana. Entonces:
  - G(f) = 20·log10(target_pa/L̃(f)) dB entre f_eq = `eq_low_hz` y el borde alto de la banda; por encima se mantiene el valor del borde;
  - por debajo de f_eq, G(f) = G(f_eq)·(½ − ½cos(π·ln(f/f0)/ln(f_eq/f0))) con f0 = f_eq·2^{−`eq_transition_oct`}, y 0 bajo f0;
  - E = 10^{G/20}.

  Como E multiplica por igual a todos los altavoces, la presión en cada receptor se escala por E y el contraste no cambia. La mediana del nivel en la zona brillante pasa a ser target_pa por unidad de entrada, salvo donde L varía en menos de `eq_smoothing_oct` octavas. La excursión crece en el factor E, así que el reporte da la entrada máxima que respeta Xmax: p_max = target_pa·Xmax/máx_f x95(f).
- **Muestreo en frecuencia.** h̃ = IFFT_K(D), desplazada K/2 muestras para centrarla. El FIR toma las N muestras centrales y las multiplica por una ventana (rectangular, Hann o Tukey): h[n] = w[n]·h̃[n + K/2 − N/2]. Con N = K y ventana rectangular, H(f_k) = D(f_k)·e^{−jω_k N/(2fs)} exactamente. Con N < K, el recorte y la ventana suavizan la respuesta en frecuencia. La latencia del filtro es τm = (N/2)/fs, y la zona brillante recibe s(t − τa − τm).
- **Evaluación.** La respuesta en frecuencia H_i(f) = Σ_n h_i[n] e^{−jωn/fs} se evalúa en cualquier f. Con V_i^FIR(f) = H_i(f)·e^{jω(τa+τm)}, el desempeño (contraste, nivel, error, tensión, excursión) se calcula como en el §4. En régimen permanente coincide con la convolución en el tiempo.
- **Por tercio de octava.** Con espectro plano dentro de la banda, el contraste de cada arreglo es 10·log10(Σ_k ‖p_B,k‖²/N_B / Σ_k ‖p_D,k‖²/N_D), sumando sobre los bins de la banda.

## Referencias

- L. Beranek y T. Mellow, *Acoustics: Sound Fields and Transducers*, Academic Press, 2012.
- J.-W. Choi y Y.-H. Kim, "Generation of an acoustically bright zone with an illuminated region using multiple sources", *J. Acoust. Soc. Am.*, 111(4), 1695–1700, 2002. https://doi.org/10.1121/1.1456926
- F. Olivieri, F. Fazi, P. Nelson y S. Fontana, "Comparison of Strategies for Accurate Reproduction of a Target Signal with Compact Arrays of Loudspeakers for the Generation of Zones of Private Sound and Silence", *J. Audio Eng. Soc.*, 2016 (AES E-Library 18527). Es el artículo en el que se basa el código original. Propone PM ponderado (WPMM) y con restricción lineal (LCPMM), que aún no están implementados.
- L. Kinsler et al., *Fundamentals of Acoustics*, 4.ª ed., Wiley, 2000.
- A. Beck y M. Teboulle, "A Fast Iterative Shrinkage-Thresholding Algorithm for Linear Inverse Problems", *SIAM J. Imaging Sciences*, 2(1), 183–202, 2009. https://doi.org/10.1137/080716542
