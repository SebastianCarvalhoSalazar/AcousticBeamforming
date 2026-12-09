# Referencias y estado de verificación

Documento idéntico en AcousticSourceModeling y AcousticBeamforming.

Cada referencia lleva un estado:

- **Texto revisado**: se leyeron las ecuaciones o los datos que se usan.
- **Metadatos**: se verificaron título, autores y publicación, pero no se pudo leer el texto.
- **Datos del autor**: información aportada por el autor del proyecto, sin otra fuente.

| Referencia | Uso en el proyecto | Estado |
|---|---|---|
| L. Beranek y T. Mellow, *Acoustics: Sound Fields and Transducers*, Academic Press, 2012 | Cadena electroacústica (cap. 3 y 6), masa de aire (ec. 6.5), bobina LR2 (cap. 6), tubo con pérdidas (§4.22–4.23, ec. 4.177, 4.192, 4.211, 4.214, 4.215, 4.217), pistón en pantalla (ec. 13.101–13.102, 13.117–13.118) | Texto revisado (extractos de los cap. 4, 6 y 13) |
| L. Kinsler, A. Frey, A. Coppens y J. Sanders, *Fundamentals of Acoustics*, 4.ª ed., Wiley, 2000 | Monopolo en campo libre, absorción en pared | Texto revisado parcialmente (extracción incompleta) |
| F. M. White, *Viscous Fluid Flow*, 3.ª ed., McGraw-Hill, 2006 | Constantes de la ley de Sutherland | Valores estándar; la prueba los contrasta con la tabla A.4 de Incropera y DeWitt (aire a 300 K) |
| M. Abramowitz e I. Stegun, *Handbook of Mathematical Functions*, 12.1.7 | Representación integral de la función de Struve, usada como referencia independiente en las pruebas | La prueba numérica confirma que la fórmula coincide con `scipy.special.struve` (error < 10⁻⁸) |
| J.-W. Choi y Y.-H. Kim, *J. Acoust. Soc. Am.* 111(4), 1695–1700, 2002, doi:10.1121/1.1456926 | Control de contraste acústico | Metadatos |
| F. Olivieri, F. Fazi, P. Nelson y S. Fontana, "Comparison of Strategies for Accurate Reproduction of a Target Signal with Compact Arrays of Loudspeakers for the Generation of Zones of Private Sound and Silence", *J. Audio Eng. Soc.*, 2016 (AES E-Library 18527) | Base del código original de AcousticBeamforming | Metadatos |
| S. Laurin y K. Reichard (Penn State), "Determining Manufacture Variation in Loudspeakers Through Measurement of Thiele/Small Parameters", AES 125.ª Convención, San Francisco, 2008, paper 7590 (el programa lo lista como 7589), https://www.aes.org/e-lib/browse.cfm?elib=14741. No se encontró DOI | Origen atribuido de los σ de la tesis | Metadatos. **Los σ no están verificados** (bloqueo B2): la tabla que reproduce la tesis (Fig. 31) es internamente incoherente en Qes y Qts |
| W. M. Leach Jr., *J. Audio Eng. Soc.* 50(6), 442–450, 2002 | Antecedente de las pérdidas de la bobina; no se usan sus ecuaciones | Metadatos |
| S. Carvalho Salazar y F. Carvajal Sánchez, tesis de pregrado, 2020, doi:10.13140/RG.2.2.25151.74407 | Modelo original | Presentación final y LaTeX inicial revisados; Fig. 27 (montaje del tubo de 20 cm) y Fig. 31 (tabla de variación entre 20 unidades, origen de `LEGACY_SIGMA_REL`), vistas en capturas aportadas por el autor; el PDF completo no (no se guarda en el repositorio) |
| Datasheet Peerless TA6FD00-04 (Tymphany) | Parámetros nominales de la tesis | Valores transcritos en el código de 2020 y en `docs/datos.md` |
| Mediciones REW del Dayton PC68-4 (2020) | Validación y ajuste | Archivos en `legacy/validacion_ver10_2020/`. Montaje del tubo: datos del autor (dic. 2026) |
| Datos del tubo de 1,03 m (`source_data.mat`, `measured_data.mat`, 2019) y su enunciado, "Proyecto Final - V2.pdf" (curso, Drive del proyecto) | Validación del tubo y de la radiación (plan 4d) | Enunciado leído: montaje, fuente (SAMMI NSU-50N), posiciones de los micrófonos y condiciones. Calibración de los micrófonos inexistente, confirmado por el autor (bloqueo B8) |
| S.-H. Jang y J.-G. Ih, "On the multiple microphone method for measuring in-duct acoustic properties in the presence of mean flow", *J. Acoust. Soc. Am.* 103(3), 1520, 1998 | Método de caracterización de Ps y Zs del tubo de 1,03 m | Citado en el enunciado del curso; no consultado |
| H. Levine y J. Schwinger, "On the radiation of sound from an unflanged circular pipe", *Phys. Rev.* 73, 1948 | Corrección de extremo δ = 0,6133 del tubo sin pestaña (`UnflangedLowKa`) | **Sin verificar**: ni el texto ni los metadatos (volumen, páginas) se pudieron consultar desde este entorno, y el valor de δ no se contrastó con el artículo. No se implementó la solución exacta |
| Klippel GmbH, "Peak Displacement Xmax", Application Note AN 4, rev. 1.1, https://www.klippel.de/fileadmin/klippel/Files/Know_How/Application_Notes/AN_04_Peak_Displacement_Xmax.pdf (consultada el 2026-12-09) | Definición de Xmax según IEC 62458 (10 % de THD o de distorsión de modulación, dos tonos f1 = fs y f2 = 8,5·fs); lectura de `xmax_definicion` en el catálogo de datos externos | Texto revisado. Documento del fabricante de equipos de medida, no revisado por pares; la norma IEC 62458 no se consultó |
| Klippel GmbH, "Displacement Limits", Application Note AN 5, rev. 1.2 (22-05-2026), https://www.klippel.de/fileadmin/klippel/Files/Know_How/Application_Notes/AN_05_Displacement_Limits.pdf | Límites de desplazamiento xBl, xC, xL y xD | Texto revisado. Documento del fabricante, no revisado por pares |
| Klippel GmbH, "Maximizing LPM Accuracy", Application Note AN 25 (19-12-2022), https://www.klippel.de/fileadmin/klippel/Files/Know_How/Application_Notes/AN_25_Maximizing_LPM_Accuracy.pdf | Qué parámetros TS dependen de las condiciones de medida (Re, Bl y Mms no; Cms y fs sí); lectura de la diferencia de Re entre las dos unidades del PC68-4 (`plan_datos_externos.md`, V2) | Texto revisado. Documento del fabricante, no revisado por pares |
| Klippel GmbH, "Tolerances of Resonance Frequency fs", Application Note AN 42, rev. 1.2 (22-10-2025), https://www.klippel.de/fileadmin/klippel/Files/Know_How/Application_Notes/AN_42_Tolerances_of_Resonance_Frequency_fs.pdf | Orden de magnitud de la variación entre unidades de fs, Mms y Cms (cuatro modelos sin identificar, 10–17 unidades) | Texto revisado. Documento del fabricante, no revisado por pares. No informa la variación de Bl: **no cierra B2** |
| Klippel GmbH, "Effective Radiation Area Sd", Application Note AN 32 (24-09-2024), https://www.klippel.de/fileadmin/klippel/Files/Know_How/Application_Notes/AN_32_Effective_Radiation_Area.pdf | Método de referencia para medir Sd; hoy Sd sale de la ficha | Texto revisado parcialmente (definiciones y principio). Documento del fabricante |
| Paquetes de datos de Dayton Audio para PC68-4, PC83-4 y PS95-8 (Parts Express, `/pedocs/tech-docs/`; URL y SHA-256 en `data/external/catalogo_2a4.csv`) | Impedancias ZMA (DATS, aire libre, 0,280 Vrms) y TS de DATS para la verificación V2 | Archivos leídos; hash comprobado. No se guardan en el repositorio, salvo el ZMA del PC68-4 que ya estaba en `legacy/` |

Se revisaron y **no se usan**:

- Suyatno et al., *J. Phys.: Conf. Ser.* 1825 012002 (2021). Mide un solo altavoz y no aporta la dispersión entre unidades. Además, sus tablas y su texto se contradicen.
