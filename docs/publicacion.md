# Publicación en PyPI

El paquete `acoustic-beamforming` se publica desde GitHub Actions con *Trusted Publishing*: PyPI acepta la subida porque
viene del flujo `.github/workflows/publish.yml` de este repositorio, sin tokens guardados en GitHub. El flujo
sigue la guía oficial de PyPA, [Publishing package distribution releases using GitHub Actions CI/CD
workflows](https://packaging.python.org/en/latest/guides/publishing-package-distribution-releases-using-github-actions-ci-cd-workflows/),
y la documentación de PyPI sobre [Trusted Publishers](https://docs.pypi.org/trusted-publishers/).

| Disparador | Trabajos | Destino |
|---|---|---|
| Etiqueta `vX.Y.Z` empujada a GitHub | pruebas → construcción (`python -m build`, `twine check --strict`) → publicación | PyPI, entorno `pypi` |
| Ejecución manual (Actions → publish → Run workflow) | pruebas → construcción → publicación | TestPyPI, entorno `testpypi` |

Con una etiqueta, el flujo se detiene si la etiqueta no coincide con la versión de `pyproject.toml`. La prueba
`tests/test_empaquetado.py` exige que `pyproject.toml` y `__version__` digan lo mismo y que el README no tenga
rutas relativas, que PyPI no puede mostrar.

A diferencia del ejemplo de la guía, TestPyPI no recibe cada push. TestPyPI rechaza volver a subir una versión
ya publicada, y la guía advierte que subir cada push puede agotar el límite de tamaño del proyecto.

## Configuración (una sola vez)

1. **Cuentas.** Hacen falta una cuenta en [PyPI](https://pypi.org) y otra en [TestPyPI](https://test.pypi.org):
   son cuentas distintas.
2. **Publicador pendiente en PyPI.** En <https://pypi.org/manage/account/publishing/>, formulario de GitHub:
   - proyecto: `acoustic-beamforming`;
   - propietario: `SebastianCarvalhoSalazar`;
   - repositorio: `AcousticBeamforming`;
   - flujo: `publish.yml`;
   - entorno: `pypi`.

   Un publicador pendiente no reserva el nombre: si alguien registra el proyecto antes de la primera
   publicación, el publicador queda invalidado.
3. **Publicador pendiente en TestPyPI.** Lo mismo en <https://test.pypi.org/manage/account/publishing/>, con el
   entorno `testpypi`.
4. **Entornos de GitHub.** En la configuración del repositorio (Settings → Environments), crear los entornos
   `pypi` y `testpypi`. La guía de PyPA indica exigir aprobación manual en `pypi` (*required reviewers*);
   en `testpypi` no hace falta.
5. **Opcional.** La documentación de PyPI recomienda proteger las etiquetas de versión para que solo los
   responsables del repositorio puedan crearlas.

## Publicar una versión

1. Subir la versión en `pyproject.toml` y en `__version__` en el mismo PR. La prueba de empaquetado falla si
   difieren.
2. Con el PR fusionado y la CI en verde, ensayar en TestPyPI: Actions → publish → Run workflow, sobre
   `master`. Después, en un entorno limpio:

   ```bash
   python -m pip install -i https://test.pypi.org/simple/ --extra-index-url https://pypi.org/simple/ acoustic-beamforming==0.2.2
   ```

   `--extra-index-url` hace falta porque numpy y scipy se instalan desde PyPI.
3. Crear y empujar la etiqueta sobre ese commit de `master`:

   ```bash
   git checkout master && git pull
   git tag -a v0.2.2 -m "acoustic-beamforming 0.2.2"
   git push origin v0.2.2
   ```

4. Aprobar el despliegue del entorno `pypi` en la ejecución del flujo. El proyecto aparece en
   <https://pypi.org/p/acoustic-beamforming>.

## Qué contiene el paquete

El paquete trae el código de `src/` y nada más. Las mediciones, `experiments/`, `legacy/`, la documentación y
los resultados siguen en este repositorio: para regenerar los resultados hay que clonarlo. Las imágenes y los
enlaces del README apuntan a `master` en GitHub, así que la página de PyPI muestra las figuras actuales del
repositorio, no una copia fija de cada versión.
