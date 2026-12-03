# Wave Renderer

A CPU-based physically based ray tracer with integrated scalar wave optics, written in C17 with OpenMP. It renders ordinary 3D geometry, materials and lighting while computing diffraction and interference on physical scene surfaces. The camera observes those surfaces through the same path tracer as the rest of the scene.

![Optical experiments rendered by Wave Renderer](renders/experiments/gallery.png)

**Development status:** Phase 8G — research prototype. The original Phase 5h scenes are retained; seven additional experiments extend the unified renderer.

## Features

- RGB and wavelength-sampled spectral path tracing; GGX metal and plastic, diffuse, dielectric, mirror and emissive materials.
- Direct illumination, indirect illumination, sphere and mesh light sampling, multiple importance sampling and Russian roulette.
- Complex scalar optical fields, coherent accumulation, Kirchhoff diffraction, spectral and adaptive irradiance caching, geometric visibility checks.
- Finite beam splitters and detector-port transport for interferometer scenes; angle-dependent thin-film reflection.
- BVH acceleration, OBJ geometry, scene files, camera overrides, OpenMP parallelism and binary P6 PPM output.

## Build and run

Requirements: a C17 compiler with OpenMP support (GCC recommended), GNU Make, standard C library and libm. Python 3 is optional for the experiment geometry generator. On Debian/Ubuntu, install `build-essential` if needed.

From the repository root:

```sh
make -j"$(nproc)"
mkdir -p renders
OMP_NUM_THREADS=8 ./build/wr_render scenes/double_slit.scene renders/test.ppm \
  --integrator spectral --wave adaptive --wave-tol 0.005 \
  --cache-step 0.0002 --cache renders/adaptive.cache \
  --spp 128 --size 480 300 --depth 5
xdg-open renders/test.ppm
```

The included release ZIP contains PPMs and caches; Git ignores these generated files by default. If a cache is absent or incompatible, the renderer builds it. Do not compile with `-ffast-math`: compensated summation depends on strict floating-point evaluation.

## Experiment gallery

All images below are actual renderer outputs at 960 × 600. The aperture and interferometer images were produced at 64 SPP; the thin-film image at 256 spectral SPP. The commands in the next section provide reproducible rendering configurations; exact pixel equality to the gallery is not guaranteed if cache, sampling or camera settings differ.

| Experiment | Scene | Preview |
|---|---|---|
| **Double slit** — Coherent contributions from two finite apertures | [`double_slit.scene`](scenes/double_slit.scene) | [![Double slit](renders/experiments/double_slit.png)](renders/experiments/double_slit.png) |
| **Single slit** — Finite aperture diffraction | [`single_slit.scene`](scenes/experiments/single_slit.scene) | [![Single slit](renders/experiments/single_slit.png)](renders/experiments/single_slit.png) |
| **Triple slit** — Three-aperture interference | [`triple_slit.scene`](scenes/experiments/triple_slit.scene) | [![Triple slit](renders/experiments/triple_slit.png)](renders/experiments/triple_slit.png) |
| **Diffraction grating** — Wavelength-dependent diffraction orders | [`diffraction_grating.scene`](scenes/experiments/diffraction_grating.scene) | [![Diffraction grating](renders/experiments/diffraction_grating.png)](renders/experiments/diffraction_grating.png) |
| **Circular aperture** — Airy diffraction | [`circular_aperture.scene`](scenes/experiments/circular_aperture.scene) | [![Circular aperture](renders/experiments/circular_aperture.png)](renders/experiments/circular_aperture.png) |
| **Michelson interferometer** — Recombined reflected optical paths | [`michelson.scene`](scenes/experiments/michelson.scene) | [![Michelson interferometer](renders/experiments/michelson.png)](renders/experiments/michelson.png) |
| **Mach–Zehnder interferometer** — Two beam-splitter optical paths | [`mach_zehnder.scene`](scenes/experiments/mach_zehnder.scene) | [![Mach–Zehnder interferometer](renders/experiments/mach_zehnder.png)](renders/experiments/mach_zehnder.png) |
| **Thin-film interference** — Angle- and wavelength-dependent coating reflection | [`thin_film.scene`](scenes/experiments/thin_film.scene) | [![Thin-film interference](renders/experiments/thin_film.png)](renders/experiments/thin_film.png) |

### Apparatus views

![Interferometer apparatus overview](renders/experiments/overviews.png)

[Michelson overview](renders/experiments/michelson_overview.png) · [Mach–Zehnder overview](renders/experiments/mach_zehnder_overview.png)

## Render every experiment

```sh
mkdir -p renders/experiments
export OMP_NUM_THREADS=8
./build/wr_render scenes/double_slit.scene renders/experiments/double_slit.ppm \
  --integrator spectral --wave adaptive --cache renders/experiments/double_slit.cache \
  --spp 64 --size 960 600 --depth 5
for name in single_slit triple_slit diffraction_grating circular_aperture michelson mach_zehnder; do
  ./build/wr_render "scenes/experiments/$name.scene" "renders/experiments/$name.ppm" \
    --integrator spectral --wave cached --cache "renders/experiments/$name.cache" \
    --spp 64 --size 960 600 --depth 5 || exit 1
done
./build/wr_render scenes/experiments/thin_film.scene renders/experiments/thin_film.ppm \
  --integrator spectral --spp 256 --size 960 600 --depth 5
```

Interferometer cache construction can be expensive. Use saved caches when compatible. The thin-film scene needs no detector cache. Run commands from the repository root; the geometry paths are part of the scene definitions.

## CLI reference

| Option | Meaning |
|---|---|
| `--spp N` | Samples per pixel |
| `--size W H` | Image resolution |
| `--depth N` | Maximum path depth |
| `--exposure X` | Display exposure |
| `--integrator rgb\|spectral` | Color transport mode |
| `--wave cached\|direct\|adaptive` | Wave evaluation method |
| `--cache FILE` | Read or write compatible illumination cache |
| `--cache-step METRES` | Override scene grid spacing |
| `--wave-tol FRACTION` | Adaptive sampled-error tolerance |
| `--view PX PY PZ TX TY TZ VFOV_DEG` | Override camera position, target and vertical field of view |

## Validation

```sh
./build/test_experiments
./build/test_nearfield
./build/test_unified
./build/test_spectral
./build/test_adaptive
OMP_NUM_THREADS=8 make test
```

Phase 8G experiment validation: **278 checks, zero failures** in the recorded run. See [actual test output](validation/phase8g-experiments.log).

| Experiment | Peak-normalized RMS intensity error |
|---|---:|
| Single slit | 0.008094% |
| Triple slit | 0.261557% |
| Diffraction grating | 0.320143% |
| Circular aperture | 0.088079% |
| Michelson | 0.359119% |
| Mach–Zehnder | 0.358080% |

Thin-film checks: maximum normal-incidence Airy error 2.84e-16; zero-thickness oblique Fresnel error 1.67e-16. The interferometer tests compare independent arm contributions and an unfolded Gaussian reference. These are specific benchmark errors, not global accuracy guarantees. Phase 8F completed 36 of 38 legacy programs; two timed out. Phase 8G targeted regression logs are included; a complete new regression run is not claimed.

## Architecture and limitations

The path tracer combines geometric transport with scalar wave illumination evaluated directly or cached on configured receiving surfaces. Coherent contributions are summed as complex amplitudes before conversion to intensity; independent spectral contributions are combined through the color pipeline. Fields follow the exp(-iωt) convention; distances and wavelengths use SI units.

This is not a full Maxwell solver. Intermediate wave interactions still use geometric approximations; geometric occlusion does not model all edge diffraction. Apertures and receiving surfaces require explicit configuration. Adaptive error estimates can miss undersampled structure. RGB-derived spectral reflectance is approximate; thin-film models and polarization support do not constitute full vector wave transport. Path-depth truncation and caustic clamping can introduce bias.

## Repository layout

```text
apps/                 command-line renderer
include/              public C headers
src/                  optics, geometry, materials and rendering
scenes/               original Phase 5h scenes and OBJ geometry
scenes/experiments/   seven additional scenes and generator
tests/                numerical and regression tests
renders/experiments/  gallery and release PPMs/caches
validation/           recorded validation logs
docs/                 design notes and historical documentation
```

Further reading: [Physically Based Rendering, 4th ed.](https://pbr-book.org/4ed/contents); Joseph W. Goodman, *Introduction to Fourier Optics*. Project-specific notes: [original transport design](docs/phase5_design.md), [wave-tracing primitives](docs/phase5g_wave_tracing.md), [unified renderer](docs/phase8_unified.md), [spectral rendering](docs/phase8d_spectral.md), [adaptive caching](docs/phase8e_adaptive.md), [validation](docs/phase8f_validation.md), and [historical README](docs/legacy_readme.md).

## Roadmap

Next: complete outstanding full-suite validation, improve generalized beam scattering and intermediate diffraction, then benchmark and optimize. The current implementation does not claim general wave path-integral transport.

## License

No license has been selected in this release. The repository owner should review third-party material and choose a license before public distribution or granting reuse permissions.
