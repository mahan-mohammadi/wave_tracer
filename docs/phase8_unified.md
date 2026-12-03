# Phase 8A–C: unified renderer, first merge

The Phase 5h repository is the base. All files in its `scenes/` directory are retained byte-for-byte, including `double_slit.scene`, both aperture OBJ files and the original camera, geometry, wavelengths and materials. The numerical optics library is unchanged. The Phase 7C final-segment visibility and finite mesh-light sampling approaches are adapted to the Phase 5h APIs, not copied wholesale. There is one RGB path integrator with GGX, MIS, roulette, ACES and world-space wave illumination.

## Build and render

```sh
make -j4
mkdir -p renders
OMP_NUM_THREADS=8 ./build/wr_render scenes/double_slit.scene renders/double_slit.ppm --spp 64 --size 960 600 --depth 6 --wave cached --cache renders/wave.cache
```

For a faster initial cache build (lower numerical resolution, no change to physical scene):

```sh
OMP_NUM_THREADS=8 ./build/wr_render scenes/double_slit.scene renders/double_slit_preview.ppm --spp 16 --size 480 300 --depth 4 --cache-step 0.00025 --cache renders/preview.cache
```

For direct (no interpolation) evaluation use `--wave direct`; the cache file is ignored. Use very small resolution and spp for this expensive diagnostic. The same coherent field evaluator is used by both modes. The default cache spacing remains 0.0001 m. CLI times are wall-clock seconds rather than aggregate CPU time.

## Changes

* `include/wr_render.h`, `src/render.c`: retain the transport for each spectral line; apply final-segment visibility before summing complex contributions, using the existing virtual-material semantics. Sum intensities across independent wavelengths using the existing spectral-to-XYZ normalization. If all spectral transport group layouts and patch positions match exactly, reuse visibility across wavelengths. Otherwise evaluate each independently. Retain regular-grid bilinear interpolation and add direct evaluation within the screen rectangle. Both modes use the same illumination-to-RGB conversion.
* Mesh NEE: choose a finite emissive object uniformly, then a triangle uniformly for mesh lights, then a point uniformly on that triangle. Convert to solid-angle density `distance^2/(abs(cos_light)*triangle_area*triangle_count*lamp_count)`. Use that same density for MIS when BSDF sampling hits a mesh light. Emission is two-sided, matching the existing renderer's emission convention. Sphere light strategy unchanged.
* Cache format version 2: hash complete parsed scene text and loaded mesh positions/indices, and check grid parameters on load. This conservatively invalidates on any scene-file edit, including camera edits, and rejects old v1 files. CLI changes to samples, image size, depth and exposure do not invalidate. Non-CLI programmatic changes after parsing must explicitly rebuild. Cache is native binary, not a portable interchange format.
* CLI supports `--wave cached|direct`, `--cache-step METRES`; all existing 5h scene files and commands remain compatible.
* `tests/test_unified.c`: visibility, cancellation, mesh-light MIS numerical quadrature, cached/direct agreement at a grid center, shared-visibility equivalence, cache round-trip and wrong-key rejection. Existing 5h tests are retained. The incompatible Phase 7C renderer tests have not been ported wholesale.

## Limits and next steps

This is the initial merge, not completion of all Phase 8 goals. Conventional transport remains RGB; spectral GGX, general wavelength-dependent refraction, adaptive cache and general intermediate diffraction are not implemented. Kirchhoff scalar assumptions still apply. Blocking final segments geometrically is only an approximation, not physical diffraction around blockers. The screen cache has a predefined planar domain. Existing caustic clamping, maximum depth and opaque glass shadows remain. Mesh-light MIS inherits the original integrator's path-truncation behavior; the new numerical test uses depth two. Cache spacing should be verified against a finer grid or direct calculations; center agreement alone does not quantify interpolation error elsewhere. No measured laptop performance benchmark is claimed.

## Executed validation and output

23 new checks passed; mesh-light numerical error 0.163%; cached/direct center agreement to float precision; exact-position visibility optimization agrees with independent line evaluation. Five targeted legacy test programs passed (render, sceneio, material, transport, double_slit); chain and full pbr timed out. The partial pbr log contains passing comparisons but is not a completed test run. Strict-warning build succeeded. Full 400x100 cache built in 100.8 wall seconds while another test was running; 960x600 at 32 spp rendered from saved cache in 8.8 wall seconds. These are container timings, not P50 timings. All original scene files verified byte-identical. The preview used 250 um cache spacing and the final render 100 um. The first combined 64 spp/fine-cache attempt timed out after generating a usable cache, so the final render reused that cache at 32 spp. See validation logs. The archive includes the saved caches; they can be reused by the matching CLI commands on compatible native binary platforms.
