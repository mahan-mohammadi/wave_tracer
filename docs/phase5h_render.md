# Phase 5h: photorealistic RGB rendering with a wave-optical illumination cache

Goal (roadmap Phase 4, "the most important milestone"): one executable, one scene file, a normal photograph-like image in
which interference from physically computed fields is visible on an ordinary diffuse screen.

## Pipeline
1. `wr_render_parse` splits the file: lines starting with `pbr`, `wave`, `exposure`, `spp`, `depth`, `sky` go to the render
   layer, everything else to the unchanged scene parser (line numbers preserved).
2. `wr_render_build_wave`: for each spectral line of the chosen light, the 5b-5d Kirchhoff transport (aperture meshes of the
   ambient medium, shadowing walls) gives the complex field u_i at every cache point. Lines are mutually incoherent, so
   E(r) = E0 Sum_i |u_i|^2 xyz(lambda_i) / ybar, ybar = Sum (w_i/W) ybar(lambda_i), converted to linear sRGB (CIE 1931
   multi-lobe fit of Wyman, Sloan and Shirley 2013). The cache does not know about the camera.
3. `wr_render_image`: pinhole camera, Monte Carlo path tracer in linear RGB. A ray that meets the screen reads E (bilinear) and
   the screen answers as a Lambertian reflector, L = rho E / pi; this is added to the ordinary lighting and is seen by indirect
   rays and mirrors alike.
4. ACES (Narkowicz fit) tone map, sRGB encoding, P6 PPM.

## Conventional shading
Diffuse (and checker), GGX plastic (diffuse base, F0 = 0.04 coat) and metal (Schlick Fresnel, separable Smith G), ideal mirror,
smooth dielectric glass (unpolarized Fresnel, Snell, opaque shadows), emissive spheres sampled by next-event estimation over
the visible cone with MIS (power heuristic) against BSDF sampling; Russian roulette after 3 bounces; per-pixel
deterministic RNG (identical image for any thread count, tested).

## Tests (tests/test_pbr.c, 49 checks)
- colour: ybar(555 nm), D65 white maps to (1,1,1).
- furnace tests in a uniform sky: diffuse 0.5000, glass 1.0000, rough metal 0.991, plastic 0.808.
- NEE against the closed form L = rho Le R^2 / h^2: relative error 7e-5; a blocker gives exactly 0.
- wave cache against the Fresnel quadrature (single line): pattern difference 2.7e-4 of peak.
- roadmap Phase 4 checks: camera independence (same radiance from two cameras, equal to rho E / pi to 1e-9); screen seen in
  a mirror equals the direct value; changing the screen albedo halves the radiance and leaves E untouched; fringe period
  scales with lambda (cache and quadrature agree to 2e-3; lambda z / d is only the leading term, the single-slit envelope pulls
  the maxima in by 1.3% here); closing one slit leaves at most one maximum; 1 and 4 threads give identical images.

## Limits (all stated in wr_render.h too)
Scalar field, no polarization. The wave light illuminates the screen cache only; the rest of the room is lit by the ordinary
lamp. Caustics through glass/mirror onto diffuse surfaces are clamped (firefly control, biased low); glass shadows are opaque;
only spherical emitters get next-event estimation; the plane-wave light is occluded by anything on the back-projected ray, so
the laser housing is not modelled in the demo scene. The E0 in the demo scene is an EXPOSURE choice: with a = 20 um slits a
plane wave of 1 W/m^2 would put about 1e-9 W/m^2 on the screen. The cache costs Npoints x Nlines x Npatches (about 140 s
single-threaded for the demo scene); `--cache FILE` stores it and rescales to the scene's E0 on reload.
