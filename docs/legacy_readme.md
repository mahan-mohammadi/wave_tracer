# Wave-optical renderer - Phases 1-4 done; Phase 5a-5h (transport core, scene transport, multiple interactions, partial coherence, local near field, camera images, wave tracing primitives, photorealistic RGB rendering) done

C17 + OpenMP. No dependencies beyond libc/libm.

## Build and test
    make test          # builds build/libwr.a and runs all tests
    make clean
    build/wr_render scenes/double_slit.scene out.ppm [--spp N] [--size W H] [--cache FILE]

Do not use -ffast-math (compensated summation needs strict IEEE order).

## Modules
| Header | Content |
|---|---|
| wr_complex.h | complex struct, add/sub/mul, Smith division, abs/arg, polar, exp, principal sqrt |
| wr_sum.h | Neumaier compensated summation |
| wr_optics.h | c, lambda<->f, k, omega, medium wavelength, OPL, phase from OPL, coherent/incoherent sums, two-beam formula |
| wr_integrate.h | trapezoid, Simpson (real and complex), adaptive Simpson |
| wr_fft.h | radix-2 1D FFT with reusable, thread-shareable plan |
| wr_field.h | complex scalar field on a regular grid (pixel centres, power) |
| wr_fft2d.h | 2D FFT, OpenMP over rows/columns (bit-identical for any thread count) |
| wr_propagate.h | angular-spectrum propagation: plain (exact on a periodic grid) and band-limited |
| wr_vec3.h | 3D vector ops, reflect, Snell refract (direction only, reports TIR), orthonormal basis |
| wr_xform.h | 3x3 matrices, Rodrigues rotation, affine transforms, inverse, normal transform |
| wr_ray.h | ray (non-unit d allowed, t in units of \|d\|), hit record (outward normal + front flag) |
| wr_aabb.h | bounding box, union/expand, slab ray test |
| wr_geom.h | sphere, plane, triangle: intersection + bounds. Geometry only, no optics |
| wr_mesh.h | indexed triangle mesh, OBJ parser/loader, box and UV-sphere generators, transform (mirror flips winding), area, signed volume |
| wr_bvh.h | binned-SAH BVH over a mesh, closest-hit and any-hit, thread-safe queries, brute-force reference |
| wr_camera.h | pinhole, orthographic, thin-lens ray generation; pinhole projection; concentric disc sampling |
| wr_material.h | complex refractive index n + i kappa: constant / Cauchy / Sellmeier, validity ranges, surface kinds (dielectric, ideal mirror, absorber) |
| wr_light.h | point / plane-wave / Gaussian-beam sources: line spectrum, amplitude, phase, coherence length, Jones vector, velocity; exact source fields |
| wr_scene.h | container: materials, spheres, planes, BVH meshes, lights, camera, ambient medium, time; closest-hit; validation |
| wr_fres.h | oblique-incidence Fresnel r, t (s and p), complex n_t, flux R and T with R + T = 1 |
| wr_patch.h | surface sampling into patches (triangles, meshes, disks) |
| wr_kirchhoff.h | Kirchhoff physical-optics field from secondary sources, reflected/open source builders, sampling diagnostics |
| wr_transport.h | wave-optical transport through a scene: sampled first surfaces, shadow rays, reflected/transmitted/open sources, multiple interactions along geometric rays (max_depth), power ledger, field at points |
| wr_beam.h | PLT Gaussian beam (Eqs. 11-21 of the wave-tracing paper): variances, propagation, intensity profile, conservative n-sigma cone; Phase 5g-2 |
| wr_cone.h | elliptical-cone beam envelopes (Eq. 12 of the wave-tracing paper), frustum depth rule, ballistic schedule; Phase 5g-1 |
| wr_image.h | camera image on a measurement screen: pixel = intensity averaged over its footprint, callback or transport / local-transport adapters, footprint areas, integral, grey PPM |
| wr_render.h | Phase 5h: RGB path tracer (diffuse, GGX plastic/metal, mirror, glass, emissive spheres, NEE + MIS), wave irradiance cache on a screen plane, combined scene+render file, ACES/sRGB PPM; see docs/phase5h_render.md |
| wr_sceneio.h | text scene format and loader (format documented in the header), errors with line numbers |

## Conventions
- Fields vary as exp(-i w t); propagating a distance L adds phase +k0*L.
- Intensity I = |E|^2 (field units; constant factors deferred).
- SI units (metres, Hz, radians).

## Validity ranges
- FFT: length must be a power of two. Accurate to ~1e-12 relative at n = 2^16 in tests.
- Simpson/trapezoid assume smooth integrands; use many panels per wavelength for oscillatory ones.
- Adaptive Simpson tolerance is absolute and heuristic, not a guaranteed bound.
- Scalar monochromatic model only; polarization, dispersion, absorption come in later phases.

## Phase 2: single-slit validation (tests/test_slit.c)
Slit a = 40 um, lambda = 500 nm, z = 20 mm, compared on |x| < 0.4 mm against the
Fresnel integral computed by numerical quadrature (incident intensity 1, peak 0.16).

| Case | max abs error |
|---|---|
| plain, window 2.048 mm (pattern wraps around) | 2-3e-2 (~15-20% of peak) |
| band-limited, window 2.048 mm | 3.4e-4 (floor, independent of dx) |
| plain, window 16.384 mm, dx 4 / 2 / 1 / 0.5 um | 5.6e-4 / 1.3e-4 / 3.3e-5 / 1.0e-5 (about second order in dx) |

Findings: the plain method is correct but the periodic window wraps high-angle
light, which adds coherently, so the window must hold the whole pattern. The
band-limited variant removes the wrap-around at the cost of dropping the
highest-angle light. The Fresnel reference itself is paraxial (valid for small angles).
Not yet validated: double slit, 2D apertures with non-separable geometry, anything beyond
free-space propagation.

## Phase 3, scene 2: double slit (tests/test_double_slit.c)
Two slits (a = 20 um, d = 100 um), lambda = 500 nm, z = 200 mm, window 32.8 mm, band-limited
propagation. Only the two apertures are specified; the fringes emerge from propagation + superposition.

| Check | Result |
|---|---|
| Linearity: two-slit field vs U1 + U2 | 4.7e-16 relative |
| Interference-phase period vs lambda z / d (1 mm) | 1.00003 mm (3e-5 rel.) |
| Intensity vs Fresnel integral (numerical quadrature), \|x\| < 2.5 mm | 1.2e-5 abs = 0.08% of peak (peak 0.0160 = 4a^2/(lambda z)) |
| Visibility, simulated / reference / incoherent sum | 1.0000 / 1.0000 / 0.0156 |
| Band-limited error, window 8.2 mm vs 32.8 mm | 1.6% vs 0.08% of peak |

Notes: raw intensity maxima are ~1.4% closer together than lambda z / d (0.986 mm) because the single-slit
envelope slopes across the fringes; the independent reference shows the same (0.985 mm). Adding intensities
instead of amplitudes removes the fringes (visibility 0.016). The plain (non band-limited) method needs a
window far larger than 2 z tan(theta) and gives ~16% error here, so use the band-limited variant for large z.
Known limitation: the band-limit cutoff is sharp (ringing); a smooth taper is a possible improvement.
Reference is paraxial. Output: build/double_slit.csv.

## Phase 3, scene 4: Michelson interferometer (tests/test_michelson.c)
Gaussian beam (w0 = 0.3 mm, 500 nm), 0.5 m arms, 256x256 grid at 40 um. Lossless 50:50 splitter:
E_det = (U1 - U2)/2, E_src = (U1 + U2)/2 (which port is dark is a coating convention; the ports are
complementary). Tilted mirror = phase ramp exp(i 2 k alpha x) at the mirror, so beam shear is included.

| Check | Result |
|---|---|
| Propagated beam vs closed-form Gaussian beam (complex field, 1 m) | 3.0e-8 |
| Tilted arm (50 urad, shear 50 um) vs exact paraxial tilt+shear identity | 4.1e-8 |
| P_det + P_src = P_in (aligned and tilted) | 1e-12 |
| P_det/P_in = (1 - cos(2 pi Delta / lambda))/2, 16 path differences | max error 3.9e-7 |
| Visibility vs exp(-sigma_k^2 Delta^2 / 2), sigma_lambda = 5 nm, Delta = 0/4/8/16 um | 1.00000/0.88132/0.60331/0.13248, agree to 1e-5 |

Limits: scalar; paraxial reference formulas; small-angle tilt model; ideal mirrors and splitter
(no dispersion, absorption, or polarization). The tilted-mirror port power (0.0156) has no
independent closed form in this test; the field itself is validated by check 2.
Partial coherence is handled by adding intensities across wavelengths and amplitudes within each.

## Phase 3, scenes 5 and 6: thin film and Newton's rings (tests/test_film.c, tests/test_newton.c)
New module wr_film.h: normal-incidence Fresnel coefficients (pi shift = sign of r) and single-layer
reflection by explicit coherent sum of partial waves, checked against the closed-form Airy result.
Normal incidence, scalar, lossless, non-dispersive indices only.

Thin film / multiple reflections (reference = closed-form optics, independent of the code):
| Check | Result |
|---|---|
| Partial-wave series (200 terms) vs Airy, 6400 films | 9.5e-16 |
| R + T = 1 over the same films | 8.9e-16 |
| Soap film n=1.33, d=400 nm: maxima 425.600 / 709.333 nm, minimum 532.000 nm | exact to 0.001 nm |
| Peak reflectance 0.07711 vs closed form (two-beam estimate 0.08024 is 4% too high) | 1e-12 |
| Quarter-wave MgF2 coating, R = 1.26008% (formula 1.26008%), bare glass 4.258% | 1e-13 |

Newton's rings: lens R = 1 m on a flat plate, lambda = 500 nm, exact sphere gap h(r), 512x512 at 12.5 um.
No ring formula is in the code. Dark radii r_m = sqrt(m lambda R / n_gap), bright radii sqrt((m - 1/2) lambda R / n_gap).
| Case | Worst ring-radius error (14-16 dark + 14-16 bright rings) | I_max (all partial waves vs two-beam) |
|---|---|---|
| air gap | 0.187 um (ring spacing 90-700 um, pixel 12.5 um) | 0.14793 (two-beam 4r^2 would be 0.16) |
| water gap n=1.33 | 0.227 um | 0.01433 |
Centre is dark (pi shift) to < 1e-4 of the maximum. R + T - 1 < 2e-15 at every pixel.
Limits: thin-element (local film) approximation, valid while gap slope r/R << 1 (here <= 3.2e-3);
errors are bounded by pixel sampling (about 2% of a pixel) and there is a small unexplained sign bias for air.
Output: build/newton_rings.ppm.

## Phase 3, scene 3: Young's experiment with an extended incoherent source (tests/test_young.c)
Line source of width s (71 emitters 50 um apart, each a 1-pixel slit), z0 = 500 mm to two slits
(a = 6 um, d = 100 um), z = 200 mm to the screen. Source->slits and slits->screen both go through the
band-limited propagator. Amplitudes are added within an emitter, intensities across emitters.
Signed visibility V = (I(0) - I(lambda z/2d)) / (I(0) + I(lambda z/2d)); theory V = sinc(s d / (lambda z0)).
| s (mm) | u | V simulated | V reference (quadrature) | sinc(u) |
|---|---|---|---|---|
| 0.05 | 0.020 | +1.0000 | +1.0000 | +0.9993 |
| 0.55 | 0.220 | +0.9230 | +0.9231 | +0.9223 |
| 1.25 | 0.500 | +0.6380 | +0.6380 | +0.6366 |
| 2.05 | 0.820 | +0.2099 | +0.2099 | +0.2080 |
| 2.55 | 1.020 | -0.0175 | -0.0175 | -0.0196 |
| 3.55 | 1.420 | -0.2151 | -0.2150 | -0.2171 |
max |V_sim - V_ref| = 1.0e-4; max |V_sim - sinc| = 2.1e-3 (finite slit width a/d = 6%, included exactly in the
reference); normalized pattern difference 7e-4. Fringes wash out at u = 1 and the contrast reverses beyond it.
Window finding: with a 32.8 mm window the discrepancy was 2.9e-3 (band-limit cutoff acting on the emitter's flat
spectrum); 65.5 mm gives 1.0e-4 and 131 mm the same, so 65.5 mm is used.

## Phase 4a: 3D geometry foundation (tests/test_vec3.c, test_xform.c, test_geom.c)
Geometry is independent of the transport method: nothing in these headers knows about wavelength,
phase or materials. Conventions: hit normal is the OUTWARD geometric normal and `front` says which
side the ray hit (the optics layer decides which side is glass); triangles are CCW-outward;
`wr_ray_make` normalizes d, intersect routines also accept non-unit d (t in units of |d|).

| Check | Result |
|---|---|
| Cross product / Lagrange identity (20000 random pairs) | 1.1e-15 |
| Orthonormal basis, right-handed | 6.7e-16 |
| Reflect, unit length + angle preserved | 1.0e-15 |
| Refract vs Snell (eta sin_i = sin_t, coplanar), 9287 transmitted / 10713 TIR cases | 9.1e-15; TIR only past critical angle |
| Rotation orthonormality / det = 1 / angle addition | 1.6e-15 / 1.1e-15 / 1.4e-15 |
| Affine inverse roundtrip, compose order, normal vs transformed tangents (non-uniform scale) | 5.3e-15 / <1e-13 / 1.5e-15 |
| Sphere: 19832 random hits on surface, on ray, normal | 1.7e-15 rel / 6.7e-15 / 1.9e-15 |
| Sphere r = 1 mm at 1e6 m (naive discriminant fails here) | t error < 1e-8 m (test tolerance) |
| Triangle: 9479 inside rays barycentric error; 8096 outside rays all miss | 4.2e-14; 0 false hits |
| AABB conservativeness: 1851 sphere/triangle hits, all inside the box slab interval | all pass |

Limitations: Moller-Trumbore is not watertight (rays through a shared edge can in rare rounding cases
miss both triangles); default tmin 1e-9 m is scale dependent; slab test has no ulp padding, so BVH
boxes should be expanded slightly; refract assumes real indices (complex indices come with absorption);
grazing triangle rays (|d.n| < 0.05) are excluded from the randomized accuracy tests.

## Phase 4b: meshes, OBJ, BVH (tests/test_mesh.c, test_bvh.c)
OBJ: `v` and `f` only (all token forms, negative indices, forward references, CRLF); other statements ignored;
polygons fan-triangulated (convex faces only); index 0 / out of range / non-finite coordinates are errors.
Triangles are CCW-outward; a closed mesh has positive signed volume.

| Check | Result |
|---|---|
| Closed + consistently oriented (every directed edge once, its reverse once), all triangles outward: box, UV sphere 64x32, smallest sphere | pass |
| Box volume/area, pentagon fan area, UV sphere volume / area vs exact (inscribed polyhedron) | exact to 1e-13; 0.99599 / 0.99799 |
| Transforms: scale volume x24, rotation volume x1.000000000000, mirror keeps outward winding, singular rejected and mesh untouched | pass |
| 7 malformed OBJ inputs rejected with a message, nothing leaked | pass |
| BVH vs brute force: 3000-triangle soup, 40000 rays incl. axis-aligned, slab-parallel, tmin/tmax-clipped | 0 mismatches; t bit-identical |
| 4 threads vs 1 thread traversal, 40000 rays | 0 differences |
| 500 identical triangles (no spatial split possible) | depth 7, max leaf 4 |
| Coplanar 40x40 sheet (flat boxes), 21681 rays incl. exact grid vertices | 0 mismatches; 20000/20000 interior rays hit; 1681/1681 vertex rays hit |
| Sphere mesh: hit radius in [0.9976, 1.0000] R, outward normals, front = 1 | pass |

BVH: 3968-triangle sphere, 1 thread: about 3 Mray/s vs 0.02 for brute force (~145x; informational, machine dependent).
SAH cost on the random soup: 38 triangle tests per ray vs 3000 brute force.
Bug found by the tests and fixed: the box generator wound all faces inward (volume -48).
Limitations: build is serial; no refit for moving geometry yet (rebuild); no instancing; one BVH per mesh
(analytic spheres/planes are not in the BVH yet; the scene layer will combine them).

## Phase 4c (camera part): geometric cameras (tests/test_camera.c, test_render.c)
Geometric ray generation only. The wave-optical sensor (aperture diffraction, PSF, spectral response) belongs to the
transport phase and is deliberately not faked here. Pixel origin top-left, py downward; right = forward x up_hint.

| Check | Result |
|---|---|
| Orientation, centre ray, vfov/hfov edge angles | exact to 1e-14 |
| Uniform pixel grid in tan-space | 1e-15 |
| 5000 random poses: orthonormal right-handed frame; ray -> point -> project round trip | 1.8e-15; 6.3e-13 px |
| Orthographic: parallel rays, window extent, pixel pitch | exact |
| Thin lens: all lens samples converge on the same focus-plane point; origins inside aperture | 1.8e-15 m |
| Thin lens: blur radius at 2F equals A|1 - z/F| (geometric circle of confusion) | 0.05000 vs 0.050 |
| Concentric disc map: inside unit disc, mean r^2 = 0.5, quadrants balanced | pass |
| Invalid cameras (parallel up, vfov 0 or pi, zero size, focus 0, negative aperture) rejected | pass |
| End to end: sphere silhouette radius 71.79 px; analytic 0.04% and mesh+BVH 0.18% area error; 4 vs 1 thread byte-identical | pass; image in build/geometry_check.ppm |

Limitations: square pixels only; thin lens is ray optics (no diffraction, no lens aberrations); projection is pinhole only.

## Phase 4c: materials, lights, scene, loader (tests/test_material.c, test_light.c, test_scene.c, test_sceneio.c)
Description layer only: nothing here performs light transport. Time convention exp(-i w t): phase grows along propagation,
kappa > 0 is absorption (intensity decays as exp(-alpha L), alpha = 4 pi kappa / lambda). Lines of a spectrum have different
frequencies, so their intensities ADD (they never interfere); within one line amplitudes are complex.

| Check | Result |
|---|---|
| Sellmeier BK7 vs Schott catalogue: n_d / n_F / n_C / Abbe number | 1.51680 / 1.52238 / 1.51432 / 64.17 (catalogue 1.5168 / 1.52238 / 1.51432 / 64.17) |
| Sellmeier fused silica (Malitson): n_d, Abbe number | 1.45846, 67.82 (published 1.4585, ~67.8) |
| Normal dispersion (n falls with wavelength, 400-700 nm), Cauchy hand evaluation | pass / exact |
| Absorption: exp(i k0 n_c L) intensity = exp(-alpha L), phase from the real index only | 1e-14 |
| Plane wave: constant amplitude, phase advance k d.dx, transverse invariance | amplitude 2e-16; phase at the representation floor (below) |
| Point source: r^2 |E|^2 = A^2, phase k r, Helmholtz residual (4th-order finite differences) | 5.6e-11 (position rounding); 9.5e-10 rad; 6.7e-6 |
| Gaussian beam: waist field, 1/e radius, Rayleigh amplitude A/sqrt2, Gouy phase, width law w(z), tilted frame | exact to 1e-12 |
| Gaussian beam power through transverse planes (Simpson), z = 0..3 z_R | 2.2e-11 |
| Gaussian Helmholtz residual (paraxial, nonzero by nature), w0 = 2 / 3 / 20 lambda | 2.9e-4 / 5.2e-5 / 6.8e-6 (finite-difference floor; falls with w0) |
| Spectrum: line intensities add to amplitude^2; weights are power fractions | 1e-14 |
| Polarization basis: orthonormal, right-handed with d, e1 = projection of pol_ref (3000 random directions + parallel fallback) | 6e-15 |
| Scene closest hit over sphere / plane / mesh, 30000 rays (12238 hit) vs per-object reference | 0 mismatches; insertion order irrelevant |
| 4-thread vs serial scene queries | 0 differences |
| Solids: open mesh with a dielectric material rejected; inside-out closed mesh rejected; open mirror sheet accepted | pass |
| Loader: 54 distinct error cases, each with the right message and line number; CRLF, comments, blank lines | 0 wrong |
| Loader: values, defaults, normalization (direction, plane normal, Jones), transform order (translate-then-scale != scale-then-translate), mirror transform keeps outward winding | pass |
| demo.scene end to end: all 5 objects visible, aimed rays hit lens / prism face / wall at analytic distances, 4 vs 1 thread byte-identical | pass; image in build/scene_check.ppm |
| Whole suite under AddressSanitizer + UBSan with leak detection | clean |

Findings from the tests (kept visible on purpose):
- **Phase floor of the representation.** A double at coordinate x has spacing ~eps |x|, so any phase k s carries an error ~ k eps |x|.
  At 500 nm and |x| ~ 0.4 m that is ~1e-9 rad (observed 1.0e-9; the same test with the source at the origin and probes within 1 mm gives 7e-12).
  Not a code error, but it matters: keep the scene origin near the region of interest, and do not expect better phase than this from
  absolute world coordinates. Transport code should compute path differences from local offsets where it can.
- **A real bug caught:** the Gaussian beam computed rho^2 as |p|^2 - z^2, losing ~11 digits for points close to the axis far from the
  waist (2e-11 width error). Fixed by computing the transverse part directly.
- The box generator wound its faces inward (found in 4b); the loader's validation now also refuses such meshes as solids.

Limitations: media are not nested (inside = the object's material, outside = ambient); overlapping solids are not detected; Cauchy and
Sellmeier have constant extinction (no absorption dispersion); the OBJ loader triangulates polygons as fans (convex faces only);
object and light velocities are stored and parsed but nothing uses them until Phase 8; coherence length and Jones vectors are stored and
validated but only interpreted in Phases 5 and 7; the scene is rebuilt, not updated, when geometry changes; one camera per scene.

## Phase 5a: physical-optics transport core (tests/test_fres.c, test_patch.c, test_kirchhoff.c; docs/phase5_design.md)
Method, equations, assumptions and plan are in docs/phase5_design.md. Highlights (all reproduced by `make test`):

| Check | Result |
|---|---|
| Fresnel: R + T - 1 over 40000 random cases, real and complex n_t, s and p | 8.9e-16 |
| Fresnel: Brewster r_p, TIR phase vs closed form, Stokes relations | 0, 2.3e-15, 2.0e-14 |
| Patch sampler: areas exact, linear integrands exact, disk quadrature second order | 1e-14, 1e-14, ratio 4.0 |
| Disk aperture on axis vs closed form e^{ikz} - (1+z/R)/2 e^{ikR}, z = 50 mm, h = 0.5 um | 9.2e-6 (second order in h) |
| Square aperture 24 um, z = 5 mm: Kirchhoff / angular spectrum / Fresnel quadrature | Kirchhoff vs Fresnel 0.035% of peak, ASM vs Fresnel 0.23% |
| Tapered PO mirror vs closed-form stationary phase (30 deg and 56.3 deg) | 8e-6, 1.2e-5 |
| Dielectric PO mirror, s at 30 deg: \|U_d/U_m\| vs \|r_s\| | 0.24040 vs 0.24041 |
| Brewster, p-polarization: reflected field relative to the mirror | 0.0000 |
| Linearity; 1 vs 4 threads | 1.5e-16; bit identical |

Findings: the kernel error follows (max phase step)^2/24 of the incident amplitude, so the diagnostic predicts accuracy
(step 1 -> 4%, 0.3 -> 0.4%); step > pi gives garbage. A hard-edged mirror differs from the image source by 6-19% (edge diffraction,
real physics); the tapered mirror removes the edge and agrees to 1e-5, so the PO reflection construction itself is right.
Limits: scalar, Kirchhoff boundary conditions, one plane-wave component per patch, lossless receiving medium, brute-force
O(sources x receivers) cost. Not yet validated: refraction (5b), multiple surfaces (5c), partial coherence (5d).

## Phase 5b: one-bounce scene transport (tests/test_transport.c; docs/phase5_design.md)
A scene (mirrors, glass, absorbers, apertures made of ambient-medium meshes, point/plane/Gaussian lights) is turned into
secondary sources and evaluated at receiver points. Nothing in the transport knows about slits, fringes, foci or Snell's law.

| Scene | Reference | Result |
|---|---|---|
| Gaussian beam (w0 = 60 um) on a mirror, 30 deg | image beam, exact | 7.7e-4 |
| Same beam on glass: reflected (Fresnel s) / refracted at normal incidence | r_s x image beam / exact transmitted beam in glass | 7.7e-4 / 1.9e-4 |
| Refracted beam at 30 deg on the Snell axis; 120 um off the axis | stationary-phase closed form | 9e-5; amplitude ratio 0.035 |
| Concave spherical mirror, f = 50 mm, N_F = 40: focal-plane profile | Airy (2 J1(v)/v)^2 | max difference 1e-4 of the peak, first zero 15.25 um (Airy 15.25 um) |
| Double slit from two openings (a = 20 um, d = 100 um, z = 0.5 m) | separable Fresnel quadrature | 1.4e-6 (0.002% of peak), visibility 1.00000 |
| Young, 2-72 incoherent point lights, V against source width | independent quadrature | max difference 3.8e-5 |
| Shadows of an absorber on a mirror (oblique plane wave, point light, normal) | geometric edge | no patch lit beyond the edge; boundary band only |
| R + T bookkeeping, glass at 35 deg (s, p), point light, TIR inside glass | exact | 3e-14, 7e-16, 8e-14 |

Limits: first interaction only (the transmitted field is not propagated to further surfaces), binary visibility (shadow edges
good to about one patch), no field inside absorbing media, surfaces sampled only inside a ball you choose, receivers are points
(camera pixels come with 5c/5d). Newton's rings and the Michelson interferometer move to 5c: they need light that enters a
second medium and comes back out.

## Phase 5c: multiple interactions (tests/test_chain.c; docs/phase5_design.md section 7)
`wr_tparams.max_depth > 1` follows every wave through the scene as a local plane-wave tube, splitting at each interaction
(Fresnel with complex indices, mirror, new `splitter` surface kind: `material bs splitter 0.5`) and accumulating phase and absorption;
the field at a receiver is the coherent Kirchhoff sum over the final sources. Default `max_depth = 1` is the 5b behaviour (unchanged tests).

| Scene | Reference | Result |
|---|---|---|
| Glass slab (Fabry-Perot, multiple reflections), field above vs r_total(d) x image beam, 6 thicknesses | closed-form Airy (and the Phase 3 `wr_layer_airy`) | 3.0e-5 |
| Same slab, coherent power integrated from the fields: R, T, R+T | Phase 3 R and T | 7.987e-2 vs 7.987e-2, 0.92016 vs 0.92013, R+T = 1.00003 |
| Absorbing slab (kappa = 0.002) | complex-index Airy sum | 1.9e-5 (phase and decay along the legs) |
| Michelson from a splitter and two mirrors, delta scan, both output ports | unfolded Gaussian beam x neglected-leg-diffraction factor | 1.9e-4; I1 + I2 constant to 6e-13; visibility 1.00000 |
| Michelson with a tilted mirror: straight fringes, period lambda/sin(2 alpha) = 83 um | unfolded Gaussian beam | 7.8e-4 of the peak |
| Power ledger, lossless: interface flux mismatch / escaped | exact | 5e-17 / 1.000000000000095 |

Limits: the legs between interactions are geometric optics (no diffraction, no wavefront curvature; `max_spread` in the transport
reports how good that is: 0.039 for the Michelson arms, which costs 0.6% in intensity), only the last leg is diffracted; no obstacle test between final sources and receivers;
the chain build is serial. Near-field receivers (20 um above a surface) need 0.35 um patches instead of 0.7 um
(error 187% vs 0.3%), so Newton's rings, which need the near field of a millimetre-sized region, move to 5e.

## Phase 5d: partial coherence (tests/test_coherence.c; include/wr_coherence.h)
A line with a finite `coherence_length` Lc is a stationary superposition of uncorrelated monochromatic components. The line is split
into n sub-lines on a uniform wavenumber grid with Gaussian weights (sigma_k = 1/Lc, so |gamma(D)| = exp(-D^2 / 2 Lc^2)); each sub-line
goes through the unchanged coherent transport at its own wavelength (dispersion included), and `wr_coh_intensity` adds the intensities
|E_j|^2 in index order. Amplitudes add inside a sub-line, intensities between sub-lines. `max_depth`, splitters, mirrors and Fresnel
surfaces all work as before. Lc = infinity is exactly the 5c result (bitwise); Lc = 0 is rejected (add path intensities instead).

| Check | Reference | Result |
|---|---|---|
| Sampled mutual coherence, Lc = 3 um, D up to 12 um (17 sub-lines) | gamma(D) exp(i k0 D) | 1.3e-7 |
| Weights / mean k / rms spread of the plan | exact | 2e-16 / 2e-16 / 1e-6 |
| Mirror, Lc = 6 um, 9 sub-lines | sum of image beams | 4e-4; 1 vs 4 threads bitwise identical; ledger balance 0 |
| Tilted Michelson (10 mrad, 25 um fringes), Lc = 1.5 um, 15 sub-lines | exact unfolded beams, same sub-lines | 2.5e-3 of the peak |
| Same, sub-line quadrature | 401-point spectrum quadrature | 2.8e-8 of the peak |
| Fringe contrast V(x) over the bright part of the beam | exp(-D^2 / 2 Lc^2) | worst 0.023; V falls from 0.993 to 0.49 |

Limits: the quadrature revives at `opd_alias` (reported; path differences must stay below it, the plan is built from `opd_max`);
the spectrum must stay above k0/2 (Lc >= 2 nsigma / k0); the 2.5e-3 transport error is not pitch-limited (0.6 um gives 2.4e-3) and comes from
the chain's geometric arm legs (5c limit). Each sub-line is a full serial build; sub-lines run in parallel (OpenMP), so a single coherent
build is still serial. Spatial partial coherence of extended sources is not covered (the Young test handles incoherent point lights).

## Phase 5e: receiver-local windowed evaluation (tests/test_local.c; include/wr_local.h)
For receivers in the near field of the sources, `wr_local_field` builds the chain only on a ball around each receiver and sums the
Kirchhoff integral over sources within a lateral radius rho_w, weighted by a C-infinity taper (`wr_taper`), instead of over the whole
surface. A hard cut-off keeps an O(1) error (circular-aperture oscillation); the taper converges once the window holds N = rho_w^2 / (lambda z)
~ 20 or more Fresnel zones. Receivers are independent and run in parallel (bitwise identical for any thread count).

| Check | Reference | Result |
|---|---|---|
| Plane wave through an open disk, z = 20 um, h = 0.35 um | exp(ikz) | window 3.1e-3 (N >= 32); hard cut-off 1.0 to 1.5 |
| Mirror + 60 um Gaussian, receivers 5 / 20 / 100 um above | exact image beam | 4.5e-3 / 3.0e-3 / 2.5e-3 with 1.4e4 / 1.3e4 / 3.4e4 sources (5c: 1,027,136 patches for 2.9e-3 at 20 um) |
| Newton's rings: glass | air gap from a sphere R = 0.3 m | glass, 48 receivers 35 um above | specular-ray geometric optics with the glass-air-glass film (wr_layer_airy) | worst field error 1.9e-3 (|r| up to 0.384), 3e-3 of the peak intensity; 6 dark rings within 0.4 um of the exact radii |
| Flat air gap (exploration, not in the suite) | closed-form film | 1e-5 to 3e-5 |

Newton's rings are a closed air-gap mesh (`wr_mesh_make_gap`) inside an ambient of the same glass: exactly two interfaces, no lens-slab reflection.
Limits: the final sources must return near where the wave entered (window `margin`); the source field must be locally plane (no foci);
the pitch must satisfy h << sqrt(lambda z): for a flat aperture the residual is a pure phase error of about h^2 / (4 lambda z).
The 5a heuristic "step^2/24" is conservative here (observed errors are far below it at step 1.7 to 3). The Newton residual of ~2e-3 does not
change with pitch (0.25 to 0.5 um), window (20 to 28 um), depth (6 to 10) or mesh below 10 um cells, and is not attributed further;
with a local-film reference that ignores the tilt of the reflected rays it was 3e-3 to 4e-3 (growing like r^2), so that part was the reference.

## Phase 5f: camera images (tests/test_image.c; include/wr_image.h; docs/phase5_design.md section 10)
The camera is a sensor on a measurement screen (a plane that observes and does not obstruct). Pixel value = INTENSITY |E|^2 averaged over the
pixel footprint on the screen (midpoint rule, nsub x nsub); phase lives in E at each sample point and is lost only in the detector. The field
comes from a callback, with adapters for the plain transport and the receiver-local transport; incoherent contributions are added as intensities
inside the callback. Output: float image plus grey PPM (optional sRGB display encoding).

| Check | Reference | Result |
|---|---|---|
| Pixel centres, areas (orthographic), linear field | exact | 0 / 1.7e-16 |
| Pinhole: sum of pixel quadrilateral areas | 4 D^2 tan_h tan_v | 4.9e-15 relative |
| 1 + cos(2 pi x / P) through 0.25 P pixels, nsub 64 | 1 + sinc(w/P) cos(2 pi x_c / P) | 1.6e-5 (midpoint error (2 pi w/P)^2 / 24 nsub^2 = 2.5e-5); contrast from the image 0.9003 = sinc(0.25) |
| Gaussian beam, 64 x 64 pixels, integral of I | pi w0^2 A^2 / 2 | 2e-11 relative; brightest pixel vs exact box average 1.4e-5 |
| Double slit (a = 20 um, d = 100 um, z = 500 mm), 12 pixels of 250 um, plain transport | separable Fresnel quadrature averaged over each pixel (40 x 10 grid) | error / peak: nsub 1: 5.2e-2, nsub 4: 2.7e-3, nsub 8: 3.5e-4 |
| Reflected 60 um Gaussian beam 20 um above a mirror, 12 x 12 pixels, local transport, nsub 2 | exact image beam, pixel-averaged | 3.2e-3 of the peak |
| Image on 1 thread vs all threads | | bitwise identical |

Limits: this is the field on a screen, NOT a lens image: no imaging lens, aperture diffraction or point-spread function; a thin-lens camera with aperture > 0 is
rejected. Grey only (colour needs Phase 6). Equal sub-pixel weights (oblique screens need small pixels). `integral` is the integral of I dA
(the beam power only for a screen perpendicular to the propagation direction). nsub must resolve the structure inside a pixel (point sampling the
double slit is off by 5% of the peak). Not yet imaged through a camera: Newton's rings (the 5e scene is expensive per pixel; only the local-transport adapter
is validated, on the mirror beam).

## Phase 5g: wave tracing (in progress; docs/phase5g_wave_tracing.md)
Target: a wave-optical path tracer in the style of wave_tracer (elliptical-cone beams, region-to-region transport, interference inside interaction regions).
5g-1 done: `wr_cone` with tests (Eq. 12 semigroup 2.2e-15, boundary classification 0 of 40000 wrong, tan_a tan_b invariant exact, convexity DERIVED 0 of 40000 outside).
5g-2 done: `wr_beam` (Gaussian beam, Eqs. 11-21): radius vs textbook w(z) 5e-16, intensity vs wr_light_gaussian 3e-16 of peak, plane integral = P to 1e-13, n-sigma cone contains the ellipse (0 of 60000 violations, ratio within [1, sqrt 2]). Ballistic constants corrected to the published version (2 lambda, x4, 2^16 lambda).
Not yet done: cone-triangle queries (Emre et al. 2025 not read), scattering and diffraction operators (Steinberg et al. 2024a/b not read), Monte Carlo camera.

## Phase 8 unified renderer

See [docs/phase8_unified.md](docs/phase8_unified.md) for merged wave visibility, cached/direct modes, mesh-light MIS, and build/render commands. The original Phase 5h scene files are unchanged.

Phase 8D: see docs/phase8d_spectral.md for spectral integrator and cache usage.

## Phase 8E
Adaptive wave-cache construction is available with `--wave adaptive --wave-tol 0.005`. See `docs/phase8e_adaptive.md` for validation and limitations. The included `renders/adaptive.cache` uses 200 µm spacing in spectral mode.

## Phase 8F validation
Run `make build/test_nearfield && ./build/test_nearfield` for the new independent near-field convergence test. See `docs/phase8f_validation.md` and `validation/phase8f/` for results and limitations. Original scenes unchanged.
