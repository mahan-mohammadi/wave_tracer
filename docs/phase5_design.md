# Phase 5 design: wave-optical light transport

Status: 5a, 5b and 5c implemented and validated; 5d-5e planned.

## 1. Decision

Transport method for the central phase: **scalar physical optics (Kirchhoff / Huygens-Fresnel) between sampled
surfaces, evaluated per emitter and per wavelength, with intensities added only where the light is mutually incoherent.**

Why this and not the alternatives:

| Option | Handles | Why not (alone) |
|---|---|---|
| Classical path tracing (rays, intensities) | geometry, reflection, refraction | no phase: no interference or diffraction; violates the roadmap |
| Specular path summation (rays carrying phase) | interference between a few specular paths | needs all paths connecting source and sensor (hard on curved surfaces); no diffraction at apertures or edges |
| Angular spectrum / FFT (Phase 2) | exact scalar propagation between parallel planes, O(N log N) | planar and axis-aligned only; stays as the fast engine for planar stages and as a cross-check |
| Full Maxwell solver | everything | explicitly excluded by the roadmap; far too costly |
| Wave tracing (Steinberg & Pharr, Computer Graphics Forum 45(2), 2026; arXiv 2508.17386) | general 3D, coherence, region-to-region transport with elliptical cones | the state of the art and the long-term target; its practical cost is far beyond a first implementation. Its README states roughly 5-20x slower than classical ray tracing on CPU |
| **Surface-to-surface physical optics (chosen)** | diffraction, interference, specular reflection and refraction emerging from one integral; phase preserved by construction | O(N*M) cost, sampling must resolve the phase, Kirchhoff approximations (section 4) |

What I verified about the cited work in this session: the Wave Tracing paper exists with the title, authors and venue above, and
generalises the path integral to a bilinear form modelling interference between paths, with a weakly-local region-to-region formulation
using elliptical cones; the companion renderer is `wave_tracer`. I did not re-read the 2022 SIGGRAPH physical-optics paper in this
session, so no claim about its details is made here. Wave tracing remains the reference for whatever later replaces the brute-force
quadrature (sampling and acceleration), not for the physics below, which is textbook (Born & Wolf ch. 8, Goodman ch. 3).

## 2. Model (implemented in 5a)

Convention: fields vary as exp(-i w t), a wave travelling s accumulates exp(+i k s); intensity I = |U|^2.

Helmholtz: (laplacian + k^2) U = 0 with k = 2 pi n / lambda0. Green's second identity with G = exp(ikr)/r gives, for P in the region
bounded by S and m the unit normal of S pointing into that region:

    U(P) = 1/(4 pi) Int_S [ U dG/dm - G dU/dm ] dS

Kirchhoff boundary condition: on S the field is the local plane wave of direction s that the interface produces,
dU/dm = i k (s.m) U, and zero outside the lit/open patches. With u = (P - Q)/r:

    U(P) = -(i k / 4 pi) Sum_j A_j U_j exp(i k r_j)/r_j * [ (1 + i/(k r_j)) (u_j.m_j) + (s_j.m_j) ]

This is `wr_kirchhoff_point`. Normal incidence gives the Kirchhoff obliquity (1 + cos theta)/2; the sum is the midpoint rule on patches.
The specular direction, shadows and edge diffraction are not coded: they come out of the interference of the patch contributions.

Interface amplitudes (`wr_fres_eval`): Fresnel r, t for s and p, complex n_t, flux-based R and T with R + T = 1 exactly.
A reflecting patch radiates u = r(theta_i) u_inc in the mirror direction; a transmitting patch radiates t u_inc in the Snell direction (5b).

## 3. Validation achieved in 5a (see README for numbers)

- Closed form (derived from the same kernel): on-axis disk U = e^{ikz} - (1 + z/R)/2 e^{ikR}; second-order convergence, near field included.
- Three-way agreement for a square aperture: Kirchhoff patches, Phase 2 angular spectrum, independent Fresnel quadrature (0.035% of peak for Kirchhoff).
- PO reflection reproduces the image source, with r(theta) and Brewster behaviour, and a closed-form stationary-phase result for a tapered mirror (1e-5).
- Fresnel: energy, Brewster, TIR phase, Snell, Stokes relations.

## 4. Assumptions and validity (what can go wrong)

1. Scalar field: polarization enters only through the Fresnel coefficient the caller picks. Vectorial treatment is Phase 7.
2. Kirchhoff boundary conditions: feature sizes >> lambda, not grazing; wrong for sub-wavelength slits and for the field very close to edges. Hard-edge mirrors show edge diffraction of 6-19% against the image source at the sizes tested (a physical effect, not an error).
3. Local plane wave: surface and wavefront radii of curvature >> lambda.
4. Single-component incidence per patch. A patch lit by several crossing coherent beams needs one source per beam (5b); the local direction cannot be recovered from the scalar sum alone.
5. Lossless receiving medium (real k). Absorbing media need complex k and inhomogeneous waves; planned later.
6. Sampling: the summand's phase must be resolved. `max_phase_step` reports k h |(s-u)_t|; error ~ step^2/24 was observed, results with step > pi are garbage.
7. Cost O(sources x receivers). A 1 mm^2 mirror at 0.6 um pitch is 2.8e6 patches. Brute force will not scale to visible-wavelength scenes of millimetre size and larger; acceleration is planned (below), not assumed.
8. Nested and touching media are not supported (scene limitation, Phase 4c).

## 5. Plan

- **5a (done)**: Fresnel module, patch sampler, Kirchhoff kernel, diagnostics, validation above.
- **5b (done)**: one-bounce scene transport (`wr_transport.h`). Light -> patches of scene surfaces, binary visibility by shadow rays through the BVH, reflected sources (mirror, Fresnel) and transmitted sources radiating into a solid (Snell direction), apertures as meshes of the ambient medium, per-light/per-line evaluation, power bookkeeping. Validated: Gaussian beam reflection and refraction against exact beams, spherical mirror against the Airy pattern, double slit and Young's experiment built as scenes against independent quadratures, shadows, R + T = 1. Camera evaluation (pixels) is not part of 5b; receivers are points. **Moved to 5c**: Newton's rings and the Michelson interferometer, because both need light that enters a second medium, reflects and comes back out (three surface interactions), which one-bounce transport cannot express.
- **5c (done)**: multiple interactions (`max_depth > 1`): each wave is followed as a local plane-wave tube along its geometric ray, splitting at every interaction (Fresnel with complex indices, ideal mirror, new thin symmetric beam-splitter surface kind), accumulating phase k0 n L and absorption; every interaction emits a secondary source, the field at a receiver is the Kirchhoff sum over the FINAL sources (diffraction exact in the last leg, geometric optics in the earlier legs). A power ledger accounts for every unit of incident power. Validated: Fabry-Perot slab (thin film, multiple reflections, complex index) against the closed-form Airy sum and the Phase 3 R and T; Michelson interferometer built from a splitter and two mirrors (fringes, tilt, both output ports). **Newton's rings are not done here**: see section 7.
- **5d**: partial coherence: lines are mutually incoherent (already in Phase 4c); finite coherence length as a Gaussian line shape sampled into coherent sub-lines whose intensities add (checked against the Phase 3 Michelson visibility law); extended sources as independent emitters (checked against the Phase 3 Young result).
- **5f (done)**: camera images, see section 10.
- **5e**: acceleration and local evaluation, where the brute force is the bottleneck, and the Newton's-rings scene that needs it: angular-spectrum stages for planar-to-planar legs, evaluation windowed around the receiver (only the patches within a few Fresnel zones of the stationary point, sampled on demand), diffraction at the middle of a chain (Kirchhoff chaining with a local direction from the field gradient), OpenMP over receivers (already deterministic for the field sum; the chain build is serial).

References: Born & Wolf, Principles of Optics ch. 8; Goodman, Introduction to Fourier Optics ch. 3 and 4; Steinberg & Pharr, Wave Tracing: Generalizing the Path Integral to Wave Optics, CGF 45(2), 2026.

## 6. Findings from 5b

- The phase-step diagnostic is a worst-case bound over all patches. For a localized beam it is pessimistic (reported 0.99 for the Gaussian beam test, whose actual error is 8e-4, because the patches at the edge of the sampled disk carry almost no field) and for focusing geometries (0.2 against an actual error of 1e-4). Use it to rule results out, not to predict their size when the field is concentrated.
- A reference can be the limit of a test. The first double-slit comparison showed a constant 0.8%-of-peak difference that did not move when the patches were refined. It was the paraxial reference neglecting k rho^4/(8 z^3) = 0.016 rad at the window edge, not the transport. Moving to z = 0.5 m and a +-1.5 mm window brought the difference to 1.4e-6.
- Describe apertures with exact geometry. Binary visibility resolves a shadow edge only to about one patch (first order); the shadow test shows lit fractions agreeing with the geometric edge within the boundary band, which is as good as binary sampling gets.
- Direct light is not part of the field returned by `wr_transport_field`; `wr_transport_direct` supplies it with visibility. Adding it automatically would double count for apertures.

## 7. Findings from 5c

- **Two propagation modes, only one implemented.** Between consecutive surfaces the field can be carried by the geometric ray (cheap, no diffraction, what 5c does) or by a Kirchhoff sum over the patches of the previous surface (diffraction exact, cost N_sources x N_patches). The brute-force sum is not usable for the legs of an interferometer: a 60 um beam over a 1 mm leg already needs ~1e5 patches per surface at the pitch the last leg demands, and N^2 of that is out of reach. Kirchhoff chaining stays a 5e item.
- **The geometric legs are an approximation with a measurable size.** The chain neglects diffraction over the arms of the Michelson (2 L = 0.8 mm for w0 = 60 um, z_R = 22.6 mm), so the output beam is slightly narrower than the exact unfolded Gaussian beam. The intensity ratio is 1.00572 at every mirror position against the predicted (1 + (z_ref/z_R)^2)/(1 + (D/z_R)^2) = 1.00592, i.e. the whole discrepancy is the neglected leg diffraction. `max_spread` in the transport reports (path length)/(wavefront range) so the approximation can be read off the result: 0.039 for these arms, which costs 0.6% in intensity.
- **The near-field wall.** A receiver 20 um above a mirror lit by a 60 um beam is wrong by 187% at the 0.7 um pitch that gives 1e-4 at 3 mm, and right to 3e-3 at 0.35 um (4x the patches); the cost scales as area / pitch^2. Newton's rings need the near field of a millimetre-sized region: ~3e8 patches per surface. That is a property of evaluating the Kirchhoff integral over the whole surface, not a bug, and it is why the rings are deferred to 5e (windowed evaluation) instead of being faked with a coarser sampling.
- **A receiver must see its sources.** Sources radiate into a half-space (the kernel skips patches whose radiating side does not face the receiver) and intermediate sources are not stored by default, so the field at a receiver is the sum of final sources. No obstacle between a final source and the receiver is tested.
- **Ledger.** For lossless media the interface flux mismatch is 5e-17 of the incident power and every unit of power is accounted for (escaped 1.000000000000095). For absorbing media the complex-incident-index Fresnel coefficients are exact only at normal incidence; the mismatch is reported (2e-7 at kappa = 0.002 normal incidence).

## 8. Findings from 5d (partial coherence)
- Model: spectral decomposition of a stationary source (Wiener-Khinchin); Gaussian S(k), Lc = 1/sigma_k; sub-lines are independent coherent
  transports, intensities summed. Chosen over a mutual-coherence-function transport because the existing validated coherent chain is reused
  unchanged and dispersion comes for free.
- Plan bug found and fixed by the test: the first grid used floor() for the node count, which made dk too large and put the quadrature
  revival 1% inside the requested distance; ceil() keeps it at or beyond opd_max + nsigma Lc.
- Parallelism decision: parallel over sub-lines, not inside one build. It leaves the validated chain code untouched, is deterministic by
  construction (per-sub-line slots, ordered sum) and was checked bitwise at 1 and 4 threads. Intra-build parallelism (per-thread source
  buffers concatenated in patch order) is deferred. Only one core was available here, so thread scaling was not measured.
- Remaining transport error in the Michelson test (2.5e-3 of the peak) is independent of pitch, so it is the geometric-leg approximation.

## 9. Findings from 5e (windowed near-field evaluation)
- Why 5c failed for Newton's rings: the full Kirchhoff sum needs pitch << z over the whole region, because far sources are unresolved;
  they should cancel anyway. A Fresnel-zone window with a C-infinity taper removes them; the chain is then built per receiver on a ball.
- Hard truncation does not work (error 1 to 1.5); the taper converges with the number of zones (N = 3.6: 0.34, 14: 8e-3, 32: 3.6e-3).
- Flat-aperture pitch error is a phase shift of about -h^2 / (4 lambda z) (first Fresnel zone sampled by the midpoint rule), not step^2/24.
- Reference first, then physics: the 3e-3 to 4e-3 Newton "error" growing like r^2 was largely the local-film reference (it ignores the
  tilt of the reflected rays over the 35 um to the receiver). A specular-ray reference halves it; the rest is unexplained.
- Scene choice: lens and plate are one glass, so the gap alone is modelled as an air solid in a glass ambient. This avoids a lens-slab
  reflection that would interfere with the gap beams and turn the pattern into something other than Newton's rings.
- Cost: Newton, 48 receivers, 1 core: 11 s (full sum: ~3e8 patches). Parallel over receivers; not scaled here (one core).

## 10. Findings from 5f (camera images)

Decision: the camera is a sensor on a measurement screen, and the pixel is a detector that averages intensity over its footprint. This is the
minimum that is physically defensible without a lens model; an imaging lens (aperture diffraction, point-spread function, defocus as wave optics)
would need its own validated phase and is not faked by a geometric blur. Equations and limits are in `include/wr_image.h`. Results are in the README.

Findings. (1) Point sampling a pixel is a real error, not a cosmetic one: for a double slit with 250 um pixels on a 2.5 mm fringe it is 5% of the peak
against 3.5e-4 at nsub 8; the midpoint error follows (kw)^2 / (24 nsub^2) for a fringe of wave number k across a pixel of width w. (2) An integral over a
perpendicular screen reproduces the beam power to 2e-11, so the area weights are right; oblique screens need the cos(theta) factor, which the callback cannot supply.
(3) The local transport works as a camera back end (3.2e-3 of the peak at nsub 2) but costs one chain per sample point, so images of the near field are
limited to a few thousand samples. Next: spectral lines through the same callback (Phase 6), colour conversion, and a lens model if wanted.
