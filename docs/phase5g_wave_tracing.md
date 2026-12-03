# Phase 5g: wave tracing in the style of wave_tracer (design, status)

## Sources actually read
- Steinberg & Pharr, *Wave Tracing*, Computer Graphics Forum 45(2), 2026: published PDF (Eqs. 1-25, read in full) and the supplement (S1-S9, read in full). The arXiv v1 text differs: ballistic constants there (B = 10, doubling, 2^10) are superseded by the published ones (B = 2 lambda, x4, 2^16 lambda).
- The supplement does NOT contain the explicit beam-to-cone formulas (its S3 is background); the beam equations are Eqs. 11-21 of the main paper.
- wavetracer.dev pages and the NVIDIA / GitHub landing pages (structure and abstract only). Not read: Emre et al. 2025 (cone-triangle intersection and the BVH), Steinberg et al. 2024a (generalized ray formulation) and 2024b (free-space diffraction BSDF) in detail, and McNamara et al. 1990 (UTD).

## What the reference renderer does (from the paper)
1. Classical path tracing (Veach, Eq. 1) is only enough for ergodic, wide-sense stationary light, time-averaging sensors, far field and statistically stationary scatterers (Section 3).
2. Coherent phase-carrying rays (UTD, shooting-bouncing rays) are the BILINEAR path integral (Eq. 2, F = <psi(x) psi*(y)>; fully coherent: Eq. 4). Pair interference makes local path sampling impossible (Eq. 5: a second path can cancel the first).
3. The WEAKLY-LOCAL path integral (Eq. 6) transports light region to region. A beam is a Gaussian beam of PLT, enveloped by an elliptical cone (Eq. 12 for free-space propagation). Interference is resolved INSIDE an interaction region (Eq. 13: incoherent terms per triangle plus bilinear pair terms), beams then add incoherently, so g >= 0 and ordinary local path sampling works.
4. Region query: all triangles intersecting the frustum [dmin, dmin + 2a). Ballistic segments (10 doubling to 2^10 wavelengths) first, then cones. New beam after an interaction: cone containing the region, same solid angle (tan_a' tan_b' = tan_a tan_b), direction importance sampled by rejection sampling of the interfering sum (Eq. 14-16; expected trials N).
5. Free-space diffraction: Fraunhofer edge diffraction (2024b) or UTD, as interference between edge terms.
6. Sensors are also beam sums (PLT); BDPT connects half-way beams.

## Correction of my earlier plan
I had planned "camera rays carry phase, sum paths coherently over the aperture". That is the bilinear model of item 2 and has the sampling problem above; it is also wrong for partially coherent light. The plan below follows items 3 to 6.

## Mapping to this repository
- 5b-5e transport (Kirchhoff patch sums over interaction surfaces) is already a region interaction in the sense of Eq. 13 for planar apertures, with phase and energy ledger. It is deterministic and exhaustive (one chain per receiver), not a Monte Carlo path sampler.
- 5f screen sensor evaluates fields at points; with wave tracing the sensor becomes a beam sum.

## Steps
- **5g-1 (done)**: `wr_cone` (Eq. 12, frustum depth rule, ballistic schedule), tests with analytic references, DERIVED invariants and convexity.
- **5g-2 (done)**: `wr_beam` (Eqs. 11-21 restricted to a transverse-diagonal Sigma), Var_x, Var_k, propagation, power-normalised intensity, conservative n-sigma cone. Checked against textbook w(z) (5e-16), the repository's wr_light_gaussian (3e-16 of peak; same textbook formulas in separate code) and power conservation (1e-13).
  Open points found while reading: (i) Eq. after (20) writes the 3-sigma ellipse with Var_x, not Var_x^-1 (apparent typo; I use the Mahalanobis form with Var_x^-1 in the sense of nσ·sqrt(Var_x) semi-axes). (ii) The paper does not print how a, tan_a follow from the beam; I derived a = n sqrt(Var_x), tan(alpha) = n sqrt(Var_k) / k, which CONTAINS the n-sigma ellipse for all z (at most sqrt 2 wider). The paper says its cone's shell points lie within 3 sigma of the mean, i.e. possibly the inscribed (asymptotic) cone; unresolved. (iii) Var_x(z) is hyperbolic in z, the cone is its linear bound.
- 5g-3: cone-triangle region query (the frustum is convex, DERIVED; exact test by convex feasibility, check against brute-force sampling) with a BVH.
- 5g-4: interaction operator for planar triangles (Eq. 13 with the 5c Fresnel factors), energy ledger, scattered cone by the solid-angle rule.
- 5g-5: free-space diffraction, only after reading Steinberg 2024b: single slit and double slit through a camera, compared with the existing Fresnel quadrature (the same references as 5f).
- 5g-6: camera as sensor beams; Monte Carlo convergence tests (variance, bias against 5f point evaluation).

## Risks
Beam-to-cone mapping and the Fraunhofer edge formulae must come from the papers, not from memory. Monte Carlo noise will replace the exact 5f point evaluation, so every tolerance becomes a confidence interval.
