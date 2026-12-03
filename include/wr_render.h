/* wr_render.h - photorealistic RGB renderer with a wave-optical illumination cache (Phase 5h).
 *
 * ARCHITECTURE (hybrid, as in the roadmap): the scene is ONE text file. The geometry/materials/lights/camera lines are
 * those of wr_sceneio.h; the extra render lines below are stripped out before that parser sees the text (line numbers
 * are preserved) and are handled here.
 *   - Conventional light transport: a Monte Carlo path tracer in linear RGB (diffuse, GGX plastic and metal, ideal mirror,
 *     smooth dielectric glass, emissive geometry), next-event estimation to emissive spheres and meshes, Russian roulette.
 *   - Wave optics: a world-space IRRADIANCE CACHE on a rectangle of a plane (the "screen"). For every spectral line of the
 *     chosen light the Kirchhoff transport of 5b-5d gives the complex field u_i(r) on the grid; lines are mutually
 *     incoherent, so the cache stores E(r) = E0 * Sum_i |u_i(r)|^2 xyz(lambda_i) / ybar, converted to linear sRGB.
 *     It depends on the scene and the light only, NEVER on the camera. A camera ray that meets the screen reads the cache
 *     (bilinear) and the surface responds as a Lambertian reflector: L = rho / pi * E. The wave irradiance is ADDED to the
 *     ordinary lighting (incoherent with it) and is also seen by indirect rays and through mirrors.
 *
 * RENDER LINES (names refer to scene objects defined on EARLIER lines; '#' comments):
 *   pbr OBJ virtual                          transparent to conventional rays (apertures that exist only for the wave transport)
 *   pbr OBJ diffuse R G B
 *   pbr OBJ checker R G B R G B SIZE         diffuse checker pattern on world x,z (floor)
 *   pbr OBJ plastic R G B rough A            diffuse base + GGX dielectric coat (F0 = 0.04), A = perceptual roughness
 *   pbr OBJ metal R G B rough A              GGX conductor, R G B = normal-incidence reflectance F0
 *   pbr OBJ mirror                           ideal specular reflector (F0 = 1)
 *   pbr OBJ glass IOR                        smooth dielectric (shadows are opaque, no caustics)
 *   pbr OBJ emissive R G B                   emitter, radiance in W/(m^2 sr); SPHERES and finite triangle meshes are sampled by next-event estimation
 *   pbr OBJ wave_screen R G B                Lambertian screen whose illumination includes the wave cache (albedo R G B)
 *   wave light L screen OBJ center X Y Z normal X Y Z u X Y Z half HU HV step S irradiance E0 pitch P surfaces OBJ [OBJ...]
 *        L = scene light (its spectral lines are the wavelengths, mutually incoherent); OBJ = the object that carries the cache;
 *        the cache rectangle is centred at `center`, lies in the plane with the given normal, spans +-HU along u (projected
 *        perpendicular to the normal) and +-HV along v = normal x u, on a grid of step S (m);
 *        E0 = irradiance in W/m^2 of a field of unit scalar amplitude (|u| = 1); P = Kirchhoff patch pitch (m);
 *        surfaces = the apertures (meshes of the ambient medium, usually also `pbr ... virtual`) the wave passes through.
 *   exposure X      linear scale before tone mapping (default 1)
 *   spp N           samples per pixel (default 16)     depth N  maximum path length (default 6)
 *   sky R G B       radiance of the background (default 0 0 0)
 *
 * LIMITS (stated, not hidden): scalar wave field (no polarization), Kirchhoff transport with its own assumptions
 * (wr_transport.h); wave light reaches only the screen cache and does not itself illuminate the rest of the room except via
 * the screen's diffuse reflection; the wave cache is a rectangle sampled on a regular grid and must resolve the fringes
 * (aim for >= 4 samples per period of the shortest wavelength; automatic refinement is not implemented); glass casts opaque shadows; colour from a discrete set of lines (use many lines for white light);
 * no depth of field or diffraction in the camera (pinhole); output is 8-bit PPM after ACES tone mapping, sRGB encoding.
 */
#ifndef WR_RENDER_H
#define WR_RENDER_H

#include <stddef.h>
#include "wr_scene.h"
#include "wr_transport.h"
#include <stdint.h>

typedef enum { WR_PBR_DIFFUSE = 0, WR_PBR_VIRTUAL, WR_PBR_PLASTIC, WR_PBR_METAL, WR_PBR_MIRROR, WR_PBR_GLASS, WR_PBR_EMISSIVE, WR_PBR_SPLITTER, WR_PBR_THINFILM } wr_pbr_kind;

typedef struct {
    wr_pbr_kind kind;
    wr_vec3 albedo, albedo2;   /* diffuse albedo / metal F0; second checker colour */
    double  rough;             /* perceptual roughness, alpha = rough^2 (clamped to >= 0.02) */
    double  ior;
    double film_n, film_d, substrate_n, splitter_R;
    double  checker;           /* checker size in m, 0 = none */
    wr_vec3 emit;
    int     wave;              /* 1: this object carries the wave cache */
} wr_pbr_mat;

typedef struct {
    int      nu, nv;
    wr_vec3  center, u, v, n;
    double   hu, hv, step, E0, pitch;
    int      light, screen_obj;
    float   *spectral;         /* per-cell line irradiances, optional */
    int spectral_lines;
    float   *rgb;              /* nu*nv*3 linear RGB irradiance (W/m^2); NULL until built */
    double   peak_Y;           /* maximum luminance in the cache (W/m^2) */
    int      nsurf, surf[8];
    int transport_depth;
    double   min_samples_per_fringe;   /* informational */
} wr_wavecache;

typedef struct {
    wr_pbr_mat *mat; int nmat;      /* one per scene object */
    int    have_wave; wr_wavecache wave;
    int spectral_mode; /* sample wavelengths throughout conventional transport */
    int direct_wave; /* bypass interpolation */
    double adaptive_tol; /* >0: sampled error tolerance relative to estimated channel peak */
    size_t wave_evaluations; /* exact grid evaluations during last build */
    int shared_visibility; /* exact source-position match across spectral lines */
    wr_transport *lines; int nlines;
    wr_vec3 *line_xyz;
    double wave_scale;
    uint64_t cache_key;
    double exposure; int spp, depth; wr_vec3 sky;
    int    *lamps; int nlamps;      /* emissive spheres and triangle meshes */
} wr_render;

/* Parse a combined scene file. On success both the scene and the render state are valid; release with wr_scene_free and
 * wr_render_free. Failure returns 0 with "line N: message". */
int  wr_render_load(const char *path, wr_scene *s, wr_render *r, char *err, size_t errlen);
int  wr_render_parse(const char *text, const char *base_dir, wr_scene *s, wr_render *r, char *err, size_t errlen);
void wr_render_free(wr_render *r);

/* Build the wave irradiance cache (the expensive step). Returns 1 or 0 with a message. */
int  wr_render_build_wave(const wr_scene *s, wr_render *r, char *err, size_t errlen);

/* Cache files: versioned, keyed to parsed scene text and mesh contents; grid must match.
 * Programmatic changes to scene geometry after parsing require a rebuild, not cache reuse. */
int  wr_wave_cache_save(const wr_render *r, const char *path);
int  wr_wave_cache_load(wr_render *r, const char *path);

wr_cplx wr_render_visible_field(const wr_scene *s, const wr_render *r, const wr_transport *t, wr_vec3 p);
int wr_render_wave_at(const wr_scene *s, const wr_render *r, wr_vec3 p, wr_vec3 *rgb);

/* Cache lookup at world point p (bilinear); returns 0 outside the rectangle (rgb set to 0). */
int  wr_wave_irradiance(const wr_render *r, wr_vec3 p, wr_vec3 *rgb);

/* Linear RGB radiance image (width*height*3 doubles, row 0 at the top), averaged over spp samples with a camera taken
 * from the scene. Deterministic for any thread count. */
int  wr_render_image(const wr_scene *s, const wr_render *r, double *rgb, char *err, size_t errlen);

/* ACES (Narkowicz) tone map of exposure * rgb, sRGB encoding, binary PPM (P6). */
int  wr_render_write_ppm(const double *rgb, int w, int h, double exposure, const char *path);

/* One path-traced radiance sample along a ray (exposed for tests). rng: 64-bit state advanced by the call. */
wr_vec3 wr_render_radiance(const wr_scene *s, const wr_render *r, wr_ray ray, unsigned long long *rng);

double wr_rgb_spectrum(wr_vec3 rgb, double lambda);
int wr_wave_line_at(const wr_scene *s, const wr_render *r, wr_vec3 p, int line, double *value);

/* CIE 1931 (Wyman, Sloan, Shirley 2013 multi-lobe fit) at vacuum wavelength in metres. */
void wr_cie_xyz(double lambda, double *x, double *y, double *z);
wr_vec3 wr_xyz_to_srgb_linear(double x, double y, double z);

#endif
