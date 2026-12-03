/* wr_image.h - camera images of the wave-optical field on a measurement screen (Phase 5f).
 *
 * MODEL. The camera is a SENSOR on a measurement screen: a plane (point + normal) in the scene that observes the field and
 * does not obstruct it. Pixel (i, j) records the time-averaged intensity of the field averaged over its footprint F_ij on the
 * screen,
 *        S_ij = (1 / |F_ij|) * Integral_{F_ij} I(r) dA ,      I = |E|^2 summed over mutually incoherent contributions,
 * evaluated by the midpoint rule on an nsub x nsub grid of sub-pixel positions. A detector responds to the power falling on
 * its area, so the AVERAGE OVER AREA IS OF INTENSITY, never of the complex amplitude: phase is kept in the field E at each
 * sample point (that is where interference happens) and is lost only in the detector, which is what a real sensor does.
 * A pixel that is wider than a fringe therefore washes the fringe out, by the factor sinc(w / P) for a pixel of width w
 * and fringe period P (tested). No fringe formula appears anywhere in this module.
 * The footprint of a pixel is where the camera's pixel rays meet the screen (wr_camera_ray, pinhole or orthographic);
 * |F_ij| is half the cross product of the diagonals of the quadrilateral through the four corner hits, so
 *        Q = Sum_ij S_ij |F_ij|      (the integral of I over the imaged part of the screen)
 * is the sensor's total. It equals the power in the beam only for a screen PERPENDICULAR to the propagation direction; for an
 * oblique screen the power through the screen is Q cos(theta) (the callback gives I, not a direction).
 *
 * The field is supplied by a CALLBACK (wr_intensity_fn) that returns I at an array of points, so any transport can drive the
 * camera and the caller decides how lights and spectral lines combine: add INTENSITIES of mutually incoherent contributions
 * inside the callback, add AMPLITUDES of coherent ones. Adapters are provided for
 *   - the plain transport of 5b-5d (wr_image_transport_ctx): one light, one line, a prebuilt wr_transport, and
 *   - the receiver-local windowed transport of 5e (wr_image_local_ctx), for near-field screens.
 *
 * ASSUMPTIONS AND LIMITS
 *  - the image is the field ON A SCREEN, not a lens image: there is no imaging lens, no aperture diffraction, no point-spread
 *    function and no focus. A thin-lens camera with aperture > 0 is REJECTED rather than given a geometric blur that would
 *    pass for wave optics. A pinhole camera here is a ray-casting convention for choosing the points, not a physical pinhole;
 *  - the screen does not occlude and does not reflect: it is a measurement surface. Where the camera should see an
 *    object, put the object in the scene and the transport will decide what reaches the screen;
 *  - the screen must lie where the callback is valid (e.g. in the medium the transport radiates into, with a clear view of the
 *    final sources, see wr_transport.h; inside the window limits for the local transport);
 *  - sub-pixel samples have equal weight; the true area weight varies across a pixel by a relative amount of the order of the
 *    pixel's angular size, so oblique screens need small pixels (second order in the pixel size for the mean);
 *  - nsub must resolve the intensity structure inside a pixel: a pixel of width w needs about nsub >= 2 w / (shortest feature)
 *    for the midpoint rule to converge. Check by doubling nsub (tests do);
 *  - the output is a scalar intensity: grey PPM only. Colour needs the spectral phase (Phase 6) and must not be faked here;
 *  - pixels whose rays miss the screen (parallel or behind) are marked invalid (area 0, value 0) and counted.
 */
#ifndef WR_IMAGE_H
#define WR_IMAGE_H

#include <stddef.h>
#include "wr_camera.h"
#include "wr_transport.h"
#include "wr_local.h"

typedef struct { wr_vec3 point, normal; } wr_screen;      /* measurement plane; normal need not be unit on input */
wr_screen wr_screen_make(wr_vec3 point, wr_vec3 normal);

/* Intensity I (>= 0) at n points; return 1 on success, 0 with a message in err. Must be thread-safe only if the caller
 * parallelises it itself: wr_image_render calls it from one thread, in chunks. */
typedef int (*wr_intensity_fn)(void *user, const wr_vec3 *pts, size_t n, double *I, char *err, size_t errlen);

typedef struct {
    int     width, height;
    double *I;        /* width*height pixel values (row-major, row 0 at the top), 0 for invalid pixels */
    double *area;     /* footprint area of each pixel on the screen (m^2), 0 for invalid pixels */
    int     nsub;     /* sub-pixel samples per side used */
    int     n_invalid;
    double  min, max, mean;  /* over valid pixels */
    double  integral;        /* Q = Sum I * area over valid pixels (integral of I dA, no obliquity factor) */
} wr_image;

int  wr_image_create(wr_image *im, int width, int height);
void wr_image_free(wr_image *im);

/* Render with camera c onto `screen`. nsub >= 1. Returns 1, or 0 with a message in err (bad camera/screen/nsub, thin lens
 * with aperture > 0, callback failure). The image size is the camera's. */
int wr_image_render(wr_image *im, const wr_camera *c, const wr_screen *screen, int nsub,
                    wr_intensity_fn f, void *user, char *err, size_t errlen);

/* Binary PPM (P6), grey. v = value / white clamped to [0, 1]; white <= 0 means the image maximum. srgb != 0 applies the sRGB
 * transfer function (a DISPLAY encoding; the stored image stays linear). Returns 1 on success. */
int wr_image_write_ppm(const wr_image *im, const char *path, double white, int srgb);

/* ---- adapters ---- */
typedef struct { const wr_transport *tr; int medium; } wr_image_transport_ctx;
int wr_image_transport_fn(void *user, const wr_vec3 *pts, size_t n, double *I, char *err, size_t errlen);

typedef struct {
    const wr_scene *s; int light, line; const int *objects; int nobj;
    const wr_tparams *par; const wr_window *win; int medium;
} wr_image_local_ctx;
int wr_image_local_fn(void *user, const wr_vec3 *pts, size_t n, double *I, char *err, size_t errlen);

#endif
