// Toolchain smoke test: FLINT exact linear algebra, cairo SVG output, and the MOSEK C API version (when the build found
// a local MOSEK install: MQM_HAVE_MOSEK).
#include <cstdio>

#include <cairo-svg.h>
#include <cairo.h>
#include <flint/flint.h>
#include <flint/fmpq.h>
#include <flint/fmpq_mat.h>

#ifdef MQM_HAVE_MOSEK
#include "mosek.h"
#endif

int main(int argc, char** argv) {
  // FLINT: an exact rational 3x3 matrix whose second row is half the first, so its rank is 2.
  const slong num[3][3] = {{1, 2, 3}, {1, 2, 3}, {0, 1, 1}};
  const ulong den[3][3] = {{1, 1, 1}, {2, 2, 2}, {1, 1, 1}};
  fmpq_mat_t m;
  fmpq_mat_init(m, 3, 3);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) fmpq_set_si(fmpq_mat_entry(m, i, j), num[i][j], den[i][j]);
  fmpq_mat_t r;
  fmpq_mat_init(r, 3, 3);
  const slong rank = fmpq_mat_rref(r, m);  // exact reduced row echelon form; returns the rank
  fmpq_mat_clear(r);
  fmpq_mat_clear(m);
  if (rank != 2) {
    std::fprintf(stderr, "FLINT rank %ld, expected 2\n", static_cast<long>(rank));
    return 1;
  }

  // cairo: write a one-line SVG.
  const char* path = argc > 1 ? argv[1] : "smoke.svg";
  cairo_surface_t* surface = cairo_svg_surface_create(path, 100.0, 100.0);
  cairo_t* cr = cairo_create(surface);
  cairo_move_to(cr, 10.0, 10.0);
  cairo_line_to(cr, 90.0, 90.0);
  cairo_stroke(cr);
  cairo_destroy(cr);
  cairo_surface_finish(surface);
  const cairo_status_t status = cairo_surface_status(surface);
  cairo_surface_destroy(surface);
  if (status != CAIRO_STATUS_SUCCESS) {
    std::fprintf(stderr, "cairo: %s\n", cairo_status_to_string(status));
    return 1;
  }

#ifdef MQM_HAVE_MOSEK
  // MOSEK: the library version (needs no license).
  MSKint32t major = 0, minor = 0, revision = 0;
  if (MSK_getversion(&major, &minor, &revision) != MSK_RES_OK || major != 11 || minor != 2) {
    std::fprintf(stderr, "MOSEK version %d.%d.%d, expected 11.2\n", major, minor, revision);
    return 1;
  }

  std::printf("FLINT %s rank=%ld; cairo %s wrote %s; MOSEK %d.%d.%d\n", flint_version,
              static_cast<long>(rank), cairo_version_string(), path, major, minor, revision);
#else
  std::printf("FLINT %s rank=%ld; cairo %s wrote %s; MOSEK not configured\n", flint_version,
              static_cast<long>(rank), cairo_version_string(), path);
#endif
  return 0;
}
