/* SPDX-License-Identifier: MIT */
/*! \file neighbours.h
    \brief Bounded priority queues, streaming neighbours and landmark coordinates. */
#ifndef CURUPIXA_NEIGHBOURS_H
#define CURUPIXA_NEIGHBOURS_H
#include "status.h"
#include <stdbool.h>
#include <stdint.h>
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif

#include "random_stream.h"
typedef struct {
  size_t id;
  double distance;
} crpx_neighbour;
/* Negative means a is preferred. NULL orders by increasing distance then ID. The queue borrows context.
   Peek/pop return the worst retained item. Push keeps the best capacity items. O(log capacity), O(capacity) storage. */
typedef int (*crpx_priority_compare) (crpx_neighbour a, crpx_neighbour b, void *context);
typedef struct crpx_queue crpx_queue;
crpx_status crpx_queue_new (size_t capacity, crpx_priority_compare compare, void *context, crpx_queue **out);
void crpx_queue_free (crpx_queue *q);
void crpx_queue_clear (crpx_queue *q);
size_t crpx_queue_size (const crpx_queue *q);
crpx_status crpx_queue_push (crpx_queue *q, crpx_neighbour item);
crpx_status crpx_queue_peek (const crpx_queue *q, crpx_neighbour *out);
crpx_status crpx_queue_pop (crpx_queue *q, crpx_neighbour *out);

/* Return a finite nonnegative distance or any value strictly above bound when certified. Infinite bound requires
   exact evaluation. IDs may index independent query and reference collections. */
typedef crpx_status (*crpx_bounded_distance) (void *data, size_t query, size_t reference, double bound, double *value);
/* Append candidates in [first,first+n) to a default queue, dropping distances > radius (+infinity allowed).
   Reuse across blocks for one query. NULL queue streams all radius hits via visit. skip_zero suppresses
   all zero distances. On error earlier candidates remain processed. */
typedef crpx_status (*crpx_neighbour_visit) (void *data, crpx_neighbour hit);
crpx_status crpx_neighbours_scan (crpx_queue *q, size_t query, size_t first, size_t n, double radius, bool skip_zero,
                                  crpx_bounded_distance distance, void *data, crpx_neighbour_visit visit,
                                  void *visitor_data);
/* Write m coordinates in supplied reference order. The caller can stream one row at a time. */
crpx_status crpx_landmark_row (size_t query, const size_t *references, size_t m, crpx_bounded_distance distance,
                               void *data, double *row);
/* Select m distinct IDs from 0..n-1. Uniform first seed. PLUS_PLUS samples proportional to squared nearest
   distance, falling back to uniform on ties at zero. O(n) workspace. */
typedef enum { CRPX_LANDMARK_UNIFORM, CRPX_LANDMARK_FARTHEST, CRPX_LANDMARK_PLUS_PLUS } crpx_landmark_method;
crpx_status crpx_landmarks_select (size_t n, size_t m, crpx_landmark_method method, crpx_rng_stream *rng,
                                   crpx_bounded_distance distance, void *data, size_t *references);

#ifdef __cplusplus
}
#endif
#endif
