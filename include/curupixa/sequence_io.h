/* SPDX-License-Identifier: MIT */
/*! \file sequence_io.h
    \brief Stream FASTA and FASTQ records from a Core file handle. */
#ifndef CURUPIXA_SEQUENCE_IO_H
#define CURUPIXA_SEQUENCE_IO_H
#include "status.h"
#include <stdbool.h>
#include <stdint.h>
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif

#include "file_compression.h"
typedef struct crpx_sequence_reader crpx_sequence_reader;
typedef struct {
  const char *name, *description, *sequence, *quality;
  size_t length;
} crpx_sequence_record;
/* Borrow a freshly opened input exclusively until free. All fields are borrowed until next/free.
   FASTA quality is NULL. Wrapped FASTQ must contain exactly one printable ASCII quality per residue.
   Empty or whitespace-containing sequence lines are rejected. Clean EOF returns NOT_FOUND.
   Stop after any failure. Storage scales with the largest record. */
crpx_status crpx_sequence_reader_new (crpx_file *input, crpx_sequence_reader **out);
crpx_status crpx_sequence_reader_next (crpx_sequence_reader *reader, crpx_sequence_record *record);
void crpx_sequence_reader_free (crpx_sequence_reader *reader);
#ifdef __cplusplus
}
#endif
#endif
