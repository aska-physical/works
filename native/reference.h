#ifndef LITHOGRAPHY_REFERENCE_H
#define LITHOGRAPHY_REFERENCE_H

#include <stdbool.h>
#include "engine.h"

void examples(Batch *batch, size_t n);
bool reference(const Batch *in, Results *out, size_t n);

#endif
