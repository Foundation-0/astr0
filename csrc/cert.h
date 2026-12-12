#ifndef CERT_H
#define CERT_H

#include <stddef.h>

/* Length counts flattened, NUL-terminated fields in the specified order.
 * All functions return 1 for a verified identity and 0 on failure. */
int check_certificate(const char *kind, size_t length, const char *const fields[]);
int check_form(int dimension, int degree, size_t length, const char *const entries[]);

#endif
