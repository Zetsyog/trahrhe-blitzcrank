#ifndef TRAHRHE_UTIL_H
#define TRAHRHE_UTIL_H

#include <stddef.h>

/**
 * @brief concatenate two strings  but checks not to overflow the destination
 * @param dest The destination string
 * @param src The source string to concatenate
 * @param max_size The maximum size of the destination string
 */
void trahrhe_safe_strcat(char *dest, const char *src, size_t max_size);

/**
 * @brief printf into a newly allocated string of the right size
 * @param format printf format, followed by its arguments.
 * @return The string, to be freed by the caller. Exits on allocation failure.
 */
char *trahrhe_asprintf(const char *format, ...)
	__attribute__((format(printf, 1, 2)));
#endif /* TRAHRHE_UTIL_H */
