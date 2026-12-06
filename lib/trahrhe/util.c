#if (defined(__cplusplus) && __cplusplus >= 201103L)
#include <cstddef>
/* C2x/C23 or later? */
#elif (defined(__STDC__) && defined(__STDC_VERSION__) &&                       \
	   (__STDC_VERSION__ >= 202300L))
#include <stddef.h> /* nullptr_t */
/* pre C23, pre C++11 or non-standard */
#else
#ifndef nullptr
#define nullptr NULL
#endif /* nullptr */
#endif /* __STDC_VERSION__ */

#include <assert.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <trahrhe/util.h>

void trahrhe_safe_strcat(char *dest, const char *src, size_t dest_size) {
	assert(dest != nullptr && "Destination string is nullptr");
	assert(src != nullptr && "Source string is nullptr");

	size_t dest_len = strlen(dest);
	size_t src_len = strlen(src);

	if (dest_len + src_len + 1 > dest_size) {
		fprintf(stderr,
				"Error: Destination buffer overflow in trahrhe_safe_strcat\n");
		exit(EXIT_FAILURE);
	}

	strncat(dest, src, dest_size - dest_len - 1);
}

char *trahrhe_asprintf(const char *format, ...) {
	assert(format != nullptr && "Format is nullptr");

	va_list args;
	va_start(args, format);
	int len = vsnprintf(nullptr, 0, format, args);
	va_end(args);
	if (len < 0) {
		fprintf(stderr, "Error: Failed to format string\n");
		exit(EXIT_FAILURE);
	}

	char *str = malloc((size_t)len + 1);
	if (str == nullptr) {
		fprintf(stderr, "Error: Failed to allocate memory for string\n");
		exit(EXIT_FAILURE);
	}
	va_start(args, format);
	vsnprintf(str, (size_t)len + 1, format, args);
	va_end(args);
	return str;
}
