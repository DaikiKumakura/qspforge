/*
 * Hand-written expat configuration for qspforge (spec D-196).
 *
 * Replaces the configure-generated expat_config.h of expat 2.9.0.
 *   - DTD and general-entity support as in the default build;
 *   - XML_POOR_ENTROPY: the hash salt is derived from time and process id.
 *     qspforge only reads files chosen by the user, never network input, so
 *     the platform-specific entropy sources (getrandom, arc4random, rand_s)
 *     are not needed.
 */

#ifndef EXPAT_CONFIG_H
#define EXPAT_CONFIG_H 1

#define XML_CONTEXT_BYTES 1024
#define XML_DTD 1
#define XML_GE 1
#define XML_NS 1
#define XML_POOR_ENTROPY 1
#define HAVE_MEMMOVE 1
#define STDC_HEADERS 1

#if defined(__BYTE_ORDER__) && defined(__ORDER_BIG_ENDIAN__) && \
    __BYTE_ORDER__ == __ORDER_BIG_ENDIAN__
#define BYTEORDER 4321
#else
#define BYTEORDER 1234
#endif

#endif /* EXPAT_CONFIG_H */
