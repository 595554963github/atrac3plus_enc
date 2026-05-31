#ifndef LIBGHA_H
#define LIBGHA_H

#ifdef __cplusplus
extern "C"
{
#endif

#ifdef GHA_USE_DOUBLE_API
#	define kiss_fft_scalar double
#	define FLOAT double
#else
#	define FLOAT float
#endif

#include <stddef.h>

typedef struct gha_ctx *gha_ctx_t;
typedef void (*resuidal_cb_t)(FLOAT* resuidal, size_t size, void* user_ctx);

struct gha_info {
	FLOAT frequency;
	FLOAT phase;
	FLOAT magnitude;
};

gha_ctx_t gha_create_ctx(size_t size);
void gha_set_upsample(gha_ctx_t ctx, int enable);
void gha_set_max_loops(gha_ctx_t ctx, size_t max_loops);
void gha_set_max_magnitude(gha_ctx_t ctx, FLOAT magnitude);
void gha_free_ctx(gha_ctx_t ctx);

void gha_analyze_one(const FLOAT* pcm, struct gha_info* info, gha_ctx_t ctx);
void gha_extract_one(FLOAT* pcm, struct gha_info* info, gha_ctx_t ctx);
void gha_extract_many_simple(FLOAT* pcm, struct gha_info* info, size_t k, gha_ctx_t ctx);

int gha_adjust_info(const FLOAT* pcm, struct gha_info* info, size_t k, gha_ctx_t ctx, resuidal_cb_t cb, void* user_ctx, size_t size_limit);

const FLOAT* gha_get_analyzed(gha_ctx_t ctx);

#ifdef __cplusplus
}
#endif

#endif
