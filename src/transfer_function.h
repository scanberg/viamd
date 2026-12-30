#pragma once

// The transfer function of a volume is mdlib's (md_transfer_function.h): a colour map over a range of values, and a curve through points
// for the opacity over the same range. Here with viamd's names, and as it starts out. Its editor is transfer_function_widget.h.

#include <core/md_transfer_function.h>

#define TRANSFER_FUNCTION_MAX_POINTS MD_TRANSFER_FUNCTION_MAX_POINTS

typedef md_transfer_function_point_t TransferFunctionPoint;

struct TransferFunction : md_transfer_function_t {
    TransferFunction() : md_transfer_function_t(md_transfer_function_default()) { colormap = (md_colormap_t)0; }
};

static inline float transfer_function_param(const TransferFunction& tf, float value) { return md_transfer_function_param(&tf, value); }
static inline float transfer_function_value(const TransferFunction& tf, float t)     { return md_transfer_function_value(&tf, t); }
static inline float transfer_function_curve(const TransferFunction& tf, float t)     { return md_transfer_function_curve(&tf, t); }

static inline int  transfer_function_insert(TransferFunction* tf, float t, float alpha)      { return md_transfer_function_insert(tf, t, alpha); }
static inline bool transfer_function_remove(TransferFunction* tf, int i)                     { return md_transfer_function_remove(tf, i); }
static inline void transfer_function_move(TransferFunction* tf, int i, float t, float alpha) { md_transfer_function_move(tf, i, t, alpha); }

static inline void transfer_function_set_range(TransferFunction* tf, float beg, float end) { md_transfer_function_set_range(tf, beg, end); }
static inline void transfer_function_ramp(TransferFunction* tf, float from)                { md_transfer_function_ramp(tf, from); }
static inline void transfer_function_ramp_magnitude(TransferFunction* tf, float from)      { md_transfer_function_ramp_magnitude(tf, from); }

static inline uint64_t transfer_function_hash(const TransferFunction& tf) { return md_transfer_function_hash(&tf); }
