#pragma once

#include <math.h>
#include <stdint.h>

#include <core/md_colormap.h>
#include <core/md_str.h>
#include <core/md_unit.h>
#include <md_gl_surface.h>

// COLOUR SCALES
//
// How scalar values become colours, wherever viamd colours by a value: the atoms of a representation
// by one of their attributes, an isosurface by a field. A scale is the colour map, the range it is
// spread over, how that range is chosen, and whether its legend is drawn over the view - the same
// controls and the same legend wherever it is used.
//
// A scale holds no values. What the values SPAN is measured by whoever has them (ColorScaleSpan),
// because what "the values" are differs from one use to the next: the atoms a representation shows,
// the samples of a field on the surface it colours.
//
// UNITS: the range is in the values' own unit, the unit the caller passes along with them. The
// controls and the legend show it in the display unit (display_units.h); nothing stored is converted.

// The maps are mdlib's (md_colormap.h), which colour what is drawn. They have the indices, the names and the colours of
// ImPlot's, which the controls and the plots draw (test_color_scale.cpp holds the two together).
#define COLOR_SCALE_COLORMAP_VIRIDIS          MD_COLORMAP_VIRIDIS
#define COLOR_SCALE_COLORMAP_PLASMA           MD_COLORMAP_PLASMA
#define COLOR_SCALE_COLORMAP_RDBU             MD_COLORMAP_RDBU      // red below zero, blue above, white between
#define COLOR_SCALE_FIRST_CONTINUOUS_COLORMAP MD_COLORMAP_VIRIDIS   // those before it are qualitative

struct ColorScale {
    int   colormap    = COLOR_SCALE_COLORMAP_PLASMA;
    float range_beg   = 0.0f;
    float range_end   = 1.0f;
    bool  symmetric   = false;  // a range centred on zero
    bool  auto_range  = true;   // the range follows the span of the values
    bool  show_legend = false;  // the colour map with its range and unit, drawn over the view
    bool  legend_horizontal = false;    // the legend's bar across the view rather than up it
};

// What mdlib takes: the map and the range
static inline md_color_scale_t color_scale_desc(const ColorScale& scale) {
    return {(md_colormap_t)scale.colormap, scale.range_beg, scale.range_end};
}

// A colour map as a workspace keeps it, by its name: an index changes when a map is added before it. NULL for an index
// that is no map.
static inline const char* color_scale_colormap_name(int colormap) {
    return (0 <= colormap && colormap < MD_COLORMAP_COUNT) ? md_colormap_name((md_colormap_t)colormap) : nullptr;
}
// The map of a name, -1 for none
static inline int color_scale_colormap_index(md_str_t name) { return (int)md_colormap_from_name(name); }

// What the values span. lo / hi are what an automatic range takes: the extremes, or a robust part of
// the spread where the extremes are not representative of it. min / max are the extremes.
struct ColorScaleSpan {
    bool  valid = false;
    float min = 0.0f;
    float max = 0.0f;
    float lo  = 0.0f;
    float hi  = 0.0f;
};

static inline ColorScaleSpan color_scale_span(float min, float max) {
    ColorScaleSpan span;
    span.valid = min <= max;
    span.min = span.lo = min;
    span.max = span.hi = max;
    return span;
}

// Whether a span straddles zero: the values of a charge or a potential, which read best on a
// symmetric range and a diverging colour map
static inline bool color_scale_span_signed(const ColorScaleSpan& span) {
    return span.valid && span.min < 0.0f && span.max > 0.0f;
}

// The range an automatic scale takes from the span. Leaves a manual scale, or an empty span, alone.
static inline void color_scale_update_range(ColorScale* scale, const ColorScaleSpan& span) {
    if (!scale || !scale->auto_range || !span.valid) return;
    md_color_scale_t desc = color_scale_desc(*scale);
    md_color_scale_set_range(&desc, span.lo, span.hi, scale->symmetric);
    scale->range_beg = desc.beg;
    scale->range_end = desc.end;
}

// Where a value falls on the scale: 0 at range_beg, 1 at range_end, clamped to [0, 1]. A range may
// run backwards, which reverses the colour map; a range of no extent puts every value at its middle.
static inline float color_scale_param(const ColorScale& scale, float value) {
    const md_color_scale_t desc = color_scale_desc(scale);
    return md_color_scale_param(&desc, value);
}

// The colour of a value, as packed RGBA (ImU32). NAN, which is no value, is grey.
static inline uint32_t color_scale_color_u32(const ColorScale& scale, float value) {
    const md_color_scale_t desc = color_scale_desc(scale);
    return md_color_scale_color(&desc, value);
}

// ISOLINES of a scale: the values at which the surfaces it colours by a field draw lines (md_gl_isolines_t). Kept
// beside a scale by those who colour surfaces, not in it: the atoms a scale colours have no lines.
//
// The persistent lines are in the values' own unit and absolute - a threshold is a property of the field, not of
// the range the map happens to span, which follows the surface when it is automatic. The transient line is the
// value under the cursor of the legend, set while the legend is hovered (color_scale_draw_legend).
struct ColorScaleIsolines {
    bool  show  = true;                     // the persistent lines
    int   count = 0;
    float values[MD_GL_ISOLINES_MAX] = {};
    float width = 1.5f;                     // of a line, in points

    // Per frame, from the legend
    bool  hover = false;
    float hover_value = 0.0f;
    int   drag = -1;                        // the line being dragged on the legend, -1 for none
};

// Adds a line, kept in order of value; returns its index, -1 when there is no room for another
int  color_scale_isolines_add(ColorScaleIsolines* lines, float value);
void color_scale_isolines_remove(ColorScaleIsolines* lines, int idx);

// What a renderer takes (md_gl_isolines_t): the lines, when shown, and the transient one, at a width in pixels of
// the render target, 'px_per_point' of them to a point
md_gl_isolines_t color_scale_isoline_desc(const ColorScaleIsolines& lines, float px_per_point);

// The controls of the lines, as rows of a property grid: shown and their width, and their values in the display
// unit. Returns true when a line changed.
bool color_scale_draw_isoline_controls(ColorScaleIsolines* lines, const ColorScale& scale, md_unit_t unit);

// The controls, as rows of a property grid (property_grid.h): colour map, legend, the range and whether it follows
// the values, symmetric, and what the values span. 'unit' is the values' own. 'span_label' says what the span is
// of ("on surface"), 'span_tooltip' how it was measured. Returns true when the scale changed.
bool color_scale_draw_controls(ColorScale* scale, const ColorScaleSpan& span, md_unit_t unit, const char* span_label, const char* span_tooltip);

// The legend: the colour map over its range with values, headed by 'label' and the unit, in a window
// without decoration over the view, its bar vertical or horizontal (legend_horizontal). Like the coordinate
// widget it takes no input unless Alt is held, and can then be moved and resized; where it was is kept in the
// .ini under 'id', for each layout. A right click on its heading (or, with Alt, anywhere on it) opens a menu
// of the layout. 'owner' names it in its title bar, which shows while Alt is held. 'slot' is its place among
// the legends drawn, which decides where it starts out.
//
// With 'lines' the scale also shows and edits isolines: it takes the mouse while the cursor is over the colour
// bar and its values (and passes it to the view everywhere else, as without them). The value under the cursor is
// the transient line; a click adds a line there and dragging moves it, a line's marker is dragged to move it,
// and a right click edits or removes the line at the cursor (and lays the legend out).
void color_scale_draw_legend(ColorScale* scale, md_unit_t unit, const char* label, const char* owner, int id, int slot, ColorScaleIsolines* lines = nullptr);
