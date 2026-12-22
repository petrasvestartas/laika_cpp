#pragma once

#include "curve_intersection.h"
#include "nurbssurface.h"
#include "surface_ray.h"
#include <memory>
#include <optional>
#include <string>
#include <unordered_map>
#include <unordered_set>

namespace laika_cpp::nurbs_memo {

// ═══════════════════════════════════════════════════════════════════════════
// Thread-local memoization scope
// ═══════════════════════════════════════════════════════════════════════════

/// Owned NURBS surface copy paired with its lazily recognized implicit form.
struct Recognised {
    NurbsSurface surface; // Bare owned copy of the NURBS surface.
    std::optional<surface_ray::Form> form; // Lazily constructed implicit ray form.
};

/// Polymorphic base for arbitrary memoized cell structures keyed by input bytes.
struct Kept {

    /// Virtual destructor for type-erased memoized entries.
    virtual ~Kept() = default;
};

/// RAII thread-local cache of certified intersection and recognition results.
struct Scope {
    static inline thread_local Scope* active = nullptr; // Innermost active scope on thread.
    std::unordered_map<std::string, curve_intersection::Result> curve_pairs; // Curve-curve results.
    std::unordered_set<std::string> matched; // Certified same-parameter curve-pcurve pairs.
    std::unordered_map<std::string, std::unordered_map<std::string, double>> spans; // Span bounds.
    std::unordered_map<std::string, std::unique_ptr<Recognised>> forms; // Recognized surface forms.
    std::unordered_map<std::string, std::shared_ptr<const Kept>> cells; // Cached surface cell data.
    size_t cell_count = 0; // Total cached cell entries across surfaces.
    size_t box_count = 0; // Total cells cached by their boxes alone.
    Scope* outer = active; // Enclosing scope restored on destruction.

    /// Push this memoization scope as active on the current thread.
    Scope() {
        active = this;
    }

    /// Restore enclosing memoization scope on the current thread.
    ~Scope() {
        active = outer;
    }

    Scope(const Scope&) = delete;
    Scope& operator=(const Scope&) = delete;
};

// ═══════════════════════════════════════════════════════════════════════════
// Binary key serialization
// ═══════════════════════════════════════════════════════════════════════════

/// Append count and raw bytes of count elements from values to key.
template <typename T>
void add(std::string& key, const T* values, size_t count) {
    key.append(reinterpret_cast<const char*>(&count), sizeof count);
    key.append(reinterpret_cast<const char*>(values), count * sizeof(T));
}

/// Append complete binary layout, knot vector, and control points of curve to key.
inline void add(std::string& key, const NurbsCurve& curve) {
    const int layout[] = {
        curve.m_dim,
        curve.m_is_rat,
        curve.m_order,
        curve.m_cv_count,
        curve.m_cv_stride
    };
    add(key, layout, std::size(layout));
    add(key, curve.m_nurbsknot.data(), curve.m_nurbsknot.size());
    add(key, curve.m_cv.data(), curve.m_cv.size());
}

/// Append complete binary layout, knot vectors, and control grid of surface to key.
inline void add(std::string& key, const NurbsSurface& surface) {
    const int layout[] = {
        surface.m_dim,
        surface.m_is_rat,
        surface.m_order[0],
        surface.m_order[1],
        surface.m_cv_count[0],
        surface.m_cv_count[1],
        surface.m_cv_stride[0],
        surface.m_cv_stride[1]
    };
    add(key, layout, std::size(layout));
    for (const std::vector<double>& knots : surface.m_nurbsknot)
        add(key, knots.data(), knots.size());

    add(key, surface.m_cv.data(), surface.m_cv.size());
}

/// Append active knot span and control points of curve around parameter inside.
inline void add_span(std::string& key, const NurbsCurve& curve, double inside) {
    const int first = nurbsknot::find_span(
        curve.order(),
        curve.cv_count(),
        curve.m_nurbsknot,
        inside
    );
    const int layout[] = {curve.m_dim, curve.m_is_rat, curve.m_order};
    add(key, layout, std::size(layout));
    add(key, &curve.m_nurbsknot[first], 2 * curve.degree());
    for (int i = 0; i < curve.order(); ++i)
        add(key, curve.cv(first + i), curve.cv_size());
}

/// Lookup or create memoized Recognised surface entry in the active thread scope.
inline Recognised* recognised(const NurbsSurface& surface, double tolerance) {
    if (!Scope::active)
        return nullptr;

    std::string key;
    add(key, surface);
    add(key, &tolerance, 1);
    std::unique_ptr<Recognised>& entry = Scope::active->forms[key];
    if (!entry)
        entry = std::make_unique<Recognised>(Recognised{surface.bare(), std::nullopt});

    return entry.get();
}

}
