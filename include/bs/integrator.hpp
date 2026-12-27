#pragma once

#include "params.hpp"

#if defined(__x86_64__) || defined(_M_X64)
#include <emmintrin.h>
#endif
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#endif

// ================================================================
// RK4 + quadratic drag
// ================================================================
struct State
{
    Vec3 r;
    Vec3 v;
};

inline double sqrt_nonneg(double x)
{
#if defined(__x86_64__) || defined(_M_X64)
    const __m128d v = _mm_set_sd(x);
    return _mm_cvtsd_f64(_mm_sqrt_sd(v, v));
#else
    return std::sqrt(x);
#endif
}

inline void deriv(const State& s, double kDrag, double g, const Vec3& wind, State& ds)
{
    ds.r = s.v;

    if (kDrag != 0.0)
    {
        const Vec3 vRelAir = s.v - wind;
        const double speedSq = dot(vRelAir, vRelAir);
        if (speedSq > 1e-24)
        {
            const double c = kDrag * sqrt_nonneg(speedSq);
            ds.v = { -c * vRelAir.x, -c * vRelAir.y, -g - c * vRelAir.z };
            return;
        }
    }

    ds.v = { 0.0, 0.0, -g };
}

// Precomputed step constants for repeated fixed-dt RK4 integration with
// quadratic drag: du/dt = (0, 0, -g) - kDrag * |u| * u, u = v - wind.
struct Rk4DragStepConsts
{
    double h;
    double sixthH;
    double kDragHalfH;
    double halfHG;
    double hG;
    Vec3 hWind;
};

inline Rk4DragStepConsts make_rk4_drag_consts(double h, double kDrag, double g, const Vec3& wind)
{
    constexpr double INV6 = 1.0 / 6.0;
    const double halfH = 0.5 * h;
    return {
        h,
        h * INV6,
        halfH * kDrag,
        halfH * g,
        h * g,
        { h * wind.x, h * wind.y, h * wind.z }
    };
}

// Advances 2D air-frame horizontal distance S, horizontal airspeed uh,
// air-frame vertical position rz, and vertical airspeed uz by one RK4 step.
// Because gravity acts only along z, the horizontal air-velocity direction is
// invariant across stages and steps.
inline void rk4_step_drag_2d(
    double& S,
    double& uh,
    double& rz,
    double& uz,
    const Rk4DragStepConsts& c)
{
    constexpr double INV3 = 1.0 / 3.0;
    const double uxy2 = uh * uh;
    const double uz0 = uz;
    const double uzMinusHalfHG = uz0 - c.halfHG;
    const double uzMinusHG = uz0 - c.hG;

    // Stage 1
    const double d1 = c.kDragHalfH * sqrt_nonneg(uxy2 + uz0 * uz0);
    const double a2 = 1.0 - d1;
    const double z1 = d1 * uz0;
    const double u2z = uzMinusHalfHG - z1;

    // Stage 2
    const double d2 = c.kDragHalfH * sqrt_nonneg((a2 * a2) * uxy2 + u2z * u2z);
    const double p2 = d2 * a2;
    const double a3 = 1.0 - p2;
    const double z2 = d2 * u2z;
    const double u3z = uzMinusHalfHG - z2;

    // Stage 3
    const double d3 = c.kDragHalfH * sqrt_nonneg((a3 * a3) * uxy2 + u3z * u3z);
    const double p3 = d3 * a3;
    const double a4 = 1.0 - 2.0 * p3;
    const double z3 = d3 * u3z;
    const double u4z = uzMinusHG - 2.0 * z3;

    // Stage 4
    const double d4 = c.kDragHalfH * sqrt_nonneg((a4 * a4) * uxy2 + u4z * u4z);
    const double p4 = d4 * a4;
    const double z4 = d4 * u4z;

    const double rScale = c.sixthH * (1.0 + 2.0 * (a2 + a3) + a4);
    const double vScale = 1.0 - INV3 * (d1 + 2.0 * (p2 + p3) + p4);

    S += rScale * uh;
    uh *= vScale;
    rz += c.sixthH * (uz0 + 2.0 * (u2z + u3z) + u4z);
    uz = uzMinusHG - INV3 * (z1 + 2.0 * (z2 + z3) + z4);
}

inline void rk4_step_drag_u(Vec3& r, Vec3& u, const Rk4DragStepConsts& c)
{
    constexpr double INV3 = 1.0 / 3.0;

    const double ux = u.x;
    const double uy = u.y;
    const double uz = u.z;
    const double uxy2 = ux * ux + uy * uy;
    const double uzMinusHalfHG = uz - c.halfHG;
    const double uzMinusHG = uz - c.hG;

    // Stage 1
    const double d1 = c.kDragHalfH * sqrt_nonneg(uxy2 + uz * uz);
    const double a2 = 1.0 - d1;
    const double z1 = d1 * uz;
    const double u2z = uzMinusHalfHG - z1;

    // Stage 2
    const double d2 = c.kDragHalfH * sqrt_nonneg((a2 * a2) * uxy2 + u2z * u2z);
    const double p2 = d2 * a2;
    const double a3 = 1.0 - p2;
    const double z2 = d2 * u2z;
    const double u3z = uzMinusHalfHG - z2;

    // Stage 3
    const double d3 = c.kDragHalfH * sqrt_nonneg((a3 * a3) * uxy2 + u3z * u3z);
    const double p3 = d3 * a3;
    const double a4 = 1.0 - 2.0 * p3;
    const double z3 = d3 * u3z;
    const double u4z = uzMinusHG - 2.0 * z3;

    // Stage 4
    const double d4 = c.kDragHalfH * sqrt_nonneg((a4 * a4) * uxy2 + u4z * u4z);
    const double p4 = d4 * a4;
    const double z4 = d4 * u4z;

    const double rScale = c.sixthH * (1.0 + 2.0 * (a2 + a3) + a4);
    const double vScale = 1.0 - INV3 * (d1 + 2.0 * (p2 + p3) + p4);

    r.x += c.hWind.x + rScale * ux;
    r.y += c.hWind.y + rScale * uy;
    r.z += c.hWind.z + c.sixthH * (uz + 2.0 * (u2z + u3z) + u4z);

    u.x = vScale * ux;
    u.y = vScale * uy;
    u.z = uzMinusHG - INV3 * (z1 + 2.0 * (z2 + z3) + z4);
}

inline void rk4_step(State& s, double h, double kDrag, double g, const Vec3& wind)
{
    if (kDrag == 0.0)
    {
        const double hG = h * g;
        s.r.x += h * s.v.x;
        s.r.y += h * s.v.y;
        s.r.z += h * (s.v.z - 0.5 * hG);
        s.v.z -= hG;
        return;
    }

    Vec3 u = s.v - wind;
    const Rk4DragStepConsts c = make_rk4_drag_consts(h, kDrag, g, wind);
    rk4_step_drag_u(s.r, u, c);
    s.v = u + wind;
}
