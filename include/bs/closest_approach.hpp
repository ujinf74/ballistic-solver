#pragma once

#include "target.hpp"

// ================================================================
// Golden-section on [0, dt]
// ================================================================
template <class EvalF>
inline double golden_section_min(EvalF&& f, double dt, int maxIter, double tolAbs, double tolRel)
{
    // Golden ratio constants
    constexpr double INVPHI = 0.6180339887498948482;
    constexpr double INVPHI2 = 0.3819660112501051518;

    double a = 0.0;
    double b = dt;

    double x1 = a + INVPHI2 * (b - a);
    double x2 = a + INVPHI * (b - a);

    double f1 = f(x1);
    double f2 = f(x2);

    const double tolTau = std::max(tolAbs, tolRel * dt);

    for (int k = 0; k < maxIter; ++k)
    {
        if ((b - a) <= tolTau)
        {
            break;
        }

        if (f2 < f1)
        {
            a = x1;
            x1 = x2;
            f1 = f2;

            x2 = a + INVPHI * (b - a);
            f2 = f(x2);
        }
        else
        {
            b = x2;
            x2 = x1;
            f2 = f1;

            x1 = a + INVPHI2 * (b - a);
            f1 = f(x1);
        }
    }

    double bestX = (f1 <= f2 ? x1 : x2);
    double bestF = (f1 <= f2 ? f1 : f2);

    const double f0 = f(0.0);
    if (f0 < bestF) { bestX = 0.0; bestF = f0; }

    const double fdt = f(dt);
    if (fdt < bestF) { bestX = dt; }

    return bestX;
}

// ================================================================
// Find closest approach (projectile starts at origin)
// ================================================================
inline void find_closest_approach_acc(
    const Vec3& projVel0,
    const Vec3& relPos0,
    const Vec3& relVel,
    const Vec3& relAcc,
    double kDrag,
    const BallisticParams& P,
    Vec3& relMissAtStar,
    double& tStar);

inline void find_closest_approach(
    const Vec3& projVel0,
    const Vec3& relPos0,
    const Vec3& relVel,
    double kDrag,
    const BallisticParams& P,
    Vec3& relMissAtStar,
    double& tStar)
{
    const Vec3 zeroAcc = { 0.0, 0.0, 0.0 };
    find_closest_approach_acc(projVel0, relPos0, relVel, zeroAcc, kDrag, P, relMissAtStar, tStar);
}

// ================================================================
// Guarded parabolic + golden-section minimization on [0, dt]
// Reuses already-computed bracket endpoints (prev, curr) and returns
// the winning state + relative displacement without extra RK4 calls.
// ================================================================
inline bool refine_closest_approach_bracket(
    const State& prev,
    const State& curr,
    double tPrev,
    double dt,
    const Vec3& relPrev,
    const Vec3& relCurr,
    double qPrev,
    double qCurr,
    const Vec3& relPos0,
    const Vec3& relVel,
    const Vec3& relAcc,
    double kDrag,
    const BallisticParams& P,
    bool isLow,
    Vec3& relMissAtStar,
    double& tStar)
{
    constexpr double CGOLD = 0.3819660112501051518; // 1 - 1/phi

    const double f0 = dot(relPrev, relPrev);
    const double fdt = dot(relCurr, relCurr);

    double bestTau = 0.0;
    double bestF = f0;
    State bestSt = prev;
    Vec3 bestRel = relPrev;

    if (fdt < bestF)
    {
        bestTau = dt;
        bestF = fdt;
        bestSt = curr;
        bestRel = relCurr;
    }

    auto eval_at = [&](double tau, State& stOut, Vec3& relOut) -> double
    {
        stOut = prev;
        if (tau > 1e-15)
        {
            rk4_step(stOut, tau, kDrag, P.g, P.wind);
        }
        const double tOut = tPrev + tau;
        relOut = rel_vec_acc(stOut.r, relPos0, relVel, relAcc, tOut);
        return dot(relOut, relOut);
    };

    // Brent's 1D minimization on [0, dt], seeded with linear root of q(tau) = 0.
    double a = 0.0;
    double b = dt;
    const double tolTau = std::max(P.gsTolAbs, P.gsTolRel * dt);

    double x = 0.5 * dt;
    const double dq = qCurr - qPrev;
    if (dq > 1e-18)
    {
        x = std::clamp(dt * (-qPrev / dq), 0.05 * dt, 0.95 * dt);
    }

    State stX{};
    Vec3 relX{};
    double fx = eval_at(x, stX, relX);
    if (fx < bestF)
    {
        bestTau = x;
        bestF = fx;
        bestSt = stX;
        bestRel = relX;
    }

    // Initialize Brent's secondary points using the precomputed endpoints.
    double w = (f0 <= fdt) ? 0.0 : dt;
    double fw = (f0 <= fdt) ? f0 : fdt;
    double v = (f0 <= fdt) ? dt : 0.0;
    double fv = (f0 <= fdt) ? fdt : f0;
    if (fw < fx)
    {
        std::swap(x, w);
        std::swap(fx, fw);
    }

    double d = 0.0;
    double e = 0.0;

    for (int k = 0; k < P.gsMaxIter; ++k)
    {
        const double xm = 0.5 * (a + b);
        const double tol1 = 0.5 * tolTau;
        const double tol2 = 2.0 * tol1;

        if (std::fabs(x - xm) <= (tol2 - 0.5 * (b - a)))
        {
            break;
        }

        double u = 0.0;
        bool useGolden = true;

        if (std::fabs(e) > tol1)
        {
            const double r = (x - w) * (fx - fv);
            double q = (x - v) * (fx - fw);
            double p = (x - v) * q - (x - w) * r;
            q = 2.0 * (q - r);
            if (q > 0.0)
            {
                p = -p;
            }
            q = std::fabs(q);
            const double etemp = e;
            e = d;

            if (std::fabs(p) < std::fabs(0.5 * q * etemp) &&
                p > q * (a - x) &&
                p < q * (b - x))
            {
                d = p / q;
                u = x + d;
                if ((u - a) < tol2 || (b - u) < tol2)
                {
                    d = (x < xm) ? tol1 : -tol1;
                }
                useGolden = false;
            }
        }

        if (useGolden)
        {
            e = (x >= xm) ? (a - x) : (b - x);
            d = CGOLD * e;
        }

        u = (std::fabs(d) >= tol1) ? (x + d) : (x + ((d > 0.0) ? tol1 : -tol1));
        u = std::clamp(u, 0.0, dt);
        if (u == x)
        {
            break;
        }

        State stU{};
        Vec3 relU{};
        const double fu = eval_at(u, stU, relU);

        if (fu < bestF)
        {
            bestTau = u;
            bestF = fu;
            bestSt = stU;
            bestRel = relU;
        }

        if (fu <= fx)
        {
            if (u >= x) { a = x; } else { b = x; }
            v = w; fv = fw;
            w = x; fw = fx;
            x = u; fx = fu;
        }
        else
        {
            if (u < x) { a = u; } else { b = u; }
            if (fu <= fw || w == x)
            {
                v = w; fv = fw;
                w = u; fw = fu;
            }
            else if (fu <= fv || v == x || v == w)
            {
                v = u; fv = fu;
            }
        }
    }

    if (isLow || bestSt.v.z <= 0.0)
    {
        tStar = tPrev + bestTau;
        relMissAtStar = bestRel;
        return true;
    }
    return false;
}

// Air-frame horizontal rotation for a single drag trajectory.
// Because gravity acts only along z, horizontal air-relative velocity stays
// collinear with (dirX, dirY), reducing the RK4 state to 4 scalars (S, uh, rz, uz).
struct Drag2DFrame
{
    double dirX, dirY;
    double pPar0, pPerp0;
    double vPar, vPerp;
    double aPar, aPerp;
    double halfAPar, halfAPerp;
    Vec3 wRelVel;
    Vec3 halfRelAcc;
    double uh0;
    double uz0;
};

inline Drag2DFrame make_drag_2d_frame(
    const Vec3& projVel0,
    const Vec3& relPos0,
    const Vec3& relVel,
    const Vec3& relAcc,
    const Vec3& wind)
{
    Drag2DFrame f{};
    const Vec3 u0 = projVel0 - wind;
    f.uh0 = sqrt_nonneg(u0.x * u0.x + u0.y * u0.y);
    f.uz0 = u0.z;
    if (f.uh0 > 0.0)
    {
        const double invUh0 = 1.0 / f.uh0;
        f.dirX = u0.x * invUh0;
        f.dirY = u0.y * invUh0;
    }
    else
    {
        f.dirX = 1.0;
        f.dirY = 0.0;
    }

    f.wRelVel = relVel - wind;
    f.halfRelAcc = { 0.5 * relAcc.x, 0.5 * relAcc.y, 0.5 * relAcc.z };
    f.pPar0 = relPos0.x * f.dirX + relPos0.y * f.dirY;
    f.pPerp0 = -relPos0.x * f.dirY + relPos0.y * f.dirX;
    f.vPar = f.wRelVel.x * f.dirX + f.wRelVel.y * f.dirY;
    f.vPerp = -f.wRelVel.x * f.dirY + f.wRelVel.y * f.dirX;
    f.aPar = relAcc.x * f.dirX + relAcc.y * f.dirY;
    f.aPerp = -relAcc.x * f.dirY + relAcc.y * f.dirX;
    f.halfAPar = 0.5 * f.aPar;
    f.halfAPerp = 0.5 * f.aPerp;
    return f;
}

inline double eval_drag_2d_q(
    const Drag2DFrame& f,
    const Vec3& relPos0,
    const Vec3& relAcc,
    double S,
    double uh,
    double rz,
    double uz,
    double t)
{
    const double relPar = S - (f.pPar0 + t * (f.vPar + t * f.halfAPar));
    const double relVelPar = uh - (f.vPar + t * f.aPar);
    const double tgtPerp = f.pPerp0 + t * (f.vPerp + t * f.halfAPerp);
    const double tgtVelPerp = f.vPerp + t * f.aPerp;
    const double relZ = rz - (relPos0.z + t * (f.wRelVel.z + t * f.halfRelAcc.z));
    const double relVelZ = uz - (f.wRelVel.z + t * relAcc.z);
    return relPar * relVelPar + tgtPerp * tgtVelPerp + relZ * relVelZ;
}

inline void reconstruct_drag_2d_state(
    const Drag2DFrame& f,
    const Vec3& relPos0,
    const Vec3& wind,
    double S,
    double uh,
    double rz,
    double uz,
    double t,
    State& st,
    Vec3& rel)
{
    st.r = { t * wind.x + S * f.dirX, t * wind.y + S * f.dirY, t * wind.z + rz };
    st.v = { wind.x + uh * f.dirX, wind.y + uh * f.dirY, wind.z + uz };
    rel = {
        (S * f.dirX) - (relPos0.x + t * (f.wRelVel.x + t * f.halfRelAcc.x)),
        (S * f.dirY) - (relPos0.y + t * (f.wRelVel.y + t * f.halfRelAcc.y)),
        rz - (relPos0.z + t * (f.wRelVel.z + t * f.halfRelAcc.z))
    };
}

inline void find_closest_approach_acc(
    const Vec3& projVel0,
    const Vec3& relPos0,
    const Vec3& relVel,
    const Vec3& relAcc,
    double kDrag,
    const BallisticParams& P,
    Vec3& relMissAtStar,
    double& tStar)
{
    const bool isLow = (P.arcMode == ArcMode::Low);
    const double dt = P.dt;

    if (kDrag == 0.0)
    {
        Vec3 prevR = { 0.0, 0.0, 0.0 };
        Vec3 prevV = projVel0;
        double tPrev = 0.0;
        Vec3 relPrev = { -relPos0.x, -relPos0.y, -relPos0.z };
        double qPrev = dot(relPrev, prevV - relVel);

        const Vec3 halfRelAcc = { 0.5 * relAcc.x, 0.5 * relAcc.y, 0.5 * relAcc.z };
        const double dtG = dt * P.g;
        const double halfDtG = 0.5 * dtG;

        while (tPrev < P.tMax)
        {
            const Vec3 currR = {
                prevR.x + dt * prevV.x,
                prevR.y + dt * prevV.y,
                prevR.z + dt * (prevV.z - halfDtG)
            };
            const Vec3 currV = { prevV.x, prevV.y, prevV.z - dtG };
            const double tCurr = tPrev + dt;

            const Vec3 relCurr = {
                currR.x - (relPos0.x + tCurr * (relVel.x + tCurr * halfRelAcc.x)),
                currR.y - (relPos0.y + tCurr * (relVel.y + tCurr * halfRelAcc.y)),
                currR.z - (relPos0.z + tCurr * (relVel.z + tCurr * halfRelAcc.z))
            };
            const Vec3 relVelCurr = {
                currV.x - (relVel.x + tCurr * relAcc.x),
                currV.y - (relVel.y + tCurr * relAcc.y),
                currV.z - (relVel.z + tCurr * relAcc.z)
            };
            const double qCurr = dot(relCurr, relVelCurr);

            if ((isLow || currV.z <= 0.0) && (qPrev <= 0.0) && (qCurr >= 0.0))
            {
                const State prevSt{ prevR, prevV };
                const State currSt{ currR, currV };
                if (refine_closest_approach_bracket(
                        prevSt, currSt, tPrev, dt, relPrev, relCurr, qPrev, qCurr,
                        relPos0, relVel, relAcc, kDrag, P, isLow, relMissAtStar, tStar))
                {
                    return;
                }
            }

            prevR = currR;
            prevV = currV;
            relPrev = relCurr;
            tPrev = tCurr;
            qPrev = qCurr;
        }

        tStar = tPrev;
        relMissAtStar = relPrev;
        return;
    }

    const Rk4DragStepConsts stepConsts = make_rk4_drag_consts(dt, kDrag, P.g, P.wind);
    const Drag2DFrame f = make_drag_2d_frame(projVel0, relPos0, relVel, relAcc, P.wind);

    double S = 0.0;
    double uh = f.uh0;
    double rz = 0.0;
    double uz = f.uz0;
    double tPrev = 0.0;

    bool haveQPrev = isLow;
    double qPrev = isLow ? eval_drag_2d_q(f, relPos0, relAcc, S, uh, rz, uz, 0.0) : 0.0;
    const double uzAscentThresh = -P.wind.z;

    while (tPrev < P.tMax)
    {
        const double prevS = S;
        const double prevUh = uh;
        const double prevRz = rz;
        const double prevUz = uz;

        rk4_step_drag_2d(S, uh, rz, uz, stepConsts);
        const double tCurr = tPrev + dt;

        if (!isLow && uz > uzAscentThresh)
        {
            haveQPrev = false;
            tPrev = tCurr;
            continue;
        }

        if (!haveQPrev)
        {
            qPrev = eval_drag_2d_q(f, relPos0, relAcc, prevS, prevUh, prevRz, prevUz, tPrev);
            haveQPrev = true;
        }

        const double qCurr = eval_drag_2d_q(f, relPos0, relAcc, S, uh, rz, uz, tCurr);

        if ((qPrev <= 0.0) && (qCurr >= 0.0))
        {
            State prevSt{}, currSt{};
            Vec3 relPrev{}, relCurr{};
            reconstruct_drag_2d_state(f, relPos0, P.wind, prevS, prevUh, prevRz, prevUz, tPrev, prevSt, relPrev);
            reconstruct_drag_2d_state(f, relPos0, P.wind, S, uh, rz, uz, tCurr, currSt, relCurr);
            if (refine_closest_approach_bracket(
                    prevSt, currSt, tPrev, dt, relPrev, relCurr, qPrev, qCurr,
                    relPos0, relVel, relAcc, kDrag, P, isLow, relMissAtStar, tStar))
            {
                return;
            }
        }

        tPrev = tCurr;
        qPrev = qCurr;
    }

    tStar = tPrev;
    State endSt{};
    reconstruct_drag_2d_state(f, relPos0, P.wind, S, uh, rz, uz, tPrev, endSt, relMissAtStar);
}

// ================================================================
// 4-wide batched closest approach on a shared time grid (SoA)
// ================================================================
inline void rk4_step_drag_2d_batch4_scalar(
    double S[4], double uh[4], double rz[4], double uz[4],
    const Rk4DragStepConsts& c)
{
    for (int k = 0; k < 4; ++k)
    {
        rk4_step_drag_2d(S[k], uh[k], rz[k], uz[k], c);
    }
}

#if defined(__x86_64__) || defined(_M_X64)
inline void rk4_step_drag_2d_batch4_sse2(
    double S[4], double uh[4], double rz[4], double uz[4],
    const Rk4DragStepConsts& c)
{
    const __m128d vKh = _mm_set1_pd(c.kDragHalfH);
    const __m128d vHalfHG = _mm_set1_pd(c.halfHG);
    const __m128d vHG = _mm_set1_pd(c.hG);
    const __m128d vSixthH = _mm_set1_pd(c.sixthH);
    const __m128d vOne = _mm_set1_pd(1.0);
    const __m128d vTwo = _mm_set1_pd(2.0);
    const __m128d vInv3 = _mm_set1_pd(1.0 / 3.0);

    for (int base = 0; base < 4; base += 2)
    {
        const __m128d vS = _mm_loadu_pd(S + base);
        const __m128d vUh = _mm_loadu_pd(uh + base);
        const __m128d vRz = _mm_loadu_pd(rz + base);
        const __m128d vUz0 = _mm_loadu_pd(uz + base);

        const __m128d vUxy2 = _mm_mul_pd(vUh, vUh);
        const __m128d vUzMHalf = _mm_sub_pd(vUz0, vHalfHG);
        const __m128d vUzMFull = _mm_sub_pd(vUz0, vHG);

        const __m128d d1 = _mm_mul_pd(vKh, _mm_sqrt_pd(_mm_add_pd(vUxy2, _mm_mul_pd(vUz0, vUz0))));
        const __m128d a2 = _mm_sub_pd(vOne, d1);
        const __m128d z1 = _mm_mul_pd(d1, vUz0);
        const __m128d u2z = _mm_sub_pd(vUzMHalf, z1);

        const __m128d d2 = _mm_mul_pd(vKh, _mm_sqrt_pd(_mm_add_pd(_mm_mul_pd(_mm_mul_pd(a2, a2), vUxy2), _mm_mul_pd(u2z, u2z))));
        const __m128d p2 = _mm_mul_pd(d2, a2);
        const __m128d a3 = _mm_sub_pd(vOne, p2);
        const __m128d z2 = _mm_mul_pd(d2, u2z);
        const __m128d u3z = _mm_sub_pd(vUzMHalf, z2);

        const __m128d d3 = _mm_mul_pd(vKh, _mm_sqrt_pd(_mm_add_pd(_mm_mul_pd(_mm_mul_pd(a3, a3), vUxy2), _mm_mul_pd(u3z, u3z))));
        const __m128d p3 = _mm_mul_pd(d3, a3);
        const __m128d a4 = _mm_sub_pd(vOne, _mm_mul_pd(vTwo, p3));
        const __m128d z3 = _mm_mul_pd(d3, u3z);
        const __m128d u4z = _mm_sub_pd(vUzMFull, _mm_mul_pd(vTwo, z3));

        const __m128d d4 = _mm_mul_pd(vKh, _mm_sqrt_pd(_mm_add_pd(_mm_mul_pd(_mm_mul_pd(a4, a4), vUxy2), _mm_mul_pd(u4z, u4z))));
        const __m128d p4 = _mm_mul_pd(d4, a4);
        const __m128d z4 = _mm_mul_pd(d4, u4z);

        const __m128d rScale = _mm_mul_pd(vSixthH, _mm_add_pd(_mm_add_pd(vOne, _mm_mul_pd(vTwo, _mm_add_pd(a2, a3))), a4));
        const __m128d vScale = _mm_sub_pd(vOne, _mm_mul_pd(vInv3, _mm_add_pd(_mm_add_pd(d1, _mm_mul_pd(vTwo, _mm_add_pd(p2, p3))), p4)));

        _mm_storeu_pd(S + base, _mm_add_pd(vS, _mm_mul_pd(rScale, vUh)));
        _mm_storeu_pd(uh + base, _mm_mul_pd(vScale, vUh));
        _mm_storeu_pd(rz + base, _mm_add_pd(vRz, _mm_mul_pd(vSixthH, _mm_add_pd(_mm_add_pd(vUz0, _mm_mul_pd(vTwo, _mm_add_pd(u2z, u3z))), u4z))));
        _mm_storeu_pd(uz + base, _mm_sub_pd(vUzMFull, _mm_mul_pd(vInv3, _mm_add_pd(_mm_add_pd(z1, _mm_mul_pd(vTwo, _mm_add_pd(z2, z3))), z4))));
    }
}
#endif

template <class StepBatch4Fn>
inline void find_closest_approach_acc_batch4_drag_impl(
    const Vec3 projVel0[4],
    const Vec3& relPos0,
    const Vec3& relVel,
    const Vec3& relAcc,
    double kDrag,
    const BallisticParams& P,
    Vec3 relMissAtStar[4],
    double tStar[4],
    StepBatch4Fn&& stepBatch)
{
    alignas(32) double S[4] = { 0.0, 0.0, 0.0, 0.0 };
    alignas(32) double uh[4];
    alignas(32) double rz[4] = { 0.0, 0.0, 0.0, 0.0 };
    alignas(32) double uz[4];

    Drag2DFrame frames[4];
    double qPrev[4];
    bool haveQPrev[4];

    const bool isLow = (P.arcMode == ArcMode::Low);
    const double dt = P.dt;
    const Rk4DragStepConsts stepConsts = make_rk4_drag_consts(dt, kDrag, P.g, P.wind);
    const double uzAscentThresh = -P.wind.z;

    for (int k = 0; k < 4; ++k)
    {
        frames[k] = make_drag_2d_frame(projVel0[k], relPos0, relVel, relAcc, P.wind);
        uh[k] = frames[k].uh0;
        uz[k] = frames[k].uz0;
        haveQPrev[k] = isLow;
        qPrev[k] = isLow ? eval_drag_2d_q(frames[k], relPos0, relAcc, 0.0, uh[k], 0.0, uz[k], 0.0) : 0.0;
    }

    double tPrev = 0.0;
    unsigned activeMask = 0xFu;

    while (activeMask != 0u && tPrev < P.tMax)
    {
        double prevS[4], prevUh[4], prevRz[4], prevUz[4];
        for (int k = 0; k < 4; ++k)
        {
            prevS[k] = S[k]; prevUh[k] = uh[k];
            prevRz[k] = rz[k]; prevUz[k] = uz[k];
        }

        stepBatch(S, uh, rz, uz, stepConsts);
        const double tCurr = tPrev + dt;

        for (int k = 0; k < 4; ++k)
        {
            if ((activeMask & (1u << k)) == 0u)
            {
                continue;
            }
            if (!isLow && uz[k] > uzAscentThresh)
            {
                haveQPrev[k] = false;
                continue;
            }
            if (!haveQPrev[k])
            {
                qPrev[k] = eval_drag_2d_q(frames[k], relPos0, relAcc, prevS[k], prevUh[k], prevRz[k], prevUz[k], tPrev);
                haveQPrev[k] = true;
            }

            const double qCurr = eval_drag_2d_q(frames[k], relPos0, relAcc, S[k], uh[k], rz[k], uz[k], tCurr);
            if ((qPrev[k] <= 0.0) && (qCurr >= 0.0))
            {
                State prevSt{}, currSt{};
                Vec3 relPrev{}, relCurr{};
                reconstruct_drag_2d_state(frames[k], relPos0, P.wind, prevS[k], prevUh[k], prevRz[k], prevUz[k], tPrev, prevSt, relPrev);
                reconstruct_drag_2d_state(frames[k], relPos0, P.wind, S[k], uh[k], rz[k], uz[k], tCurr, currSt, relCurr);
                if (refine_closest_approach_bracket(
                        prevSt, currSt, tPrev, dt, relPrev, relCurr, qPrev[k], qCurr,
                        relPos0, relVel, relAcc, kDrag, P, isLow, relMissAtStar[k], tStar[k]))
                {
                    activeMask &= ~(1u << k);
                    continue;
                }
            }

            qPrev[k] = qCurr;
        }

        tPrev = tCurr;
    }

    if (activeMask != 0u)
    {
        for (int k = 0; k < 4; ++k)
        {
            if (activeMask & (1u << k))
            {
                tStar[k] = tPrev;
                State endSt{};
                reconstruct_drag_2d_state(frames[k], relPos0, P.wind, S[k], uh[k], rz[k], uz[k], tPrev, endSt, relMissAtStar[k]);
            }
        }
    }
}

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
__attribute__((target("avx2,fma")))
inline void find_closest_approach_acc_batch4_drag_avx2(
    const Vec3 projVel0[4],
    const Vec3& relPos0,
    const Vec3& relVel,
    const Vec3& relAcc,
    double kDrag,
    const BallisticParams& P,
    Vec3 relMissAtStar[4],
    double tStar[4])
{
    Drag2DFrame frames[4];
    alignas(32) double pPar0[4], pPerp0[4], vPar[4], vPerp[4], aPar[4], aPerp[4], halfAPar[4], halfAPerp[4];
    alignas(32) double uhInit[4], uzInit[4];

    const bool isLow = (P.arcMode == ArcMode::Low);
    const double dt = P.dt;
    const Vec3 wRelVel = relVel - P.wind;
    const Vec3 halfRelAcc = { 0.5 * relAcc.x, 0.5 * relAcc.y, 0.5 * relAcc.z };
    const Rk4DragStepConsts c = make_rk4_drag_consts(dt, kDrag, P.g, P.wind);

    for (int k = 0; k < 4; ++k)
    {
        frames[k] = make_drag_2d_frame(projVel0[k], relPos0, relVel, relAcc, P.wind);
        uhInit[k] = frames[k].uh0;
        uzInit[k] = frames[k].uz0;
        pPar0[k] = frames[k].pPar0;
        pPerp0[k] = frames[k].pPerp0;
        vPar[k] = frames[k].vPar;
        vPerp[k] = frames[k].vPerp;
        aPar[k] = frames[k].aPar;
        aPerp[k] = frames[k].aPerp;
        halfAPar[k] = frames[k].halfAPar;
        halfAPerp[k] = frames[k].halfAPerp;
    }

    const __m256d vKh = _mm256_set1_pd(c.kDragHalfH);
    const __m256d vHalfHG = _mm256_set1_pd(c.halfHG);
    const __m256d vHG = _mm256_set1_pd(c.hG);
    const __m256d vSixthH = _mm256_set1_pd(c.sixthH);
    const __m256d vOne = _mm256_set1_pd(1.0);
    const __m256d vTwo = _mm256_set1_pd(2.0);
    const __m256d vInv3 = _mm256_set1_pd(1.0 / 3.0);
    const __m256d vZero = _mm256_setzero_pd();
    const __m256d vUzThresh = _mm256_set1_pd(-P.wind.z);

    const __m256d vPPar0 = _mm256_load_pd(pPar0);
    const __m256d vPPerp0 = _mm256_load_pd(pPerp0);
    const __m256d vVPar = _mm256_load_pd(vPar);
    const __m256d vVPerp = _mm256_load_pd(vPerp);
    const __m256d vAPar = _mm256_load_pd(aPar);
    const __m256d vAPerp = _mm256_load_pd(aPerp);
    const __m256d vHalfAPar = _mm256_load_pd(halfAPar);
    const __m256d vHalfAPerp = _mm256_load_pd(halfAPerp);
    const __m256d vPZ0 = _mm256_set1_pd(relPos0.z);
    const __m256d vVZ = _mm256_set1_pd(wRelVel.z);
    const __m256d vAZ = _mm256_set1_pd(relAcc.z);
    const __m256d vHalfAZ = _mm256_set1_pd(halfRelAcc.z);

    __m256d vS = vZero;
    __m256d vUh = _mm256_load_pd(uhInit);
    __m256d vRz = vZero;
    __m256d vUz = _mm256_load_pd(uzInit);

    __m256d vQPrev = _mm256_fmadd_pd(
        _mm256_sub_pd(vZero, vPZ0), _mm256_sub_pd(vUz, vVZ),
        _mm256_fmadd_pd(vPPerp0, vVPerp, _mm256_mul_pd(_mm256_sub_pd(vZero, vPPar0), _mm256_sub_pd(vUh, vVPar))));

    double tPrev = 0.0;
    unsigned activeMask = 0xFu;

    while (activeMask != 0u && tPrev < P.tMax)
    {
        const __m256d vPrevS = vS;
        const __m256d vPrevUh = vUh;
        const __m256d vPrevRz = vRz;
        const __m256d vPrevUz = vUz;

        const __m256d vUxy2 = _mm256_mul_pd(vUh, vUh);
        const __m256d vUzMHalf = _mm256_sub_pd(vUz, vHalfHG);
        const __m256d vUzMFull = _mm256_sub_pd(vUz, vHG);

        // Stage 1
        const __m256d d1 = _mm256_mul_pd(vKh, _mm256_sqrt_pd(_mm256_fmadd_pd(vUz, vUz, vUxy2)));
        const __m256d a2 = _mm256_sub_pd(vOne, d1);
        const __m256d z1 = _mm256_mul_pd(d1, vUz);
        const __m256d u2z = _mm256_sub_pd(vUzMHalf, z1);

        // Stage 2
        const __m256d a2Sq = _mm256_mul_pd(a2, a2);
        const __m256d d2 = _mm256_mul_pd(vKh, _mm256_sqrt_pd(_mm256_fmadd_pd(a2Sq, vUxy2, _mm256_mul_pd(u2z, u2z))));
        const __m256d p2 = _mm256_mul_pd(d2, a2);
        const __m256d a3 = _mm256_sub_pd(vOne, p2);
        const __m256d z2 = _mm256_mul_pd(d2, u2z);
        const __m256d u3z = _mm256_sub_pd(vUzMHalf, z2);

        // Stage 3
        const __m256d a3Sq = _mm256_mul_pd(a3, a3);
        const __m256d d3 = _mm256_mul_pd(vKh, _mm256_sqrt_pd(_mm256_fmadd_pd(a3Sq, vUxy2, _mm256_mul_pd(u3z, u3z))));
        const __m256d p3 = _mm256_mul_pd(d3, a3);
        const __m256d a4 = _mm256_fnmadd_pd(vTwo, p3, vOne);
        const __m256d z3 = _mm256_mul_pd(d3, u3z);
        const __m256d u4z = _mm256_fnmadd_pd(vTwo, z3, vUzMFull);

        // Stage 4
        const __m256d a4Sq = _mm256_mul_pd(a4, a4);
        const __m256d d4 = _mm256_mul_pd(vKh, _mm256_sqrt_pd(_mm256_fmadd_pd(a4Sq, vUxy2, _mm256_mul_pd(u4z, u4z))));
        const __m256d p4 = _mm256_mul_pd(d4, a4);
        const __m256d z4 = _mm256_mul_pd(d4, u4z);

        const __m256d rSum = _mm256_add_pd(_mm256_fmadd_pd(vTwo, _mm256_add_pd(a2, a3), vOne), a4);
        const __m256d rScale = _mm256_mul_pd(vSixthH, rSum);
        const __m256d pSum = _mm256_add_pd(_mm256_fmadd_pd(vTwo, _mm256_add_pd(p2, p3), d1), p4);
        const __m256d vScale = _mm256_fnmadd_pd(vInv3, pSum, vOne);

        const __m256d rzSum = _mm256_add_pd(_mm256_fmadd_pd(vTwo, _mm256_add_pd(u2z, u3z), vUz), u4z);
        const __m256d zSum = _mm256_add_pd(_mm256_fmadd_pd(vTwo, _mm256_add_pd(z2, z3), z1), z4);

        vS = _mm256_fmadd_pd(rScale, vUh, vS);
        vUh = _mm256_mul_pd(vScale, vUh);
        vRz = _mm256_fmadd_pd(vSixthH, rzSum, vRz);
        vUz = _mm256_fnmadd_pd(vInv3, zSum, vUzMFull);

        const double tCurr = tPrev + dt;
        const __m256d vt = _mm256_set1_pd(tCurr);
        const __m256d relPar = _mm256_sub_pd(vS, _mm256_fmadd_pd(vt, _mm256_fmadd_pd(vt, vHalfAPar, vVPar), vPPar0));
        const __m256d relVelPar = _mm256_sub_pd(vUh, _mm256_fmadd_pd(vt, vAPar, vVPar));
        const __m256d tgtPerp = _mm256_fmadd_pd(vt, _mm256_fmadd_pd(vt, vHalfAPerp, vVPerp), vPPerp0);
        const __m256d tgtVelPerp = _mm256_fmadd_pd(vt, vAPerp, vVPerp);
        const __m256d relZ = _mm256_sub_pd(vRz, _mm256_fmadd_pd(vt, _mm256_fmadd_pd(vt, vHalfAZ, vVZ), vPZ0));
        const __m256d relVelZ = _mm256_sub_pd(vUz, _mm256_fmadd_pd(vt, vAZ, vVZ));
        const __m256d vQCurr = _mm256_fmadd_pd(relZ, relVelZ, _mm256_fmadd_pd(tgtPerp, tgtVelPerp, _mm256_mul_pd(relPar, relVelPar)));

        __m256d vHit = _mm256_and_pd(
            _mm256_cmp_pd(vQPrev, vZero, _CMP_LE_OQ),
            _mm256_cmp_pd(vQCurr, vZero, _CMP_GE_OQ));
        if (!isLow)
        {
            vHit = _mm256_and_pd(vHit, _mm256_cmp_pd(vUz, vUzThresh, _CMP_LE_OQ));
        }

        unsigned hitMask = static_cast<unsigned>(_mm256_movemask_pd(vHit)) & activeMask;
        if (hitMask != 0u)
        {
            alignas(32) double prevS[4], prevUh[4], prevRz[4], prevUz[4];
            alignas(32) double currS[4], currUh[4], currRz[4], currUz[4];
            alignas(32) double qPrevArr[4], qCurrArr[4];
            _mm256_store_pd(prevS, vPrevS); _mm256_store_pd(prevUh, vPrevUh);
            _mm256_store_pd(prevRz, vPrevRz); _mm256_store_pd(prevUz, vPrevUz);
            _mm256_store_pd(currS, vS); _mm256_store_pd(currUh, vUh);
            _mm256_store_pd(currRz, vRz); _mm256_store_pd(currUz, vUz);
            _mm256_store_pd(qPrevArr, vQPrev); _mm256_store_pd(qCurrArr, vQCurr);

            for (int k = 0; k < 4; ++k)
            {
                if ((hitMask & (1u << k)) == 0u)
                {
                    continue;
                }
                State prevSt{}, currSt{};
                Vec3 relPrev{}, relCurr{};
                reconstruct_drag_2d_state(frames[k], relPos0, P.wind, prevS[k], prevUh[k], prevRz[k], prevUz[k], tPrev, prevSt, relPrev);
                reconstruct_drag_2d_state(frames[k], relPos0, P.wind, currS[k], currUh[k], currRz[k], currUz[k], tCurr, currSt, relCurr);
                if (refine_closest_approach_bracket(
                        prevSt, currSt, tPrev, dt, relPrev, relCurr, qPrevArr[k], qCurrArr[k],
                        relPos0, relVel, relAcc, kDrag, P, isLow, relMissAtStar[k], tStar[k]))
                {
                    activeMask &= ~(1u << k);
                }
            }
        }

        vQPrev = vQCurr;
        tPrev = tCurr;
    }

    if (activeMask != 0u)
    {
        alignas(32) double endS[4], endUh[4], endRz[4], endUz[4];
        _mm256_store_pd(endS, vS); _mm256_store_pd(endUh, vUh);
        _mm256_store_pd(endRz, vRz); _mm256_store_pd(endUz, vUz);
        for (int k = 0; k < 4; ++k)
        {
            if (activeMask & (1u << k))
            {
                tStar[k] = tPrev;
                State endSt{};
                reconstruct_drag_2d_state(frames[k], relPos0, P.wind, endS[k], endUh[k], endRz[k], endUz[k], tPrev, endSt, relMissAtStar[k]);
            }
        }
    }
}
#endif

inline void find_closest_approach_acc_batch4(
    const Vec3 projVel0[4],
    const Vec3& relPos0,
    const Vec3& relVel,
    const Vec3& relAcc,
    double kDrag,
    const BallisticParams& P,
    Vec3 relMissAtStar[4],
    double tStar[4])
{
    if (kDrag == 0.0)
    {
        for (int k = 0; k < 4; ++k)
        {
            find_closest_approach_acc(projVel0[k], relPos0, relVel, relAcc, kDrag, P, relMissAtStar[k], tStar[k]);
        }
        return;
    }

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    static const bool hasAvx2Fma = __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
    if (hasAvx2Fma)
    {
        find_closest_approach_acc_batch4_drag_avx2(
            projVel0, relPos0, relVel, relAcc, kDrag, P, relMissAtStar, tStar);
        return;
    }
#endif

#if defined(__x86_64__) || defined(_M_X64)
    find_closest_approach_acc_batch4_drag_impl(
        projVel0, relPos0, relVel, relAcc, kDrag, P, relMissAtStar, tStar,
        rk4_step_drag_2d_batch4_sse2);
#else
    find_closest_approach_acc_batch4_drag_impl(
        projVel0, relPos0, relVel, relAcc, kDrag, P, relMissAtStar, tStar,
        rk4_step_drag_2d_batch4_scalar);
#endif
}
