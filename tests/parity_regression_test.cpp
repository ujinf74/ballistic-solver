// Parity and regression test for RK4 integration, closest-approach refinement,
// batched finite-difference Jacobians, wrap_pi, and full launch-angle solvers.
//
// Uses explicit CHECK macros so Release builds (-DNDEBUG) always execute checks.

#include <cmath>
#include <cstdio>
#include <vector>

#include "ballistic_solver_core.hpp"
#include "bs/solve_coord_lead.hpp"

namespace {

int g_failures = 0;

void check(bool ok, const char* expr, int line)
{
    if (!ok)
    {
        std::fprintf(stderr, "FAIL (line %d): %s\n", line, expr);
        ++g_failures;
    }
}

#define CHECK(expr) check((expr), #expr, __LINE__)

// Independent textbook 4-stage RK4 reference (matches pre-optimization math).
void ref_deriv(const State& s, double kDrag, double g, const Vec3& wind, State& ds)
{
    ds.r = s.v;
    Vec3 a = { 0.0, 0.0, -g };
    const Vec3 vRelAir = s.v - wind;
    const double speed = norm(vRelAir);
    if (speed > 1e-12 && kDrag != 0.0)
    {
        a = a - (kDrag * speed) * vRelAir;
    }
    ds.v = a;
}

void ref_rk4_step(State& s, double h, double kDrag, double g, const Vec3& wind)
{
    State k1{}, k2{}, k3{}, k4{}, tmp{};
    ref_deriv(s, kDrag, g, wind, k1);

    tmp = s;
    tmp.r += (0.5 * h) * k1.r;
    tmp.v += (0.5 * h) * k1.v;
    ref_deriv(tmp, kDrag, g, wind, k2);

    tmp = s;
    tmp.r += (0.5 * h) * k2.r;
    tmp.v += (0.5 * h) * k2.v;
    ref_deriv(tmp, kDrag, g, wind, k3);

    tmp = s;
    tmp.r += h * k3.r;
    tmp.v += h * k3.v;
    ref_deriv(tmp, kDrag, g, wind, k4);

    s.r += (h / 6.0) * (k1.r + 2.0 * k2.r + 2.0 * k3.r + k4.r);
    s.v += (h / 6.0) * (k1.v + 2.0 * k2.v + 2.0 * k3.v + k4.v);
}

void ref_find_closest_approach_acc(
    const Vec3& projVel0,
    const Vec3& relPos0,
    const Vec3& relVel,
    const Vec3& relAcc,
    double kDrag,
    const BallisticParams& P,
    Vec3& relMissAtStar,
    double& tStar)
{
    State prev{};
    prev.r = { 0.0, 0.0, 0.0 };
    prev.v = projVel0;

    double tPrev = 0.0;
    const Vec3 rel0 = rel_vec_acc(prev.r, relPos0, relVel, relAcc, 0.0);
    double qPrev = dot(rel0, prev.v - relVel);
    const bool isLow = (P.arcMode == ArcMode::Low);

    while (tPrev < P.tMax)
    {
        State curr = prev;
        ref_rk4_step(curr, P.dt, kDrag, P.g, P.wind);
        const double tCurr = tPrev + P.dt;
        const Vec3 relCurr = rel_vec_acc(curr.r, relPos0, relVel, relAcc, tCurr);
        const Vec3 relVelCurr = curr.v - (relVel + tCurr * relAcc);
        const double qCurr = dot(relCurr, relVelCurr);

        if ((isLow || curr.v.z <= 0.0) && (qPrev <= 0.0) && (qCurr >= 0.0))
        {
            auto eval_rel2 = [&](double tau) -> double
            {
                State st = prev;
                if (tau > 1e-15)
                {
                    ref_rk4_step(st, tau, kDrag, P.g, P.wind);
                }
                const Vec3 rel = rel_vec_acc(st.r, relPos0, relVel, relAcc, tPrev + tau);
                return dot(rel, rel);
            };
            const double tauStar = golden_section_min(eval_rel2, P.dt, 60, 1e-12, 1e-12);
            tStar = tPrev + tauStar;
            State stStar = prev;
            if (tauStar > 1e-15)
            {
                ref_rk4_step(stStar, tauStar, kDrag, P.g, P.wind);
            }
            if (isLow || stStar.v.z <= 0.0)
            {
                relMissAtStar = rel_vec_acc(stStar.r, relPos0, relVel, relAcc, tStar);
                return;
            }
        }

        prev = curr;
        tPrev = tCurr;
        qPrev = qCurr;
    }

    tStar = tPrev;
    relMissAtStar = rel_vec_acc(prev.r, relPos0, relVel, relAcc, tStar);
}

// Simulate projectile with the independent reference RK4 up to tStar and return miss.
double ref_verify_miss(
    double theta,
    double phi,
    double v0,
    double kDrag,
    const Vec3& relPos0,
    const Vec3& relVel,
    const Vec3& relAcc,
    const BallisticParams& P,
    double tStar)
{
    State s{};
    s.r = { 0.0, 0.0, 0.0 };
    s.v = v0 * angles_to_dir(theta, phi);

    double t = 0.0;
    while (t + P.dt <= tStar)
    {
        ref_rk4_step(s, P.dt, kDrag, P.g, P.wind);
        t += P.dt;
    }
    const double rem = tStar - t;
    if (rem > 1e-15)
    {
        ref_rk4_step(s, rem, kDrag, P.g, P.wind);
    }
    return norm(rel_vec_acc(s.r, relPos0, relVel, relAcc, tStar));
}

double ref_wrap_pi(double a)
{
    a = std::fmod(a + M_PI, 2.0 * M_PI);
    if (a < 0.0)
    {
        a += 2.0 * M_PI;
    }
    return a - M_PI;
}

void test_wrap_pi_parity()
{
    const double vals[] = {
        0.0, -0.0, 1.0, -1.0,
        M_PI, -M_PI, M_PI - 1e-12, M_PI + 1e-12, -M_PI - 1e-12, -M_PI + 1e-12,
        2.0 * M_PI, -2.0 * M_PI,
        3.0 * M_PI, -3.0 * M_PI, 3.0 * M_PI - 1e-12, 3.0 * M_PI + 1e-12,
        -3.0 * M_PI - 1e-12, -3.0 * M_PI + 1e-12,
        100.0 * M_PI + 0.37, -100.0 * M_PI - 0.81
    };

    for (double v : vals)
    {
        const double got = wrap_pi(v);
        const double exp = ref_wrap_pi(v);
        CHECK(std::isfinite(got));
        CHECK(got >= -M_PI && got <= M_PI);
        CHECK(std::fabs(got - exp) <= 1e-14);
    }

    CHECK(std::isnan(wrap_pi(std::numeric_limits<double>::quiet_NaN())));
}

void test_rk4_step_parity()
{
    struct Rk4Case {
        Vec3 v0;
        Vec3 wind;
        double kDrag;
        double g;
        double dt;
        int steps;
    };

    const Rk4Case cases[] = {
        { { 90.0, 20.0, 35.0 }, { 0.0, 0.0, 0.0 }, 0.0, 9.80665, 0.01, 400 },
        { { 120.0, -40.0, 60.0 }, { 5.0, -3.0, 1.0 }, 0.002, 9.80665, 0.01, 500 },
        { { 450.0, 120.0, 90.0 }, { -12.0, 8.0, -2.0 }, 0.0008, 9.80665, 0.005, 600 },
        { { 5.0, -3.0, 80.0 }, { 5.0, -3.0, 0.0 }, 0.005, 9.80665, 0.01, 300 }, // vertical in air frame (uh0 == 0)
        { { 0.0, 0.0, 0.0 }, { 0.0, 0.0, 0.0 }, 0.004, 9.80665, 0.01, 200 },   // zero initial velocity
        { { 60.0, 15.0, 10.0 }, { 10.0, 2.0, -1.5 }, 0.015, 9.80665, 0.02, 250 }
    };

    for (const auto& c : cases)
    {
        State sRef{ { 0.0, 0.0, 0.0 }, c.v0 };
        State sOpt = sRef;

        // Also verify rk4_step_drag_2d for kDrag != 0
        const Rk4DragStepConsts sc = make_rk4_drag_consts(c.dt, c.kDrag, c.g, c.wind);
        const Vec3 u0 = c.v0 - c.wind;
        double uh = std::sqrt(u0.x * u0.x + u0.y * u0.y);
        const double dirX = (uh > 0.0) ? (u0.x / uh) : 1.0;
        const double dirY = (uh > 0.0) ? (u0.y / uh) : 0.0;
        double S = 0.0;
        double rz = 0.0;
        double uz = u0.z;
        double t = 0.0;

        for (int i = 0; i < c.steps; ++i)
        {
            ref_rk4_step(sRef, c.dt, c.kDrag, c.g, c.wind);
            rk4_step(sOpt, c.dt, c.kDrag, c.g, c.wind);
            if (c.kDrag != 0.0)
            {
                rk4_step_drag_2d(S, uh, rz, uz, sc);
            }
            t += c.dt;
        }

        const double posScale = 1.0 + norm(sRef.r);
        const double velScale = 1.0 + norm(sRef.v);
        CHECK(norm(sOpt.r - sRef.r) <= 1e-12 * posScale);
        CHECK(norm(sOpt.v - sRef.v) <= 1e-12 * velScale);

        if (c.kDrag != 0.0)
        {
            const Vec3 r2d = { t * c.wind.x + S * dirX, t * c.wind.y + S * dirY, t * c.wind.z + rz };
            const Vec3 v2d = { c.wind.x + uh * dirX, c.wind.y + uh * dirY, c.wind.z + uz };
            CHECK(norm(r2d - sRef.r) <= 1e-12 * posScale);
            CHECK(norm(v2d - sRef.v) <= 1e-12 * velScale);
        }
    }
}

void test_closest_approach_and_batch4_parity()
{
    struct CaCase {
        Vec3 relPos0, relVel, relAcc, wind;
        double v0, kDrag, theta, phi;
        ArcMode arc;
    };

    const CaCase cases[] = {
        { { 120, 30, 5 }, { 2, -1, 0 }, { 0, 0, 0 }, { 0, 0, 0 }, 90, 0.002, 0.13, 0.22, ArcMode::Low },
        { { 350, -120, 20 }, { -12, 8, -1 }, { 0.2, -0.3, 0 }, { 5, -3, 0.5 }, 150, 0.0015, 0.15, -0.30, ArcMode::Low },
        { { 200, 80, 10 }, { -5, 4, 0 }, { 0, 0.2, 0 }, { 2, 3, 0 }, 110, 0.0012, 1.40, 1.00, ArcMode::High },
        { { 500, 200, 30 }, { -15, 10, -2 }, { 0.3, -0.2, 0 }, { 0, 0, 0 }, 180, 0.0, 0.125, 0.46, ArcMode::Low },
        { { 2.0, 1.0, 40.0 }, { 0, 0, 0 }, { 0, 0, 0 }, { 0, 0, 0 }, 60, 0.003, M_PI * 0.5, 0.0, ArcMode::High }, // vertical launch
        { { 9000, 0, 0 }, { 0, 0, 0 }, { 0, 0, 0 }, { -3, 2, 0 }, 50, 0.002, 0.4, 0.0, ArcMode::Low } // unreachable -> hits tMax
    };

    BallisticParams P = make_params_preset(ParamPreset::Precise);
    P.tMax = 25.0;

    for (const auto& c : cases)
    {
        P.arcMode = c.arc;
        P.wind = c.wind;

        const Vec3 v0vec = c.v0 * angles_to_dir(c.theta, c.phi);
        Vec3 refMiss{}, optMiss{};
        double refT = 0.0, optT = 0.0;

        ref_find_closest_approach_acc(v0vec, c.relPos0, c.relVel, c.relAcc, c.kDrag, P, refMiss, refT);
        find_closest_approach_acc(v0vec, c.relPos0, c.relVel, c.relAcc, c.kDrag, P, optMiss, optT);

        // Scalar miss distance matches to near machine precision; time localization
        // on a flat ||rel||^2 minimum scales with sqrt(eps) * miss.
        const double refNorm = norm(refMiss);
        CHECK(std::fabs(norm(optMiss) - refNorm) <= 1e-10 * (1.0 + refNorm));
        CHECK(std::fabs(optT - refT) <= 1e-5 * (1.0 + 1e-2 * refNorm));
        CHECK(norm(optMiss - refMiss) <= 1e-4 * (1.0 + refNorm));

        // Verify batch4 against scalar on 4 slightly perturbed angles (FD stencil).
        const double h = 1e-4;
        const Vec3 v0s[4] = {
            c.v0 * angles_to_dir(std::clamp(c.theta + h, P.thetaMin, P.thetaMax), c.phi),
            c.v0 * angles_to_dir(std::clamp(c.theta - h, P.thetaMin, P.thetaMax), c.phi),
            c.v0 * angles_to_dir(c.theta, wrap_pi(c.phi + h)),
            c.v0 * angles_to_dir(c.theta, wrap_pi(c.phi - h))
        };
        Vec3 b4Miss[4];
        double b4T[4];
        find_closest_approach_acc_batch4(v0s, c.relPos0, c.relVel, c.relAcc, c.kDrag, P, b4Miss, b4T);

        // Also exercise portable scalar and SSE2 batch4 paths directly when kDrag != 0.
        Vec3 b4ScalarMiss[4];
        double b4ScalarT[4];
        if (c.kDrag != 0.0)
        {
            find_closest_approach_acc_batch4_drag_impl(
                v0s, c.relPos0, c.relVel, c.relAcc, c.kDrag, P, b4ScalarMiss, b4ScalarT,
                rk4_step_drag_2d_batch4_scalar);
        }
#if defined(__x86_64__) || defined(_M_X64)
        Vec3 b4Sse2Miss[4];
        double b4Sse2T[4];
        if (c.kDrag != 0.0)
        {
            find_closest_approach_acc_batch4_drag_impl(
                v0s, c.relPos0, c.relVel, c.relAcc, c.kDrag, P, b4Sse2Miss, b4Sse2T,
                rk4_step_drag_2d_batch4_sse2);
        }
#endif

        for (int k = 0; k < 4; ++k)
        {
            Vec3 sMiss{};
            double sT = 0.0;
            find_closest_approach_acc(v0s[k], c.relPos0, c.relVel, c.relAcc, c.kDrag, P, sMiss, sT);
            const double sNorm = norm(sMiss);
            CHECK(std::fabs(norm(b4Miss[k]) - sNorm) <= 1e-11 * (1.0 + sNorm));
            CHECK(std::fabs(b4T[k] - sT) <= 1e-7 * (1.0 + 1e-2 * sNorm));
            CHECK(norm(b4Miss[k] - sMiss) <= 1e-5 * (1.0 + sNorm));
            if (c.kDrag != 0.0)
            {
                CHECK(std::fabs(norm(b4ScalarMiss[k]) - sNorm) <= 1e-12 * (1.0 + sNorm));
                CHECK(std::fabs(b4ScalarT[k] - sT) <= 1e-10 * (1.0 + 1e-2 * sNorm));
#if defined(__x86_64__) || defined(_M_X64)
                CHECK(std::fabs(norm(b4Sse2Miss[k]) - sNorm) <= 1e-12 * (1.0 + sNorm));
                CHECK(std::fabs(b4Sse2T[k] - sT) <= 1e-10 * (1.0 + 1e-2 * sNorm));
#endif
            }
        }
    }
}

void test_jacobian_fd_parity()
{
    BallisticParams P = make_params_preset(ParamPreset::Precise);
    P.wind = { 4.0, -2.5, 0.3 };
    const Vec3 relPos0 = { 280.0, -90.0, 15.0 };
    const Vec3 relVel = { -8.0, 5.0, -0.5 };
    const Vec3 relAcc = { 0.15, -0.2, 0.05 };
    const double v0 = 140.0;
    const double kDrag = 0.0018;
    const double th = 0.22;
    const double ph = -0.31;

    double Fbase[2];
    double miss = 0.0, tStar = 0.0;
    Vec3 relMiss{};
    CHECK(compute_angle_residual_acc(th, ph, relPos0, relVel, relAcc, v0, kDrag, P, Fbase, miss, relMiss, tStar));

    double Jopt[2][2];
    CHECK(jacobian_angles_fd(th, ph, Fbase, relPos0, relVel, relAcc, v0, kDrag, P, Jopt));

    // Independent scalar FD reference using ref_find_closest_approach_acc.
    auto ref_res = [&](double aTh, double aPh, double F[2]) -> bool
    {
        Vec3 rm{};
        double ts = 0.0;
        ref_find_closest_approach_acc(v0 * angles_to_dir(aTh, aPh), relPos0, relVel, relAcc, kDrag, P, rm, ts);
        const Vec3 aim = target_pos_acc(relPos0, relVel, relAcc, ts);
        return compute_auxiliary_delta(aim, rm, P.beta, v0, P, F[0], F[1]);
    };

    const double hth = fd_angle_step(th, P);
    const double hph = fd_angle_step(ph, P);
    double Ftp[2], Ftm[2], Fpp[2], Fpm[2];
    CHECK(ref_res(th + hth, ph, Ftp));
    CHECK(ref_res(th - hth, ph, Ftm));
    CHECK(ref_res(th, wrap_pi(ph + hph), Fpp));
    CHECK(ref_res(th, wrap_pi(ph - hph), Fpm));

    const double Jref[2][2] = {
        { (Ftp[0] - Ftm[0]) / (2.0 * hth), (Fpp[0] - Fpm[0]) / (2.0 * hph) },
        { wrap_pi(Ftp[1] - Ftm[1]) / (2.0 * hth), wrap_pi(Fpp[1] - Fpm[1]) / (2.0 * hph) }
    };

    for (int r = 0; r < 2; ++r)
    {
        for (int c = 0; c < 2; ++c)
        {
            CHECK(std::fabs(Jopt[r][c] - Jref[r][c]) <= 1e-5 * (1.0 + std::fabs(Jref[r][c])));
        }
    }
}

void test_solver_scenarios_and_parity()
{
    struct Scenario {
        const char* name;
        Vec3 relPos0, relVel, relAcc, wind;
        double v0, kDrag;
        ArcMode arc;
        ParamPreset preset;
        double dtOverride;
    };

    const Scenario scenarios[] = {
        { "short_balanced", { 120, 30, 5 }, { 2, -1, 0 }, { 0, 0, 0 }, { 0, 0, 0 }, 90, 0.002, ArcMode::Low, ParamPreset::Balanced, 0.0 },
        { "med_wind_accel", { 350, -120, 20 }, { -12, 8, -1 }, { 0.2, -0.3, 0 }, { 5, -3, 0.5 }, 150, 0.0015, ArcMode::Low, ParamPreset::Balanced, 0.0 },
        { "long_precise", { 1200, 300, 40 }, { -25, 15, 2 }, { 0.5, -0.4, 0.1 }, { -4, 6, 0 }, 450, 0.0008, ArcMode::Low, ParamPreset::Precise, 0.0 },
        { "high_arc_wind", { 200, 80, 10 }, { -5, 4, 0 }, { 0, 0.2, 0 }, { 2, 3, 0 }, 110, 0.0012, ArcMode::High, ParamPreset::Balanced, 0.0 },
        { "high_arc_precise", { 400, -150, -15 }, { 6, -7, 0.5 }, { 0, 0, 0 }, { 0, 0, 0 }, 140, 0.001, ArcMode::High, ParamPreset::Precise, 0.0 },
        { "vacuum_moving", { 500, 200, 30 }, { -15, 10, -2 }, { 0.3, -0.2, 0 }, { 0, 0, 0 }, 180, 0.0, ArcMode::Low, ParamPreset::Precise, 0.0 },
        { "fast_inbound", { 1500, 120, 12 }, { -280, -20, 0 }, { 0, -15, 0 }, { 0, 0, 0 }, 1050, 0.001154, ArcMode::Low, ParamPreset::Precise, 0.004 },
        { "pi_seam_pos", { -180, 0.05, 8 }, { -4, -0.5, 0 }, { 0, 0, 0 }, { 2, -1, 0 }, 110, 0.002, ArcMode::Low, ParamPreset::Precise, 0.0 },
        { "pi_seam_neg", { -180, -0.05, 8 }, { -4, 0.5, 0 }, { 0, 0, 0 }, { 2, 1, 0 }, 110, 0.002, ArcMode::Low, ParamPreset::Precise, 0.0 },
        { "downward_shot", { 160, 40, -60 }, { 5, -3, -1 }, { 0, 0, 0 }, { -3, 4, 0 }, 120, 0.0015, ArcMode::Low, ParamPreset::Precise, 0.0 },
        { "fast_preset_wind", { 250, -90, -10 }, { 10, 12, 0 }, { 0, 0, 0 }, { 12, -8, 1 }, 130, 0.0025, ArcMode::Low, ParamPreset::Fast, 0.0 },
        { "high_hard_wind", { 320, 110, 35 }, { -10, -6, 1 }, { 0.1, 0.1, 0 }, { -8, 5, 0 }, 125, 0.003, ArcMode::High, ParamPreset::Balanced, 0.0 }
    };

    for (const auto& sc : scenarios)
    {
        BallisticParams P = make_params_preset(sc.preset);
        P.arcMode = sc.arc;
        P.wind = sc.wind;
        if (sc.dtOverride > 0.0)
        {
            P.dt = sc.dtOverride;
        }

        const SolverResult rc = solve_launch_angles_coord_lead(sc.relPos0, sc.relVel, sc.v0, sc.kDrag, P, sc.relAcc);
        const SolverResult ra = solve_launch_angles(sc.relPos0, sc.relVel, sc.v0, sc.kDrag, P, sc.relAcc);

        CHECK(rc.success);
        CHECK(ra.success);
        CHECK(rc.miss <= P.tolMiss);
        CHECK(ra.miss <= P.tolMiss);

        // Verify both solver outputs against the independent reference RK4 integrator.
        const double refMissC = ref_verify_miss(rc.theta, rc.phi, sc.v0, sc.kDrag, sc.relPos0, sc.relVel, sc.relAcc, P, rc.tStar);
        const double refMissA = ref_verify_miss(ra.theta, ra.phi, sc.v0, sc.kDrag, sc.relPos0, sc.relVel, sc.relAcc, P, ra.tStar);
        CHECK(refMissC <= P.tolMiss + 1e-6);
        CHECK(refMissA <= P.tolMiss + 1e-6);
        CHECK(std::fabs(refMissC - rc.miss) <= 1e-5 * (1.0 + rc.miss));
        CHECK(std::fabs(refMissA - ra.miss) <= 1e-5 * (1.0 + ra.miss));

        // Cross-check coord_lead vs auxiliary solver agreement.
        const double angleTol = (sc.preset == ParamPreset::Precise) ? 1e-5 : 1e-3;
        const double timeTol = (sc.preset == ParamPreset::Precise) ? 1e-4 : 1e-2;
        CHECK(std::fabs(rc.theta - ra.theta) <= angleTol);
        CHECK(std::fabs(wrap_pi(rc.phi - ra.phi)) <= angleTol);
        CHECK(std::fabs(rc.tStar - ra.tStar) <= timeTol);
    }

    // Exercise one-sided theta FD boundary in jacobian_angles_fd.
    {
        BallisticParams P = make_params_preset(ParamPreset::Balanced);
        P.thetaMax = 0.25;
        const SolverResult ra = solve_launch_angles({ 120, 30, 5 }, { 2, -1, 0 }, 90.0, 0.002, P);
        CHECK(ra.success);
        CHECK(ra.miss <= P.tolMiss);
        CHECK(ra.theta <= P.thetaMax);
    }
}

} // namespace

int main()
{
    test_wrap_pi_parity();
    test_rk4_step_parity();
    test_closest_approach_and_batch4_parity();
    test_jacobian_fd_parity();
    test_solver_scenarios_and_parity();

    if (g_failures != 0)
    {
        std::fprintf(stderr, "parity_regression_test: %d check(s) failed\n", g_failures);
        return 1;
    }

    std::printf("parity_regression_test: ok\n");
    return 0;
}
