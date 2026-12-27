#pragma once

#include "residual.hpp"

// ================================================================
// Solver bits
// ================================================================
inline bool solve_lm_step_2x2(const double J[2][2], const double F[2], double lambda, double& dtheta, double& dphi)
{
    const double A00 = J[0][0] * J[0][0] + J[1][0] * J[1][0] + lambda;
    const double A01 = J[0][0] * J[0][1] + J[1][0] * J[1][1];
    const double A11 = J[0][1] * J[0][1] + J[1][1] * J[1][1] + lambda;

    const double b0 = -(J[0][0] * F[0] + J[1][0] * F[1]);
    const double b1 = -(J[0][1] * F[0] + J[1][1] * F[1]);

    const double det = A00 * A11 - A01 * A01;
    if (std::fabs(det) < 1e-18)
    {
        return false;
    }

    dtheta = (b0 * A11 - b1 * A01) / det;
    dphi = (A00 * b1 - A01 * b0) / det;

    return std::isfinite(dtheta) && std::isfinite(dphi);
}

inline void broyden_update(double J[2][2], const double sdx[2], const double ydf[2], double minDenom)
{
    const double denom = sdx[0] * sdx[0] + sdx[1] * sdx[1];
    if (denom <= minDenom)
    {
        return;
    }

    const double Jsdx0 = J[0][0] * sdx[0] + J[0][1] * sdx[1];
    const double Jsdx1 = J[1][0] * sdx[0] + J[1][1] * sdx[1];

    const double u0 = (ydf[0] - Jsdx0) / denom;
    const double u1 = (ydf[1] - Jsdx1) / denom;

    J[0][0] += u0 * sdx[0];
    J[0][1] += u0 * sdx[1];
    J[1][0] += u1 * sdx[0];
    J[1][1] += u1 * sdx[1];
}

// Finite-difference step for an angle, clamped to the configured FD band.
inline double fd_angle_step(double x, const BallisticParams& P)
{
    const double h = P.fdScale * (1.0 + std::fabs(x));
    return std::clamp(h, P.fdMin, P.fdMax);
}

// Central-difference Jacobian of the 2-vector angle residual, falling back to a
// one-sided difference against Fbase when a theta bound blocks one side.
inline bool jacobian_angles_fd(
    double th,
    double ph,
    const double Fbase[2],
    const Vec3& relPos0,
    const Vec3& relVel,
    const Vec3& relAcc,
    double v0,
    double kDrag,
    const BallisticParams& P,
    double Jout[2][2])
{
    double Fp[2], Fm[2];
    double mTmp;
    Vec3 relTmp;
    double tTmp;

    const double hth = fd_angle_step(th, P);
    const double hph = fd_angle_step(ph, P);

    const bool canMinus = (th - hth >= P.thetaMin);
    const bool canPlus = (th + hth <= P.thetaMax);

    if (canMinus && canPlus)
    {
        const Vec3 v0s[4] = {
            v0 * angles_to_dir(th + hth, ph),
            v0 * angles_to_dir(th - hth, ph),
            v0 * angles_to_dir(th, wrap_pi(ph + hph)),
            v0 * angles_to_dir(th, wrap_pi(ph - hph))
        };

        Vec3 relMiss[4];
        double tStars[4];
        find_closest_approach_acc_batch4(v0s, relPos0, relVel, relAcc, kDrag, P, relMiss, tStars);

        double F4[4][2];
        for (int k = 0; k < 4; ++k)
        {
            const double miss = norm(relMiss[k]);
            if (!std::isfinite(miss))
            {
                return false;
            }
            const Vec3 aim = target_pos_acc(relPos0, relVel, relAcc, tStars[k]);
            if (!compute_auxiliary_delta(aim, relMiss[k], P.beta, v0, P, F4[k][0], F4[k][1]))
            {
                return false;
            }
        }

        const double inv2Hth = 0.5 / hth;
        const double inv2Hph = 0.5 / hph;
        Jout[0][0] = (F4[0][0] - F4[1][0]) * inv2Hth;
        Jout[1][0] = wrap_pi(F4[0][1] - F4[1][1]) * inv2Hth;
        Jout[0][1] = (F4[2][0] - F4[3][0]) * inv2Hph;
        Jout[1][1] = wrap_pi(F4[2][1] - F4[3][1]) * inv2Hph;

        return std::isfinite(Jout[0][0]) && std::isfinite(Jout[1][0]) &&
               std::isfinite(Jout[0][1]) && std::isfinite(Jout[1][1]);
    }

    if (canPlus)
    {
        if (!compute_angle_residual_acc(th + hth, ph, relPos0, relVel, relAcc, v0, kDrag, P, Fp, mTmp, relTmp, tTmp))
        {
            return false;
        }

        Jout[0][0] = (Fp[0] - Fbase[0]) / hth;
        Jout[1][0] = wrap_pi(Fp[1] - Fbase[1]) / hth;
    }
    else if (canMinus)
    {
        if (!compute_angle_residual_acc(th - hth, ph, relPos0, relVel, relAcc, v0, kDrag, P, Fm, mTmp, relTmp, tTmp))
        {
            return false;
        }

        Jout[0][0] = (Fbase[0] - Fm[0]) / hth;
        Jout[1][0] = wrap_pi(Fbase[1] - Fm[1]) / hth;
    }
    else
    {
        return false;
    }

    if (!compute_angle_residual_acc(th, wrap_pi(ph + hph), relPos0, relVel, relAcc, v0, kDrag, P, Fp, mTmp, relTmp, tTmp) ||
        !compute_angle_residual_acc(th, wrap_pi(ph - hph), relPos0, relVel, relAcc, v0, kDrag, P, Fm, mTmp, relTmp, tTmp))
    {
        return false;
    }

    Jout[0][1] = (Fp[0] - Fm[0]) / (2.0 * hph);
    Jout[1][1] = wrap_pi(Fp[1] - Fm[1]) / (2.0 * hph);

    return std::isfinite(Jout[0][0]) && std::isfinite(Jout[1][0]) &&
           std::isfinite(Jout[0][1]) && std::isfinite(Jout[1][1]);
}

// ================================================================
// Result
// ================================================================
struct SolverResult
{
    bool success = false;
    double theta = std::numeric_limits<double>::quiet_NaN();
    double phi = std::numeric_limits<double>::quiet_NaN();
    double miss = std::numeric_limits<double>::quiet_NaN();
    Vec3 relMissAtStar = { std::numeric_limits<double>::quiet_NaN(),
                           std::numeric_limits<double>::quiet_NaN(),
                           std::numeric_limits<double>::quiet_NaN() };
    double tStar = std::numeric_limits<double>::quiet_NaN();

    SolveReport report;
};

// ================================================================
// Step helpers (LM + line search + lambda tries)
// ================================================================
struct CandidateState
{
    double theta = std::numeric_limits<double>::quiet_NaN();
    double phi = std::numeric_limits<double>::quiet_NaN();

    double F[2] = { std::numeric_limits<double>::quiet_NaN(),
                    std::numeric_limits<double>::quiet_NaN() };

    double miss = std::numeric_limits<double>::quiet_NaN();
    Vec3 relMissAtStar = { std::numeric_limits<double>::quiet_NaN(),
                           std::numeric_limits<double>::quiet_NaN(),
                           std::numeric_limits<double>::quiet_NaN() };
    double tStar = std::numeric_limits<double>::quiet_NaN();
};

struct StepResult
{
    bool accepted = false;
    bool hadCandidate = false;

    CandidateState best;

    double dtheta = std::numeric_limits<double>::quiet_NaN();
    double dphi = std::numeric_limits<double>::quiet_NaN();

    double lastAlpha = std::numeric_limits<double>::quiet_NaN();
};

inline void init_candidate_from_current(
    CandidateState& c,
    double theta,
    double phi,
    const double F[2],
    double miss,
    const Vec3& relMissAtStar,
    double tStar)
{
    c.theta = theta;
    c.phi = phi;
    c.F[0] = F[0];
    c.F[1] = F[1];
    c.miss = miss;
    c.relMissAtStar = relMissAtStar;
    c.tStar = tStar;
}

inline bool evaluate_candidate(
    CandidateState& out,
    double thetaTry,
    double phiTry,
    const Vec3& relPos0,
    const Vec3& relVel,
    const Vec3& relAcc,
    double v0,
    double kDrag,
    const BallisticParams& P)
{
    double Fnew[2];
    double mTry;
    Vec3 relTry;
    double tTry;

    if (!compute_angle_residual_acc(thetaTry, phiTry, relPos0, relVel, relAcc, v0, kDrag, P, Fnew, mTry, relTry, tTry))
    {
        return false;
    }

    out.theta = thetaTry;
    out.phi = phiTry;

    out.F[0] = Fnew[0];
    out.F[1] = Fnew[1];

    out.miss = mTry;
    out.relMissAtStar = relTry;
    out.tStar = tTry;

    return std::isfinite(out.miss) && std::isfinite(out.F[0]) && std::isfinite(out.F[1]);
}

inline StepResult line_search_best(
    double theta,
    double phi,
    const double F[2],
    double miss,
    const Vec3& relMissAtStar,
    double tStar,
    double dtheta,
    double dphi,
    const Vec3& relPos0,
    const Vec3& relVel,
    const Vec3& relAcc,
    double v0,
    double kDrag,
    const BallisticParams& P,
    SolveReport& report)
{
    StepResult res{};
    res.dtheta = dtheta;
    res.dphi = dphi;

    init_candidate_from_current(res.best, theta, phi, F, miss, relMissAtStar, tStar);

    double alpha = 1.0;

    for (int ls = 0; ls < P.lineSearchTries; ++ls)
    {
        const double thTry = std::clamp(theta + alpha * dtheta, P.thetaMin, P.thetaMax);
        const double phTry = wrap_pi(phi + alpha * dphi);

        report.lastAlpha = alpha;
        res.lastAlpha = alpha;

        CandidateState cand{};
        if (evaluate_candidate(cand, thTry, phTry, relPos0, relVel, relAcc, v0, kDrag, P))
        {
            res.hadCandidate = true;

            if (!std::isfinite(res.best.miss) || (std::isfinite(cand.miss) && (cand.miss < res.best.miss)))
            {
                res.best = cand;
            }

            if (std::isfinite(cand.miss) && (cand.miss <= miss + P.missEps))
            {
                res.accepted = true;
                return res;
            }
        }
        else
        {
            report.status = SolveStatus::ResidualFailedDuringSearch;
            report.message = "ResidualFailedDuringSearch: compute_angle_residual failed during line search.";
            report.lastTheta = thTry;
            report.lastPhi = phTry;
        }

        alpha *= P.lineSearchShrink;
        if (alpha < P.alphaMin)
        {
            break;
        }
    }

    if (!res.accepted && res.hadCandidate && std::isfinite(res.best.miss) && (res.best.miss < miss))
    {
        CandidateState reeval{};
        if (evaluate_candidate(reeval, res.best.theta, res.best.phi, relPos0, relVel, relAcc, v0, kDrag, P))
        {
            res.best = reeval;
            res.accepted = true;
        }
    }

    return res;
}

inline bool accept_step(
    double& theta,
    double& phi,
    double F[2],
    double& miss,
    Vec3& relMissAtStar,
    double& tStar,
    double J[2][2],
    double& lambda,
    const BallisticParams& P,
    const StepResult& step,
    double missOld,
    SolveReport& report)
{
    if (!step.accepted)
    {
        return false;
    }

    report.acceptedSteps += 1;

    if (std::isfinite(step.best.miss) && (step.best.miss < missOld - P.missEps))
    {
        lambda = std::clamp(lambda * P.lambdaDownMul, P.lambdaMin, P.lambdaMax);
    }

    const double sdx[2] =
    {
        step.best.theta - theta,
        wrap_pi(step.best.phi - phi)
    };

    const double ydf[2] =
    {
        step.best.F[0] - F[0],
        wrap_pi(step.best.F[1] - F[1])
    };

    broyden_update(J, sdx, ydf, P.broydenMinDenom);

    theta = step.best.theta;
    phi = wrap_pi(step.best.phi);

    F[0] = step.best.F[0];
    F[1] = step.best.F[1];

    miss = step.best.miss;
    relMissAtStar = step.best.relMissAtStar;
    tStar = step.best.tStar;

    return true;
}

inline bool try_lm_step(
    double& theta,
    double& phi,
    double F[2],
    double& miss,
    Vec3& relMissAtStar,
    double& tStar,
    double J[2][2],
    double& lambda,
    const Vec3& relPos0,
    const Vec3& relVel,
    const Vec3& relAcc,
    double v0,
    double kDrag,
    const BallisticParams& P,
    SolveReport& report)
{
    report.lastLambda = lambda;

    double dtheta;
    double dphi;

    if (!solve_lm_step_2x2(J, F, lambda, dtheta, dphi))
    {
        report.status = SolveStatus::LMStepSingular;
        report.message = "LMStepSingular: (J'J + lambda I) solve failed (near singular det).";
        return false;
    }

    const double missOld = miss;

    StepResult step = line_search_best(
        theta, phi, F, miss, relMissAtStar, tStar,
        dtheta, dphi,
        relPos0, relVel, relAcc, v0, kDrag, P,
        report);

    if (!step.accepted)
    {
        lambda = std::clamp(lambda * P.lambdaUpMul, P.lambdaMin, P.lambdaMax);
        return false;
    }

    return accept_step(
        theta, phi, F, miss, relMissAtStar, tStar,
        J, lambda, P,
        step, missOld,
        report);
}

inline Vec3 vacuum_required_displacement(
    const Vec3& relPos0,
    const Vec3& relVel,
    const Vec3& relAcc,
    double g,
    double t)
{
    return target_pos_acc(relPos0, relVel, relAcc, t) + Vec3{ 0.0, 0.0, 0.5 * g * t * t };
}

template <std::size_t N>
inline void add_time_grid_seeds(
    std::array<CandidateState, N>& seeds,
    int& seedCount,
    const Vec3& relPos0,
    const Vec3& relVel,
    const Vec3& relAcc,
    double v0,
    double kDrag,
    const BallisticParams& P)
{
    for (int i = 3; i <= 5 && seedCount < static_cast<int>(N); ++i)
    {
        const double u = static_cast<double>(i) / 10.0;
        const double t = std::max(P.dt, P.tMax * (0.2 + 0.8 * u));
        const Vec3 aim = vacuum_required_displacement(relPos0, relVel, relAcc, P.g, t);

        double theta;
        double phi;
        vec_to_angles(aim, theta, phi);
        theta = std::clamp(theta, P.thetaMin, P.thetaMax);
        phi = wrap_pi(phi);

        CandidateState cand{};
        if (evaluate_candidate(cand, theta, phi, relPos0, relVel, relAcc, v0, kDrag, P))
        {
            seeds[seedCount++] = cand;
        }
    }
}

// Builds the multistart seed set (vacuum-lead guess plus a time grid), sorted
// by miss. Returns how many seeds are usable.
inline int collect_multistart_seeds(
    std::array<CandidateState, 4>& seeds,
    const Vec3& relPos0,
    const Vec3& relVel,
    const Vec3& relAcc,
    double v0,
    double kDrag,
    const BallisticParams& P)
{
    double th[4];
    double ph[4];

    initial_guess_vacuum_lead_acc(relPos0, relVel, relAcc, v0, P.arcMode, P.g, th[0], ph[0], P.tMax);
    th[0] = std::clamp(th[0], P.thetaMin, P.thetaMax);
    ph[0] = wrap_pi(ph[0]);

    for (int i = 3; i <= 5; ++i)
    {
        const double u = static_cast<double>(i) / 10.0;
        const double t = std::max(P.dt, P.tMax * (0.2 + 0.8 * u));
        const Vec3 aim = vacuum_required_displacement(relPos0, relVel, relAcc, P.g, t);
        const int idx = i - 2;
        vec_to_angles(aim, th[idx], ph[idx]);
        th[idx] = std::clamp(th[idx], P.thetaMin, P.thetaMax);
        ph[idx] = wrap_pi(ph[idx]);
    }

    Vec3 v0s[4];
    for (int k = 0; k < 4; ++k)
    {
        v0s[k] = v0 * angles_to_dir(th[k], ph[k]);
    }

    Vec3 relMiss[4];
    double tStars[4];
    find_closest_approach_acc_batch4(v0s, relPos0, relVel, relAcc, kDrag, P, relMiss, tStars);

    int seedCount = 0;
    for (int k = 0; k < 4; ++k)
    {
        const double miss = norm(relMiss[k]);
        const Vec3 aim = target_pos_acc(relPos0, relVel, relAcc, tStars[k]);
        double dtheta, dphi;
        if (std::isfinite(miss) &&
            compute_auxiliary_delta(aim, relMiss[k], P.beta, v0, P, dtheta, dphi))
        {
            CandidateState cand{};
            cand.theta = th[k];
            cand.phi = ph[k];
            cand.F[0] = dtheta;
            cand.F[1] = dphi;
            cand.miss = miss;
            cand.relMissAtStar = relMiss[k];
            cand.tStar = tStars[k];
            seeds[seedCount++] = cand;
        }
    }

    std::sort(seeds.begin(), seeds.begin() + seedCount, [](const CandidateState& a, const CandidateState& b)
    {
        return a.miss < b.miss;
    });

    return seedCount;
}

// Runs one Levenberg-Marquardt descent from a single seed, folding its best
// point into `best`. Sets ranAnySeed once a seed produced a usable Jacobian.
inline void run_multistart_seed(
    const CandidateState& seed,
    const Vec3& relPos0,
    const Vec3& relVel,
    const Vec3& relAcc,
    double v0,
    double kDrag,
    const BallisticParams& P,
    SolveReport& report,
    CandidateState& best,
    bool& ranAnySeed)
{
    CandidateState current = seed;
    CandidateState localBest = current;
    double thetaSeed = current.theta;
    double phiSeed = current.phi;
    double lambda = std::clamp(P.lambdaInit, P.lambdaMin, P.lambdaMax);

    double J[2][2];
    if (!jacobian_angles_fd(thetaSeed, phiSeed, current.F, relPos0, relVel, relAcc, v0, kDrag, P, J))
    {
        return;
    }

    ranAnySeed = true;

    for (int it = 0; it < P.maxIter; ++it)
    {
        if (current.miss <= P.tolMiss)
        {
            break;
        }

        bool accepted = false;
        for (int lt = 0; lt < P.lambdaTries; ++lt)
        {
            double dtheta;
            double dphi;
            if (!solve_lm_step_2x2(J, current.F, lambda, dtheta, dphi))
            {
                lambda = std::clamp(lambda * P.lambdaUpMul, P.lambdaMin, P.lambdaMax);
                continue;
            }

            double alpha = 1.0;
            CandidateState chosen = current;
            bool haveChosen = false;
            const double missOld = current.miss;
            for (int ls = 0; ls < P.lineSearchTries; ++ls)
            {
                const double thetaTry = std::clamp(thetaSeed + alpha * dtheta, P.thetaMin, P.thetaMax);
                const double phiTry = wrap_pi(phiSeed + alpha * dphi);
                CandidateState cand{};
                if (evaluate_candidate(cand, thetaTry, phiTry, relPos0, relVel, relAcc, v0, kDrag, P))
                {
                    if (!haveChosen || cand.miss < chosen.miss)
                    {
                        chosen = cand;
                        haveChosen = true;
                    }
                    if (cand.miss <= missOld + P.missEps)
                    {
                        accepted = true;
                        chosen = cand;
                        break;
                    }
                }
                alpha *= P.lineSearchShrink;
                if (alpha < P.alphaMin)
                {
                    break;
                }
            }

            if (!accepted && haveChosen && chosen.miss < missOld)
            {
                accepted = true;
            }
            if (!accepted)
            {
                lambda = std::clamp(lambda * P.lambdaUpMul, P.lambdaMin, P.lambdaMax);
                continue;
            }

            report.acceptedSteps += 1;
            if (chosen.miss < missOld - P.missEps)
            {
                lambda = std::clamp(lambda * P.lambdaDownMul, P.lambdaMin, P.lambdaMax);
            }

            const double sdx[2] = { chosen.theta - thetaSeed, wrap_pi(chosen.phi - phiSeed) };
            const double ydf[2] = { chosen.F[0] - current.F[0], wrap_pi(chosen.F[1] - current.F[1]) };
            broyden_update(J, sdx, ydf, P.broydenMinDenom);

            thetaSeed = chosen.theta;
            phiSeed = wrap_pi(chosen.phi);
            current = chosen;
            if (current.miss < localBest.miss)
            {
                localBest = current;
            }
            break;
        }

        if (!accepted)
        {
            break;
        }
    }

    if (localBest.miss < best.miss)
    {
        best = localBest;
    }

    if (localBest.miss < best.miss)
    {
        best = localBest;
    }
}

inline bool solve_auxiliary_multistart(
    double& bestTheta,
    double& bestPhi,
    double& bestMiss,
    Vec3& bestRelMiss,
    double& bestTime,
    const Vec3& relPos0,
    const Vec3& relVel,
    const Vec3& relAcc,
    double v0,
    double kDrag,
    const BallisticParams& P,
    SolveReport& report)
{
    std::array<CandidateState, 4> seeds{};
    const int seedCount = collect_multistart_seeds(seeds, relPos0, relVel, relAcc, v0, kDrag, P);

    if (seedCount == 0)
    {
        return false;
    }

    CandidateState best = seeds[0];
    bool ranAnySeed = false;

    for (int i = 0; i < seedCount; ++i)
    {
        run_multistart_seed(seeds[i], relPos0, relVel, relAcc, v0, kDrag, P, report, best, ranAnySeed);
        if (best.miss <= P.tolMiss)
        {
            break;
        }
    }

    if (ranAnySeed && std::isfinite(best.miss) && best.miss < bestMiss)
    {
        bestTheta = best.theta;
        bestPhi = best.phi;
        bestMiss = best.miss;
        bestRelMiss = best.relMissAtStar;
        bestTime = best.tStar;
        return true;
    }
    return false;
}
